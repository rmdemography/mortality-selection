#-------------------------------------------------------#
# Paper: Mortality Selection
# Title: Compute stochastic elasiticity
# Data: Human Mortality Database (HMD)
# Author: Rahul Mondal
# Date: 22/05/2026 # nolint
#-------------------------------------------------------#
# load required packages
pacman::p_load(tidyverse, HMDHFDplus)
options(timeout = 900)

# select countries
HMDHFDplus::getHMDcountries()
countries <- c(
    "CAN", "DNK", "FIN", "FRATNP", "ITA",
    "JPN", "NLD", "NOR", "SWE", "USA", "GBRTENW"
)

# load data
us <- userInput(silent = TRUE)
pw <- userInput(silent = TRUE) # mortality
pwf <- userInput(silent = TRUE) # fertility

# life tables
lt <- bind_rows(lapply(countries, function(ctry) {
    deaths <- readHMDweb(
        CNTRY = ctry, item = "fltper_1x1",
        username = us, password = pw
    ) |>
        mutate(Country = ctry) |>
        select(Country, everything())
}))

# asfr
asfr <- bind_rows(lapply(countries, function(ctry) {
    readHFDweb(
        CNTRY = ctry, item = "asfrRR",
        username = us, password = pwf
    ) |>
        mutate(Country = ctry) |>
        select(Country, everything())
}))

# years present in both datasets for every country
common_years <- inner_join(
    lt |> distinct(Country, Year),
    asfr |> distinct(Country, Year),
    by = c("Country", "Year")
) |>
    count(Year) |>
    filter(n == length(countries)) |>
    pull(Year)

# merge asfr into lt
df <- lt |>
    filter(Year %in% common_years) |>
    left_join(asfr |> select(Country, Year, Age, ASFR),
        by = c("Country", "Year", "Age")
    ) |>
    mutate(
        ASFR = replace_na(ASFR, 0),
        Sx   = 1 - qx
    ) |>
    group_by(Country, Year) |>
    ungroup()

# construct Leslie matrix
leslie_matrix <- function(d, srb = 1.05) {
    ffab <- 1 / (1 + srb)
    d <- d |>
        filter(Age <= 105) |>
        arrange(Age)
    n <- nrow(d)
    M <- matrix(0, n, n, dimnames = list(d$Age, d$Age))
    M[cbind(2:n, 1:(n - 1))] <- d$Sx[-n]
    M[1, ] <- ffab * 0.5 * (d$ASFR + c(d$ASFR[-1] * d$Sx[-n], 0))
    M
}

# nested list [country][year]
leslie_list <- lapply(countries, function(ctry) {
    yrs <- df |>
        filter(Country == ctry) |>
        distinct(Year) |>
        pull(Year) |>
        sort()
    lapply(yrs, function(yr) {
        leslie_matrix(df |> filter(Country == ctry, Year == yr), srb = 1.05)
    }) |> setNames(as.character(yrs))
}) |> setNames(countries)

# environmental transition matrix
rouwenhorst_matrix <- function(N, rho) {
    p <- (1 + rho) / 2
    q <- (1 + rho) / 2

    Pi <- matrix(
        c(
            p, 1 - p,
            1 - q, q
        ),
        nrow = 2, ncol = 2, byrow = TRUE
    )

    if (N == 2) {
        return(Pi)
    }

    for (n in 3:N) {
        Pi_new <- matrix(0, nrow = n, ncol = n)

        # Row 1: equation 15
        for (j in 1:n) {
            Pi_new[1, j] <- choose(n - 1, j - 1) * p^(n - j) * (1 - p)^(j - 1)
        }

        # Row n: equation 16
        for (j in 1:n) {
            Pi_new[n, j] <- choose(n - 1, j - 1) * (1 - q)^(n - j) * q^(j - 1)
        }

        # Interior rows: equations 19, 20, 21
        for (i in 2:(n - 1)) {
            # Column 1: equation 19
            Pi_new[i, 1] <- p * Pi[i, 1]

            # Columns 2 to n-1: equation 20
            for (j in 2:(n - 1)) {
                Pi_new[i, j] <- p * Pi[i, j] + (1 - p) * Pi[i, j - 1]
            }

            # Column n: equation 21
            Pi_new[i, n] <- (1 - p) * Pi[i, n - 1]
        }

        Pi <- Pi_new
    }

    return(Pi)
}

# simulate environment
simulate_env <- function(Pi, T_sim, burn_in = 1000) {
    N <- nrow(Pi)
    T_total <- T_sim + burn_in
    states <- integer(T_total)

    states[1] <- ceiling(N / 2)

    for (t in 2:T_total) {
        i <- states[t - 1]
        states[t] <- sample(1:N, size = 1, prob = Pi[i, ])
    }

    return(states[(burn_in + 1):T_total])
}

# Stochastic growth rate
stochastic_growth_rate_sim <- function(
  mats,
  rho,
  maxt = 10000,
  burn_in = 1000,
  verbose = FALSE
) {
    yrs <- as.integer(names(mats))
    N <- length(yrs)
    Pi <- rouwenhorst_matrix(N, rho)

    # simulate environment
    states <- simulate_env(Pi, T_sim = maxt, burn_in = burn_in)

    # stochastic growth rate
    s <- nrow(mats[[1]])
    n0 <- rep(1, s)
    r <- numeric(maxt)

    for (t in 1:maxt) {
        if (verbose && (t == 1 || t %% 1000 == 0)) {
            message("Stochastic growth rate at time ", t)
        }
        n0 <- mats[[as.character(yrs[states[t]])]] %*% n0
        Nt <- sum(n0)
        r[t] <- log(Nt)
        n0 <- n0 / Nt
    }

    loglsim <- mean(r)
    dse <- 1.96 * sqrt(var(r) / maxt)
    list(
        lambda_s     = exp(loglsim),
        log_lambda_s = loglsim,
        CI           = c(loglsim - dse, loglsim + dse)
    )
}

# run over all countries
lambdas <- lapply(countries, function(ctry) {
    stochastic_growth_rate_sim(
        mats = leslie_list[[ctry]],
        rho = 0.9,
        maxt = 10000,
        burn_in = 1000
    )
}) |> setNames(countries)


# stochastic elasticity to mean and variance
stoch_elas_sig <- function(mats, rho, tlimit = 10000, burn_in = 1000) {
    yrs <- as.integer(names(mats))
    N <- length(yrs)
    Pi <- rouwenhorst_matrix(N, rho)

    # simulate environment
    states <- simulate_env(Pi, T_sim = tlimit, burn_in = burn_in)
    A_seq <- lapply(states, function(s) mats[[as.character(yrs[s])]])

    k <- ncol(A_seq[[1]])
    mean_A <- Reduce("+", A_seq) / tlimit # time-average matrix

    # forward iteration
    w <- matrix(0, k, tlimit + 1)
    w[, 1] <- rep(1 / k, k)
    r <- numeric(tlimit)
    for (i in 1:tlimit) {
        w[, i + 1] <- A_seq[[i]] %*% w[, i]
        r[i] <- sum(w[, i + 1])
        w[, i + 1] <- w[, i + 1] / r[i]
    }

    # backward iteration
    v <- matrix(0, k, tlimit + 1)
    v[, tlimit + 1] <- rep(1 / k, k)
    for (i in rev(1:tlimit)) {
        v[, i] <- t(A_seq[[i]]) %*% v[, i + 1]
    }

    # sensitivity and elasticity matrices
    sensmat <- matrix(0, k, k)
    elasmat <- matrix(0, k, k)
    elasmean <- matrix(0, k, k)
    elassig <- matrix(0, k, k)

    for (i in 1:tlimit) {
        denom <- as.numeric(r[i] * t(v[, i + 1]) %*% w[, i + 1])
        vw <- v[, i + 1] %*% t(w[, i])
        a <- A_seq[[i]]
        sensmat <- sensmat + vw / denom
        elasmat <- elasmat + vw * a / denom
        elasmean <- elasmean + vw * mean_A / denom
        elassig <- elassig + vw * (a - mean_A) / denom
    }

    list(
        sens         = sensmat / tlimit,
        elas         = elasmat / tlimit,
        elasmean     = elasmean / tlimit,
        elassig      = elassig / tlimit,
        sum_elas     = sum(elasmat / tlimit),
        sum_elasmean = sum(elasmean / tlimit),
        sum_elassig  = sum(elassig / tlimit)
    )
}

# run over all countries x rho values
rho_values <- c(0.01, 0.25, 0.5, 0.75, 0.99)

elasticities <- lapply(countries, function(ctry) {
    lapply(rho_values, function(rho) {
        stoch_elas_sig(leslie_list[[ctry]], rho = rho)
    }) |> setNames(as.character(rho_values))
}) |> setNames(countries)

# flatten elassig matrices to long format
ages <- 0:105
elassig_df <- bind_rows(lapply(seq_along(elasticities), function(i) {
    ctry <- names(elasticities)[i]
    bind_rows(lapply(seq_along(elasticities[[i]]), function(j) {
        rho_val <- as.numeric(names(elasticities[[i]])[j])
        mat <- elasticities[[i]][[j]]$elassig
        expand.grid(age_to = ages, age_from = ages) |>
            mutate(country = ctry, rho = rho_val, value = as.vector(mat))
    }))
}))
