#-----------------------------------------------------#
# Paper:    Mortality Selection
# Title:    Fit Gamma Gompertz Makeham model
# Data:     Human Mortality Database (HMD)
# Author:   Rahul Mondal
# Date:     20/05/2026 # nolint
#-----------------------------------------------------#

# load required packages
pacman::p_load(tidyverse, HMDHFDplus, ggplot2, DEoptim)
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

# deaths
df <- bind_rows(lapply(countries, function(ctry) {
    deaths <- readHMDweb(
        CNTRY = ctry, item = "Deaths_1x1",
        username = us, password = pw
    )
    exposure <- readHMDweb(
        CNTRY = ctry, item = "Exposures_1x1",
        username = us, password = pw
    )
    left_join(deaths, exposure,
        by = c("Year", "Age"),
        suffix = c("_deaths", "_exposure")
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

# years present in both HMD and HFD for every country
common_years <- inner_join(
    df |> distinct(Country, Year),
    asfr |> distinct(Country, Year),
    by = c("Country", "Year")
) |>
    count(Year) |>
    filter(n == length(countries)) |>
    pull(Year)

df1 <- df |>
    filter(
        Year %in% common_years,
        between(Age, 60, 105)
    ) |>
    mutate(Female_exposure = pmax(Female_exposure, 1e-9))

# hazard function
gamma.gompertz.makeham <- function(a, b, c, gamma, x) {
    mu <- c + (a * exp(b * x)) / (1 + (a * gamma / b) * (exp(b * x) - 1))
    return(mu)
}

# log-likelihood
ll.poisson.ggm <- function(theta, Dx, Ex, x) {
    a <- theta[1]
    b <- theta[2]
    c <- theta[3]
    gamma <- theta[4]
    mu <- gamma.gompertz.makeham(a = a, b = b, c = c, gamma = gamma, x = x)
    out <- -sum(Dx * log(mu) - Ex * mu)
    return(out)
}

# parameter estimation: fit GGM for each country-year
ggm_results <- df1 |>
    group_by(Country, Year) |>
    group_map(function(d, key) {
        fit <- DEoptim(
            fn      = ll.poisson.ggm,
            lower   = c(1e-7, 0.01, 1e-6, 1e-4),
            upper   = c(0.01, 0.2, 0.01, 2),
            Dx      = d$Female_deaths,
            Ex      = d$Female_exposure,
            x       = d$Age,
            control = DEoptim.control(trace = FALSE, itermax = 500)
        )
        par <- setNames(fit$optim$bestmem, c("a", "b", "c", "gamma"))
        tibble(
            Country = key$Country,
            Year = key$Year,
            a = par["a"], b = par["b"], c = par["c"], gamma = par["gamma"],
            negll = fit$optim$bestval,
            iter = fit$optim$iter,
            converged = fit$optim$iter < 2000
        )
    }, .keep = TRUE) |>
    bind_rows()

# fitted hazard rates for each country-year
ggm_fitted <- df1 |>
    left_join(ggm_results, by = c("Country", "Year")) |>
    mutate(mu_hat = gamma.gompertz.makeham(a, b, c, gamma, x = Age))

# parameter bound check
tol <- 1e-4
ggm_results |>
    summarise(
        a_lo     = sum(a < 1e-7 * (1 + tol)),
        a_hi     = sum(a > 0.01 * (1 - tol)),
        b_lo     = sum(b < 0.01 * (1 + tol)),
        b_hi     = sum(b > 0.2 * (1 - tol)),
        c_lo     = sum(c < 1e-6 * (1 + tol)),
        c_hi     = sum(c > 0.01 * (1 - tol)),
        gamma_lo = sum(gamma < 1e-4 * (1 + tol)),
        gamma_hi = sum(gamma > 2 * (1 - tol))
    )

# convergence
ggm_results |>
    summarise(
        n_converged     = sum(converged),
        n_not_converged = sum(!converged)
    )

# observed vs fitted
ggm_fitted |>
    mutate(mu_obs = Female_deaths / Female_exposure) |>
    filter(
        Country %in% c("SWE", "JPN", "USA", "FRATNP", "ITA"),
        Year %in% c(1990, 2000, 2010, 2020)
    ) |>
    ggplot(aes(x = Age)) +
    geom_point(aes(y = mu_obs), size = 0.8, alpha = 0.6) +
    geom_line(aes(y = mu_hat), colour = "firebrick") +
    scale_y_log10() +
    facet_grid(Country ~ Year) +
    labs(y = expression(mu(x)), x = "Age") +
    theme_minimal()

# parameters list
params <- lapply(countries, function(ctry) {
    d <- ggm_results |> filter(Country == ctry)
    list(
        a     = setNames(d$a, as.character(d$Year)),
        b     = setNames(d$b, as.character(d$Year)),
        c     = setNames(d$c, as.character(d$Year)),
        gamma = setNames(d$gamma, as.character(d$Year))
    )
}) |> setNames(countries)
