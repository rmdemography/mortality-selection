#--------------------------------------------------------#
# Paper:    Mortality Selection
# Title:    Compute stochastic sensitivity
# Data:     Human Mortality Database
# Author:   Rahul Mondal
# Date:     22/05/2026 # nolint
#--------------------------------------------------------#

# Reparametrise Leslie matrices using GGM parameters
reparametrise_A <- function(mats, params) {
    ages_sub <- 60:104
    yrs <- names(mats)
    lapply(yrs, function(yr) {
        M <- mats[[yr]]
        mu <- gamma.gompertz.makeham(params$a[yr], params$b[yr], params$c[yr], params$gamma[yr], x = ages_sub)
        px <- exp(-mu)
        # replace subdiagonal: age x at col x+1, age x+1 at row x+2
        M[cbind(ages_sub + 2, ages_sub + 1)] <- px
        M
    }) |> setNames(yrs)
}

# dAt/dtheta
perturb_A <- function(mats, params, which.perturb, perturbation) {
    params.P1 <- params
    params.P2 <- params
    params.P1[[which.perturb]] <- params.P1[[which.perturb]] + perturbation
    params.P2[[which.perturb]] <- params.P2[[which.perturb]] - perturbation
    A.P1 <- reparametrise_A(mats, params.P1)
    A.P2 <- reparametrise_A(mats, params.P2)
    dAt.dthetai <- list()
    for (t in 1:length(A.P1)) {
        dAt.dthetai[[t]] <- (A.P1[[t]] - A.P2[[t]]) / (2 * perturbation)
    }
    return(dAt.dthetai)
}

# stochastic sensitivity
stoch_sens_sig <- function(mats, rho, tlimit = 10000, burn_in = 1000,
                           params, which.perturb, perturbation) {
    yrs <- as.integer(names(mats))
    N <- length(yrs)

    # simulate environment
    Pi <- rouwenhorst_matrix(N, rho)
    states <- simulate_env(Pi, T_sim = tlimit, burn_in = burn_in)
    years <- yrs[states]
    A_seq <- mats[as.character(yrs[states])]

    # Reparametrise the Leslie matrices
    Ahat <- reparametrise_A(A_seq, params)

    # dAt/dtheta
    dAt.dthetai <- perturb_A(A_seq, params, which.perturb, perturbation)

    # sensitivity
    k <- ncol(Ahat[[1]])

    w <- matrix(0, k, tlimit + 1)
    w[, 1] <- rep(1 / k, k)
    r <- rep(0, tlimit)
    for (i in 1:tlimit) {
        w[, i + 1] <- Ahat[[i]] %*% w[, i]
        r[i] <- sum(w[, i + 1])
        w[, i + 1] <- w[, i + 1] / r[i]
    }

    v <- matrix(0, k, tlimit + 1)
    v[, tlimit + 1] <- rep(1 / k, k)
    for (i in rev(1:tlimit)) {
        v[, i] <- t(Ahat[[i]]) %*% v[, i + 1]
    }

    sensmat <- matrix(0, nrow = k, ncol = k)
    beta_sens <- 0
    for (i in 1:tlimit) {
        denom <- as.numeric(r[i] * t(v[, i + 1]) %*% w[, i + 1])
        sens_i <- outer(v[, i + 1], w[, i]) / denom
        sensmat <- sensmat + sens_i
        beta_sens <- beta_sens + sum(sens_i * dAt.dthetai[[i]])
    }
    sensmat <- sensmat / tlimit
    beta_sens <- beta_sens / tlimit

    list(
        sensmat = sensmat, beta_sens = beta_sens
    )
}

# compute sensitivity
rho_values <- c(0.01, 0.25, 0.5, 0.75, 0.99)
param_names <- c("a", "b", "c", "gamma")

sensitivities <- lapply(countries, function(ctry) {
    lapply(as.character(rho_values), function(rho) {
        lapply(param_names, function(par) {
            stoch_sens_sig(
                mats = leslie_list[[ctry]],
                rho = as.numeric(rho),
                tlimit = 10000,
                burn_in = 1000,
                params = params[[ctry]],
                which.perturb = par,
                perturbation = 1e-8
            )
        }) |> setNames(param_names)
    }) |> setNames(as.character(rho_values))
}) |> setNames(countries)

# save the result
sens_df <- bind_rows(lapply(seq_along(sensitivities), function(i) {
    ctry <- names(sensitivities)[i]
    bind_rows(lapply(seq_along(sensitivities[[i]]), function(j) {
        rho_val <- as.numeric(names(sensitivities[[i]])[j])
        bind_rows(lapply(seq_along(sensitivities[[i]][[j]]), function(k) {
            par <- names(sensitivities[[i]][[j]])[k]
            tibble(
                country   = ctry,
                rho       = rho_val,
                parameter = par,
                beta_sens = sensitivities[[i]][[j]][[k]]$beta_sens
            )
        }))
    }))
}))

saveRDS(sens_df, "result/sens_df.rds")

# Figure
pacman::p_load(RColorBrewer)
display.brewer.all(colorblindFriendly = TRUE)
col1 <- c(
    brewer.pal(9, "PuRd")[8],
    brewer.pal(9, "PuBuGn")[8],
    brewer.pal(9, "PuBu")[8],
    brewer.pal(9, "OrRd")[8]
)
p_sens <- sens_df |>
    mutate(rho = factor(rho)) |>
    ggplot(aes(x = rho, y = beta_sens, fill = parameter)) +
    geom_bar(stat = "identity", width = 0.8) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    scale_fill_manual(values = col1, labels = parse(text = param_names)) +
    scale_y_continuous(
        labels = scales::label_scientific(digits = 1),
        breaks = function(x) pretty(x, n = 2)
    ) +
    facet_grid(parameter ~ country,
        scales = "free_y",
        labeller = labeller(parameter = label_parsed)
    ) +
    labs(
        x    = expression("Autocorrelation (" * rho * ")"),
        y    = expression("Sensitivity (" * d * lambda[s] / d * theta[i] * ")"),
        fill = "Parameter"
    ) +
    theme_minimal() +
    theme(
        strip.text.x = element_text(size = 6),
        strip.text.y = element_text(size = 7),
        axis.title.x = element_text(
            size = 9, color = "black", face = "bold",
            margin = margin(t = 0.5, unit = "cm")
        ),
        axis.title.y = element_text(
            size = 9, color = "black", face = "bold",
            margin = margin(r = 0.5, unit = "cm")
        ),
        axis.text.x = element_text(
            size = 7, angle = 90, hjust = 1, vjust = 0.5,
            color = "black"
        ),
        axis.text.y = element_text(size = 7, color = "black"),
        legend.position = "bottom",
        legend.text = element_text(size = 7, color = "black"),
        legend.title = element_text(size = 9, color = "black", face = "bold"),
        plot.margin = margin(0.5, 0.5, 0.5, 0.5, "cm")
    )

ggsave("result/fig_sensitivity.pdf",
    plot = p_sens,
    width = 18, height = 12, units = "cm", dpi = 300,
    device = cairo_pdf
)
