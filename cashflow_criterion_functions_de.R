# -----------------------------------------------------------------------------
# 1. Cash-flow evaluation criterion
# -----------------------------------------------------------------------------

inflation_discount <- function(C, inflation_annual = 0.02, dt = 1 / 12) {
  i_period <- (1 + inflation_annual)^dt - 1
  time <- seq(0, by = 1, length.out = nrow(C))
  C / (1 + i_period)^time
}

front_loading_reward_target <- function(F_K, F_target = 1.15, omega_F = 10) {
  F_K - omega_F * pmax(F_K - F_target, 0)^2
}

back_loading_penalty <- function(d, E_d, K = 20, B_max = 1.20) {
  late_mean <- mean(tail(d, K), na.rm = TRUE)
  B_K <- late_mean / E_d
  pmax(B_K - B_max, 0)^2
}


cross_path_var <- function(D, type = c("iqr", "cv"), by_row = TRUE, step = 12) {
  type <- match.arg(type)
  if (!by_row) D <- t(D)
  D <- D[, seq(1, ncol(D), by = step), drop = FALSE]
  
  if (type == "cv") {
    m <- colMeans(D)
    s <- sqrt(pmax(colMeans(D^2) - m^2, 0))
    v <- s / pmax(m, 1e-8)                       
  } else {
    q <- apply(D, 2, quantile, probs = c(0.25, 0.5, 0.75), names = FALSE)
    v <- (q[3, ] - q[1, ]) / pmax(q[2, ], 1e-8)  
  }
  mean(v)                                       
}

cashflow_score_path <- function(d, K = 10, eps_drop = -0.1,
                                omega1 = 1, omega2 = 1, omega3 = 1,
                                omega4 = 1,
                                scale_level = 10000,
                                F_target = 1.10,
                                omega_F = 10,
                                B_max = 1.20) {
  d <- as.numeric(d)
  d <- d[is.finite(d)]
  
  if (length(d) < max(K, 2)) return(NA_real_)
  
  E_d <- mean(d, na.rm = TRUE)
  if (!is.finite(E_d) || E_d <= 0) return(NA_real_)
  
  F_K <- mean(d[1:K], na.rm = TRUE) / E_d
  
  rel_change <- (d[-1] - d[-length(d)]) / d[-length(d)]
  drops <- rel_change[rel_change < eps_drop]
  L_eps <- if (length(drops) == 0) 0 else mean(drops^2, na.rm = TRUE)
  
  R_K   <- front_loading_reward_target(F_K = F_K, F_target = F_target, omega_F = omega_F)
  P_K <- back_loading_penalty(d = d, E_d, K = K, B_max = B_max)
  
  omega1 * (E_d / scale_level) + omega2 * R_K - omega3 * L_eps - omega4 * P_K
}

cashflow_score <- function(cashflow, K = 10, eps_drop = -0.1,
                           inflation_annual = 0.02, dt = 1 / 12,
                           omega1 = 1, omega2 = 1, omega3 = 1,
                           omega4 = 1,
                           scale_level = 10000,
                           F_target = 1.10,
                           omega_F = 10,
                           B_max = 1.20,
                           survivor_only = FALSE,
                           alive = NULL) {
  
  d <- inflation_discount(cashflow, inflation_annual, dt)
  
  if (survivor_only && !is.null(alive)) {
    alive_cf <- alive[-nrow(alive), , drop = FALSE]
    d[!alive_cf] <- NA_real_
  }
  
  path_scores <- apply(
    d, 2, cashflow_score_path,
    K = K, eps_drop = eps_drop,
    omega1 = omega1, omega2 = omega2, omega3 = omega3, omega4 = omega4,
    scale_level = scale_level, F_target = F_target,
    omega_F = omega_F, B_max = B_max
  )
  
  mean(path_scores, na.rm = TRUE)
}


# -----------------------------------------------------------------------------
# 2. Cash-flow evaluation criterion with paths
# -----------------------------------------------------------------------------

cashflow_components_path <- function(d, K = 10, eps_drop = -0.1,
                                     omega1 = 1, omega2 = 1, omega3 = 1, omega4 = 1,
                                     scale_level = 10000, F_target = 1.10,
                                     omega_F = 10, B_max = 1.20) {
  na_out <- c(E_d = NA_real_, F_K = NA_real_, R_K = NA_real_,
              L_eps = NA_real_, P_K = NA_real_, score = NA_real_)
  
  d <- as.numeric(d)
  d <- d[is.finite(d)]
  if (length(d) < max(K, 2)) return(na_out)
  
  E_d <- mean(d)
  if (!is.finite(E_d) || E_d <= 0) return(na_out)
  
  F_K <- mean(d[1:K]) / E_d
  
  rel_change <- (d[-1] - d[-length(d)]) / d[-length(d)]
  drops <- rel_change[rel_change < eps_drop]
  L_eps <- if (length(drops) == 0) 0 else mean(drops^2, na.rm = TRUE)
  
  R_K   <- front_loading_reward_target(F_K, F_target, omega_F)
  P_K <- back_loading_penalty(d, E_d, K = K, B_max = B_max)
  
  score <- omega1 * (E_d / scale_level) + omega2 * R_K - omega3 * L_eps - omega4 * P_K
  if (!is.finite(score)) return(na_out)
  
  c(E_d = E_d, F_K = F_K, R_K = R_K, L_eps = L_eps, P_K = P_K, score = score)
}


cashflow_score_components <- function(cashflow, K = 10, eps_drop = -0.1,
                                      inflation_annual = 0.02, dt = 1 / 12,
                                      omega1 = 1, omega2 = 1, omega3 = 1, omega4 = 1,
                                      scale_level = 10000, F_target = 1.10,
                                      omega_F = 10, B_max = 1.20) {
  d <- inflation_discount(cashflow, inflation_annual, dt)
  m <- t(apply(d, 2, cashflow_components_path,
               K = K, eps_drop = eps_drop,
               omega1 = omega1, omega2 = omega2, omega3 = omega3, omega4 = omega4,
               scale_level = scale_level, F_target = F_target,
               omega_F = omega_F, B_max = B_max))
  colMeans(m, na.rm = TRUE)
}


# -----------------------------------------------------------------------------
# 3. Evaluating criterion result with CEC and other scores
# -----------------------------------------------------------------------------

payout_cashflow <- function(sim, to_age = 100, unit = 1000) {  
  g <- sim$grid; p <- sim$par
  first <- g$j_m + 1
  last  <- min(g$N, round((to_age - p$age0) / p$dt))
  stopifnot(last > first)
  t(sim$cB[, first:last, drop = FALSE]) * p$dt * unit
}

score_sim <- function(sim, crit, to_age = 100, unit = 1000) {
  cf <- payout_cashflow(sim, to_age, unit)
  comp <- do.call(cashflow_score_components,
                  c(list(cashflow = cf, dt = sim$par$dt), crit))
  c(comp,
    median_start = median(cf[1, ]),
    CEC = unname(expected_utility(sim)["CEC"]))
}