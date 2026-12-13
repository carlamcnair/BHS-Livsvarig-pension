# -----------------------------------------------------------------------------
# 1. Cash-flow evaluation criterion - only scoring
# -----------------------------------------------------------------------------

score_only <- function(sim, crit, to_age = 100, unit) {
  cf <- payout_cashflow(sim, to_age, unit)           
  
  extra   <- c("omega5", "var_type")
  crit_cs <- crit[setdiff(names(crit), extra)]
  s <- do.call(cashflow_score, c(list(cashflow = cf, dt = sim$par$dt), crit_cs))
  
  omega5 <- if (is.null(crit$omega5)) 0 else crit$omega5
  if (omega5 > 0 && is.finite(s)) {
    var_type <- if (is.null(crit$var_type)) "iqr" else crit$var_type
    infl     <- if (is.null(crit$inflation_annual)) 0.02 else crit$inflation_annual
    
    M <- t(as.matrix(cf))                            
    i_period <- (1 + infl)^sim$par$dt - 1
    D <- sweep(M, 2, (1 + i_period)^(seq_len(ncol(M)) - 1), "/")
    
    V <- cross_path_var(D, type = var_type, by_row = TRUE,
                        step = max(1, round(1 / sim$par$dt)))
    s <- s - omega5 * V
  }
  s
}

# -----------------------------------------------------------------------------
# 1. Cash-flow evaluation criterion - optimizing with DEoptim
# -----------------------------------------------------------------------------

estimate_bhs_params_score_de <- function(par, crit, ages = par$age0:par$m_age,
                                         lo = -0.04, hi = 0.08,
                                         lo_comb = 0, hi_comb = 0.08,
                                         n_paths = 10000,
                                         NP = 20, itermax = 40, de_seed = 1,
                                         to_age = 100, unit,
                                         sim_fun = simulate_bhs) {
  par <- modifyList(par, list(n_paths = n_paths))
  g0  <- suppressWarnings(bhs_setup(par))
  par$shocks <- draw_shocks(par, g0$N)

  obj <- function(k, dx, dy) {
    p <- modifyList(par, list(k_age = k, delta_x = dx, delta_y = dy))
    score_only(suppressWarnings(sim_fun(p)), crit, to_age, unit)
  }

  tab <- de_best_per_k(obj, ages, lo, hi, NP, itermax, de_seed,
                       weight_fun = function(k) x_weight_at_m(par, k),
                       lo_comb = lo_comb, hi_comb = hi_comb)
  names(tab)[names(tab) == "value"] <- "score"
  tab <- flag_bounds(tab, par, lo, hi, lo_comb, hi_comb)

  list(best_per_k = tab, best = tab[which.max(tab$score), ],
       theory = g0[c("deltaX_th", "deltaY_th")])
}
