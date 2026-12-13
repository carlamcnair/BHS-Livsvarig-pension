
# -----------------------------------------------------------------------------
# 1. Helper functions for optimizer
# -----------------------------------------------------------------------------

floor_at_retirement <- function(par) {
  g <- suppressWarnings(bhs_setup(par))
  run_Y(g, par)$bB[g$j_m + 1]
}

switch_table <- function(par, est) {
  par <- modifyList(par, list(delta_x = NULL, delta_y = NULL))   # start from theory
  sw  <- est$best_per_k
  sw$b_B_at_m <- mapply(function(k, dy)
    floor_at_retirement(modifyList(par, list(k_age = k, delta_y = dy))),
    sw$k_age, sw$delta_y)
  sw$b_B_at_m_theory <- sapply(sw$k_age, function(k)
    floor_at_retirement(modifyList(par, list(k_age = k))))
  sw
}

# -----------------------------------------------------------------------------
# 2. DEoptim versions of the optimizers
# -----------------------------------------------------------------------------

with_local_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  expr
}

de_loss <- function(v) if (is.finite(v)) -v else 1e100


de_minimise <- function(fn, lower, upper, NP = 20, itermax = 60, seed = 1,
                        reltol = 1e-6, steptol = 25, ...) {
  
  out <- with_local_seed(seed,
                         DEoptim::DEoptim(fn, lower = lower, upper = upper,
                                          control = DEoptim::DEoptim.control(
                                            NP = NP, itermax = itermax,
                                            reltol = reltol, steptol = steptol,
                                            trace = FALSE, ...)))
  list(par = unname(out$optim$bestmem), value = unname(out$optim$bestval))
}

x_weight_at_m <- function(par, k, sim_fun = simulate_bhs) {
  p <- modifyList(par, list(k_age = k, delta_x = NULL, delta_y = NULL))
  s <- suppressWarnings(sim_fun(p))
  i <- s$grid$j_m + 1
  mean(s$X[, i]) / mean(s$Z[, i])
}

de_best_per_k <- function(obj, ages, lo, hi, NP, itermax, seed,
                          weight_fun = NULL, lo_comb = lo, hi_comb = hi, ...) {
  rows <- lapply(ages, function(k) {
    w <- if (is.null(weight_fun)) NA_real_ else weight_fun(k)
    
    to_dy <- function(dx, dc) {
      if (is.na(w)) dc                          
      else if (w > 1 - 1e-8) dc                 
      else (dc - w * dx) / (1 - w)
    }
    
    o <- de_minimise(function(x) de_loss(obj(k, x[1], to_dy(x[1], x[2]))),
                     lower = c(lo, lo_comb), upper = c(hi, hi_comb),
                     NP = NP, itermax = itermax, seed = seed + k, ...)
    
    data.frame(k_age = k, delta_x = o$par[1],
               delta_y = to_dy(o$par[1], o$par[2]),
               delta_comb = o$par[2], x_weight_m = w, value = -o$value)
  })
  do.call(rbind, rows)
}

flag_bounds <- function(tab, par, lo, hi, lo_comb = lo, hi_comb = hi) {
  tol_x <- 0.01 * (hi - lo)
  tol_c <- 0.01 * (hi_comb - lo_comb)
  
  tab$delta_x_at_bound <- tab$k_age > par$age0 &
    (tab$delta_x < lo + tol_x | tab$delta_x > hi - tol_x)
  
  tab$comb_at_bound <- tab$k_age < par$m_age & !is.na(tab$delta_comb) &
    (tab$delta_comb < lo_comb + tol_c | tab$delta_comb > hi_comb - tol_c)
  
  tab$comb_at_lower <- tab$k_age < par$m_age & !is.na(tab$delta_comb) &
    tab$delta_comb < lo_comb + tol_c
  tab
}


# ----------------------------------------------------------------------------------------
# 3. CEC optimizer: switch age and annuity rates (DEoptim version of estimate_bhs_params)
# ----------------------------------------------------------------------------------------

estimate_bhs_params_de <- function(par, ages = par$age0:par$m_age,
                                   lo = -0.04, hi = 0.08, n_paths = 10000,
                                   NP = 20, itermax = 60, de_seed = 1,
                                   sim_fun = simulate_bhs, ...) {
  par <- modifyList(par, list(n_paths = n_paths))
  g0  <- suppressWarnings(bhs_setup(par))
  par$shocks <- draw_shocks(par, g0$N)
  
  ev  <- function(k, dx, dy)
    expected_utility(suppressWarnings(
      sim_fun(modifyList(par, list(k_age = k, delta_x = dx, delta_y = dy)))))
  obj <- function(k, dx, dy) ev(k, dx, dy)[["EU"]]
  
  tab <- de_best_per_k(obj, ages, lo, hi, NP, itermax, de_seed, ...)
  names(tab)[names(tab) == "value"] <- "EU"
  tab$CEC <- mapply(function(k, dx, dy) ev(k, dx, dy)[["CEC"]],
                    tab$k_age, tab$delta_x, tab$delta_y)
  tab <- flag_bounds(tab, par, lo, hi)
  
  list(best_per_k = tab, best = tab[which.max(tab$EU), ],
       theory = g0[c("deltaX_th", "deltaY_th")])
}


estimate_two_stage_de <- function(par, width = 3, coarse_by = 5, n_paths = 10000, # Evaluates at every 5'th age
                                  lo = -0.04, hi = 0.08,
                                  coarse_NP = 10, coarse_itermax = 30,
                                  NP = 20, itermax = 30, de_seed = 1,
                                  sim_fun = simulate_bhs, ...) {
  a0 <- par$age0; m <- par$m_age
  coarse <- estimate_bhs_params_de(par, ages = unique(c(seq(a0, m, by = coarse_by), m)),
                                   lo = lo, hi = hi, n_paths = n_paths,
                                   NP = coarse_NP, itermax = coarse_itermax,
                                   de_seed = de_seed, sim_fun = sim_fun, ...)
  k0  <- coarse$best$k_age
  fine <- estimate_bhs_params_de(par,
                                 ages = unique(c(max(a0, k0 - width):min(m - 1, k0 + width), m)),
                                 lo = lo, hi = hi, n_paths = n_paths,
                                 NP = NP, itermax = itermax,
                                 de_seed = de_seed, sim_fun = sim_fun, ...)
  fine$coarse <- coarse$best_per_k
  fine
}
