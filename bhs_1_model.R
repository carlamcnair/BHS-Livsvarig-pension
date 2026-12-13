# -----------------------------------------------------------------------------
# Theme for plots
# -----------------------------------------------------------------------------

theme_thesis <- function(base = 11, family = "serif") {
  theme_light(base_size = base, base_family = family) +
    theme(
      text             = element_text(size = base, family = family),
      axis.text        = element_text(size = base - 1, color = "grey20"),
      axis.title       = element_text(size = base),
      plot.title       = element_text(size = base + 2, face = "plain"),
      plot.subtitle    = element_text(size = base),
      legend.text      = element_text(size = base),
      strip.text       = element_text(size = base, color = "grey20", face = "plain"),
      strip.background = element_rect(fill = colors_complementary[5], color = NA),
      legend.position  = "bottom"
    )
}

# -----------------------------------------------------------------------------
# 1. Mortality
# -----------------------------------------------------------------------------

make_cohort_mort <- function(mort_df, t_ref, age_ref, interpolate = FALSE,
                             log_scale = TRUE, node_offset = 0.5) {
  M    <- as.matrix(mort_df[, -1])
  ages <- as.integer(mort_df[[1]])
  yrs  <- as.integer(colnames(M))
  nA <- length(ages); nY <- length(yrs)
  stopifnot(all(diff(ages) == 1), all(diff(yrs) == 1))  
  
  j0 <- match(t_ref, yrs)
  if (is.na(j0) || !(age_ref %in% ages))
    stop("t_ref or age_ref not found in the mortality table")
  
  if (!interpolate) {
    j <- pmin(pmax(j0 + (ages - age_ref), 1), nY)
    mu_by_age <- M[cbind(seq_len(nA), j)]
    a_min <- ages[1]; a_max <- ages[nA]
    return(function(x)
      mu_by_age[pmin(pmax(floor(x + 1e-9), a_min), a_max) - a_min + 1])
  }
  
  stopifnot(nA >= 2, nY >= 2)
  if (log_scale) {
    if (any(M <= 0)) stop("log interpolation needs strictly positive rates")
    L <- log(M)
  } else L <- M
  
  function(x) {
    y  <- t_ref + (x - age_ref)                        
    u  <- pmin(pmax(x - node_offset - ages[1] + 1, 1), nA)
    v  <- pmin(pmax(y - node_offset - yrs[1]  + 1, 1), nY)
    i0 <- pmin(floor(u), nA - 1); fu <- u - i0
    j1 <- pmin(floor(v), nY - 1); fv <- v - j1
    val <- (1 - fu) * (1 - fv) * L[cbind(i0,     j1)]     +
      fu  * (1 - fv) * L[cbind(i0 + 1, j1)]     +
      (1 - fu) *      fv  * L[cbind(i0,     j1 + 1)] +
      fu  *      fv  * L[cbind(i0 + 1, j1 + 1)]
    if (log_scale) exp(val) else val
  }
}


# -----------------------------------------------------------------------------
# 2. Deterministic building blocks
# -----------------------------------------------------------------------------

premium_rate <- function(par, age) {
  if (is.function(par$p)) par$p(age) else rep_len(par$p, length(age))
}

premium_profile <- function(age, premium) {
  f <- stats::approxfun(age, premium, method = "constant", f = 0, rule = 2) 
  function(x) f(x + 1e-9)                     
}

K_annuity_certain <- function(tau_rem, i) {
  out <- numeric(length(tau_rem))
  pos <- tau_rem > 0
  out[pos] <- if (i == 0) tau_rem[pos] else (1 - (1 + i)^(-tau_rem[pos])) / log1p(i)
  out
}

annuity_backward <- function(lambda, f, dt) {
  N1 <- length(lambda)
  a  <- numeric(N1)
  for (j in (N1 - 1):1) a[j] <- f[j] * dt + exp(-lambda[j] * dt) * a[j + 1]
  a
}

bhs_setup <- function(par) {
  with(par, {
    N   <- round((n_age - age0) / dt)
    j_m <- round((m_age - age0) / dt)       
    j_k <- round((k_age - age0) / dt)       
    t   <- (0:N) * dt
    age <- age0 + t
    
    mu  <- mort(age)
    mus <- (1 - loading) * mu
    payout <- (0:N) >= j_m
    
    tau_rem <- ifelse(payout, pmax(tau - (t - t[j_m + 1]), 0), 0)
    K   <- K_annuity_certain(tau_rem, i)
    in_gop <- K > 0
    
    psi <- 1 + mus * K
    M   <- rep(1, N + 1)
    M[in_gop] <- 1 + mu[in_gop] * eps(age[in_gop]) * K[in_gop]^(1 - gamma)
    psit <- (psi / M)^(-1 / gamma)          # psi-tilde
    psib <- psit * psi                      # psi-bar
    
    # Theoretical annuity rates (Khemka et al. 2024)
    deltaX_th <- rho / gamma + (1 - 1 / gamma) * (alpha - 0.5 * gamma * sigma^2)
    deltaY_th <- rho / gamma + (1 - 1 / gamma) * r
    
    deltaX <- if (is.null(par$delta_x)) deltaX_th else par$delta_x
    deltaY <- if (is.null(par$delta_y)) deltaY_th else par$delta_y
    
    muC <- mu / gamma + (1 - 1 / gamma) * mus   # mu^X = mu^Y
    
    aX <- annuity_backward(deltaX + muC, psib, dt)
    aY <- annuity_backward(deltaY + muC, psi^(1 - 1 / gamma), dt)
    
    cred <- if (credits_pre_ret) mus else ifelse(payout, mus, 0)
    
    if (gamma > (alpha - r) / sigma^2)
      warning(sprintf("gamma = %.2f > (alpha-r)/sigma^2 = %.2f: BHS is not optimal (constraint not binding).",
                      gamma, (alpha - r) / sigma^2))
    
    list(N = N, j_m = j_m, j_k = j_k, t = t, age = age, mu = mu, mus = mus,
         tau_rem = tau_rem, K = K, in_gop = in_gop, psi = psi, M = M,
         psit = psit, psib = psib, deltaX = deltaX, deltaY = deltaY,
         deltaX_th = deltaX_th, deltaY_th = deltaY_th,
         muC = muC, aX = aX, aY = aY, cred = cred)
  })
}

run_Y <- function(grid, par) {
  N <- grid$N 
  dt <- par$dt
  Y <- numeric(N + 1)
  bB <- numeric(N + 1)
  pr <- premium_rate(par, grid$age) * dt          
  for (j in 1:N) {
    jj  <- j - 1
    inY <- if (jj >= grid$j_k && jj < grid$j_m) pr[j] else 0   
    if (jj >= grid$j_m) bB[j] <- grid$psi[j]^(-1 / par$gamma) * Y[j] / grid$aY[j]
    psiY <- if (is.null(grid$psi_Y)) grid$psi else grid$psi_Y
    Y[j + 1] <- max(Y[j] + inY - psiY[j] * bB[j] * dt, 0) * exp((par$r + grid$cred[j]) * dt)
  }
  list(Y = Y, bB = bB)
}


# -----------------------------------------------------------------------------
# 3. Monte Carlo simulation
# -----------------------------------------------------------------------------

draw_shocks <- function(par, N) {
  set.seed(par$seed)
  S <- par$n_paths
  list(dW = matrix(rnorm(S * N, sd = sqrt(par$dt)), S, N),
       E  = rexp(S))
}

simulate_bhs <- function(par, grid = bhs_setup(par),
                         condition_on_retirement = TRUE) {
  N <- grid$N; dt <- par$dt; S <- par$n_paths
  stopifnot(grid$j_k <= grid$j_m)                  
  
  sh <- if (is.null(par$shocks)) draw_shocks(par, N) else par$shocks     
  stopifnot(identical(dim(sh$dW), c(as.integer(S), as.integer(N))))
  dW <- sh$dW
  
  yy <- run_Y(grid, par)
  
  psiX <- if (is.null(grid$psi_X)) grid$psi else grid$psi_X                       
  KX   <- if (is.null(grid$K_X))   grid$K   else grid$K_X                        
  KY   <- if (is.null(grid$K_Y))   grid$K   else grid$K_Y                         
  
  jj    <- 0:(N - 1)
  inX   <- ifelse(jj < grid$j_k, premium_rate(par, grid$age[1:N]) * dt, 0)      
  wdr   <- ifelse(jj >= grid$j_m, grid$psit[1:N] / grid$aX[1:N], 0)             
  keep  <- pmax(1 - psiX[1:N] * wdr * dt, 0)                                     
  drift <- (par$alpha + grid$cred[1:N] - 0.5 * par$sigma^2) * dt
  
  X <- matrix(0, S, N + 1)
  for (j in 1:N)
    X[, j + 1] <- (X[, j] + inX[j]) * keep[j] * exp(drift[j] + par$sigma * dW[, j])
  
  # Withdrawals, consumption, wealth
  aB  <- X  * rep(c(wdr, 0), each = S)             
  cB  <- aB + rep(yy$bB, each = S)
  Z   <- X  + rep(yy$Y,  each = S)
  Zd  <- aB * rep(KX, each = S) + rep(yy$bB * KY, each = S)   
  piB <- X / Z                                     
  piB[Z <= 0] <- NA
  

  H <- c(0, cumsum(grid$mu[1:N] * dt))
  E <- sh$E
  if (condition_on_retirement) E <- E + H[grid$j_m + 1]
  d_idx      <- findInterval(E, H)                
  alive_at_n <- d_idx > N
  pre <- (d_idx - 1) < grid$j_m
  gop <- !pre & !alive_at_n & grid$in_gop[pmin(d_idx, N + 1)]
  bequest <- numeric(S)
  bequest[pre] <- Z[cbind(which(pre), d_idx[pre])]
  bequest[gop] <- Zd[cbind(which(gop), d_idx[gop])]
  
  death_age <- grid$age[pmin(d_idx, N + 1)]
  death_age[alive_at_n] <- NA
  
  list(par = par, grid = grid, X = X, Y = yy$Y, Z = Z,
       aB = aB, bB = yy$bB, cB = cB, Zd = Zd, piB = piB, dW = dW,
       death_age = death_age, death_in_gop = gop, bequest = bequest)
}


# -----------------------------------------------------------------------------
# 4. Expected utility and CEC
# -----------------------------------------------------------------------------

expected_utility <- function(sim) {
  g <- sim$grid; par <- sim$par; dt <- par$dt; gam <- par$gamma
  u <-  function(x) x^(1 - gam) / (1 - gam)
  j <- (g$j_m + 1):g$N                                  
  S <- exp(-cumsum(c(0, g$mu[j[-length(j)]] * dt)))     
  w <- exp(-par$rho * (g$t[j] - g$t[j[1]])) * S * dt
  
  Uc <- colMeans(u(sim$cB[, j, drop = FALSE]))
  Ub <- numeric(length(j))
  eps_t <- par$eps(g$age[j])
  gop <- g$in_gop[j] & eps_t > 0
  if (any(gop))
    Ub[gop] <- eps_t[gop] * colMeans(u(sim$Zd[, j[gop], drop = FALSE]))
  
  V <- sum(w * (Uc + g$mu[j] * Ub))
  A <- sum(w)
  cec <- ((1 - gam) * V / A)^(1 / (1 - gam))
  c(EU = V, CEC = cec)
}

evaluate_bhs <- function(par) {
  expected_utility(suppressWarnings(simulate_bhs(par)))
}


# -----------------------------------------------------------------------------------
# 5. Payout alternative: BHS in the savings phase, simple annuity in the payout phase
# -----------------------------------------------------------------------------------

annuity_grid <- function(par, grid = suppressWarnings(bhs_setup(par))) {
  dX <- if (is.null(par$delta_x)) par$i else par$delta_x
  dY <- if (is.null(par$delta_y)) par$i else par$delta_y
  N  <- grid$N
  
  after_gop <- as.numeric((0:N) >= grid$j_m & grid$tau_rem < 1e-9)
  in_g      <- as.numeric(grid$tau_rem > 0)            
  pre_ret   <- (0:N) < grid$j_m
  
  # Guarantee valued at each account's own rate (no mortality), same recursion as the rest
  K_X <- annuity_backward(rep(dX, N + 1), in_g, par$dt); K_X[pre_ret] <- 0
  K_Y <- annuity_backward(rep(dY, N + 1), in_g, par$dt); K_Y[pre_ret] <- 0
  
  A_X <- K_X + annuity_backward(dX + grid$mus, after_gop, par$dt)
  A_Y <- K_Y + annuity_backward(dY + grid$mus, after_gop, par$dt)
  
  grid$aX     <- grid$psit * A_X
  grid$aY     <- grid$psi^(-1 / par$gamma) * A_Y
  grid$deltaX <- dX; grid$deltaY <- dY
  grid$A_X    <- A_X; grid$A_Y <- A_Y
  grid$K_X    <- K_X; grid$K_Y <- K_Y
  grid$psi_X  <- 1 + grid$mus * K_X                    
  grid$psi_Y  <- 1 + grid$mus * K_Y
  grid
}

simulate_bhs_annuity <- function(par, ...) {
  simulate_bhs(par, grid = annuity_grid(par), ...)
}


# -----------------------------------------------------------------------------
# 6. Accuracy and validation
# -----------------------------------------------------------------------------


check_closed_form <- function(sim, verbose = TRUE) {
  g <- sim$grid; par <- sim$par; dt <- par$dt
  idx <- (g$j_m + 1):g$N                  
  i0  <- g$j_m + 1
  L   <- length(idx)
  
  drift_b <- par$r + g$cred - g$deltaY - g$muC
  b_cf <- sim$bB[i0] * (g$psi[idx] / g$psi[i0])^(-1 / par$gamma) *
    exp(c(0, cumsum(drift_b[idx[-L]] * dt)))
  err_b <- max(abs(b_cf / sim$bB[idx] - 1))
  
  drift_a <- par$alpha + g$cred - g$deltaX - g$muC - 0.5 * par$sigma^2
  incr <- sweep(par$sigma * sim$dW[, idx[-L], drop = FALSE], 2,
                drift_a[idx[-L]] * dt, "+")
  cumlog <- cbind(0, t(apply(incr, 1, cumsum)))
  a_cf <- sweep(exp(cumlog) * sim$aB[, i0], 2, g$psit[idx] / g$psit[i0], "*")
  ok <- sim$aB[, idx] > 0
  err_a <- max(abs(a_cf[ok] / sim$aB[, idx][ok] - 1))
  
  disc  <- exp(-cumsum(c(0, (par$r + g$cred[idx[-L]]) * dt)))
  g_B_m <- sum(disc * g$psi[idx] * sim$bB[idx] * dt)
  
  gop_cols <- which(g$in_gop)
  neg_sar  <- if (length(gop_cols)) mean(sim$Z[, gop_cols] < sim$Zd[, gop_cols]) else NA
  
  out <- data.frame(max_err_b = err_b, max_err_a = err_a,
                    Y_at_n = sim$Y[g$N + 1], max_X_at_n = max(sim$X[, g$N + 1]),
                    Y_at_m = sim$Y[i0], g_B_at_m = g_B_m,
                    share_Z_below_Zd = neg_sar)
  if (verbose) print(out)
  invisible(out)
}


# -----------------------------------------------------------------------------
# 7. Summaries 
# -----------------------------------------------------------------------------

yearly_cols <- function(sim, from_age = sim$par$age0, to_age = sim$par$n_age - 1) {
  g <- sim$grid
  which(abs(g$age - round(g$age)) < 1e-9 & g$age >= from_age & g$age <= to_age)
}

tidy_quantiles <- function(sim, scenario,
                           vars  = c(cB = "c_B", aB = "a_B", X = "X", Z = "Z", piB = "pi_B"),
                           probs = c(.05, .10, .25, .5, .75, .90, .95)) {
  cols <- yearly_cols(sim)
  ages <- sim$grid$age[cols]
  out <- lapply(names(vars), function(v) {
    m <- sim[[v]][, cols, drop = FALSE]
    q <- t(apply(m, 2, quantile, probs = probs, na.rm = TRUE))
    colnames(q) <- paste0("q", sprintf("%02d", round(100 * probs)))
    data.frame(scenario = scenario, variable = vars[[v]], age = ages,
               phase = ifelse(ages < sim$par$m_age, "savings", "payout"),
               q, mean = colMeans(m, na.rm = TRUE), row.names = NULL)
  })
  do.call(rbind, out)
}

tidy_deterministic <- function(sim, scenario) {
  g <- sim$grid
  cols <- yearly_cols(sim)
  data.frame(scenario = scenario, age = g$age[cols],
             mu = g$mu[cols], mu_star = g$mus[cols],
             tau_remaining = g$tau_rem[cols], K = g$K[cols], in_gop = g$in_gop[cols],
             psi = g$psi[cols], psi_tilde = g$psit[cols], psi_bar = g$psib[cols],
             a_X = g$aX[cols], a_Y = g$aY[cols],
             Y = sim$Y[cols], b_B = sim$bB[cols], row.names = NULL)
}

tidy_paths <- function(sim, scenario, var = "cB", n = 30,
                       from_age = sim$par$m_age) {
  cols <- yearly_cols(sim, from_age)
  ids  <- seq_len(min(n, nrow(sim[[var]])))
  data.frame(scenario = scenario,
             path  = rep(ids, times = length(cols)),
             age   = rep(sim$grid$age[cols], each = length(ids)),
             value = as.vector(sim[[var]][ids, cols]))
}

tidy_bequest <- function(sim, scenario) {
  data.frame(scenario = scenario, customer = seq_along(sim$bequest),
             death_age = sim$death_age, died_in_gop = sim$death_in_gop,
             bequest = sim$bequest)
}

summarise_scenario <- function(sim, scenario) {
  g <- sim$grid; p <- sim$par
  i_m   <- g$j_m + 1
  i_end <- min(round((p$m_age + p$tau - p$age0) / p$dt) + 1, g$N)
  eu    <- expected_utility(sim)
  died  <- sim$death_in_gop
  cbind(
    data.frame(scenario = scenario, gamma = p$gamma, switch_age = p$k_age,
               gop_years = p$tau,
               CEC = unname(eu["CEC"]),
               b_B_at_m = sim$bB[i_m],
               median_c_at_m = median(sim$cB[, i_m]),
               median_c_at_gop_end = median(sim$cB[, i_end]),
               p_death_in_gop = mean(died),
               mean_bequest_if_death_in_gop = if (any(died)) mean(sim$bequest[died]) else NA),
    check_closed_form(sim, verbose = FALSE)
  )
}

run_scenario <- function(par, scenario, n_example_paths = 30) {
  sim <- simulate_bhs(par)
  list(summary       = summarise_scenario(sim, scenario),
       quantiles     = tidy_quantiles(sim, scenario),
       deterministic = tidy_deterministic(sim, scenario),
       paths         = tidy_paths(sim, scenario, n = n_example_paths),
       bequest       = tidy_bequest(sim, scenario))
}
