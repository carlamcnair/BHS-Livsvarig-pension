# -----------------------------------------------------------------------------
# 1. Optimal benchmark by backward recursion
# -----------------------------------------------------------------------------

gauss_hermite_normal <- function(n) {
  i <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- sqrt(i / 2)
  J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  x <- sqrt(2) * e$values
  w <- e$vectors[1, ]^2
  o <- order(x)
  list(x = x[o], w = w[o] / sum(w))
}


interp_grid <- function(zg, v, x, extrap = c("scale", "const")) {
  extrap <- match.arg(extrap)
  n   <- length(zg)
  i   <- findInterval(x, zg, all.inside = TRUE)
  out <- v[i] + (v[i + 1] - v[i]) * (x - zg[i]) / (zg[i + 1] - zg[i])
  big <- !is.na(x) & x > zg[n]
  if (any(big)) out[big] <- if (extrap == "scale") v[n] * x[big] / zg[n] else v[n]
  out
}

solve_dp <- function(par, grid = suppressWarnings(bhs_setup(par)),
                     n_z = 200,     
                     n_pi = 41,     
                     n_q = 9,       # Gauss-Hermite nodes
                     n_f = 60,      # coarse withdrawal-share grid, refined by golden section
                     gs_iter = 25,
                     z_max = 30 * max(premium_rate(par, par$age0:par$m_age)) * (par$m_age - par$age0)) {
  gam <- par$gamma
  if (abs(gam - 1) < 1e-8) stop("solve_dp: gamma = 1 (log utility) is not implemented.")
  N <- grid$N; j_m <- grid$j_m; dt <- par$dt
  stopifnot(j_m < N)
  
  u      <- function(x)   x^(1 - gam) / (1 - gam)
  V_of   <- function(Phi) Phi^(1 - gam) / (1 - gam)
  Phi_of <- function(V)   ((1 - gam) * V)^(1 / (1 - gam))
  V_zero <- if (gam > 1) -Inf else 0              
  
  zg  <- c(0, exp(seq(0, log(z_max), length.out = n_z - 1)))
  gh  <- gauss_hermite_normal(n_q)
  pig <- seq(0, 1, length.out = n_pi); h <- pig[2] - pig[1]
  fc  <- c(0, exp(seq(log(1e-5), 0, length.out = n_f - 1)))   # coarse withdrawal shares
  gr  <- (sqrt(5) - 1) / 2
  rows <- seq_len(n_z)
  
  Phis   <- matrix(0, N + 1, n_z)
  pi_pol <- matrix(0, N, n_z)
  f_pol  <- matrix(0, N, n_z)
  Phi_next <- NULL
  
  for (jj in (N - 1):0) {
    ix   <- jj + 1
    psi  <- grid$psi[ix]; M <- grid$M[ix]; mu <- grid$mu[ix]; cred <- grid$cred[ix]
    beta <- exp(-(par$rho + mu) * dt)
    pay  <- jj >= j_m
    
    # Last step: nothing left to save for, pay everything out
    if (jj == N - 1) {
      Phi <- Phi_of(M * dt * u(zg / (psi * dt))); Phi[1] <- 0
      Phis[ix, ] <- Phi; f_pol[ix, ] <- 1; pi_pol[ix, ] <- 0
      Phi_next <- Phi
      next
    }
    
    Re <- exp((par$alpha + cred - 0.5 * par$sigma^2) * dt + par$sigma * sqrt(dt) * gh$x)
    Rf <- exp((par$r + cred) * dt)
    Rm <- outer(pig, Re) + (1 - pig) * Rf                      # n_pi x n_q gross returns
    yn <- outer(zg, as.vector(Rm))                             # n_z x (n_pi n_q)
    Vn <- array(V_of(interp_grid(zg, Phi_next, as.vector(yn))), c(n_z, n_pi, n_q))
    EV <- rowSums(Vn * rep(gh$w, each = n_z * n_pi), dims = 2) # n_z x n_pi
    EV[is.nan(EV)] <- -Inf
    ib   <- max.col(EV, ties.method = "first")
    Wv   <- EV[cbind(rows, ib)]
    pi_s <- pig[ib]
    
    # Parabolic refinement of the equity share around the grid optimum
    ii  <- pmin(pmax(ib, 2), n_pi - 1)
    fm  <- EV[cbind(rows, ii - 1)]; f0 <- EV[cbind(rows, ii)]; fp <- EV[cbind(rows, ii + 1)]
    den <- fm - 2 * f0 + fp
    shift <- 0.5 * h * (fm - fp) / den
    ok <- ib > 1 & ib < n_pi & is.finite(shift) & den < 0
    ok[is.na(ok)] <- FALSE
    ok <- ok & abs(shift) <= h
    if (any(ok)) {
      pi_r <- ifelse(ok, pmin(pmax(pig[ii] + shift, 0), 1), pi_s)
      Rn   <- outer(pi_r, Re) + (1 - pi_r) * Rf                # n_z x n_q
      Vr   <- rowSums(matrix(V_of(interp_grid(zg, Phi_next, as.vector(zg * Rn))), n_z, n_q) *
                        rep(gh$w, each = n_z))
      better <- ok & is.finite(Vr) & Vr > Wv
      better[is.na(better)] <- FALSE
      pi_s[better] <- pi_r[better]
      Wv[better]   <- Vr[better]
    }
    pi_pol[ix, ] <- pi_s
    Psi <- Phi_of(Wv)                                          
    
    if (pay) {
      obj <- function(z, f) {
        o <- M * dt * u(z * f / (psi * dt)) +
          beta * V_of(interp_grid(zg, Psi, z * (1 - f)))
        o[is.nan(o)] <- -Inf
        o
      }
      zz <- zg[-1]; nz1 <- length(zz)
      O   <- matrix(obj(rep(zz, times = n_f), rep(fc, each = nz1)), nz1, n_f)
      ib2 <- max.col(O, ties.method = "first")
      a <- fc[pmax(ib2 - 1, 1)]; b <- fc[pmin(ib2 + 1, n_f)]
      x1 <- b - gr * (b - a); x2 <- a + gr * (b - a)
      f1 <- obj(zz, x1);      f2 <- obj(zz, x2)
      for (it in seq_len(gs_iter)) {
        left <- f1 > f2                                       
        b <- ifelse(left, x2, b); a <- ifelse(left, a, x1)
        x1 <- b - gr * (b - a); x2 <- a + gr * (b - a)
        f1 <- obj(zz, x1);      f2 <- obj(zz, x2)
      }
      fb <- 0.5 * (a + b); Vb <- obj(zz, fb)
      Vc <- O[cbind(seq_len(nz1), ib2)]
      use <- Vc > Vb
      fb[use] <- fc[ib2][use]; Vb[use] <- Vc[use]
      f_pol[ix, ] <- c(fb[1], fb)
      Phi <- Phi_of(c(V_zero, Vb)); Phi[1] <- 0
    } else {
  
      Phi <- Phi_of(V_of(interp_grid(zg, Psi, zg + premium_rate(par, grid$age[ix]) * dt)))
    }
    Phis[ix, ] <- Phi
    Phi_next   <- Phi
  }
  
  list(zg = zg, Phis = Phis, pi_pol = pi_pol, f_pol = f_pol, grid = grid,
       settings = list(n_z = n_z, n_pi = n_pi, n_q = n_q, n_f = n_f, z_max = z_max))
}


simulate_dp <- function(par, sol, grid = sol$grid) {
  N <- grid$N; dt <- par$dt; S <- par$n_paths; j_m <- grid$j_m; zg <- sol$zg
  sh <- if (is.null(par$shocks)) draw_shocks(par, N) else par$shocks
  stopifnot(identical(dim(sh$dW), c(as.integer(S), as.integer(N))))
  dW <- sh$dW
  
  Z   <- matrix(0, S, N + 1)
  cB  <- matrix(0, S, N + 1)
  piB <- matrix(NA_real_, S, N + 1)
  for (jj in 0:(N - 1)) {
    ix <- jj + 1
    z  <- Z[, ix]
    if (jj >= j_m) {
      f <- interp_grid(zg, sol$f_pol[ix, ], z, extrap = "const")
      cB[, ix] <- f * z / (grid$psi[ix] * dt)
      y <- z * (1 - f)
    } else {
      y <- z + premium_rate(par, grid$age[ix]) * dt
    }
    pi <- interp_grid(zg, sol$pi_pol[ix, ], y, extrap = "const")
    piB[, ix] <- pi
    Z[, ix + 1] <- y * (pi * exp((par$alpha + grid$cred[ix] - 0.5 * par$sigma^2) * dt +
                                   par$sigma * dW[, ix]) +
                          (1 - pi) * exp((par$r + grid$cred[ix]) * dt))
  }
  Zd <- cB * rep(grid$K, each = S)
  list(par = par, grid = grid, Z = Z, cB = cB, Zd = Zd, piB = piB)
}

check_dp <- function(sim, sol, verbose = TRUE) {
  g <- sim$grid; par <- sim$par; gam <- par$gamma
  i_m <- g$j_m + 1
  Vm  <- interp_grid(sol$zg, sol$Phis[i_m, ], sim$Z[, i_m])^(1 - gam) / (1 - gam)
  eu_sim <- expected_utility(sim)[["EU"]]
  out <- data.frame(EU_simulated      = eu_sim,
                    EU_value_function = mean(Vm),
                    rel_diff          = mean(Vm) / eu_sim - 1,
                    share_Z_above_grid = mean(sim$Z > max(sol$zg)),
                    median_pi_at_m    = median(sim$piB[, i_m]),
                    pi_merton         = min((par$alpha - par$r) / (gam * par$sigma^2), 1))
  if (verbose) print(out)
  invisible(out)
}


cec_dp <- function(par, ..., return_all = FALSE) {
  grid <- suppressWarnings(bhs_setup(par))
  sol  <- solve_dp(par, grid, ...)
  sim  <- simulate_dp(par, sol, grid)
  eu   <- expected_utility(sim)
  if (return_all) return(list(eu = eu, sol = sol, sim = sim, check = check_dp(sim, sol, verbose = FALSE)))
  eu
}


# -----------------------------------------------------------------------------
# 2. Optimal benchmark by backward recursion with DEoptim (Used for validation)
# -----------------------------------------------------------------------------

solve_dp_de <- function(par, grid = suppressWarnings(bhs_setup(par)),
                        n_z = 60, n_q = 9,
                        NP = 16, itermax = 25, de_seed = 1, n_cores = 1,
                        z_max = 30 * max(premium_rate(par, par$age0:par$m_age)) * (par$m_age - par$age0)) {
  gam <- par$gamma
  if (abs(gam - 1) < 1e-8) stop("solve_dp_de: gamma = 1 (log utility) is not implemented.")
  N <- grid$N; j_m <- grid$j_m; dt <- par$dt
  stopifnot(j_m < N)
  
  u      <- function(x)   x^(1 - gam) / (1 - gam)
  V_of   <- function(Phi) Phi^(1 - gam) / (1 - gam)
  Phi_of <- function(V)   ((1 - gam) * V)^(1 / (1 - gam))
  V_zero <- if (gam > 1) -Inf else 0               
  
  zg   <- c(0, exp(seq(0, log(z_max), length.out = n_z - 1)))
  gh   <- gauss_hermite_normal(n_q)
  f_lo <- 1e-6                                     
  nodes <- 2:n_z                                   
  
  cores <- if (.Platform$OS.type == "windows") 1L else as.integer(n_cores)
  pmap <- function(X, FUN) {
    out <- if (cores > 1L) parallel::mclapply(X, FUN, mc.cores = cores) else lapply(X, FUN)
    if (any(vapply(out, inherits, logical(1), what = "try-error")))
      stop("a DEoptim worker failed")
    out
  }
  
  Phis   <- matrix(0, N + 1, n_z)
  pi_pol <- matrix(0, N, n_z)
  f_pol  <- matrix(0, N, n_z)
  Phi_next <- NULL
  
  for (jj in (N - 1):0) {
    ix   <- jj + 1
    psi  <- grid$psi[ix]; M <- grid$M[ix]; mu <- grid$mu[ix]; cred <- grid$cred[ix]
    beta <- exp(-(par$rho + mu) * dt)
    pay  <- jj >= j_m
    
    # Last step: nothing left to save for, pay everything out
    if (jj == N - 1) {
      Phi <- Phi_of(M * dt * u(zg / (psi * dt))); Phi[1] <- 0
      Phis[ix, ] <- Phi; f_pol[ix, ] <- 1; pi_pol[ix, ] <- 0
      Phi_next <- Phi
      next
    }
    
    Re <- exp((par$alpha + cred - 0.5 * par$sigma^2) * dt + par$sigma * sqrt(dt) * gh$x)
    Rf <- exp((par$r + cred) * dt)
    s1 <- pmap(nodes, function(a) {
      y <- zg[a]
      obj <- function(p) de_loss(sum(gh$w * V_of(interp_grid(zg, Phi_next,
                                                             y * (p * Re + (1 - p) * Rf)))))
      o <- de_minimise(obj, 0, 1, NP, itermax, de_seed + jj * 100000 + a * 10 + 1)
      c(pi = o$par, W = -o$value)
    })
    Wv   <- c(V_zero, vapply(s1, function(r) r[["W"]],  numeric(1)))
    pi_s <- c(0,      vapply(s1, function(r) r[["pi"]], numeric(1)))
    pi_pol[ix, ] <- pi_s
    Psi <- Phi_of(Wv)                                          
    
    if (pay) {
      s2 <- pmap(nodes, function(a) {
        z <- zg[a]
        obj <- function(f) de_loss(M * dt * u(z * f / (psi * dt)) +
                                     beta * V_of(interp_grid(zg, Psi, z * (1 - f))))
        o <- de_minimise(obj, f_lo, 1, NP, itermax, de_seed + jj * 100000 + a * 10 + 2)
        c(f = o$par, V = -o$value)
      })
      fb <- vapply(s2, function(r) r[["f"]], numeric(1))
      Vb <- vapply(s2, function(r) r[["V"]], numeric(1))
      f_pol[ix, ] <- c(fb[1], fb)
      Phi <- Phi_of(c(V_zero, Vb)); Phi[1] <- 0
    } else {
      Phi <- Phi_of(V_of(interp_grid(zg, Psi, zg + premium_rate(par, grid$age[ix]) * dt)))
    }
    Phis[ix, ] <- Phi
    Phi_next   <- Phi
  }
  
  list(zg = zg, Phis = Phis, pi_pol = pi_pol, f_pol = f_pol, grid = grid,
       settings = list(n_z = n_z, n_q = n_q, NP = NP, itermax = itermax, z_max = z_max))
}


cec_dp_de <- function(par, ..., return_all = FALSE) {
  grid <- suppressWarnings(bhs_setup(par))
  sol  <- solve_dp_de(par, grid, ...)
  sim  <- simulate_dp(par, sol, grid)
  eu   <- expected_utility(sim)
  if (return_all) return(list(eu = eu, sol = sol, sim = sim,
                              check = check_dp(sim, sol, verbose = FALSE)))
  eu
}
