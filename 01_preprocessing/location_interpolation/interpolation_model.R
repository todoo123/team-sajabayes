suppressPackageStartupMessages({
  library(Matrix)
  library(RSpectra)
})

# ============================================================
# 0) Helpers
# ============================================================

make_grid_adjacency <- function(nrow, ncol) {
  S <- nrow * ncol
  idx <- function(i, j) (i - 1) * ncol + j
  edges_i <- integer(0); edges_j <- integer(0)
  
  for (i in 1:nrow) for (j in 1:ncol) {
    s <- idx(i, j)
    nbr <- list(c(i - 1, j), c(i + 1, j), c(i, j - 1), c(i, j + 1))
    for (p in nbr) {
      ii <- p[1]; jj <- p[2]
      if (ii >= 1 && ii <= nrow && jj >= 1 && jj <= ncol) {
        r <- idx(ii, jj)
        edges_i <- c(edges_i, s)
        edges_j <- c(edges_j, r)
      }
    }
  }
  W <- sparseMatrix(i = edges_i, j = edges_j, x = 1, dims = c(S, S))
  W <- (W + t(W)) / 2
  diag(W) <- 0
  as(W, "dgCMatrix")
}

compute_rho_max <- function(W, eps = 1e-10) {
  d <- Matrix::rowSums(W)
  d_inv_sqrt <- 1 / sqrt(pmax(d, eps))
  Dm12 <- Diagonal(x = d_inv_sqrt)
  A <- Dm12 %*% W %*% Dm12
  lam <- RSpectra::eigs_sym(A, k = 1, which = "LA")$values[1]
  as.numeric(1 / lam)
}

logdet_spd <- function(Q) {
  ch <- Cholesky(Q, LDL = FALSE, perm = TRUE)
  L <- as(ch, "Matrix")
  2 * sum(log(diag(L)))
}

quadform <- function(Q, u) as.numeric(crossprod(u, Q %*% u))

log_nb_mu <- function(y, mu, kappa) {
  dnbinom(x = y, size = kappa, mu = mu, log = TRUE)
}

# log prior mass for event k at candidate j (centroid approx), up to constant
# log pi0_{ks} ∝ - dist2 / (2 sigma2)
logpi0_vec <- function(dist2_vec, sigma2) {
  -dist2_vec / (2 * sigma2)
}

# ============================================================
# 1) Simulation: event-first, learnable uncertainty in trajectory prior
# ============================================================
# ============================================================
# Utilities: grid adjacency + rho_max + cell mapping + uniform-in-cell
# ============================================================

make_grid_adjacency <- function(nrow, ncol, style = c("rook","queen")) {
  style <- match.arg(style)
  S <- nrow * ncol
  idx <- function(r, c) (r - 1) * ncol + c
  
  W <- Matrix::Matrix(0, nrow = S, ncol = S, sparse = TRUE)
  
  for (r in 1:nrow) for (c in 1:ncol) {
    s <- idx(r,c)
    nbrs <- list(
      c(r-1,c), c(r+1,c), c(r,c-1), c(r,c+1)
    )
    if (style == "queen") {
      nbrs <- c(nbrs,
                list(c(r-1,c-1), c(r-1,c+1), c(r+1,c-1), c(r+1,c+1)))
    }
    for (rc in nbrs) {
      rr <- rc[1]; cc <- rc[2]
      if (rr >= 1 && rr <= nrow && cc >= 1 && cc <= ncol) {
        t <- idx(rr,cc)
        W[s,t] <- 1
      }
    }
  }
  # make symmetric
  W <- (W + Matrix::t(W)) > 0
  W <- Matrix::Matrix(W*1, sparse = TRUE)
  W
}

compute_rho_max <- function(W) {
  # Proper CAR: Q_rho = D - rho W must be SPD.
  # Sufficient condition: rho < 1 / lambda_max( D^{-1/2} W D^{-1/2} )
  d <- Matrix::rowSums(W)
  if (any(d == 0)) stop("Isolated nodes exist: d_s = 0. Proper CAR needs connected graph or handle isolates.")
  Dm12 <- Matrix::Diagonal(x = 1 / sqrt(d))
  A <- Dm12 %*% W %*% Dm12
  ev <- suppressWarnings(RSpectra::eigs_sym(A, k = 1, which = "LA")$values)
  1 / as.numeric(ev)
}

cell_from_xy <- function(x, y, nrow, ncol) {
  # Grid cells are unit squares with centers at integer coords (c,r).
  # Cell (r,c) covers x in (c-0.5, c+0.5], y in (r-0.5, r+0.5]
  c <- pmin(pmax(floor(x + 0.5), 1), ncol)
  r <- pmin(pmax(floor(y + 0.5), 1), nrow)
  (r - 1) * ncol + c
}

coords_from_cell <- function(s, nrow, ncol) {
  r <- ((s - 1) %/% ncol) + 1
  c <- ((s - 1) %%  ncol) + 1
  cbind(x = c, y = r)
}

sample_uniform_in_cell <- function(s, nrow, ncol) {
  cen <- coords_from_cell(s, nrow, ncol) # (x_center, y_center)
  x <- runif(1, cen[1,1] - 0.5, cen[1,1] + 0.5)
  y <- runif(1, cen[1,2] - 0.5, cen[1,2] + 0.5)
  c(x,y)
}

# ============================================================
# Simulation: NB + proper CAR for cell counts, then event locations X_k
# and trajectory observation mu_k = X_k + N(0, sigma_k^2 I)
# Candidate set built from observed mu_k (NOT from true cell)
# ============================================================

simulate_nb_car_hybrid_event_dgp <- function(
    nrow = 10, ncol = 10,
    beta = 1.2,
    tau = 2.0,
    rho = 0.95,
    kappa = 15,
    hard_frac = 0.9,
    cand_radius = 1,               # Manhattan radius around mu_k-implied cell
    # uncertainty model truth
    alpha = -0.2,
    a = 0.7,
    b = 0.5,
    # uncertainty proxy generation
    dt_raw = NULL, dd_raw = NULL,  # optionally supply
    seed = 20260110,
    adj_style = c("rook","queen"),
    return_all_events = FALSE
) {
  set.seed(seed)
  adj_style <- match.arg(adj_style)
  
  # --- grid / adjacency
  W <- make_grid_adjacency(nrow, ncol, style = adj_style)
  S <- nrow * ncol
  x_cent <- coords_from_cell(1:S, nrow, ncol)  # centroids
  
  d <- Matrix::rowSums(W)
  D <- Matrix::Diagonal(x = d)
  rho_max <- compute_rho_max(W)
  if (rho >= rho_max) stop(sprintf("rho must be < rho_max (%.4f) for SPD proper CAR.", rho_max))
  
  # --- CAR latent field: u ~ N(0, (tau*(D-rhoW))^{-1})
  Qrho <- D - rho * W
  P <- tau * Qrho
  
  z <- rnorm(S)
  chP <- Matrix::Cholesky(P, LDL = FALSE, perm = TRUE)
  u <- as.numeric(Matrix::solve(chP, z))  # draws from N(0, P^{-1})
  
  # --- intensity surface
  Xmat <- matrix(1, S, 1)                 # intercept-only by default
  eta <- as.numeric(Xmat %*% beta + u)
  mu_s <- exp(eta)
  
  # --- cell counts
  y_true <- rnbinom(S, size = kappa, mu = mu_s)
  K <- sum(y_true)
  
  # --- expand to events: true cell labels
  C_true_all <- rep.int(1:S, times = y_true)
  if (K == 0) stop("All counts are zero under current settings; increase beta or decrease tau/kappa.")
  
  # --- generate continuous true locations X_k uniformly within true cell area
  X_true_all <- matrix(NA_real_, nrow = K, ncol = 2)
  for (k in 1:K) {
    X_true_all[k,] <- sample_uniform_in_cell(C_true_all[k], nrow, ncol)
  }
  
  # --- split hard vs latent events (hard: cell observed exactly)
  is_hard <- (rbinom(K, 1, hard_frac) == 1)
  hard_cells <- C_true_all[is_hard]
  
  lat_idx  <- which(!is_hard)
  lat_true <- C_true_all[lat_idx]
  X_lat_true <- X_true_all[lat_idx, , drop = FALSE]
  K_lat <- length(lat_true)
  
  # --- uncertainty proxies (standardized)
  if (K_lat > 0) {
    if (is.null(dt_raw)) dt_raw <- rnorm(K_lat, 0, 1)
    if (is.null(dd_raw)) dd_raw <- rnorm(K_lat, 0, 1)
    dt <- as.numeric(scale(dt_raw))
    dd <- as.numeric(scale(dd_raw))
    
    # sigma_k^2 = exp(alpha + a*dt + b*dd)
    sigma2 <- exp(alpha + a * dt + b * dd)
    
    # observed trajectory mean: mu_k = X_k + noise
    mu_k <- X_lat_true + cbind(rnorm(K_lat, 0, sqrt(sigma2)),
                               rnorm(K_lat, 0, sqrt(sigma2)))
    
    # candidate set built from observed mu_k (what you can do in practice)
    # find cell containing mu_k, then take Manhattan radius neighborhood
    cell_mu <- cell_from_xy(mu_k[,1], mu_k[,2], nrow, ncol)
    
    neigh_list <- vector("list", S)
    for (s in 1:S) {
      cen_s <- x_cent[s,]
      dx <- abs(x_cent[,1] - cen_s[1])
      dy <- abs(x_cent[,2] - cen_s[2])
      neigh_list[[s]] <- which(dx + dy <= cand_radius)
    }
    
    cand_list <- vector("list", K_lat)
    dist2_list <- vector("list", K_lat)
    
    for (k in 1:K_lat) {
      cand <- neigh_list[[cell_mu[k]]]
      cand_list[[k]] <- cand
      dx <- x_cent[cand, 1] - mu_k[k, 1]
      dy <- x_cent[cand, 2] - mu_k[k, 2]
      dist2_list[[k]] <- dx^2 + dy^2
    }
  } else {
    dt <- dd <- numeric(0)
    sigma2 <- numeric(0)
    mu_k <- matrix(numeric(0), ncol = 2)
    cand_list <- dist2_list <- list()
    cell_mu <- integer(0)
    X_lat_true <- matrix(numeric(0), ncol = 2)
  }
  
  out <- list(
    # grid / model pieces
    W = W,
    X = Xmat,
    y_true = y_true,
    mu_s = mu_s,
    eta = eta,
    
    # event truth
    hard_cells = hard_cells,
    lat_true = lat_true,
    K_lat = K_lat,
    X_lat_true = X_lat_true,       # continuous true locations for latent events
    
    # observed trajectory info for latent events
    mu_k = mu_k,                   # observed noisy mean location (what model uses)
    dt = dt,
    dd = dd,
    sigma2 = sigma2,
    
    # candidates based on mu_k
    cell_mu = cell_mu,             # cell that contains mu_k
    cand_list = cand_list,
    dist2_list = dist2_list,
    
    # meta
    grid = list(nrow = nrow, ncol = ncol, centroids = x_cent),
    rho_max = rho_max,
    
    truth = list(
      beta = beta, u = u, tau = tau, rho = rho, kappa = kappa,
      alpha = alpha, a = a, b = b
    )
  )
  
  if (isTRUE(return_all_events)) {
    out$C_true_all <- C_true_all
    out$X_true_all <- X_true_all
    out$is_hard <- is_hard
  }
  
  out
}

# ============================================================
# 2) Fit: Spatial NB + proper CAR + hybrid assignment + (alpha,a,b) MH
# ============================================================

fit_nb_car_hybrid_learnable <- function(
    X, W,
    hard_cells,
    cand_list, dist2_list,
    mu_k, dt, dd,
    y_true_for_diag = NULL,
    
    n_iter = 6000, burn = 2000, thin = 10,
    
    # Priors
    Sigma_beta = 10^2,
    a_tau = 2, b_tau = 2,
    mu_log_kappa = log(15), sd_log_kappa = 0.1,
    a_rho = 8, b_rho = 2,                 # prior on r=rho/rho_max
    # Normal priors for alpha,a,b
    sd_alpha = 2.0, sd_a = 2.0, sd_b = 2.0,
    
    # Proposals
    s_beta = 0.05,
    su = 0.06,                             # coordinate-wise u step
    s_rho = 0.10,
    s_kappa = 0.08,
    s_ab = c(0.05, 0.05, 0.05),            # step for (alpha,a,b)
    rho_every = 1,
    ab_every = 1,
    
    seed = 20260110,
    verbose_every = 250
) {
  set.seed(seed)
  
  if (!inherits(W, "dgCMatrix")) W <- as(W, "dgCMatrix")
  S <- nrow(W)
  p <- ncol(X)
  
  # precompute D and rho_max
  d <- Matrix::rowSums(W)
  D <- Diagonal(x = d)
  rho_max <- compute_rho_max(W)
  
  # neighbors list for fast prior delta in u-update
  neighbors <- vector("list", S)
  wvals <- vector("list", S)
  for (s in 1:S) {
    nbr <- which(W[s, ] != 0)
    neighbors[[s]] <- nbr
    wvals[[s]] <- if (length(nbr) > 0) as.numeric(W[s, nbr]) else numeric(0)
  }
  
  # initialize parameters
  beta <- rep(0, p)
  u <- rep(0, S)
  tau <- 1
  rho <- min(0.95, 0.99 * rho_max)
  psi <- qlogis(rho / rho_max)
  kappa <- exp(mu_log_kappa)
  
  # uncertainty params
  alpha <- 0
  a <- 0
  b <- 0
  
  make_Qrho <- function(rho_val) D - rho_val * W
  Qrho <- make_Qrho(rho)
  
  # check SPD
  chQ <- try(Cholesky(Qrho, LDL = FALSE, perm = TRUE), silent = TRUE)
  if (inherits(chQ, "try-error")) stop("Initial rho makes Qrho not SPD; reduce rho.")
  logdet_Qrho <- logdet_spd(Qrho)
  
  # init assignments and induced counts Y
  Y <- integer(S)
  for (s in hard_cells) Y[s] <- Y[s] + 1
  
  K_lat <- length(cand_list)
  C_lat <- integer(K_lat)
  
  # init latent assignment using trajectory prior only (alpha=a=b=0 -> sigma2=exp(0)=1)
  for (k in 1:K_lat) {
    cand <- cand_list[[k]]
    dist2 <- dist2_list[[k]]
    sigma2k <- exp(alpha + a * dt[k] + b * dd[k])
    lp <- logpi0_vec(dist2, sigma2k)
    # normalize
    lp <- lp - max(lp)
    pr <- exp(lp); pr <- pr / sum(pr)
    C_lat[k] <- sample(cand, size = 1, prob = pr)
    Y[C_lat[k]] <- Y[C_lat[k]] + 1
  }
  
  # priors
  log_prior_beta <- function(bv) sum(dnorm(bv, 0, sqrt(Sigma_beta), log = TRUE))
  log_prior_tau  <- function(tv) dgamma(tv, shape = a_tau, rate = b_tau, log = TRUE)
  log_prior_kappa <- function(kv) dlnorm(kv, meanlog = mu_log_kappa, sdlog = sd_log_kappa, log = TRUE)
  
  log_prior_rho <- function(rho_val) {
    r <- rho_val / rho_max
    if (r <= 0 || r >= 1) return(-Inf)
    dbeta(r, a_rho, b_rho, log = TRUE) - log(rho_max)
  }
  
  log_prior_ab <- function(alpha_, a_, b_) {
    dnorm(alpha_, 0, sd_alpha, log = TRUE) +
      dnorm(a_, 0, sd_a, log = TRUE) +
      dnorm(b_, 0, sd_b, log = TRUE)
  }
  
  # likelihood helper
  ll_all <- function(beta, u, kappa, Y) {
    eta <- as.numeric(X %*% beta + u)
    mu <- exp(eta)
    sum(log_nb_mu(Y, mu, kappa))
  }
  
  ll <- ll_all(beta, u, kappa, Y)
  qu <- quadform(Qrho, u)  # u^T Q u
  
  # storage
  keep <- (n_iter - burn) %/% thin
  out <- list(
    beta = matrix(NA_real_, keep, p),
    tau = numeric(keep),
    rho = numeric(keep),
    kappa = numeric(keep),
    alpha = numeric(keep),
    a = numeric(keep),
    b = numeric(keep),
    acc = list(beta = 0, u = 0, rho = 0, kappa = 0, assign_moves = 0, ab = 0),
    C_lat = matrix(NA_integer_, keep, K_lat),
    Y = matrix(NA_integer_, keep, S),
    meta = list(rho_max = rho_max),
    u = matrix(NA_real_, keep, S)
  )
  
  # ===== coordinate-wise u prior delta =====
  # delta_qu = (u_new^2 - u_old^2)*d_s + 2*(u_new-u_old)*sum_{r in N(s)}(-rho W_sr u_r)
  delta_qu_one <- function(s, u_new) {
    u_old <- u[s]
    du <- u_new - u_old
    if (du == 0) return(0)
    
    nbr <- neighbors[[s]]
    if (length(nbr) > 0) {
      sum_Qsr_ur <- sum((-rho * wvals[[s]]) * u[nbr])
    } else {
      sum_Qsr_ur <- 0
    }
    (u_new^2 - u_old^2) * d[s] + 2 * du * sum_Qsr_ur
  }
  
  # ------------------------------------------------------------
  # Centering: enforce mean(u)=0 by shifting intercept in beta
  # Keeps eta = X %*% beta + u invariant if X has an intercept column.
  # ------------------------------------------------------------
  intercept_col <- which(apply(X, 2, function(col) all(abs(col - 1) < 1e-12)))
  if (length(intercept_col) == 0) intercept_col <- NA_integer_  # no intercept detected
  
  center_u_beta <- function() {
    cbar <- mean(u)
    if (abs(cbar) < 1e-12) return(invisible(NULL))
    u <<- u - cbar
    if (!is.na(intercept_col[1])) {
      beta[intercept_col[1]] <<- beta[intercept_col[1]] + cbar
    }
    invisible(NULL)
  }
  
  
  bsave <- 0
  
  for (iter in 1:n_iter) {
    
    # ------------------------------------------------------------
    # (A) Update latent assignments
    # ------------------------------------------------------------
    xb <- as.numeric(X %*% beta)     # S
    eta <- xb + u                    # S
    mu  <- exp(eta)                  # S
    
    moved <- 0L
    for (k in 1:K_lat) {
      cur <- C_lat[k]
      Y[cur] <- Y[cur] - 1
      
      cand <- cand_list[[k]]
      dist2 <- dist2_list[[k]]
      
      sigma2k <- exp(alpha + a * dt[k] + b * dd[k])
      lp0 <- logpi0_vec(dist2, sigma2k)
      # weights combine prior + NB increment
      logw <- numeric(length(cand))
      for (j in seq_along(cand)) {
        s <- cand[j]
        logw[j] <- lp0[j] +
          (log_nb_mu(Y[s] + 1, mu[s], kappa) - log_nb_mu(Y[s], mu[s], kappa))
      }
      mmax <- max(logw)
      w <- exp(logw - mmax)
      w <- w / sum(w)
      
      new <- sample(cand, 1, prob = w)
      C_lat[k] <- new
      Y[new] <- Y[new] + 1
      if (new != cur) moved <- moved + 1L
    }
    out$acc$assign_moves <- out$acc$assign_moves + moved
    
    ll <- ll_all(beta, u, kappa, Y)
    
    # ------------------------------------------------------------
    # (B) Update beta (RW-MH)
    # ------------------------------------------------------------
    beta_prop <- beta + rnorm(p, 0, s_beta)
    ll_prop <- ll_all(beta_prop, u, kappa, Y)
    loga <- (ll_prop - ll) + (log_prior_beta(beta_prop) - log_prior_beta(beta))
    if (log(runif(1)) < loga) {
      beta <- beta_prop
      ll <- ll_prop
      out$acc$beta <- out$acc$beta + 1
      xb <- as.numeric(X %*% beta)
      eta <- xb + u
      mu  <- exp(eta)
    }
    
    # ------------------------------------------------------------
    # (C) Update u (coordinate-wise MH)
    # ------------------------------------------------------------
    for (s in 1:S) {
      u_new <- u[s] + rnorm(1, 0, su)
      
      # likelihood delta: only cell s
      mu_old <- mu[s]
      mu_new <- exp(xb[s] + u_new)
      d_ll <- log_nb_mu(Y[s], mu_new, kappa) - log_nb_mu(Y[s], mu_old, kappa)
      
      # prior delta
      d_qu <- delta_qu_one(s, u_new)
      loga <- d_ll - 0.5 * tau * d_qu
      
      if (log(runif(1)) < loga) {
        u[s] <- u_new
        mu[s] <- mu_new
        out$acc$u <- out$acc$u + 1
      }
    }
    
    # refresh CAR quadratic form after u sweep
    qu <- quadform(Qrho, u)
    
    # ------------------------------------------------------------
    # (C.5) Center u and shift intercept in beta (identifiability)
    # ------------------------------------------------------------
    # After this, eta = X %*% beta + u is unchanged (if intercept exists),
    # but u has mean ~ 0 and beta absorbs the global level.
    center_u_beta()
    
    # Need to refresh xb, eta, mu because beta and u may have changed
    xb  <- as.numeric(X %*% beta)
    eta <- xb + u
    mu  <- exp(eta)
    
    # refresh CAR quadratic form after centering
    qu <- quadform(Qrho, u)
    
    # ------------------------------------------------------------
    # (D) Update tau (Gibbs)
    # ------------------------------------------------------------
    tau <- rgamma(1, shape = a_tau + S / 2, rate = b_tau + 0.5 * qu)
    
    
    # ------------------------------------------------------------
    # (E) Update rho (MH on psi=logit(r), r=rho/rho_max), every rho_every
    # ------------------------------------------------------------
    if (iter %% rho_every == 0) {
      psi_prop <- psi + rnorm(1, 0, s_rho)
      r_prop <- plogis(psi_prop)
      rho_prop <- rho_max * r_prop
      
      Q_prop <- make_Qrho(rho_prop)
      ch_ok <- try(Cholesky(Q_prop, LDL = FALSE, perm = TRUE), silent = TRUE)
      
      if (!inherits(ch_ok, "try-error")) {
        logdet_prop <- logdet_spd(Q_prop)
        qu_prop <- quadform(Q_prop, u)
        
        d_car <- 0.5 * (logdet_prop - logdet_Qrho) - 0.5 * tau * (qu_prop - qu)
        d_pr  <- log_prior_rho(rho_prop) - log_prior_rho(rho)
        
        # Jacobian for psi -> rho : rho = rho_max * r, r = logit^{-1}(psi)
        r_cur <- rho / rho_max
        logJ_prop <- log(rho_max) + log(r_prop) + log(1 - r_prop)
        logJ_cur  <- log(rho_max) + log(r_cur) + log(1 - r_cur)
        
        loga <- d_car + d_pr + (logJ_prop - logJ_cur)
        
        if (log(runif(1)) < loga) {
          rho <- rho_prop
          psi <- psi_prop
          Qrho <- Q_prop
          logdet_Qrho <- logdet_prop
          qu <- qu_prop
          out$acc$rho <- out$acc$rho + 1
        }
      }
    }
    
    # ------------------------------------------------------------
    # (F) Update kappa (MH on log-scale)
    # ------------------------------------------------------------
    xi <- log(kappa)
    xi_prop <- xi + rnorm(1, 0, s_kappa)
    kappa_prop <- exp(xi_prop)
    
    ll_prop <- sum(log_nb_mu(Y, exp(as.numeric(X %*% beta + u)), kappa_prop))
    loga <- (ll_prop - ll) +
      (log_prior_kappa(kappa_prop) - log_prior_kappa(kappa)) +
      (xi_prop - xi)
    
    if (log(runif(1)) < loga) {
      kappa <- kappa_prop
      ll <- ll_prop
      out$acc$kappa <- out$acc$kappa + 1
    }
    
    # ------------------------------------------------------------
    # (G) Update (alpha, a, b) (MH), every ab_every
    # uses only current assignments (prior mass terms) + priors
    # ------------------------------------------------------------
    if (iter %% ab_every == 0) {
      prop <- c(alpha, a, b) + rnorm(3, 0, s_ab)
      alpha_p <- prop[1]; a_p <- prop[2]; b_p <- prop[3]
      
      # log prior difference
      d_pr <- log_prior_ab(alpha_p, a_p, b_p) - log_prior_ab(alpha, a, b)
      
      # likelihood from assignment prior masses at current chosen cells
      d_sum <- 0
      for (k in 1:K_lat) {
        cand <- cand_list[[k]]
        dist2 <- dist2_list[[k]]
        
        # locate chosen cell index in candidate list
        j <- match(C_lat[k], cand)
        if (is.na(j)) stop("C_lat[k] not in cand_list[k]; internal inconsistency.")
        
        sigma2_old <- exp(alpha + a * dt[k] + b * dd[k])
        sigma2_new <- exp(alpha_p + a_p * dt[k] + b_p * dd[k])
        
        # for normalization: need log pi0 at chosen cell = lp_j - logSumExp(lp_vec)
        lp_old <- logpi0_vec(dist2, sigma2_old)
        lp_new <- logpi0_vec(dist2, sigma2_new)
        
        # log-sum-exp
        lse_old <- max(lp_old) + log(sum(exp(lp_old - max(lp_old))))
        lse_new <- max(lp_new) + log(sum(exp(lp_new - max(lp_new))))
        
        logpi_old <- lp_old[j] - lse_old
        logpi_new <- lp_new[j] - lse_new
        
        d_sum <- d_sum + (logpi_new - logpi_old)
      }
      
      loga <- d_sum + d_pr
      if (log(runif(1)) < loga) {
        alpha <- alpha_p; a <- a_p; b <- b_p
        out$acc$ab <- out$acc$ab + 1
      }
    }
    
    # ------------------------------------------------------------
    # Save
    # ------------------------------------------------------------
    if (iter > burn && ((iter - burn) %% thin == 0)) {
      bsave <- bsave + 1
      out$beta[bsave, ] <- beta
      out$tau[bsave] <- tau
      out$rho[bsave] <- rho
      out$kappa[bsave] <- kappa
      out$alpha[bsave] <- alpha
      out$a[bsave] <- a
      out$b[bsave] <- b
      out$C_lat[bsave, ] <- C_lat
      out$Y[bsave, ] <- Y
      out$u[bsave, ] <- u
    }
    
    # ------------------------------------------------------------
    # Diagnostics
    # ------------------------------------------------------------
    if (verbose_every > 0 && iter %% verbose_every == 0) {
      acc_u <- out$acc$u / (iter * S)
      acc_rho <- out$acc$rho / max(1, floor(iter / rho_every))
      acc_ab <- out$acc$ab / iter
      
      msg <- sprintf(
        "iter=%d | beta=%.3f rho=%.3f tau=%.3f kappa=%.3f | alpha=%.3f a=%.3f b=%.3f | acc(u)=%.3f acc(rho)=%.3f acc(ab)=%.3f",
        iter, beta[1], rho, tau, kappa, alpha, a, b, acc_u, acc_rho, acc_ab
      )
      
      if (!is.null(y_true_for_diag)) {
        # use current Y (not saved) for diag
        cor_val <- suppressWarnings(cor(Y, y_true_for_diag))
        l1 <- sum(abs(Y - y_true_for_diag))
        msg <- paste0(msg, sprintf(" | cor(Y,y_true)=%.3f L1=%.0f", cor_val, l1))
      }
      cat(msg, "\n")
    }
  }
  
  out$meta$acc_rate <- list(
    beta = out$acc$beta / n_iter,
    u = out$acc$u / (n_iter * S),
    rho = out$acc$rho / max(1, floor(n_iter / rho_every)),
    kappa = out$acc$kappa / n_iter,
    ab = out$acc$ab / n_iter
  )
  
  out
}

# ============================================================
# 3) Example run (sanity check)
# ============================================================
# sim <- simulate_nb_car_hybrid_event_dgp(
#   nrow=20, ncol=20,
#   beta=1.2, tau=2.0, rho=0.95, kappa=15,
#   hard_frac=0.9, cand_radius=1,
#   alpha=-0.2, a=0.7, b=0.5,
#   seed=20260110
# )

# fit <- fit_nb_car_hybrid_learnable(
#   X=sim$X, W=sim$W,
#   hard_cells=sim$hard_cells,
#   cand_list=sim$cand_list,
#   dist2_list=sim$dist2_list,
#   # Priors
#   Sigma_beta = 10^2,
#   a_tau = 1, b_tau = 1,
#   mu_log_kappa = log(15), sd_log_kappa = 0.1,
#   a_rho = 1, b_rho = 1,                 # prior on r=rho/rho_max
#   # Normal priors for alpha,a,b
#   sd_alpha = 1.0, sd_a = 1.0, sd_b = 1.0,
#   # proposal
#   mu_k=sim$mu_k, dt=sim$dt, dd=sim$dd,
#   y_true_for_diag=sim$y_true,
#   n_iter=10000, burn=3000, thin=10,
#   su=0.4, s_beta=0.3, s_rho=0.60, s_kappa=0.4,
#   s_ab=c(0.5,0.5,0.5),
#   rho_every=1,
#   verbose_every=1000
# )

# RCPP version
library(Rcpp)
Rcpp::sourceCpp("embrane_model_ver5-2.cpp")
# fit<-fit_nb_car_hybrid_learnable_cpp(
#   X=sim$X, W=sim$W,
#   hard_cells=sim$hard_cells,
#   cand_list=sim$cand_list,
#   dist2_list=sim$dist2_list,
#   # Priors
#   Sigma_beta = 10^2,
#   a_tau = 1, b_tau = 1,
#   mu_log_kappa = log(15), sd_log_kappa = 0.1,
#   a_rho = 1, b_rho = 1,                 # prior on r=rho/rho_max
#   # Normal priors for alpha,a,b
#   sd_alpha = 1.0, sd_a = 1.0, sd_b = 1.0,
#   # proposal
#   dt=sim$dt, dd=sim$dd,
#   y_true_for_diag=sim$y_true,
#   n_iter=10000, burn=3000, thin=10,
#   su=0.4, s_beta=0.3, s_rho=0.60, s_kappa=0.4,
#   s_ab=c(0.5,0.5,0.5),
#   rho_every=1,
#   verbose_every=1000
# )
# 
# sim$dist2_list[[1]]
# sim$cand_list[[1]]
# print(fit$meta$acc_rate)
# cat("\nTrue vs posterior mean:\n")
# cat(sprintf("beta  true=%.3f  post=%.3f\n", sim$truth$beta,  mean(fit$beta[,1])))
# cat(sprintf("tau   true=%.3f  post=%.3f\n", sim$truth$tau,   mean(fit$tau)))
# cat(sprintf("rho   true=%.3f  post=%.3f\n", sim$truth$rho,   mean(fit$rho)))
# cat(sprintf("kappa true=%.3f  post=%.3f\n", sim$truth$kappa, mean(fit$kappa)))
# cat(sprintf("alpha true=%.3f  post=%.3f\n", sim$truth$alpha, mean(fit$alpha)))
# cat(sprintf("a     true=%.3f  post=%.3f\n", sim$truth$a,     mean(fit$a)))
# cat(sprintf("b     true=%.3f  post=%.3f\n", sim$truth$b,     mean(fit$b)))
# 
# 
# # 실제 할당의 posterior
# # out: fit_nb_car_hybrid_learnable()의 반환값
# # 반환: latent event별 확정 셀 (길이 K_lat)
# get_latent_cell_mode <- function(out) {
#   C <- out$C_lat  # keep x K_lat (1..S)
#   K_lat <- ncol(C)
#   
#   mode_cell <- integer(K_lat)
#   mode_prob <- numeric(K_lat)  # 해당 mode의 posterior frequency
#   
#   for (k in 1:K_lat) {
#     tab <- table(C[, k])
#     mode_cell[k] <- as.integer(names(tab)[which.max(tab)])
#     mode_prob[k] <- max(tab) / sum(tab)
#   }
#   
#   list(cell = mode_cell, prob = mode_prob)
# }
# 
# res <- get_latent_cell_mode(fit)
# head(res$cell)   # 각 latent 결제의 확정 셀
# head(res$prob)   # 그 확정의 "확신도"(최빈 비율)
# summary(res$prob)
# res
# 
# # ============================================================
# # 1) Traceplots for scalar parameters
# # ============================================================
# 
# plot_trace_scalar <- function(x, true = NA, main = "") {
#   ts.plot(x, main = main, ylab = "")
#   abline(h = mean(x), lwd = 2, lty = 1)
#   q <- quantile(x, c(.025, .975))
#   abline(h = q, lwd = 2, lty = 3)
#   if (!is.na(true)) abline(h = true, lwd = 2, lty = 2)
#   legend("topright",
#          legend = c("post mean", "95% CI", "true"),
#          lty = c(1,3,2), lwd = 2, bty = "n")
# }
# 
# plot_param_traces <- function(fit, truth = NULL, pdf_file = NULL) {
#   if (!is.null(pdf_file)) pdf(pdf_file, width = 10, height = 9)
#   op <- par(no.readonly = TRUE)
#   on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
#   
#   par(mfrow = c(3,3), mar = c(3,3,2,1))
#   
#   # beta (intercept-only assumed)
#   plot_trace_scalar(fit$beta[,1], true = if(!is.null(truth)) truth$beta else NA,
#                     main = "beta (intercept)")
#   
#   plot_trace_scalar(fit$tau,   true = if(!is.null(truth)) truth$tau else NA,   main = "tau")
#   plot_trace_scalar(fit$rho,   true = if(!is.null(truth)) truth$rho else NA,   main = "rho")
#   plot_trace_scalar(fit$kappa, true = if(!is.null(truth)) truth$kappa else NA, main = "kappa")
#   
#   if (!is.null(fit$alpha)) {
#     plot_trace_scalar(fit$alpha, true = if(!is.null(truth)) truth$alpha else NA, main = "alpha")
#     plot_trace_scalar(fit$a,     true = if(!is.null(truth)) truth$a else NA,     main = "a")
#     plot_trace_scalar(fit$b,     true = if(!is.null(truth)) truth$b else NA,     main = "b")
#   }
#   
#   # show acceptance rates if present
#   if (!is.null(fit$meta$acc_rate)) {
#     plot.new()
#     txt <- capture.output(print(fit$meta$acc_rate))
#     text(0, 1, paste(txt, collapse = "\n"), adj = c(0,1), cex = 0.9)
#     title("Acceptance rates")
#   } else {
#     plot.new(); title(" ")
#   }
#   
#   invisible(NULL)
# }
# 
# # ---- usage ----
# plot_param_traces(fit, truth = sim$truth, pdf_file = "plot/trace_params.pdf")
# plot_param_traces(fit, truth = sim$truth)   # to screen
# 
# dim(fit$u)
# 
# 
# # ============================================================
# # 3) Grid heatmap for true vs recovered surface (base R)
# # ============================================================
# plot_grid_heatmap <- function(v, nrow, ncol, main = "", zlim = NULL) {
#   mat <- matrix(v, nrow = nrow, ncol = ncol, byrow = TRUE)
#   img <- t(apply(mat, 2, rev))
#   image(img, main = main, axes = FALSE, zlim = zlim)
#   box()
# }
# plot_spatial_maps <- function(fit, sim, eps = 1e-3, use_u = FALSE,
#                               pdf_file = NULL,
#                               symmetric_error = TRUE) {
#   if (!is.null(pdf_file)) pdf(pdf_file, width = 12, height = 6)
#   op <- par(no.readonly = TRUE)
#   on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
#   
#   nr <- sim$grid$nrow; nc <- sim$grid$ncol
#   
#   par(mfrow = c(1,3), mar = c(2,2,2,1))
#   
#   if (use_u == TRUE) {
#     stopifnot(!is.null(fit$u))
#     u_hat  <- colMeans(fit$u)
#     u_true <- sim$truth$u
#     err    <- u_hat - u_true
#     
#     zlim_main <- range(c(u_true, u_hat), na.rm = TRUE)
#     
#     if (symmetric_error) {
#       emax <- max(abs(err), na.rm = TRUE)
#       zlim_err <- c(-emax, emax)
#     } else {
#       zlim_err <- range(err, na.rm = TRUE)
#     }
#     
#     plot_grid_heatmap(u_true, nr, nc, main = "true u", zlim = zlim_main)
#     plot_grid_heatmap(u_hat,  nr, nc, main = "post mean u", zlim = zlim_main)
#     plot_grid_heatmap(err,    nr, nc, main = "error (u_hat - u_true)", zlim = zlim_err)
#     
#   } else {
#     logmu_hat  <- colMeans(fit$u) + mean(fit$beta)
#     logmu_true <- as.numeric(sim$X %*% sim$truth$beta + sim$truth$u)
#     err        <- logmu_hat - logmu_true
#     
#     zlim_main <- range(c(logmu_true, logmu_hat), na.rm = TRUE)
#     
#     if (symmetric_error) {
#       emax <- max(abs(err), na.rm = TRUE)
#       zlim_err <- c(-emax, emax)
#     } else {
#       zlim_err <- range(err, na.rm = TRUE)
#     }
#     
#     plot_grid_heatmap(logmu_true, nr, nc, main = "true log(mu)", zlim = zlim_main)
#     plot_grid_heatmap(logmu_hat,  nr, nc, main = "recovered log(mu)", zlim = zlim_main)
#     plot_grid_heatmap(err,        nr, nc, main = "error (hat - true)", zlim = zlim_err)
#   }
#   
#   invisible(NULL)
# }
# 
# 
# # ---- usage ----
# plot_spatial_maps(fit, sim, pdf_file = "plot/maps_logmu.pdf")            # using Y-based recovery
# plot_spatial_maps(fit, sim, use_u = TRUE, pdf_file = "plot/maps_u.pdf")
# 
# plot_grid_heatmap(colMeans(fit$u), 20, 20, main = "post")
# plot_grid_heatmap(sim$truth$u, 20, 20, main = "post")
# 
