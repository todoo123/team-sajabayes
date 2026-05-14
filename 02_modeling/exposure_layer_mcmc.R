# =========================================================
# Visits-only NB + dynamic Moran-basis random effects
# MH-within-Gibbs MCMC (runnable R code)
#
# Model:
#   Y_{ts} ~ NegBin(mu_{ts}, kappa)
#   log mu_{ts} = u_{ts}
#   u_t = M %*% delta_t
#   delta_t = phi * delta_{t-1} + eta_t
#   eta_t ~ N(0, tau_u^{-1} Q_M^{-1}),  Q_M = t(M) Q M
#
# INPUTS (dimensions)
#   Y : T x S (matrix, nonnegative integer)
#   M : S x m (matrix, Moran basis)
#   W : S x S (sparse or dense adjacency; zero diagonal recommended)
#
# OUTPUTS
#   samples$delta : B x T x m array
#   samples$phi   : length B
#   samples$tau_u : length B
#   samples$kappa : length B
#   accept rates  : list(delta=..., phi=..., kappa=...)
# =========================================================

mcmc_visits_moran_nb <- function(
    Y, M, W,
    n_iter = 5000, burn = 1000, thin = 5,
    # priors
    a_tau = 1, b_tau = 0.1,               # Gamma(shape=a_tau, rate=b_tau) for tau_u
    sigma_phi = 0.5,                      # phi prior: N(0, sigma_phi^2) truncated to (-1,1)
    mu_log_kappa = 0, sd_log_kappa = 1,   # kappa prior: log(kappa) ~ N(mu_log_kappa, sd_log_kappa^2)
    # proposals
    s_delta = NULL,                       # scalar; if NULL, set to 2.38/sqrt(m)
    s_phi = 0.15,                         # proposal sd for psi = atanh(phi)
    s_kappa = 0.15,                       # proposal sd for xi = log(kappa)
    # numerics
    jitter = 1e-6,
    verbose = TRUE
) {
  # ----------------------------
  # Checks / dimensions
  # ----------------------------
  if (!is.matrix(Y)) Y <- as.matrix(Y)
  if (!is.matrix(M)) M <- as.matrix(M)
  
  Tn <- nrow(Y)
  S  <- ncol(Y)
  if (nrow(M) != S) stop("Dimension mismatch: nrow(M) must equal ncol(Y)=S.")
  m <- ncol(M)
  
  if (is.null(s_delta)) s_delta <- 2.38 / sqrt(m)
  
  # ----------------------------
  # Build Q and Q_M
  # ----------------------------
  # If W is sparse Matrix, keep it; else treat as dense.
  if (!is.matrix(W) && !inherits(W, "Matrix")) {
    stop("W must be a matrix or a Matrix::Matrix sparse object.")
  }
  
  # degree vector (S x 1)
  if (inherits(W, "Matrix")) {
    # sparse
    Dw_diag <- as.numeric(W %*% rep(1, S))
    Q <- Diagonal(S, Dw_diag) - W
  } else {
    Dw_diag <- rowSums(W)
    Q <- diag(Dw_diag) - W
  }
  
  # Reduced precision Q_M = M^T Q M  (m x m)
  if (inherits(Q, "Matrix")) {
    QM <- as.matrix(crossprod(M, Q %*% M))  # dense m x m
  } else {
    QM <- crossprod(M, Q %*% M)
  }
  
  # jitter for numerical SPD
  QM <- QM + diag(jitter, m)
  
  # Cholesky (used for quadratic forms stability; not strictly required)
  chol_QM <- tryCatch(chol(QM), error = function(e) NULL)
  if (is.null(chol_QM)) stop("Q_M is not SPD even after jitter. Check M construction / jitter size.")
  
  # ----------------------------
  # diag(QM^{-1}) for diagonal proposal covariance
  # diag(QM^{-1}) = colSums( (L^{-1})^2 ) when QM = L L^T
  # ----------------------------
  Linv <- backsolve(chol_QM, diag(m))     # L^{-1}
  diag_QMinv <- colSums(Linv^2)           # diag(QM^{-1})
  prop_sd_delta <- s_delta * sqrt(diag_QMinv)  # length m
  
  # ----------------------------
  # Helper: quadratic form eta^T QM eta
  # ----------------------------
  quad_QM <- function(eta_vec) {
    # eta_vec: m x 1 numeric vector
    as.numeric(crossprod(eta_vec, QM %*% eta_vec))
  }
  
  # ----------------------------
  # Helper: NB log-likelihood for one time t (vectorized over s=1..S)
  # Uses NB(size=kappa, mu=mu) => dnbinom(y, size=kappa, mu=mu, log=TRUE)
  # ----------------------------
  loglik_t <- function(y_row, u_vec, kappa) {
    # y_row: length S
    # u_vec: length S  (log mu)
    mu <- exp(u_vec)
    sum(dnbinom(y_row, size = kappa, mu = mu, log = TRUE))
  }
  
  # full log-lik (used for kappa update)
  loglik_all <- function(Y, U, kappa) {
    # U: T x S matrix of u_{ts}
    ll <- 0
    for (t in 1:Tn) {
      mu <- exp(U[t, ])
      ll <- ll + sum(dnbinom(Y[t, ], size = kappa, mu = mu, log = TRUE))
    }
    ll
  }
  
  # ----------------------------
  # Priors (log scale)
  # ----------------------------
  log_prior_phi <- function(phi) {
    if (abs(phi) >= 1) return(-Inf)
    dnorm(phi, mean = 0, sd = sigma_phi, log = TRUE) - log(pnorm(1,0,sigma_phi) - pnorm(-1,0,sigma_phi))
  }
  log_prior_kappa <- function(kappa) {
    if (kappa <= 0) return(-Inf)
    dnorm(log(kappa), mean = mu_log_kappa, sd = sd_log_kappa, log = TRUE)  # lognormal prior up to Jacobian handled in MH step
  }
  
  # ----------------------------
  # Initialize parameters
  # ----------------------------
  phi   <- 0.5
  tau_u <- 1
  kappa <- 10
  
  # delta: T x m
  delta <- matrix(0, Tn, m)
  
  # Cache U = M %*% t(delta) row-wise: U[t, ] = (M %*% delta[t, ])'
  # We'll keep U as T x S
  U <- matrix(0, Tn, S)
  # initialize
  for (t in 1:Tn) U[t, ] <- as.numeric(M %*% delta[t, ])
  
  # ----------------------------
  # Storage
  # ----------------------------
  B <- floor((n_iter - burn) / thin)
  out_delta <- array(NA_real_, dim = c(B, Tn, m))
  out_phi   <- numeric(B)
  out_tau_u <- numeric(B)
  out_kappa <- numeric(B)
  
  # acceptance counters
  acc_delta <- 0
  prop_delta <- 0
  acc_phi <- 0
  prop_phi <- 0
  acc_kappa <- 0
  prop_kappa <- 0
  
  saved <- 0
  
  # ----------------------------
  # Main MCMC
  # ----------------------------
  for (iter in 1:n_iter) {
    
    # =====================================================
    # (A) Update delta_{1:T} time-wise block MH
    # Proposal: delta_t' = delta_t + eps, eps_j ~ N(0, s_delta^2 * diag(QM^{-1})_j)
    # =====================================================
    for (t in 1:Tn) {
      
      prop_delta <- prop_delta + 1
      
      # draw eps (m-vector)
      eps <- rnorm(m, mean = 0, sd = prop_sd_delta)
      
      delta_t_old <- delta[t, ]
      delta_t_new <- delta_t_old + eps
      
      # update u_t quickly via delta_u = M %*% eps  (S-vector)
      u_old <- U[t, ]
      du <- as.numeric(M %*% eps)   # length S
      u_new <- u_old + du
      
      # likelihood difference at time t
      ll_old <- loglik_t(Y[t, ], u_old, kappa)
      ll_new <- loglik_t(Y[t, ], u_new, kappa)
      d_ll <- ll_new - ll_old
      
      # prior difference: only eta_t and eta_{t+1} terms affected
      # eta_1 = delta_1 ; eta_t = delta_t - phi delta_{t-1} (t>=2)
      # for proposed, only delta_t changes, so:
      #   eta_t changes
      #   eta_{t+1} changes if t < T
      if (t == 1) {
        eta_t_old <- delta_t_old
        eta_t_new <- delta_t_new
      } else {
        eta_t_old <- delta_t_old - phi * delta[t - 1, ]
        eta_t_new <- delta_t_new - phi * delta[t - 1, ]
      }
      
      q_old <- quad_QM(eta_t_old)
      q_new <- quad_QM(eta_t_new)
      
      d_prior <- -0.5 * tau_u * (q_new - q_old)
      
      if (t < Tn) {
        eta_tp1_old <- delta[t + 1, ] - phi * delta_t_old
        eta_tp1_new <- delta[t + 1, ] - phi * delta_t_new
        
        q2_old <- quad_QM(eta_tp1_old)
        q2_new <- quad_QM(eta_tp1_new)
        
        d_prior <- d_prior - 0.5 * tau_u * (q2_new - q2_old)
      }
      
      log_alpha <- d_ll + d_prior
      
      if (log(runif(1)) < log_alpha) {
        # accept
        delta[t, ] <- delta_t_new
        U[t, ] <- u_new
        acc_delta <- acc_delta + 1
      }
    }
    
    # =====================================================
    # (B) Update tau_u (Gibbs)
    # tau_u | ... ~ Gamma(a_tau + T*m/2, b_tau + 0.5 * sum eta_t' Q_M eta_t)
    # =====================================================
    S_eta <- 0
    # eta_1
    S_eta <- S_eta + quad_QM(delta[1, ])
    if (Tn >= 2) {
      for (t in 2:Tn) {
        eta_t <- delta[t, ] - phi * delta[t - 1, ]
        S_eta <- S_eta + quad_QM(eta_t)
      }
    }
    shape_post <- a_tau + (Tn * m) / 2
    rate_post  <- b_tau + 0.5 * S_eta
    tau_u <- rgamma(1, shape = shape_post, rate = rate_post)
    
    # =====================================================
    # (C) Update phi (MH via psi = atanh(phi))
    # Likelihood unchanged (depends on delta via U, not phi).
    # Prior ratio uses innovations eta_t (t>=2).
    # Include phi prior + Jacobian |dphi/dpsi| = 1 - phi^2
    # =====================================================
    prop_phi <- prop_phi + 1
    
    psi <- atanh(phi)
    psi_new <- psi + rnorm(1, 0, s_phi)
    phi_new <- tanh(psi_new)
    
    # compute prior change in state evolution (t>=2) only
    # sum_t (eta_t^T QM eta_t)
    S_old <- 0
    S_new <- 0
    if (Tn >= 2) {
      for (t in 2:Tn) {
        eta_old <- delta[t, ] - phi * delta[t - 1, ]
        eta_new <- delta[t, ] - phi_new * delta[t - 1, ]
        S_old <- S_old + quad_QM(eta_old)
        S_new <- S_new + quad_QM(eta_new)
      }
    }
    
    d_state <- -0.5 * tau_u * (S_new - S_old)
    
    # phi prior (trunc normal)
    d_phi_prior <- log_prior_phi(phi_new) - log_prior_phi(phi)
    
    # Jacobian for transform psi -> phi in MH target when proposing on psi:
    # log |dphi/dpsi| = log(1 - phi^2)
    d_jac <- log(1 - phi_new^2) - log(1 - phi^2)
    
    log_alpha_phi <- d_state + d_phi_prior + d_jac
    
    if (log(runif(1)) < log_alpha_phi) {
      phi <- phi_new
      acc_phi <- acc_phi + 1
    }
    
    # =====================================================
    # (D) Update kappa (MH on log scale)
    # Likelihood changes, state prior unchanged.
    # Include kappa prior + Jacobian for xi=log(kappa): (xi' - xi)
    # =====================================================
    prop_kappa <- prop_kappa + 1
    
    xi <- log(kappa)
    xi_new <- xi + rnorm(1, 0, s_kappa)
    kappa_new <- exp(xi_new)
    
    # log-likelihood difference (all times)
    ll_old_all <- loglik_all(Y, U, kappa)
    ll_new_all <- loglik_all(Y, U, kappa_new)
    d_ll_k <- ll_new_all - ll_old_all
    
    # prior on kappa (lognormal on kappa): log p(kappa) = dnorm(log kappa)+const - log kappa
    # Here we used log_prior_kappa(kappa) = dnorm(log kappa), so we need include Jacobian separately.
    d_k_prior <- log_prior_kappa(kappa_new) - log_prior_kappa(kappa)
    
    # Jacobian for xi proposal (kappa = exp(xi)): add (xi_new - xi)
    d_jac_k <- (xi_new - xi)
    
    log_alpha_k <- d_ll_k + d_k_prior + d_jac_k
    
    if (log(runif(1)) < log_alpha_k) {
      kappa <- kappa_new
      acc_kappa <- acc_kappa + 1
    }
    
    # =====================================================
    # (E) Save draws
    # =====================================================
    if (iter > burn && ((iter - burn) %% thin == 0)) {
      saved <- saved + 1
      out_delta[saved, , ] <- delta
      out_phi[saved] <- phi
      out_tau_u[saved] <- tau_u
      out_kappa[saved] <- kappa
    }
    
    # progress
    if (verbose && (iter %% max(1, floor(n_iter / 10)) == 0)) {
      cat(sprintf("iter %d/%d | acc(delta)=%.3f acc(phi)=%.3f acc(kappa)=%.3f | phi=%.3f tau=%.3f kappa=%.3f\n",
                  iter, n_iter,
                  acc_delta / max(1, prop_delta),
                  acc_phi / max(1, prop_phi),
                  acc_kappa / max(1, prop_kappa),
                  phi, tau_u, kappa))
    }
  }
  
  list(
    samples = list(
      delta = out_delta,   # B x T x m
      phi   = out_phi,     # B
      tau_u = out_tau_u,   # B
      kappa = out_kappa    # B
    ),
    accept = list(
      delta = acc_delta / max(1, prop_delta),
      phi   = acc_phi / max(1, prop_phi),
      kappa = acc_kappa / max(1, prop_kappa)
    ),
    cache = list(
      QM = QM, diag_QMinv = diag_QMinv,
      final_delta = delta, final_U = U
    ),
    dims = list(T = Tn, S = S, m = m, B = B)
  )
}

# =========================================================
# Example usage (you must provide Y, M, W)
# ---------------------------------------------------------
# library(Matrix)
# T <- 20; S <- 200; m <- 20
# Y <- matrix(rpois(T*S, 5), T, S)
# W <- Matrix(0, S, S, sparse=TRUE)  # <-- build adjacency properly
# M <- matrix(rnorm(S*m), S, m)      # <-- replace with actual Moran basis
#
# fit <- mcmc_visits_moran_nb(Y, M, W, n_iter=2000, burn=500, thin=5, verbose=TRUE)
# str(fit$samples)
# fit$accept
# =========================================================


fit <- mcmc_visits_moran_nb(Y, M, W, n_iter=10000, burn=1000, thin=5, s_delta=0.05, s_kappa=0.03, verbose=TRUE)
fit$accept
dim(fit$samples$delta)
dim(fit$samples$delta)
ts.plot(fit$samples$delta[,106,35])
ts.plot(fit$samples$phi)
ts.plot(fit$samples$tau_u)
ts.plot(fit$samples$kappa)



# RCPP version
library(Rcpp)
library(RcppArmadillo)
# sparse W 쓰면
library(Matrix)

sourceCpp("exposure_layer.cpp")

# Y: T x S, M: S x m, W: S x S (matrix or dgCMatrix)
fit <- exposure_layer_cpp(
  Y = Y,
  M = M,
  W_in = W,
  n_iter = 50000, burn = 1000, thin = 5,
  a_tau = 1, b_tau = 0.1,
  sigma_phi = 0.5,
  mu_log_kappa = 0, sd_log_kappa = 1,
  s_delta = 0.02, s_phi = 0.15, s_kappa = 0.01,
  jitter = 1e-6,
  verbose = TRUE
)

str(fit$samples$delta)  # dim: B x T x m
fit$accept

n<-dim(fit$samples$delta)[2]
m<-dim(fit$samples$delta)[3]

par(mfrow = c(2,2))
for(i in 1:n){
  for(j in 1:m){
    ts.plot(fit$samples$delta[,i,j], main = paste0(i,"_",j))
  }
}
ts.plot(fit$samples$delta[,106,35])
# 1에 가깝게 나왔음 - 이 얘기는 이전 시점이 거의 결정적으로 영향을 미친다는 것
ts.plot(fit$samples$phi[2000:10000])
# acceptancerate 너무 높아서 다시 하면 괜찮지 않을까?
ts.plot(fit$samples$tau_u[2000:10000])
ts.plot(fit$samples$kappa[2000:10000])

delta_post <- colMeans(fit$samples$delta, dim = 1)



# delta_post: T x m
# M: S x m

U_post <- delta_post %*% t(M) # 결과: T x S
dim(U_post)
# [1] T S
# 반드시 S행이어야 함
cell_lat<- cells$lat_bin
cell_lng<- cells$lng_bin

coords <- data.frame(
  cell_id = 1:S,
  lon = cell_lng,   # length S
  lat = cell_lat    # length S
)

t0 <- 10

plot_df <- coords
plot_df$u <- U_post[t0, ]

ggplot(plot_df, aes(x = lon, y = lat, color = u)) +
  geom_point(size = 2) +
  scale_color_viridis_c(option = "plasma") +
  coord_equal() +
  labs(
    title = paste("Spatial effect (U) at time", t0),
    color = "u_ts"
  ) +
  theme_minimal()


# stan version
library(Matrix)

# QM: m x m (dense)
QM <- fit$cache$QM  # 또는 네가 만든 QM
# QM^{-1}의 chol (lower)
QMinv <- solve(QM)
L_QMinv <- t(chol(QMinv))   # chol은 upper를 주니까 lower로 바꿔줌

stan_data <- list(
  T = nrow(Y),
  S = ncol(Y),
  m = ncol(M),
  Y = apply(Y, c(1,2), as.integer),
  M = M,
  L_QMinv = L_QMinv,
  a_tau = 1,
  b_tau = 0.1,
  sigma_phi = 0.5,
  mu_log_kappa = 0,
  sd_log_kappa = 1
)

library(cmdstanr)
mod <- cmdstan_model("02_modeling/stan/exposure_layer.stan")

fit_stan <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.9,
  max_treedepth = 12
)

library(cmdstanr)
library(posterior)
library(bayesplot)
library(ggplot2)


draws <- fit_stan$draws()  # posterior draws object

# scalar traceplots
bayesplot::mcmc_trace(
  draws,
  pars = c("phi", "tau_u", "kappa")
)

# delta parameter
t_pick <- c(1:106)   # 보고 싶은 time index들
j_pick <- c(1:40)     # 보고 싶은 basis index들
pars_delta <- as.vector(outer(
  t_pick, j_pick,
  FUN = function(t, j) sprintf("delta[%d,%d]", t, j)
))

p <- bayesplot::mcmc_trace(draws, pars = pars_delta)

ggsave(
  filename = "trace_delta.png",
  plot     = p,
  width    = 12,
  height   = 8,
  dpi      = 300
)

# draws -> matrix로 변환 (iterations x variables)
delta_draws <- as_draws_matrix(draws, variable = "delta")  # posterior 패키지

# column mean: 각 delta[t,j]의 posterior mean
delta_mean_vec <- colMeans(delta_draws)  # named vector, names like "delta[10,35]"

# T x m 행렬로 재구성
Tn <- stan_data$T
m  <- stan_data$m

delta_post_stan <- matrix(NA_real_, nrow = Tn, ncol = m)
colnames(delta_post_stan) <- paste0("b", 1:m)

for (t in 1:Tn) {
  for (j in 1:m) {
    nm <- sprintf("delta[%d,%d]", t, j)
    delta_post_stan[t, j] <- delta_mean_vec[nm]
  }
}

U_post_stan <- delta_post_stan %*% t(M)   # (T x m) %*% (m x S) = T x S

# coords 준비 (너 코드 그대로)
S <- ncol(Y)
coords <- data.frame(
  cell_id = 1:S,
  lon = cells$lng_bin,
  lat = cells$lat_bin
)

u_min <- min(U_post_stan, na.rm = TRUE)
u_max <- max(U_post_stan, na.rm = TRUE)

par(mfrow = c(2,2))

for(i in 1:(dim(U_post_stan)[1]-50)){
  t0 <- i
  plot_df <- coords
  plot_df$u <- U_post_stan[t0, ]
  
  p <- ggplot(plot_df, aes(x = lon, y = lat, color = u)) +
    geom_point(size = 2) +
    scale_color_viridis_c(
      option = "plasma",
      limits = c(u_min, u_max)
    ) +
    coord_equal() +
    labs(
      title = paste("Stan posterior mean spatial effect (U) at time", sort(week_bin)[t0]),
      color = "u_ts"
    ) +
    theme_minimal()
  
  print(p)
}

exp(-2)
exp(2)

