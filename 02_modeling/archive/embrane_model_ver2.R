rm(list = ls())
set.seed(123)

### =========================================================
### 0) Utilities
### =========================================================
log_sum_exp <- function(x){
  m <- max(x)
  if(is.infinite(m)) return(m)
  m + log(sum(exp(x-m)))
}
center_sum0 <- function(x) x - mean(x)

logprior_gamma <- function(x, a, b){
  if(x<=0) return(-Inf)
  dgamma(x, shape=a, rate=b, log=TRUE)
}
logprior_invgamma <- function(s2, a, b){
  if(s2<=0) return(-Inf)
  a*log(b) - lgamma(a) - (a+1)*log(s2) - b/s2
}
logprior_truncN0 <- function(x, sd){
  if(x < 0) return(-Inf)
  dnorm(x, 0, sd, log=TRUE)
}

### =========================================================
### 1) Grid + 8-neighborhood adjacency
### =========================================================
nx <- 3; ny <- 3
S <- nx*ny
coords <- expand.grid(x=1:nx, y=1:ny)
cell_center <- as.matrix(coords)

W <- matrix(0, S, S)
for(i in 1:S){
  for(j in 1:S){
    if(i==j) next
    dx <- abs(coords$x[i]-coords$x[j])
    dy <- abs(coords$y[i]-coords$y[j])
    if(dx<=1 && dy<=1 && (dx+dy)>0) W[i,j] <- 1
  }
}
nbr_list <- lapply(1:S, function(s) which(W[s,]==1))
rev_nbr_list <- lapply(1:S, function(s) which(W[,s]==1))
deg <- sapply(nbr_list, length)
deg[deg==0] <- 1

Wavg_vec <- function(x_vec){
  out <- numeric(S)
  for(s in 1:S){
    out[s] <- mean(x_vec[nbr_list[[s]]])
  }
  out
}

### =========================================================
### 2) Covariates: Holiday + land-use (4 types + road)
### =========================================================
T <- 10
H <- rbinom(T, 1, 0.2)

land_levels <- c("res","com","mtnriv","road")
L <- sample(land_levels, S, TRUE, prob=c(0.45,0.30,0.15,0.10))

# design: intercept + holiday + com + mtnriv + road (res baseline)
X_design <- function(t, s){
  c(1,
    H[t],
    as.integer(L[s]=="com"),
    as.integer(L[s]=="mtnriv"),
    as.integer(L[s]=="road"))
}
p <- 5

### =========================================================
### 3) TRUE parameters for 3-layer STAR + observation models
### =========================================================
# (0) Exposure layer: log lambda_{t,s} follows STAR, E_{t,s} ~ NegBin(mu=exp(loglambda), size=kappa_E)
alpha_e_true <- 3.5
psi_true       <- c(0.0, 0.25, 0.35, -0.90, -1.20)  # slopes on X_design (includes intercept term too; alpha_e_true adds extra)
phi_e_true     <- 0.60
rho_e_true     <- 0.20
sigma_e2_true  <- 0.25^2
kappa_E_true   <- 25

# (1) Conversion layer: eta_{t,s} follows STAR, N_{t,s} ~ NegBin(mu=exp(loglambda + eta), size=kappa_C)
alpha_c_true <- -3.0
beta_true    <- c(0.3, 0.35, 0.25, -0.15, -0.40)
phi_c_true   <- 0.55
rho_c_true   <- 0.25
sigma_c2_true <- 0.35^2
kappa_C_true <- 12

# (2) Spending layer: theta_{t,s} follows STAR, zbar ~ N(theta, sigma_y2/M)
alpha_y_true <- 3.0
alpha_true   <- c(-0.05, -0.10, 0.10, 0.00, 0.05)
phi_y_true   <- 0.60
rho_y_true   <- 0.20
sigma_th2_true <- 0.20^2
sigma_y2_true  <- 0.25^2

### =========================================================
### 4) Simulate latent STAR states (lagged-neighbor STAR)
### =========================================================
simulate_star <- function(alpha0, beta, phi, rho, sig2){
  Xarr <- array(0, dim=c(T,S,p))
  for(t in 1:T) for(s in 1:S) Xarr[t,s,] <- X_design(t,s)
  
  x <- matrix(0, T, S)
  # initialize t=1
  mu1 <- alpha0 + (Xarr[1,,] %*% beta)
  x[1,] <- as.numeric(mu1) + rnorm(S, 0, sqrt(sig2/(1-phi^2+1e-6)))
  
  for(t in 2:T){
    prev <- x[t-1,]
    prev_nbr_mean <- Wavg_vec(prev)
    mu <- alpha0 + (Xarr[t,,] %*% beta) + phi*prev + rho*prev_nbr_mean
    x[t,] <- as.numeric(mu) + rnorm(S, 0, sqrt(sig2))
  }
  list(state=x, Xarr=Xarr)
}

# Exposure latent loglambda (this is log lambda_{t,s})
sim_loglambda <- simulate_star(alpha_e_true, psi_true, phi_e_true, rho_e_true, sigma_e2_true)
loglambda_true <- sim_loglambda$state
Xarr <- sim_loglambda$Xarr

# Conversion latent eta
sim_eta <- simulate_star(alpha_c_true, beta_true, phi_c_true, rho_c_true, sigma_c2_true)
eta_true <- sim_eta$state

# Spending latent theta
sim_theta <- simulate_star(alpha_y_true, alpha_true, phi_y_true, rho_y_true, sigma_th2_true)
theta_true <- sim_theta$state

### =========================================================
### 5) Simulate Exposure E_{t,s}, Conversion counts N_{t,s}, event-level data
### =========================================================
# Exposure observed
E_obs <- matrix(0, T, S)

for(t in 1:T){
  for(s in 1:S){
    lam <- exp(loglambda_true[t,s])
    E_obs[t,s] <- rnbinom(1, size=kappa_E_true, mu=lam)
  }
}

# Conversion observed given latent exposure intensity + eta
N_ts_true <- matrix(0, T, S)
for(t in 1:T){
  for(s in 1:S){
    mu <- exp(loglambda_true[t,s] + eta_true[t,s])
    N_ts_true[t,s] <- rnbinom(1, size=kappa_C_true, mu=mu)
  }
}

# create event-level list from N_ts_true
K <- sum(N_ts_true)
t_k <- integer(K)
C_true <- integer(K)
idx <- 1
for(t in 1:T){
  for(s in 1:S){
    n <- N_ts_true[t,s]
    if(n>0){
      t_k[idx:(idx+n-1)] <- t
      C_true[idx:(idx+n-1)] <- s
      idx <- idx+n
    }
  }
}

# log-amount per event
logy <- rnorm(K, mean = mapply(function(t,s) theta_true[t,s], t_k, C_true),
              sd = sqrt(sigma_y2_true))

### =========================================================
### 6) Latent vs hard assignment and trajectory-like prior pieces
### =========================================================
lat_rate <- 0.10
is_lat <- rbinom(K, 1, lat_rate)==1

mu_k <- cell_center[C_true,] + matrix(rnorm(2*K, 0, 0.25), K, 2)
Delta_t <- rexp(K, rate=1/2)
Delta_d <- rexp(K, rate=1/1.5)
Delta_d[!is_lat] <- 0

Kcand <- min(9, 6)
dist_to_cells <- function(mu){
  d <- (cell_center[,1]-mu[1])^2 + (cell_center[,2]-mu[2])^2
  order(d)[1:Kcand]
}
Nk_list <- lapply(1:K, function(k) dist_to_cells(mu_k[k,]))

compute_pi0 <- function(sigma0_2, a_t, a_d){
  pi0 <- vector("list", K)
  for(k in 1:K){
    cand <- Nk_list[[k]]
    g <- exp(a_t*Delta_t[k] + a_d*Delta_d[k])
    s2 <- sigma0_2 * g
    dx <- cell_center[cand,1] - mu_k[k,1]
    dy <- cell_center[cand,2] - mu_k[k,2]
    logw <- -log(2*pi*s2) - 0.5*(dx^2+dy^2)/s2
    w <- exp(logw - max(logw))
    w <- w/sum(w)
    pi0[[k]] <- list(cand=cand, prob=w)
  }
  pi0
}

### =========================================================
### 7) Aggregation (counts + SumLog)
### =========================================================
aggregate_from_C_full <- function(C_now){
  N <- matrix(0, T, S)
  Mts <- matrix(0, T, S)
  SumLog <- matrix(0, T, S)
  for(k in 1:K){
    t <- t_k[k]; s <- C_now[k]
    N[t,s] <- N[t,s] + 1
    Mts[t,s] <- Mts[t,s] + 1
    SumLog[t,s] <- SumLog[t,s] + logy[k]
  }
  list(N=N, M=Mts, SumLog=SumLog)
}

### =========================================================
### 8) Cell-day loglik: (exposure is not used here) conversion uses loglambda
### =========================================================
calc_cell_loglik_star <- function(t, s, N_val, M_val, SumLog_val,
                                  loglambda_mat, eta_mat, theta_mat,
                                  kappa_C, sigma_y2){
  
  # conversion: mu = exp(loglambda + eta)
  mu <- exp(loglambda_mat[t,s] + eta_mat[t,s])
  ll_conv <- dnbinom(N_val, size=kappa_C, mu=mu, log=TRUE)
  
  # spending
  ll_spend <- 0
  if(M_val > 0){
    zbar <- SumLog_val / M_val
    sd_val <- sqrt(sigma_y2 / M_val)
    ll_spend <- dnorm(zbar, mean=theta_mat[t,s], sd=sd_val, log=TRUE)
  }
  ll_conv + ll_spend
}

### =========================================================
### 9) STAR prior log-density via innovations residuals
### =========================================================
star_residuals <- function(x_mat, alpha0, beta, phi, rho, Xarr_use){
  r <- matrix(0, T, S)
  for(t in 2:T){
    prev <- x_mat[t-1,]
    prev_nbr <- Wavg_vec(prev)
    mu <- alpha0 + (Xarr_use[t,,] %*% beta) + phi*prev + rho*prev_nbr
    r[t,] <- x_mat[t,] - as.numeric(mu)
  }
  r
}

logprior_star <- function(x_mat, alpha0, beta, phi, rho, sig2, Xarr_use){
  r <- star_residuals(x_mat, alpha0, beta, phi, rho, Xarr_use)
  ss <- sum(r[2:T,]^2)
  -0.5*(T-1)*S*log(sig2) - 0.5*ss/sig2
}

# full recompute (toy) delta for local change
delta_star_prior_local <- function(x_mat, t, s, x_new, alpha0, beta, phi, rho, sig2, Xarr_use){
  r_old <- star_residuals(x_mat, alpha0, beta, phi, rho, Xarr_use)
  ss_old <- sum(r_old[2:T,]^2)
  
  x_prop <- x_mat
  x_prop[t,s] <- x_new
  r_new <- star_residuals(x_prop, alpha0, beta, phi, rho, Xarr_use)
  ss_new <- sum(r_new[2:T,]^2)
  
  (-0.5*ss_new/sig2) - (-0.5*ss_old/sig2)
}

### =========================================================
### 10) Latent assignment update (incremental) -- uses loglambda
### =========================================================
update_C_lat_incremental_star <- function(C_now, agg_list, pi0_list,
                                          loglambda_mat, eta_mat, theta_mat,
                                          kappa_C, sigma_y2){
  
  N <- agg_list$N
  Mts <- agg_list$M
  SumLog <- agg_list$SumLog
  lat_ids <- which(is_lat)
  
  for(k in lat_ids){
    t <- t_k[k]
    val_k <- logy[k]
    s_curr <- C_now[k]
    
    cand <- pi0_list[[k]]$cand
    pr0  <- pi0_list[[k]]$prob
    
    # remove from current
    N[t, s_curr]      <- N[t, s_curr] - 1
    Mts[t, s_curr]    <- Mts[t, s_curr] - 1
    SumLog[t, s_curr] <- SumLog[t, s_curr] - val_k
    if(Mts[t, s_curr]==0) SumLog[t, s_curr] <- 0
    
    ll_curr_removed <- calc_cell_loglik_star(
      t, s_curr, N[t,s_curr], Mts[t,s_curr], SumLog[t,s_curr],
      loglambda_mat, eta_mat, theta_mat, kappa_C, sigma_y2
    )
    
    log_probs <- numeric(length(cand))
    
    for(ii in seq_along(cand)){
      s_cand <- cand[ii]
      
      # add to candidate
      N[t, s_cand]      <- N[t, s_cand] + 1
      Mts[t, s_cand]    <- Mts[t, s_cand] + 1
      SumLog[t, s_cand] <- SumLog[t, s_cand] + val_k
      
      ll_cand_added <- calc_cell_loglik_star(
        t, s_cand, N[t,s_cand], Mts[t,s_cand], SumLog[t,s_cand],
        loglambda_mat, eta_mat, theta_mat, kappa_C, sigma_y2
      )
      
      ll_total <- if(s_cand==s_curr) ll_cand_added else (ll_curr_removed + ll_cand_added)
      log_probs[ii] <- log(pr0[ii]) + ll_total
      
      # revert
      N[t, s_cand]      <- N[t, s_cand] - 1
      Mts[t, s_cand]    <- Mts[t, s_cand] - 1
      SumLog[t, s_cand] <- SumLog[t, s_cand] - val_k
      if(Mts[t, s_cand]==0) SumLog[t, s_cand] <- 0
    }
    
    log_probs <- log_probs - log_sum_exp(log_probs)
    probs <- exp(log_probs)
    s_new <- sample(cand, 1, prob=probs)
    
    # commit
    C_now[k] <- s_new
    N[t, s_new]      <- N[t, s_new] + 1
    Mts[t, s_new]    <- Mts[t, s_new] + 1
    SumLog[t, s_new] <- SumLog[t, s_new] + val_k
  }
  
  list(C_now=C_now, agg=list(N=N, M=Mts, SumLog=SumLog))
}

### =========================================================
### 11) Location params update (sigma0_2, a_t, a_d) -- unchanged
### =========================================================
logpi_mass <- function(plist, C){
  lsum <- 0
  lat_ids <- which(is_lat)
  for(k in lat_ids){
    idx <- match(C[k], plist[[k]]$cand)
    if(is.na(idx)) return(-Inf)
    lsum <- lsum + log(plist[[k]]$prob[idx])
  }
  lsum
}

update_loc_params <- function(sigma0_2, a_t, a_d, C_now,
                              step_logsig=0.15, step_at=0.10, step_ad=0.10,
                              a0=2, b0=0.5, sd_at=1, sd_ad=1){
  
  pi0_cur <- compute_pi0(sigma0_2, a_t, a_d)
  lp_cur <- logpi_mass(pi0_cur, C_now) +
    logprior_invgamma(sigma0_2, a0, b0) +
    logprior_truncN0(a_t, sd_at) +
    logprior_truncN0(a_d, sd_ad)
  
  sigma0_2_prop <- exp(log(sigma0_2) + rnorm(1, 0, step_logsig))
  a_t_prop <- a_t + rnorm(1, 0, step_at)
  a_d_prop <- a_d + rnorm(1, 0, step_ad)
  
  pi0_prop <- compute_pi0(sigma0_2_prop, a_t_prop, a_d_prop)
  lp_prop <- logpi_mass(pi0_prop, C_now) +
    logprior_invgamma(sigma0_2_prop, a0, b0) +
    logprior_truncN0(a_t_prop, sd_at) +
    logprior_truncN0(a_d_prop, sd_ad)
  
  if(log(runif(1)) < (lp_prop - lp_cur)){
    list(sigma0_2=sigma0_2_prop, a_t=a_t_prop, a_d=a_d_prop, pi0_list=pi0_prop, acc=1)
  } else {
    list(sigma0_2=sigma0_2, a_t=a_t, a_d=a_d, pi0_list=pi0_cur, acc=0)
  }
}

### =========================================================
### 12) Exposure block: update (loglambda, alpha_e, psi, phi_e, rho_e, sigma_e2, kappa_E)
### =========================================================
update_loglambda_localMH <- function(loglambda_mat, E_obs,
                                     alpha0, beta, phi, rho, sig2, kappa_E,
                                     step_ll=0.20, Xarr_use){
  
  for(t in 1:T){
    for(s in 1:S){
      cur <- loglambda_mat[t,s]
      prop <- cur + rnorm(1,0,step_ll)
      
      ll_cur  <- dnbinom(E_obs[t,s], size=kappa_E, mu=exp(cur), log=TRUE)
      ll_prop <- dnbinom(E_obs[t,s], size=kappa_E, mu=exp(prop), log=TRUE)
      dll <- ll_prop - ll_cur
      
      dlp <- delta_star_prior_local(loglambda_mat, t, s, prop, alpha0, beta, phi, rho, sig2, Xarr_use)
      
      if(log(runif(1)) < (dll + dlp)){
        loglambda_mat[t,s] <- prop
      }
    }
  }
  loglambda_mat
}

logpost_expo_params <- function(alpha0, beta, phi, rho, sig2, loglambda_mat, Xarr_use){
  lp <- dnorm(alpha0, 0, 3, log=TRUE) + sum(dnorm(beta, 0, 1, log=TRUE))
  lp <- lp + dnorm(phi, 0, 0.5, log=TRUE) + dnorm(rho, 0, 0.5, log=TRUE)
  if(abs(phi) + abs(rho) >= 1) lp <- lp - 50
  lp + logprior_star(loglambda_mat, alpha0, beta, phi, rho, sig2, Xarr_use)
}

update_expo_params <- function(loglambda_mat, E_obs,
                               alpha0, beta, phi, rho, sig2, kappa_E,
                               step_alpha0=0.08, step_beta=0.06, step_phi=0.03, step_rho=0.03,
                               a_sig=2, b_sig=0.2, Xarr_use){
  
  # 1) update loglambda given params
  loglambda_mat <- update_loglambda_localMH(loglambda_mat, E_obs, alpha0, beta, phi, rho, sig2, kappa_E,
                                            step_ll=0.20, Xarr_use=Xarr_use)
  
  # 2) MH alpha0
  lp_cur <- logpost_expo_params(alpha0, beta, phi, rho, sig2, loglambda_mat, Xarr_use)
  prop <- alpha0 + rnorm(1,0,step_alpha0)
  lp_prop <- logpost_expo_params(prop, beta, phi, rho, sig2, loglambda_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) alpha0 <- prop
  
  # 3) MH beta (vector)
  lp_cur <- logpost_expo_params(alpha0, beta, phi, rho, sig2, loglambda_mat, Xarr_use)
  beta_prop <- beta + rnorm(length(beta), 0, step_beta)
  lp_prop <- logpost_expo_params(alpha0, beta_prop, phi, rho, sig2, loglambda_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) beta <- beta_prop
  
  # 4) MH phi,rho
  lp_cur <- logpost_expo_params(alpha0, beta, phi, rho, sig2, loglambda_mat, Xarr_use)
  phi_prop <- phi + rnorm(1,0,step_phi)
  rho_prop <- rho + rnorm(1,0,step_rho)
  lp_prop <- logpost_expo_params(alpha0, beta, phi_prop, rho_prop, sig2, loglambda_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)){
    phi <- phi_prop; rho <- rho_prop
  }
  
  # 5) IG update sig2
  r <- star_residuals(loglambda_mat, alpha0, beta, phi, rho, Xarr_use)
  ss <- sum(r[2:T,]^2)
  n <- (T-1)*S
  sig2 <- 1/rgamma(1, shape=a_sig + 0.5*n, rate=b_sig + 0.5*ss)
  
  # 6) update kappa_E (MH on log-scale)
  logpost_logk <- function(logk){
    kk <- exp(logk)
    ll <- 0
    for(t in 1:T) for(s in 1:S){
      ll <- ll + dnbinom(E_obs[t,s], size=kk, mu=exp(loglambda_mat[t,s]), log=TRUE)
    }
    ll + dlnorm(kk, meanlog=log(20), sdlog=0.6, log=TRUE) + logk
  }
  logk_cur <- log(kappa_E)
  logk_prop <- logk_cur + rnorm(1,0,0.08)
  if(log(runif(1)) < (logpost_logk(logk_prop) - logpost_logk(logk_cur))){
    kappa_E <- exp(logk_prop)
  }
  
  list(loglambda=loglambda_mat, alpha0=alpha0, beta=beta, phi=phi, rho=rho, sig2=sig2, kappa_E=kappa_E)
}

### =========================================================
### 13) Conversion block: update (eta, alpha_c, beta_c, phi_c, rho_c, sigma_c2, kappa_C)
###     (LIKELIHOOD uses loglambda + eta; Option A centering applied)
### =========================================================
update_eta_localMH <- function(eta_mat, N, loglambda_mat,
                               alpha0, beta, phi, rho, sig2, kappa_C,
                               step_eta=0.20, Xarr_use){
  
  for(t in 1:T){
    for(s in 1:S){
      cur <- eta_mat[t,s]
      prop <- cur + rnorm(1,0,step_eta)
      
      ll_cur  <- dnbinom(N[t,s], size=kappa_C, mu=exp(loglambda_mat[t,s] + cur), log=TRUE)
      ll_prop <- dnbinom(N[t,s], size=kappa_C, mu=exp(loglambda_mat[t,s] + prop), log=TRUE)
      dll <- ll_prop - ll_cur
      
      dlp <- delta_star_prior_local(eta_mat, t, s, prop, alpha0, beta, phi, rho, sig2, Xarr_use)
      
      if(log(runif(1)) < (dll + dlp)){
        eta_mat[t,s] <- prop
      }
    }
    # Option A centering (time-specific)
    eta_mat[t,] <- eta_mat[t,] - mean(eta_mat[t,])
  }
  eta_mat
}

logpost_conv_params <- function(alpha0, beta, phi, rho, sig2, eta_mat, Xarr_use){
  lp <- dnorm(alpha0, 0, 3, log=TRUE) + sum(dnorm(beta, 0, 1, log=TRUE))
  lp <- lp + dnorm(phi, 0, 0.5, log=TRUE) + dnorm(rho, 0, 0.5, log=TRUE)
  if(abs(phi) + abs(rho) >= 1) lp <- lp - 50
  lp + logprior_star(eta_mat, alpha0, beta, phi, rho, sig2, Xarr_use)
}

update_conv_params <- function(eta_mat, N, loglambda_mat,
                               alpha0, beta, phi, rho, sig2, kappa_C,
                               step_alpha0=0.08, step_beta=0.06, step_phi=0.03, step_rho=0.03,
                               a_sig=2, b_sig=0.2, Xarr_use){
  
  # 1) update eta
  eta_mat <- update_eta_localMH(eta_mat, N, loglambda_mat, alpha0, beta, phi, rho, sig2, kappa_C,
                                step_eta=0.20, Xarr_use=Xarr_use)
  
  # 2) MH alpha0
  lp_cur <- logpost_conv_params(alpha0, beta, phi, rho, sig2, eta_mat, Xarr_use)
  prop <- alpha0 + rnorm(1,0,step_alpha0)
  lp_prop <- logpost_conv_params(prop, beta, phi, rho, sig2, eta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) alpha0 <- prop
  
  # 3) MH beta
  lp_cur <- logpost_conv_params(alpha0, beta, phi, rho, sig2, eta_mat, Xarr_use)
  beta_prop <- beta + rnorm(length(beta), 0, step_beta)
  lp_prop <- logpost_conv_params(alpha0, beta_prop, phi, rho, sig2, eta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) beta <- beta_prop
  
  # 4) MH phi,rho
  lp_cur <- logpost_conv_params(alpha0, beta, phi, rho, sig2, eta_mat, Xarr_use)
  phi_prop <- phi + rnorm(1,0,step_phi)
  rho_prop <- rho + rnorm(1,0,step_rho)
  lp_prop <- logpost_conv_params(alpha0, beta, phi_prop, rho_prop, sig2, eta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)){
    phi <- phi_prop; rho <- rho_prop
  }
  
  # enforce Option A centering again after parameter updates (safe)
  for(t in 1:T) eta_mat[t,] <- eta_mat[t,] - mean(eta_mat[t,])
  
  # 5) IG update sig2
  r <- star_residuals(eta_mat, alpha0, beta, phi, rho, Xarr_use)
  ss <- sum(r[2:T,]^2)
  n <- (T-1)*S
  sig2 <- 1/rgamma(1, shape=a_sig + 0.5*n, rate=b_sig + 0.5*ss)
  
  # 6) update kappa_C (MH on log-scale)
  logpost_logk <- function(logk){
    kk <- exp(logk)
    ll <- 0
    for(t in 1:T) for(s in 1:S){
      ll <- ll + dnbinom(N[t,s], size=kk, mu=exp(loglambda_mat[t,s] + eta_mat[t,s]), log=TRUE)
    }
    ll + dlnorm(kk, meanlog=log(10), sdlog=0.5, log=TRUE) + logk
  }
  logk_cur <- log(kappa_C)
  logk_prop <- logk_cur + rnorm(1,0,0.08)
  if(log(runif(1)) < (logpost_logk(logk_prop) - logpost_logk(logk_cur))){
    kappa_C <- exp(logk_prop)
  }
  
  list(eta=eta_mat, alpha0=alpha0, beta=beta, phi=phi, rho=rho, sig2=sig2, kappa_C=kappa_C)
}

### =========================================================
### 14) Spending block: unchanged (theta prior + zbar likelihood)
### =========================================================
update_theta_localMH <- function(theta_mat, SumLog, Mts,
                                 alpha0, beta, phi, rho, sig2, sigma_y2,
                                 step_th=0.15, Xarr_use){
  
  for(t in 1:T){
    for(s in 1:S){
      cur <- theta_mat[t,s]
      prop <- cur + rnorm(1,0,step_th)
      
      dll <- 0
      if(Mts[t,s] > 0){
        zbar <- SumLog[t,s]/Mts[t,s]
        sd <- sqrt(sigma_y2 / Mts[t,s])
        dll <- dnorm(zbar, mean=prop, sd=sd, log=TRUE) - dnorm(zbar, mean=cur, sd=sd, log=TRUE)
      }
      
      dlp <- delta_star_prior_local(theta_mat, t, s, prop, alpha0, beta, phi, rho, sig2, Xarr_use)
      if(log(runif(1)) < (dll + dlp)){
        theta_mat[t,s] <- prop
      }
    }
  }
  theta_mat
}

logpost_spend_params <- function(alpha0, beta, phi, rho, sig2, theta_mat, Xarr_use){
  lp <- dnorm(alpha0, 0, 3, log=TRUE) + sum(dnorm(beta, 0, 1, log=TRUE))
  lp <- lp + dnorm(phi, 0, 0.5, log=TRUE) + dnorm(rho, 0, 0.5, log=TRUE)
  if(abs(phi)+abs(rho) >= 1) lp <- lp - 50
  lp + logprior_star(theta_mat, alpha0, beta, phi, rho, sig2, Xarr_use)
}

update_spend_params <- function(theta_mat, SumLog, Mts,
                                alpha0, beta, phi, rho, sig2, sigma_y2,
                                step_alpha0=0.08, step_beta=0.06, step_phi=0.03, step_rho=0.03,
                                a_sig=2, b_sig=0.2, Xarr_use){
  
  theta_mat <- update_theta_localMH(theta_mat, SumLog, Mts, alpha0, beta, phi, rho, sig2, sigma_y2,
  
                                    step_th=0.15, Xarr_use=Xarr_use)
  lp_cur <- logpost_spend_params(alpha0, beta, phi, rho, sig2, theta_mat, Xarr_use)
  prop <- alpha0 + rnorm(1,0,step_alpha0)
  lp_prop <- logpost_spend_params(prop, beta, phi, rho, sig2, theta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) alpha0 <- prop
  
  lp_cur <- logpost_spend_params(alpha0, beta, phi, rho, sig2, theta_mat, Xarr_use)
  beta_prop <- beta + rnorm(length(beta), 0, step_beta)
  lp_prop <- logpost_spend_params(alpha0, beta_prop, phi, rho, sig2, theta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)) beta <- beta_prop
  
  lp_cur <- logpost_spend_params(alpha0, beta, phi, rho, sig2, theta_mat, Xarr_use)
  phi_prop <- phi + rnorm(1,0,step_phi)
  rho_prop <- rho + rnorm(1,0,step_rho)
  lp_prop <- logpost_spend_params(alpha0, beta, phi_prop, rho_prop, sig2, theta_mat, Xarr_use)
  if(log(runif(1)) < (lp_prop-lp_cur)){
    phi <- phi_prop; rho <- rho_prop
  }
  
  r <- star_residuals(theta_mat, alpha0, beta, phi, rho, Xarr_use)
  ss <- sum(r[2:T,]^2)
  n <- (T-1)*S
  sig2 <- 1/rgamma(1, shape=a_sig + 0.5*n, rate=b_sig + 0.5*ss)
  
  rss <- 0
  nobs <- 0
  for(t in 1:T) for(s in 1:S){
    if(Mts[t,s]>0){
      zbar <- SumLog[t,s]/Mts[t,s]
      rss <- rss + Mts[t,s]*(zbar - theta_mat[t,s])^2
      nobs <- nobs + 1
    }
  }
  sigma_y2 <- 1/rgamma(1, shape=a_sig + 0.5*nobs, rate=b_sig + 0.5*rss)
  
  list(theta=theta_mat, alpha0=alpha0, beta=beta, phi=phi, rho=rho, sig2=sig2, sigma_y2=sigma_y2)
}

### =========================================================
### 15) Main MCMC (now 3-layer)
### =========================================================
a_sig <- 2; b_sig <- 0.2
a0 <- 2; b0 <- 0.5
sd_at <- 1; sd_ad <- 1

# init location params
sigma0_2 <- 0.5^2; a_t <- 0.2; a_d <- 0.2
pi0_list <- compute_pi0(sigma0_2, a_t, a_d)

# init latent C by prior for latent ids
C_now <- C_true
for(k in which(is_lat)){
  cand <- pi0_list[[k]]$cand
  C_now[k] <- sample(cand, 1, prob=pi0_list[[k]]$prob)
}
agg <- aggregate_from_C_full(C_now)

# init exposure layer params + state
alpha_e <- 4.0
psi_e   <- rep(0, p)
phi_e <- 0.3
rho_e <- 0.1
sigma_e2 <- 0.6^2
kappa_E <- 20

# heuristic init loglambda ~ log(E_obs + small)
loglambda <- log(E_obs + 0.5)

# init conversion params + eta
alpha_c <- -1.5
beta_c <- rep(0, p)
phi_c <- 0.3
rho_c <- 0.1
sigma_c2 <- 0.5^2
kappa_C <- 10

eta <- log((agg$N + 0.5) / (exp(loglambda) + 1e-6))
for(t in 1:T) eta[t,] <- eta[t,] - mean(eta[t,])  # Option A

# init spending params + theta
alpha_y <- 2.5
beta_y <- rep(0, p)
phi_y <- 0.3
rho_y <- 0.1
sigma_th2 <- 0.4^2
sigma_y2 <- 0.35^2

theta <- matrix(0, T, S)
for(t in 1:T) for(s in 1:S){
  if(agg$M[t,s] > 0) theta[t,s] <- agg$SumLog[t,s]/agg$M[t,s] else theta[t,s] <- mean(logy)
}

niter <- 2500
burn <- 500
thin <- 5
keep_idx <- seq(burn+1, niter, by=thin)
nkeep <- length(keep_idx)

draw_phi_e  <- numeric(nkeep)
draw_rho_e  <- numeric(nkeep)
draw_kappaE <- numeric(nkeep)
draw_sige   <- numeric(nkeep)

draw_beta_c <- matrix(NA, nkeep, p)
draw_phi_c  <- numeric(nkeep)
draw_rho_c  <- numeric(nkeep)
draw_kappaC <- numeric(nkeep)
draw_sigc   <- numeric(nkeep)

draw_beta_y <- matrix(NA, nkeep, p)
draw_phi_y  <- numeric(nkeep)
draw_rho_y  <- numeric(nkeep)
draw_sigth  <- numeric(nkeep)
draw_sigy   <- numeric(nkeep)

draw_sig0   <- numeric(nkeep)
draw_accC   <- numeric(nkeep)

for(it in 1:niter){
  
  # 1) latent assignment update (incremental) uses loglambda
  step1 <- update_C_lat_incremental_star(C_now, agg, pi0_list,
                                         loglambda, eta, theta,
                                         kappa_C, sigma_y2)
  C_now <- step1$C_now
  agg <- step1$agg
  
  # 2) location params update
  step2 <- update_loc_params(sigma0_2, a_t, a_d, C_now,
                             step_logsig=0.12, step_at=0.08, step_ad=0.08,
                             a0=a0, b0=b0, sd_at=sd_at, sd_ad=sd_ad)
  sigma0_2 <- step2$sigma0_2; a_t <- step2$a_t; a_d <- step2$a_d; pi0_list <- step2$pi0_list
  
  # 3) exposure block (NB + STAR)
  stepE <- update_expo_params(loglambda, E_obs,
                              alpha_e, psi_e, phi_e, rho_e, sigma_e2, kappa_E,
                              step_alpha0=0.06, step_beta=0.05, step_phi=0.02, step_rho=0.02,
                              a_sig=a_sig, b_sig=b_sig, Xarr_use=Xarr)
  loglambda <- stepE$loglambda
  alpha_e <- stepE$alpha0; psi_e <- stepE$beta; phi_e <- stepE$phi; rho_e <- stepE$rho
  sigma_e2 <- stepE$sig2; kappa_E <- stepE$kappa_E
  
  # 4) conversion block (NB + STAR, uses loglambda) + Option A
  stepC <- update_conv_params(eta, agg$N, loglambda,
                              alpha_c, beta_c, phi_c, rho_c, sigma_c2, kappa_C,
                              step_alpha0=0.06, step_beta=0.05, step_phi=0.02, step_rho=0.02,
                              a_sig=a_sig, b_sig=b_sig, Xarr_use=Xarr)
  eta <- stepC$eta
  alpha_c <- stepC$alpha0; beta_c <- stepC$beta; phi_c <- stepC$phi; rho_c <- stepC$rho
  sigma_c2 <- stepC$sig2; kappa_C <- stepC$kappa_C
  
  # 5) spending block (Gaussian + STAR)
  stepY <- update_spend_params(theta, agg$SumLog, agg$M,
                               alpha_y, beta_y, phi_y, rho_y, sigma_th2, sigma_y2,
                               step_alpha0=0.06, step_beta=0.05, step_phi=0.02, step_rho=0.02,
                               a_sig=a_sig, b_sig=b_sig, Xarr_use=Xarr)
  theta <- stepY$theta
  alpha_y <- stepY$alpha0; beta_y <- stepY$beta; phi_y <- stepY$phi; rho_y <- stepY$rho
  sigma_th2 <- stepY$sig2; sigma_y2 <- stepY$sigma_y2
  
  if(it %% 200 == 0){
    cat("Iter", it,
        "| expo(phi,rho)=", round(phi_e,3), round(rho_e,3), "kE", round(kappa_E,1),
        "| conv(phi,rho)=", round(phi_c,3), round(rho_c,3), "kC", round(kappa_C,1),
        "| spend(phi,rho)=", round(phi_y,3), round(rho_y,3),
        "| sig0", round(sqrt(sigma0_2),3),
        "\n")
  }
  
  if(it %in% keep_idx){
    kk <- which(keep_idx == it)
    
    draw_phi_e[kk]  <- phi_e
    draw_rho_e[kk]  <- rho_e
    draw_kappaE[kk] <- kappa_E
    draw_sige[kk]   <- sqrt(sigma_e2)
    
    draw_beta_c[kk,] <- beta_c
    draw_phi_c[kk]   <- phi_c
    draw_rho_c[kk]   <- rho_c
    draw_kappaC[kk]  <- kappa_C
    draw_sigc[kk]    <- sqrt(sigma_c2)
    
    draw_beta_y[kk,] <- beta_y
    draw_phi_y[kk]   <- phi_y
    draw_rho_y[kk]   <- rho_y
    draw_sigth[kk]   <- sqrt(sigma_th2)
    draw_sigy[kk]    <- sqrt(sigma_y2)
    
    draw_sig0[kk] <- sqrt(sigma0_2)
    
    lat_ids <- which(is_lat)
    draw_accC[kk] <- mean(C_now[lat_ids] == C_true[lat_ids])
  }
}

### =========================================================
### 16) Summaries + diagnostics
### =========================================================
summ_ci <- function(x){
  c(mean=mean(x), q05=quantile(x,0.05), q50=quantile(x,0.50), q95=quantile(x,0.95))
}

cat("\n===== Parameter recovery (posterior) =====\n")

cat("\n[Exposure] (phi_e, rho_e):\n")
print(rbind(true=c(phi_e_true,rho_e_true),
            post=c(mean(draw_phi_e), mean(draw_rho_e))))

cat("\n[Exposure] kappa_E:\n")
print(rbind(true=kappa_E_true, t(summ_ci(draw_kappaE))))

cat("\n[Conversion] beta (true vs post):\n")
print(rbind(true=beta_true, apply(draw_beta_c,2,summ_ci)))

cat("\n[Spending] alpha (true vs post):\n")
print(rbind(true=alpha_true, apply(draw_beta_y,2,summ_ci)))

cat("\n[Conversion] (phi_c, rho_c):\n")
print(rbind(true=c(phi_c_true,rho_c_true),
            post=c(mean(draw_phi_c), mean(draw_rho_c))))

cat("\n[Spending] (phi_y, rho_y):\n")
print(rbind(true=c(phi_y_true,rho_y_true),
            post=c(mean(draw_phi_y), mean(draw_rho_y))))

cat("\n[Conversion] kappa_C:\n")
print(rbind(true=kappa_C_true, summ_ci(draw_kappaC)))

cat("\nLatent C accuracy among latent ids (mean): ", mean(draw_accC), "\n")

# traces
par(mfrow=c(3,2))
plot(draw_phi_e, type="l", main="phi_e trace"); abline(h=phi_e_true, lty=2)
plot(draw_rho_e, type="l", main="rho_e trace"); abline(h=rho_e_true, lty=2)
plot(draw_phi_c, type="l", main="phi_c trace"); abline(h=phi_c_true, lty=2)
plot(draw_rho_c, type="l", main="rho_c trace"); abline(h=rho_c_true, lty=2)
plot(draw_phi_y, type="l", main="phi_y trace"); abline(h=phi_y_true, lty=2)
plot(draw_rho_y, type="l", main="rho_y trace"); abline(h=rho_y_true, lty=2)
par(mfrow=c(1,1))

plot(draw_kappaE, type="l", main="kappa_E trace"); abline(h=kappa_E_true, lty=2)
plot(draw_kappaC, type="l", main="kappa_C trace"); abline(h=kappa_C_true, lty=2)

# quick map check at last t
plot_grid <- function(mat_t, title){
  df <- data.frame(x=coords$x, y=coords$y, val=as.numeric(mat_t))
  plot(df$x, df$y, pch=15, cex=5, col=gray(0.85), xlab="x", ylab="y", main=title)
  text(df$x, df$y, labels=round(df$val,2))
}

par(mfrow=c(2,2))
plot_grid(loglambda_true[T,],  "loglambda_true at last t")
plot_grid(loglambda[T,],       "loglambda_post(last) at last t")
plot_grid(eta_true[T,],        "eta_true at last t")
plot_grid(eta[T,],             "eta_post(last) at last t")
par(mfrow=c(1,1))

lat_ids <- which(is_lat)
cat("\nFinal latent assignment accuracy:", mean(C_now[lat_ids] == C_true[lat_ids]), "\n")

