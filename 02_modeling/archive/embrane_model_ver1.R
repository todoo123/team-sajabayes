rm(list = ls())
set.seed(123)

### =========================
### 0) Utilities (동일)
### =========================
log_sum_exp <- function(x){
  m <- max(x)
  if(is.infinite(m)) return(m) # Safety for all -Inf
  m + log(sum(exp(x-m)))
}

center_sum0 <- function(x) x - mean(x)

logprior_rw1 <- function(b, tau){
  sum_diff2 <- sum(diff(b)^2)
  0.5*(length(b)-1)*log(tau) - 0.5*tau*sum_diff2
}

logprior_gauss <- function(x, tau){
  0.5*length(x)*log(tau) - 0.5*tau*sum(x^2)
}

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

### =========================
### 1) Grid + Adjacency (동일)
### =========================
nx <- 3; ny <- 3
S <- nx*ny
coords <- expand.grid(x=1:nx, y=1:ny)
cell_id <- 1:S

W <- matrix(0, S, S)
for(i in 1:S){
  for(j in 1:S){
    if(i==j) next
    dx <- abs(coords$x[i]-coords$x[j])
    dy <- abs(coords$y[i]-coords$y[j])
    if(dx<=1 && dy<=1 && (dx+dy)>0) W[i,j] <- 1
  }
}
D <- diag(rowSums(W))
# Q <- D - W (Not directly used, handled via priors)

moran_basis <- function(W, m){
  S <- nrow(W)
  P <- diag(S) - matrix(1, S, S)/S
  A <- P %*% W %*% P
  ev <- eigen(A, symmetric=TRUE)
  ord <- order(ev$values, decreasing=TRUE)
  M <- ev$vectors[, ord[1:m], drop=FALSE]
  qr.Q(qr(M))
}

m <- 4
M <- moran_basis(W, m)

### =========================
### 2) True Parameters (동일)
### =========================
T <- 10
K <- 120
H <- rbinom(T, 1, 0.2)
land_levels <- c("res","com","mtn","riv")
L <- sample(land_levels, S, TRUE, prob=c(0.4,0.3,0.2,0.1))

X_design <- function(t, s){
  c(1, H[t], as.integer(L[s]=="com"), as.integer(L[s]=="mtn"), as.integer(L[s]=="riv"))
}
p <- 5

E <- matrix(runif(T*S, 80, 200), T, S)

beta_true <- c(-2.0, 0.4, 0.2, -0.1, -0.15)
tau_u_true <- 2.0; tau_b_true <- 8.0; kappa_true <- 12.0
delta_true <- rnorm(m, 0, 1/sqrt(tau_u_true))
u_true <- as.numeric(M %*% delta_true)
b_true <- center_sum0(cumsum(c(0, rnorm(T-1, 0, 1/sqrt(tau_b_true)))))

alpha_true <- c(3.0, -0.1, 0.05, 0.0, 0.1)
tau_v_true <- 3.0; tau_d_true <- 10.0; sigma_y2_true <- 0.25^2
gamma_true <- rnorm(m, 0, 1/sqrt(tau_v_true))
v_true <- as.numeric(M %*% gamma_true)
d_true <- center_sum0(cumsum(c(0, rnorm(T-1, 0, 1/sqrt(tau_d_true)))))

### =========================
### 3) Simulation (동일)
### =========================
t_k <- sample(1:T, K, TRUE)
C_true <- sample(1:S, K, TRUE)
logy <- rnorm(K, mean = sapply(1:K, function(k){
  t <- t_k[k]; s <- C_true[k]
  sum(alpha_true * X_design(t,s)) + v_true[s] + d_true[t]
}), sd = sqrt(sigma_y2_true))

lat_rate <- 0.10
is_lat <- rbinom(K, 1, lat_rate)==1
cell_center <- as.matrix(coords)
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

### =========================
### 4) Prior Mass (동일)
### =========================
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

### =========================
### 5) Aggregation (수정됨)
### =========================
# SumLog를 별도로 관리해야 증분 업데이트 시 평균(zbar) 계산이 용이함
aggregate_from_C_full <- function(C_now){
  N <- matrix(0, T, S)
  Mts <- matrix(0, T, S)
  SumLog <- matrix(0, T, S) # zbar 대신 합계를 유지
  
  for(k in 1:K){
    t <- t_k[k]; s <- C_now[k]
    N[t,s] <- N[t,s] + 1
    Mts[t,s] <- Mts[t,s] + 1
    SumLog[t,s] <- SumLog[t,s] + logy[k]
  }
  list(N=N, M=Mts, SumLog=SumLog)
}

### =========================
### 6) Helper for Incremental Likelihood
### =========================

# 단일 셀-날짜(t,s)에 대한 Log-Likelihood 계산 함수
calc_cell_loglik <- function(t, s, N_val, M_val, SumLog_val,
                             beta, u, b, kappa,       # Conversion params
                             alpha, v, d, sigma_y2){  # Spending params
  
  # 1. Conversion Likelihood (NegBin)
  x <- X_design(t, s)
  logmu <- log(E[t,s]) + sum(x*beta) + u[s] + b[t]
  mu <- exp(logmu)
  ll_conv <- dnbinom(N_val, size=kappa, mu=mu, log=TRUE)
  
  # 2. Spending Likelihood (Normal)
  ll_spend <- 0
  if(M_val > 0){
    zbar <- SumLog_val / M_val
    mean_val <- sum(x*alpha) + v[s] + d[t]
    # Variance of zbar is sigma_y2 / M_val
    sd_val <- sqrt(sigma_y2 / M_val)
    ll_spend <- dnorm(zbar, mean_val, sd_val, log=TRUE)
  }
  
  return(ll_conv + ll_spend)
}

### =========================
### 7) Priors & Full Likelihood (동일)
### =========================
# (LogPrior 함수들은 상단과 동일하므로 생략하지 않고 그대로 사용)

loglik_conversion_full <- function(N, beta, delta, b, kappa){
  u <- as.numeric(M %*% delta)
  ll <- 0
  for(t in 1:T){
    for(s in 1:S){
      x <- X_design(t,s)
      mu <- exp(log(E[t,s]) + sum(x*beta) + u[s] + b[t])
      ll <- ll + dnbinom(N[t,s], size=kappa, mu=mu, log=TRUE)
    }
  }
  ll
}

loglik_spending_full <- function(SumLog, Mts, alpha, gamma, d, sigma_y2){
  v <- as.numeric(M %*% gamma)
  ll <- 0
  for(t in 1:T){
    for(s in 1:S){
      if(Mts[t,s] > 0){
        zbar <- SumLog[t,s]/Mts[t,s]
        mean <- sum(X_design(t,s)*alpha) + v[s] + d[t]
        sd <- sqrt(sigma_y2 / Mts[t,s])
        ll <- ll + dnorm(zbar, mean, sd, log=TRUE)
      }
    }
  }
  ll
}

a_tau <- 2; b_tau <- 1; a_sig <- 2; b_sig <- 0.2
sigma_beta2 <- 10; sigma_alpha2 <- 10
sd_at <- 1; sd_ad <- 1; a0 <- 2; b0 <- 0.5

logprior_all <- function(beta, delta, b, kappa, tau_u, tau_b,
                         alpha, gamma, d, sigma_y2, tau_v, tau_d,
                         sigma0_2, a_t, a_d){
  # ... (이전 코드와 동일)
  lp <- 0
  lp <- lp + sum(dnorm(beta, 0, sqrt(sigma_beta2), log=TRUE))
  lp <- lp + sum(dnorm(alpha, 0, sqrt(sigma_alpha2), log=TRUE))
  lp <- lp + logprior_gauss(delta, tau_u) + logprior_gamma(tau_u, a_tau, b_tau)
  lp <- lp + logprior_gauss(gamma, tau_v) + logprior_gamma(tau_v, a_tau, b_tau)
  lp <- lp + logprior_rw1(b, tau_b) + logprior_gamma(tau_b, a_tau, b_tau)
  lp <- lp + logprior_rw1(d, tau_d) + logprior_gamma(tau_d, a_tau, b_tau)
  if(kappa<=0) return(-Inf)
  lp <- lp + dlnorm(kappa, meanlog=log(10), sdlog=0.5, log=TRUE)
  lp <- lp + logprior_invgamma(sigma_y2, a_sig, b_sig)
  lp <- lp + logprior_invgamma(sigma0_2, a0, b0)
  lp <- lp + logprior_truncN0(a_t, sd_at)
  lp <- lp + logprior_truncN0(a_d, sd_ad)
  lp
}

### =========================
### 9.1 Update Latent Assignments (Optimized)
### =========================
# 이 부분에서 증분 업데이트(Incremental Update)를 적용합니다.
update_C_lat_incremental <- function(C_now, agg_list, pi0_list,
                                     beta, delta, b, kappa,
                                     alpha, gamma, d, sigma_y2){
  
  N <- agg_list$N
  Mts <- agg_list$M
  SumLog <- agg_list$SumLog
  
  u <- as.numeric(M %*% delta)
  v <- as.numeric(M %*% gamma)
  
  lat_ids <- which(is_lat)
  
  for(k in lat_ids){
    t <- t_k[k]
    val_k <- logy[k]
    s_curr <- C_now[k]
    
    cand <- pi0_list[[k]]$cand
    pr0  <- pi0_list[[k]]$prob
    
    # 1) remove k from current cell
    N[t, s_curr]      <- N[t, s_curr] - 1
    Mts[t, s_curr]    <- Mts[t, s_curr] - 1
    SumLog[t, s_curr] <- SumLog[t, s_curr] - val_k
    if(Mts[t, s_curr] == 0) SumLog[t, s_curr] <- 0  # safety
    
    # likelihood of (t, s_curr) AFTER removal
    ll_curr_removed <- calc_cell_loglik(
      t, s_curr, N[t, s_curr], Mts[t, s_curr], SumLog[t, s_curr],
      beta, u, b, kappa, alpha, v, d, sigma_y2
    )
    
    log_probs <- numeric(length(cand))
    
    for(ii in seq_along(cand)){
      s_cand <- cand[ii]
      
      # add k to candidate
      N[t, s_cand]      <- N[t, s_cand] + 1
      Mts[t, s_cand]    <- Mts[t, s_cand] + 1
      SumLog[t, s_cand] <- SumLog[t, s_cand] + val_k
      
      # ll for candidate cell with k added
      ll_cand_added <- calc_cell_loglik(
        t, s_cand, N[t, s_cand], Mts[t, s_cand], SumLog[t, s_cand],
        beta, u, b, kappa, alpha, v, d, sigma_y2
      )
      
      # if s_cand == s_curr, then we've double-counted same cell:
      # in that case, the true "affected" ll is just ll_cand_added (which equals ll of that same cell)
      ll_total <- if(s_cand == s_curr) ll_cand_added else (ll_curr_removed + ll_cand_added)
      
      log_probs[ii] <- log(pr0[ii]) + ll_total
      
      # revert candidate add
      N[t, s_cand]      <- N[t, s_cand] - 1
      Mts[t, s_cand]    <- Mts[t, s_cand] - 1
      SumLog[t, s_cand] <- SumLog[t, s_cand] - val_k
      if(Mts[t, s_cand] == 0) SumLog[t, s_cand] <- 0
    }
    
    # sample
    log_probs <- log_probs - log_sum_exp(log_probs)
    probs <- exp(log_probs)
    s_new <- sample(cand, 1, prob=probs)
    
    # permanently assign to s_new
    C_now[k] <- s_new
    N[t, s_new]      <- N[t, s_new] + 1
    Mts[t, s_new]    <- Mts[t, s_new] + 1
    SumLog[t, s_new] <- SumLog[t, s_new] + val_k
  }
  
  list(C_now=C_now, agg=list(N=N, M=Mts, SumLog=SumLog))
}


### =========================
### 9.2 ~ 9.5 Other Updates (Minor Fixes)
### =========================

rw_mh_vec <- function(theta, logpost, step){
  prop <- theta + rnorm(length(theta), 0, step)
  lp_cur <- logpost(theta)
  lp_prop <- logpost(prop)
  if(is.nan(lp_prop) || is.infinite(lp_prop) && lp_prop > 0) lp_prop <- -Inf 
  
  if(log(runif(1)) < (lp_prop - lp_cur)) list(theta=prop, acc=1) else list(theta=theta, acc=0)
}

# 9.2 Update Loc Params (Need full likelihood or assume C fixed? typically full)
# This step is relatively fast compared to C updates, so using full likelihood is acceptable
# provided we use the efficient aggregation result.
update_loc_params <- function(sigma0_2, a_t, a_d, C_now, agg, 
                              beta, delta, b, kappa,
                              alpha, gamma, d, sigma_y2,
                              step_logsig=0.15, step_at=0.10, step_ad=0.10){
  
  pi0_list <- compute_pi0(sigma0_2, a_t, a_d)
  
  lp_cur <- loglik_conversion_full(agg$N, beta, delta, b, kappa) +
    loglik_spending_full(agg$SumLog, agg$M, alpha, gamma, d, sigma_y2) +
    logprior_all(beta, delta, b, kappa, tau_u, tau_b, alpha, gamma, d, sigma_y2, tau_v, tau_d, sigma0_2, a_t, a_d)
  
  # Log prior mass of assignments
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
  
  lp_cur <- lp_cur + logpi_mass(pi0_list, C_now)
  
  # Propose
  sigma0_2_prop <- exp(log(sigma0_2) + rnorm(1, 0, step_logsig))
  a_t_prop <- a_t + rnorm(1, 0, step_at)
  a_d_prop <- a_d + rnorm(1, 0, step_ad)
  
  pi0_prop <- compute_pi0(sigma0_2_prop, a_t_prop, a_d_prop)
  
  lp_prop <- loglik_conversion_full(agg$N, beta, delta, b, kappa) +
    loglik_spending_full(agg$SumLog, agg$M, alpha, gamma, d, sigma_y2) +
    logprior_all(beta, delta, b, kappa, tau_u, tau_b, alpha, gamma, d, sigma_y2, tau_v, tau_d, sigma0_2_prop, a_t_prop, a_d_prop) +
    logpi_mass(pi0_prop, C_now)
  
  if(log(runif(1)) < (lp_prop - lp_cur)){
    list(sigma0_2=sigma0_2_prop, a_t=a_t_prop, a_d=a_d_prop, pi0_list=pi0_prop, acc=1)
  } else {
    list(sigma0_2=sigma0_2, a_t=a_t, a_d=a_d, pi0_list=pi0_list, acc=0)
  }
}

update_conversion <- function(N, beta, delta, b, kappa, tau_u, tau_b,
                              step_beta=0.08, step_delta=0.10, step_b=0.10, step_logk=0.08){
  # ... (이전 코드와 유사, loglik_conversion_full 사용)
  logpost_beta <- function(bet) loglik_conversion_full(N, bet, delta, b, kappa) + sum(dnorm(bet, 0, sqrt(sigma_beta2), log=TRUE))
  beta <- rw_mh_vec(beta, logpost_beta, step_beta)$theta
  
  logpost_delta <- function(del) loglik_conversion_full(N, beta, del, b, kappa) + logprior_gauss(del, tau_u)
  delta <- rw_mh_vec(delta, logpost_delta, step_delta)$theta
  
  logpost_b <- function(bb){
    bb <- center_sum0(bb)
    loglik_conversion_full(N, beta, delta, bb, kappa) + logprior_rw1(bb, tau_b)
  }
  prop_b <- center_sum0(b + rnorm(T, 0, step_b))
  if(log(runif(1)) < logpost_b(prop_b) - logpost_b(b)) b <- prop_b
  
  logpost_logk <- function(logk){
    k <- exp(logk)
    loglik_conversion_full(N, beta, delta, b, k) + dlnorm(k, log(10), 0.5, log=TRUE) + logk
  }
  logk_prop <- log(kappa) + rnorm(1, 0, step_logk)
  if(log(runif(1)) < logpost_logk(logk_prop) - logpost_logk(log(kappa))) kappa <- exp(logk_prop)
  
  tau_u <- rgamma(1, shape=a_tau + m/2, rate=b_tau + 0.5*sum(delta^2))
  tau_b <- rgamma(1, shape=a_tau + (T-1)/2, rate=b_tau + 0.5*sum(diff(b)^2))
  
  list(beta=beta, delta=delta, b=b, kappa=kappa, tau_u=tau_u, tau_b=tau_b)
}

update_spending <- function(SumLog, Mts, alpha, gamma, d, sigma_y2, tau_v, tau_d,
                            step_alpha=0.06, step_gamma=0.10, step_d=0.10){
  # ... (이전 코드와 유사, loglik_spending_full 사용)
  logpost_alpha <- function(alp) loglik_spending_full(SumLog, Mts, alp, gamma, d, sigma_y2) + sum(dnorm(alp, 0, sqrt(sigma_alpha2), log=TRUE))
  alpha <- rw_mh_vec(alpha, logpost_alpha, step_alpha)$theta
  
  logpost_gamma <- function(gam) loglik_spending_full(SumLog, Mts, alpha, gam, d, sigma_y2) + logprior_gauss(gam, tau_v)
  gamma <- rw_mh_vec(gamma, logpost_gamma, step_gamma)$theta
  
  logpost_d <- function(dd){
    dd <- center_sum0(dd)
    loglik_spending_full(SumLog, Mts, alpha, gamma, dd, sigma_y2) + logprior_rw1(dd, tau_d)
  }
  prop_d <- center_sum0(d + rnorm(T, 0, step_d))
  if(log(runif(1)) < logpost_d(prop_d) - logpost_d(d)) d <- prop_d
  
  # Update sigma_y2 (Conjugate Update)
  v <- as.numeric(M %*% gamma)
  rss <- 0
  nobs_eff <- 0
  for(t in 1:T){
    for(s in 1:S){
      if(Mts[t,s]>0){
        zbar <- SumLog[t,s]/Mts[t,s]
        mean_val <- sum(X_design(t,s)*alpha) + v[s] + d[t]
        rss <- rss + Mts[t,s]*(zbar-mean_val)^2
        nobs_eff <- nobs_eff + 1 # Effective sample size for IG is N cell-days
      }
    }
  }
  sigma_y2 <- 1/rgamma(1, shape=a_sig + 0.5*nobs_eff, rate=b_sig + 0.5*rss)
  
  tau_v <- rgamma(1, shape=a_tau + m/2, rate=b_tau + 0.5*sum(gamma^2))
  tau_d <- rgamma(1, shape=a_tau + (T-1)/2, rate=b_tau + 0.5*sum(diff(d)^2))
  
  list(alpha=alpha, gamma=gamma, d=d, sigma_y2=sigma_y2, tau_v=tau_v, tau_d=tau_d)
}

### =========================
### 10) Main MCMC Loop
### =========================

# Initialize
beta <- rep(0, p); alpha <- rep(0, p)
tau_u <- 1; tau_b <- 5; tau_v <- 1; tau_d <- 5
kappa <- 10; sigma_y2 <- 0.3^2
delta <- rnorm(m); gamma <- rnorm(m)
b <- center_sum0(rep(0, T)); d <- center_sum0(rep(0, T))
sigma0_2 <- 0.5^2; a_t <- 0.2; a_d <- 0.2

pi0_list <- compute_pi0(sigma0_2, a_t, a_d)
C_now <- C_true
# Latent Initialization
for(k in which(is_lat)){
  cand <- pi0_list[[k]]$cand
  if(length(cand)>0) C_now[k] <- sample(cand, 1, prob=pi0_list[[k]]$prob)
}

# Initial Aggregation
agg <- aggregate_from_C_full(C_now) 

niter <- 10000
trace_beta0 <- numeric(niter)
trace_sigma0 <- numeric(niter)



burn <- 300
thin <- 5
keep_idx <- seq(burn+1, niter, by=thin)
nkeep <- length(keep_idx)

draw_beta  <- matrix(NA, nkeep, p)
draw_alpha <- matrix(NA, nkeep, p)
draw_b     <- matrix(NA, nkeep, T)
draw_d     <- matrix(NA, nkeep, T)
draw_u     <- matrix(NA, nkeep, S)
draw_v     <- matrix(NA, nkeep, S)
draw_sig0  <- numeric(nkeep)
draw_sigy  <- numeric(nkeep)
draw_kappa <- numeric(nkeep)

# latent accuracy tracking (optional)
draw_accC  <- numeric(nkeep)  # latent들 중 true와 일치율


for(it in 1:niter){
  
  # 1. Update Latent C (Incremental)
  step1 <- update_C_lat_incremental(C_now, agg, pi0_list, 
                                    beta, delta, b, kappa,
                                    alpha, gamma, d, sigma_y2)
  C_now <- step1$C_now
  agg <- step1$agg # Pass updated aggregates
  
  # 2. Update Location Params (agg is current)
  step2 <- update_loc_params(sigma0_2, a_t, a_d, C_now, agg,
                             beta, delta, b, kappa,
                             alpha, gamma, d, sigma_y2)
  sigma0_2 <- step2$sigma0_2
  a_t <- step2$a_t; a_d <- step2$a_d; pi0_list <- step2$pi0_list
  
  # 3. Conversion Block
  step3 <- update_conversion(agg$N, beta, delta, b, kappa, tau_u, tau_b)
  beta <- step3$beta; delta <- step3$delta; b <- step3$b
  kappa <- step3$kappa; tau_u <- step3$tau_u; tau_b <- step3$tau_b
  
  # 4. Spending Block
  step4 <- update_spending(agg$SumLog, agg$M, alpha, gamma, d, sigma_y2, tau_v, tau_d)
  alpha <- step4$alpha; gamma <- step4$gamma; d <- step4$d
  sigma_y2 <- step4$sigma_y2; tau_v <- step4$tau_v; tau_d <- step4$tau_d
  
  # trace_beta0[it] <- beta[1]
  # trace_sigma0[it] <- sqrt(sigma0_2)
  
  if(it %% 100 == 0){
    cat("Iter", it, "beta0:", round(beta[1],3), "sig0:", round(sqrt(sigma0_2),3), "\n")
    agg_full <- aggregate_from_C_full(C_now)
    cat("Check agg diff (N):", max(abs(agg$N - agg_full$N)), "\n")
    cat("Check agg diff (M):", max(abs(agg$M - agg_full$M)), "\n")
    cat("Check agg diff (SumLog):", max(abs(agg$SumLog - agg_full$SumLog)), "\n")
  }
  
  if(it %in% keep_idx){
    kk <- which(keep_idx == it)
    
    u_now <- as.numeric(M %*% delta)
    v_now <- as.numeric(M %*% gamma)
    
    draw_beta[kk,]  <- beta
    draw_alpha[kk,] <- alpha
    draw_b[kk,]     <- b
    draw_d[kk,]     <- d
    draw_u[kk,]     <- u_now
    draw_v[kk,]     <- v_now
    
    draw_sig0[kk] <- sqrt(sigma0_2)
    draw_sigy[kk] <- sqrt(sigma_y2)
    draw_kappa[kk] <- kappa
    
    lat_ids <- which(is_lat)
    draw_accC[kk] <- mean(C_now[lat_ids] == C_true[lat_ids])
  }
}

summ_ci <- function(x){
  c(mean=mean(x), q05=quantile(x,0.05), q50=quantile(x,0.50), q95=quantile(x,0.95))
}

cat("\n===== Parameter recovery (posterior) =====\n")

cat("\nbeta:\n")
print(rbind(
  true=beta_true,
  t(apply(draw_beta, 2, summ_ci))
))

cat("\nalpha:\n")
print(rbind(
  true=alpha_true,
  t(apply(draw_alpha, 2, summ_ci))
))

cat("\nsigma0 (true vs post):\n")
print(rbind(true=sqrt(0.5^2), t(summ_ci(draw_sig0))))  # 여기 true는 초기값이 아니라 "생성에 쓴 값"이면 바꿔주세요

cat("\nsigma_y (true vs post):\n")
print(rbind(true=sqrt(sigma_y2_true), t(summ_ci(draw_sigy))))

cat("\nkappa (true vs post):\n")
print(rbind(true=kappa_true, t(summ_ci(draw_kappa))))

cat("\nLatent C accuracy among latent ids (mean): ", mean(draw_accC), "\n")


par(mfrow=c(2,2))
plot(draw_beta[,1], type="l", main="beta[1] trace"); abline(h=beta_true[1], lty=2)
plot(draw_beta[,2], type="l", main="beta[2] trace"); abline(h=beta_true[2], lty=2)
plot(draw_beta[,3], type="l", main="beta[3] trace"); abline(h=beta_true[3], lty=2)
plot(draw_beta[,4], type="l", main="beta[4] trace"); abline(h=beta_true[4], lty=2)
plot(draw_beta[,5], type="l", main="beta[5] trace"); abline(h=beta_true[5], lty=2)

plot(draw_alpha[,1], type="l", main="alpha[1] trace"); abline(h=alpha_true[1], lty=2)
plot(draw_alpha[,2], type="l", main="alpha[2] trace"); abline(h=alpha_true[2], lty=2)
plot(draw_alpha[,3], type="l", main="alpha[3] trace"); abline(h=alpha_true[3], lty=2)
plot(draw_alpha[,4], type="l", main="alpha[4] trace"); abline(h=alpha_true[4], lty=2)
plot(draw_alpha[,5], type="l", main="alpha[5] trace"); abline(h=alpha_true[5], lty=2)

plot(draw_sigy, type="l", main="sigma_y trace"); abline(h=sqrt(sigma_y2_true), lty=2)
plot(draw_kappa, type="l", main="kappa trace"); abline(h=kappa_true, lty=2)
par(mfrow=c(1,1))


u_post <- colMeans(draw_u)
v_post <- colMeans(draw_v)

par(mfrow=c(1,2))
plot(u_true, u_post, pch=19, main="u: true vs post-mean"); abline(0,1,lty=2)
plot(v_true, v_post, pch=19, main="v: true vs post-mean"); abline(0,1,lty=2)
par(mfrow=c(1,1))

# 3x3 heatmap-like plot (base)
plot_grid_effect <- function(effect, title){
  df <- data.frame(cell=1:S, x=coords$x, y=coords$y, val=effect)
  # image는 좌표정렬이 번거로워서 tile 느낌으로 그리기:
  plot(df$x, df$y, pch=15, cex=5, col=gray(0.8), xlab="x", ylab="y", main=title)
  text(df$x, df$y, labels=round(df$val,2))
}
par(mfrow=c(2,2))
plot_grid_effect(u_true, "u_true")
plot_grid_effect(u_post, "u_post_mean")
plot_grid_effect(v_true, "v_true")
plot_grid_effect(v_post, "v_post_mean")
par(mfrow=c(1,1))


b_post <- colMeans(draw_b)
d_post <- colMeans(draw_d)

par(mfrow=c(1,2))
plot(b_true, type="l", main="b(t): true vs post", ylim=range(c(b_true,b_post)))
lines(b_post, lty=2)
legend("topleft", legend=c("true","post-mean"), lty=c(1,2), bty="n")

plot(d_true, type="l", main="d(t): true vs post", ylim=range(c(d_true,d_post)))
lines(d_post, lty=2)
legend("topleft", legend=c("true","post-mean"), lty=c(1,2), bty="n")
par(mfrow=c(1,1))


# 저장을 안 했으면 못하니, 간단히 "마지막 상태"라도 확인:
lat_ids <- which(is_lat)

cat("\nFinal latent assignment accuracy:", mean(C_now[lat_ids] == C_true[lat_ids]), "\n")
