# ################################################################################
# # simulation
# ################################################################################
# 
# rm(list=ls())
# set.seed(20260110)
# 
# library(Matrix)
# library(cmdstanr)
# 
# # =========================================================
# # 0) Helpers
# # =========================================================
# 
# inv_logit <- function(x) 1/(1+exp(-x))
# 
# # NegBin2 sampler with mean=mu, dispersion=kappa
# # Stan's neg_binomial_2_log(eta, kappa) => mean=exp(eta), var=mean + mean^2/kappa
# rnbinom2_mean <- function(n, mu, kappa) {
#   # In R: rnbinom(size, mu=mu) uses var = mu + mu^2/size
#   rnbinom(n = n, size = kappa, mu = mu)
# }
# 
# # ---- Build a simple adjacency W for S=10
# # We'll use a "ring" graph: 1-2-3-...-10-1
# build_W_ring <- function(S) {
#   W <- matrix(0, S, S)
#   for (i in 1:S) {
#     j_next <- ifelse(i == S, 1, i+1)
#     j_prev <- ifelse(i == 1, S, i-1)
#     W[i, j_next] <- 1
#     W[i, j_prev] <- 1
#   }
#   W
# }
# 
# # ---- ICAR precision Q = D - W and reduced precision Q_M = M' Q M
# build_QM <- function(W, M, jitter = 1e-6, make_spd = TRUE, max_tries = 8) {
#   S <- nrow(M); m <- ncol(M)
#   W <- Matrix::Matrix(W, sparse = TRUE)
#   Dw <- Matrix::Diagonal(x = Matrix::rowSums(W))
#   Q  <- Dw - W
#   QM <- t(M) %*% (Q %*% M)
#   QM <- as.matrix(QM)
#   QM <- 0.5*(QM + t(QM))
#   
#   eps <- jitter
#   for (k in 0:max_tries) {
#     QM_try <- QM
#     if (make_spd) QM_try <- QM_try + (eps*(10^k))*diag(m)
#     ok <- TRUE
#     U <- tryCatch(chol(QM_try), error=function(e){ ok<<-FALSE; NULL })
#     if (ok) {
#       L_low <- t(U)  # lower
#       return(list(Q=Q, QM=QM_try, L_QM=L_low,
#                   jitter_used = if(make_spd) eps*(10^k) else 0))
#     }
#   }
#   stop("Cholesky failed: Q_M not SPD even after jitter.")
# }
# 
# # ---- Moran basis via eigenvectors of P W P (dense is fine for S=10)
# moran_basis <- function(W, m) {
#   S <- nrow(W)
#   P <- diag(S) - (1/S) * matrix(1, S, S)   # centering projector
#   A <- P %*% W %*% P
#   A <- 0.5*(A + t(A))
#   
#   eig <- eigen(A, symmetric = TRUE)
#   # take top-m eigenvectors (largest eigenvalues)
#   ord <- order(eig$values, decreasing = TRUE)
#   M <- eig$vectors[, ord[1:m], drop=FALSE]
#   
#   # enforce mean-zero columns + orthonormal columns
#   M <- scale(M, center=TRUE, scale=FALSE)
#   sv <- svd(M)
#   M <- sv$u[, 1:m, drop=FALSE]
#   M
# }
# 
# # ---- Make long design matrix: row-major n=(t-1)*S+s
# make_long_design <- function(X_arr) {
#   d <- dim(X_arr); T <- d[1]; S <- d[2]; p <- d[3]
#   X_long <- matrix(NA_real_, nrow=T*S, ncol=p)
#   n <- 1
#   for (t in 1:T) for (s in 1:S) {
#     X_long[n,] <- X_arr[t,s,]
#     n <- n+1
#   }
#   X_long
# }
# 
# # =========================================================
# # 1) Set dimensions + adjacency + Moran basis
# # =========================================================
# T <- 10
# S <- 10
# m <- 5   # basis dimension (m << S)
# 
# W_adj <- build_W_ring(S)
# W_adj <- (W_adj + t(W_adj))/2
# diag(W_adj) <- 0
# 
# M <- moran_basis(W_adj, m=m)
# 
# qm_out <- build_QM(W_adj, M, jitter=1e-6, make_spd=TRUE)
# L_QM <- qm_out$L_QM
# cat("QM jitter used:", qm_out$jitter_used, "\n")
# 
# # =========================================================
# # 2) Choose "true" parameters
# # =========================================================
# 
# # regression (intercept only)
# beta_E_true <- 2.0     # controls baseline exposure mean (on log scale)
# beta_C_true <- -1.0    # baseline conversion logit
# beta_A_true <- 8.0     # baseline mean log-amount (so amount scale exp(8) ~ 2981)
# 
# kappa_E_true <- 15.0   # NB dispersion
# 
# tau_E_true <- 3.0
# tau_C_true <- 3.0
# tau_A_true <- 3.0
# 
# phi_E_true <- 0.6
# phi_C_true <- 0.5
# phi_A_true <- 0.7
# 
# sigma_A_true <- 0.4
# tau0A_true <- 1/(sigma_A_true^2)
# 
# # =========================================================
# # 3) Simulate latent states -> u -> lambda/p/mu across t=1..T
# #    Process:
# #    eta_t = (tau Q_M)^(-1/2) z_t = L_QM^{-1} z_t / sqrt(tau)
# #    delta_1 = eta_1; delta_t = phi delta_{t-1} + eta_t
# # =========================================================
# 
# rmvn_QM_inv <- function(T, m, L_QM, tau) {
#   # returns matrix[T,m] of eta_t draws with cov = tau^{-1} Q_M^{-1}
#   z <- matrix(rnorm(T*m), T, m)
#   eta <- matrix(0, T, m)
#   for (t in 1:T) {
#     tmp <- forwardsolve(L_QM, z[t, ])  # L_QM %*% tmp = z
#     eta[t, ] <- tmp / sqrt(tau)
#   }
#   eta
# }
# 
# simulate_delta_AR1 <- function(eta, phi) {
#   T <- nrow(eta); m <- ncol(eta)
#   delta <- matrix(0, T, m)
#   delta[1,] <- eta[1,]
#   for (t in 2:T) delta[t,] <- phi*delta[t-1,] + eta[t,]
#   delta
# }
# 
# # innovations
# etaE <- rmvn_QM_inv(T, m, L_QM, tau_E_true)
# etaC <- rmvn_QM_inv(T, m, L_QM, tau_C_true)
# etaA <- rmvn_QM_inv(T, m, L_QM, tau_A_true)
# 
# # states
# deltaE <- simulate_delta_AR1(etaE, phi_E_true)
# deltaC <- simulate_delta_AR1(etaC, phi_C_true)
# deltaA <- simulate_delta_AR1(etaA, phi_A_true)
# 
# # spatial fields u_t = M delta_t  (T x S)
# uE <- deltaE %*% t(M)
# uC <- deltaC %*% t(M)
# uA <- deltaA %*% t(M)
# 
# # linear predictors and implied params
# eta_E <- beta_E_true + uE              # log lambda
# eta_C <- beta_C_true + uC              # logit p
# mu_A  <- beta_A_true + uA              # log-mean for LogNormal
# 
# lambda <- exp(eta_E)
# p      <- inv_logit(eta_C)
# 
# # =========================================================
# # 4) Sample E, Y, Abar given lambda/p/mu
# # =========================================================
# 
# E <- array(0L, dim=c(T,S))
# Y <- array(0L, dim=c(T,S))
# Abar <- array(NA_real_, dim=c(T,S))
# 
# for (t in 1:T) {
#   for (s in 1:S) {
#     E[t,s] <- as.integer(rnbinom2_mean(1, mu=lambda[t,s], kappa=kappa_E_true))
#     Y[t,s] <- as.integer(rbinom(1, size=E[t,s], prob=p[t,s]))
#     if (Y[t,s] > 0) {
#       Abar[t,s] <- rlnorm(1, meanlog=mu_A[t,s], sdlog=sigma_A_true)
#     }
#   }
# }
# 
# # ragged structure for amount
# idx_mat <- which(!is.na(Abar), arr.ind=TRUE)
# N_A <- nrow(idx_mat)
# idx_A <- integer(N_A)
# Abar_obs <- numeric(N_A)
# if (N_A > 0) {
#   for (i in 1:N_A) {
#     t_i <- idx_mat[i,1]; s_i <- idx_mat[i,2]
#     idx_A[i] <- (t_i - 1)*S + s_i   # row-major
#     Abar_obs[i] <- Abar[t_i, s_i]
#   }
# }
# cat("Amount observed cells N_A =", N_A, "\n")
# 
# # =========================================================
# # 5) Build covariates X,Z,W (intercept only)
# # =========================================================
# pE <- pC <- pA <- 1
# X_arr <- array(1, dim=c(T,S,pE))
# Z_arr <- array(1, dim=c(T,S,pC))
# W_arr <- array(1, dim=c(T,S,pA))
# 
# X_long <- make_long_design(X_arr)
# Z_long <- make_long_design(Z_arr)
# W_long <- make_long_design(W_arr)
# 
# # =========================================================
# # 6) Prepare Stan data + fit the 3-layer model
# # =========================================================
# 
# # ---- prior hyperparameters (reasonable defaults)
# a_tauE <- 1.0; b_tauE <- 0.1
# a_tauC <- 1.0; b_tauC <- 2.0
# a_tauA <- 1.0; b_tauA <- 0.1
# 
# sigma_phiE <- 0.5
# sigma_phiC <- 0.5
# sigma_phiA <- 0.5
# 
# mu_kappaE <- log(15)
# sigma_kappaE <- 0.5
# 
# mu_betaE <- rep(0, pE); L_Sigma_betaE <- diag(pE)
# mu_betaC <- rep(0, pC); L_Sigma_betaC <- diag(pC)
# mu_betaA <- rep(0, pA); L_Sigma_betaA <- diag(pA)
# 
# a0A <- 2.0; b0A <- 1.0
# 
# stan_data <- list(
#   T=T, S=S, m=m,
#   E=E, Y=Y,
#   M=M, L_QM=L_QM,
#   pE=pE, pC=pC, pA=pA,
#   X=X_long, Z=Z_long, W=W_long,
#   N_A=N_A, idx_A=idx_A, Abar_obs=Abar_obs,
#   a_tauE=a_tauE, b_tauE=b_tauE,
#   a_tauC=a_tauC, b_tauC=b_tauC,
#   a_tauA=a_tauA, b_tauA=b_tauA,
#   sigma_phiE=sigma_phiE,
#   sigma_phiC=sigma_phiC,
#   sigma_phiA=sigma_phiA,
#   mu_kappaE=mu_kappaE,
#   sigma_kappaE=sigma_kappaE,
#   mu_betaE=mu_betaE, L_Sigma_betaE=L_Sigma_betaE,
#   mu_betaC=mu_betaC, L_Sigma_betaC=L_Sigma_betaC,
#   mu_betaA=mu_betaA, L_Sigma_betaA=L_Sigma_betaA,
#   a0A=a0A, b0A=b0A
# )
# 
# make_inits <- function(chain_id=1){
#   set.seed(1000+chain_id)
#   list(
#     beta_E=c(log(mean(as.numeric(E)+0.5))),
#     beta_C=c(qlogis( (sum(Y)+0.5)/(sum(E)+1) )),
#     beta_A=c(if(N_A>0) mean(log(Abar_obs)) else 0),
#     kappa_E=15,
#     tau_E=1, tau_C=1, tau_A=1,
#     phi_E=0, phi_C=0, phi_A=0,
#     tau0A=1/(0.5^2),
#     zE=matrix(0, T, m),
#     zC=matrix(0, T, m),
#     zA=matrix(0, T, m)
#   )
# }
# 
# # ---- compile + sample
# stan_file <- "exposure_conversion_amount_layer.stan"  # 너가 저장한 최종 stan 파일명
# mod <- cmdstan_model(stan_file)
# 
# 
# fit <- mod$sample(
#   data = stan_data,
#   chains = 4,
#   parallel_chains = 4,
#   iter_warmup = 800,
#   iter_sampling = 800,
#   init = make_inits,
#   adapt_delta = 0.95,
#   max_treedepth = 12,
#   seed = 20260110
# )
# 
# # =========================================================
# # 7) Quick sanity check: true vs posterior summaries
# # =========================================================
# true_vals <- c(
#   beta_E_true=beta_E_true,
#   beta_C_true=beta_C_true,
#   beta_A_true=beta_A_true,
#   kappa_E_true=kappa_E_true,
#   tau_E_true=tau_E_true,
#   tau_C_true=tau_C_true,
#   tau_A_true=tau_A_true,
#   phi_E_true=phi_E_true,
#   phi_C_true=phi_C_true,
#   phi_A_true=phi_A_true,
#   sigma_A_true=sigma_A_true
# )
# print(true_vals)
# 
# # Note: model parameter is tau0A (precision), so compare via sigma_A = 1/sqrt(tau0A)
# summ <- fit$summary(c("beta_E","beta_C","beta_A","kappa_E","tau_E","tau_C","tau_A","phi_E","phi_C","phi_A","tau0A"))
# print(summ)
# 
# # derived sigma_A posterior mean (rough)
# draws_tau0A <- fit$draws("tau0A", format="draws_matrix")
# sigmaA_post_mean <- mean(1/sqrt(draws_tau0A))
# cat("posterior mean sigma_A:", sigmaA_post_mean, "\n")
# 
# # Optional: check a few cells (t,s) for lambda/p/mu recovery in latent scale if you want
# vec_to_TS <- function(v, T, S) {
#   matrix(v, nrow=T, ncol=S, byrow=TRUE)
# }
# 
# 
# library(posterior)
# 
# # ---- lambda posterior mean (T*S)
# draws_lambda <- fit$draws("lambda")     # generated quantities
# lambda_mat <- as_draws_matrix(draws_lambda)  # iter x (T*S)
# lambda_post_mean_vec <- colMeans(lambda_mat)
# lambda_post_mean <- vec_to_TS(lambda_post_mean_vec, T, S)
# 
# # ---- p posterior mean (T*S)
# draws_p <- fit$draws("p")               # generated quantities
# p_mat <- as_draws_matrix(draws_p)
# p_post_mean_vec <- colMeans(p_mat)
# p_post_mean <- vec_to_TS(p_post_mean_vec, T, S)
# 
# # ---- mu posterior mean (T*S): transformed parameters
# draws_mu <- fit$draws("mu_lin_A")       # transformed parameters
# mu_mat <- as_draws_matrix(draws_mu)
# mu_post_mean_vec <- colMeans(mu_mat)
# mu_post_mean <- vec_to_TS(mu_post_mean_vec, T, S)
# 
# # (참고) amount layer의 기대값 E[Abar | mu, sigma]는 exp(mu + 0.5*sigma^2)
# # sigma_A posterior mean도 만들 수 있음:
# tau0A_draw <- as_draws_matrix(fit$draws("tau0A"))
# sigmaA_post_mean <- mean(1/sqrt(tau0A_draw))
# Abar_mean_post <- exp(mu_post_mean + 0.5*sigmaA_post_mean^2)
# 
# library(ggplot2)
# library(tidyr)
# library(dplyr)
# library(patchwork)
# 
# mat_to_df <- function(M, value_name="value") {
#   as.data.frame(M) |>
#     mutate(t = 1:n()) |>
#     pivot_longer(cols = -t, names_to = "s", values_to = value_name) |>
#     mutate(s = as.integer(gsub("V","",s)))
# }
# 
# plot_heat_pair <- function(true_mat, est_mat, title="") {
#   df_true <- mat_to_df(true_mat, "val") |> mutate(type="True")
#   df_est  <- mat_to_df(est_mat,  "val") |> mutate(type="PostMean")
#   df <- bind_rows(df_true, df_est)
#   
#   ggplot(df, aes(x=s, y=t, fill=val)) +
#     geom_tile() +
#     scale_y_reverse(breaks=1:nrow(true_mat)) +
#     facet_wrap(~type, nrow=1) +
#     labs(title=title, x="Cell s", y="Time t", fill="") +
#     theme_minimal(base_size = 12)
# }
# 
# p1 <- plot_heat_pair(lambda, lambda_post_mean, "lambda (Exposure mean)")
# p2 <- plot_heat_pair(p,      p_post_mean,      "p (Conversion prob)")
# p3 <- plot_heat_pair(mu_A,   mu_post_mean,     "mu (LogNormal meanlog)")
# 
# p1 / p2 / p3
# 
# 
# rmse <- function(a,b) sqrt(mean((a-b)^2))
# cat("RMSE lambda:", rmse(lambda, lambda_post_mean), "\n")
# cat("RMSE p     :", rmse(p,      p_post_mean), "\n")
# cat("RMSE mu    :", rmse(mu_A,   mu_post_mean), "\n")
# 


################################################################################
# real data analysis
################################################################################
# embrane_model_ver5

# rm(list = ls())
# =========================================================
# (A) R: Q_M, L_QM, logdet_QM 만들기 + X/Z long-format 만들기
# =========================================================

#' Build ICAR precision Q = D - W and reduced precision Q_M = M' Q M
#' W can be dense matrix or sparse Matrix::dgCMatrix.
#' Adds jitter to Q_M if needed.
build_QM <- function(W, M, jitter = 1e-6, make_spd = TRUE, max_tries = 8) {
  stopifnot(is.matrix(M))
  S <- nrow(M); m <- ncol(M)
  
  # Ensure W is sparse for speed if possible
  if (!inherits(W, "Matrix")) {
    W <- Matrix::Matrix(W, sparse = TRUE)
  } else {
    W <- Matrix::Matrix(W, sparse = TRUE)
  }
  
  # Q = D - W
  Dw <- Matrix::Diagonal(x = Matrix::rowSums(W))
  Q  <- Dw - W
  
  # Q_M = M' Q M  (m x m), typically dense
  QM <- t(M) %*% (Q %*% M)
  QM <- as.matrix(QM)
  QM <- 0.5 * (QM + t(QM))  # enforce symmetry numerically
  
  # Cholesky with jitter if needed
  eps <- jitter
  for (k in 0:max_tries) {
    QM_try <- QM
    if (make_spd) QM_try <- QM_try + (eps * (10^k)) * diag(m)
    chol_ok <- TRUE
    L <- tryCatch(chol(QM_try), error = function(e) { chol_ok <<- FALSE; NULL })
    if (chol_ok) {
      # R's chol returns upper-triangular U such that t(U)U = QM_try
      U <- L
      L_low <- t(U)                               # lower-triangular L such that L L' = QM_try
      logdet <- 2 * sum(log(diag(U)))             # log det(QM_try)
      return(list(Q = Q, QM = QM_try, L_QM = L_low, logdet_QM = logdet,
                  jitter_used = if (make_spd) eps * (10^k) else 0))
    }
  }
  stop("Cholesky failed even after jitter tries. Check QM definiteness / basis construction.")
}

#' Make long-format design matrices X, Z from array[T,S,p]
#' Output: matrix[T*S, p] where row n=(t-1)*S+s is x_{ts}^T.
make_long_design <- function(X_arr) {
  # X_arr: array dim c(T, S, p)
  d <- dim(X_arr)
  stopifnot(length(d) == 3)
  T <- d[1]; S <- d[2]; p <- d[3]
  X_long <- matrix(NA_real_, nrow = T*S, ncol = p)
  n <- 1
  for (t in 1:T) {
    for (s in 1:S) {
      X_long[n, ] <- X_arr[t, s, ]
      n <- n + 1
    }
  }
  X_long
}









# =========================================================
# (B) data 전처리
# =========================================================
# data 불러오기
getwd()
setwd("/Users/hyunseokyoon/Desktop/학교/대학원/Project/embrane_data_competition")
lbs_toy <- read.csv("lbs_seoul_internal_202403.csv")
pay_toy <- read.csv("pay_seoul_fixed_202403.csv")
W<-read.csv("seoul_adj_matrix.csv")

# 동일한 county_index 가지고 있음 확인
county_index <- W[,1]
sort(county_index)
sort(unique(lbs_toy$start_address))
sort(unique(pay_toy$address_2))

# 구별 cell 단위 + 일주일 단위로 집계
library(sf)
library(geodata)
library(dplyr)
library(lubridate)
library(data.table)

# 1) GADM 한국 경계 (level=3: 읍면동/구 단위)
kor3 <- geodata::gadm(country = "KOR", level = 3, path = tempdir())
kor3 <- st_as_sf(kor3)

# 2) 서울만 추출
# GADM 데이터 버전에 따라 NAME_1이 'Seoul' 또는 'Seoul-teukbyeolsi' 일 수 있습니다.
seoul <- kor3 %>% filter(NAME_1 %in% c("Seoul", "Seoul-teukbyeolsi"))
# 각 구 별 대표 좌표 추출
kor2 <- geodata::gadm(country = "KOR", level = 2, path = tempdir())
kor2 <- st_as_sf(kor2)
seoul <- kor2 %>% filter(NAME_1 %in% c("Seoul", "Seoul-teukbyeolsi"))
centroids <- st_centroid(seoul)
coords <- st_coordinates(centroids)
gu_centroid_table <- centroids %>%
  mutate(
    lon = coords[, 1],
    lat = coords[, 2]
  ) %>%
  st_drop_geometry() %>%
  select(
    gu_name = NAME_2,  # 필요 시 NAME_2 로 변경
    lat,
    lon
  )
head(gu_centroid_table)

gu_centroid_table$gu_name <- c("도봉구", "동대문구", "동작구", "은평구",
                               "강북구", "강동구", "강남구", "강서구",
                               "금천구", "구로구", "관악구", "광진구",
                               "종로구", "중구", "중랑구", "마포구",
                               "노원구", "서초구", "서대문구", "성북구",
                               "성동구", "송파구", "양천구", "영등포구",
                               "용산구")

gu_centroid_ordered <- gu_centroid_table %>%
  mutate(gu_name = factor(gu_name, levels = county_index)) %>%
  arrange(gu_name)

plot(seoul$geometry)
lbs_toy_week <- lbs_toy
lbs_toy_week <- lbs_toy_week %>%
  mutate(
    start_ts = as.POSIXct(start_ts, tz = "Asia/Seoul", format = "%Y-%m-%d %H:%M:%OS"))%>%
  mutate(
    week = as.Date(floor_date(start_ts, unit = "week", week_start = 1)),
  ) %>%
  filter(!is.na(week)) %>% # place_lat/lng NA는 위에서 이미 처리됨
  count(week, start_address, name = "n_exposure") %>%
  arrange(start_address, week, desc(n_exposure))

pay_toy_week <- pay_toy
pay_toy_week <- pay_toy_week %>%
  mutate(
    session_start = as.POSIXct(session_start, tz = "Asia/Seoul", format = "%Y-%m-%d %H:%M:%OS"))%>%
  mutate(
    week = as.Date(floor_date(session_start, unit = "week", week_start = 1)),
  ) %>%
  filter(!is.na(week)) %>% # place_lat/lng NA는 위에서 이미 처리됨
  count(week, address_2, name = "n_pay") %>%
  arrange(address_2, week, desc(n_pay))

colnames(lbs_toy_week) <- c("week", "county", "n_pay")
colnames(pay_toy_week) <- c("week", "county", "n_pay")

library(dplyr)
library(tidyr)

# -----------------------------
# 0) week / county 정리
# -----------------------------
# week를 Date로 (이미 Date면 as.Date는 안전)
lbs_toy_week <- lbs_toy_week %>% mutate(week = as.Date(week))
pay_toy_week <- pay_toy_week %>% mutate(week = as.Date(week))

# 전체 week 인덱스 (lbs/pay에 등장한 모든 week를 합쳐 정렬)
week_index <- sort(unique(c(lbs_toy_week$week, pay_toy_week$week)))
T <- length(week_index)

# 공간 인덱스
S <- length(county_index)

# -----------------------------
# 1) lbs -> E (T x S)
# -----------------------------
E_wide <- lbs_toy_week %>%
  select(week, county, n_pay) %>%
  mutate(county = as.character(county)) %>%
  group_by(week, county) %>%            # 혹시 중복행 있으면 합치기
  summarise(n_pay = sum(n_pay), .groups = "drop") %>%
  mutate(
    week = factor(week, levels = week_index),
    county = factor(county, levels = county_index)
  ) %>%
  tidyr::pivot_wider(names_from = county, values_from = n_pay, values_fill = 0) %>%
  arrange(week)

# 첫 열 week 제거하고 행렬화
E_mat <- as.matrix(E_wide[ , -1, drop = FALSE])
storage.mode(E_mat) <- "integer"

stopifnot(nrow(E_mat) == T, ncol(E_mat) == S)

# Stan용 array[T,S]
E <- array(E_mat, dim = c(T, S))
# 그런데 E 값이 Y 에 비해서 지나치게 크다. 
# 추정에 있어 너무 불안정하므로 100으로 나눠서 추정하겠음
E <- E/10

# -----------------------------
# 2) pay -> Y (T x S)
# -----------------------------
Y_wide <- pay_toy_week %>%
  select(week, county, n_pay) %>%
  mutate(county = as.character(county)) %>%
  group_by(week, county) %>%
  summarise(n_pay = sum(n_pay), .groups = "drop") %>%
  mutate(
    week = factor(week, levels = week_index),
    county = factor(county, levels = county_index)
  ) %>%
  tidyr::pivot_wider(names_from = county, values_from = n_pay, values_fill = 0) %>%
  arrange(week)

Y_mat <- as.matrix(Y_wide[ , -1, drop = FALSE])
storage.mode(Y_mat) <- "integer"

stopifnot(nrow(Y_mat) == T, ncol(Y_mat) == S)

Y <- array(Y_mat, dim = c(T, S))

# -----------------------------
# 3) 제약 체크: 0 <= Y <= E
# -----------------------------
if (any(Y < 0)) stop("Y has negative entries.")
if (any(Y > E)) {
  idx <- which(Y > E, arr.ind = TRUE)
  warning(sprintf("Found %d cells with Y > E. Consider fixing data. Example: t=%d, s=%d",
                  nrow(idx), idx[1,1], idx[1,2]))
  # 옵션: 강제로 min(Y,E)로 클리핑하고 싶으면 아래 주석 해제
  # Y <- pmin(Y, E)
}

# -----------------------------
# 4) W 정리: 1열이 구이름이라면 row/col names 세팅 후 county_index 순서로 재정렬
# -----------------------------
# W가 data.frame 형태라고 가정
W_df <- as.data.frame(W)

# 첫 컬럼이 구이름(예: "구이름")
name_col <- names(W_df)[1]

rownames(W_df) <- as.character(W_df[[name_col]])
W_df[[name_col]] <- NULL

# 컬럼도 구이름이어야 함 (현재 출력상 그렇게 되어 있음)
# county_index 순서로 행/열 재정렬
W_mat <- as.matrix(W_df)
W_mat <- W_mat[county_index, county_index, drop = FALSE]

# 숫자형으로 변환
storage.mode(W_mat) <- "numeric"

# 대칭/대각 0 체크(인접행렬이면 권장)
if (!isTRUE(all.equal(W_mat, t(W_mat)))) warning("W is not symmetric. Check adjacency construction.")
diag(W_mat) <- 0

W_adj <- W_mat  # 최종 adjacency

# -----------------------------
# 결과: E, Y, W_adj, week_index, county_index
# -----------------------------
str(E); str(Y); str(W_adj)

# moran's basis 구하기
library(Matrix)
library(RSpectra)

S <- nrow(W_adj)
stopifnot(ncol(W_adj) == S)

# (1) Ensure symmetry (recommended)
W_adj <- (W_adj + t(W_adj)) / 2
diag(W_adj) <- 0

# (2) Choose Moran basis dimension m  (set as you want)
m <- 20
# (3) Define linear operator for A = P W P without forming dense P
#     P x = x - mean(x)
Aop <- function(x, args) {
  xc <- x - mean(x)            # P x
  y  <- as.numeric(args$W_adj %*% xc)
  y  <- y - mean(y)            # P (W (P x))
  y
}

# (4) Eigen-decomposition (top m eigenvectors)
eig <- RSpectra::eigs_sym(
  A = Aop,
  n = S,
  k = m,
  which = "LA",                # largest algebraic
  opts = list(retvec = TRUE),
  args = list(W_adj = W_adj)
)

M <- eig$vectors              # S x m

lambda <- eig$values
plot(lambda, type = "b", pch = 19,
     xlab = "Basis index",
     ylab = "Moran eigenvalue",
     main = "Moran eigenvalue scree plot")
abline(h = 0, lty = 2, col = "red")
cum_prop <- cumsum(lambda) / sum(lambda)

plot(cum_prop, type="b", pch=19,
     xlab="m", ylab="cumulative proportion",
     main="Cumulative Moran eigenvalue proportion")
abline(h=c(0.7,0.8,0.9), lty=2)

m <- 9
# (3) Define linear operator for A = P W P without forming dense P
#     P x = x - mean(x)
Aop <- function(x, args) {
  xc <- x - mean(x)            # P x
  y  <- as.numeric(args$W_adj %*% xc)
  y  <- y - mean(y)            # P (W (P x))
  y
}

# (4) Eigen-decomposition (top m eigenvectors)
eig <- RSpectra::eigs_sym(
  A = Aop,
  n = S,
  k = m,
  which = "LA",                # largest algebraic
  opts = list(retvec = TRUE),
  args = list(W_adj = W_adj)
)

M <- eig$vectors              # S x m

# (5) Clean-up: enforce mean-zero and orthonormal columns (numerical stability)
M <- scale(M, center = TRUE, scale = FALSE)  # each column mean 0
M <- matrix(M, nrow = S, ncol = m)
sv <- svd(M)
M <- sv$u[, 1:m, drop = FALSE]   # S x m, orthonormal columns
dim(M)

# 현재 covariate 없으니까 X_arr, Z_arr 은 모두 0으로 채워넣자
pE <- pC <- 2

X_arr <- array(0, dim = c(T, S, pE))
Z_arr <- array(0, dim = c(T, S, pC))

# 1번째 채널: intercept = 1
X_arr[ , , 1] <- 1
Z_arr[ , , 1] <- 1
rm(list = ls())

library(cmdstanr)
library(Matrix)

# ---------------------------------------------------------
# (0) 네가 이미 만든 함수들: build_QM, make_long_design
# ---------------------------------------------------------
# build_QM(W, M, ...)
# make_long_design(X_arr)

logit <- function(p) log(p/(1-p))

# ---------------------------------------------------------
# (1) E, Y, W_adj, M, week_index, county_index 까지
#     (네가 위에서 이미 만든 걸 그대로 쓴다고 가정)
# ---------------------------------------------------------
# E: array[T,S] (integer-ish)
# Y: array[T,S]
# W_adj: SxS adjacency (numeric)
# M: Sxm Moran basis
# X_arr: array[T,S,pE]
# Z_arr: array[T,S,pC]
# ---- Amount용 covariate W_arr도 준비해야 함 ----
# pay_toy 데이터에 "total_amount" 같은 게 있다고 가정 (아래에서 예시로 집계)

# ---------------------------------------------------------
# (2) Amount: 주별/구별 total amount 집계 -> mean amount Abar = total / Y
# ---------------------------------------------------------
library(dplyr)
library(lubridate)
library(tidyr)

# 예시: pay_toy_weekly_amount 만들기
# pay_toy에 amount 컬럼명이 예를 들어 "amount" 라고 가정
# 실제 컬럼명에 맞게 바꿔줘.
pay_amt_week <- pay_toy %>%
  mutate(
    session_start = as.POSIXct(session_start, tz="Asia/Seoul", format="%Y-%m-%d %H:%M:%OS"),
    week = as.Date(floor_date(session_start, unit="week", week_start=1))
  ) %>%
  filter(!is.na(week)) %>%
  group_by(week, address_2) %>%
  summarise(total_amount = sum(amount, na.rm = TRUE), .groups="drop") %>%
  rename(county = address_2)

# week/county를 E,Y와 동일한 index로 맞춰 wide로 변환
A_wide <- pay_amt_week %>%
  mutate(
    week   = factor(as.Date(week), levels = week_index),
    county = factor(as.character(county), levels = county_index)
  ) %>%
  tidyr::pivot_wider(names_from = county, values_from = total_amount, values_fill = 0) %>%
  arrange(week)

A_total_mat <- as.matrix(A_wide[, -1, drop=FALSE])
storage.mode(A_total_mat) <- "numeric"
stopifnot(nrow(A_total_mat) == dim(Y)[1], ncol(A_total_mat) == dim(Y)[2])

A_total <- array(A_total_mat, dim = dim(Y))  # array[T,S]

# mean amount: Abar = total_amount / Y  (Y=0이면 NA 처리)
Abar <- array(NA_real_, dim = dim(Y))
Abar[Y > 0] <- A_total[Y > 0] / Y[Y > 0]
# 0 또는 음수/무한대 방지
Abar[!is.finite(Abar)] <- NA_real_
Abar[Abar <= 0] <- NA_real_

# ---------------------------------------------------------
# (3) Amount 관측 subset을 Stan에 넘기기 위한 (idx_A, Abar_obs)
#     long index n=(t-1)*S+s
# ---------------------------------------------------------
T <- dim(E)[1]
S <- dim(E)[2]

idx_mat <- which(!is.na(Abar), arr.ind = TRUE)  # columns: row=t, col=s
N_A <- nrow(idx_mat)

idx_A <- integer(N_A)
Abar_obs <- numeric(N_A)

if (N_A > 0) {
  for (i in 1:N_A) {
    t_i <- idx_mat[i, 1]
    s_i <- idx_mat[i, 2]
    idx_A[i] <- (t_i - 1) * S + s_i
    Abar_obs[i] <- Abar[t_i, s_i]
  }
}

# ---------------------------------------------------------
# (4) Q_M, L_QM 만들기
# ---------------------------------------------------------
qm_out <- build_QM(W = W_adj, M = M, jitter = 1e-6, make_spd = TRUE)
L_QM <- qm_out$L_QM
cat("QM jitter used:", qm_out$jitter_used, "\n")

# ---------------------------------------------------------
# (5) design matrices long-format
# ---------------------------------------------------------
X <- make_long_design(X_arr)   # [T*S, pE]
Z <- make_long_design(Z_arr)   # [T*S, pC]

# Amount covariates W_arr도 같은 방식으로 준비
# (지금 covariate 없다고 했으니 intercept만 예시)
pA <- 1
W_arr <- array(0, dim = c(T, S, pA))
W_arr[, , 1] <- 1
W_long <- make_long_design(W_arr)  # [T*S, pA]

# ---------------------------------------------------------
# (6) Stan inputs
# ---------------------------------------------------------
E_stan <- array(as.integer(round(E)), dim = c(T, S))
Y_stan <- array(as.integer(round(Y)), dim = c(T, S))

# ---- priors (예시) ----
a_tauE <- 1.0; b_tauE <- 0.1
a_tauC <- 1.0; b_tauC <- 0.1
a_tauA <- 1.0; b_tauA <- 0.1

sigma_phiE <- 0.5
sigma_phiC <- 0.5
sigma_phiA <- 0.5

mu_kappaE <- 1.0
sigma_kappaE <- 0.5

# beta priors
pE <- ncol(X); pC <- ncol(Z)
mu_betaE <- rep(0, pE)
mu_betaC <- rep(0, pC)
mu_betaA <- rep(0, pA)

Sigma_betaE <- diag(pE) * 10
Sigma_betaC <- diag(pC) * 10
Sigma_betaA <- diag(pA) * 10

L_Sigma_betaE <- t(chol(Sigma_betaE))
L_Sigma_betaC <- t(chol(Sigma_betaC))
L_Sigma_betaA <- t(chol(Sigma_betaA))

# amount noise precision prior tau0A ~ Gamma(a0A,b0A)
a0A <- 2.0; b0A <- 1.0

stan_data <- list(
  T = T, S = S, m = ncol(M),
  E = E_stan,
  Y = Y_stan,
  M = M,
  L_QM = L_QM,
  
  pE = pE,
  pC = pC,
  pA = pA,
  X = X,
  Z = Z,
  W = W_long,
  
  N_A = N_A,
  idx_A = idx_A,
  Abar_obs = Abar_obs,
  
  a_tauE = a_tauE, b_tauE = b_tauE,
  a_tauC = a_tauC, b_tauC = b_tauC,
  a_tauA = a_tauA, b_tauA = b_tauA,
  
  sigma_phiE = sigma_phiE,
  sigma_phiC = sigma_phiC,
  sigma_phiA = sigma_phiA,
  
  mu_kappaE = mu_kappaE,
  sigma_kappaE = sigma_kappaE,
  
  mu_betaE = mu_betaE,
  L_Sigma_betaE = L_Sigma_betaE,
  mu_betaC = mu_betaC,
  L_Sigma_betaC = L_Sigma_betaC,
  mu_betaA = mu_betaA,
  L_Sigma_betaA = L_Sigma_betaA,
  
  a0A = a0A,
  b0A = b0A
)

# ---------------------------------------------------------
# (7) 초기값 (2-layer make_inits_safe를 3-layer로 확장)
# ---------------------------------------------------------
make_inits_safe_3layer <- function(chain_id = 1){
  E_vec <- as.numeric(stan_data$E)
  Y_vec <- as.numeric(stan_data$Y)
  
  # exposure intercept rough init
  etaE0 <- log(mean(E_vec + 0.5))
  
  # conversion overall ratio
  p0 <- (sum(Y_vec) + 0.5) / (sum(E_vec) + 1)
  p0 <- min(max(p0, 1e-4), 1 - 1e-4)
  etaC0 <- logit(p0)
  
  beta_E0 <- rep(0, stan_data$pE)
  beta_C0 <- rep(0, stan_data$pC)
  beta_A0 <- rep(0, stan_data$pA)
  
  # intercept detection (첫 열이 전부 1이면 intercept로 가정)
  has_int_X <- (ncol(stan_data$X) >= 1) && isTRUE(all(abs(stan_data$X[,1] - 1) < 1e-12))
  has_int_Z <- (ncol(stan_data$Z) >= 1) && isTRUE(all(abs(stan_data$Z[,1] - 1) < 1e-12))
  has_int_W <- (ncol(stan_data$W) >= 1) && isTRUE(all(abs(stan_data$W[,1] - 1) < 1e-12))
  
  if (has_int_X) beta_E0[1] <- etaE0
  if (has_int_Z) beta_C0[1] <- etaC0
  
  # amount intercept: log(Abar) 평균 정도로
  if (stan_data$N_A > 0 && has_int_W) {
    beta_A0[1] <- mean(log(stan_data$Abar_obs), na.rm = TRUE)
  }
  
  set.seed(1000 + chain_id)
  beta_E0 <- beta_E0 + rnorm(length(beta_E0), 0, 0.01)
  beta_C0 <- beta_C0 + rnorm(length(beta_C0), 0, 0.01)
  beta_A0 <- beta_A0 + rnorm(length(beta_A0), 0, 0.01)
  
  list(
    beta_E  = beta_E0,
    beta_C  = beta_C0,
    beta_A  = beta_A0,
    
    kappa_E = 15,
    
    tau_E   = 1,
    tau_C   = 1,
    tau_A   = 1,
    
    phi_E   = 0,
    phi_C   = 0,
    phi_A   = 0,
    
    # sigma_A^2 = 1/tau0A  -> start with moderate sd (e.g. 0.5)
    tau0A   = 1/(0.5^2),
    
    zE = matrix(0, nrow = stan_data$T, ncol = stan_data$m),
    zC = matrix(0, nrow = stan_data$T, ncol = stan_data$m),
    zA = matrix(0, nrow = stan_data$T, ncol = stan_data$m)
  )
}

# ---------------------------------------------------------
# (8) 샘플링
# ---------------------------------------------------------
stan_file <- "exposure_conversion_amount_3layer.stan"
mod <- cmdstan_model(stan_file)

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  init = make_inits_safe_3layer,
  adapt_delta = 0.95,
  max_treedepth = 12,
  seed = 20260110
)

print(fit$summary(c("tau_E","tau_C","tau_A","phi_E","phi_C","phi_A","kappa_E","tau0A")))
print(fit$summary(variables = c("beta_E","beta_C","beta_A")))






