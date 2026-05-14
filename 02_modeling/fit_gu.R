library(dplyr)
library(lubridate)
library(tidyr)
# data 불러오기
exp_daily<-read.csv("data/processed/lbs_visit_summary_final.csv")
pay_daily<-read.csv("data/processed/gld.pay_daily_summary.csv")
adj_gu<-read.csv("data/processed/seoul_adj_matrix_1.csv")
adj_dong<-read.csv("data/processed/seoul_adj_matrix_2.csv")
################################################################################
# 최종단 분석
################################################################################
# (1) 구/동 별 adjacency matrix 추출: W 역할
gu_index <- adj_gu[,1]
dong_index <- adj_dong[,1]

adj_gu_df <- as.data.frame(adj_gu)
name_col <- names(adj_gu_df)[1]
rownames(adj_gu_df) <- as.character(adj_gu_df[[name_col]])
adj_gu_df[[name_col]] <- NULL
adj_gu_mat <- as.matrix(adj_gu_df)
adj_gu_mat <- adj_gu_mat[gu_index, gu_index, drop = FALSE]

adj_dong_df <- as.data.frame(adj_dong)
name_col <- names(adj_dong_df)[1]
rownames(adj_dong_df) <- as.character(adj_dong_df[[name_col]])
adj_dong_df[[name_col]] <- NULL
adj_dong_mat <- as.matrix(adj_dong_df)
adj_dong_mat <- adj_dong_mat[dong_index, dong_index, drop = FALSE]

# 숫자형으로 변환
storage.mode(adj_gu_mat) <- "numeric"
storage.mode(adj_dong_mat) <- "numeric"
# 대칭/대각 0 체크(인접행렬이면 권장)
if (!isTRUE(all.equal(adj_gu_mat, t(adj_gu_mat)))) warning("W is not symmetric. Check adjacency construction.")
diag(adj_gu_mat) <- 0
if (!isTRUE(all.equal(adj_dong_mat, t(adj_dong_mat)))) warning("W is not symmetric. Check adjacency construction.")
diag(adj_dong_mat) <- 0

# 최종 adjacency
adj_gu <- adj_gu_mat
adj_dong <- adj_dong_mat

# 구별로 다시 나누자
index <- exp_daily%>%select(ADM_GU, ADM_NM)
gu_idx<-rownames(adj_gu)
adj_dong_list <- list()


for(i in seq_along(gu_idx)){
  gu <- gu_idx[i]
  dong <- unique(index[index$ADM_GU == gu, 2])
  
  adj_dong_list[[as.character(gu)]] <- adj_dong[
    rownames(adj_dong) %in% dong,
    colnames(adj_dong) %in% dong
  ]
}


################################################################################
# (2) 구/동 별 E/Y/A 추출: 전체년도 / 년 - 달별로 집계
################################################################################

# -----------------------------
# 1) exposure -> E (T x S)
# -----------------------------

head(exp_daily)
exp_monthly <- exp_daily %>%
  mutate(
    visit_month = floor_date(as.Date(visit_date), unit = "month")
  ) %>%
  group_by(visit_month, ADM_GU) %>%
  summarise(
    total_gu_visit = sum(total_dong_visit, na.rm = TRUE),
    .groups = "drop"
  )

E_gu <- exp_monthly %>%
  select(visit_month, ADM_GU, total_gu_visit) %>%
  pivot_wider(
    names_from  = ADM_GU,
    values_from = total_gu_visit,
    values_fill = 0
  ) %>%
  arrange(visit_month)

E_gu
E_gu_mat <- as.matrix(E_gu[,-1])
as.character(E_gu$visit_month)
rownames(E_gu_mat) <- as.character(E_gu$visit_month)
E_mat <- E_gu_mat
E_mat
# -----------------------------
# 2) pay -> Y (T x S)
# -----------------------------
head(pay_daily)
pay_monthly <- pay_daily %>%
  mutate(
    pay_month = floor_date(as.Date(pay_date), unit = "month")
  ) %>%
  group_by(pay_month, ADM_GU) %>%
  summarise(
    total_amount  = sum(total_amount, na.rm = TRUE),
    payment_count = sum(payment_count, na.rm = TRUE),
    .groups = "drop"
  )

Y_count <- pay_monthly %>%
  select(pay_month, ADM_GU, payment_count) %>%
  pivot_wider(
    names_from  = ADM_GU,
    values_from = payment_count,
    values_fill = 0
  ) %>%
  arrange(pay_month)

Y_count_mat <- as.matrix(Y_count[,-1])
rownames(Y_count_mat) <- Y_count$pay_month
Y_mat <- Y_count_mat
dim(Y_mat)
head(Y_mat)

Y_amount <- pay_monthly %>%
  select(pay_month, ADM_GU, total_amount) %>%
  pivot_wider(
    names_from  = ADM_GU,
    values_from = total_amount,
    values_fill = 0
  ) %>%
  arrange(pay_month)
Y_amount_mat <- as.matrix(Y_amount[,-1])
rownames(Y_amount_mat) <- as.character(Y_amount$pay_month)
dim(Y_amount_mat)
head(Y_amount_mat)
# -----------------------------
# 제약 체크: 0 <= Y <= E
# -----------------------------
if (any(Y_mat < 0)) stop("Y has negative entries.")
if (any(Y_mat > E_mat)) {
  idx <- which(Y_mat > E_mat, arr.ind = TRUE)
  warning(sprintf("Found %d cells with Y > E. Consider fixing data. Example: t=%d, s=%d",
                  nrow(idx), idx[1,1], idx[1,2]))
  # 옵션: 강제로 min(Y,E)로 클리핑하고 싶으면 아래 주석 해제
  Y_mat <- pmin(Y_mat, E_mat)
}

# ---------------------------------------------------------
# 3) A bar = total / Y
# ---------------------------------------------------------
A_bar_mat <- Y_amount_mat / Y_count_mat
A_bar_mat[Y_count_mat == 0] <- NA

################################################################################
# (3) Stan 용 데이터 세팅
#     long index n=(t-1)*S+s
################################################################################
E <- E_mat
Y <- Y_mat
Abar <- A_bar_mat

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

# moran's basis 구하기: 
## 1. gu: m=10
## 2. dong: m=80
## 으로 세팅할 것
library(Matrix)
library(RSpectra)

S <- nrow(adj_gu)
isSymmetric(adj_gu)

# elbow point 찾아서 차원축소하는 차원 찾는 과정
# # (2) Choose Moran basis dimension m  (set as you want)
# m <- dim(adj_dong)[1]-1
# m <- 100
# # (3) Define linear operator for A = P W P without forming dense P
# #     P x = x - mean(x)
# Aop <- function(x, args) {
#   xc <- x - mean(x)            # P x
#   y  <- as.numeric(args$adj_dong %*% xc)
#   y  <- y - mean(y)            # P (W (P x))
#   y
# }
# 
# # (4) Eigen-decomposition (top m eigenvectors)
# eig <- RSpectra::eigs_sym(
#   A = Aop,
#   n = S,
#   k = m,
#   which = "LA",                # largest algebraic
#   opts = list(retvec = TRUE),
#   args = list(adj_dong = adj_dong)
# )
# 
# M <- eig$vectors              # S x m
# 
# lambda <- eig$values
# plot(lambda, type = "b", pch = 19,
#      xlab = "Basis index",
#      ylab = "Moran eigenvalue",
#      main = "Moran eigenvalue scree plot")
# abline(h = 0, lty = 2, col = "red")
# cum_prop <- cumsum(lambda) / sum(lambda)
# 
# plot(cum_prop, type="b", pch=19,
#      xlab="m", ylab="cumulative proportion",
#      main="Cumulative Moran eigenvalue proportion")
# abline(h=c(0.7,0.8,0.9), lty=2)
W_adj <- adj_gu
m <- 15
Aop <- function(x, args) {
  xc <- x - mean(x)            # P x
  y  <- as.numeric(args$W_adj %*% xc)
  y  <- y - mean(y)            # P (W (P x))
  y
}
eig <- RSpectra::eigs_sym(
  A = Aop,
  n = S,
  k = m,
  which = "LA",                # largest algebraic
  opts = list(retvec = TRUE),
  args = list(W_adj = W_adj)
)
M <- eig$vectors              # S x m
# Clean-up: enforce mean-zero and orthonormal columns (numerical stability)
M <- scale(M, center = TRUE, scale = FALSE)  # each column mean 0
M <- matrix(M, nrow = S, ncol = m)
sv <- svd(M)
M <- sv$u[, 1:m, drop = FALSE]   # S x m, orthonormal columns
dim(M)

# 현재 covariate 없으니까 X_arr, Z_arr 은 모두 1로 채워넣어서 intercept 로 사용
pE <- pC <- 1

X_arr <- array(1, dim = c(T, S, pE))
Z_arr <- array(1, dim = c(T, S, pC))

# 1번째 채널: intercept = 1
X_arr[ , , 1] <- 1
Z_arr[ , , 1] <- 1


library(cmdstanr)
library(Matrix)

# ---------------------------------------------------------
# (0) 네가 이미 만든 함수들: build_QM, make_long_design
# ---------------------------------------------------------
# build_QM(W, M, ...)
# make_long_design(X_arr)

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
E_stan <- array(as.integer(round(E_mat)), dim = c(T, S))
Y_stan <- array(as.integer(round(Y_mat)), dim = c(T, S))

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
dim(E_stan)
dim(Y_stan)
dim(M)
dim(L_QM)
dim(Z)
dim(W_long)

E_stan[E_stan < Y_stan] <- E_stan[E_stan < Y_stan] + Y_stan[E_stan < Y_stan]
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
stan_file <- "exposure_conversion_amount_layer.stan"
mod <- cmdstan_model(stan_file)

fit_2 <- mod$sample(
  data = stan_data,
  chains = 1,
  parallel_chains = 1,
  iter_warmup = 1000,
  iter_sampling = 1000,
  init = make_inits_safe_3layer,
  adapt_delta = 0.95,
  max_treedepth = 12,
  seed = 20260110,
  refresh = 10
)

library(cmdstanr)
library(posterior)
library(ggplot2)
library(tidyr)
library(dplyr)

inv_logit <- function(x) 1/(1+exp(-x))

# Stan row-major( t then s ) long index n=(t-1)*S+s 에 맞게 byrow=TRUE
reshape_TS <- function(v_long, T, S) {
  matrix(v_long, nrow = T, ncol = S, byrow = TRUE)
}

# rownames가 "19358" 같은 형태면 Date로 복원 (1970 origin)
fix_rownames_date <- function(rn) {
  if (all(grepl("^[0-9]+$", rn))) {
    return(as.character(as.Date(as.numeric(rn), origin = "1970-01-01")))
  }
  rn
}

# heatmap
plot_heatmap_TS <- function(mat, title = "") {
  df <- as.data.frame(mat)
  df$t <- rownames(df)
  df_long <- pivot_longer(df, -t, names_to = "s", values_to = "value")
  ggplot(df_long, aes(x = s, y = t, fill = value)) +
    geom_tile() +
    labs(title = title, x = "region(s)", y = "date(t)") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
}

# Stan row-major( t then s ) long index n=(t-1)*S+s 에 맞게 byrow=TRUE
reshape_TS <- function(v_long, T, S) {
  matrix(v_long, nrow = T, ncol = S, byrow = TRUE)
}

# rownames가 "19358" 같은 형태면 Date로 복원 (1970 origin)
fix_rownames_date <- function(rn) {
  if (all(grepl("^[0-9]+$", rn))) {
    return(as.character(as.Date(as.numeric(rn), origin = "1970-01-01")))
  }
  rn
}

# heatmap
plot_heatmap_TS <- function(mat, title = "") {
  df <- as.data.frame(mat)
  df$t <- rownames(df)
  df_long <- pivot_longer(df, -t, names_to = "s", values_to = "value")
  ggplot(df_long, aes(x = s, y = t, fill = value)) +
    geom_tile() +
    labs(title = title, x = "region(s)", y = "date(t)") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
}

# posterior draws
d_lambda <- fit_2$draws("lambda")      # vector[T*S]
d_p      <- fit_2$draws("p")           # vector[T*S]
d_muA    <- fit_2$draws("mu_lin_A")    # transformed parameter: vector[T*S]
d_tau0A  <- fit_2$draws("tau0A")       # scalar

# posterior mean (long)
lambda_mean_long <- summarise_draws(d_lambda, mean = mean)$mean
p_mean_long      <- summarise_draws(d_p,      mean = mean)$mean
muA_mean_long    <- summarise_draws(d_muA,    mean = mean)$mean

# (T,S)로 복원
lambda_hat <- reshape_TS(lambda_mean_long, T, S)
p_hat      <- reshape_TS(p_mean_long,      T, S)

# amount: location(mu) 기반의 exp(mu) (median에 해당)
muA_hat_med <- reshape_TS(exp(muA_mean_long), T, S)

# amount: lognormal mean = exp(mu + 0.5*sigma^2)
tau0A_draws <- as.numeric(d_tau0A)
sigmaA_mean <- mean(1 / sqrt(as.numeric(tau0A_draws)))
muA_hat_mean <- reshape_TS(exp(muA_mean_long + 0.5 * sigmaA_mean^2), T, S)

# row/col 이름 붙이기 (이미 E_mat에 있는 걸 그대로 씀)
rownames(lambda_hat) <- fix_rownames_date(rownames(E_mat)); colnames(lambda_hat) <- colnames(E_mat)
rownames(p_hat)      <- fix_rownames_date(rownames(E_mat)); colnames(p_hat)      <- colnames(E_mat)
rownames(muA_hat_med)  <- fix_rownames_date(rownames(E_mat)); colnames(muA_hat_med)  <- colnames(E_mat)
rownames(muA_hat_mean) <- fix_rownames_date(rownames(E_mat)); colnames(muA_hat_mean) <- colnames(E_mat)

# heatmap
plot_heatmap_TS(lambda_hat, "lambda_hat (posterior mean of lambda)")
plot_heatmap_TS(p_hat,      "p_hat (posterior mean of p)")
plot_heatmap_TS(muA_hat_med,  "muA_hat (exp(E[mu_lin_A]) : approx median)")
# 또는 mean 버전:
# plot_heatmap_TS(muA_hat_mean, "muA_hat (exp(E[mu]+0.5*sigma_A^2) : approx mean)")

# draws_array (iter × chain × (T*S)) → array(draw × T × S)
draws_long_to_T_S <- function(draws_long, T, S) {
  da <- posterior::as_draws_array(draws_long)
  
  # iter × chain → draw
  n_iter  <- dim(da)[1]
  n_chain <- dim(da)[2]
  n_draw  <- n_iter * n_chain
  
  # (draw × (T*S))
  mat <- matrix(
    as.numeric(da),
    nrow = n_draw,
    ncol = T * S,
    byrow = TRUE
  )
  
  # (draw × T × S)
  array(
    mat,
    dim = c(n_draw, T, S)
  )
}

# draws_scalar: scalar 파라미터 draws (kappa_E 같은 것)
# 반환: array [draw, T, S] (각 draw 값이 모든 t,s에 복제됨)
scalar_draws_to_T_S <- function(draws_scalar, T, S) {
  da <- posterior::as_draws_array(draws_scalar)  # iter × chain × 1
  v  <- as.numeric(da)                           # length = n_draw
  n_draw <- length(v)
  
  # 각 draw 값을 T*S번 반복해서 (draw × (T*S)) 만든 뒤 array로
  mat <- matrix(rep(v, each = T*S), nrow = n_draw, ncol = T*S, byrow = TRUE)
  array(mat, dim = c(n_draw, T, S))
}
# Stan draws 가져오기
d_lambda <- fit_2$draws("lambda")      # vector[T*S] (generated quantities)
d_p      <- fit_2$draws("p")           # vector[T*S] (generated quantities)
d_muA    <- fit_2$draws("mu_lin_A")    # vector[T*S] (transformed params)
d_kappa  <- fit_2$draws("kappa_E")     # scalar

# (draw, T, S)
lambda_arr <- draws_long_to_T_S(d_lambda, T, S)
p_arr      <- draws_long_to_T_S(d_p,      T, S)

# amount는 네가 원하는 scale에 맞게:
# (A) mu_lin_A 자체 (log-scale)
muA_lin_arr <- draws_long_to_T_S(d_muA, T, S)
# (B) exp(mu_lin_A): median-scale muA
muA_arr <- exp(muA_lin_arr)

# kappa_E: (draw, T, S)로 broadcast
kappa_arr <- scalar_draws_to_T_S(d_kappa, T, S)

# 확인
dim(lambda_arr); dim(p_arr); dim(muA_arr); dim(kappa_arr)
# 모두: (n_draw, T, S)

d_tau0A <- fit_2$draws("tau0A")
sigmaA_arr <- scalar_draws_to_T_S(d_tau0A, T, S)

arr_list <- list(
  lambda = lambda_arr,
  p      = p_arr,
  muA    = muA_arr,     # exp(mu_lin_A)
  kappaE = kappa_arr,
  sigmaA = sigmaA_arr
)

dim(arr_list$p)


# time_idx, space_idx는 이미 정의돼 있다고 가정
time_idx  <- sort(unique(exp_monthly$visit_month))  # length == T 여야 함
space_idx <- sort(unique(exp_monthly$ADM_GU))       # length == S 여야 함

# (draw, T, S) array에 dimnames 붙이는 헬퍼
add_time_space_dimnames <- function(a, time_idx, space_idx, draw_prefix = "draw") {
  stopifnot(length(dim(a)) == 3)
  stopifnot(dim(a)[2] == length(time_idx))
  stopifnot(dim(a)[3] == length(space_idx))

  dn <- list(
    draw  = sprintf("%s_%d", draw_prefix, seq_len(dim(a)[1])),
    time  = as.character(time_idx),
    space = as.character(space_idx)
  )
  dimnames(a) <- dn
  a
}

# arr_list의 모든 array에 일괄 적용
arr_list <- lapply(arr_list, add_time_space_dimnames,
                   time_idx = time_idx, space_idx = space_idx)

# 확인
dim(arr_list$p)
dimnames(arr_list$p)
# 예: 특정 구/월의 p draws 보기
# arr_list$p[, "2024-10", "강남구"]  (time/space가 character로 붙어있을 때)

arr_list$p
save(arr_list, file = "fit_gu_samples.rData")


dim(arr_list$kappaE)



