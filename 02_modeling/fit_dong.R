library(dplyr)
library(lubridate)
library(tidyr)
################################################################################
# 최종단 분석
################################################################################
# (1) 구/동 별 adjacency matrix 추출: W 역할
getwd()

adj_gu<-read.csv("data/processed/seoul_adj_matrix_1.csv")
adj_dong<-read.csv("data/processed/seoul_adj_matrix_2.csv")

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


################################################################################
# (2) 구/동 별 E/Y/A 추출: 전체년도 / 년 - 달별로 집계
################################################################################

# -----------------------------
# 1) exposure -> E (T x S)
# -----------------------------
exp_daily<-read.csv("data/processed/lbs_visit_summary_final.csv")
head(exp_daily)
exp_monthly <- exp_daily %>%
  mutate(
    visit_month = floor_date(as.Date(visit_date), unit = "month"),
  ) %>%
  group_by(visit_month, ADM_NM) %>%
  summarise(
    total_dong_visit = sum(total_dong_visit, na.rm = TRUE),
    .groups = "drop"
  )
head(exp_monthly)
E_dong <- exp_monthly %>%
  select(visit_month, ADM_NM, total_dong_visit) %>%
  pivot_wider(
    names_from  = ADM_NM,
    values_from = total_dong_visit,
    values_fill = 0
  ) %>%
  arrange(visit_month)
E_dong_mat <- as.matrix(E_dong[,-1])
rownames(E_dong_mat) <- E_dong$visit_month
E_mat <- E_dong_mat
dim(E_mat)
# -----------------------------
# 2) pay -> Y (T x S)
# -----------------------------
pay_daily<-read.csv("data/processed/gld.pay_daily_summary.csv")
pay_monthly <- pay_daily %>%
  mutate(
    pay_month = floor_date(as.Date(pay_date), unit = "month")
  ) %>%
  group_by(pay_month, ADM_NM) %>%
  summarise(
    total_amount  = sum(total_amount, na.rm = TRUE),
    payment_count = sum(payment_count, na.rm = TRUE),
    .groups = "drop"
  )

Y_count <- pay_monthly %>%
  select(pay_month, ADM_NM, payment_count) %>%
  pivot_wider(
    names_from  = ADM_NM,
    values_from = payment_count,
    values_fill = 0
  ) %>%
  arrange(pay_month)
Y_count_mat <- as.matrix(Y_count[,-1])
rownames(Y_count_mat) <- Y_count$pay_month
Y_mat <- Y_count_mat
dim(Y_mat)

Y_amount <- pay_monthly %>%
  select(pay_month, ADM_NM, total_amount) %>%
  pivot_wider(
    names_from  = ADM_NM,
    values_from = total_amount,
    values_fill = 0
  ) %>%
  arrange(pay_month)
Y_amount_mat <- as.matrix(Y_amount[,-1])
rownames(Y_amount_mat) <- Y_amount$pay_month
dim(Y_amount_mat)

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
## 2. dong: m=100
## 으로 세팅할 것
library(Matrix)
library(RSpectra)

S <- nrow(adj_dong)
isSymmetric(adj_dong)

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
W_adj <- adj_dong
m <- 80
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
stan_file <- "02_modeling/stan/exposure_conversion_amount_layer.stan"
mod <- cmdstan_model(stan_file)
dir.create("cmdstan_output", showWarnings = FALSE)

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  init = make_inits_safe_3layer,
  adapt_delta = 0.95,
  max_treedepth = 12,
  seed = 20260110,
  refresh = 10,
  output_dir = "cmdstan_output"
)

save(fit, file = "fit_dong.RData")


print(fit$summary(c("tau_E","tau_C","tau_A","phi_E","phi_C","phi_A","kappa_E","tau0A")))
print(fit$summary(variables = c("beta_E","beta_C","beta_A")))

file.exists(fit$output_files())
cat("tempdir():", tempdir(), "\n")
ofs <- fit$output_files()
print(ofs)
print(file.exists(ofs))
