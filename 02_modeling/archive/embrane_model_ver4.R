rm(list = ls())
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

# =========================================================
# (C) cmdstanr 샘플 실행 스크립트 (데이터 리스트 포함)
# =========================================================

library(cmdstanr)
library(Matrix)

# ---- 0) 준비: 네 데이터가 이미 있다고 가정 ----
# E: int matrix or array [T,S] - exposure data
# Y: int matrix or array [T,S] - pay data
# M: numeric matrix [S,m] - moran's matrix
# W: adjacency [S,S] (0/1 or weights), 가능하면 sparse
# X_arr: numeric array [T,S,pE] - 공휴일 여부(S 모두 1, T만 바뀜, pE = 1) / for exposure
# Z_arr: numeric array [T,S,pC] - 공휴일 여부(S 모두 1, T만 바뀜, pE = 1) / for pay

# 예시 체크
T <- dim(E)[1]
S <- dim(E)[2]
m <- ncol(M)
pE <- dim(X_arr)[3]
pC <- dim(Z_arr)[3]
W <- W_adj
# ---- 1) Q_M, L_QM 만들기 ----
qm_out <- build_QM(W = W, M = M, jitter = 1e-6, make_spd = TRUE)
L_QM <- qm_out$L_QM
logdet_QM <- qm_out$logdet_QM  # centered 버전에서만 필요 (비중심화에는 없어도 됨)

cat("QM jitter used:", qm_out$jitter_used, "\n")

# ---- 2) 디자인 행렬 long-format ----
X <- make_long_design(X_arr)   # [T*S, pE]
Z <- make_long_design(Z_arr)   # [T*S, pC]

# ---- 3) Stan 입력에 맞게 E,Y를 array[T,S] int로 ----
# cmdstanr는 R의 matrix를 array로 넘겨도 대체로 잘 되지만,
# 명확하게 array로 변환해 둠
E_stan <- array(as.integer(E), dim = c(T, S))
Y_stan <- array(as.integer(Y), dim = c(T, S))

# ---- 4) prior 하이퍼파라미터 예시 ----
# (네 문서 priors와 매칭)
a_tauE <- 1.0; b_tauE <- 0.1
a_tauC <- 1.0; b_tauC <- 0.1

sigma_phiE <- 0.5
sigma_phiC <- 0.5

mu_kappaE <- 1.0
sigma_kappaE <- 0.001

# beta priors: multivariate normal
mu_betaE <- rep(0, pE)
mu_betaC <- rep(0, pC)

Sigma_betaE <- diag(pE) * 10
Sigma_betaC <- diag(pC) * 10
L_Sigma_betaE <- chol(Sigma_betaE)  # R chol gives upper; Stan expects lower in code above
L_Sigma_betaE <- t(L_Sigma_betaE)   # make it lower
L_Sigma_betaC <- t(chol(Sigma_betaC))

# ---- 5) Stan data list 구성 ----
# 비중심화 버전 stan 파일 기준 (logdet_QM는 필요 없음)
stan_data <- list(
  T = T, S = S, m = m,
  E = E_stan,
  Y = Y_stan,
  M = M,
  L_QM = L_QM,
  pE = pE,
  pC = pC,
  X = X,
  Z = Z,
  a_tauE = a_tauE, b_tauE = b_tauE,
  a_tauC = a_tauC, b_tauC = b_tauC,
  sigma_phiE = sigma_phiE,
  sigma_phiC = sigma_phiC,
  mu_kappaE = mu_kappaE,
  sigma_kappaE = sigma_kappaE,
  mu_betaE = mu_betaE,
  L_Sigma_betaE = L_Sigma_betaE,
  mu_betaC = mu_betaC,
  L_Sigma_betaC = L_Sigma_betaC
)

# ---- 6) Stan 모델 컴파일 & 샘플링 ----
logit <- function(p) log(p/(1-p))

make_inits_safe <- function(chain_id = 1){
  # ---- 1) R stan_data에는 E_vec/Y_vec가 없으므로 E,Y에서 직접 만든다 ----
  E_mat <- stan_data$E  # array [T,S]
  Y_mat <- stan_data$Y
  
  E_vec <- as.numeric(E_mat)
  Y_vec <- as.numeric(Y_mat)
  
  # ---- 2) exposure의 평균 스케일(로그) ----
  etaE0 <- log(mean(E_vec + 0.5))
  
  # ---- 3) conversion의 전체 비율 ----
  p0 <- (sum(Y_vec) + 0.5) / (sum(E_vec) + 1)
  p0 <- min(max(p0, 1e-4), 1 - 1e-4)
  etaC0 <- logit(p0)
  
  # ---- 4) X/Z에 intercept(상수열)가 있는지 체크 ----
  has_int_X <- (ncol(stan_data$X) >= 1) && isTRUE(all(abs(stan_data$X[,1] - 1) < 1e-12))
  has_int_Z <- (ncol(stan_data$Z) >= 1) && isTRUE(all(abs(stan_data$Z[,1] - 1) < 1e-12))
  
  beta_E0 <- rep(0, stan_data$pE)
  beta_C0 <- rep(0, stan_data$pC)
  
  if (has_int_X) beta_E0[1] <- etaE0
  if (has_int_Z) beta_C0[1] <- etaC0
  
  # ---- 5) 체인별로 아주 약한 jitter (optional, but helps) ----
  set.seed(1000 + chain_id)
  beta_E0 <- beta_E0 + rnorm(length(beta_E0), 0, 0.01)
  beta_C0 <- beta_C0 + rnorm(length(beta_C0), 0, 0.01)
  
  list(
    beta_E  = beta_E0,
    beta_C  = beta_C0,
    
    # kappa는 너무 작게 시작하면 난리남 → 일단 5~20 권장
    kappa_E = 15,
    
    tau_E   = 1,
    tau_C   = 1,
    
    phi_E   = 0,
    phi_C   = 0,
    
    # non-centered shocks 0에서 시작 → u=0
    zE = matrix(0, nrow = stan_data$T, ncol = stan_data$m),
    zC = matrix(0, nrow = stan_data$T, ncol = stan_data$m)
  )
}

stan_file <- "exposure_conversion_layer.stan"
mod <- cmdstan_model(stan_file)

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  init = make_inits_safe,
  adapt_delta = 0.95,
  max_treedepth = 12,
  seed = 20260109
)


# initialization 없는 버전
stan_file <- "exposure_conversion_layer.stan"
mod <- cmdstan_model(stan_file)

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  adapt_delta = 0.9,
  max_treedepth = 12,
  seed = 20260108
)

########################################################
# traceplot
########################################################

library(posterior)
library(bayesplot)
library(dplyr)
library(tidyr)
library(ggplot2)

# draws를 posterior::draws_array 형태로
draws_arr <- fit$draws(format = "draws_array")

# 1) scalar params traceplot
pars_scalar <- c("tau_E","tau_C","phi_E","phi_C","kappa_E")

bayesplot::mcmc_trace(draws_arr, pars = pars_scalar) +
  ggtitle("Traceplot: scalar parameters")

# 2) beta traceplot (차원이 크면 일부만)
# beta를 전부 보고 싶으면 (pE/pC가 작을 때만 추천)
bayesplot::mcmc_trace(draws_arr, pars = fit$metadata()$model_params[grepl("^beta_", fit$metadata()$model_params)])

# lambda, p는 vector[T*S]라서 차원이 큼 -> 요약 통계가 효율적
draws_lambda <- fit$draws("lambda", format = "draws_matrix")
draws_p      <- fit$draws("p",      format = "draws_matrix")

lambda_mean <- colMeans(draws_lambda)
p_mean      <- colMeans(draws_p)

# 3) lambda, p traceplot
make_idx_names <- function(prefix, T, S, t_vec = NULL, s_vec = NULL) {
  if (is.null(t_vec)) t_vec <- 1:T
  if (is.null(s_vec)) s_vec <- 1:S
  idx <- as.vector(outer(t_vec, s_vec, function(t,s) (t-1)*S + s))
  paste0(prefix, "[", idx, "]")
}
draws_arr <- fit$draws(format = "draws_array")
T <- stan_data$T
S <- stan_data$S
lambda_names <- make_idx_names("lambda", T, S)  # "lambda[1]" ... "lambda[T*S]"
p_names      <- make_idx_names("p",      T, S)

save_trace_pages <- function(draws_arr, var_names, file, n_per_page = 12) {
  pdf(file, width = 10, height = 8)
  on.exit(dev.off(), add = TRUE)
  
  n <- length(var_names)
  pages <- split(var_names, ceiling(seq_along(var_names) / n_per_page))
  
  for (i in seq_along(pages)) {
    print(
      bayesplot::mcmc_trace(draws_arr, pars = pages[[i]]) +
        ggtitle(sprintf("Traceplot page %d / %d", i, length(pages)))
    )
  }
}

# lambda traceplots
save_trace_pages(draws_arr, lambda_names, file = "plot/trace_lambda_all.pdf", n_per_page = 12)

# p traceplots
save_trace_pages(draws_arr, p_names, file = "plot/trace_p_all.pdf", n_per_page = 12)

########################################################
# posterior mean 시각화
########################################################

# posterior mean
lambda_mat <- matrix(lambda_mean, nrow = T, ncol = S, byrow = TRUE)
p_mat      <- matrix(p_mean,      nrow = T, ncol = S, byrow = TRUE)
kappa_post <- mean(fit$draws("kappa_E", format = "draws_matrix"))

length(county_index)
gu_centroid_table
t(E)
gu_E_table <- cbind(
  gu_centroid_table,
  as.data.frame(t(E))
)
gu_P_table <- cbind(
  gu_centroid_table,
  as.data.frame(t(Y/E))
)

gu_lambda_table <- cbind(
  gu_centroid_table,
  as.data.frame(t(lambda_mat))
)
gu_p_table <- cbind(
  gu_centroid_table,
  as.data.frame(t(p_mat))
)

plot_spacetime_size <- function(df, title = "", size_max = 12, fix_size_range = TRUE) {
  # df: gu_name, lat, lon + (t=1..T columns)
  long <- df %>%
    pivot_longer(
      cols = -(c(gu_name, lat, lon)),
      names_to = "time",
      values_to = "value"
    ) %>%
    mutate(
      time = factor(time, levels = unique(time))  # 열 순서 유지
    )
  
  p <- ggplot(long, aes(x = lon, y = lat)) +
    geom_point(aes(size = value), alpha = 0.7) +
    coord_equal() +
    facet_wrap(~ time) +
    labs(title = title, x = "Longitude", y = "Latitude", size = "Value") +
    theme_minimal()
  
  # size 범위를 시점별로 흔들리지 않게 "전체 공통"으로 고정하고 싶으면
  if (fix_size_range) {
    rng <- range(long$value, na.rm = TRUE)
    p <- p + scale_size_continuous(limits = rng, range = c(1, size_max))
  } else {
    p <- p + scale_size_continuous(range = c(1, size_max))
  }
  
  return(p)
}
# 결과를 봤을 때, 일주일/구 별 구분은 딱히 서로 영향을 주고받지 않았을 수 있다.
plot_spacetime_size(gu_E_table,      title = "E by gu (size = E)")
plot_spacetime_size(gu_lambda_table, title = "lambda by gu (size = lambda)")
plot_spacetime_size(gu_P_table,      title = "Y by gu (size = Y)")
plot_spacetime_size(gu_p_table,      title = "p by gu (size = p)")

