rm(list = ls())
library(dplyr)
library(lubridate)
library(tidyr)

# data 불러오기



# 실행 전 작업 디렉토리를 저장소 루트로 설정하세요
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
# (2) 동 별 E/Y/A 추출: 전체년도 / 년 - 달 - 일별로 집계
################################################################################
# -----------------------------
# 1) exposure -> E (T x S)
# -----------------------------

head(exp_daily)
E_dong_list <- list()
exp_daily[exp_daily$ADM_NM %in% dong, ]

for(i in seq_along(gu_idx)){
  gu <- gu_idx[i]
  dong <- unique(index[index$ADM_GU == gu, 2])
  
  E_dong_list[[as.character(gu)]]<-exp_daily[exp_daily$ADM_NM %in% dong, ]%>%
    mutate(
      visit_month = floor_date(as.Date(visit_date), unit = "month"),
    ) %>%
    group_by(visit_month, ADM_NM) %>%
    summarise(
      total_dong_visit = sum(total_dong_visit, na.rm = TRUE),
      .groups = "drop"
    )
  
  E_dong_list[[as.character(gu)]]<- E_dong_list[[as.character(gu)]] %>%
    select(visit_month, ADM_NM, total_dong_visit) %>%
    pivot_wider(
      names_from  = ADM_NM,
      values_from = total_dong_visit,
      values_fill = 0
    ) %>%
    arrange(visit_month)
}

# -----------------------------
# 2) pay -> Y (T x S)
# -----------------------------
head(pay_daily)
Y_dong_list <- list()
Y_dong_cnt_list <- list()
Y_dong_amnt_list <- list()
for(i in seq_along(gu_idx)){
  gu <- gu_idx[i]
  dong <- unique(index[index$ADM_GU == gu, 2])
  
  Y_dong_list[[as.character(gu)]]<-pay_daily[pay_daily$ADM_NM %in% dong, ]%>%
    mutate(
      pay_month = floor_date(as.Date(pay_date), unit = "month"),
    ) %>%
    group_by(pay_month, ADM_NM) %>%
    summarise(
      total_amount = sum(total_amount, na.rm = TRUE),
      payment_count = sum(payment_count, na.rm = TRUE),
      .groups = "drop"
    )
  
  Y_dong_cnt_list[[as.character(gu)]]<-Y_dong_list[[as.character(gu)]] %>%
    select(pay_month, ADM_NM, payment_count) %>%
    pivot_wider(
      names_from  = ADM_NM,
      values_from = payment_count,
      values_fill = 0
    ) %>%
    arrange(pay_month)
  
  Y_dong_amnt_list[[as.character(gu)]]<-Y_dong_list[[as.character(gu)]] %>%
    select(pay_month, ADM_NM, total_amount) %>%
    pivot_wider(
      names_from  = ADM_NM,
      values_from = total_amount,
      values_fill = 0
    ) %>%
    arrange(pay_month)
}

# -----------------------------
# 제약 체크: 0 <= Y <= E
# -----------------------------
for (i in seq_along(E_dong_list)) {
  # tibble -> matrix (값만)
  
  E <- as.matrix(E_dong_list[[i]][,-1])
  Y <- as.matrix(Y_dong_cnt_list[[i]][,-1])
  
  print(dim(E))
  print(dim(Y))
  # 1) 공통 동만 남기고
  common <- intersect(colnames(E), colnames(Y))
  if (length(common) == 0) stop(sprintf("i=%d: No common columns between E and Y", i))
  
  # 2) 같은 순서로 정렬
  E <- E[, common, drop = FALSE]
  Y <- Y[, common, drop = FALSE]
  
  # (옵션) 행도 혹시 날짜/시간 라벨이 있으면 같은 방식으로 맞춰야 함
  # common_r <- intersect(rownames(E), rownames(Y))
  # E <- E[common_r, , drop=FALSE]; 
  # Y <- Y[common_r, , drop=FALSE]

  # 3) 제약 체크 & 클리핑
  if (any(Y < 0, na.rm = TRUE)) stop("Y has negative entries.")
  
  bad <- which(Y > E, arr.ind = TRUE)
  if (nrow(bad) > 0) {
    warning(sprintf(
      "i=%d: Found %d cells with Y > E. Example: t=%d, dong=%s (Y=%s, E=%s)",
      i, nrow(bad), bad[1,1], colnames(E)[bad[1,2]],
      Y[bad[1,1], bad[1,2]], E[bad[1,1], bad[1,2]]
    ))
    E <- pmax(E, Y)  # E를 올려서 Y<=E 보장
  }
  
  # 다시 저장
  E_dong_list[[i]][,-1] <- E[,colnames(E_dong_list[[i]][,-1])]
  Y_dong_cnt_list[[i]][,-1] <- Y[,colnames(Y_dong_cnt_list[[i]][,-1])]
}

# ---------------------------------------------------------
# 3) A bar = total / Y
# ---------------------------------------------------------
Abar_dong_list <- list()
Abar_dong_list <- Y_dong_amnt_list
for(i in seq_along(Y_dong_cnt_list)){
  
  Y<-as.matrix(Y_dong_cnt_list[[i]][,-1])
  A<-as.matrix(Y_dong_amnt_list[[i]][,-1])
  common <- colnames(Abar_dong_list[[i]][,-1])
  A_bar <- A[,common] / Y[,common]
  
  Abar_dong_list[[i]][,-1] <- A_bar[,common]
}

################################################################################
# (3) Stan 용 데이터 세팅
#     long index n=(t-1)*S+s
################################################################################

arr3_list <- list()
ppc_list <- list()
length(gu_idx)
for(k in 1:1){
  logit <- function(p) log(p/(1-p))
  
  S_idx<-sort(colnames(adj_dong_list[[k]]))
  T_idx<-rownames(E_dong_list[[k]])
  W<-adj_dong_list[[k]]
  E<-as.matrix(E_dong_list[[k]][,S_idx])
  Y<-as.matrix(Y_dong_cnt_list[[k]][,S_idx])
  A<-as.matrix(Abar_dong_list[[k]][,S_idx])
  # test
  Atot <- as.matrix(Y_dong_amnt_list[[k]][, S_idx])  # total_amount (T x S)
  
  print(sum(dim(E) != dim(A)) + sum(dim(E) != dim(Y)) + sum(dim(A) != dim(Y)))
  
  T <- dim(E)[1]
  S <- dim(E)[2]
  
  print(dim(W)[1] == S)
  
  idx_mat <- which(!is.na(A), arr.ind = TRUE)  # columns: row=t, col=s
  
  N_A <- nrow(idx_mat)
  
  idx_A <- integer(N_A)
  A_obs <- numeric(N_A)
  # log를 쓰려면 >0 필요. Y>0도 같이 걸어두는게 안전
  idx_mat <- which(is.finite(Atot) & Atot > 0 & Y > 0, arr.ind = TRUE)
  
  N_A <- nrow(idx_mat)
  idx_A <- integer(N_A)
  A_obs <- numeric(N_A)
  
  if (N_A > 0) {
    for (i in 1:N_A) {
      t_i <- idx_mat[i, 1]
      s_i <- idx_mat[i, 2]
      idx_A[i] <- (t_i - 1) * S + s_i
      A_obs[i] <- Atot[t_i, s_i]   # <= total_amount를 넣는다
    }
  }
  
  
  
  # Y_obs_A <- integer(N_A)
  
  # if (N_A > 0) {
  #   for (i in 1:N_A) {
  #     t_i <- idx_mat[i, 1]
  #     s_i <- idx_mat[i, 2]
  #     idx_A[i] <- (t_i - 1) * S + s_i
  #     A_obs[i] <- A[t_i, s_i]
  #     Y_obs_A[i] <- Y[t_i, s_i]
  #   }
  # }
  # 
  # moran's basis 구하기: 
  ## 1. gu: m=10
  ## 2. dong: m=80
  ## 으로 세팅할 것
  library(Matrix)
  library(RSpectra)
  
  S <- nrow(W)
  isSymmetric(W)
  
  W_adj <- W
  m <- S-4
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
  a_tauA <- 1.0;  b_tauA <- 0.5
  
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
  a0A <- 1.5; b0A <- 0.5
  print("dimension_check")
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
    # log 변환 - test 
    Abar_obs = A_obs,
    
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
  
  # 과소추정 방지
  # stan_data$Y_for_A <- Y_obs_A
  # stan_data$Y_for_A <- as.integer(pmax(1, Y_obs_A))

  stopifnot(all(is.finite(stan_data$Abar_obs)))
  stopifnot(all(stan_data$Abar_obs > 0))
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
  
  fit <- mod$sample(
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
  
  
  
  # 결과 확인
  library(cmdstanr)
  library(posterior)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
  
  # =========================================================
  # 3-layer 복원: (draw, T, S) arrays
  # 1) lambda: NB2 mean (Exposure)      lambda = exp(eta_lin_E)
  # 2) p     : Binomial prob (Conversion) p = inv_logit(eta_lin_C)
  # 3) muA   : LogNormal mean-parameter (Amount, log-scale) mu_lin_A
  # =========================================================
  
  library(posterior)
  
  # draws of a Stan vector[T*S] -> array[draw, T, S]
  # NOTE: Stan long index n=(t-1)*S+s (row-major)로 모델이 맞춰져 있으므로
  #       각 draw의 길이 T*S 벡터를 matrix(..., byrow=TRUE)로 (T,S) 복원.
  draws_vec_to_T_S <- function(draws_vec, T, S) {
    dm <- posterior::as_draws_matrix(draws_vec)   # (draw × (T*S))
    mat <- as.matrix(dm)
    n_draw <- nrow(mat)
    stopifnot(ncol(mat) == T * S)
    
    arr <- array(NA_real_, dim = c(n_draw, T, S))
    for (d in seq_len(n_draw)) {
      arr[d, , ] <- matrix(mat[d, ], nrow = T, ncol = S, byrow = TRUE)
    }
    arr
  }
  
  
  # ---- main: fit에서 3개만 뽑아 (draw,T,S)로 반환 ----
  recover_3layer_arrays <- function(fit, T, S) {
    out <- list(
      lambda = draws_vec_to_T_S(fit$draws("lambda"),    T, S),  # layer 1
      p      = draws_vec_to_T_S(fit$draws("p"),         T, S),  # layer 2
      muA    = draws_vec_to_T_S(fit$draws("mu_lin_A"),  T, S)   # layer 3 (log-scale)
    )
    out
  }
  
  add_dimnames_draw_T_S <- function(a, time_idx, space_idx, draw_prefix = "draw") {
    stopifnot(length(dim(a)) == 3)
    stopifnot(dim(a)[2] == length(time_idx))
    stopifnot(dim(a)[3] == length(space_idx))
    
    dimnames(a) <- list(
      draw  = sprintf("%s_%d", draw_prefix, seq_len(dim(a)[1])),
      time  = as.character(time_idx),
      space = as.character(space_idx)
    )
    a
  }
  
  library(posterior)
  library(posterior)
  
  draws_vec_to_T_S <- function(draws_vec, T, S, time_idx = NULL, space_idx = NULL) {
    dm <- posterior::as_draws_matrix(draws_vec)   # (draw × (T*S))
    mat <- as.matrix(dm)
    n_draw <- nrow(mat)
    stopifnot(ncol(mat) == T * S)
    
    arr <- array(NA_real_, dim = c(n_draw, T, S))
    for (d in seq_len(n_draw)) {
      arr[d, , ] <- matrix(mat[d, ], nrow = T, ncol = S, byrow = TRUE)
    }
    
    # dimnames 부착 (선택)
    if (!is.null(time_idx) && !is.null(space_idx)) {
      arr <- add_dimnames_draw_T_S(arr, time_idx, space_idx)
    }
    arr
  }
  
  recover_3layer_arrays <- function(fit, T, S, time_idx = NULL, space_idx = NULL) {
    list(
      lambda = draws_vec_to_T_S(fit$draws("lambda"),   T, S, time_idx, space_idx),
      p      = draws_vec_to_T_S(fit$draws("p"),        T, S, time_idx, space_idx),
      muA    = draws_vec_to_T_S(fit$draws("mu_lin_A"), T, S, time_idx, space_idx)
    )
  }
  
  #사용 예시:
  time_idx  <- as.character(E_dong_list[[k]]$visit_month)  # length T
  space_idx <- sort(colnames(adj_dong_list[[k]]))
  
  arr3 <- recover_3layer_arrays(fit, T, S, time_idx = time_idx, space_idx = space_idx)
  dim(arr3$lambda)  # (n_draw, T, S)
  dim(arr3$p)
  dim(arr3$muA)
  
  # (draw, T, S) array -> (T, S) summary matrices
  summarise_draw_T_S <- function(arr, probs = c(0.025, 0.975), na.rm = TRUE) {
    stopifnot(length(dim(arr)) == 3)
    stopifnot(dim(arr)[1] >= 1)
    
    mean_ts <- apply(arr, c(2, 3), mean, na.rm = na.rm)
    q_ts    <- apply(arr, c(2, 3), quantile, probs = probs, na.rm = na.rm)
    
    # q_ts dim: (length(probs), T, S)
    list(
      mean = mean_ts,
      q_lo = q_ts[1, , ],
      q_hi = q_ts[2, , ]
    )
  }
  
  # add summaries into arr3
  sum_lambda <- summarise_draw_T_S(arr3$lambda)
  sum_p      <- summarise_draw_T_S(arr3$p)
  sum_muA    <- summarise_draw_T_S(arr3$muA)
  
  arr3$lambda_mean <- sum_lambda$mean
  arr3$lambda_q025 <- sum_lambda$q_lo
  arr3$lambda_q975 <- sum_lambda$q_hi
  
  arr3$p_mean <- sum_p$mean
  arr3$p_q025 <- sum_p$q_lo
  arr3$p_q975 <- sum_p$q_hi
  
  arr3$muA_mean <- sum_muA$mean
  arr3$muA_q025 <- sum_muA$q_lo
  arr3$muA_q975 <- sum_muA$q_hi
  
  # optional: 한 곳에 묶고 싶으면
  arr3$summary <- list(
    lambda = sum_lambda,
    p      = sum_p,
    muA    = sum_muA
  )
  i
  # now store by gu name
  gu_name <- gu_idx[k]
  arr3_list[[gu_name]] <- arr3
  
  ## ppc 요약하는 부분
  tau0A_draws <- as.numeric(posterior::as_draws_matrix(fit$draws("tau0A"))[,1])
  kappaE_vec <- as.numeric(posterior::as_draws_matrix(fit$draws("kappa_E"))[,1])
  sigmaA_vec  <- 1 / sqrt(tau0A_draws)
  
  rownames(E) <- time_idx
  rownames(Y) <- time_idx
  rownames(A) <- time_idx
  ppcY <- ppc_Y_all(E = E, Y = Y, p_arr = arr3_list[[k]]$p, seed = 2026)
  ppcA <- ppc_Abar_all(Abar = A, muA_arr = arr3_list[[k]]$muA, sigmaA_vec = sigmaA_vec, seed = 2026)
  kappaE_vec <- as.numeric(posterior::as_draws_matrix(fit$draws("kappa_E"))[,1])
  ppcE <- ppc_E_all(E = E, lambda_arr = arr3_list[[k]]$lambda, kappaE_vec = kappaE_vec, seed = 2026)
  
  # 3) 요약 수치(전체)
  ppc_list[[as.character(gu_name)]] <- data.frame(
    gu         = as.character(gu_name),
    ppcE_cover = as.numeric(ppcE$summary$cover),
    ppcE_mae = as.numeric(ppcE$summary$mae),
    ppcE_rmse = as.numeric(ppcE$summary$rmse),
    ppcY_cover = as.numeric(ppcY$summary$cover),
    ppcY_mae = as.numeric(ppcY$summary$mae),
    ppcY_rmse = as.numeric(ppcY$summary$rmse),
    ppcA_cover = as.numeric(ppcA$summary$cover),
    ppcA_mae = as.numeric(ppcA$summary$mae),
    ppcA_rmse = as.numeric(ppcA$summary$rmse),
    stringsAsFactors = FALSE
  )
}


ppc_cover_df <- dplyr::bind_rows(ppc_list)
ppc_cover_df <- ppc_cover_df %>%
  dplyr::arrange(gu)
ppc_cover_df$ppcY_rmse
write.csv(ppc_cover_df, file = "ppc_result.csv")


for(i in 1:length(arr3_list)){
  arr3_list[[i]]$muA_amount <- exp(arr3_list[[i]]$muA_mean)*Y_dong_cnt_list[[i]][,-1]
  rownames(arr3_list[[i]]$muA_amount) <- time_idx
}

for(i in 1:length(arr3_list)){
  arr3_list[[i]]$muA_amount_q975 <- exp(arr3_list[[i]]$muA_q975)*Y_dong_cnt_list[[i]][,-1]
  rownames(arr3_list[[i]]$muA_amount_q975) <- time_idx
}

for(i in 1:length(arr3_list)){
  arr3_list[[i]]$muA_amount_q025 <- exp(arr3_list[[i]]$muA_q025)*Y_dong_cnt_list[[i]][,-1]
  rownames(arr3_list[[i]]$muA_amount_q025) <- time_idx
}


arr3_list[[i]]$muA_amount
arr3_list[[i]]$lambda
arr3_list[[i]]$p
arr3_list[[i]]$muA


# load("dong_result.rData")

# output 제공용
# =========================================================
# 0) (T,S) matrix/data.frame -> long df (no list columns)
#    output: gu / dong / month / low / high / mean / parameter
# =========================================================
ts_mat_to_long <- function(mean_ts, low_ts, high_ts,
                           gu_name, param_name,
                           month_idx = NULL, dong_names = NULL) {
  
  # data.frame 들어와도 안전하게 matrix로
  mean_ts <- as.matrix(mean_ts)
  low_ts  <- as.matrix(low_ts)
  high_ts <- as.matrix(high_ts)
  
  stopifnot(all(dim(mean_ts) == dim(low_ts)),
            all(dim(mean_ts) == dim(high_ts)))
  
  # month / dong 이름 세팅
  if (is.null(month_idx)) {
    month_idx <- rownames(mean_ts)
    if (is.null(month_idx)) month_idx <- seq_len(nrow(mean_ts))
  }
  if (is.null(dong_names)) {
    dong_names <- colnames(mean_ts)
    if (is.null(dong_names)) dong_names <- seq_len(ncol(mean_ts))
  }
  
  month_idx  <- as.character(month_idx)
  dong_names <- as.character(dong_names)
  
  # c(mat)는 column-major -> expand.grid도 dong 먼저, month 나중
  idx <- expand.grid(
    dong  = dong_names,
    month = month_idx,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  out <- data.frame(
    gu        = as.character(gu_name),
    dong      = idx$dong,
    month     = idx$month,
    low       = as.numeric(c(low_ts)),
    high      = as.numeric(c(high_ts)),
    mean      = as.numeric(c(mean_ts)),
    parameter = as.character(param_name),
    stringsAsFactors = FALSE
  )
  
  out
}

# =========================================================
# 1) arr3_list -> final_df
#    (이미 arr3_list에 *_mean, *_q025, *_q975, muA_amount_* 존재한다고 가정)
# =========================================================
make_final_df_from_arr3_list <- function(arr3_list) {
  
  final_list <- list()
  idx <- 1L
  
  for (gu in names(arr3_list)) {
    x <- arr3_list[[gu]]
    
    # 월/동 이름: lambda_mean 기준(모든 파라미터가 같은 T,S여야 정상)
    month_idx  <- rownames(x$lambda_mean)
    dong_names <- colnames(x$lambda_mean)
    
    # 1) lambda
    final_list[[idx]] <- ts_mat_to_long(
      mean_ts = x$lambda_mean,
      low_ts  = x$lambda_q025,
      high_ts = x$lambda_q975,
      gu_name = gu,
      param_name = "lambda",
      month_idx = month_idx,
      dong_names = dong_names
    ); idx <- idx + 1L
    
    # 2) p
    final_list[[idx]] <- ts_mat_to_long(
      mean_ts = x$p_mean,
      low_ts  = x$p_q025,
      high_ts = x$p_q975,
      gu_name = gu,
      param_name = "p",
      month_idx = month_idx,
      dong_names = dong_names
    ); idx <- idx + 1L
    
    # 3) muA
    final_list[[idx]] <- ts_mat_to_long(
      mean_ts = x$muA_mean,
      low_ts  = x$muA_q025,
      high_ts = x$muA_q975,
      gu_name = gu,
      param_name = "muA",
      month_idx = month_idx,
      dong_names = dong_names
    ); idx <- idx + 1L
    
    # 4) muA_amount (얘는 data.frame으로 저장되어 있을 가능성이 큼)
    #    month/dong 정합성 위해 row/col name이 lambda_mean과 동일한지 체크 권장
    final_list[[idx]] <- ts_mat_to_long(
      mean_ts = x$muA_amount,
      low_ts  = x$muA_amount_q025,
      high_ts = x$muA_amount_q975,
      gu_name = gu,
      param_name = "muA_amount",
      month_idx = rownames(as.matrix(x$muA_amount)),   # 혹시 별도로 존재하면 그걸 사용
      dong_names = colnames(as.matrix(x$muA_amount))
    ); idx <- idx + 1L
  }
  
  final_df <- do.call(rbind, final_list)
  rownames(final_df) <- NULL
  
  # 타입 sanity check (list column 방지)
  stopifnot(!any(sapply(final_df, is.list)))
  stopifnot(is.numeric(final_df$low),
            is.numeric(final_df$high),
            is.numeric(final_df$mean))
  
  final_df
}

# =========================================================
# 2) 실행 + 저장
# =========================================================
# load("dong_result.rData")   # arr3_list가 여기 들어있다고 가정

final_df <- make_final_df_from_arr3_list(arr3_list)

print(sapply(final_df, class))
# gu/dong/month/parameter: character
# low/high/mean: numeric
dim(final_df)
write.csv(final_df, "final_result.csv", row.names = FALSE)


###############################################################################
# 결과 복원 여부 확인
###############################################################################
k <- 1
S_idx<-sort(colnames(adj_dong_list[[k]]))
T_idx<-rownames(E_dong_list[[k]])
W<-adj_dong_list[[k]]
E<-as.matrix(E_dong_list[[k]][,S_idx])
Y<-as.matrix(Y_dong_cnt_list[[k]][,S_idx])
A<-as.matrix(Abar_dong_list[[k]][,S_idx])



# layer 1
lambda_hat <- apply(arr3_list[[k]]$lambda, c(2,3), mean)  # (T,S)

E_mat <- E   # 학습에 사용한 E (T,S)

# 산점도
plot(c(E_mat), c(lambda_hat),
     xlab = "Observed E",
     ylab = "Posterior mean lambda",
     main = "Exposure: E vs lambda_hat")
abline(0,1,col="red")


# # 매달 공간 패턴 비교
# par(mfrow = c(3,3))
# for(i in 1:T){
#   t0 <- i
#   plot(E_mat[t0,], lambda_hat[t0,],
#        xlab="Observed E", ylab="lambda_hat",
#        main=paste("Spatial pattern at t =", t0))
#   abline(0,1,col="red")
#   
# }

# layer 2 
p_hat <- apply(arr3_list[[k]]$p, c(2,3), mean)  # (T,S)

empirical_p <- Y / pmax(E,1)

par(mfrow = c(1,1))
plot(c(empirical_p), c(p_hat),
     xlab = "Empirical Y/E",
     ylab = "Posterior mean p",
     main = "Conversion: empirical vs p_hat")
abline(0,1,col="red")


# layer 3
muA_hat <- apply(arr3_list[[k]]$muA, c(2,3), mean)  # log-scale
logA_obs <- log(pmax(A, 1e-6))

plot(c(logA_obs), c(muA_hat),
     xlab="Observed log(Abar)",
     ylab="Posterior mean muA",
     main="Amount: log(Abar) vs muA_hat")
abline(0,1,col="red")

# layer 3-총액
logAbar_obs <- log(Atot[ok]) - log(Ymat[ok])
plot(logAbar_obs, muA_hat[ok],
     xlab="Observed log(Abar) = log(Atot) - log(Y)",
     ylab="Posterior mean muA_hat",
     main="Abar check")
abline(0,1,col="red")



# 분산 확인
library(posterior)

# scalar draws -> array[draw, T, S]로 broadcast
scalar_draws_to_T_S <- function(draws_scalar, T, S) {
  dm <- posterior::as_draws_matrix(draws_scalar)  # draw x 1 (또는 draw x k)
  if (ncol(dm) != 1) stop("draws_scalar must be a scalar parameter.")
  v <- as.numeric(dm[, 1])
  n_draw <- length(v)
  array(rep(v, each = T*S), dim = c(n_draw, T, S))
}



###############################################################################
# heatmap 
###############################################################################
library(dplyr)
library(tidyr)
library(ggplot2)

# ---------------------------
# PPC for Y: Binomial(E, p)
# ---------------------------
ppc_Y_all <- function(E, Y, p_arr, prob_ci = c(.05, .95), seed = 1) {
  
  set.seed(seed)
  stopifnot(length(dim(p_arr)) == 3)
  n_draw <- dim(p_arr)[1]
  T <- dim(p_arr)[2]
  S <- dim(p_arr)[3]
  stopifnot(all(dim(E) == c(T,S)), all(dim(Y) == c(T,S)))
  
  # replicate Y for each draw
  Y_rep <- array(NA_integer_, dim = c(n_draw, T, S))
  for (d in seq_len(n_draw)) {
    Y_rep[d,,] <- matrix(
      rbinom(T*S, size = as.integer(E), prob = as.numeric(p_arr[d,,])),
      nrow = T, ncol = S, byrow = FALSE
    )
  }
  
  # posterior predictive summaries per cell
  Y_mean <- apply(Y_rep, c(2,3), mean)
  Y_lo   <- apply(Y_rep, c(2,3), quantile, probs = prob_ci[1])
  Y_hi   <- apply(Y_rep, c(2,3), quantile, probs = prob_ci[2])
  
  resid  <- Y - Y_mean
  
  # overall summary (only where finite)
  ok <- is.finite(Y) & is.finite(Y_mean)
  rmse <- sqrt(mean((Y[ok] - Y_mean[ok])^2))
  mae  <- mean(abs(Y[ok] - Y_mean[ok]))
  cover <- mean(Y[ok] >= Y_lo[ok] & Y[ok] <= Y_hi[ok])
  
  # time-wise summaries
  time_tbl <- data.frame(
    t = rownames(Y),
    rmse = apply((Y - Y_mean)^2, 1, function(v) sqrt(mean(v[is.finite(v)]))),
    mae  = apply(abs(Y - Y_mean), 1, function(v) mean(v[is.finite(v)])),
    cover = sapply(seq_len(T), function(tt){
      ok_t <- is.finite(Y[tt,]) & is.finite(Y_mean[tt,])
      mean(Y[tt, ok_t] >= Y_lo[tt, ok_t] & Y[tt, ok_t] <= Y_hi[tt, ok_t])
    })
  )
  
  # space-wise summaries
  space_tbl <- data.frame(
    s = colnames(Y),
    rmse = apply((Y - Y_mean)^2, 2, function(v) sqrt(mean(v[is.finite(v)]))),
    mae  = apply(abs(Y - Y_mean), 2, function(v) mean(v[is.finite(v)])),
    cover = sapply(seq_len(S), function(ss){
      ok_s <- is.finite(Y[,ss]) & is.finite(Y_mean[,ss])
      mean(Y[ok_s, ss] >= Y_lo[ok_s, ss] & Y[ok_s, ss] <= Y_hi[ok_s, ss])
    })
  )
  
  list(
    pred_mean = Y_mean, pred_lo = Y_lo, pred_hi = Y_hi,
    resid = resid,
    summary = list(rmse = rmse, mae = mae, cover = cover),
    by_time = time_tbl,
    by_space = space_tbl
  )
}

# ---------------------------
# PPC for Abar: LogNormal(muA, sigmaA)
#   muA_arr: (draw,T,S) = mu_lin_A draws (log-scale)
#   sigmaA_vec: length draw (sdlog)
# ---------------------------
ppc_Abar_all <- function(Abar, muA_arr, sigmaA_vec, prob_ci = c(.05,.95), seed = 1) {
  set.seed(seed)
  stopifnot(length(dim(muA_arr)) == 3)
  n_draw <- dim(muA_arr)[1]
  T <- dim(muA_arr)[2]
  S <- dim(muA_arr)[3]
  stopifnot(all(dim(Abar) == c(T,S)))
  stopifnot(length(sigmaA_vec) == n_draw)
  
  # replicate Abar for each draw (all cells)
  A_rep <- array(NA_real_, dim = c(n_draw, T, S))
  for (d in seq_len(n_draw)) {
    A_rep[d,,] <- matrix(
      rlnorm(T*S, meanlog = as.numeric(muA_arr[d,,]), sdlog = sigmaA_vec[d]),
      nrow = T, ncol = S, byrow = FALSE
    )
  }
  
  A_mean <- apply(A_rep, c(2,3), mean)
  A_lo   <- apply(A_rep, c(2,3), quantile, probs = prob_ci[1])
  A_hi   <- apply(A_rep, c(2,3), quantile, probs = prob_ci[2])
  
  resid <- Abar - A_mean
  
  # summaries only where observed (Abar can have NA)
  ok <- is.finite(Abar) & is.finite(A_mean)
  rmse <- sqrt(mean((Abar[ok] - A_mean[ok])^2))
  mae  <- mean(abs(Abar[ok] - A_mean[ok]))
  cover <- mean(Abar[ok] >= A_lo[ok] & Abar[ok] <= A_hi[ok])
  
  time_tbl <- data.frame(
    t = rownames(Abar),
    rmse = sapply(seq_len(T), function(tt){
      ok_t <- is.finite(Abar[tt,]) & is.finite(A_mean[tt,])
      sqrt(mean((Abar[tt, ok_t] - A_mean[tt, ok_t])^2))
    }),
    mae = sapply(seq_len(T), function(tt){
      ok_t <- is.finite(Abar[tt,]) & is.finite(A_mean[tt,])
      mean(abs(Abar[tt, ok_t] - A_mean[tt, ok_t]))
    }),
    cover = sapply(seq_len(T), function(tt){
      ok_t <- is.finite(Abar[tt,]) & is.finite(A_mean[tt,])
      mean(Abar[tt, ok_t] >= A_lo[tt, ok_t] & Abar[tt, ok_t] <= A_hi[tt, ok_t])
    })
  )
  
  space_tbl <- data.frame(
    s = colnames(Abar),
    rmse = sapply(seq_len(S), function(ss){
      ok_s <- is.finite(Abar[,ss]) & is.finite(A_mean[,ss])
      sqrt(mean((Abar[ok_s, ss] - A_mean[ok_s, ss])^2))
    }),
    mae = sapply(seq_len(S), function(ss){
      ok_s <- is.finite(Abar[,ss]) & is.finite(A_mean[,ss])
      mean(abs(Abar[ok_s, ss] - A_mean[ok_s, ss]))
    }),
    cover = sapply(seq_len(S), function(ss){
      ok_s <- is.finite(Abar[,ss]) & is.finite(A_mean[,ss])
      mean(Abar[ok_s, ss] >= A_lo[ok_s, ss] & Abar[ok_s, ss] <= A_hi[ok_s, ss])
    })
  )
  
  list(
    pred_mean = A_mean, pred_lo = A_lo, pred_hi = A_hi,
    resid = resid,
    summary = list(rmse = rmse, mae = mae, cover = cover),
    by_time = time_tbl,
    by_space = space_tbl
  )
}

# ---------------------------
# PPC for E: NegBin2(mu=lambda, size=kappa_E)
#   E: (T,S)
#   lambda_arr: (draw,T,S)
#   kappaE_vec: length draw  (each draw's kappa_E)
# ---------------------------
ppc_E_all <- function(E, lambda_arr, kappaE_vec, prob_ci = c(.05, .95), seed = 1) {
  set.seed(seed)
  stopifnot(length(dim(lambda_arr)) == 3)
  n_draw <- dim(lambda_arr)[1]
  T <- dim(lambda_arr)[2]
  S <- dim(lambda_arr)[3]
  stopifnot(all(dim(E) == c(T,S)))
  stopifnot(length(kappaE_vec) == n_draw)
  
  E_rep <- array(NA_integer_, dim = c(n_draw, T, S))
  for (d in seq_len(n_draw)) {
    mu_d <- as.numeric(lambda_arr[d,,])
    k_d  <- kappaE_vec[d]
    E_rep[d,,] <- matrix(
      rnbinom(T*S, size = k_d, mu = mu_d),
      nrow = T, ncol = S, byrow = FALSE
    )
  }
  
  E_mean <- apply(E_rep, c(2,3), mean)
  E_lo   <- apply(E_rep, c(2,3), quantile, probs = prob_ci[1])
  E_hi   <- apply(E_rep, c(2,3), quantile, probs = prob_ci[2])
  
  resid <- E - E_mean
  
  ok <- is.finite(E) & is.finite(E_mean)
  rmse  <- sqrt(mean((E[ok] - E_mean[ok])^2))
  mae   <- mean(abs(E[ok] - E_mean[ok]))
  cover <- mean(E[ok] >= E_lo[ok] & E[ok] <= E_hi[ok])
  
  time_tbl <- data.frame(
    t = rownames(E),
    rmse = apply((E - E_mean)^2, 1, function(v) sqrt(mean(v[is.finite(v)]))),
    mae  = apply(abs(E - E_mean), 1, function(v) mean(v[is.finite(v)])),
    cover = sapply(seq_len(T), function(tt){
      ok_t <- is.finite(E[tt,]) & is.finite(E_mean[tt,])
      mean(E[tt, ok_t] >= E_lo[tt, ok_t] & E[tt, ok_t] <= E_hi[tt, ok_t])
    })
  )
  
  space_tbl <- data.frame(
    s = colnames(E),
    rmse = apply((E - E_mean)^2, 2, function(v) sqrt(mean(v[is.finite(v)]))),
    mae  = apply(abs(E - E_mean), 2, function(v) mean(v[is.finite(v)])),
    cover = sapply(seq_len(S), function(ss){
      ok_s <- is.finite(E[,ss]) & is.finite(E_mean[,ss])
      mean(E[ok_s, ss] >= E_lo[ok_s, ss] & E[ok_s, ss] <= E_hi[ok_s, ss])
    })
  )
  
  list(
    pred_mean = E_mean, pred_lo = E_lo, pred_hi = E_hi,
    resid = resid,
    summary = list(rmse = rmse, mae = mae, cover = cover),
    by_time = time_tbl,
    by_space = space_tbl
  )
}


# =========================================================
# 실행: (너의 객체 기준)
# E, Y, A : (T,S) matrix
# arr3$p  : (draw,T,S)
# arr3$muA: (draw,T,S)  (log-scale mu)
# tau0A draws -> sigmaA per draw
# =========================================================

# 1) sigmaA per draw
tau0A_draws <- as.numeric(posterior::as_draws_matrix(fit$draws("tau0A"))[,1])
sigmaA_vec  <- 1 / sqrt(tau0A_draws)

# 2) PPC 계산
rownames(E) <- time_idx
rownames(Y) <- time_idx
rownames(A) <- time_idx
ppcY <- ppc_Y_all(E = E, Y = Y, p_arr = arr3_list[[k]]$p, seed = 2026)
ppcA <- ppc_Abar_all(Abar = A, muA_arr = arr3_list[[k]]$muA, sigmaA_vec = sigmaA_vec, seed = 2026)
kappaE_vec <- as.numeric(posterior::as_draws_matrix(fit$draws("kappa_E"))[,1])
ppcE <- ppc_E_all(E = E, lambda_arr = arr3_list[[k]]$lambda, kappaE_vec = kappaE_vec, seed = 2026)

# 3) 요약 수치(전체)
ppcE$summary
ppcY$summary
ppcA$summary

# (선택) 시점별/장소별 요약 테이블도 확인
ppcY$by_time
ppcY$by_space
ppcA$by_time
ppcA$by_space

# =========================================================
# Heatmaps: true / pred / residual (Y, A 각각)
# =========================================================
# ---------------------------
# Heatmap helper (NA 허용)
# ---------------------------
plot_heatmap_TS <- function(mat, title = "", xlab = "space(s)", ylab = "time(t)") {
  df <- as.data.frame(mat)
  df$t <- rownames(df)
  df_long <- pivot_longer(df, -t, names_to = "s", values_to = "value")
  
  ggplot(df_long, aes(x = s, y = t, fill = value)) +
    geom_tile() +
    labs(title = title, x = xlab, y = ylab) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
}

# --- Y ---
plot_heatmap_TS(Y,               "Y true (observed counts)")
plot_heatmap_TS(ppcY$pred_mean,  "Y posterior predictive mean")
plot_heatmap_TS(ppcY$resid,      "Y residual (true - pred_mean)")

# --- Abar ---
plot_heatmap_TS(A,               "Abar true (observed)")
plot_heatmap_TS(ppcA$pred_mean,  "Abar posterior predictive mean")
plot_heatmap_TS(ppcA$resid,      "Abar residual (true - pred_mean)")

dim(A)
dim(ppcA$pred_mean)
