getwd()

# ------------------------------------------------------------
# Amount layer only: cmdstanr run script
# ------------------------------------------------------------
library(cmdstanr)
library(posterior)

# (1) amount layer stan 파일 경로
stan_file_A <- "02_modeling/stan/amount_layer_only.stan"   # 작업 폴더에 두거나,
# stan_file_A <- "/your/path/amount_layer_only.stan"
# (또는 내가 만들어둔 파일: sandbox:/mnt/data/amount_layer_only.stan 를 내려받아 같은 폴더에 두기)


cmdstan_path()
rebuild_cmdstan()
# mod_A <- cmdstan_model(stan_file_A)
mod_A <- cmdstan_model(stan_file_A, force_recompile = TRUE)


# (2) 기존 3-layer stan_data에서 amount만 떼어내기
# stan_data 안에 최소한 아래가 있어야 함:
# T, S, m, Y, M, L_QM, pA, W, N_A, idx_A, Abar_obs,
# a_tauA, b_tauA, sigma_phiA, mu_betaA, L_Sigma_betaA, a0A, b0A




logit <- function(p) log(p/(1-p))
# 반복문 시작
r2_list <- list()
pred_total_mean_by_gu <- list()
true_total_by_gu <- list()
total_ci_df_list <- list()

for(k in 1:length(adj_dong_list)){
  gu_name <- names(adj_dong_list)[k]  # <- 구 이름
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
  
  S <- nrow(W)
  isSymmetric(W)
  
  W_adj <- W
  m <- S-1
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
  
  Abar_obs <- A_obs
  
  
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
  
  
  
  build_stan_data_amount <- function(stan_data) {
    list(
      T = stan_data$T,
      S = stan_data$S,
      m = stan_data$m,
      
      Y = stan_data$Y,
      
      M = stan_data$M,
      L_QM = stan_data$L_QM,
      
      pA = stan_data$pA,
      W  = stan_data$W,
      
      N_A     = stan_data$N_A,
      idx_A   = stan_data$idx_A,
      Abar_obs = stan_data$Abar_obs,
      
      a_tauA = stan_data$a_tauA,
      b_tauA = stan_data$b_tauA,
      sigma_phiA = stan_data$sigma_phiA,
      
      mu_betaA = stan_data$mu_betaA,
      L_Sigma_betaA = stan_data$L_Sigma_betaA,
      
      a0A = stan_data$a0A,
      b0A = stan_data$b0A
    )
  }
  
  stan_data_A <- build_stan_data_amount(stan_data)
  
  # (3) 데이터 기반 초기값 (안정적으로 시작하려고)
  # - log(Abar) - log(Y) 의 중심/분산을 이용해
  #   intercept(beta)나 sigma 초기값을 꽤 그럴듯하게 세팅
  make_inits_amount <- function(chain_id = 1) {
    N <- stan_data_A$T * stan_data_A$S
    
    if (stan_data_A$N_A > 0) {
      y_i <- sapply(stan_data_A$idx_A, function(n) {
        S <- stan_data_A$S
        t <- (n - 1) %/% S + 1
        s <- (n - 1) %%  S + 1
        max(1L, stan_data_A$Y[t, s])
      })
      resid <- log(stan_data_A$Abar_obs) - log(y_i)
      mu0 <- mean(resid)
      sd0 <- sd(resid)
      if (!is.finite(sd0) || sd0 <= 0) sd0 <- 1
    } else {
      mu0 <- 0
      sd0 <- 1
    }
    
    pA <- stan_data_A$pA
    beta0 <- rep(0, pA)
    if (pA >= 1 && all(abs(stan_data_A$W[,1] - 1) < 1e-12)) {
      beta0[1] <- mu0
    }
    
    list(
      vA_raw = rep(0, N),
      tau_vA = 1,
      
      nu_A = 10,
      beta_A = beta0,
      
      tau_A = 1,
      phi_A = 0.5,
      
      tau0A = 1 / (sd0^2),
      
      zA = matrix(
        rnorm(stan_data_A$T * stan_data_A$m, 0, 0.1),
        nrow = stan_data_A$T,
        ncol = stan_data_A$m
      )
    )
  }
  
  # (4) sampling
  fit_A <- mod_A$sample(
    data = stan_data_A,
    chains = 1,
    parallel_chains = 1,
    iter_warmup = 1000,
    iter_sampling = 1000,
    init = make_inits_amount,
    adapt_delta = 0.95,
    max_treedepth = 12,
    seed = 20260115
  )
  
  print(fit_A$summary(c("beta_A", "tau_A", "phi_A", "tau0A", "nu_A", "tau_vA")))
  
  
  # 결과 확인
  idx_to_ts <- function(idx, S) {
    t <- (idx - 1) %/% S + 1
    s <- (idx - 1) %%  S + 1
    cbind(t = t, s = s)
  }
  
  ts_to_idx <- function(t, s, S) {
    (t - 1) * S + s
  }
  library(posterior)
  
  recover_muA_draws <- function(fit_A, stan_data_A, thin_draws = NULL) {
    T <- stan_data_A$T
    S <- stan_data_A$S
    m <- stan_data_A$m
    W_long <- stan_data_A$W   # (T*S) x pA
    M <- stan_data_A$M        # S x m
    
    # --- draws 추출 ---
    d_beta <- posterior::as_draws_matrix(fit_A$draws("beta_A"))
    d_zA   <- posterior::as_draws_matrix(fit_A$draws("zA"))
    d_vraw <- posterior::as_draws_matrix(fit_A$draws("vA_raw"))
    d_tauv <- posterior::as_draws_matrix(fit_A$draws("tau_vA"))
    
    # 필요하면 draw 수 줄이기(속도)
    if (!is.null(thin_draws) && nrow(d_beta) > thin_draws) {
      keep <- round(seq(1, nrow(d_beta), length.out = thin_draws))
      d_beta <- d_beta[keep, , drop = FALSE]
      d_zA   <- d_zA[keep, , drop = FALSE]
      d_vraw <- d_vraw[keep, , drop = FALSE]
      d_tauv <- d_tauv[keep, , drop = FALSE]
    }
    
    n_draw <- nrow(d_beta)
    pA <- ncol(d_beta)
    stopifnot(ncol(W_long) == pA)
    stopifnot(ncol(d_vraw) == T * S)
    
    # --- 1) Xβ part: draw x (T*S) ---
    # beta_draw (draw x p)  %*%  t(W_long) (p x TS)  -> draw x TS
    XB <- d_beta %*% t(W_long)
    
    # --- 2) u_A part from zA: u[t,] = M %*% zA[t,]  (row-major stacking) ---
    # d_zA columns are zA[1,1], zA[1,2], ... , zA[1,m], zA[2,1], ... (Stan ordering)
    # We'll reshape to (draw, T, m) by row-major in (t,m) blocks.
    zA_arr <- array(NA_real_, dim = c(n_draw, T, m))
    for (d in 1:n_draw) {
      zA_arr[d,,] <- matrix(d_zA[d,], nrow = T, ncol = m, byrow = TRUE)
    }
    
    U <- matrix(NA_real_, nrow = n_draw, ncol = T*S) # draw x TS
    for (d in 1:n_draw) {
      # build u_ts stacked row-major: t loop then s
      u_vec <- numeric(T*S)
      pos <- 1
      for (t in 1:T) {
        u_t <- as.numeric(M %*% zA_arr[d, t, ])  # length S
        u_vec[pos:(pos+S-1)] <- u_t
        pos <- pos + S
      }
      U[d,] <- u_vec
    }
    
    # --- 3) v_A part: v = vA_raw / sqrt(tau_vA) ---
    # tau_vA is scalar per draw
    v_sd <- 1 / sqrt(as.numeric(d_tauv[,1]))
    V <- d_vraw * v_sd  # recycling by row -> draw x TS
    
    # --- muA draws ---
    MU <- XB + U + V   # draw x TS
    
    # reshape to array(draw, T, S) with row-major stacking (t then s)
    muA_arr <- array(NA_real_, dim = c(n_draw, T, S))
    for (d in 1:n_draw) {
      muA_arr[d,,] <- matrix(MU[d,], nrow = T, ncol = S, byrow = TRUE)
    }
    
    muA_arr
  }
  
  
  library(ggplot2)
  
  # 1) muA 복원
  muA_arr <- recover_muA_draws(fit_A, stan_data_A, thin_draws = 500)
  
  # 2) posterior mean muA (T x S)
  muA_hat <- apply(muA_arr, c(2,3), mean)
  # ---------------------------------------------------------
  # (추가) 총액(Atot) posterior 요약: 2.5%, mean, 97.5%
  # ---------------------------------------------------------
  
  # Y는 (T x S) matrix (이미 위에서 Y로 만들어둠)
  # muA_arr: (draw x T x S)
  stopifnot(length(dim(muA_arr)) == 3)
  n_draw <- dim(muA_arr)[1]
  
  # draw별 총액 배열: Atot_draws[draw, T, S] = Y * exp(muA_draw)
  Atot_draws <- sweep(exp(muA_arr), MARGIN = c(2,3), STATS = Y, FUN = "*")
  # 위 sweep은: exp(muA_arr)[d,t,s] * Y[t,s]
  
  # 요약 통계
  Atot_mean <- apply(Atot_draws, c(2,3), mean)
  Atot_q025 <- apply(Atot_draws, c(2,3), quantile, probs = 0.10)
  Atot_q975 <- apply(Atot_draws, c(2,3), quantile, probs = 0.90)
  
  # row/col 이름 정리
  month_vec <- as.character(T_idx)  # 네 코드에서 T_idx = rownames(E_dong_list[[k]])
  dong_vec  <- S_idx
  
  rownames(Atot_mean) <- month_vec; colnames(Atot_mean) <- dong_vec
  rownames(Atot_q025) <- month_vec; colnames(Atot_q025) <- dong_vec
  rownames(Atot_q975) <- month_vec; colnames(Atot_q975) <- dong_vec
  
  # (기존 mean 저장 로직을 이걸로 교체하는게 더 안전)
  pred_total_mean_by_gu[[gu_name]] <- Atot_mean
  
  # (실제 총액도 저장)
  Atot_true <- Atot
  rownames(Atot_true) <- month_vec
  colnames(Atot_true) <- dong_vec
  true_total_by_gu[[gu_name]] <- Atot_true
  
  # ---- 원하는 포맷: 구/동/월/2.5/mean/97.5 ----
  # reshape to long dataframe (base R)
  df_ci <- data.frame(
    구  = gu_name,
    월  = rep(month_vec, times = length(dong_vec)),
    동  = rep(dong_vec, each  = length(month_vec)),
    총액_q025 = as.vector(Atot_q025),
    총액_mean = as.vector(Atot_mean),
    총액_q975 = as.vector(Atot_q975),
    stringsAsFactors = FALSE
  )
  
  # (선택) 실제값도 같이 붙여두면 나중에 평가/디버깅 편함
  df_ci$총액_true <- as.vector(Atot_true)
  
  # 리스트에 쌓기
  total_ci_df_list[[gu_name]] <- df_ci
  
  # ---------------------------------------------------------
  # (추가) 동×달 총액 posterior mean (plug-in) 계산 & 저장
  # ---------------------------------------------------------
  # 전체 격자에서의 총액 예측: A_hat_total[t,s] = Y[t,s] * exp(muA_hat[t,s])
  A_hat_total <- Y * exp(muA_hat)   # (T x S)
  
  # row/col 이름 붙여서 저장 (달, 동)
  rownames(A_hat_total) <- as.character(T_idx)   # 월 index (e.g., "2023-01-01")
  colnames(A_hat_total) <- S_idx
  
  pred_total_mean_by_gu[[gu_name]] <- A_hat_total
  
  # (선택) 실제 총액도 같은 shape으로 저장 (비교용)
  Atot_true <- Atot
  rownames(Atot_true) <- as.character(T_idx)
  colnames(Atot_true) <- S_idx
  true_total_by_gu[[gu_name]] <- Atot_true
  # ---------------------------------------------------------
  # (추가) 동×달 총액 posterior mean (plug-in) 계산 & 저장
  # ---------------------------------------------------------
  
  # 3) 관측 위치(idx_A)에서 실제/예측 만들기
  ts <- idx_to_ts(stan_data_A$idx_A, S = stan_data_A$S)
  t_idx <- ts[, "t"]
  s_idx <- ts[, "s"]
  
  Atot_obs <- as.numeric(stan_data_A$Abar_obs)  # (이름은 Abar_obs지만 total_amount임)
  Y_mat <- stan_data_A$Y
  
  Y_obs <- mapply(function(t,s) max(1L, Y_mat[t,s]), t_idx, s_idx)
  
  mu_obs <- mapply(function(t,s) muA_hat[t,s], t_idx, s_idx)
  
  # log-scale prediction / truth
  logA_true <- log(Atot_obs)
  logA_pred <- log(Y_obs) + mu_obs
  
  # original-scale prediction
  A_pred <- Y_obs * exp(mu_obs)
  
  # 4) R^2 계산 함수
  R2 <- function(y, yhat) {
    ss_res <- sum((y - yhat)^2)
    ss_tot <- sum((y - mean(y))^2)
    1 - ss_res/ss_tot
  }
  
  r2_list[k]<-r2_log <- R2(logA_true, logA_pred)
  # r2_org <- R2(Atot_obs, A_pred)
  
  cat(sprintf("R^2 (log-scale): %.4f\n", r2_log))
  
  # 5) 산점도 (log-scale)
  df_plot_log <- data.frame(
    log_true = logA_true,
    log_pred = logA_pred
  )
  
  p1 <- ggplot(df_plot_log, aes(x = log_true, y = log_pred)) +
    geom_point(alpha = 0.3) +
    geom_abline(slope = 1, intercept = 0) +
    labs(
      title = sprintf("Log(Atot) Pred vs True  (R^2=%.3f)", r2_log),
      x = "log(Atot) true",
      y = "log(Atot) predicted"
    )
  
  print(p1)
}


# ---------------------------------------------------------
# (추가) 전체 구 결과를 하나의 dataframe으로 합치기
# ---------------------------------------------------------
total_ci_df <- do.call(rbind, total_ci_df_list)

# 보기 좋게 정렬(월은 문자열이므로 Date 변환 가능하면 변환해서 정렬)
# month_vec이 "2023-01-01" 형태면 아래 가능
total_ci_df <- total_ci_df[order(total_ci_df$구, total_ci_df$동, total_ci_df$월), ]

str(total_ci_df)
head(total_ci_df)

saveRDS(total_ci_df, file = "total_amount_posterior_summary_by_cell.rds")
write.csv(total_ci_df, "total_amount_posterior_summary_by_cell.csv", row.names = FALSE)
total_ci_df%>%order_by(구,동,월)
total_ci_df$
  mean(unlist(r2_list))

# ---------------------------------------------------------
# 전체 (구 × 달 × 동) 총액 모으기
# ---------------------------------------------------------
y_true_all <- numeric(0)
y_pred_all <- numeric(0)

for (gu in names(pred_total_mean_by_gu)) {
  names(pred_total_mean_by_gu)
  pred_mat <- pred_total_mean_by_gu[[gu]]   # T x S
  true_mat <- true_total_by_gu[[gu]]         # T x S
  
  stopifnot(all(dim(pred_mat) == dim(true_mat)))
  
  # 유효한 셀만 사용 (양수 & finite)
  ok <- is.finite(pred_mat) & is.finite(true_mat) & true_mat > 0 & pred_mat > 0
  
  y_true_all <- c(y_true_all, true_mat[ok])
  y_pred_all <- c(y_pred_all, pred_mat[ok])
}


R2 <- function(y, yhat) {
  ss_res <- sum((y - yhat)^2)
  ss_tot <- sum((y - mean(y))^2)
  1 - ss_res / ss_tot
}

# 로그 스케일 R² (권장)
r2_log_all <- R2(log(y_true_all), log(y_pred_all))

# 원 스케일 R² (참고용)
r2_org_all <- R2(y_true_all, y_pred_all)

cat(sprintf("Overall R^2 (log total): %.4f\n", r2_log_all))
cat(sprintf("Overall R^2 (original scale): %.4f\n", r2_org_all))


# ---------------------------------------------------------
# Base plot: log(total) predicted vs true
# ---------------------------------------------------------
plot(
  x = log(y_true_all),
  y = log(y_pred_all),
  xlab = "log(True total amount)",
  ylab = "log(Predicted total amount)",
  main = sprintf("Total amaount: True vs Predicted")
)

abline(a = 0, b = 1, col = "red", lwd = 2)


plot(
  x = y_true_all,
  y = y_pred_all,
  pch = 16,
  col = rgb(0, 0, 0, 0.25),
  xlab = "True total amount",
  ylab = "Predicted total amount",
  main = sprintf("Total amount prediction (original scale)\nOverall R^2 = %.3f", r2_org_all)
)

abline(a = 0, b = 1, col = "red", lwd = 2)





