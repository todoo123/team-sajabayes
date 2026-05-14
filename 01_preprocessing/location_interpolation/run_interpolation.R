source("01_preprocessing/location_interpolation/interpolation_model.R")
fixed <- read.csv("data/processed/pay_fixed_modeling.csv")
interpolated <- read.csv("data/processed/pay_path_inter_interpolated.csv")
seoul_adj <- read.csv("data/processed/seoul_adj_matrix_2.csv")
rownames(seoul_adj) <- seoul_adj[, 1]
seoul_adj <- seoul_adj[, -1]
# 원본에 컬럼 만들어두기
if (!("assigned_cell_idx" %in% names(interpolated))) interpolated$assigned_cell_idx <- NA_integer_
if (!("assigned_cell_name" %in% names(interpolated))) interpolated$assigned_cell_name <- NA_character_
if (!("assigned_mode_prob" %in% names(interpolated))) interpolated$assigned_mode_prob <- NA_real_

# distance, time duration 정규화
hist(interpolated$min_dist_m)
hist(log(interpolated$min_dist_m))
hist((interpolated$min_dist_m - mean(interpolated$min_dist_m)) / sd(interpolated$min_dist_m))
interpolated$stand_dist_m <- (interpolated$min_dist_m - mean(interpolated$min_dist_m)) / sd(interpolated$min_dist_m)
interpolated$stand_dist_m <- log(interpolated$min_dist_m)
hist(interpolated$min_time_sec)
hist(log(interpolated$min_time_sec))
hist((interpolated$min_time_sec - mean(interpolated$min_time_sec)) / sd(interpolated$min_time_sec))
interpolated$stand_time_sec <- (interpolated$min_time_sec - mean(interpolated$min_time_sec)) / sd(interpolated$min_time_sec)
interpolated$stand_time_sec <- log(interpolated$min_time_sec)
################################################################################
# input data 정제
################################################################################

suppressPackageStartupMessages({
  library(Matrix)
})

# ---------------------------
# 0) 보조: 위경도 -> 평면좌표(미터) 근사 (Seoul 근처)
# ---------------------------
ll_to_xy_m <- function(lat, lng, lat0, lng0) {
  R <- 6371000  # meters
  x <- (lng - lng0) * pi/180 * R * cos(lat0 * pi/180)
  y <- (lat - lat0) * pi/180 * R
  cbind(x = x, y = y)
}

# ---------------------------
# 1) seoul_adj -> sparse adjacency W + cell index 매핑
# ---------------------------
build_W_and_cells <- function(seoul_adj) {
  # seoul_adj: dataframe or matrix, rownames = cell names, colnames = cell names
  A <- as.matrix(seoul_adj)
  if (is.null(rownames(A))) stop("seoul_adj must have rownames = cell names.")
  if (is.null(colnames(A))) stop("seoul_adj must have colnames = cell names.")
  
  cells <- rownames(A)
  if (!setequal(cells, colnames(A))) stop("Row/col names of seoul_adj must match as a set.")
  
  # reorder columns to match rows
  A <- A[, cells, drop = FALSE]
  
  # ensure 0/1 numeric
  A <- (A != 0) * 1
  diag(A) <- 0
  # symmetrize just in case
  A <- ((A + t(A)) != 0) * 1
  
  W <- Matrix(A, sparse = TRUE)
  W <- as(W, "dgCMatrix")
  
  # mapping: cell name -> index 1..S
  cell_index <- setNames(seq_along(cells), cells)
  
  list(W = W, cells = cells, cell_index = cell_index)
}

# ---------------------------
# 2) centroids 만들기: fixed의 ref_lat/ref_lng로 동별 centroid 추정
#    (fixed에 없는 동은 interpolated의 est_lat/lng 평균으로 대체)
# ---------------------------
build_centroids <- function(cells, fixed, interpolated) {
  # fixed: ADM_NM, ref_lat, ref_lng
  # interpolated: est_lat, est_lng
  
  # fixed 기반 동별 centroid
  cen_fixed <- aggregate(
    cbind(ref_lat, ref_lng) ~ ADM_NM,
    data = fixed,
    FUN = mean
  )
  colnames(cen_fixed) <- c("ADM_NM", "lat", "lng")
  
  # fixed에 없는 동은 전체 평균으로 임시 대체(혹은 interpolated 평균)
  lat0 <- mean(c(fixed$ref_lat, interpolated$est_lat), na.rm = TRUE)
  lng0 <- mean(c(fixed$ref_lng, interpolated$est_lng), na.rm = TRUE)
  
  cent <- data.frame(
    ADM_NM = cells,
    lat = NA_real_,
    lng = NA_real_,
    stringsAsFactors = FALSE
  )
  
  m <- match(cent$ADM_NM, cen_fixed$ADM_NM)
  cent$lat[!is.na(m)] <- cen_fixed$lat[m[!is.na(m)]]
  cent$lng[!is.na(m)] <- cen_fixed$lng[m[!is.na(m)]]
  
  # 남은 NA는 전체 중심으로 채움 (필요하면 더 정교하게 바꿔도 됨)
  cent$lat[is.na(cent$lat)] <- lat0
  cent$lng[is.na(cent$lng)] <- lng0
  
  list(centroids_ll = cent, lat0 = lat0, lng0 = lng0)
}

# ---------------------------
# 3) graph distance r 이내 후보셀 만들기 (cand_radius = 0,1,2,...)
# ---------------------------
cand_within_radius <- function(W, center_idx, radius = 1L) {
  if (radius <= 0L) return(center_idx)
  
  # BFS
  visited <- rep(FALSE, nrow(W))
  frontier <- center_idx
  visited[frontier] <- TRUE
  
  for (step in seq_len(radius)) {
    nxt <- integer(0)
    for (v in frontier) {
      nbr <- which(W[v, ] != 0)
      nbr <- nbr[!visited[nbr]]
      if (length(nbr)) {
        visited[nbr] <- TRUE
        nxt <- c(nxt, nbr)
      }
    }
    frontier <- unique(nxt)
    if (length(frontier) == 0) break
  }
  which(visited)
}

# ---------------------------
# 4) "관측 위치(mu_k)"를 어떤 cell로 매핑할지:
#    centroid에 가장 가까운 cell (실무적으로 가장 간단/안정적)
# ---------------------------
assign_cell_by_nearest_centroid <- function(mu_xy, cent_xy) {
  # mu_xy: K x 2, cent_xy: S x 2
  # return: length K integer indices in 1..S
  K <- nrow(mu_xy)
  out <- integer(K)
  for (k in 1:K) {
    dx <- cent_xy[,1] - mu_xy[k,1]
    dy <- cent_xy[,2] - mu_xy[k,2]
    out[k] <- which.min(dx*dx + dy*dy)
  }
  out
}

# ---------------------------
# 5) 메인: 날짜별 모델 입력 생성
# ---------------------------
prepare_daily_model_inputs <- function(
    fixed, interpolated, seoul_adj,
    cand_radius = 1L
) {
  # ---- 0) 날짜 타입 정리 (안정성)
  fixed$pay_date <- as.Date(as.character(fixed$pay_date))
  interpolated$pay_date <- as.Date(as.character(interpolated$pay_date))
  
  # ---- 1) W + cell mapping
  tmp <- build_W_and_cells(seoul_adj)
  W <- tmp$W
  cells <- tmp$cells
  cell_index <- tmp$cell_index
  S <- length(cells)
  
  # ---- 2) centroids + origin
  cen <- build_centroids(cells, fixed, interpolated)
  cent_ll <- cen$centroids_ll
  lat0 <- cen$lat0
  lng0 <- cen$lng0
  
  # centroids -> xy (meters)
  cent_xy <- ll_to_xy_m(cent_ll$lat, cent_ll$lng, lat0, lng0)  # S x 2
  
  # design matrix X : intercept only
  X <- matrix(1, nrow = S, ncol = 1)
  colnames(X) <- "intercept"
  
  # ---- 3) 날짜 목록 (Date로만 유지 → key는 항상 여기서 생성)
  dates <- sort(unique(c(fixed$pay_date, interpolated$pay_date)))
  keys  <- format(dates, "%Y-%m-%d")
  
  daily <- vector("list", length(dates))
  names(daily) <- keys
  
  # ---- 4) 날짜별로 분리하여 입력 생성
  for (i in seq_along(dates)) {
    date_d <- dates[i]
    key <- keys[i]  # "YYYY-MM-DD"
    
    fx <- fixed[fixed$pay_date == date_d, , drop = FALSE]
    it <- interpolated[interpolated$pay_date == date_d, , drop = FALSE]
    
    # (A) hard_cells: fixed의 ADM_NM -> cell index (이벤트 개수만큼 반복 벡터)
    if (nrow(fx) > 0) {
      idx <- unname(cell_index[as.character(fx$ADM_NM)])
      idx <- idx[!is.na(idx)]
      hard_cells <- as.integer(idx)
    } else {
      hard_cells <- integer(0)
    }
    
    # (B) latent(interpolated): mu_k, dt, dd, cand_list, dist2_list
    if (nrow(it) > 0) {
      mu_ll <- cbind(lat = it$est_lat, lng = it$est_lng)
      mu_xy <- ll_to_xy_m(mu_ll[, 1], mu_ll[, 2], lat0, lng0)  # K_lat x 2
      
      # mu_k가 속한 cell: nearest centroid
      cell_mu <- assign_cell_by_nearest_centroid(mu_xy, cent_xy)
      
      K_lat <- nrow(it)
      cand_list <- vector("list", K_lat)
      dist2_list <- vector("list", K_lat)
      
      for (k in 1:K_lat) {
        cand <- cand_within_radius(W, center_idx = cell_mu[k], radius = cand_radius)
        cand_list[[k]] <- as.integer(cand)
        
        dx <- cent_xy[cand, 1] - mu_xy[k, 1]
        dy <- cent_xy[cand, 2] - mu_xy[k, 2]
        dist2_list[[k]] <- dx * dx + dy * dy  # meters^2
      }
      
      # dt, dd: 이벤트 고정값(stand_*)
      dt <- as.numeric(it$stand_time_sec)
      dd <- as.numeric(it$stand_dist_m)
      
      # mu_k: (x,y) meters
      mu_k <- mu_xy
      
    } else {
      mu_k <- matrix(numeric(0), ncol = 2)
      dt <- numeric(0)
      dd <- numeric(0)
      cand_list <- list()
      dist2_list <- list()
    }
    
    # 저장
    daily[[key]] <- list(
      X = X,
      W = W,
      hard_cells = hard_cells,
      cand_list = cand_list,
      dist2_list = dist2_list,
      mu_k = mu_k,
      dt = dt,
      dd = dd,
      meta = list(
        date = date_d,
        key = key,
        S = S,
        K_hard = length(hard_cells),
        K_lat = length(cand_list),
        cells = cells,
        centroids_ll = cent_ll
      )
    )
  }
  
  daily
}

# ---------------------------
# 1) 사용 예시:
daily_inputs <- prepare_daily_model_inputs(
  fixed, interpolated, seoul_adj,
  cand_radius = 1
)
length(daily_inputs)

# 2) 키 확인
head(names(daily_inputs), 10)
daily_inputs[["2023-05-01"]]$meta

# 3) 특정 날짜 모델 돌리기
inp <- daily_inputs[["2023-05-01"]]

# ---------------------------
sourceCpp("embrane_model_ver5-2.cpp")
fit <- fit_nb_car_hybrid_learnable_cpp(
  X = inp$X, W = inp$W,
  hard_cells = inp$hard_cells,
  cand_list = inp$cand_list,
  dist2_list = inp$dist2_list,
  dt = inp$dt, dd = inp$dd,
  # Priors
  Sigma_beta = 10^2,
  a_tau = 1, b_tau = 1,
  mu_log_kappa = log(15), sd_log_kappa = 0.1,
  a_rho = 1, b_rho = 1,                 # prior on r=rho/rho_max
  # Normal priors for alpha,a,b
  sd_alpha = 1.0, sd_a = 1.0, sd_b = 1.0,
  # proposal
  su=0.4, s_beta=0.3, s_rho=0.60, s_kappa=0.4,
  s_ab=c(0.5,0.5,0.5),
  rho_every=1,
  verbose_every=1000,
  n_iter = 10000, burn = 1000, thin = 5
)


# 실제 할당의 posterior
# out: fit_nb_car_hybrid_learnable()의 반환값
# 반환: latent event별 확정 셀 (길이 K_lat)
get_latent_cell_mode <- function(out) {
  C <- out$C_lat  # keep x K_lat (1..S)
  K_lat <- ncol(C)

  mode_cell <- integer(K_lat)
  mode_prob <- numeric(K_lat)  # 해당 mode의 posterior frequency

  for (k in 1:K_lat) {
    tab <- table(C[, k])
    mode_cell[k] <- as.integer(names(tab)[which.max(tab)])
    mode_prob[k] <- max(tab) / sum(tab)
  }

  list(cell = mode_cell, prob = mode_prob)
}

res <- get_latent_cell_mode(fit)
res$cell
res$prob

rows <- which(as.Date(interpolated$pay_date) == as.Date("2023-05-01"))

stopifnot(length(rows) == length(res$cell))
# 넣기 (중요: rows는 원본 interpolated에서 day에 해당하는 행 순서 그대로)
interpolated$assigned_cell_idx[rows]  <- res$cell
interpolated$assigned_cell_name[rows] <- inp$meta$cells[res$cell]
interpolated$assigned_mode_prob[rows] <- res$prob

# ============================================================
# 1) Traceplots for scalar parameters
# ============================================================

plot_trace_scalar <- function(x, true = NA, main = "") {
  ts.plot(x, main = main, ylab = "")
  abline(h = mean(x), lwd = 2, lty = 1)
  q <- quantile(x, c(.025, .975))
  abline(h = q, lwd = 2, lty = 3)
  if (!is.na(true)) abline(h = true, lwd = 2, lty = 2)
  legend("topright",
         legend = c("post mean", "95% CI", "true"),
         lty = c(1,3,2), lwd = 2, bty = "n")
}

plot_param_traces <- function(fit, truth = NULL, pdf_file = NULL) {
  if (!is.null(pdf_file)) pdf(pdf_file, width = 10, height = 9)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)

  par(mfrow = c(3,3), mar = c(3,3,2,1))

  # beta (intercept-only assumed)
  plot_trace_scalar(fit$beta[,1], true = if(!is.null(truth)) truth$beta else NA,
                    main = "beta (intercept)")

  plot_trace_scalar(fit$tau,   true = if(!is.null(truth)) truth$tau else NA,   main = "tau")
  plot_trace_scalar(fit$rho,   true = if(!is.null(truth)) truth$rho else NA,   main = "rho")
  plot_trace_scalar(fit$kappa, true = if(!is.null(truth)) truth$kappa else NA, main = "kappa")

  if (!is.null(fit$alpha)) {
    plot_trace_scalar(fit$alpha, true = if(!is.null(truth)) truth$alpha else NA, main = "alpha")
    plot_trace_scalar(fit$a,     true = if(!is.null(truth)) truth$a else NA,     main = "a")
    plot_trace_scalar(fit$b,     true = if(!is.null(truth)) truth$b else NA,     main = "b")
  }

  # show acceptance rates if present
  if (!is.null(fit$meta$acc_rate)) {
    plot.new()
    txt <- capture.output(print(fit$meta$acc_rate))
    text(0, 1, paste(txt, collapse = "\n"), adj = c(0,1), cex = 0.9)
    title("Acceptance rates")
  } else {
    plot.new(); title(" ")
  }

  invisible(NULL)
}

# ---- usage ----
plot_param_traces(fit, truth = sim$truth, pdf_file = "plot/trace_params.pdf")


# ============================================================
# 3) Grid heatmap for true vs recovered surface (base R)
# ============================================================
plot_grid_heatmap <- function(v, nrow, ncol, main = "", zlim = NULL) {
  mat <- matrix(v, nrow = nrow, ncol = ncol, byrow = TRUE)
  img <- t(apply(mat, 2, rev))
  image(img, main = main, axes = FALSE, zlim = zlim)
  box()
}

plot_spatial_maps <- function(fit, sim, eps = 1e-3, use_u = FALSE,
                              pdf_file = NULL,
                              symmetric_error = TRUE) {
  if (!is.null(pdf_file)) pdf(pdf_file, width = 12, height = 6)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)

  nr <- sim$grid$nrow; nc <- sim$grid$ncol

  par(mfrow = c(1,3), mar = c(2,2,2,1))

  if (use_u == TRUE) {
    stopifnot(!is.null(fit$u))
    u_hat  <- colMeans(fit$u)
    u_true <- sim$truth$u
    err    <- u_hat - u_true

    zlim_main <- range(c(u_true, u_hat), na.rm = TRUE)

    if (symmetric_error) {
      emax <- max(abs(err), na.rm = TRUE)
      zlim_err <- c(-emax, emax)
    } else {
      zlim_err <- range(err, na.rm = TRUE)
    }

    plot_grid_heatmap(u_true, nr, nc, main = "true u", zlim = zlim_main)
    plot_grid_heatmap(u_hat,  nr, nc, main = "post mean u", zlim = zlim_main)
    plot_grid_heatmap(err,    nr, nc, main = "error (u_hat - u_true)", zlim = zlim_err)

  } else {
    logmu_hat  <- colMeans(fit$u) + mean(fit$beta)
    logmu_true <- as.numeric(sim$X %*% sim$truth$beta + sim$truth$u)
    err        <- logmu_hat - logmu_true

    zlim_main <- range(c(logmu_true, logmu_hat), na.rm = TRUE)

    if (symmetric_error) {
      emax <- max(abs(err), na.rm = TRUE)
      zlim_err <- c(-emax, emax)
    } else {
      zlim_err <- range(err, na.rm = TRUE)
    }

    plot_grid_heatmap(logmu_true, nr, nc, main = "true log(mu)", zlim = zlim_main)
    plot_grid_heatmap(logmu_hat,  nr, nc, main = "recovered log(mu)", zlim = zlim_main)
    plot_grid_heatmap(err,        nr, nc, main = "error (hat - true)", zlim = zlim_err)
  }

  invisible(NULL)
}


# ---- usage ----
plot_spatial_maps(fit, sim, pdf_file = "plot/maps_logmu.pdf")            # using Y-based recovery
plot_spatial_maps(fit, sim, use_u = TRUE, pdf_file = "plot/maps_u.pdf")

plot_grid_heatmap(colMeans(fit$u), 20, 20, main = "post")
plot_grid_heatmap(sim$truth$u, 20, 20, main = "post")

