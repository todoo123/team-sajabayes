rm(list = ls())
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

# pay_date도 Date로 통일
interpolated$pay_date <- as.Date(as.character(interpolated$pay_date))
fixed$pay_date <- as.Date(as.character(fixed$pay_date))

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


get_latent_cell_mode <- function(out) {
  C <- out$C_lat
  if (is.null(C) || length(C) == 0) {
    return(list(cell = integer(0), prob = numeric(0)))
  }
  K_lat <- ncol(C)
  
  mode_cell <- integer(K_lat)
  mode_prob <- numeric(K_lat)
  
  for (k in 1:K_lat) {
    tab <- table(C[, k])
    mode_cell[k] <- as.integer(names(tab)[which.max(tab)])
    mode_prob[k] <- max(tab) / sum(tab)
  }
  
  list(cell = mode_cell, prob = mode_prob)
}

plot_trace_scalar <- function(x, main = "") {
  ts.plot(x, main = main, ylab = "")
  abline(h = mean(x), lwd = 2, lty = 1)
  q <- quantile(x, c(.025, .975))
  abline(h = q, lwd = 2, lty = 3)
  legend("topright",
         legend = c("post mean", "95% CI"),
         lty = c(1,3), lwd = 2, bty = "n")
}

plot_param_traces <- function(fit, pdf_file = NULL) {
  if (!is.null(pdf_file)) pdf(pdf_file, width = 10, height = 9)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
  
  par(mfrow = c(3,3), mar = c(3,3,2,1))
  
  plot_trace_scalar(fit$beta[,1], main = "beta (intercept)")
  plot_trace_scalar(fit$tau,      main = "tau")
  plot_trace_scalar(fit$rho,      main = "rho")
  plot_trace_scalar(fit$kappa,    main = "kappa")
  
  if (!is.null(fit$alpha)) {
    plot_trace_scalar(fit$alpha, main = "alpha")
    plot_trace_scalar(fit$a,     main = "a")
    plot_trace_scalar(fit$b,     main = "b")
  }
  
  if (!is.null(fit$meta$acc_rate)) {
    plot.new()
    txt <- capture.output(print(fit$meta$acc_rate))
    text(0, 1, paste(txt, collapse = "\n"), adj = c(0,1), cex = 0.9)
    title("Acceptance rates")
  } else {
    plot.new()
  }
  
  invisible(NULL)
}

plot_grid_heatmap <- function(v, nrow, ncol, main = "", zlim = NULL) {
  mat <- matrix(v, nrow = nrow, ncol = ncol, byrow = TRUE)
  img <- t(apply(mat, 2, rev))
  image(img, main = main, axes = FALSE, zlim = zlim)
  box()
}

plot_u_posterior_maps <- function(fit, nrow, ncol,
                                  pdf_file = NULL,
                                  symmetric = TRUE) {
  if (is.null(fit$u)) stop("fit$u not found")
  
  if (!is.null(pdf_file)) pdf(pdf_file, width = 12, height = 4)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
  
  u_mean <- colMeans(fit$u)
  u_sd   <- apply(fit$u, 2, sd)
  
  zlim_mean <- range(u_mean)
  if (symmetric) {
    z <- max(abs(u_mean))
    zlim_mean <- c(-z, z)
  }
  
  par(mfrow = c(1,2), mar = c(2,2,2,1))
  plot_grid_heatmap(u_mean, nrow, ncol, main = "posterior mean u", zlim = zlim_mean)
  plot_grid_heatmap(u_sd,   nrow, ncol, main = "posterior sd u")
  
  invisible(NULL)
}

plot_logmu_posterior_maps <- function(fit, X, nrow, ncol,
                                      pdf_file = NULL,
                                      symmetric = TRUE) {
  if (!is.null(pdf_file)) pdf(pdf_file, width = 12, height = 4)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
  
  beta_bar <- colMeans(fit$beta)
  u_bar    <- colMeans(fit$u)
  
  logmu_hat <- as.numeric(X %*% beta_bar + u_bar)
  
  zlim <- range(logmu_hat)
  if (symmetric) {
    z <- max(abs(logmu_hat))
    zlim <- c(-z, z)
  }
  
  par(mfrow = c(1,1), mar = c(2,2,2,1))
  plot_grid_heatmap(logmu_hat, nrow, ncol,
                    main = "posterior mean log(mu)",
                    zlim = zlim)
  
  invisible(NULL)
}

# ---------------------------
# Color mapping helper
# ---------------------------
make_color_map <- function(z, zlim = NULL, ncol = 100, symmetric = FALSE) {
  z <- as.numeric(z)
  if (is.null(zlim)) {
    zlim <- range(z, na.rm = TRUE)
  }
  if (symmetric) {
    m <- max(abs(zlim), na.rm = TRUE)
    zlim <- c(-m, m)
  }
  # avoid zero-range
  if (diff(zlim) < 1e-12) zlim <- zlim + c(-1, 1) * 1e-6
  
  pal <- colorRampPalette(c("blue", "white", "red"))(ncol)
  t <- (pmin(pmax(z, zlim[1]), zlim[2]) - zlim[1]) / (zlim[2] - zlim[1])
  idx <- pmin(ncol, pmax(1, floor(t * (ncol - 1)) + 1))
  list(cols = pal[idx], pal = pal, zlim = zlim)
}

# ---------------------------
# Base R scatter map on centroids
# ---------------------------
plot_centroid_scatter <- function(cent_ll, z, main = "", zlim = NULL,
                                  symmetric = FALSE,
                                  cex = 0.8, pch = 16,
                                  add_legend = TRUE) {
  stopifnot(nrow(cent_ll) == length(z))
  cm <- make_color_map(z, zlim = zlim, symmetric = symmetric)
  
  plot(cent_ll$lng, cent_ll$lat,
       col = cm$cols, pch = pch, cex = cex,
       xlab = "lng", ylab = "lat",
       main = main, asp = 1)
  box()
  
  if (add_legend) {
    # simple legend: show min/0/max (or min/max)
    zlim <- cm$zlim
    at <- if (symmetric) c(zlim[1], 0, zlim[2]) else c(zlim[1], zlim[2])
    labs <- format(at, digits = 3)
    leg_cols <- make_color_map(at, zlim = zlim, symmetric = FALSE)$cols
    
    legend("topright", legend = labs, col = leg_cols, pch = 16,
           pt.cex = 1.2, bty = "n", title = "scale")
  }
  
  invisible(cm)
}

# posterior mean u + posterior sd u
plot_u_centroid_maps <- function(fit, cent_ll, pdf_file = NULL, symmetric_mean = TRUE) {
  if (is.null(fit$u)) stop("fit$u not found")
  if (!is.null(pdf_file)) pdf(pdf_file, width = 12, height = 5)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
  
  u_mean <- colMeans(fit$u)
  u_sd   <- apply(fit$u, 2, sd)
  
  par(mfrow = c(1,2), mar = c(4,4,3,1))
  plot_centroid_scatter(cent_ll, u_mean, main = "posterior mean u", symmetric = symmetric_mean)
  plot_centroid_scatter(cent_ll, u_sd,   main = "posterior sd u",  symmetric = FALSE)
  
  invisible(list(u_mean = u_mean, u_sd = u_sd))
}

# posterior mean log(mu) = X %*% beta_bar + u_bar
plot_logmu_centroid_map <- function(fit, X, cent_ll, pdf_file = NULL, symmetric = FALSE) {
  if (is.null(fit$u)) stop("fit$u not found")
  if (!is.null(pdf_file)) pdf(pdf_file, width = 6, height = 5)
  op <- par(no.readonly = TRUE)
  on.exit({par(op); if (!is.null(pdf_file)) dev.off()}, add = TRUE)
  
  beta_bar <- colMeans(fit$beta)    # length p
  u_bar    <- colMeans(fit$u)       # length S
  
  logmu_hat <- as.numeric(X %*% beta_bar + u_bar)
  plot_centroid_scatter(cent_ll, logmu_hat, main = "posterior mean log(mu)", symmetric = symmetric)
  
  invisible(logmu_hat)
}





# daily inputs 생성
daily_inputs <- prepare_daily_model_inputs(fixed, interpolated, seoul_adj, cand_radius = 1)

# 출력 폴더 (없으면 생성)
dir.create("plot/by_day", recursive = TRUE, showWarnings = FALSE)

# 결과 저장 리스트(원하면 나중에 posterior summary 모음 가능)
fits_by_day <- list()

keys <- names(daily_inputs)

for (key in keys) {
  inp <- daily_inputs[[key]]
  
  # 이벤트 0개면 skip (둘 다 없는 날)
  if (inp$meta$K_hard + inp$meta$K_lat == 0) {
    cat("[SKIP] ", key, " (no events)\n")
    next
  }
  
  cat("\n==============================\n")
  cat("Running day =", key,
      "| K_hard =", inp$meta$K_hard,
      "| K_lat =", inp$meta$K_lat, "\n")
  cat("==============================\n")
  
  # ---- 1) MCMC fit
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
    a_rho = 1, b_rho = 1,
    sd_alpha = 1.0, sd_a = 1.0, sd_b = 1.0,
    
    # Proposals
    su = 0.4, s_beta = 0.3, s_rho = 0.60, s_kappa = 0.4,
    s_ab = c(0.5,0.5,0.5),
    rho_every = 1,
    verbose_every = 1000,
    n_iter = 50000, burn = 5000, thin = 5
  )
  
  # fits_by_day[[key]] <- fit  # 메모리 크면 저장 안 해도 됨
  
  # ---- 2) latent posterior mode -> 원본 interpolated에 반영
  if (inp$meta$K_lat > 0) {
    res <- get_latent_cell_mode(fit)
    
    rows <- which(as.Date(interpolated$pay_date) == as.Date(key))
    # 그 날짜 interpolated 건수와 K_lat가 반드시 일치해야 정상
    if (length(rows) != length(res$cell)) {
      warning(sprintf("[WARN] %s: rows=%d but K_lat=%d. Skip assignment update.",
                      key, length(rows), length(res$cell)))
    } else {
      interpolated$assigned_cell_idx[rows]  <- res$cell
      interpolated$assigned_cell_name[rows] <- inp$meta$cells[res$cell]
      interpolated$assigned_mode_prob[rows] <- res$prob
    }
  }
  
  # ---- 3) 시각화 (날짜별 파일로 저장)
  safe_key <- gsub("[:/\\\\ ]", "-", key)
  
  plot_param_traces(
    fit,
    pdf_file = sprintf("plot/by_day/trace_params_%s.pdf", safe_key)
  )
  
  ## 날짜별 centroid table
  cent_ll <- inp$meta$centroids_ll  # ADM_NM, lat, lng (S rows)
  
  # 1) scalar traces (이미 있는 코드)
  plot_param_traces(fit, pdf_file = sprintf("plot/by_day/trace_params_%s.pdf", safe_key))
  
  # 2) centroid 기반 u map
  plot_u_centroid_maps(
    fit, cent_ll,
    pdf_file = sprintf("plot/by_day/post_u_centroid_%s.pdf", safe_key),
    symmetric_mean = TRUE
  )
  
  # 3) centroid 기반 log(mu) map
  plot_logmu_centroid_map(
    fit, X = inp$X, cent_ll = cent_ll,
    pdf_file = sprintf("plot/by_day/post_logmu_centroid_%s.pdf", safe_key),
    symmetric = FALSE
  )
  
  
  cat("[DONE] ", key, "\n")
}

# 필요하면 결과 저장
write.csv(interpolated, "data/processed/interpolated_with_assigned_cells.csv", row.names = FALSE)


# pay_final 만들어서 동준이에게 전달
interpolated<-read.csv("data/processed/interpolated_with_assigned_cells.csv")
library(dplyr)
colnames(interpolated)
interpolated
inter<-interpolated%>%select(pay_id, pay_date, assigned_cell_name)
fix<-fixed%>%select(pay_id, pay_date, ADM_NM)
colnames(inter) <- c("pay_id", "pay_date", "ADM_NM")
colnames(fix) <- c("pay_id", "pay_date", "ADM_NM")
pay_final<-rbind(inter,fix)

write.csv(pay_final, "data/processed/pay_final.csv", row.names = FALSE)
