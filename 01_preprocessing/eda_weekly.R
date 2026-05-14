rm(list = ls())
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

# [중요] 25개 구로 나뉜 서울을 하나의 통합된 외곽선(Polygon)으로 합칩니다.
# 이렇게 하면 st_within/st_filter 연산 속도가 빨라지고 로직이 단순해집니다.
seoul_union <- st_union(seoul) %>% st_as_sf()
seoul_union <- st_transform(seoul_union, 4326)

make_weekly_blocks <- function(df,
                               cell_lat = 0.01,
                               cell_lng = 0.01,
                               tz = "Asia/Seoul",
                               src_name = NA_character_,
                               seoul_sf = NULL,
                               filter_seoul = TRUE) {
  
  # 1. BBox를 이용한 1차 필터링 (속도 최적화)
  if (filter_seoul) {
    if (is.null(seoul_sf)) stop("filter_seoul=TRUE이면 seoul_sf를 넣어줘야 해요.")
    
    bb <- st_bbox(seoul_sf)
    
    df <- df %>%
      filter(
        !is.na(place_lat), !is.na(place_lng),
        place_lng >= bb["xmin"], place_lng <= bb["xmax"],
        place_lat >= bb["ymin"], place_lat <= bb["ymax"]
      )
    
    if (nrow(df) == 0) return(empty_result())
    
    # 2. 정확한 공간 필터링 (sf 사용)
    # remove = FALSE를 해야 place_lat/lng 컬럼이 사라지지 않고 유지됩니다.
    pts <- st_as_sf(df, coords = c("place_lng", "place_lat"), crs = 4326, remove = FALSE)
    
    # [수정] st_filter를 사용하면 내부/교차 여부를 자동으로 판단하여 필터링합니다.
    # seoul_sf가 25개 구(rows)여도, 혹은 1개(union)여도 모두 정상 작동합니다.
    pts_filtered <- st_filter(pts, seoul_sf)
    
    # [수정] 필터링된 결과를 다시 df로 변환하여 후속 작업에 사용
    df <- pts_filtered %>% st_drop_geometry()
    
    if (nrow(df) == 0) return(empty_result())
  }
  
  # 3. 주별/블록별 집계
  df %>%
    mutate(
      # 날짜 파싱 안전장치
      reg_time = suppressWarnings(ymd_hms(reg_date, tz = tz)),
      reg_time = if_else(
        is.na(reg_time),
        as.POSIXct(reg_date, tz = tz, format = "%Y-%m-%d %H:%M:%OS"),
        reg_time
      ),
      # 주(Week) 계산
      week = as.Date(floor_date(reg_time, unit = "week", week_start = 1)),
      # 격자(Block) 계산
      lat_bin = floor(place_lat / cell_lat),
      lng_bin = floor(place_lng / cell_lng),
      block_id = paste0("lat", lat_bin, "_lng", lng_bin),
      src = src_name
    ) %>%
    filter(!is.na(week)) %>% # place_lat/lng NA는 위에서 이미 처리됨
    count(src, week, block_id, lat_bin, lng_bin, name = "n_rows") %>%
    arrange(src, week, desc(n_rows))
}

# 빈 결과 반환용 헬퍼 함수
empty_result <- function() {
  tibble(
    src = character(),
    week = as.Date(character()),
    block_id = character(),
    lat_bin = integer(),
    lng_bin = integer(),
    n_rows = integer()
  )
}

files <- list.files("YONSEI_20251215/LBS/", pattern="\\.csv$", full.names=TRUE)
getwd()
out_rds_dir <- "/Users/hyunseokyoon/Desktop/학교/대학원/Project/embrane_data_competition/YONSEI_20251215/LBS/weekly_rds"
dir.create(out_rds_dir, showWarnings = FALSE, recursive = TRUE)

all_weekly <- NULL  # 최종 누적(원하면 마지막에만 합쳐도 됨)
cell_lat = 0.01
cell_lng = 0.01

for(f in files) {
  nm <- tools::file_path_sans_ext(basename(f))
  
  # 1) 읽기 (빠르고 메모리 효율적)
  df <- data.table::fread(f)
  
  # 2) 집계
  wk <- make_weekly_blocks(df, cell_lat=cell_lat, cell_lng=cell_lng, src_name=nm, seoul_sf = seoul, filter_seoul = TRUE)
  
  # 3) 파일별로 저장 (나중에 재사용 가능)
  saveRDS(wk, file.path(out_rds_dir, paste0(nm, "_weekly.rds")))
  
  # 4) (선택) 즉시 누적
  all_weekly <- dplyr::bind_rows(all_weekly, wk)
  
  # 5) 메모리 정리
  rm(df, wk)
  gc()
}

# =========================================================
# 1) Weekly total rows (주별 전체 row 수)
# =========================================================

weekly_total_all <- all_weekly %>%
  group_by(week) %>%
  summarise(total_rows = sum(n_rows), .groups="drop")

ggplot(weekly_total_all, aes(x=week, y=total_rows)) +
  geom_line() + geom_point() +
  labs(title="Weekly total rows (ALL sources)", x=NULL, y="rows")


# =========================================================
# 2) TopK blocks 선정 (전체 기간 누적 기준)
# =========================================================
length(unique(all_weekly$block_id))

topK <- 50

top_blocks <- all_weekly %>%
  group_by(block_id) %>%
  summarise(total = sum(n_rows), .groups="drop") %>%
  arrange(desc(total)) %>%
  slice_head(n=topK) %>%
  pull(block_id)

heat_dat <- all_weekly %>%
  filter(block_id %in% top_blocks) %>%
  group_by(week, block_id) %>%
  summarise(n_rows = sum(n_rows), .groups="drop")

heat_dat <- block_summary_weekly %>%
  group_by(week, block_id)
ggplot(heat_dat, aes(x=week, y=block_id, fill=total)) +
  geom_tile() +
  labs(title=paste0("Heatmap: Top ", topK, " blocks (ALL sources)"), x=NULL, y=NULL)


# =========================================================
# 3) TopK blocks 주별 시계열
# =========================================================
plot_ts <- all_weekly %>%
  filter(block_id %in% top_blocks)
plot_ts <- all_weekly %>% group_by(block_id, week) %>%
  summarise(total = sum(n_rows), .groups = "drop") %>%
  filter(block_id %in% top_blocks)
plot_ts
ggplot(plot_ts, aes(x = week, y = total, color = block_id)) +
  geom_line() +
  labs(title=paste0("Top ", topK, " blocks: weekly counts"), x=NULL, y="rows") +
  theme(legend.position = "none")


# =========================================================
# 5) 블록 위치 산점도
#    - daily 때는 원본 LBS_1로 계산했지만,
#      weekly 집계(lbs_blk_weekly)로도 동일하게 가능함
# =========================================================
block_summary_weekly <- all_weekly %>%
  group_by(block_id, lat_bin, lng_bin) %>%
  summarise(total = sum(n_rows), .groups="drop") %>%
  mutate(
    lat_center = (lat_bin + 0.5) * cell_lat,
    lng_center = (lng_bin + 0.5) * cell_lng
  ) %>%
  arrange(desc(total))

block_summary_weekly <- all_weekly %>%
  group_by(week, block_id, lat_bin, lng_bin) %>%
  summarise(total = sum(n_rows), .groups="drop") %>%
  mutate(
    lat_center = (lat_bin + 0.5) * cell_lat,
    lng_center = (lng_bin + 0.5) * cell_lng
  ) %>%
  arrange(desc(total)) %>%
  filter(lng_center<400, lat_center<100)

week_bin <- unique(block_summary_weekly$week)
for(i in seq_along(sort(week_bin))){
  p <- ggplot(
    block_summary_weekly %>% filter(week == sort(week_bin)[i]),
    aes(x = lng_bin, y = lat_bin, size = total)
  ) +
    geom_point(alpha = 0.6) +
    ggtitle(paste("Week:", sort(week_bin)[i]))
  
  print(p)
}

block_summary_weekly %>% filter(week == sort(week_bin)[i])


plot(block_summary_weekly$lng_bin, block_summary_weekly$lat_bin)







#####################
# input data 가공
#####################

# =========================================================
# block_summary_weekly  ->  (Y, W, meta) for mcmc_visits_moran_nb()
# - Y: T x S matrix (week x cell), entry = total (missing -> 0)
# - W: S x S sparse adjacency matrix (4-neighborhood on (lat_bin, lng_bin))
# - weeks are sorted ascending
# - cells are ordered by (lat_bin, lng_bin)
# =========================================================

library(dplyr)
library(data.table)
library(Matrix)

# -----------------------------
# 0) Keep only needed columns + type fixes
# -----------------------------
df <- block_summary_weekly %>%
  transmute(
    week      = as.Date(week),
    block_id  = as.character(block_id),
    lat_bin   = as.integer(lat_bin),
    lng_bin   = as.integer(lng_bin),
    total     = as.integer(total),
    lat_center = as.numeric(lat_center),
    lng_center = as.numeric(lng_center)
  )

# (optional) if duplicates exist within (week, block_id), aggregate
df <- df %>%
  group_by(week, block_id, lat_bin, lng_bin, lat_center, lng_center) %>%
  summarise(total = sum(total, na.rm = TRUE), .groups = "drop")

# -----------------------------
# 1) Define time index (T) and cell index (S)
# -----------------------------
weeks <- sort(unique(df$week))
Tn <- length(weeks)

cells <- df %>%
  distinct(block_id, lat_bin, lng_bin, lat_center, lng_center) %>%
  arrange(lat_bin, lng_bin)

S <- nrow(cells)

week_index  <- setNames(seq_len(Tn), as.character(weeks))
block_index <- setNames(seq_len(S), cells$block_id)

# -----------------------------
# 2) Build Y (T x S)  [missing -> 0]
# -----------------------------
df_idx <- df %>%
  mutate(
    t = week_index[as.character(week)],
    s = block_index[block_id]
  ) %>%
  select(t, s, total)

Y <- matrix(0L, nrow = Tn, ncol = S)
Y[cbind(df_idx$t, df_idx$s)] <- df_idx$total

# sanity checks
stopifnot(nrow(Y) == Tn, ncol(Y) == S)
if (any(is.na(Y))) stop("Y has NA; check indexing or duplicates.")

# -----------------------------
# 3) Build W (S x S) using 4-neighborhood on (lat_bin, lng_bin)
#    Neighbor rule: |lat_bin - lat_bin'| + |lng_bin - lng_bin'| = 1
#    We construct edges by shifting coordinates and matching.
# -----------------------------
cells_dt <- as.data.table(cells)
cells_dt[, s := .I]  # cell index 1..S

# helper: make directed edges (i -> j) for a given shift (dlat, dlng)
make_edges_shift <- function(dlat, dlng) {
  left  <- cells_dt[, .(lat_bin, lng_bin, i = s)]
  right <- cells_dt[, .(lat_bin = lat_bin + dlat,
                        lng_bin = lng_bin + dlng,
                        j = s)]
  # match left coords to shifted right coords
  edges <- merge(left, right, by = c("lat_bin", "lng_bin"), allow.cartesian = FALSE)
  edges[, .(i, j)]
}

e1 <- make_edges_shift( 1,  0)  # neighbor at (lat+1, lng)
e2 <- make_edges_shift(-1,  0)  # neighbor at (lat-1, lng)
e3 <- make_edges_shift( 0,  1)  # neighbor at (lat, lng+1)
e4 <- make_edges_shift( 0, -1)  # neighbor at (lat, lng-1)

edges <- rbindlist(list(e1, e2, e3, e4))
edges <- unique(edges)          # drop duplicates

# If you want W symmetric (recommended for CAR), enforce symmetry
if (TRUE) {
  edges_sym <- rbind(
    edges,
    edges[, .(i = j, j = i)]
  )
  edges_sym <- unique(edges_sym)
  edges <- edges_sym
}

# Build sparse adjacency W
W <- sparseMatrix(
  i = edges$i,
  j = edges$j,
  x = 1,
  dims = c(S, S)
)

# zero diagonal just in case
diag(W) <- 0

# (optional) confirm neighborhoods look reasonable
# summary(Matrix::rowSums(W))

# -----------------------------
# 4) Provide meta objects you’ll likely need later
# -----------------------------
meta <- list(
  weeks = weeks,             # length Tn
  cells = cells,             # S x (block_id, lat_bin, lng_bin, centers)
  T = Tn,
  S = S
)

# Now you have:
#   Y : Tn x S integer matrix
#   W : S x S sparse adjacency (Matrix)
#   meta$weeks, meta$cells for mapping back

# Example call (M must be built separately as Moran basis):
# fit <- mcmc_visits_moran_nb(Y = Y, M = M, W = W, n_iter=5000, burn=1000, thin=5)

# =========================================================
# Build Moran's basis matrix M from adjacency W (4-neighborhood)
# - Uses Moran operator:  P W P  where P = I - (1/S)11'
# - Computes top m eigenvectors (largest algebraic eigenvalues)
# - Output: M is S x m, columns orthonormal and mean-zero
# =========================================================

library(Matrix)
library(RSpectra)

S <- nrow(W)
stopifnot(ncol(W) == S)

# (1) Ensure symmetry (recommended)
W <- (W + t(W)) / 2
diag(W) <- 0

# (2) Choose Moran basis dimension m  (set as you want)
m <- 100
# (3) Define linear operator for A = P W P without forming dense P
#     P x = x - mean(x)
Aop <- function(x, args) {
  xc <- x - mean(x)            # P x
  y  <- as.numeric(args$W %*% xc)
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
  args = list(W = W)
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

m <- 40
# (3) Define linear operator for A = P W P without forming dense P
#     P x = x - mean(x)
Aop <- function(x, args) {
  xc <- x - mean(x)            # P x
  y  <- as.numeric(args$W %*% xc)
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
  args = list(W = W)
)

M <- eig$vectors              # S x m

# (5) Clean-up: enforce mean-zero and orthonormal columns (numerical stability)
M <- scale(M, center = TRUE, scale = FALSE)  # each column mean 0
M <- matrix(M, nrow = S, ncol = m)
sv <- svd(M)
M <- sv$u[, 1:m, drop = FALSE]   # S x m, orthonormal columns
M
