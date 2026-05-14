rm(list = ls())
library(dplyr)
library(lubridate)
library(tidyr)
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

