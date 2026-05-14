library(dplyr)
library(lubridate)
library(tidyr)
library(ggplot2)

# -----------------------------
# 설정: 블록 크기(도 단위)
# -----------------------------
cell_lat <- 0.01
cell_lng <- 0.01

# 시간 파싱 (microsecond가 있어도 처리)
lbs_blk_daily <- LBS_1 %>%
  mutate(
    reg_time = suppressWarnings(ymd_hms(reg_date, tz="Asia/Seoul"))
  ) %>%
  mutate(
    # ymd_hms가 microsecond 때문에 NA 나오면 아래로 재시도
    reg_time = if_else(
      is.na(reg_time),
      as.POSIXct(reg_date, tz="Asia/Seoul", format="%Y-%m-%d %H:%M:%OS"),
      reg_time
    ),
    day = as.Date(reg_time, tz="Asia/Seoul"),
    # 격자 index (정수)
    lat_bin = floor(place_lat / cell_lat),
    lng_bin = floor(place_lng / cell_lng),
    # 블록 ID
    block_id = paste0("lat", lat_bin, "_lng", lng_bin)
  ) %>%
  filter(!is.na(day), !is.na(place_lat), !is.na(place_lng)) %>%
  count(day, block_id, lat_bin, lng_bin, name = "n_rows") %>%
  arrange(day, desc(n_rows))

# 결과 확인
print(head(lbs_blk_daily, 20))
print(head(lbs_blk_weekly, 20))

daily_total <- lbs_blk_daily %>%
  group_by(day) %>%
  summarise(total_rows = sum(n_rows), .groups="drop")

ggplot(daily_total, aes(x = day, y = total_rows)) +
  geom_line() +
  geom_point() +
  labs(title="Daily total rows", x=NULL, y="rows")


topK <- 20
top_blocks <- lbs_blk_daily %>%
  group_by(block_id) %>%
  summarise(total = sum(n_rows), .groups="drop") %>%
  arrange(desc(total)) %>%
  slice_head(n = topK) %>%
  pull(block_id)

plot_ts <- lbs_blk_daily %>%
  filter(block_id %in% top_blocks)

ggplot(plot_ts, aes(x = day, y = n_rows, color = block_id)) +
  geom_line() +
  labs(title=paste0("Top ", topK, " blocks: daily counts"), x=NULL, y="rows") +
  theme(legend.position = "none")


heat_dat <- lbs_blk_daily %>%
  filter(block_id %in% top_blocks)

ggplot(heat_dat, aes(x = day, y = block_id, fill = n_rows)) +
  geom_tile() +
  labs(title=paste0("Heatmap: Top ", topK, " blocks"), x=NULL, y=NULL)


block_summary <- LBS_1 %>%
  mutate(
    reg_time = suppressWarnings(ymd_hms(reg_date, tz="Asia/Seoul")),
    reg_time = if_else(
      is.na(reg_time),
      as.POSIXct(reg_date, tz="Asia/Seoul", format="%Y-%m-%d %H:%M:%OS"),
      reg_time
    ),
    day = as.Date(reg_time, tz="Asia/Seoul"),
    lat_bin = floor(place_lat / cell_lat),
    lng_bin = floor(place_lng / cell_lng),
    block_id = paste0("lat", lat_bin, "_lng", lng_bin)
  ) %>%
  filter(!is.na(day)) %>%
  group_by(block_id, lat_bin, lng_bin) %>%
  summarise(
    total = n(),
    lat_center = (lat_bin + 0.5) * cell_lat,
    lng_center = (lng_bin + 0.5) * cell_lng,
    .groups="drop"
  ) %>%
  arrange(desc(total)) %>%
  slice_head(n = 200)

ggplot(block_summary, aes(x = lng_center, y = lat_center, size = total)) +
  geom_point(alpha = 0.6) +
  labs(title="Top blocks (by total rows)", x="lng", y="lat")
