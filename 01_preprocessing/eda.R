rm(list = ls())

# 실행 전 작업 디렉토리를 저장소 루트로 설정하세요


APP_1 <- read.csv('YONSEI_20251215/APP/APP_data_1.csv')
LBS_1 <- read.csv('YONSEI_20251215/LBS/LBS_data_1.csv')
LBS_4 <- read.csv('YONSEI_20251215/LBS/LBS_data_4.csv')
PAY_1 <- read.csv('YONSEI_20251215/PAY/PAY_data_1.csv')

unique(APP_1$APP_NAME_N)
plot(LBS_1$place_lat, LBS_1$place_lng)


# 위치 데이터 분포 확인
# install.packages(c("sf", "geodata", "dplyr", "ggplot2"))
library(sf)
library(geodata)
library(dplyr)
library(ggplot2)


# 1) 한국 행정경계 다운로드 (GADM 기반)
kor3 <- geodata::gadm(country = "KOR", level = 3, path = tempdir())  # level=1: 시/도
kor3 <- st_as_sf(kor3)

# 2) 서울만 필터 (필드명이 환경마다 다를 수 있어 names(kor1)로 확인)
seoul <- kor3 %>% filter(NAME_1 == "Seoul")


# 3) (예시) 내 점 데이터: df에 lon, lat 컬럼이 있다고 가정
df <- data.frame(panel_id = LBS_1$panel_id, reg_time = LBS_1$reg_date, lon = LBS_1$place_lng, lat = LBS_1$place_lat)
pts <- st_as_sf(LBS_1, coords = c("place_lng", "place_lat"), crs = 4326)  # WGS84

# 4) 서울 안에 있는 점만 봤을 때
pts_in <- pts[st_within(pts, seoul, sparse = FALSE), ]

# 점이 있는 부분 bbox (약간 여유 margin 포함)
bb <- st_bbox(pts_in)

pad_x <- (bb$xmax - bb$xmin) * 0.05
pad_y <- (bb$ymax - bb$ymin) * 0.05

bb_pad <- c(
  bb$xmin - pad_x, bb$xmax + pad_x,
  bb$ymin - pad_y, bb$ymax + pad_y
)

# ggplot 객체
p <- ggplot() +
  geom_sf(data = seoul, fill = NA) +
  geom_sf(
    data = pts_in,
    size = 1,
    aes(text = paste0(
      "panel_id: ", panel_id, "<br>",
      "reg_time: ", format(reg_time, "%Y-%m-%d %H:%M:%S")
    ))
  ) +
  coord_sf(
    xlim = c(bb_pad["xmin"], bb_pad["xmax"]),
    ylim = c(bb_pad["ymin"], bb_pad["ymax"]),
    expand = FALSE
  ) +
  theme_minimal()

p




pts_1<-pts_in %>% filter(panel_id == "I0967800")
pts_1$place_event
bb <- st_bbox(pts_1)

pad_x <- (bb$xmax - bb$xmin) * 0.05
pad_y <- (bb$ymax - bb$ymin) * 0.05

bb_pad <- c(
  bb$xmin - pad_x, bb$xmax + pad_x,
  bb$ymin - pad_y, bb$ymax + pad_y
)

# ggplot 객체
p <- ggplot() +
  geom_sf(data = seoul, fill = NA) +
  geom_sf(
    data = pts_1,
    size = 1,
    aes(text = paste0(
      "panel_id: ", panel_id, "<br>",
      "reg_time: ", format(reg_time, "%Y-%m-%d %H:%M:%S")
    ))
  ) +
  coord_sf(
    xlim = c(bb_pad["xmin"], bb_pad["xmax"]),
    ylim = c(bb_pad["ymin"], bb_pad["ymax"]),
    expand = FALSE
  ) +
  theme_minimal()
p
pts_1


PAY_1[PAY_1$PANEL_ID == "I0967800" & PAY_1$SMS_REGISTRATION_DATE == 20230107,]
unique(PAY_1[PAY_1$PANEL_ID == "I0967800",]$SMS_REGISTRATION_DATE)


unique(LBS_1$place_event)
# 1 - enter
# 2 - out
# 3 - near

##########################################################################################
# LBS_1
# PAY_1
# 의 정보를 합쳐서 특정 시간대 이동과 결제 정보를 결합
# reg_time 합치고, panel_id 합친다.
##########################################################################################
pts <- st_as_sf(LBS_1, coords = c("place_lng", "place_lat"), crs = 4326)  # WGS84
# 서울 안에 있는 점만 봤을 때
pts_seoul <- st_filter(pts, seoul) 


PAY_1 <- PAY_1 %>%
  rename(
    panel_id = PANEL_ID
  )

ALL <- bind_rows(pts_seoul, PAY_1)

##########################################################################################
# 특정 panel_id의 특정 시점 동안의 위치 trajectory - 결제 정보가 있는 것과 없는 것 구분함
##########################################################################################
sort(table(ALL$panel_id), decreasing = T)

start_date <- as.Date("2023-10-10")
end_date   <- as.Date("2023-11-10")

ALL2 <- ALL %>%
  filter(panel_id == "A0003696") %>%
  mutate(
    reg_time = as.POSIXct(reg_time, tz = "Asia/Seoul"),
    date = as.Date(reg_time),
    approval_price_num = as.numeric(APPROVAL_PRICE)
  ) %>%
  filter(date >= start_date, date <= end_date) %>%      # ✅ 기간 필터
  group_by(panel_id, date) %>%
  mutate(
    pay_group = if_else(any(!is.na(approval_price_num)), "paid", "no_paid")
  ) %>%
  ungroup()
sum(ALL2$pay_group == 'no_paid')
sum(ALL2$pay_group == 'paid')



# paid, no_paid 비율
day_counts_all <- ALL2 %>%
  st_drop_geometry() %>%
  distinct(panel_id, date, pay_group) %>%
  count(pay_group, name = "n_days")
day_counts_all

dat <- ALL2 %>%
  arrange(reg_time)%>% 
  filter(!st_is_empty(geometry))

# paid/no_paid 별 trajectory(선) 만들기
daily_traj <- dat %>%
  group_by(date, pay_group) %>%   # 날짜별 + paid/no_paid 별로도 선을 나눌 거면 유지
  filter(n() >= 2) %>%            # 점 1개면 선 생성 불가
  summarise(
    geometry = st_cast(st_combine(geometry), "LINESTRING"),
    .groups = "drop"
  )

bb <- st_bbox(dat)
pad_x <- (bb$xmax - bb$xmin) * 0.05
pad_y <- (bb$ymax - bb$ymin) * 0.05

ggplot() +
  geom_sf(data = seoul, fill = NA) +
  geom_sf(data = daily_traj, aes(color = date, linetype = pay_group), linewidth = 0.6) +
  geom_sf(data = dat, aes(color = date, shape = pay_group), size = 0.7) +
  coord_sf(
    xlim = c(bb$xmin - pad_x, bb$xmax + pad_x),
    ylim = c(bb$ymin - pad_y, bb$ymax + pad_y),
    expand = FALSE
  ) +
  theme_minimal() +
  labs(
    title = "Daily trajectories (colored by date)",
    color = "Date",
    linetype = "Pay group",
    shape = "Pay group"
  )


ggplot() +
  geom_sf(data = seoul, fill = NA) +
  geom_sf(data = daily_traj, aes(linetype = pay_group), linewidth = 0.6) +
  geom_sf(data = dat, aes(shape = pay_group), size = 0.7) +
  coord_sf(
    xlim = c(bb$xmin - pad_x, bb$xmax + pad_x),
    ylim = c(bb$ymin - pad_y, bb$ymax + pad_y),
    expand = FALSE
  ) +
  facet_wrap(~ date) +
  theme_minimal()

unique(PAY_1$CATE_LEVEL3)


