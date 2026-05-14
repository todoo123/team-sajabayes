# 데이터 안내

원본 데이터와 대용량 전처리 산출물은 용량 제한 및 비공개 정책상 저장소에 포함하지 않습니다.
(`.gitignore`로 제외 — 인접 행렬 `seoul_adj_matrix_*.csv`만 추적)

## 디렉토리

| 경로 | 내용 |
| --- | --- |
| `data/raw/APP/` | 앱 사용 로그 데이터 |
| `data/raw/LBS/` | 위치(LBS) 로그 데이터 (`LBS_data_1~36.csv`) |
| `data/raw/PAY/` | 결제(PAY) 데이터 |
| `data/processed/` | 전처리 산출물 (아래 참고) |

## 주요 전처리 산출물 (`data/processed/`)

| 파일 | 설명 | 생성 스크립트 |
| --- | --- | --- |
| `lbs_visit_summary_final.csv` | 방문 에피소드 단위 집계 | `01_preprocessing/eda*.R` |
| `pay_final.csv`, `pay_final_processed.csv` | 시공간 매칭된 결제 데이터 | `01_preprocessing/data_augmentation.R` |
| `pay_path_inter_interpolated.csv` | 위치 보간 입력 | `01_preprocessing/data_augmentation.R` |
| `interpolated_with_assigned_cells.csv` | 위치 보간 결과 | `01_preprocessing/location_interpolation/run_interpolation.R` |
| `gld.pay_daily_summary.csv` | 일 단위 결제 집계 | 모델 입력 |
| `seoul_adj_matrix_1.csv` | 서울시 **구** 인접 행렬 (W) — *추적됨* | — |
| `seoul_adj_matrix_2.csv` | 서울시 **행정동** 인접 행렬 (W) — *추적됨* | — |

## 데이터 획득

원본 데이터는 Embrain × 연세대학교 데이터 경진대회를 통해 제공받았습니다.
재현이 필요한 경우 데이터를 `data/raw/`에 위치시킨 뒤
`01_preprocessing/` → `02_modeling/` 순서로 스크립트를 실행하세요.
