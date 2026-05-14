# ALBATRS — 패널·위치·결제 데이터 기반 상권분석 서비스

> **App, Location, Behavior Analytics, and Transaction Research System**
> Embrain × 연세대학교 데이터 경진대회 · 연세대학교 통계데이터사이언스학과 — 팀 사자 베이즈
> (박준영 / 윤현석 / 김동준 / 김상민)

예비 창업자가 "어디서, 누구를 대상으로 장사할까"를 결정할 수 있도록,
패널(설문)·앱·위치(LBS)·결제(PAY) 데이터를 통합해 통계 모델 기반 입지 분석을 제공하는 서비스입니다.

---

## 프로젝트 흐름

```
원본 데이터 (APP / LBS / PAY / 패널)
   └─▶ 01_preprocessing   데이터 필터링·방문 에피소드 정의·결제 위치 보간(MCMC)
        └─▶ 02_modeling   3-layered 베이지안 시공간 모델 (방문 → 결제 전환 → 결제 단가)
             └─▶ 03_service   Streamlit 웹앱: 페르소나 생성 → 유사 사용자 탐색 → 입지 추천
```

발표자료 기준 4단계 구성(`docs/최종발표자료_사자베이즈.pdf`)을 폴더 구조에 그대로 반영했습니다.

---

## 폴더 구조

| 경로 | 설명 |
| --- | --- |
| `docs/` | 최종 발표자료 |
| `data/raw/` | 원본 APP / LBS / PAY 데이터 *(비공개, git 제외)* |
| `data/processed/` | 전처리 산출물 *(대용량 git 제외, 인접 행렬만 추적)* |
| `01_preprocessing/` | EDA, 데이터 증강, 결제 위치 보간 |
| `01_preprocessing/location_interpolation/` | MCMC 기반 결제 위치 보간 모델 |
| `02_modeling/` | 3-layered 시공간 모델 적합 스크립트 |
| `02_modeling/stan/` | Stan 모델 정의 (`.stan`) |
| `02_modeling/src/` | C++ MCMC 소스 |
| `02_modeling/archive/` | 모델 개발 이전 버전 (ver1~5-1) |
| `03_service/` | Streamlit 입지 분석 웹앱 |
| `results/figures/` | 분석 그림 (heatmap, trace plot 등) |
| `results/tables/` | 모델 추정 결과 요약 테이블 |
| `results/models/` | 모델 적합 결과 객체 *(대용량 git 제외)* |

---

## 1. 데이터 전처리 (`01_preprocessing/`)

| 파일 | 역할 |
| --- | --- |
| `eda.R`, `eda_daily.R`, `eda_weekly.R` | LBS/APP/PAY 데이터 탐색 |
| `data_augmentation.R` | 결제 데이터 시공간 매칭 및 증강 |
| `location_interpolation/interpolation_model.R` | 결제 위치 보간 모델 정의 |
| `location_interpolation/interpolation_model.cpp` | 보간 모델 C++ 구현 |
| `location_interpolation/run_interpolation.R` | 보간 실행 스크립트 |

- LBS: 좌표 기반 서울시 필터링, 행정동·시간 기준 방문 에피소드 정의
- PAY: 결제 시각을 LBS 로그에 시공간 매칭, 미관측 위치는 정규분포 사전 기반 베이지안 시공간 모델로 보간

## 2. 모델링 (`02_modeling/`)

결제까지의 퍼널을 3개 layer로 모델링한 **3-layered spatio-temporal model**:

1. **방문 레이어** — `E_ts ~ NegBin`, Moran's basis 차원 축소 + AR(1)
2. **결제 전환 레이어** — `Y_ts | E_ts ~ Binomial`
3. **평균 단가 레이어** — `A_ts ~ LogNormal`

| 파일 | 역할 |
| --- | --- |
| `prepare_data.R` | 모델 입력 데이터 구성 |
| `fit_gu.R` | 구(區) 단위 모델 적합 |
| `fit_dong.R`, `fit_dong_2.R` | 행정동 단위 모델 적합 |
| `fit_amount.R` | 결제 단가 레이어 단독 적합 |
| `exposure_layer_mcmc.R` | 방문 레이어 MH-within-Gibbs MCMC |
| `stan/*.stan` | Stan 모델 정의 |

## 3. 서비스 (`03_service/`)

Streamlit 기반 입지 분석 웹앱. 자세한 코드 설명은 [`03_service/README.md`](03_service/README.md) 참고.

```bash
cd 03_service
pip install -r requirements.txt
streamlit run app.py
```

- 사업 설명 입력 → Gemini가 타겟 페르소나 생성
- 페르소나 기반 설문 응답(직접 입력 / LLM 자동 생성)
- 기존 패널 2,500명과 유사도 계산 → 유사 사용자의 방문·결제·전환율 Top 지역 분석
- Folium 지도 + Plotly 시계열 + Tableau 대시보드로 최적 입지 추천

---

## 실행 환경

- **R** — `cmdstanr`, `posterior`, `dplyr`, `lubridate`, `tidyr`, `Matrix`, `sf`, `ggplot2`
- **Python** — `03_service/requirements.txt` 참고

> R 스크립트는 **저장소 루트를 작업 디렉토리로** 실행해야 합니다 (`data/processed/...`, `02_modeling/stan/...` 상대경로 사용).

## 데이터 안내

원본 및 전처리 데이터는 용량과 비공개 정책상 저장소에 포함하지 않습니다.
데이터 출처·스키마·생성 경로는 [`data/README.md`](data/README.md)를 참고하세요.
