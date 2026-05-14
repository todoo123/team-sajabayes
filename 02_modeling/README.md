# 모델링 파일 이해 가이드

이 문서는 `02_modeling/`의 R 스크립트와 Stan 모델을 처음 읽는 사람이 전체 구조와 방법론을 빠르게 이해할 수 있도록 정리한 가이드입니다.

## 전체 그림

이 단계는 전처리된 방문(LBS)·결제(PAY) 데이터를 입력받아,
**결제까지의 퍼널(Funnel)을 통계적으로 모델링**합니다.

```
방문 (Exposure)  ▶  결제 전환 (Conversion)  ▶  결제 단가 (Amount)
```

세 과정을 3개의 layer로 쌓은 **3-layered spatio-temporal model**로,
각 행정 구역(구/동)·시점별 지표를 베이지안 방식으로 추정하고
추정의 불확실성(신용구간)까지 함께 산출합니다.

전체 흐름은 다음과 같습니다.

```text
전처리 데이터 (data/processed/)
  -> prepare_data.R 로 E / Y / A 행렬 및 Stan 입력 구성
  -> fit_gu.R / fit_dong.R 로 구·동 단위 모델 적합 (cmdstanr)
  -> stan/*.stan 모델로 MCMC 샘플링
  -> results/ 에 추정 결과 및 요약 테이블 저장
```

## 모델 구조

`t` = 시점, `s` = 공간 단위(구 또는 동). 모든 지표는 `T x S` 행렬로 다룹니다.

### 1. 방문 레이어 (Exposure)

```
E_ts ~ NegBin(λ_ts, κ_E)
log λ_ts = x_ts' β_E + u_ts^E
```

- `E_ts` : t시점 s지역의 방문 횟수
- `κ_E` : negative binomial의 overdispersion parameter
- `u_ts^E` : 시공간적 특성 (아래 "공간/시간 구조" 참고)

### 2. 결제 전환 레이어 (Conversion)

```
Y_ts | E_ts ~ Binomial(E_ts, p_ts)
logit(p_ts) = z_ts' β_C + u_ts^C
```

- `Y_ts` : t시점 s지역의 결제 횟수
- `p_ts` : 방문 → 결제 전환 확률

### 3. 평균 단가 레이어 (Amount)

```
Ā_ts ~ LogNormal(μ_ts^A, σ_A²)
μ_ts^A = w_ts' β_A + u_ts^A
```

- `Ā_ts` : t시점 s지역의 평균 결제 단가(log)

### 공간/시간 구조 (모든 레이어 공통)

시공간 효과 `u`는 **Moran's basis `M`** 로 차원 축소한 뒤 AR(1)로 시간 의존성을 부여합니다.

```
u_t = M δ_t
δ_t = φ δ_{t-1} + η_t,   η_t ~ N(0, τ⁻¹ Q_M⁻¹),   |φ| < 1
Q_M = M' Q M,   Q = D - ρ W
```

- `W` : 지역 인접 행렬 (`data/processed/seoul_adj_matrix_*.csv`)
- `D` : 각 지역의 차수 대각 행렬
- δ만 샘플링하여 `u`를 복원 → 고차원 공간 효과를 효율적으로 추정

## 파일별 역할

### R 스크립트

| 파일 | 역할 |
| --- | --- |
| `prepare_data.R` | 전처리 데이터에서 `E`/`Y`/`Ā` 행렬, 인접 행렬, Stan 입력 리스트 구성 |
| `fit_gu.R` | **구(區)** 단위 3-layer 모델 적합 |
| `fit_dong.R` | **행정동** 단위 모델 적합 (구 단위 집계) |
| `fit_dong_2.R` | 행정동 단위 모델 적합 — 일자별 집계·PPC 포함 최신 버전 |
| `fit_amount.R` | 결제 단가 레이어만 분리해 단독 적합 (`amount_layer_only.stan`) |
| `exposure_layer_mcmc.R` | 방문 레이어 전용 MH-within-Gibbs MCMC (순수 R 구현) |

> `fit_gu.R` / `fit_dong.R` / `fit_dong_2.R` 는 모두
> `(1) 인접 행렬 추출 → (2) E/Y/A 집계 → (3) Stan 데이터 세팅 → (4) 적합 → (5) 결과 저장`
> 의 동일한 5단계 흐름을 가집니다.

### Stan 모델 (`stan/`)

| 파일 | 모델 |
| --- | --- |
| `exposure_conversion_amount_layer.stan` | **3-layer 전체 모델** (방문 + 전환 + 단가) |
| `exposure_conversion_layer.stan` | 방문 + 전환 2-layer 모델 |
| `exposure_layer.stan` | 방문 레이어 단독 |
| `amount_layer_only.stan` | 결제 단가 레이어 단독 |
| `total_field_only.stan` | 분해 없이 총 결제 금액을 직접 모델링하는 비교용 모델 |

행 우선(row-major) 인덱싱 규약 `n = (t-1)*S + s` 를 공통으로 사용합니다.

### C++ 소스 (`src/`)

| 파일 | 역할 |
| --- | --- |
| `exposure_layer.cpp` | `exposure_layer_mcmc.R`의 RcppArmadillo 고속 버전 |

### 이전 버전 (`archive/`)

`embrane_model_ver1~5-1.R`, `embrane_data_modeling_ver1~5.pdf` —
모델 개발 과정의 이전 버전. 현재 파이프라인에서는 사용하지 않습니다.

## 실행 방법

R 스크립트는 **저장소 루트를 작업 디렉토리로** 실행합니다 (상대경로 `data/processed/...`, `02_modeling/stan/...` 사용).

```r
# 1) 데이터 준비
source("02_modeling/prepare_data.R")

# 2) 모델 적합 (예: 구 단위)
source("02_modeling/fit_gu.R")
```

- Stan 모델은 `cmdstanr`로 컴파일·샘플링합니다. 최초 실행 시 `.stan` 파일이 같은 폴더에 바이너리로 컴파일됩니다 (`.gitignore` 처리됨).
- `cmdstanr`, CmdStan 설치가 선행되어야 합니다.

## 필요한 R 패키지

```text
cmdstanr      # Stan 모델 컴파일 / 샘플링
posterior     # 사후 표본 처리
dplyr, lubridate, tidyr   # 데이터 집계
Matrix        # 희소 행렬 (인접 행렬, Q_M)
Rcpp, RcppArmadillo       # exposure_layer.cpp 사용 시
```

## 산출물

| 위치 | 내용 |
| --- | --- |
| `results/models/` | 모델 적합 결과 객체 (`*.rData`) — 대용량, git 제외 |
| `results/tables/` | 추정 결과 요약 (`final_result.csv`, `dong_summary_df.csv`, `ppc_result.csv` 등) |
| `results/figures/` | trace plot, posterior heatmap 등 |

요약 테이블에는 각 지역·시점별 `lambda`(방문 강도), `p`(전환 확률), `muA_amount`(결제 단가)의
사후 평균과 신용구간이 담겨 있으며, `03_service/` 웹앱이 이를 시계열 그래프로 활용합니다.

## 모델 진단

- **재현 정확도** — 실제값 대비 추정값 R²: 방문 0.968 / 결제 전환 0.958 / 결제 단가 0.712
- **잔차 공간 상관성** — 레이어별 잔차 Moran's I 의 구별 평균값(절댓값)이 0.06 수준으로,
  모델이 공간적 상관성을 충분히 흡수했음을 확인

## 주의할 점

- 세 `fit_*.R`는 입력 데이터(`data/processed/`)와 인접 행렬이 있어야 동작합니다. 해당 데이터는 `.gitignore`로 제외되어 있습니다 (`data/README.md` 참고).
- Stan 데이터 리스트(`stan_data`)는 `prepare_data.R` 또는 각 `fit_*.R` 내부에서 구성되며, `fit_amount.R`는 기존 `stan_data`에서 amount 관련 항목만 분리해 사용합니다.
- `0 <= Y <= E` 제약(결제 횟수 ≤ 방문 횟수)을 각 스크립트가 적합 전에 검사합니다.
- `exposure_layer_mcmc.R`의 순수 R MCMC는 느리므로, 대규모 데이터에는 `src/exposure_layer.cpp`의 Rcpp 버전 사용을 권장합니다.
- `archive/`의 스크립트는 옛 경로·옛 모델 구조를 따르므로 현재 데이터로 바로 실행되지 않을 수 있습니다.
