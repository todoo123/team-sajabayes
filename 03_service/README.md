# Python 파일 이해 가이드

이 문서는 `app.py`, `llm_service.py`, `survey_data.py`를 처음 읽는 사람이 전체 구조를 빠르게 이해할 수 있도록 정리한 가이드입니다.

## 전체 그림

이 프로젝트는 Streamlit 기반의 입지 분석 웹앱입니다.

사용자가 사업 설명을 입력하면 Gemini가 타겟 고객 페르소나를 만들고, 선택된 페르소나에 맞춰 설문 응답을 직접 입력하거나 LLM으로 자동 생성합니다. 이후 기존 응답자 데이터와 유사도를 계산하여 비슷한 사용자를 찾고, 그 사용자의 방문/결제/전환율 데이터를 기반으로 유망 지역을 보여줍니다.

전체 흐름은 다음과 같습니다.

```text
사용자 입력
  -> app.py
  -> llm_service.py로 페르소나/설문 응답 생성
  -> survey_data.py로 응답 벡터화 및 유사 사용자 탐색
  -> survey_data.py로 지역 방문/결제/전환율 분석
  -> app.py에서 표, 지도, 그래프, Tableau 화면 표시
```

## 파일별 역할

### 1. app.py

`app.py`는 Streamlit 앱의 진입점입니다. 화면 구성, 버튼 클릭 처리, 세션 상태 관리, 분석 결과 표시를 담당합니다.

주요 역할은 다음과 같습니다.

- Streamlit 페이지 설정
- Gemini API 키 설정
- 사용자 진행 단계 관리
- 사업 설명 입력 화면
- 페르소나 선택 화면
- 설문 응답 화면
- 분석 결과 화면
- 유사 사용자 결과 표시
- 지역 Top 5 표 표시
- Folium 지도 표시
- Plotly 시계열 그래프 표시
- Tableau Public 화면 임베드

앱은 `st.session_state.step` 값에 따라 화면을 바꿉니다.

```text
business
  -> persona_select
  -> survey
  -> result
```

각 단계의 의미는 다음과 같습니다.

| 단계 | 의미 |
| --- | --- |
| `business` | 사업 설명 입력 |
| `persona_select` | LLM이 만든 페르소나 또는 직접 입력 페르소나 선택 |
| `survey` | 설문 응답 진행 |
| `result` | 유사 사용자 및 지역 분석 결과 출력 |

주의할 점:

- 현재 `DEBUG_MODE = True`로 되어 있으면 앱이 처음부터 `result` 단계로 시작합니다.
- 실제 서비스 흐름을 보려면 `DEBUG_MODE`를 `False`로 바꿔야 합니다.
- `app.py`는 직접 데이터를 계산하기보다, 대부분의 계산을 `survey_data.py` 함수에 맡깁니다.

### 2. llm_service.py

`llm_service.py`는 Gemini API와 통신하는 파일입니다.

주요 역할은 다음과 같습니다.

- Gemini 클라이언트 생성
- 설문 문항 정보를 LLM 프롬프트에 넣기 좋은 텍스트로 변환
- 사업 설명을 기반으로 페르소나 생성
- 페르소나를 기반으로 설문 응답 생성
- Gemini 응답에서 JSON 텍스트 추출 및 파싱

주요 함수는 다음과 같습니다.

| 함수 | 역할 |
| --- | --- |
| `init_gemini(api_key)` | Gemini 클라이언트 생성 |
| `get_survey_context()` | 설문 문항과 선택지를 텍스트로 변환 |
| `extract_text(response)` | Gemini 응답 객체에서 텍스트만 추출 |
| `generate_personas(client, business_description, count=3)` | 사업 설명으로 페르소나 생성 |
| `generate_survey_responses(client, persona)` | 페르소나로 설문 응답 JSON 생성 |
| `test_connection(client)` | Gemini 연결 테스트 |

LLM 출력은 JSON 형식이어야 하므로, 코드에서 마크다운 코드블록을 제거한 뒤 `json.loads()`로 파싱합니다.

주의할 점:

- 모델명은 `MODEL_NAME = "gemini-3-flash-preview"`에 정의되어 있습니다.
- Gemini API 키는 앱 실행 시 `st.secrets["GEMINI_API_KEY"]` 또는 화면 입력값으로 전달됩니다.
- `llm_service.py`를 단독 실행하는 테스트 코드는 있지만, 현재 `api_key = "실제 API 키로 교체하세요"`처럼 하드코딩된 placeholder가 있습니다.

### 3. survey_data.py

`survey_data.py`는 데이터 로드, 응답 벡터 변환, 유사도 계산, 지역 분석을 담당하는 핵심 분석 모듈입니다.

주요 역할은 다음과 같습니다.

- 설문 문항 JSON 로드
- 기존 사용자 응답 JSON 로드
- 방문/결제/지역 좌표 CSV 로드
- 신규 사용자 응답을 X벡터로 변환
- 기존 사용자와 신규 사용자 간 유사도 계산
- 유사 사용자 Top N 추출
- 유사 사용자의 방문/결제/전환율 Top 지역 계산
- 지도 마커 데이터 생성
- 지역별 모델 파라미터 시계열 데이터 반환

주요 데이터 로드 함수는 다음과 같습니다.

| 함수 | 읽는 파일 |
| --- | --- |
| `load_items()` | `01_item.json` |
| `load_responses()` | `01_response.json` |
| `load_location_data()` | `98_gu_dong_location.csv` |
| `load_pay_data()` | `98_gu_dong_pay.csv` |
| `load_region_data()` | `98_gu_region.csv` |
| `load_dong_region_data()` | `98_dong_region.csv` |
| `load_modeling_data()` | `98_modeling_value.csv` |

응답 분석 관련 주요 함수는 다음과 같습니다.

| 함수 | 역할 |
| --- | --- |
| `responses_dict_to_xvector(responses_dict)` | 설문 응답 딕셔너리를 X벡터로 변환 |
| `get_dimension_mapping()` | 문항별 벡터 구간 정보 생성 |
| `calculate_similarity(xvector_a, xvector_b)` | 두 응답 벡터 간 평균 유사도 계산 |
| `find_similar_users(new_user_xvector, top_percent, min_similarity)` | 유사 사용자 목록 반환 |
| `get_user_responses_display(user_responses)` | X벡터를 사람이 읽을 수 있는 응답으로 변환 |

지역 분석 관련 주요 함수는 다음과 같습니다.

| 함수 | 역할 |
| --- | --- |
| `get_available_months()` | 조회 가능한 월 목록 반환 |
| `get_top_visited_dong()` | 방문 횟수 Top 지역 반환 |
| `get_top_pay_dong()` | 결제 금액 Top 지역 반환 |
| `get_top_conversion_dong()` | 결제 전환율 Top 지역 반환 |
| `get_top_dong_union_list()` | 방문/결제/전환율 Top 지역 합집합 반환 |
| `get_map_markers_data()` | 지도에 찍을 마커 데이터 생성 |
| `get_parameter_timeseries()` | 지역별 시계열 파라미터 반환 |

## 데이터 파일 의존성

세 Python 파일만으로는 앱이 완전히 동작하지 않습니다. 아래 파일들이 같은 `Module` 폴더 안에 있어야 합니다.

| 파일 | 용도 |
| --- | --- |
| `01_item.json` | 설문 문항, 선택지, 인코딩 방식 |
| `01_response.json` | 기존 사용자 2,500명의 응답 벡터 |
| `98_gu_dong_location.csv` | 사용자별 월별 방문 데이터 |
| `98_gu_dong_pay.csv` | 사용자별 월별 결제 데이터 |
| `98_gu_region.csv` | 구 단위 대표 좌표 |
| `98_dong_region.csv` | 동 단위 대표 좌표 |
| `98_modeling_value.csv` | 지역별 모델 파라미터 시계열 |
| `.streamlit/secrets.toml` | Gemini API 키 저장용 파일 |

## 실행 방법

터미널에서 다음 명령어를 실행합니다.

```bash
cd /your/path/to/file
streamlit run app.py
```

실행 후 브라우저에서 Streamlit 주소로 접속합니다. 일반적으로 다음 주소를 사용합니다.

```text
http://localhost:8501
```

## 필요한 Python 패키지

현재 코드에서 사용하는 주요 외부 패키지는 다음과 같습니다.

```text
streamlit
pandas
folium
streamlit-folium
plotly
google-genai
```

새 환경에서 실행한다면 다음과 같이 설치할 수 있습니다.

```bash
pip install streamlit pandas folium streamlit-folium plotly google-genai
```

## Gemini API 키 설정

앱은 먼저 Streamlit secrets에서 `GEMINI_API_KEY`를 찾습니다.

권장 위치:

```text
Module/.streamlit/secrets.toml
```

예시:

```toml
GEMINI_API_KEY = "your-api-key"
```

키가 없으면 앱 화면에서 직접 입력할 수 있습니다.

## 분석 로직 이해하기

### 1. 설문 응답을 벡터로 변환

사용자 응답은 처음에는 다음과 같은 딕셔너리 형태입니다.

```python
{
    "X0001": 2,
    "X0002": 4,
    "A0001": [1, 2, 3],
    "E0016": [1, 4, 7]
}
```

`responses_dict_to_xvector()`는 이 응답을 기존 사용자 응답과 비교 가능한 숫자 벡터로 바꿉니다.

문항 유형에 따라 변환 방식이 다릅니다.

| 문항 유형 | 변환 방식 |
| --- | --- |
| `single` | 값 그대로 또는 one-hot |
| `multiple` | 선택한 항목을 1, 선택하지 않은 항목을 0 |
| `ranking` | 순위에 따라 높은 점수 부여 |

### 2. 기존 사용자와 유사도 계산

`find_similar_users()`는 기존 사용자 2,500명과 신규 사용자 벡터를 비교합니다.

기본 흐름은 다음과 같습니다.

```text
신규 사용자 응답
  -> X벡터 변환
  -> 기존 사용자 응답 벡터와 유사도 계산
  -> 유사도 높은 순 정렬
  -> 상위 5% 추출
  -> 유사도 0.5 이상만 필터링
```

`app.py`에서는 다음 조건을 사용합니다.

```python
top_percent=0.05
min_similarity=0.5
```

즉, 전체 2,500명 중 상위 5%인 125명 안에서 유사도 0.5 이상인 사용자를 최종 유사 사용자로 사용합니다.

### 3. 유사 사용자의 지역 행동 분석

유사 사용자 ID 목록을 만든 뒤, 방문/결제 데이터에서 해당 사용자들의 활동만 필터링합니다.

그 다음 다음 지표를 계산합니다.

| 지표 | 계산 기준 |
| --- | --- |
| 방문 횟수 Top 5 | `monthly_visit_count` 합계 |
| 결제 금액 Top 5 | `monthly_total_amount` 합계 |
| 결제 전환율 Top 5 | 결제 횟수 / 방문 횟수 |

### 4. 시계열 그래프

`98_modeling_value.csv`에서 다음 파라미터를 가져와 Plotly 그래프로 표시합니다.

| 그래프 | parameter 값 |
| --- | --- |
| 방문 강도 | `lambda` |
| 결제 금액 | `muA_amount` |
| 전환 확률 | `p` |

각 그래프는 평균값 `mean`과 신뢰구간처럼 보이는 `low`, `high` 값을 함께 표시합니다.

## 처음 읽을 때 추천 순서

처음 코드를 읽는다면 다음 순서가 가장 이해하기 쉽습니다.

1. `app.py` 상단의 import와 session_state 초기화 확인
2. `app.py`의 `business`, `persona_select`, `survey`, `result` 흐름 확인
3. `llm_service.py`에서 LLM 프롬프트 생성 방식 확인
4. `survey_data.py`의 `responses_dict_to_xvector()` 확인
5. `survey_data.py`의 `find_similar_users()` 확인
6. `survey_data.py`의 Top 지역 계산 함수 확인
7. `app.py` 결과 탭 UI 확인

## 수정할 때 자주 보는 위치

| 하고 싶은 일 | 볼 파일/함수 |
| --- | --- |
| 화면 문구 변경 | `app.py` |
| 앱 단계 흐름 변경 | `app.py`의 `st.session_state.step` 관련 코드 |
| LLM 프롬프트 변경 | `llm_service.py`의 `generate_personas()`, `generate_survey_responses()` |
| Gemini 모델 변경 | `llm_service.py`의 `MODEL_NAME` |
| 설문 문항 변경 | `01_item.json` |
| 응답 벡터 변환 방식 변경 | `survey_data.py`의 `responses_dict_to_xvector()` |
| 유사도 계산 방식 변경 | `survey_data.py`의 `calculate_similarity()` |
| 유사 사용자 조건 변경 | `app.py`의 `find_similar_users()` 호출부 |
| 지역 Top N 기준 변경 | `survey_data.py`의 `get_top_visited_dong()`, `get_top_pay_dong()`, `get_top_conversion_dong()` |
| 지도 마커 색상 변경 | `survey_data.py`의 `get_marker_color()` |
| Tableau 링크 변경 | `app.py`의 `TABLEAU_URL_1`, `TABLEAU_URL_2` |

## 주의할 점

- `app.py`의 `DEBUG_MODE`가 `True`이면 실제 시작 화면이 아니라 디버그용 결과 화면으로 바로 이동합니다.
- `.streamlit/secrets.toml`에는 API 키가 들어갈 수 있으므로 외부 공유 시 주의해야 합니다.
- `survey_data.py`는 import될 때 `SURVEY_ITEMS`와 `EXISTING_RESPONSES`를 즉시 로드합니다. 필요한 JSON 파일이 없으면 import 단계에서 오류가 납니다.
- `find_similar_users()`는 호출할 때마다 `01_response.json`을 다시 읽습니다.
- CSV 파일 경로는 모두 `survey_data.py` 기준으로 같은 폴더 안에 있다고 가정합니다.
- `math`와 일부 import/function은 현재 코드에서 직접 사용되지 않을 수 있습니다.

