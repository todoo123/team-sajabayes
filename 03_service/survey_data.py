import json
import os
import math
import pandas as pd

# JSON 파일 경로 설정
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
ITEMS_FILE = os.path.join(BASE_DIR, "01_item.json")
RESPONSES_FILE = os.path.join(BASE_DIR, "01_response.json")
LOCATION_FILE = os.path.join(BASE_DIR, "98_gu_dong_location.csv")
PAY_FILE = os.path.join(BASE_DIR, "98_gu_dong_pay.csv")
REGION_FILE = os.path.join(BASE_DIR, "98_gu_region.csv")
DONG_REGION_FILE = os.path.join(BASE_DIR, "98_dong_region.csv")
MODELING_FILE = os.path.join(BASE_DIR, "98_modeling_value.csv")

# ============================================
# 블록 1: 데이터 로드
# ============================================

def load_items():
    """01_item.json에서 문항 데이터 로드"""
    with open(ITEMS_FILE, "r", encoding="utf-8") as f:
        return json.load(f)


def load_responses():
    """01_response.json에서 기존 사용자 응답 로드"""
    with open(RESPONSES_FILE, "r", encoding="utf-8") as f:
        return json.load(f)


def load_location_data():
    """지역 방문 데이터 로드"""
    return pd.read_csv(LOCATION_FILE)


def load_pay_data():
    """지역 결제 데이터 로드"""
    return pd.read_csv(PAY_FILE)


def load_region_data():
    """구별 대표 좌표 데이터 로드"""
    return pd.read_csv(REGION_FILE)


def load_dong_region_data():
    """동별 좌표 데이터 로드"""
    return pd.read_csv(DONG_REGION_FILE)

def load_modeling_data():
    """모델링 파라미터 데이터 로드"""
    return pd.read_csv(MODELING_FILE)

def get_parameter_timeseries(adm_gu, adm_nm, start_month, end_month, parameter):
    """
    특정 구_동의 파라미터 시계열 데이터 반환 (시작 ~ 끝 구간)
    
    Args:
        adm_gu: 구 이름
        adm_nm: 동 이름
        start_month: 시작 월 (예: "2023-01") 또는 "전체 기간"
        end_month: 끝 월 (예: "2023-06") 또는 "전체 기간"
        parameter: 파라미터 종류 ("lambda", "muA_amount", "p")
    
    Returns:
        DataFrame: month, mean, low, high 컬럼
    """
    df = load_modeling_data()
    
    # 해당 구_동, 파라미터 필터링
    filtered = df[
        (df["ADM_GU"] == adm_gu) &
        (df["ADM_NM"] == adm_nm) &
        (df["parameter"] == parameter)
    ].copy()
    
    if filtered.empty:
        return pd.DataFrame()
    
    # 월 정렬
    filtered = filtered.sort_values("month")
    
    # 전체 기간이면 그대로 반환
    if start_month == "전체 기간" or end_month == "전체 기간":
        return filtered[["month", "mean", "low", "high"]]
    
    # 시작 ~ 끝 구간 필터링
    result = filtered[
        (filtered["month"] >= start_month) &
        (filtered["month"] <= end_month)
    ]
    
    if result.empty:
        return pd.DataFrame()
    
    return result[["month", "mean", "low", "high"]]


def get_available_months(include_all=False):
    """
    사용 가능한 월 목록 반환
    
    Args:
        include_all: "전체 기간" 옵션 포함 여부
    
    Returns:
        list: 월 목록
    """
    df = load_location_data()
    months = sorted(df["visit_month"].unique())
    
    if include_all:
        return ["전체 기간"] + months
    return months

def get_gu_coordinates():
    """
    구별 대표 좌표 딕셔너리 반환
    
    Returns:
        dict: {"강남구": (37.5172, 127.0473), ...}
    """
    df = load_region_data()
    return {
        row["ADM_GU"]: (row["ref_lat"], row["ref_lng"]) 
        for _, row in df.iterrows()
    }

def get_top_gu_sets(panel_ids, month):
    """
    각 분야별 Top 10 구 집합 반환
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        month: 선택된 월 또는 "전체 기간"
    
    Returns:
        dict: {
            "visit": {"강남구", "서초구", ...},
            "pay": {"강남구", "중구", ...},
            "conversion": {"서초구", "송파구", ...}
        }
    """
    visit_df = get_top_visited_gu(panel_ids, month, top_n=10)
    pay_df = get_top_pay_gu(panel_ids, month, top_n=10)
    conversion_df = get_top_conversion_gu(panel_ids, month, top_n=10)
    
    return {
        "visit": set(visit_df["ADM_GU"].tolist()) if not visit_df.empty else set(),
        "pay": set(pay_df["ADM_GU"].tolist()) if not pay_df.empty else set(),
        "conversion": set(conversion_df["ADM_GU"].tolist()) if not conversion_df.empty else set(),
    }

def get_top_visited_dong(panel_ids, start_month, end_month, top_n=5):
    """
    유사 사용자들의 구_동별 방문 횟수 Top N
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월 (예: "2023-01") 또는 "전체 기간"
        end_month: 끝 월 (예: "2023-06") 또는 "전체 기간"
        top_n: 상위 N개 (기본값 5)
    
    Returns:
        DataFrame: 순위, 구_동, 총 방문 횟수
    """
    df = load_location_data()
    
    # 유사 사용자 필터링
    filtered = df[df["panel_id"].isin(panel_ids)].copy()
    
    # 기간 필터링 (전체 기간이 아닌 경우)
    if start_month != "전체 기간" and end_month != "전체 기간":
        filtered = filtered[
            (filtered["visit_month"] >= start_month) &
            (filtered["visit_month"] <= end_month)
        ]
    
    if filtered.empty:
        return pd.DataFrame()
    
    # 구_동별 방문 횟수 집계
    dong_visits = (
        filtered
        .groupby(["ADM_GU", "ADM_NM"])["monthly_visit_count"]
        .sum()
        .reset_index()
    )
    
    # 구_동 컬럼 생성
    dong_visits["구_동"] = dong_visits["ADM_GU"] + "_" + dong_visits["ADM_NM"]
    dong_visits = dong_visits.rename(columns={"monthly_visit_count": "총 방문 횟수"})
    dong_visits = dong_visits.sort_values("총 방문 횟수", ascending=False).head(top_n)
    
    # 순위 추가
    dong_visits = dong_visits.reset_index(drop=True)
    dong_visits.insert(0, "순위", range(1, len(dong_visits) + 1))
    
    return dong_visits[["순위", "구_동", "총 방문 횟수"]]



def get_top_pay_dong(panel_ids, start_month, end_month, top_n=5):
    """
    유사 사용자들의 구_동별 결제 금액 Top N
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월
        end_month: 끝 월
        top_n: 상위 N개 (기본값 5)
    
    Returns:
        DataFrame: 순위, 구_동, 총 결제 금액
    """
    df = load_pay_data()
    
    # 유사 사용자 필터링
    filtered = df[df["panel_id"].isin(panel_ids)].copy()
    
    # 기간 필터링
    if start_month != "전체 기간" and end_month != "전체 기간":
        filtered = filtered[
            (filtered["pay_month"] >= start_month) &
            (filtered["pay_month"] <= end_month)
        ]
    
    if filtered.empty:
        return pd.DataFrame()
    
    # 구_동별 결제 금액 집계
    dong_pays = (
        filtered
        .groupby(["ADM_GU", "ADM_NM"])["monthly_total_amount"]
        .sum()
        .reset_index()
    )
    
    # 구_동 컬럼 생성
    dong_pays["구_동"] = dong_pays["ADM_GU"] + "_" + dong_pays["ADM_NM"]
    dong_pays = dong_pays.rename(columns={"monthly_total_amount": "총 결제 금액"})
    dong_pays = dong_pays.sort_values("총 결제 금액", ascending=False).head(top_n)
    
    # 순위 추가
    dong_pays = dong_pays.reset_index(drop=True)
    dong_pays.insert(0, "순위", range(1, len(dong_pays) + 1))
    
    # 금액 포맷팅 (천 단위 콤마)
    dong_pays["총 결제 금액"] = dong_pays["총 결제 금액"].apply(lambda x: f"{int(x):,}")
    
    return dong_pays[["순위", "구_동", "총 결제 금액"]]


def get_top_conversion_dong(panel_ids, start_month, end_month, top_n=5):
    """
    유사 사용자들의 구_동별 결제 전환율 Top N
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월
        end_month: 끝 월
        top_n: 상위 N개 (기본값 5)
    
    Returns:
        DataFrame: 순위, 구_동, 전환율
    """
    # 방문 데이터 집계
    df_visit = load_location_data()
    visit_filtered = df_visit[df_visit["panel_id"].isin(panel_ids)].copy()
    
    if start_month != "전체 기간" and end_month != "전체 기간":
        visit_filtered = visit_filtered[
            (visit_filtered["visit_month"] >= start_month) &
            (visit_filtered["visit_month"] <= end_month)
        ]
    
    if visit_filtered.empty:
        return pd.DataFrame()
    
    visit_agg = (
        visit_filtered
        .groupby(["ADM_GU", "ADM_NM"])["monthly_visit_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_visit_count": "방문 횟수"})
    )
    
    # 결제 데이터 집계
    df_pay = load_pay_data()
    pay_filtered = df_pay[df_pay["panel_id"].isin(panel_ids)].copy()
    
    if start_month != "전체 기간" and end_month != "전체 기간":
        pay_filtered = pay_filtered[
            (pay_filtered["pay_month"] >= start_month) &
            (pay_filtered["pay_month"] <= end_month)
        ]
    
    pay_agg = (
        pay_filtered
        .groupby(["ADM_GU", "ADM_NM"])["monthly_pay_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_pay_count": "결제 횟수"})
    )
    
    # 병합
    merged = pd.merge(visit_agg, pay_agg, on=["ADM_GU", "ADM_NM"], how="left")
    merged["결제 횟수"] = merged["결제 횟수"].fillna(0).astype(int)
    
    # 전환율 계산
    merged = merged[merged["방문 횟수"] > 0]
    
    if merged.empty:
        return pd.DataFrame()
    
    merged["전환율"] = merged["결제 횟수"] / merged["방문 횟수"]
    
    # 구_동 컬럼 생성
    merged["구_동"] = merged["ADM_GU"] + "_" + merged["ADM_NM"]
    
    # 정렬 및 상위 N개
    result = merged.sort_values("전환율", ascending=False).head(top_n)
    result = result.reset_index(drop=True)
    result.insert(0, "순위", range(1, len(result) + 1))
    result["전환율"] = (result["전환율"] * 100).round(2).astype(str) + "%"
    
    return result[["순위", "구_동", "전환율"]]


def get_dong_coordinates():
    """
    동별 좌표 딕셔너리 반환
    
    Returns:
        dict: {"강남구_역삼동": (37.5, 127.0), ...}
    """
    df = load_dong_region_data()
    return {
        f"{row['ADM_GU']}_{row['ADM_NM']}": (row["ref_lat"], row["ref_lng"])
        for _, row in df.iterrows()
    }


def get_top_dong_sets(panel_ids, start_month, end_month):
    """
    각 분야별 Top 5 구_동 집합 반환
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월
        end_month: 끝 월
    
    Returns:
        dict: {
            "visit": {"강남구_역삼동", ...},
            "pay": {"서초구_반포동", ...},
            "conversion": {"중구_명동", ...}
        }
    """
    visit_df = get_top_visited_dong(panel_ids, start_month, end_month, top_n=5)
    pay_df = get_top_pay_dong(panel_ids, start_month, end_month, top_n=5)
    conversion_df = get_top_conversion_dong(panel_ids, start_month, end_month, top_n=5)
    
    return {
        "visit": set(visit_df["구_동"].tolist()) if not visit_df.empty else set(),
        "pay": set(pay_df["구_동"].tolist()) if not pay_df.empty else set(),
        "conversion": set(conversion_df["구_동"].tolist()) if not conversion_df.empty else set(),
    }

def get_top_dong_union_list(panel_ids, start_month, end_month, top_n=5):
    """
    방문/결제/전환율 Top N 지역의 합집합 목록 반환
    (방문 Top 5 → 결제 Top 5 → 전환율 Top 5 순서, 중복 제거)
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월
        end_month: 끝 월
        top_n: 각 부문별 상위 N개 (기본값 5)
    
    Returns:
        list: ["강남구_개포동", "서초구_반포동", ...] (중복 제거된 순서 유지 목록)
    """
    # 각 부문별 Top N 목록 가져오기
    visit_list = get_top_visited_dong_list(panel_ids, start_month, end_month, top_n)
    pay_list = get_top_pay_dong_list(panel_ids, start_month, end_month, top_n)
    conv_list = get_top_conversion_dong_list(panel_ids, start_month, end_month, top_n)
    
    # 순서 유지하면서 중복 제거 (방문 → 결제 → 전환율 순서)
    seen = set()
    union_list = []
    
    for dong in visit_list + pay_list + conv_list:
        if dong not in seen:
            seen.add(dong)
            union_list.append(dong)
    
    return union_list


def get_marker_color(dong, top_sets):
    """
    동이 속한 Top 5 조합에 따라 마커 색상 반환
    
    Args:
        dong: 구_동 이름 (예: "강남구_역삼동")
        top_sets: {"visit": set(), "pay": set(), "conversion": set()}
    
    Returns:
        tuple: (색상명, 범주 설명)
    """
    in_visit = dong in top_sets["visit"]
    in_pay = dong in top_sets["pay"]
    in_conversion = dong in top_sets["conversion"]
    
    if in_visit and in_pay and in_conversion:
        return "black", "방문 + 결제 + 전환율"
    elif in_visit and in_pay:
        return "purple", "방문 + 결제"
    elif in_visit and in_conversion:
        return "orange", "방문 + 전환율"
    elif in_pay and in_conversion:
        return "cadetblue", "결제 + 전환율"
    elif in_visit:
        return "red", "방문"
    elif in_pay:
        return "blue", "결제"
    elif in_conversion:
        return "green", "전환율"
    else:
        return None, None


def get_map_markers_data(panel_ids, start_month, end_month):
    """
    지도 마커 데이터 생성 (동 단위)
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        start_month: 시작 월
        end_month: 끝 월
    
    Returns:
        list: [{"dong": "강남구_역삼동", "lat": 37.5, "lng": 127.0, "color": "red", "category": "방문"}, ...]
    """
    top_sets = get_top_dong_sets(panel_ids, start_month, end_month)
    dong_coords = get_dong_coordinates()
    
    # Top 5에 포함된 모든 구_동 수집
    all_top_dong = top_sets["visit"] | top_sets["pay"] | top_sets["conversion"]
    
    markers = []
    for dong in all_top_dong:
        if dong in dong_coords:
            lat, lng = dong_coords[dong]
            color, category = get_marker_color(dong, top_sets)
            
            if color:
                markers.append({
                    "dong": dong,
                    "lat": lat,
                    "lng": lng,
                    "color": color,
                    "category": category
                })
    
    return markers


def get_top_visited_gu(panel_ids, visit_month, top_n=5):
    """
    유사 사용자들의 지역별 방문 횟수 Top N
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        visit_month: 선택된 월 (예: "2023-01") 또는 "전체 기간"
        top_n: 상위 N개 (기본값 10)
    
    Returns:
        DataFrame: 순위, ADM_GU, 총 방문 횟수
    """
    df = load_location_data()
    
    # 유사 사용자 필터링
    filtered = df[df["panel_id"].isin(panel_ids)]
    
    # 월 필터링 ("전체 기간"이 아닌 경우에만)
    if visit_month != "전체 기간":
        filtered = filtered[filtered["visit_month"] == visit_month]
    
    # ADM_GU별 방문 횟수 집계
    gu_visits = (
        filtered
        .groupby("ADM_GU")["monthly_visit_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_visit_count": "총 방문 횟수"})
        .sort_values("총 방문 횟수", ascending=False)
        .head(top_n)
    )
    
    # 순위 추가
    gu_visits.insert(0, "순위", range(1, len(gu_visits) + 1))
    
    return gu_visits

def get_top_pay_gu(panel_ids, pay_month, top_n=10):
    """
    유사 사용자들의 지역별 결제 횟수 Top N
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        pay_month: 선택된 월 (예: "2023-01") 또는 "전체 기간"
        top_n: 상위 N개 (기본값 10)
    
    Returns:
        DataFrame: 순위, ADM_GU, 총 결제 횟수
    """
    df = load_pay_data()
    
    # 유사 사용자 필터링
    filtered = df[df["panel_id"].isin(panel_ids)]
    
    # 월 필터링 ("전체 기간"이 아닌 경우에만)
    if pay_month != "전체 기간":
        filtered = filtered[filtered["pay_month"] == pay_month]
    
    # ADM_GU별 결제 횟수 집계
    gu_pays = (
        filtered
        .groupby("ADM_GU")["monthly_pay_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_pay_count": "총 결제 횟수"})
        .sort_values("총 결제 횟수", ascending=False)
        .head(top_n)
    )
    
    # 순위 추가
    gu_pays.insert(0, "순위", range(1, len(gu_pays) + 1))
    
    return gu_pays


def get_top_visited_dong_list(panel_ids, start_month, end_month, top_n=20):
    """Top N 방문 지역 목록 반환"""
    df = get_top_visited_dong(panel_ids, start_month, end_month, top_n)
    if not df.empty:
        return df["구_동"].tolist()
    return []


def get_top_pay_dong_list(panel_ids, start_month, end_month, top_n=20):
    """Top N 결제 지역 목록 반환"""
    df = get_top_pay_dong(panel_ids, start_month, end_month, top_n)
    if not df.empty:
        return df["구_동"].tolist()
    return []


def get_top_conversion_dong_list(panel_ids, start_month, end_month, top_n=20):
    """Top N 전환율 지역 목록 반환"""
    df = get_top_conversion_dong(panel_ids, start_month, end_month, top_n)
    if not df.empty:
        return df["구_동"].tolist()
    return []

def get_top_conversion_gu(panel_ids, month, top_n=10):
    """
    유사 사용자들의 지역별 결제 전환율 Top N
    
    전환율 = 결제 횟수 / 방문 횟수
    
    Args:
        panel_ids: 유사 사용자 ID 리스트
        month: 선택된 월 (예: "2023-01") 또는 "전체 기간"
        top_n: 상위 N개 (기본값 10)
    
    Returns:
        DataFrame: 순위, ADM_GU, 전환율
    """
    # 방문 데이터 집계
    df_visit = load_location_data()
    visit_filtered = df_visit[df_visit["panel_id"].isin(panel_ids)]
    
    if month != "전체 기간":
        visit_filtered = visit_filtered[visit_filtered["visit_month"] == month]
    
    visit_agg = (
        visit_filtered
        .groupby("ADM_GU")["monthly_visit_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_visit_count": "방문 횟수"})
    )
    
    # 결제 데이터 집계
    df_pay = load_pay_data()
    pay_filtered = df_pay[df_pay["panel_id"].isin(panel_ids)]
    
    if month != "전체 기간":
        pay_filtered = pay_filtered[pay_filtered["pay_month"] == month]
    
    pay_agg = (
        pay_filtered
        .groupby("ADM_GU")["monthly_pay_count"]
        .sum()
        .reset_index()
        .rename(columns={"monthly_pay_count": "결제 횟수"})
    )
    
    # 병합 (방문 데이터 기준 LEFT JOIN)
    merged = pd.merge(visit_agg, pay_agg, on="ADM_GU", how="left")
    merged["결제 횟수"] = merged["결제 횟수"].fillna(0).astype(int)
    
    # 전환율 계산 (방문 횟수가 0인 경우 제외)
    merged = merged[merged["방문 횟수"] > 0]
    merged["전환율"] = merged["결제 횟수"] / merged["방문 횟수"]
    
    # 전환율 기준 정렬 및 상위 N개
    result = (
        merged
        .sort_values("전환율", ascending=False)
        .head(top_n)
    )
    
    # 순위 추가 및 전환율 포맷팅
    result = result.reset_index(drop=True)
    result.insert(0, "순위", range(1, len(result) + 1))
    result["전환율"] = (result["전환율"] * 100).round(2).astype(str) + "%"
    
    # 순위, ADM_GU, 전환율만 반환
    return result[["순위", "ADM_GU", "전환율"]]

# 데이터 로드 (모듈 로드 시 실행)
SURVEY_ITEMS = load_items()
EXISTING_RESPONSES = load_responses()


# ============================================
# 블록 2: 벡터 차원 매핑 생성
# ============================================

def get_dimension_mapping():
    """
    responses 벡터의 각 차원에 대한 매핑 정보 생성
    
    Returns:
        dimension_map: 각 차원의 정보 리스트
        question_groups: 문항별 구간 정보 딕셔너리
    """
    dimension_map = []
    question_groups = {}
    current_idx = 0
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        encoding = item.get("encoding", "none")
        simil_type = item.get("simil_type", "one")
        num_options = len(item["options"])
        option_values = [opt["value"] for opt in item["options"]]
        
        # 차원 수 계산
        if q_type == "single":
            if encoding == "one_hot":
                dim_count = num_options
            else:
                dim_count = 1
        elif q_type == "ranking":
            dim_count = num_options
        elif q_type == "multiple":
            dim_count = num_options
        else:
            dim_count = 1
        
        # 구간 정보 저장
        group_start = current_idx
        group_end = current_idx + dim_count
        
        question_groups[q_id] = {
            "simil_type": simil_type,
            "group_start": group_start,
            "group_end": group_end,
            "num_options": num_options,
            "option_values": option_values,
            "min_value": min(option_values),
            "max_value": max(option_values),
            "type": q_type,
            "encoding": encoding,
        }
        
        # 각 차원 매핑 추가
        for i in range(dim_count):
            dimension_map.append({
                "idx": current_idx + i,
                "question_id": q_id,
                "simil_type": simil_type,
                "group_start": group_start,
                "group_end": group_end,
                "local_idx": i,
            })
        
        current_idx = group_end
    
    return dimension_map, question_groups


# ============================================
# 블록 3: 응답 → X벡터 변환 (신규 사용자용)
# ============================================

def responses_dict_to_xvector(responses_dict):
    """
    신규 사용자의 응답 딕셔너리를 X벡터로 변환
    
    Args:
        responses_dict: {"X0001": 1, "X0002": 3, "X0003": [1, 3], ...}
    
    Returns:
        xvector: [1, 0, 3, 1, 0, 1, 0, 0, ...]
    """
    xvector = []
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        encoding = item.get("encoding", "none")
        num_options = len(item["options"])
        option_values = [opt["value"] for opt in item["options"]]
        
        # 응답 가져오기
        response = responses_dict.get(q_id, responses_dict.get(str(q_id)))
        
        if q_type == "single":
            if encoding == "one_hot":
                # 원핫 인코딩 적용
                onehot = [0] * num_options
                if response in option_values:
                    idx = option_values.index(response)
                    onehot[idx] = 1
                xvector.extend(onehot)
            else:
                # 값 그대로
                xvector.append(response if response is not None else 0)
        
        elif q_type == "ranking":
            if isinstance(response, list):
                if len(response) == num_options:
                    # 이미 가중치 벡터 형태
                    xvector.extend(response)
                else:
                    # 순위 리스트 형태 [1순위값, 2순위값, 3순위값]
                    rank_vector = [0] * num_options
                    select_count = item.get("select_count", len(response))
                    for rank, option_value in enumerate(response):
                        score = select_count - rank
                        if option_value in option_values:
                            idx = option_values.index(option_value)
                            rank_vector[idx] = score
                    xvector.extend(rank_vector)
            else:
                xvector.extend([0] * num_options)
        
        elif q_type == "multiple":
            if isinstance(response, list):
                if len(response) == num_options and all(v in [0, 1] for v in response):
                    # 이미 0/1 벡터 형태
                    xvector.extend(response)
                else:
                    # 선택한 값 리스트 형태 [1, 3, 5]
                    multi_vector = [0] * num_options
                    for option_value in response:
                        if option_value in option_values:
                            idx = option_values.index(option_value)
                            multi_vector[idx] = 1
                    xvector.extend(multi_vector)
            else:
                xvector.extend([0] * num_options)
    
    return xvector


# ============================================
# 블록 4: 유사도 계산 함수들
# ============================================

def calc_jaccard(vec_a, vec_b):
    """
    자카드 유사도 (one, bin, mul용)
    |A ∩ B| / |A ∪ B|
    """
    set_a = set(i for i, v in enumerate(vec_a) if v > 0)
    set_b = set(i for i, v in enumerate(vec_b) if v > 0)
    
    # 둘 다 선택 없음 → 유사도 1
    if len(set_a) == 0 and len(set_b) == 0:
        return 1.0
    
    intersection = len(set_a & set_b)
    union = len(set_a | set_b)
    
    if union == 0:
        return 1.0
    
    return intersection / union


def calc_weighted_jaccard(vec_a, vec_b):
    """
    가중 자카드 유사도 (pri용)
    Σmin(A,B) / Σmax(A,B)
    """
    min_sum = sum(min(a, b) for a, b in zip(vec_a, vec_b))
    max_sum = sum(max(a, b) for a, b in zip(vec_a, vec_b))
    
    if max_sum == 0:
        return 1.0
    
    return min_sum / max_sum


def calc_ordinal(val_a, val_b, min_val, max_val):
    """
    순서형 유사도 (ord용)
    1 - |A - B| / (max - min)
    """
    if max_val == min_val:
        return 1.0 if val_a == val_b else 0.0
    
    distance = abs(val_a - val_b)
    normalized_distance = distance / (max_val - min_val)
    
    return 1.0 - normalized_distance


# ============================================
# 블록 5: 최종 유사도 계산
# ============================================

def calculate_similarity(xvector_a, xvector_b):
    """
    두 X벡터 간 최종 유사도 계산
    
    프로세스:
    1. 문항별로 해당 구간 추출
    2. simil_type에 따라 유사도 계산
    3. 모든 문항 유사도의 평균 반환
    """
    _, question_groups = get_dimension_mapping()
    
    similarities = []
    
    for q_id, group_info in question_groups.items():
        simil_type = group_info["simil_type"]
        start = group_info["group_start"]
        end = group_info["group_end"]
        
        # 해당 구간 추출
        segment_a = xvector_a[start:end]
        segment_b = xvector_b[start:end]
        
        # simil_type에 따라 유사도 계산
        if simil_type in ["one", "bin", "mul"]:
            sim = calc_jaccard(segment_a, segment_b)
        
        elif simil_type == "pri":
            sim = calc_weighted_jaccard(segment_a, segment_b)
        
        elif simil_type == "ord":
            # ord는 단일 값 비교 (one_hot 인코딩 안 된 경우)
            # one_hot 인코딩된 경우 해당 위치에서 값 복원 필요
            if len(segment_a) == 1:
                val_a = segment_a[0]
                val_b = segment_b[0]
            else:
                # one_hot 인코딩된 경우: 1인 위치의 인덱스 찾기
                val_a = next((i for i, v in enumerate(segment_a) if v == 1), 0)
                val_b = next((i for i, v in enumerate(segment_b) if v == 1), 0)
            
            if val_a == 0 or val_b == 0:
                continue

            sim = calc_ordinal(
                val_a, val_b,
                0, len(segment_a) - 1 if len(segment_a) > 1 else group_info["max_value"]
            )
        
        else:
            # 기본: 자카드
            sim = calc_jaccard(segment_a, segment_b)
        
        similarities.append(sim)
    
    # 평균 유사도 반환
    if len(similarities) == 0:
        return 0.0
    
    return sum(similarities) / len(similarities)


def get_user_responses_display(user_responses):
    """
    사용자 응답을 표시용 형식으로 변환
    
    Args:
        user_responses: 사용자의 X벡터 (리스트)
    
    Returns:
        list: [{"question_id": "X0001", "question_name": "개인_성별", "answer": "남성"}, ...]
    """
    _, question_groups = get_dimension_mapping()
    
    result = []
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        question = item["question"]
        options = item["options"]
        
        group_info = question_groups[q_id]
        start = group_info["group_start"]
        end = group_info["group_end"]
        
        # 해당 구간 추출
        segment = user_responses[start:end]
        
        # 응답 변환
        if q_type == "single":
            if item.get("encoding") == "one_hot":
                # one_hot: 1인 위치의 label 찾기
                selected_idx = next((i for i, v in enumerate(segment) if v == 1), None)
                if selected_idx is not None and selected_idx < len(options):
                    answer = options[selected_idx]["label"]
                else:
                    answer = "-"
            else:
                # none: 값 그대로 → label 찾기
                value = segment[0] if segment else None
                answer = next((o["label"] for o in options if o["value"] == value), "-")
        
        elif q_type == "ranking":
            # 가중치 벡터에서 순위 복원
            select_count = item.get("select_count", 3)
            indexed_scores = [(i, score) for i, score in enumerate(segment) if score > 0]
            indexed_scores.sort(key=lambda x: x[1], reverse=True)
            
            ranked_labels = []
            for rank, (idx, score) in enumerate(indexed_scores[:select_count], 1):
                if idx < len(options):
                    label = options[idx]["label"]
                    ranked_labels.append(f"{rank}순위: {label}")
            
            answer = " / ".join(ranked_labels) if ranked_labels else "-"
        
        elif q_type == "multiple":
            # 1인 위치들의 label 수집
            selected_labels = []
            for i, v in enumerate(segment):
                if v == 1 and i < len(options):
                    selected_labels.append(options[i]["label"])
            
            if selected_labels:
                # 한 행에 최대 3개씩 나열
                lines = []
                for i in range(0, len(selected_labels), 3):
                    chunk = selected_labels[i:i+3]
                    lines.append(", ".join(chunk))
                answer = ",\n".join(lines)
            else:
                answer = "(선택 없음)"
        
        else:
            answer = "-"
        
        result.append({
            "question_id": q_id,
            "question_name": question,
            "answer": answer
        })
    
    return result


# ============================================
# 블록 6: 유사 사용자 찾기
# ============================================

def find_similar_users(new_user_xvector, top_percent=0.03, min_similarity=0.5):
    """
    유사한 사용자 찾기 (상위 N% + 최소 유사도 조건)
    
    Args:
        new_user_xvector: 신규 사용자의 X벡터 (리스트)
        top_percent: 상위 비율 (기본값 0.05 = 5%)
        min_similarity: 최소 유사도 (기본값 0.5)
    
    Returns:
        dict: {
            "users": 유사 사용자 리스트,
            "total_count": 조건 충족 총 인원,
            "avg_similarity": 평균 유사도
        }
    """
    # 기존 사용자 데이터 로드 (최신 데이터 반영)
    existing_responses = load_responses()
    
    similarities = []
    
    for user in existing_responses:
        user_id = user["id"]
        user_xvector = user["responses"]
        
        # 유사도 계산
        similarity = calculate_similarity(new_user_xvector, user_xvector)
        
        similarities.append({
            "id": user_id,
            "similarity": similarity,
            "responses": user_xvector,
        })
    
    # 유사도 높은 순으로 정렬
    similarities.sort(key=lambda x: x["similarity"], reverse=True)
    
    # 상위 N% 추출
    total_users = len(similarities)
    top_n = int(total_users * top_percent)
    top_users = similarities[:top_n]
    
    # 최소 유사도 필터링
    filtered_users = [u for u in top_users if u["similarity"] >= min_similarity]
    
    # 통계 계산
    if filtered_users:
        avg_similarity = sum(u["similarity"] for u in filtered_users) / len(filtered_users)
    else:
        avg_similarity = 0.0
    
    return {
        "users": filtered_users,
        "total_count": len(filtered_users),
        "avg_similarity": avg_similarity
    }


# ============================================
# 유틸리티 함수
# ============================================

def get_xvector_info():
    """
    X벡터 구조 정보 반환 (디버깅/시각화용)
    """
    info = []
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        encoding = item.get("encoding", "none")
        simil_type = item.get("simil_type", "one")
        
        if q_type == "single":
            if encoding == "one_hot":
                for opt in item["options"]:
                    info.append(f"{q_id}_{opt['label']}({simil_type})")
            else:
                info.append(f"{q_id}({simil_type})")
        
        elif q_type == "ranking":
            for opt in item["options"]:
                info.append(f"{q_id}_{opt['label']}_rank({simil_type})")
        
        elif q_type == "multiple":
            for opt in item["options"]:
                info.append(f"{q_id}_{opt['label']}({simil_type})")
    
    return info


def get_similarity_breakdown(xvector_a, xvector_b):
    """
    문항별 유사도 상세 내역 반환 (디버깅/시각화용)
    """
    _, question_groups = get_dimension_mapping()
    
    breakdown = []
    
    for q_id, group_info in question_groups.items():
        simil_type = group_info["simil_type"]
        start = group_info["group_start"]
        end = group_info["group_end"]
        
        segment_a = xvector_a[start:end]
        segment_b = xvector_b[start:end]
        
        # simil_type에 따라 유사도 계산
        if simil_type in ["one", "bin", "mul"]:
            sim = calc_jaccard(segment_a, segment_b)
            method = "자카드"
        elif simil_type == "pri":
            sim = calc_weighted_jaccard(segment_a, segment_b)
            method = "가중 자카드"
        elif simil_type == "ord":
            if len(segment_a) == 1:
                val_a = segment_a[0]
                val_b = segment_b[0]
            else:
                val_a = next((i for i, v in enumerate(segment_a) if v == 1), 0)
                val_b = next((i for i, v in enumerate(segment_b) if v == 1), 0)
            sim = calc_ordinal(
                val_a, val_b,
                0, len(segment_a) - 1 if len(segment_a) > 1 else group_info["max_value"]
            )
            method = "1-정규화거리"
        else:
            sim = calc_jaccard(segment_a, segment_b)
            method = "자카드"
        
        # 문항 정보 가져오기
        item_info = next((item for item in SURVEY_ITEMS if item["id"] == q_id), None)
        q_name = item_info["question"] if item_info else q_id
        
        breakdown.append({
            "question_id": q_id,
            "question_name": q_name,
            "simil_type": simil_type,
            "method": method,
            "values_a": segment_a,
            "values_b": segment_b,
            "similarity": sim,
        })
    
    return breakdown


def generate_dummy_llm_response(persona):
    """
    더미 LLM 응답 생성 (페르소나 기반)
    
    Args:
        persona: 사용자 페르소나 문자열
    
    Returns:
        responses: 문항별 응답 딕셔너리
    """
    responses = {}
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        question = item.get("question", "")
        
        # 성별 문항
        if "성별" in question:
            if "여성" in persona or "여자" in persona:
                responses[q_id] = 2
            else:
                responses[q_id] = 1
            continue
        
        # 나이대/출생년도 문항
        if "출생" in question or "나이" in question or "연령" in question:
            if "10대" in persona:
                responses[q_id] = 1
            elif "20대" in persona:
                responses[q_id] = 2
            elif "30대" in persona:
                responses[q_id] = 3
            elif "40대" in persona:
                responses[q_id] = 4
            elif "50대" in persona:
                responses[q_id] = 5
            elif "60대" in persona:
                responses[q_id] = 6
            else:
                responses[q_id] = 3  # 기본값: 30대
            continue
        
        # 소득 관련 문항
        if "소득" in question or "연봉" in question:
            if "고소득" in persona or "전문직" in persona or "임원" in persona:
                responses[q_id] = 5
            elif "대학생" in persona or "학생" in persona:
                responses[q_id] = 1
            elif "직장인" in persona or "회사원" in persona:
                responses[q_id] = 3
            else:
                responses[q_id] = 3  # 기본값
            continue
        
        # 자동차 관련 문항
        if "자동차" in question or "운전" in question:
            if "대학생" in persona or "학생" in persona or "10대" in persona:
                responses[q_id] = 0
            else:
                responses[q_id] = 1
            continue
        
        # 기본값 설정
        if q_type == "single":
            # 첫 번째 옵션 선택
            responses[q_id] = item["options"][0]["value"]
        
        elif q_type == "ranking":
            # 앞에서부터 select_count개 선택
            select_count = item.get("select_count", 3)
            responses[q_id] = [opt["value"] for opt in item["options"][:select_count]]
        
        elif q_type == "multiple":
            # 페르소나 키워드 기반 선택
            selected = []
            for opt in item["options"]:
                label = opt["label"].lower()
                if any(keyword in persona.lower() for keyword in label.split()):
                    selected.append(opt["value"])
            
            # 선택된 게 없으면 첫 번째 옵션
            if not selected:
                selected = [item["options"][0]["value"]]
            
            responses[q_id] = selected
    
    return responses