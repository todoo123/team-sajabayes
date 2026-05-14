import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
import folium
from streamlit_folium import st_folium
from survey_data import (
    SURVEY_ITEMS,
    responses_dict_to_xvector,
    find_similar_users,
    get_xvector_info,
    get_similarity_breakdown,
    get_available_months,
    get_top_visited_dong,
    get_top_pay_dong,
    get_top_conversion_dong,
    get_top_visited_dong_list,
    get_top_pay_dong_list,
    get_top_conversion_dong_list,
    get_top_dong_union_list,        # 추가
    get_map_markers_data,
    get_user_responses_display,
    get_parameter_timeseries,
)
from llm_service import (
    init_gemini,
    generate_personas,
    generate_survey_responses,
)
import plotly.graph_objects as go  # 추가


# ========== 디버그 모드 (개발 완료 후 삭제) ==========
DEBUG_MODE = True

if DEBUG_MODE and "debug_initialized" not in st.session_state:
    st.session_state.debug_initialized = True
    st.session_state.step = "result"
    st.session_state.business = "30~50대를 위한 시식 기반 프리미엄 소스 체험 매장"
    st.session_state.selected_persona = {
        "id": 1,
        "title": "미식가 홈쿡 큐레이터 (40대 여성)",
        "persona": "연봉 1억 이상의 고소득 전문직 또는 전업주부로, 식기세척기와 에어프라이어 등 최신 주방가전을 완비하고 가족의 건강과 식탁의 품질을 최우선으로 여깁니다. 백화점과 프리미엄 마켓에서 주로 쇼핑하며, 단순한 가격보다는 브랜드의 가치와 품질을 중시하여 직접 시식하고 검증된 프리미엄 소스를 구매해 집에서도 레스토랑 수준의 요리를 즐깁니다."
    }
    st.session_state.responses = {
            # 개인/가구 정보
            "X0001": 2,           # 성별: 여성
            "X0002": 4,           # 출생년도: 40대
            "X0003": 2,           # 결혼상태: 기혼
            "Y0001": 4,           # 가구원수: 4명
            "Y0008": 6,           # 연간소득: 1억~
            
            # 가전 보유 (복수선택)
            "A0001": [1, 2, 3, 4, 5, 6, 7],   # 대형가전: TV, 냉장고, 김치냉장고, 에어컨, 세탁기, 의류건조기, 의류관리기
            "A0016": [1, 2, 3, 5, 7, 8, 9],   # 소형가전: 가습기, 공기청정기, 제습기, LED마스크, 무선청소기, 로봇청소기, 비데
            "A0025": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],  # 주방가전: 정수기, 캡슐커피머신, 식기세척기, 음식물처리기, 가스레인지, 전자레인지, 인덕션, 에어프라이어, 착즙기, 믹서기
            "A0035": [1, 2, 4, 5],            # 디지털기기: 스마트워치, 태블릿PC, 블루투스스피커, 음성인식스피커
            
            # 식생활
            "B0001": 5,           # 배달앱 빈도: 월 2~3회
            "B0002": 2,           # 혼밥 빈도: 주 5~6회
            "B0005": 3,           # 카페 빈도: 주 3~4회
            "B0006": 4,           # 베이커리 빈도: 주 1~2회
            
            # 자동차
            "C0012": 1,           # 운전여부: 예
            
            # 쇼핑 빈도
            "E0001": 4,           # 의류: 분기 1~2회
            "E0004": 3,           # 미용/화장품: 월 1회
            "E0008": 6,           # 반려동물: 연 1회 이하
            
            # 쇼핑 우선순위 (ranking - 상위 3개)
            "E0016": [1, 4, 7],   # 의류: 품질 > 브랜드 > 가치소비
            "E0025": [1, 4, 7],   # 미용/화장품: 품질 > 브랜드 > 가치소비
            "E0037": [0],         # 반려동물: 모름
            
            # 쇼핑 채널 빈도
            "E0009": 2,           # 백화점: 월 2~3회
            "E0010": 1,           # 대형마트: 주 1회 이상
            "E0014": 2,           # 온라인쇼핑: 월 2~3회
            
            # 여가
            "F0043": 2,           # 맛집/카페: 월 2~3회
            "F0024": 4,           # 영화관람: 분기 1~2회
            "F0026": 6,           # 스포츠관람: 연 1회 이하
            "F0027": 3,           # 종이책: 월 1회
            
            # 미디어
            "G0047": 2,           # TV실방 시간: 1~3시간
            "G0049": 2,           # OTT 시간: 1~3시간
            "G0011": [1, 2, 3, 4, 6],         # 인터넷서비스: SNS, 블로그/카페, 검색, 메신저, 금융서비스
            "G0017": [1, 4, 6, 11],           # OTT: 넷플릭스, 티빙, 유튜브프리미엄, 쿠팡플레이
            "G0029": [1, 3, 10, 12, 13, 14, 16],  # 동영상콘텐츠: 드라마/영화, 푸드/먹방, 뷰티/패션, 운동/헬스, 학습/강의, 일상Vlog, 인테리어
        }
    st.session_state.current_question = 0
    st.session_state.personas = []
    st.session_state.ranking_selections = []
    st.session_state.multiple_selections = []
    st.session_state.llm_responses = None
# ========== 디버그 모드 끝 ==========


TABLEAU_URL_1 = "https://public.tableau.com/views/1_17683111536760/14"
TABLEAU_URL_2 = "https://public.tableau.com/views/1_17683124105240/12"


# 세션 상태 초기화 (set_page_config 전에 필요)
if "step" not in st.session_state:
    st.session_state.step = "business"

# step에 따라 레이아웃 결정
current_layout = "wide" if st.session_state.step == "result" else "centered"

# 페이지 설정
st.set_page_config(
    page_title="통계 모델 기반 입지 분석 서비스 ALBATRS",
    page_icon="🤖",
    layout=current_layout
)

# "통계 모델 기반 입지 분석 서비스 ALBATRS"

st.title("🤖 통계 모델 기반 입지 분석 서비스 ALBATRS")

# API 키 설정 (사이드바 또는 secrets)
if "gemini_client" not in st.session_state:
    api_key = st.secrets.get("GEMINI_API_KEY", None)
    if api_key:
        st.session_state.gemini_client = init_gemini(api_key)
    else:
        st.session_state.gemini_client = None

# # 세션 상태 초기화
# if "step" not in st.session_state:
#     st.session_state.step = "business"  # business → persona_select → survey → result
#     st.session_state.business = ""
#     st.session_state.personas = []
#     st.session_state.selected_persona = None
#     st.session_state.responses = {}
#     st.session_state.current_question = 0
#     st.session_state.ranking_selections = []
#     st.session_state.multiple_selections = []
#     st.session_state.llm_responses = None

# 나머지 세션 상태 초기화
if "business" not in st.session_state:
    st.session_state.business = ""
    st.session_state.personas = []
    st.session_state.selected_persona = None
    st.session_state.responses = {}
    st.session_state.current_question = 0
    st.session_state.ranking_selections = []
    st.session_state.multiple_selections = []
    st.session_state.llm_responses = None

# 사이드바
with st.sidebar:
    st.header("📋 진행 상황")
    
    if st.session_state.step == "business":
        st.info("1️⃣ 사업 설명 입력 중...")
    elif st.session_state.step == "persona_select":
        st.info("2️⃣ 페르소나 선택 중...")
    elif st.session_state.step == "survey":
        progress = st.session_state.current_question / len(SURVEY_ITEMS)
        st.progress(progress)
        st.write(f"3️⃣ 설문 진행: {st.session_state.current_question} / {len(SURVEY_ITEMS)}")
    else:
        st.success("4️⃣ 결과 확인")
    
    if st.session_state.business:
        st.divider()
        st.header("💼 사업 설명")
        st.write(st.session_state.business)
    
    if st.session_state.selected_persona:
        st.divider()
        st.header("👤 선택된 페르소나")
        st.write(f"**{st.session_state.selected_persona['title']}**")
        st.write(st.session_state.selected_persona['persona'])
    
    if st.session_state.responses:
        st.divider()
        st.header("📝 응답 현황")
        
        for q_id, answer in st.session_state.responses.items():
            item = next((item for item in SURVEY_ITEMS if item["id"] == q_id), None)
            if item:
                if item["type"] == "single":
                    label = next((o["label"] for o in item["options"] if o["value"] == answer), str(answer))
                    st.write(f"**{q_id}:** {label}")
                elif item["type"] == "ranking":
                    labels = [next((o["label"] for o in item["options"] if o["value"] == v), str(v)) for v in answer]
                    st.write(f"**{q_id}:** {' > '.join(labels)}")
                elif item["type"] == "multiple":
                    if answer:
                        labels = [next((o["label"] for o in item["options"] if o["value"] == v), str(v)) for v in answer]
                        st.write(f"**{q_id}:** {', '.join(labels)}")
                    else:
                        st.write(f"**{q_id}:** (선택 없음)")
    
    st.divider()
    if st.button("🔄 처음부터 다시 시작"):
        for key in list(st.session_state.keys()):
            if key != "gemini_client":
                del st.session_state[key]
        st.rerun()


def go_to_previous_question():
    """이전 문항으로 이동"""
    if st.session_state.current_question > 0:
        st.session_state.current_question -= 1
        prev_q_id = SURVEY_ITEMS[st.session_state.current_question]["id"]
        if prev_q_id in st.session_state.responses:
            del st.session_state.responses[prev_q_id]
        st.session_state.ranking_selections = []
        st.session_state.multiple_selections = []
        st.rerun()


# =====================
# Step 1: 사업 설명 입력
# =====================
if st.session_state.step == "business":
    st.header("Step 1: 사업 설명 입력")
    
    # API 키 입력 (secrets에 없는 경우)
    if not st.session_state.gemini_client:
        st.warning("⚠️ Gemini API 키가 설정되지 않았습니다.")
        api_key_input = st.text_input("Gemini API 키를 입력하세요:", type="password")
        if api_key_input:
            st.session_state.gemini_client = init_gemini(api_key_input)
            st.success("✅ API 키가 설정되었습니다.")
            st.rerun()
    else:
        st.markdown("""
        타겟 고객을 분석하고자 하는 사업을 설명해 주세요.
        
        > 💡 **구체적으로 작성할수록 좋아요!** 사업 분야, 타겟층, 제공 서비스 등을 포함하면 정확한 페르소나가 생성됩니다.
        """)
        
        st.markdown("**예시:**")
        st.code("20-30대 직장인을 위한 건강 도시락 배달 서비스")
        st.code("MZ세대를 타겟으로 한 빈티지 의류 온라인 쇼핑몰")
        st.code("50대 이상 시니어를 위한 스마트폰 교육 서비스")
        
        business_input = st.text_area(
            "사업 설명을 입력하세요:",
            height=100,
            placeholder="예: 20-30대 직장인을 위한 건강 도시락 배달 서비스"
        )
        
        if st.button("🎯 타겟 고객 페르소나 생성", width="stretch"):
            if business_input.strip():
                with st.spinner("페르소나 3개를 생성하고 있습니다..."):
                    personas = generate_personas(st.session_state.gemini_client, business_input.strip())
                    
                    if personas:
                        st.session_state.business = business_input.strip()
                        st.session_state.personas = personas
                        st.session_state.step = "persona_select"
                        st.rerun()
                    else:
                        st.error("페르소나 생성에 실패했습니다. 다시 시도해 주세요.")
            else:
                st.error("사업 설명을 입력해 주세요.")


# =====================
# Step 2: 페르소나 선택
# =====================
elif st.session_state.step == "persona_select":
    st.header("Step 2: 페르소나 선택")
    
    st.markdown("생성된 3개의 페르소나 중 분석에 사용할 페르소나를 선택하거나, 직접 입력해 주세요.")
    
    # LLM 생성 페르소나 3개
    for persona in st.session_state.personas:
        with st.container():
            st.subheader(f"페르소나 {persona['id']}: {persona['title']}")
            st.write(persona['persona'])
            
            col1, col2 = st.columns(2)
            with col1:
                if st.button(f"✅ 이 페르소나로 직접 응답하기", key=f"direct_{persona['id']}", width="stretch"):
                    st.session_state.selected_persona = persona
                    st.session_state.step = "survey"
                    st.rerun()
            with col2:
                if st.button(f"🤖 이 페르소나로 LLM 응답 생성", key=f"llm_{persona['id']}", width="stretch"):
                    with st.spinner("설문 응답을 생성하고 있습니다..."):
                        responses = generate_survey_responses(
                            st.session_state.gemini_client, 
                            persona['persona']
                        )
                        if responses:
                            st.session_state.selected_persona = persona
                            st.session_state.llm_responses = responses
                            st.session_state.step = "survey"
                            st.rerun()
                        else:
                            st.error("응답 생성에 실패했습니다. 다시 시도해 주세요.")
            
            st.divider()
    
    # 사용자 직접 입력 페르소나
    with st.container():
        st.subheader("페르소나 4: 직접 입력")
        
        custom_persona_input = st.text_area(
            "페르소나를 직접 입력하세요:",
            height=150,
            placeholder="예: 수도권에 거주하며 자기 관리에 철저한 20대 후반의 미혼 여성 직장인으로, 스마트워치를 활용해 건강 수치를 상시 체크하고 퇴근 후에는 유튜브로 홈트레이닝과 브이로그 콘텐츠를 즐기며 일상의 여유를 찾습니다. 연봉 4,000만 원대의 1인 가구로서 평소 배달 음식과 혼밥 빈도가 높지만 영양 불균형에 대한 고민이 깊어, 온라인 쇼핑 시 가심비와 품질을 최우선으로 고려하여 번거로운 조리 과정 없이도 균형 잡힌 식단을 제공하는 정기 배달 서비스에 기꺼이 비용을 지불합니다."
        )
        
        col1, col2 = st.columns(2)
        with col1:
            if st.button("✅ 이 페르소나로 직접 응답하기", key="direct_custom", width="stretch"):
                if custom_persona_input.strip():
                    st.session_state.selected_persona = {
                        "id": 4,
                        "title": "사용자 직접 입력",
                        "persona": custom_persona_input.strip()
                    }
                    st.session_state.step = "survey"
                    st.rerun()
                else:
                    st.error("페르소나를 입력해 주세요.")
        with col2:
            if st.button("🤖 이 페르소나로 LLM 응답 생성", key="llm_custom", width="stretch"):
                if custom_persona_input.strip():
                    with st.spinner("설문 응답을 생성하고 있습니다..."):
                        responses = generate_survey_responses(
                            st.session_state.gemini_client, 
                            custom_persona_input.strip()
                        )
                        if responses:
                            st.session_state.selected_persona = {
                                "id": 4,
                                "title": "사용자 직접 입력",
                                "persona": custom_persona_input.strip()
                            }
                            st.session_state.llm_responses = responses
                            st.session_state.step = "survey"
                            st.rerun()
                        else:
                            st.error("응답 생성에 실패했습니다. 다시 시도해 주세요.")
                else:
                    st.error("페르소나를 입력해 주세요.")
        
        st.divider()
    
    if st.button("⬅️ 사업 설명 다시 입력", width="stretch"):
        st.session_state.step = "business"
        st.session_state.personas = []
        st.rerun()


# =====================
# Step 3: 설문 응답
# =====================
elif st.session_state.step == "survey":
    st.header("Step 3: 설문 응답")
    
    # LLM 응답이 있으면 안내
    if st.session_state.llm_responses:
        st.info("🤖 LLM이 페르소나를 기반으로 응답을 생성했어요. 원하시면 수정할 수 있어요!")
    
    current_idx = st.session_state.current_question
    
    if current_idx < len(SURVEY_ITEMS):
        item = SURVEY_ITEMS[current_idx]
        q_id = item["id"]
        q_type = item["type"]
        
        st.subheader(f"Q{current_idx + 1}. {item['question']}")
        st.caption(f"문항 ID: {q_id}")
        
        # ----------------
        # 단일 선택 문항
        # ----------------
        if q_type == "single":
            # LLM 추천 응답 표시
            llm_answer = None
            if st.session_state.llm_responses and q_id in st.session_state.llm_responses:
                llm_answer = st.session_state.llm_responses[q_id]
                llm_label = next((o["label"] for o in item["options"] if o["value"] == llm_answer), str(llm_answer))
                st.success(f"🤖 LLM 추천: **{llm_label}**")
            
            cols = st.columns(len(item["options"]))
            
            for idx, option in enumerate(item["options"]):
                with cols[idx]:
                    button_label = option["label"]
                    if llm_answer == option["value"]:
                        button_label = f"✓ {option['label']}"
                    
                    if st.button(button_label, key=f"q{q_id}_opt{option['value']}", width="stretch"):
                        st.session_state.responses[q_id] = option["value"]
                        st.session_state.current_question += 1
                        st.rerun()
            
            # 이전 버튼
            if current_idx > 0:
                st.divider()
                if st.button("⬅️ 이전 문항으로", key="prev_single"):
                    go_to_previous_question()
        
        # ----------------
        # 순위 선택 문항
        # ----------------
        elif q_type == "ranking":
            select_count = item.get("select_count", 3)
            
            # LLM 추천 응답 표시
            llm_answer = None
            if st.session_state.llm_responses and q_id in st.session_state.llm_responses:
                llm_answer = st.session_state.llm_responses[q_id]
                llm_labels = [next((o["label"] for o in item["options"] if o["value"] == v), str(v)) for v in llm_answer]
                st.success(f"🤖 LLM 추천: **{' > '.join(llm_labels)}**")
                
                if st.button("🤖 LLM 추천대로 선택", width="stretch"):
                    st.session_state.responses[q_id] = llm_answer
                    st.session_state.ranking_selections = []
                    st.session_state.current_question += 1
                    st.rerun()
            
            st.markdown(f"**{select_count}개를 순서대로 선택하세요** (1순위 → 2순위 → 3순위)")
            
            if st.session_state.ranking_selections:
                selected_labels = []
                for v in st.session_state.ranking_selections:
                    label = next((o["label"] for o in item["options"] if o["value"] == v), str(v))
                    selected_labels.append(label)
                st.write(f"현재 선택: **{' > '.join(selected_labels)}**")
            
            cols = st.columns(4)
            
            for idx, option in enumerate(item["options"]):
                with cols[idx % 4]:
                    already_selected = option["value"] in st.session_state.ranking_selections
                    
                    if already_selected:
                        rank = st.session_state.ranking_selections.index(option["value"]) + 1
                        st.button(f"{rank}순위: {option['label']}", disabled=True, key=f"q{q_id}_opt{option['value']}")
                    else:
                        if st.button(option["label"], key=f"q{q_id}_opt{option['value']}", width="stretch"):
                            st.session_state.ranking_selections.append(option["value"])
                            
                            if len(st.session_state.ranking_selections) >= select_count:
                                st.session_state.responses[q_id] = st.session_state.ranking_selections.copy()
                                st.session_state.ranking_selections = []
                                st.session_state.current_question += 1
                            
                            st.rerun()
            
            st.divider()
            col1, col2 = st.columns(2)
            
            with col1:
                if current_idx > 0:
                    if st.button("⬅️ 이전 문항으로", key="prev_ranking"):
                        go_to_previous_question()
            
            with col2:
                if st.session_state.ranking_selections:
                    if st.button("↩️ 선택 초기화", width="stretch"):
                        st.session_state.ranking_selections = []
                        st.rerun()
        
        # ----------------
        # 복수 선택 문항
        # ----------------
        elif q_type == "multiple":
            # LLM 추천 응답 표시
            llm_answer = None
            if st.session_state.llm_responses and q_id in st.session_state.llm_responses:
                llm_answer = st.session_state.llm_responses[q_id]
                llm_labels = [next((o["label"] for o in item["options"] if o["value"] == v), str(v)) for v in llm_answer]
                st.success(f"🤖 LLM 추천: **{', '.join(llm_labels)}**")
                
                if st.button("🤖 LLM 추천대로 선택", width="stretch"):
                    st.session_state.responses[q_id] = llm_answer
                    st.session_state.multiple_selections = []
                    st.session_state.current_question += 1
                    st.rerun()
            
            st.markdown("**해당하는 항목을 모두 선택하세요** (선택하지 않고 넘어갈 수 있어요)")
            
            if st.session_state.multiple_selections:
                selected_labels = []
                for v in st.session_state.multiple_selections:
                    label = next((o["label"] for o in item["options"] if o["value"] == v), str(v))
                    selected_labels.append(label)
                st.write(f"현재 선택: **{', '.join(selected_labels)}**")
            else:
                st.write("현재 선택: **(없음)**")
            
            cols = st.columns(3)
            
            for idx, option in enumerate(item["options"]):
                with cols[idx % 3]:
                    is_selected = option["value"] in st.session_state.multiple_selections
                    
                    if is_selected:
                        if st.button(f"✓ {option['label']}", key=f"q{q_id}_opt{option['value']}", width="stretch"):
                            st.session_state.multiple_selections.remove(option["value"])
                            st.rerun()
                    else:
                        if st.button(option["label"], key=f"q{q_id}_opt{option['value']}", width="stretch"):
                            st.session_state.multiple_selections.append(option["value"])
                            st.rerun()
            
            st.divider()
            col1, col2, col3 = st.columns(3)
            
            with col1:
                if current_idx > 0:
                    if st.button("⬅️ 이전 문항으로", key="prev_multiple"):
                        go_to_previous_question()
            
            with col2:
                if st.button("↩️ 선택 초기화", width="stretch"):
                    st.session_state.multiple_selections = []
                    st.rerun()
            
            with col3:
                if st.button("✅ 선택 완료 (다음으로)", width="stretch"):
                    st.session_state.responses[q_id] = st.session_state.multiple_selections.copy()
                    st.session_state.multiple_selections = []
                    st.session_state.current_question += 1
                    st.rerun()
        
        # ================
        # 공통: LLM 응답 모두 사용 버튼 (LLM 응답이 있는 경우에만 표시)
        # ================
        if st.session_state.llm_responses:
            st.divider()
            st.markdown("---")
            if st.button("🤖 남은 문항 모두 LLM 응답으로 채우기", width="stretch"):
                # 현재 문항부터 마지막 문항까지 LLM 응답으로 채우기
                for i in range(current_idx, len(SURVEY_ITEMS)):
                    q = SURVEY_ITEMS[i]
                    qid = q["id"]
                    if qid in st.session_state.llm_responses:
                        st.session_state.responses[qid] = st.session_state.llm_responses[qid]
                
                # 결과 페이지로 이동
                st.session_state.current_question = len(SURVEY_ITEMS)
                st.session_state.step = "result"
                st.session_state.ranking_selections = []
                st.session_state.multiple_selections = []
                st.rerun()
        
        
        # 진행률 표시
        st.divider()
        st.progress(current_idx / len(SURVEY_ITEMS))
        st.caption(f"진행률: {current_idx}/{len(SURVEY_ITEMS)}")
    
    else:
        # 모든 문항 완료
        st.session_state.step = "result"
        st.rerun()


# =====================
# Step 4: 결과 출력
# =====================
elif st.session_state.step == "result":
    st.header("Step 4: 분석 결과")
    
    st.success("설문이 완료되었습니다! 🎉")
    
    # 사업 설명 표시
    st.subheader("💼 사업 설명")
    st.info(st.session_state.business)
    
    # 페르소나 표시
    st.subheader("👤 선택된 페르소나")
    st.info(f"**{st.session_state.selected_persona['title']}**\n\n{st.session_state.selected_persona['persona']}")
    
    # X벡터 변환
    xvector = responses_dict_to_xvector(st.session_state.responses)
    
    # 유사 사용자 찾기 (상위 5%, 유사도 0.5 이상)
    similar_result = find_similar_users(
        new_user_xvector=xvector,
        top_percent=0.05,
        min_similarity=0.5
    )
    
    similar_users = similar_result["users"]
    total_count = similar_result["total_count"]
    avg_similarity = similar_result["avg_similarity"]
    
        
    # =====================
    # 유사 사용자 요약 통계
    # =====================
    st.subheader("👥 유사 사용자 분석")
    
    if total_count > 0:
        # col1, col2 = st.columns(2)
        # with col1:
        #     st.metric("총 인원", f"{total_count}명")
        # with col2:
        #     st.metric("평균 유사도", f"{avg_similarity * 100:.1f}%")
        
        # ================
        # 내 응답 확인
        # ================
        st.markdown("#### 📋 내 응답 확인")
        
        with st.expander("🙋 내가 입력한 응답 보기"):
            my_responses_display = get_user_responses_display(xvector)
            
            for item in my_responses_display:
                col1, col2 = st.columns([2, 3])
                with col1:
                    st.write(f"**{item['question_id']}** - {item['question_name']}")
                with col2:
                    st.write(item["answer"])
        
        
        
        st.caption("※ 전체 2,500명 중 상위 5%(125명) 내에서 유사도 0.5 이상인 사용자")
        
        # 상위 3명 상세 정보
        st.markdown("#### 🏆 유사도 Top 3")
        
        top_3_users = similar_users[:3]
        
        for i, user in enumerate(top_3_users, 1):
            similarity_percent = user["similarity"] * 100
            
            with st.expander(f"🥇 {i}위: {user['id'][:2]}****** (유사도: {similarity_percent:.1f}%)"):
                st.write(f"**사용자 ID:** {user['id'][:2]}******")
                st.write(f"**유사도:** {similarity_percent:.1f}%")
                
                # 응답 상세
                st.markdown("---")
                st.markdown("**📋 응답 상세**")
                
                responses_display = get_user_responses_display(user["responses"])
                
                for item in responses_display:
                    col1, col2 = st.columns([2, 3])
                    with col1:
                        st.write(f"**{item['question_id']}** - {item['question_name']}")
                    with col2:
                        st.write(item["answer"])
        
        # 유사 사용자 ID 목록 추출
        similar_panel_ids = [u["id"] for u in similar_users]
        
    else:
        st.warning("유사도 조건을 충족하는 사용자가 없습니다. (유사도 0.5 이상)")
        similar_panel_ids = []

    # =====================
    # 탭 구성
    # =====================
    if similar_panel_ids:
        st.divider()
        st.subheader("📊 유사 사용자 상세 분석")
        
        tab1, tab2, tab3, tab4 = st.tabs([
            "🏘️ 유사 Panel ID의 지역 특징", 
            "📍 지역 위치", 
            "📊 Tableau 분석1", 
            "📊 Tableau 분석2"
        ])
        
        # 유사 사용자 ID 목록 추출
        similar_panel_ids = [u["id"] for u in similar_users]
        
        # =====================
        # Tab 1: 유사 Panel ID의 지역 특징
        # =====================
        with tab1:
            st.markdown("### 유사 사용자들의 지역별 활동 분석")
            
            # 기간 선택 UI
            st.markdown("#### 📅 조회 기간 설정")
            
            # 전체 기간 체크박스
            use_all_period = st.checkbox("전체 기간", value=True, key="use_all_period")
            
            # 월 목록 가져오기
            available_months = get_available_months(include_all=False)
            
            if use_all_period:
                start_month = "전체 기간"
                end_month = "전체 기간"
                st.info("📅 전체 기간 (2023-01 ~ 2024-12) 데이터를 조회합니다.")
            else:
                col_start, col_end = st.columns(2)
                
                with col_start:
                    start_month = st.selectbox(
                        "시작",
                        options=available_months,
                        index=0,
                        key="start_month_selector"
                    )
                
                with col_end:
                    end_month = st.selectbox(
                        "끝",
                        options=available_months,
                        index=len(available_months) - 1,
                        key="end_month_selector"
                    )
                
                # 시작 > 끝 검증
                if start_month > end_month:
                    st.error("⚠️ 시작 월이 끝 월보다 늦습니다. 기간을 다시 설정해주세요.")
                    st.stop()
                
                st.info(f"📅 {start_month} ~ {end_month} 데이터를 조회합니다.")
            
            st.divider()
            
            col1, col2, col3 = st.columns(3)
            
            # ----- Col 1: 구_동별 방문 횟수 -----
            with col1:
                st.markdown("#### 🚶 방문 횟수 Top 5")
                
                top_visited = get_top_visited_dong(
                    panel_ids=similar_panel_ids,
                    start_month=start_month,
                    end_month=end_month,
                    top_n=5
                )
                
                if not top_visited.empty:
                    st.dataframe(
                        top_visited,
                        width="stretch",
                        hide_index=True
                    )
                else:
                    st.warning("해당 조건의 데이터가 없습니다.")
            
            # ----- Col 2: 구_동별 결제 금액 -----
            with col2:
                st.markdown("#### 💰 결제 금액 Top 5")
                
                top_pay = get_top_pay_dong(
                    panel_ids=similar_panel_ids,
                    start_month=start_month,
                    end_month=end_month,
                    top_n=5
                )
                
                if not top_pay.empty:
                    st.dataframe(
                        top_pay,
                        width="stretch",
                        hide_index=True
                    )
                else:
                    st.warning("해당 조건의 데이터가 없습니다.")
            
            # ----- Col 3: 구_동별 결제 전환율 -----
            with col3:
                st.markdown("#### 📈 결제 전환율 Top 5")
                
                top_conversion = get_top_conversion_dong(
                    panel_ids=similar_panel_ids,
                    start_month=start_month,
                    end_month=end_month,
                    top_n=5
                )
                
                if not top_conversion.empty:
                    st.dataframe(
                        top_conversion,
                        width="stretch",
                        hide_index=True
                    )
                else:
                    st.warning("해당 조건의 데이터가 없습니다.")
            
            # =====================
            # Top 지역 시계열 그래프 (다중 선택 비교)
            # =====================
            
            # 합집합 목록 가져오기 (3개 부문 Top 5 합집합)
            dong_union_list = get_top_dong_union_list(
                panel_ids=similar_panel_ids,
                start_month=start_month,
                end_month=end_month,
                top_n=5
            )
            
            # 부문별 색상 팔레트 (진함 → 연함)
            VISIT_COLORS = [
                {"line": "rgb(220, 38, 38)", "fill": "rgba(220, 38, 38, 0.2)"},   # 진한 빨강
                {"line": "rgb(248, 113, 113)", "fill": "rgba(248, 113, 113, 0.15)"}, # 중간 빨강
                {"line": "rgb(254, 202, 202)", "fill": "rgba(254, 202, 202, 0.1)"},  # 연한 빨강
            ]
            
            PAY_COLORS = [
                {"line": "rgb(37, 99, 235)", "fill": "rgba(37, 99, 235, 0.2)"},    # 진한 파랑
                {"line": "rgb(96, 165, 250)", "fill": "rgba(96, 165, 250, 0.15)"},  # 중간 파랑
                {"line": "rgb(191, 219, 254)", "fill": "rgba(191, 219, 254, 0.1)"}, # 연한 파랑
            ]
            
            CONV_COLORS = [
                {"line": "rgb(22, 163, 74)", "fill": "rgba(22, 163, 74, 0.2)"},    # 진한 초록
                {"line": "rgb(74, 222, 128)", "fill": "rgba(74, 222, 128, 0.15)"},  # 중간 초록
                {"line": "rgb(187, 247, 208)", "fill": "rgba(187, 247, 208, 0.1)"}, # 연한 초록
            ]
            
            # ----- 방문 횟수 그래프 -----
            if not top_visited.empty and dong_union_list:
                st.divider()
                st.markdown("#### 📊 방문 횟수 - lambda 추이")
                
                selected_visit_dongs = st.multiselect(
                    "📍 지역 선택 (최대 3개)",
                    options=dong_union_list,
                    default=[dong_union_list[0]],  # Top 1 기본 선택
                    max_selections=3,
                    key="visit_dong_selector"
                )
                
                if selected_visit_dongs:
                    fig_visit = go.Figure()
                    
                    for idx, dong in enumerate(selected_visit_dongs):
                        dong_gu, dong_nm = dong.split("_")
                        color = VISIT_COLORS[idx]
                        
                        visit_ts = get_parameter_timeseries(
                            adm_gu=dong_gu,
                            adm_nm=dong_nm,
                            start_month=start_month,
                            end_month=end_month,
                            parameter="lambda"
                        )
                        
                        if not visit_ts.empty:
                            # Confidence Band (음영)
                            fig_visit.add_trace(go.Scatter(
                                x=visit_ts["month"].tolist() + visit_ts["month"].tolist()[::-1],
                                y=visit_ts["high"].tolist() + visit_ts["low"].tolist()[::-1],
                                fill="toself",
                                fillcolor=color["fill"],
                                line=dict(color="rgba(255,255,255,0)"),
                                name=f"{dong} (95% CI)",
                                showlegend=False,
                                hoverinfo="skip"
                            ))
                            
                            # Mean (선)
                            fig_visit.add_trace(go.Scatter(
                                x=visit_ts["month"],
                                y=visit_ts["mean"],
                                mode="lines+markers",
                                line=dict(color=color["line"], width=2),
                                marker=dict(size=8),
                                name=dong
                            ))
                    
                    fig_visit.update_layout(
                        title="lambda (방문 강도) 비교",
                        xaxis_title="월",
                        yaxis_title="lambda",
                        hovermode="x unified",
                        height=450,
                        legend=dict(
                            orientation="h",
                            yanchor="bottom",
                            y=1.02,
                            xanchor="left",
                            x=0
                        )
                    )
                    
                    st.plotly_chart(fig_visit, width="stretch")
                else:
                    st.warning("지역을 선택해주세요.")
            
            # ----- 결제 금액 그래프 -----
            if not top_pay.empty and dong_union_list:
                st.divider()
                st.markdown("#### 📊 결제 금액 - muA_amount 추이")
                
                selected_pay_dongs = st.multiselect(
                    "📍 지역 선택 (최대 3개)",
                    options=dong_union_list,
                    default=[dong_union_list[0]],  # Top 1 기본 선택
                    max_selections=3,
                    key="pay_dong_selector"
                )
                
                if selected_pay_dongs:
                    fig_pay = go.Figure()
                    
                    for idx, dong in enumerate(selected_pay_dongs):
                        dong_gu, dong_nm = dong.split("_")
                        color = PAY_COLORS[idx]
                        
                        pay_ts = get_parameter_timeseries(
                            adm_gu=dong_gu,
                            adm_nm=dong_nm,
                            start_month=start_month,
                            end_month=end_month,
                            parameter="muA_amount"
                        )
                        
                        if not pay_ts.empty:
                            # Confidence Band (음영)
                            fig_pay.add_trace(go.Scatter(
                                x=pay_ts["month"].tolist() + pay_ts["month"].tolist()[::-1],
                                y=pay_ts["high"].tolist() + pay_ts["low"].tolist()[::-1],
                                fill="toself",
                                fillcolor=color["fill"],
                                line=dict(color="rgba(255,255,255,0)"),
                                name=f"{dong} (95% CI)",
                                showlegend=False,
                                hoverinfo="skip"
                            ))
                            
                            # Mean (선)
                            fig_pay.add_trace(go.Scatter(
                                x=pay_ts["month"],
                                y=pay_ts["mean"],
                                mode="lines+markers",
                                line=dict(color=color["line"], width=2),
                                marker=dict(size=8),
                                name=dong
                            ))
                    
                    fig_pay.update_layout(
                        title="muA_amount (결제 금액) 비교",
                        xaxis_title="월",
                        yaxis_title="muA_amount",
                        hovermode="x unified",
                        height=450,
                        legend=dict(
                            orientation="h",
                            yanchor="bottom",
                            y=1.02,
                            xanchor="left",
                            x=0
                        )
                    )
                    
                    st.plotly_chart(fig_pay, width="stretch")
                else:
                    st.warning("지역을 선택해주세요.")
            
            # ----- 전환율 그래프 -----
            if not top_conversion.empty and dong_union_list:
                st.divider()
                st.markdown("#### 📊 전환율 - p 추이")
                
                selected_conv_dongs = st.multiselect(
                    "📍 지역 선택 (최대 3개)",
                    options=dong_union_list,
                    default=[dong_union_list[0]],  # Top 1 기본 선택
                    max_selections=3,
                    key="conv_dong_selector"
                )
                
                if selected_conv_dongs:
                    fig_conv = go.Figure()
                    
                    for idx, dong in enumerate(selected_conv_dongs):
                        dong_gu, dong_nm = dong.split("_")
                        color = CONV_COLORS[idx]
                        
                        conv_ts = get_parameter_timeseries(
                            adm_gu=dong_gu,
                            adm_nm=dong_nm,
                            start_month=start_month,
                            end_month=end_month,
                            parameter="p"
                        )
                        
                        if not conv_ts.empty:
                            # Confidence Band (음영)
                            fig_conv.add_trace(go.Scatter(
                                x=conv_ts["month"].tolist() + conv_ts["month"].tolist()[::-1],
                                y=conv_ts["high"].tolist() + conv_ts["low"].tolist()[::-1],
                                fill="toself",
                                fillcolor=color["fill"],
                                line=dict(color="rgba(255,255,255,0)"),
                                name=f"{dong} (95% CI)",
                                showlegend=False,
                                hoverinfo="skip"
                            ))
                            
                            # Mean (선)
                            fig_conv.add_trace(go.Scatter(
                                x=conv_ts["month"],
                                y=conv_ts["mean"],
                                mode="lines+markers",
                                line=dict(color=color["line"], width=2),
                                marker=dict(size=8),
                                name=dong
                            ))
                    
                    fig_conv.update_layout(
                        title="p (전환 확률) 비교",
                        xaxis_title="월",
                        yaxis_title="p",
                        hovermode="x unified",
                        height=450,
                        legend=dict(
                            orientation="h",
                            yanchor="bottom",
                            y=1.02,
                            xanchor="left",
                            x=0
                        )
                    )
                    
                    st.plotly_chart(fig_conv, width="stretch")
                else:
                    st.warning("지역을 선택해주세요.")
        
        # =====================
        # Tab 2: 지역 위치 시각화
        # =====================
        with tab2:
            st.markdown("### 📍 Top 5 지역 위치 시각화")
            
            # 기간 선택 UI (Tab1과 동일한 구조)
            st.markdown("#### 📅 조회 기간 설정")
            
            use_all_period_tab2 = st.checkbox("전체 기간", value=True, key="use_all_period_tab2")
            
            available_months_tab2 = get_available_months(include_all=False)
            
            if use_all_period_tab2:
                start_month_tab2 = "전체 기간"
                end_month_tab2 = "전체 기간"
                st.info("📅 전체 기간 데이터를 조회합니다.")
            else:
                col_start_tab2, col_end_tab2 = st.columns(2)
                
                with col_start_tab2:
                    start_month_tab2 = st.selectbox(
                        "시작",
                        options=available_months_tab2,
                        index=0,
                        key="start_month_tab2"
                    )
                
                with col_end_tab2:
                    end_month_tab2 = st.selectbox(
                        "끝",
                        options=available_months_tab2,
                        index=len(available_months_tab2) - 1,
                        key="end_month_tab2"
                    )
                
                if start_month_tab2 > end_month_tab2:
                    st.error("⚠️ 시작 월이 끝 월보다 늦습니다. 기간을 다시 설정해주세요.")
                    st.stop()
                
                st.info(f"📅 {start_month_tab2} ~ {end_month_tab2} 데이터를 조회합니다.")
            
            st.divider()
            # 범례 표시
            st.markdown("""
            **마커 색상 범례**
            - 🔴 빨간색: 방문 횟수 Top 5
            - 🔵 파란색: 결제 횟수 Top 5
            - 🟢 초록색: 전환율 Top 5
            - 🟣 보라색: 방문 + 결제
            - 🟠 주황색: 방문 + 전환율
            - 🟡 노란색: 결제 + 전환율
            - ⚫ 검정색: 방문 + 결제 + 전환율
            """)
            
            # 마커 데이터 생성 (수정된 파라미터)
            markers = get_map_markers_data(
                panel_ids=similar_panel_ids,
                start_month=start_month_tab2,
                end_month=end_month_tab2
            )
            
            if markers:
                # 서울시 중심 좌표
                seoul_center = [37.5665, 126.9780]
                
                # Folium 지도 생성
                m = folium.Map(
                    location=seoul_center,
                    zoom_start=11,
                    tiles="cartodbpositron"
                )
                
                # 마커 추가
                for marker in markers:
                    folium.Marker(
                        location=[marker["lat"], marker["lng"]],
                        popup=folium.Popup(
                            f"<b>{marker['dong']}</b><br>{marker['category']}",
                            max_width=200
                        ),
                        tooltip=marker["dong"],
                        icon=folium.Icon(color=marker["color"], icon="info-sign")
                    ).add_to(m)
                
                # 지도 표시
                st_folium(m, width=700, height=500)
                
                # 마커 목록 테이블
                st.markdown("#### 📋 마커 목록")
                marker_df = pd.DataFrame(markers)[["dong", "category", "color"]]
                marker_df.columns = ["구_동", "포함 분야", "마커 색상"]
                st.dataframe(marker_df, width="stretch", hide_index=True)
            else:
                st.warning("표시할 마커 데이터가 없습니다.")
                
            
        # =====================
        # Tab 3: Tableau 분석1
        # =====================
        with tab3:
            st.markdown("### 📊 Tableau (방문)")
            
            # # 원본 페이지 링크 버튼
            # st.link_button(
            #     "🔗 Tableau Public 원본 페이지 열기",
            #     TABLEAU_URL_1,
            #     use_container_width=False
            # )
            
            
            
            # 기본 Tableau Public URL 설정     
            embed_url_1 = f"{TABLEAU_URL_1}?:embed=yes&:showVizHome=no&:toolbar=yes"
            st.components.v1.iframe(src=embed_url_1, width=1200, height=700, scrolling=True)
            
            st.divider()
            
            st.markdown(f"**Tableau 원본 URL** : [원본 페이지 바로가기]({TABLEAU_URL_1})")
        
        # =====================
        # Tab 4: Tableau 분석2
        # =====================
        with tab4:
            st.markdown("### 📊 Tableau (결제)")
            
            # # 원본 페이지 링크 버튼
            # st.link_button(
            #     "🔗 Tableau Public 원본 페이지 열기",
            #     TABLEAU_URL_2,
            #     use_container_width=False
            # )
            
            embed_url_2 = f"{TABLEAU_URL_2}?:embed=yes&:showVizHome=no&:toolbar=yes"
            st.components.v1.iframe(src=embed_url_2, width=1200, height=700, scrolling=True)
            # st.markdown(f"### Tableau 시각화 원본 URL : ",{TABLEAU_URL_2})
            
            st.divider()
            
            st.markdown(f"**Tableau 원본 URL** : [원본 페이지 바로가기]({TABLEAU_URL_2})")

