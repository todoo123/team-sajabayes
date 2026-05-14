"""
LLM 서비스 모듈 - Gemini API 연동
"""

from google import genai
import json
from survey_data import SURVEY_ITEMS

MODEL_NAME = "gemini-3-flash-preview"


def init_gemini(api_key):
    """
    Gemini API 초기화 및 클라이언트 반환
    """
    client = genai.Client(api_key=api_key)
    return client


def get_survey_context():
    """
    설문 문항 정보를 LLM이 이해할 수 있는 텍스트로 변환
    """
    context = ""
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        question = item["question"]
        options = item["options"]
        
        context += f"\n[{q_id}] {question}\n"
        context += f"  - 문항 유형: {q_type}\n"
        context += f"  - 선택지:\n"
        
        for opt in options:
            context += f"    • {opt['label']} (value: {opt['value']})\n"
        
        if q_type == "single":
            context += f"  - 응답 방식: 하나만 선택\n"
        elif q_type == "ranking":
            select_count = item.get("select_count", 3)
            context += f"  - 응답 방식: {select_count}개를 순위대로 선택\n"
        elif q_type == "multiple":
            context += f"  - 응답 방식: 해당하는 것 모두 선택\n"
    
    return context


def extract_text(response):
    """
    Gemini 응답에서 텍스트만 추출
    """
    text_parts = [part.text for part in response.candidates[0].content.parts if hasattr(part, 'text')]
    return "".join(text_parts)


def generate_personas(client, business_description, count=3):
    """
    사업 설명을 기반으로 타겟 고객 페르소나 3개 생성
    
    Args:
        client: Gemini 클라이언트
        business_description: 사업 설명 문자열
        count: 생성할 페르소나 개수 (기본 3개)
    
    Returns:
        페르소나 리스트 [{"id": 1, "persona": "..."}, ...]
    """
    survey_context = get_survey_context()
    
    prompt = f"""당신은 마케팅 전문가입니다. 아래 사업의 주요 타겟 고객 페르소나를 {count}개 생성해주세요.

## 사업 설명
{business_description}

## 참고할 설문 문항 정보
아래 설문 문항들을 참고하여 페르소나를 구체적으로 작성해주세요.
{survey_context}

## 요청사항
1. 서로 다른 특성을 가진 {count}개의 페르소나를 생성해주세요.
2. 각 페르소나는 다음을 포함해야 합니다:
   - 인구통계: 성별, 연령대, 거주지역
   - 경제적 특성: 직업, 소득 수준
   - 라이프스타일: 관심사, 취미, 여가 활동
   - 소비 성향: 구매 패턴, 선호 채널, 중요 가치

## 출력 형식
반드시 아래 JSON 형식으로만 출력해주세요. 다른 설명 없이 JSON만 출력하세요.
```json
[
  {{"id": 1, "title": "페르소나 제목", "persona": "페르소나 설명 2~3문장"}},
  {{"id": 2, "title": "페르소나 제목", "persona": "페르소나 설명 2~3문장"}},
  {{"id": 3, "title": "페르소나 제목", "persona": "페르소나 설명 2~3문장"}}
]
```"""

    response = client.models.generate_content(
        model=MODEL_NAME,
        contents=prompt
    )
    
    text = extract_text(response)
    
    # JSON 파싱
    try:
        # 마크다운 코드블록 제거
        if "```json" in text:
            text = text.split("```json")[1].split("```")[0]
        elif "```" in text:
            text = text.split("```")[1].split("```")[0]
        
        personas = json.loads(text.strip())
        return personas
    except json.JSONDecodeError as e:
        print(f"JSON 파싱 오류: {e}")
        print(f"원본 텍스트: {text}")
        return None


def generate_survey_responses(client, persona):
    """
    페르소나를 기반으로 설문 응답 생성
    
    Args:
        client: Gemini 클라이언트
        persona: 페르소나 문자열
    
    Returns:
        응답 딕셔너리 {"X0001": 1, "X0002": [1, 3, 2], ...}
    """
    prompt = f"""당신은 아래 페르소나를 가진 사람입니다. 각 설문 문항에 이 페르소나 입장에서 응답해주세요.

## 페르소나
{persona}

## 설문 문항
"""
    
    for item in SURVEY_ITEMS:
        q_id = item["id"]
        q_type = item["type"]
        question = item["question"]
        options = item["options"]
        
        prompt += f"\n[{q_id}] {question}\n"
        prompt += "선택지:\n"
        for opt in options:
            prompt += f"  - value: {opt['value']}, label: {opt['label']}\n"
        
        if q_type == "single":
            prompt += "→ 하나의 value를 숫자로 응답\n"
        elif q_type == "ranking":
            select_count = item.get("select_count", 3)
            prompt += f"→ {select_count}개의 value를 순위대로 배열로 응답 (예: [1, 3, 2])\n"
        elif q_type == "multiple":
            prompt += "→ 선택한 value들을 배열로 응답 (예: [1, 3, 5])\n"
    
    prompt += """
## 출력 형식
반드시 아래 JSON 형식으로만 출력해주세요. 다른 설명 없이 JSON만 출력하세요.
```json
{
  "X0001": 응답값,
  "X0002": 응답값,
  ...
}
```"""

    response = client.models.generate_content(
        model=MODEL_NAME,
        contents=prompt
    )
    
    text = extract_text(response)
    
    # JSON 파싱
    try:
        if "```json" in text:
            text = text.split("```json")[1].split("```")[0]
        elif "```" in text:
            text = text.split("```")[1].split("```")[0]
        
        responses = json.loads(text.strip())
        return responses
    except json.JSONDecodeError as e:
        print(f"JSON 파싱 오류: {e}")
        print(f"원본 텍스트: {text}")
        return None


def test_connection(client):
    """
    Gemini API 연결 테스트
    """
    try:
        response = client.models.generate_content(
            model=MODEL_NAME,
            contents="안녕하세요. 연결 테스트입니다. '연결 성공'이라고만 답해주세요."
        )
        text_parts = [part.text for part in response.candidates[0].content.parts if hasattr(part, 'text')]
        return True, "".join(text_parts)
    except Exception as e:
        return False, str(e)


if __name__ == "__main__":
    
    api_key = "실제 API 키로 교체하세요"
    
    if not api_key:
        print("GEMINI_API_KEY 환경변수를 설정해주세요.")
        print("export GEMINI_API_KEY='your-api-key-here'")
    else:
        print("Gemini 클라이언트 초기화 중...")
        client = init_gemini(api_key)
        
        print("\n연결 테스트 중...")
        success, message = test_connection(client)
        
        if success:
            print(f"✅ 연결 성공: {message}")
        else:
            print(f"❌ 연결 실패: {message}")
            exit()
        
        # 페르소나 생성 테스트
        print("\n" + "=" * 50)
        print("페르소나 생성 테스트")
        print("=" * 50)
        
        test_business = "20-30대 직장인을 위한 건강 도시락 배달 서비스"
        print(f"\n사업 설명: {test_business}")
        print("\n페르소나 3개 생성 중...")
        
        personas = generate_personas(client, test_business)
        
        if personas:
            print("\n생성된 페르소나:")
            for p in personas:
                print(f"\n[{p['id']}] {p['title']}")
                print(f"    {p['persona']}")
            
            # 첫 번째 페르소나로 응답 생성 테스트
            print("\n" + "=" * 50)
            print("설문 응답 생성 테스트 (페르소나 1번 사용)")
            print("=" * 50)
            
            selected_persona = personas[0]
            print(f"\n선택된 페르소나: [{selected_persona['id']}] {selected_persona['title']}")
            print("\n설문 응답 생성 중...")
            
            responses = generate_survey_responses(client, selected_persona['persona'])
            
            if responses:
                print("\n생성된 응답:")
                for q_id, answer in responses.items():
                    item = next((i for i in SURVEY_ITEMS if i["id"] == q_id), None)
                    if item:
                        print(f"[{q_id}] {item['question']}: {answer}")
            else:
                print("응답 생성 실패")
        else:
            print("페르소나 생성 실패")