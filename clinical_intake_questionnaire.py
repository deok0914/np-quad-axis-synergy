"""
Structured Multi-Lineage Clinical Patient Intake Questionnaire & Bayesian Phenotype Compiler
(`clinical_intake_questionnaire.py` — NP Quad-Axis v5.3).

Transforms real-world patient-askable clinical history questions — rather than formula-indication
jargon (`방의`) — into calibrated `Observable Clinical Phenotype Vectors (CPV, S001..S136)`,
explicit negative ruling-out evidence (`-0.8`), quantitative numeric triggers, constitutional
log-odds (`Sasang 4-Type` + `9-Type Phenotypes`), medication safety flags, and `QTMIG 53-LPF`
posterior inference inputs.

Integrates:
  1. Complete real-world 2-page Korean Medicine clinic patient intake form (chief complaints &
     duration, Western medications/supplements, past diagnoses/surgeries, cold/heat & tie-breaker,
     sweat & post-sweat body response, fluid liters & water temperature, cravings/alcohol/smoking/liver,
     meals/appetite/upper-GI/esophageal sticking/reflux/nausea triggers, bowel frequency/consistency/
     bowel-urgency psychology/diarrhea exhaustion, daytime & nocturnal urination/edema/post-exercise swelling,
     chest palpitations/physical chest blockage/tight-collar intolerance, sleep hours/awakenings/pre-event
     sleep latency/coffee sensitivity, menstrual cycle/flow/11 peri-menstrual patterns/obstetric history,
     neck-head-dizziness-anemia-LASIK-dry-eye-throat-rhinitis, easy bruising/metal allergy/sensitive skin/
     fatigue myalgia/numbness/muscle twitching, 13-site joint pain, annual cold frequency/type/fever/
     bitter-taste appetite shift, stress-overwork breakdown pattern, and #1 daily condition driver),
     including explicit `✓` (confirmed) and `?` (uncertain / ambiguous = 0.42x partial likelihood) states.
  2. Dedicated Psychology, Emotion, Sleep Architecture, Personality/Temperament, Stress Somatization,
     Vivid Dreams/Bruxism, and Sensory Hypersensitivity modules harmoniously woven into the intake.
  3. Patient-observable diagnostic questions synthesized across Shanghan-Jingui, Sasang Medicine
     (`KS-15 / QSCC II / SSCQ-P` 소증), Wenbing mucosal heat-dryness dynamics, and 10 Modern
     Specialized Clinical Divisions, plus an optional Clinician Physical/Lab Examination add-on.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Tuple


UNCERTAIN_WEIGHT_FACTOR: float = 0.42


def _opt(
    opt_id: str,
    label_ko: str,
    cpv: Optional[Dict[str, float]] = None,
    const_shift: Optional[Dict[str, float]] = None,
    lineage_tags: Optional[List[str]] = None,
) -> Dict[str, Any]:
    return {
        "id": opt_id,
        "label_ko": label_ko,
        "cpv": cpv or {},
        "const_shift": const_shift or {},
        "lineage_tags": lineage_tags or [],
    }


# ==============================================================================
# 1. 16-Section Patient-Facing Clinical Intake Questionnaire Catalog
# ==============================================================================
CLINICAL_INTAKE_SECTIONS: List[Dict[str, Any]] = [
    {
        "section_id": "sec01_thermal",
        "order": 1,
        "short_title_ko": "01 · 추위·더위·상열",
        "title_ko": "01. 추위 · 더위 · 손발/하복 온도 · 안면홍조(상열감)",
        "subtitle_ko": "평소 체온 감각, 유난히 시린 부위, 잠자리 온도 선호 및 열이 달아오르는 상황을 선택해 주세요.",
        "lineage_Pill": "상한 한열 · 사상 한열소증 · 온병 조열",
        "questions": [
            {
                "id": "Q01_cold_grade",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 추위를 타는 정도는 어떠신가요?",
                "options": [
                    _opt("none", "거의 안 탄다", cpv={"S009": -0.75}, const_shift={"sasang_soyang": 0.8, "sasang_taeeum": 0.5, "sasang_soeum": -0.9}, lineage_tags=["sasang"]),
                    _opt("mild", "약간 탄다", cpv={"S009": 0.45}, const_shift={"sasang_soeum": 0.5}, lineage_tags=["sasang"]),
                    _opt("moderate", "보통이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("high", "많이 탄다", cpv={"S009": 1.15}, const_shift={"sasang_soeum": 1.5, "wangqi_yangxu": 1.5, "sasang_soyang": -0.8}, lineage_tags=["sasang", "shanghan"]),
                    _opt("extreme", "어마어마하게 탄다", cpv={"S009": 1.60, "S085": 0.70}, const_shift={"sasang_soeum": 2.2, "wangqi_yangxu": 2.4, "sasang_soyang": -1.4}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
            {
                "id": "Q01_cold_parts",
                "type": "multi_check",
                "prompt_ko": "평소 유난히 차갑거나 시린 신체 부위를 모두 표시해 주세요.",
                "options": [
                    _opt("hands", "손이 차다", cpv={"S009": 0.55, "S103": 0.35}, const_shift={"sasang_soeum": 0.6}, lineage_tags=["shanghan", "sasang"]),
                    _opt("feet", "발이 차다", cpv={"S009": 0.65}, const_shift={"sasang_soeum": 0.6, "wangqi_yangxu": 0.7}, lineage_tags=["shanghan", "sasang"]),
                    _opt("lower_abdomen", "아랫배가 차다", cpv={"S009": 0.55, "S085": 0.55, "S097": 0.45}, const_shift={"sasang_soeum": 0.9, "wangqi_yangxu": 0.9}, lineage_tags=["shanghan", "sasang"]),
                    _opt("knees_legs", "무릎이나 하체가 시리다", cpv={"S017": 0.75, "S016": 0.55}, const_shift={"wangqi_yangxu": 0.8}, lineage_tags=["shanghan", "modern"]),
                    _opt("mid_back", "등 한가운데(날개뼈 사이)가 손바닥 크기만큼 차고 시리다", cpv={"S109": 1.35}, const_shift={"wangqi_yangxu": 0.7}, lineage_tags=["shanghan"]),
                ],
            },
            {
                "id": "Q01_cold_habits",
                "type": "multi_check",
                "prompt_ko": "추위·냉감과 관련된 평소 생활 양상에 해당하는 항목을 표시해 주세요.",
                "options": [
                    _opt("winter_socks", "겨울에 양말을 신고 잘 때가 많다", cpv={"S009": 0.65}, const_shift={"sasang_soeum": 0.6, "wangqi_yangxu": 0.8}, lineage_tags=["sasang"]),
                    _opt("electric_mat", "날씨가 추우면 전기장판·온수매트 켜는 것을 좋아한다", cpv={"S009": 0.45, "S107": 0.35}, const_shift={"sasang_soeum": 0.6}, lineage_tags=["sasang"]),
                    _opt("hate_ac_fan", "여름에도 선풍기나 에어컨 찬 바람이 직접 닿는 것이 싫다", cpv={"S009": 0.60, "S095": 0.55}, const_shift={"sasang_soeum": 0.9, "wangqi_qixu": 0.6}, lineage_tags=["shanghan", "sasang"]),
                    _opt("ice_spot", "(겨울에는) 몸의 어느 한 부위가 얼음장처럼 차고 시리다", cpv={"S009": 0.85, "S109": 0.50}, const_shift={"wangqi_yangxu": 1.2}, lineage_tags=["shanghan"]),
                    _opt("raynaud_tips", "추운 곳에 가면 손발 끝이 하얗거나 청자색으로 변하며 저리다", cpv={"S135": 0.95, "S009": 0.65}, const_shift={"wangqi_xueyu": 1.1, "wangqi_yangxu": 0.9}, lineage_tags=["shanghan", "modern"]),
                    _opt("alternating_chills_heat", "으슬으슬 춥다가 다시 열이 오르는 상태가 번갈아 나타난다", cpv={"S007": 1.30}, const_shift={}, lineage_tags=["shanghan", "wenbing"]),
                ],
            },
            {
                "id": "Q01_pelvic_cold",
                "type": "multi_check",
                "prompt_ko": "하복부·골반 냉감 및 분비물 관련 항목(해당 시 표시):",
                "options": [
                    _opt("leukorrhea_freq", "평소 냉(질 분비물)이 많은 편이다", cpv={"S128": 0.75}, const_shift={"wangqi_tanshi": 0.5}, lineage_tags=["modern", "shanghan"]),
                    _opt("leukorrhea_cold_gush", "몸이 추우면 냉이 왈칵 쏟아지는 느낌이 든다", cpv={"S128": 0.80, "S009": 0.55}, const_shift={"wangqi_yangxu": 0.9, "sasang_soeum": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("post_coital_pain", "성관계 후 하복통이나 골반통이 있다", cpv={"S070": 0.90, "S128": 0.85}, const_shift={"wangqi_xueyu": 1.0}, lineage_tags=["modern", "shanghan"]),
                    _opt("non_period_clump_pain", "생리기간이 아닐 때도 아랫배가 뭉치거나 아플 때가 있다", cpv={"S070": 1.05, "S098": 0.65}, const_shift={"wangqi_xueyu": 1.0}, lineage_tags=["shanghan"]),
                    _opt("abdomen_hotpack", "아랫배에 핫팩·온찜질을 하면 편해서 자주 한다", cpv={"S107": 0.95, "S009": 0.45}, const_shift={"sasang_soeum": 0.8, "wangqi_yangxu": 0.8}, lineage_tags=["shanghan", "sasang"]),
                ],
            },
            {
                "id": "Q01_tiebreaker",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "추위·더위를 크게 타지 않는 분이라면 → 그래도 굳이 말하자면 어느 쪽을 좀 더 타시나요?",
                "options": [
                    _opt("lean_cold", "굳이 말하자면 추위를 좀 더 탄다", cpv={"S009": 0.40}, const_shift={"sasang_soeum": 0.7, "wangqi_yangxu": 0.5}, lineage_tags=["sasang"]),
                    _opt("balanced", "둘 다 거의 비슷하다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("lean_heat", "굳이 말하자면 더위를 좀 더 탄다", cpv={"S003": 0.35}, const_shift={"sasang_soyang": 0.8, "sasang_taeeum": 0.5}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q01_heat_grade",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 더위를 타는 정도는 어떠신가요?",
                "options": [
                    _opt("none", "거의 안 탄다", cpv={"S003": -0.65}, const_shift={"sasang_soeum": 0.6, "sasang_soyang": -0.6}, lineage_tags=["sasang"]),
                    _opt("mild", "약간 탄다", cpv={"S084": 0.35}, const_shift={"sasang_soyang": 0.4}, lineage_tags=["sasang"]),
                    _opt("moderate", "보통이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("high", "많이 탄다", cpv={"S003": 0.85, "S084": 0.75}, const_shift={"sasang_soyang": 1.3, "sasang_taeeum": 0.9, "wangqi_shire": 1.0, "sasang_soeum": -1.0}, lineage_tags=["sasang", "wenbing"]),
                    _opt("extreme", "어마어마하게 탄다", cpv={"S003": 1.35, "S084": 1.05, "S021": 0.70}, const_shift={"sasang_soyang": 1.9, "sasang_taeeum": 1.1, "wangqi_shire": 1.4, "sasang_soeum": -1.6}, lineage_tags=["sasang", "wenbing"]),
                ],
            },
            {
                "id": "Q01_heat_habits",
                "type": "multi_check",
                "prompt_ko": "열감·손발 온도와 관련된 평소 생활 양상에 해당하는 항목을 표시해 주세요.",
                "options": [
                    _opt("warm_hands_feet", "평소 손발이 따뜻한 편이다", cpv={"S009": -0.70}, const_shift={"sasang_soyang": 0.7, "sasang_taeeum": 0.7, "sasang_soeum": -0.8}, lineage_tags=["sasang"]),
                    _opt("burning_palms_soles", "(여름이나 밤에는) 손발이 따뜻한 정도가 아니라 열이 나고 화끈거린다", cpv={"S008": 1.35}, const_shift={"wangqi_yinxu": 1.8, "sasang_soyang": 1.1}, lineage_tags=["wenbing", "sasang"]),
                    _opt("cool_bedding", "따뜻한 잠자리보다는 차라리 서늘하게 자야 몸이 더 편하고 컨디션이 좋다", cpv={"S008": 0.65, "S084": 0.60}, const_shift={"sasang_soyang": 1.2, "sasang_soeum": -1.0}, lineage_tags=["sasang", "wenbing"]),
                    _opt("cold_shower", "봄·가을에도 찬물 샤워를 하는 것을 좋아한다", cpv={"S003": 0.85, "S021": 0.55}, const_shift={"sasang_soyang": 1.3, "sasang_taeeum": 0.8, "sasang_soeum": -1.3}, lineage_tags=["sasang"]),
                    _opt("night_dry_heat", "밤에 잘 때 몸에서 열감이 올라왔다가 아침이 되면 서늘해진다", cpv={"S005": 1.30}, const_shift={"wangqi_yinxu": 1.3}, lineage_tags=["wenbing"]),
                ],
            },
            {
                "id": "Q01_flush_triggers",
                "type": "multi_check",
                "prompt_ko": "얼굴이 쉽게 붉어지거나(안면홍조) 상체로 열이 자주 달아오른다면, 주로 언제 그런가요?",
                "options": [
                    _opt("stress_tension", "긴장하거나 당황할 때 · 신경을 많이 쓸 때", cpv={"S084": 0.85, "S012": 0.65, "S045": 0.55}, const_shift={"sasang_soyang": 0.9, "wangqi_qiyu": 1.0}, lineage_tags=["sasang", "modern"]),
                    _opt("afternoon_evening", "오후 늦게나 저녁·밤이 되면 은은하게 열이 오른다", cpv={"S004": 0.90, "S008": 0.75}, const_shift={"wangqi_yinxu": 1.2, "wangqi_shire": 0.8}, lineage_tags=["wenbing"]),
                    _opt("after_meal_spicy", "식사 직후나 조금만 매운 것·따뜻한 것을 먹을 때", cpv={"S084": 0.75, "S086": 0.50}, const_shift={"sasang_soyang": 0.8, "sasang_taeeum": 0.7}, lineage_tags=["sasang"]),
                    _opt("menopause_cycle", "갱년기 또는 생리 전후로 수시로 확 달아오른다", cpv={"S056": 1.25, "S008": 0.70}, const_shift={"wangqi_yinxu": 1.1}, lineage_tags=["modern", "wenbing"]),
                    _opt("upper_heat_lower_cold", "아랫배·발은 차가운데 얼굴과 가슴 위로만 열이 치밀어 오른다", cpv={"S069": 0.85, "S009": 0.55, "S084": 0.65}, const_shift={"sasang_soeum": 0.6, "wangqi_yinxu": 0.6}, lineage_tags=["shanghan", "sasang"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec02_sweat_stamina",
        "order": 2,
        "short_title_ko": "02 · 땀·체력",
        "title_ko": "02. 땀(한출) 양상 · 땀 뺀 뒤 몸의 반응 · 기초 체력",
        "subtitle_ko": "평소 땀의 양과 부위, 운동·사우나로 땀을 흘린 직후 몸이 가벼운지 지치는지는 체질과 표리 허실 판별의 핵심입니다.",
        "lineage_Pill": "사상 한출소증 핵심 · 상한 영위 · 온병 습열/음허",
        "questions": [
            {
                "id": "Q02_sweat_amount",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 땀이 나는 양은 어느 정도인가요?",
                "options": [
                    _opt("almost_none", "땀이 거의 안 난다", cpv={"S001": 0.55}, const_shift={"sasang_soeum": 0.9, "sasang_taeeum": -0.8}, lineage_tags=["shanghan", "sasang"]),
                    _opt("low", "적은 편이다", cpv={}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["sasang"]),
                    _opt("normal", "보통이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("high", "많은 편이다", cpv={"S010": 0.70, "S083": 0.45}, const_shift={"sasang_taeeum": 1.3, "wangqi_qixu": 0.6}, lineage_tags=["sasang", "shanghan"]),
                    _opt("profuse", "조금만 움직여도 땀이 비 오듯 쏟아진다", cpv={"S010": 1.25, "S003": 0.55}, const_shift={"sasang_taeeum": 1.5, "wangqi_qixu": 1.2}, lineage_tags=["shanghan", "sasang"]),
                ],
            },
            {
                "id": "Q02_sweat_parts",
                "type": "multi_check",
                "prompt_ko": "땀이 유난히 많이 나는 부위를 모두 표시해 주세요.",
                "options": [
                    _opt("hands_feet", "손 · 발 (손발에 땀이 잘 참)", cpv={"S094": 0.80}, const_shift={"sasang_soeum": 0.6, "wangqi_qiyu": 0.6}, lineage_tags=["sasang"]),
                    _opt("head_scalp", "머리 · 두피", cpv={"S084": 1.05}, const_shift={"sasang_soyang": 1.1, "sasang_taeeum": 0.8}, lineage_tags=["sasang", "wenbing"]),
                    _opt("face", "얼굴 · 코 주변", cpv={"S084": 0.95}, const_shift={"sasang_soyang": 0.9, "sasang_taeeum": 0.8}, lineage_tags=["sasang"]),
                    _opt("upper_body", "상체 · 가슴 · 등", cpv={"S084": 0.65, "S010": 0.55}, const_shift={"sasang_taeeum": 0.9, "sasang_soyang": 0.6}, lineage_tags=["sasang"]),
                    _opt("lower_body", "하체 · 다리", cpv={"S016": 0.40}, const_shift={}, lineage_tags=["modern"]),
                    _opt("armpit", "겨드랑이", cpv={"S094": 0.45}, const_shift={"wangqi_shire": 0.5}, lineage_tags=["modern"]),
                    _opt("groin", "사타구니 · 회음부 (습하고 땀이 참)", cpv={"S115": 0.95}, const_shift={"wangqi_shire": 1.3}, lineage_tags=["modern", "wenbing"]),
                ],
            },
            {
                "id": "Q02_sweat_character",
                "type": "multi_check",
                "prompt_ko": "특이한 땀 양상이 있다면 표시해 주세요.",
                "options": [
                    _opt("night_sweat", "잠잘 때 식은땀(도둑땀)이 나서 깨어 보면 베개나 옷이 젖어 있다", cpv={"S008": 1.25}, const_shift={"wangqi_yinxu": 1.5}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("wind_chill_sweat", "살짝 식은땀이 나면서 바람만 스쳐도 으슬으슬 한기가 든다", cpv={"S095": 1.35}, const_shift={"wangqi_qixu": 0.8}, lineage_tags=["shanghan"]),
                    _opt("sticky_sweat", "땀이 끈적거리거나 옷에 노랗게 배며 땀이 나도 몸이 전혀 개운치 않다", cpv={"S111": 1.35, "S004": 0.70}, const_shift={"wangqi_shire": 1.5}, lineage_tags=["wenbing"]),
                ],
            },
            {
                "id": "Q02_post_sweat",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "운동·목욕·사우나로 땀을 빼고 난 뒤 몸 상태는 주로 어떠신가요?",
                "options": [
                    _opt("refreshing", "몸이 가볍고 상쾌·개운하다", cpv={"S083": 1.50, "S078": -0.80}, const_shift={"sasang_taeeum": 2.6, "sasang_soeum": -2.0}, lineage_tags=["sasang"]),
                    _opt("neutral", "별다른 차이가 없다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("exhausted", "오히려 나른하고 기운이 빠지며 지치거나 어지럽다", cpv={"S078": 1.50, "S083": -0.80}, const_shift={"sasang_soeum": 2.4, "wangqi_qixu": 1.6, "sasang_taeeum": -1.8}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
            {
                "id": "Q02_stamina",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 본인이 느끼는 기초 체력은 어느 쪽에 가깝나요?",
                "options": [
                    _opt("weak", "체력이 약하고 조금만 무리해도 쉽게 피곤하다", cpv={"S082": 1.10, "S010": 0.65}, const_shift={"sasang_soeum": 1.4, "wangqi_qixu": 1.8}, lineage_tags=["sasang", "modern"]),
                    _opt("ptosis_droop", "오후만 되면 눈꺼풀이 무겁게 처지고 목소리·팔다리 기운이 푹 꺼진다", cpv={"S046": 1.35, "S082": 0.70}, const_shift={"sasang_soeum": 1.3, "wangqi_qixu": 2.0}, lineage_tags=["modern", "sasang"]),
                    _opt("average", "평균 정도이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("strong", "체력이 좋아서 웬만해선 피로를 잘 모른다", cpv={"S082": -0.80, "S010": -0.60}, const_shift={"sasang_taeeum": 1.1, "sasang_soyang": 0.7, "sasang_soeum": -1.2}, lineage_tags=["sasang"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec03_drinking_thirst",
        "order": 3,
        "short_title_ko": "03 · 음수·갈증",
        "title_ko": "03. 하루 음수량 · 좋아하는 물 온도 · 갈증 및 건조",
        "subtitle_ko": "하루에 마시는 수분 총량(물+음료+커피)과 선호하는 물 온도, 입마름의 성질을 확인합니다.",
        "lineage_Pill": "사상 음수소증 · 상한 수역 · 온병 진액",
        "questions": [
            {
                "id": "Q03_water_liters",
                "type": "numeric",
                "unit_ko": "리터(L)",
                "min": 0.1,
                "max": 8.0,
                "step": 0.1,
                "placeholder": "예: 1.5",
                "prompt_ko": "하루 총 음수량 (물 + 음료수 + 커피 모두 합쳐 대략 몇 리터)",
            },
            {
                "id": "Q03_water_temp",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 마시기 편하고 좋아하는 물의 온도는 어느 쪽인가요?",
                "options": [
                    _opt("cold", "얼음물 · 찬 물을 좋아한다", cpv={"S021": 1.05, "S085": -0.80}, const_shift={"sasang_soyang": 1.8, "sasang_taeeum": 0.6, "sasang_soeum": -1.8}, lineage_tags=["sasang", "wenbing"]),
                    _opt("room", "미지근한 상온수가 가장 편하다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("warm", "따뜻한 물을 좋아한다 (찬물을 마시면 속이 차거나 불편함)", cpv={"S085": 1.45, "S021": -0.80}, const_shift={"sasang_soeum": 2.3, "wangqi_yangxu": 1.8, "sasang_soyang": -1.6}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
            {
                "id": "Q03_thirst_signs",
                "type": "multi_check",
                "prompt_ko": "갈증 및 입·피부 건조에 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("abnormal_thirst", "내가 생각하기에 비정상적인 갈증이 있다 ('왜 나는 이렇게 목이 자주 마르지?' 하는 느낌)", cpv={"S021": 1.20, "S123": 0.45}, const_shift={"sasang_soyang": 0.8, "wangqi_yinxu": 0.9}, lineage_tags=["wenbing", "modern"]),
                    _opt("dry_lips_skin", "(물을 자주 마셔도) 입술이나 피부의 건조 증상이 심하다", cpv={"S023": 0.95, "S135": 0.50}, const_shift={"wangqi_yinxu": 1.3}, lineage_tags=["wenbing"]),
                    _opt("parched_mouth", "입안이 바짝바짝 마르는 증상이 자주 생긴다 (특히 밤이나 새벽)", cpv={"S023": 1.25}, const_shift={"wangqi_yinxu": 1.4}, lineage_tags=["wenbing"]),
                    _opt("rinse_no_swallow", "입안은 마르는데 막상 물을 많이 삼키기는 싫고 입만 축이고 싶다", cpv={"S112": 1.35, "S022": 0.90}, const_shift={"wangqi_xueyu": 1.0}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("water_regurg", "목이 말라 물을 마시면 위에서 출렁거리며 잘 안 내려가거나 토할 것 같다", cpv={"S096": 1.50, "S071": 0.85}, const_shift={}, lineage_tags=["shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec04_taste_liver",
        "order": 4,
        "short_title_ko": "04 · 기호·간담",
        "title_ko": "04. 음식 기호 · 술 · 담배 · 간담(지방간/간수치)",
        "subtitle_ko": "유난히 당기는 맛, 음주·흡연량과 술에 대한 신체 반응, 간담 대사 이력을 확인합니다.",
        "lineage_Pill": "본초 오미 · 간담 습열/담습 대사",
        "questions": [
            {
                "id": "Q04_cravings",
                "type": "multi_check",
                "prompt_ko": "유난히 좋아하거나 자주 당기는 음식·맛이 있다면 표시해 주세요.",
                "options": [
                    _opt("sweet_snack", "단 것, 빵·과자, 군것질을 매우 좋아한다", cpv={"S107": 0.45, "S123": 0.40}, const_shift={"wangqi_tanshi": 0.8}, lineage_tags=["shanghan", "modern"]),
                    _opt("spicy", "매운 것을 유난히 좋아한다", cpv={"S027": 0.35}, const_shift={"wangqi_shire": 0.6}, lineage_tags=["modern"]),
                    _opt("salty", "짠 것을 유난히 좋아한다", cpv={"S034": 0.35}, const_shift={}, lineage_tags=["modern"]),
                    _opt("sour", "신 것을 유난히 좋아한다", cpv={"S045": 0.30}, const_shift={}, lineage_tags=["modern"]),
                    _opt("bitter", "쓴 것을 유난히 좋아한다", cpv={"S084": 0.30}, const_shift={"sasang_soyang": 0.4}, lineage_tags=["modern"]),
                    _opt("greasy_meat", "삼겹살·튀김 등 기름진 육식을 유난히 좋아한다", cpv={"S114": 0.55, "S120": 0.45}, const_shift={"sasang_taeeum": 0.9, "wangqi_tanshi": 1.0}, lineage_tags=["sasang", "modern"]),
                ],
            },
            {
                "id": "Q04_alcohol_freq",
                "type": "numeric",
                "unit_ko": "회/주",
                "min": 0,
                "max": 14,
                "step": 1,
                "placeholder": "0",
                "prompt_ko": "술은 1주일에 대략 몇 번 마시나요? (안 마시면 0)",
            },
            {
                "id": "Q04_alcohol_amount",
                "type": "single_choice",
                "allow_uncertain": False,
                "prompt_ko": "1회 음주량은 어느 정도인가요?",
                "options": [
                    _opt("none", "전혀 안 마신다", cpv={}, const_shift={}, lineage_tags=["modern"]),
                    _opt("little", "조금 마신다 (1~3잔 이내)", cpv={}, const_shift={}, lineage_tags=["modern"]),
                    _opt("heavy", "많이 마신다 (소주 1병 이상 또는 주 3회 이상 과음)", cpv={"S120": 0.65, "S118": 0.55, "S004": 0.40}, const_shift={"wangqi_shire": 1.2, "sasang_taeeum": 0.7}, lineage_tags=["modern", "wenbing"]),
                ],
            },
            {
                "id": "Q04_alcohol_react",
                "type": "multi_check",
                "prompt_ko": "술을 조금만 마셔도 몸이 불편해진다면 해당하는 반응을 표시해 주세요.",
                "options": [
                    _opt("flush", "얼굴·몸이 금방 빨개진다", cpv={"S084": 0.45}, const_shift={"sasang_soyang": 0.5}, lineage_tags=["modern"]),
                    _opt("palpitation", "가슴이 심하게 두근거린다", cpv={"S042": 0.55}, const_shift={"sasang_soeum": 0.5}, lineage_tags=["modern"]),
                    _opt("intolerant", "금방 취하거나 다음 날 두통·설사·숙취가 매우 심하다", cpv={"S028": 0.45, "S032": 0.40}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["modern", "sasang"]),
                ],
            },
            {
                "id": "Q04_smoking_packs",
                "type": "numeric",
                "unit_ko": "갑/일",
                "min": 0.0,
                "max": 4.0,
                "step": 0.5,
                "placeholder": "0",
                "prompt_ko": "담배는 하루 몇 갑 피우시나요? (비흡연 시 0)",
            },
            {
                "id": "Q04_liver_history",
                "type": "multi_check",
                "prompt_ko": "간담 관련 검사 소견이나 증상이 있다면 표시해 주세요.",
                "options": [
                    _opt("high_ast_alt", "건강검진에서 간수치(AST·ALT·GGT)가 높다고 들었다", cpv={"S120": 1.30}, const_shift={"wangqi_shire": 1.0, "sasang_taeeum": 0.8}, lineage_tags=["modern"]),
                    _opt("fatty_liver", "지방간이 있다는 진단을 받았다", cpv={"S120": 1.35, "S114": 0.55}, const_shift={"wangqi_tanshi": 1.4, "sasang_taeeum": 1.2}, lineage_tags=["modern", "sasang"]),
                    _opt("hbv_hcv", "B형 또는 C형 간염 환자(보균자 포함)이다", cpv={"S120": 1.05}, const_shift={}, lineage_tags=["modern"]),
                    _opt("ruq_heavy", "오른쪽 갈비뼈 아래가 자주 묵직하거나 답답하다", cpv={"S068": 0.95, "S015": 0.85}, const_shift={"wangqi_qiyu": 0.8}, lineage_tags=["shanghan", "modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec05_digestion_gi",
        "order": 5,
        "short_title_ko": "05 · 식욕·소화",
        "title_ko": "05. 식욕 · 소화(윗배) · 체기 · 식도 걸림 · 역류 · 메슥거림",
        "subtitle_ko": "식사량과 식사 속도, 위장 소화력, 명치 막힘, 속쓰림·역류, 메슥거리는 상황을 확인합니다.",
        "lineage_Pill": "사상 소화소증 · 상한 심하비/진수음 · 현대 소화기",
        "questions": [
            {
                "id": "Q05_meals_per_day",
                "type": "numeric",
                "unit_ko": "끼/일",
                "min": 1,
                "max": 5,
                "step": 1,
                "placeholder": "3",
                "prompt_ko": "하루 평균 규칙적으로 드시는 식사 횟수",
            },
            {
                "id": "Q05_appetite",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 식욕과 먹는 양, 식사 속도는 어떠신가요?",
                "options": [
                    _opt("poor_small", "식욕이 별로 없고 조금만 먹어도 금방 배가 불러 소식한다", cpv={"S026": 1.25, "S087": 1.35, "S086": -0.80}, const_shift={"sasang_soeum": 2.2, "wangqi_qixu": 1.4, "sasang_soyang": -1.4, "sasang_taeeum": -1.2}, lineage_tags=["sasang", "shanghan"]),
                    _opt("normal", "식욕과 먹는 양이 보통이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("strong_fast", "식욕이 좋고 식사 속도가 빠르며 배고픔을 잘 못 참는다", cpv={"S086": 1.35, "S026": -0.80, "S087": -0.80}, const_shift={"sasang_soyang": 1.9, "sasang_taeeum": 1.4, "sasang_soeum": -2.0}, lineage_tags=["sasang"]),
                    _opt("stress_binge", "평소엔 보통이나 스트레스 받으면 자극적인 음식·야식을 폭식한다", cpv={"S029": 0.85, "S045": 0.70, "S086": 0.55}, const_shift={"wangqi_qiyu": 1.1, "sasang_taeeum": 0.8}, lineage_tags=["modern", "sasang"]),
                ],
            },
            {
                "id": "Q05_stomach_function",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 위(胃; 윗배)의 소화 기능은 어떤 편인가요?",
                "options": [
                    _opt("bad", "나쁜 편이다 (밀가루·찬 것·기름진 것을 먹으면 쉽게 불편함)", cpv={"S087": 1.20, "S026": 0.90}, const_shift={"sasang_soeum": 1.9, "wangqi_qixu": 1.1}, lineage_tags=["sasang", "shanghan"]),
                    _opt("normal", "보통이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("good", "좋은 편이다 (무엇을 먹어도 위에서 소화가 잘 됨)", cpv={"S026": -0.80, "S087": -0.80}, const_shift={"sasang_soyang": 1.1, "sasang_taeeum": 1.1, "sasang_soeum": -1.5}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q05_dyspepsia_pattern",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "체기(식체)와 윗배 더부룩함 패턴 중 본인에게 가장 가까운 것은 무엇인가요?",
                "options": [
                    _opt("freq_block", "자주 체한다 (체하면 명치가 꽉 막히고 머리까지 아프거나 손발이 차가워짐)", cpv={"S029": 1.35, "S067": 1.05, "S087": 0.85}, const_shift={"sasang_soeum": 1.7}, lineage_tags=["shanghan", "sasang"]),
                    _opt("bloating_no_block", "식후 더부룩한 경우는 종종 있지만 심하게 체하지는 않는다", cpv={"S026": 0.85, "S067": 0.65}, const_shift={"sasang_soeum": 0.7, "wangqi_qixu": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("neither", "더부룩한 경우도 거의 없고 체하지도 않는다", cpv={"S026": -0.85, "S029": -0.85, "S067": -0.75}, const_shift={"sasang_soyang": 0.8, "sasang_taeeum": 0.8, "sasang_soeum": -1.2}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q05_upper_gi_signs",
                "type": "multi_check",
                "prompt_ko": "상부 위장관·식도 증상 중 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("esophageal_stick", "특이하게 음식이 목이나 가슴(식도)에 걸려서 잘 내려가지 않는 느낌이 자주 생긴다", cpv={"S041": 1.15, "S093": 0.75, "S119": 0.65}, const_shift={"sasang_taeyang": 1.2, "wangqi_qiyu": 1.1}, lineage_tags=["sasang", "shanghan", "modern"]),
                    _opt("freq_belch", "트림을 유난히 자주 한다", cpv={"S029": 0.85, "S067": 0.55}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("heartburn", "속쓰림이나 위가 타는 듯한 느낌이 자주 있다", cpv={"S027": 1.30, "S119": 0.70}, const_shift={"sasang_soyang": 0.6}, lineage_tags=["modern", "shanghan"]),
                    _opt("acid_food_reflux", "신물·쓴물이나 음식물이 식도·목으로 자주 역류한다", cpv={"S119": 1.40, "S027": 0.85}, const_shift={"wangqi_shire": 0.6}, lineage_tags=["modern"]),
                    _opt("epigastric_stuffy", "명치 바로 아래가 늘 그득하게 막혀 있거나 누르면 단단하고 답답하다", cpv={"S067": 1.35}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("stomach_splash", "공복이나 물 마신 뒤 움직이면 윗배(위장)에서 출렁출렁 물소리가 들린다", cpv={"S071": 1.45}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["shanghan"]),
                    _opt("smell_weak_stomach", "냄새에 민감하고 음식 비위가 약하다", cpv={"S028": 0.75, "S094": 0.55}, const_shift={"sasang_soeum": 0.9}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
            {
                "id": "Q05_nausea_triggers",
                "type": "multi_check",
                "prompt_ko": "속이 울렁거리거나 메슥거리는 느낌(오심)이 자주 생긴다면 주로 언제인가요?",
                "options": [
                    _opt("morning_brush", "아침 기상 직후나 양치질할 때 헛구역질·메슥거림이 난다", cpv={"S028": 1.05, "S025": 0.55}, const_shift={"wangqi_tanshi": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("fasting_hungry", "공복이 길어지거나 피곤할 때 속이 쓰리고 울렁거린다", cpv={"S028": 0.80, "S027": 0.65}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("greasy_flour", "기름진 음식이나 밀가루 음식을 먹은 뒤", cpv={"S028": 0.85, "S087": 0.75}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["sasang"]),
                    _opt("stress_nervous", "신경을 많이 쓰거나 긴장·스트레스 받을 때 위가 멈추며 울렁거린다", cpv={"S094": 1.15, "S028": 0.85}, const_shift={"sasang_soeum": 1.0, "wangqi_qiyu": 1.2}, lineage_tags=["sasang", "shanghan"]),
                    _opt("motion_dizzy", "차 멀미를 잘 하거나 어지럼증과 함께 속이 울렁거린다", cpv={"S028": 0.90, "S074": 0.95, "S071": 0.55}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec06_bowel",
        "order": 6,
        "short_title_ko": "06 · 대변·장",
        "title_ko": "06. 대변 횟수 · 굳기 · 배변에 대한 민감도 · 가스 · 설사",
        "subtitle_ko": "하루 대변을 못 봤을 때 몸이 느끼는 불편감의 차이와 설사 후 기력 저하 여부는 체질·장관 병태의 중요한 지표입니다.",
        "lineage_Pill": "사상 대변소증 핵심 · 상한 승기/사심 · 현대 장내생태",
        "questions": [
            {
                "id": "Q06_stool_interval_days",
                "type": "numeric",
                "unit_ko": "일마다",
                "min": 1,
                "max": 10,
                "step": 1,
                "placeholder": "1",
                "prompt_ko": "대변 보는 간격: 며칠마다 보시나요? (매일 보면 1)",
            },
            {
                "id": "Q06_stool_per_day",
                "type": "numeric",
                "unit_ko": "회",
                "min": 1,
                "max": 10,
                "step": 1,
                "placeholder": "1",
                "prompt_ko": "대변 보는 날 기준 하루 몇 회 보시나요?",
            },
            {
                "id": "Q06_stool_form",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "대체적인 대변의 굳기(형태)는 어떠한가요?",
                "options": [
                    _opt("hard_pellet", "토끼똥처럼 작고 딱딱하게 마른 변이다", cpv={"S031": 1.40, "S032": -0.85}, const_shift={"wangqi_yinxu": 1.3}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("hard_dry", "굵고 딱딱해서 힘주어 봐야 하는 변비 경향이다", cpv={"S030": 1.30, "S032": -0.85}, const_shift={"sasang_soyang": 0.9}, lineage_tags=["shanghan", "sasang"]),
                    _opt("normal", "보통 (바나나 모양의 정상 변)", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("loose", "대체로 무르거나 풀어지는 경향이다", cpv={"S032": 1.15, "S030": -0.85}, const_shift={"sasang_soeum": 0.7, "sasang_taeeum": 0.6, "wangqi_qixu": 0.8}, lineage_tags=["shanghan", "sasang"]),
                    _opt("watery_alt", "물설사를 자주 하거나 변비와 설사가 번갈아 나타난다", cpv={"S032": 1.25, "S136": 1.10}, const_shift={"wangqi_qiyu": 0.8}, lineage_tags=["shanghan", "modern"]),
                ],
            },
            {
                "id": "Q06_stool_psychology",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "하루라도(혹은 아침에) 대변을 못 봤을 때 본인의 상태는 어느 쪽에 가깝나요?",
                "options": [
                    _opt("must_go_daily", "하루라도 혹은 아침에 대변을 못 보면 가슴·배가 매우 불편하고 컨디션이 나빠져 의식적으로 보려 노력한다", cpv={"S089": 1.50, "S088": -0.85}, const_shift={"sasang_soyang": 2.4, "sasang_soeum": -1.2}, lineage_tags=["sasang"]),
                    _opt("wait_for_signal", "아니다. 대변에 별 신경 쓰지 않고 2~3일에 한 번 보더라도 그냥 신호가 오면 본다", cpv={"S088": 1.15, "S089": -0.75}, const_shift={"sasang_soeum": 1.6, "sasang_taeeum": 0.5, "sasang_soyang": -1.3}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q06_bowel_signs",
                "type": "multi_check",
                "prompt_ko": "배변 및 장 상태와 관련해 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("taking_laxatives", "현재 변비약이나 변비 개선 건강식품을 복용 중이다", cpv={"S030": 0.90, "S031": 0.65}, const_shift={}, lineage_tags=["modern"]),
                    _opt("incomplete_sense", "대변을 본 뒤에도 덜 본 듯 시원치 않은 잔변감이 자주 있다", cpv={"S090": 1.25}, const_shift={"sasang_taeeum": 1.0, "wangqi_shire": 1.0}, lineage_tags=["sasang", "modern"]),
                    _opt("sticky_toilet", "대변이 변기에 끈적하게 달라붙어 물에 잘 안 내려가고 냄새가 심하다", cpv={"S118": 1.45, "S090": 0.70}, const_shift={"wangqi_shire": 1.6, "sasang_taeeum": 0.9}, lineage_tags=["modern", "wenbing"]),
                    _opt("bloating_gas", "평소 아랫배·배 전체에 가스가 많이 차서 빵빵하다", cpv={"S136": 1.15, "S026": 0.55}, const_shift={"wangqi_qiyu": 0.7}, lineage_tags=["modern", "shanghan"]),
                    _opt("freq_flatus", "방귀가 유난히 자주 나온다", cpv={"S136": 0.85}, const_shift={}, lineage_tags=["modern"]),
                    _opt("borborygmi", "배에서 꾸르륵거리는 물·가스 소리(장명)가 크게 나면서 설사하곤 한다", cpv={"S108": 1.40}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("mucus_blood", "변에 코 같은 점액이나 피가 섞여 나오거나 항문이 화끈거린다", cpv={"S033": 1.45}, const_shift={"wangqi_shire": 1.2}, lineage_tags=["wenbing", "shanghan"]),
                ],
            },
            {
                "id": "Q06_diarrhea_triggers",
                "type": "multi_check",
                "prompt_ko": "평소 설사를 자주 한다면 주로 어떤 음식이나 상황에서 생기나요?",
                "options": [
                    _opt("cold_dairy", "찬 음식, 얼음음료, 우유·유제품을 먹었을 때", cpv={"S085": 0.95, "S032": 0.95}, const_shift={"sasang_soeum": 1.4, "wangqi_yangxu": 1.2}, lineage_tags=["sasang", "shanghan"]),
                    _opt("greasy_flour", "기름진 고기(삼겹살 등)나 밀가루 음식을 먹었을 때", cpv={"S032": 0.80, "S090": 0.65}, const_shift={"sasang_soeum": 0.6, "wangqi_tanshi": 0.7}, lineage_tags=["sasang", "modern"]),
                    _opt("nervous_ibs", "시험·외출·회의 등 긴장하거나 신경을 쓸 때 배가 살살 아프며 설사함", cpv={"S094": 1.05, "S136": 1.05}, const_shift={"sasang_soeum": 0.9, "wangqi_qiyu": 1.1}, lineage_tags=["sasang", "modern"]),
                    _opt("dawn_diarrhea", "새벽 4~6시 무렵 아랫배가 싸늘하게 아파 깨서 설사함", cpv={"S032": 1.35, "S009": 0.55}, const_shift={"wangqi_yangxu": 1.6}, lineage_tags=["shanghan", "modern"]),
                    _opt("post_antibiotic", "항생제 복용이나 급성 장염을 앓은 뒤로 계속 장이 예민함", cpv={"S136": 1.35}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q06_diarrhea_impact",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "설사나 무른 변을 봤을 때 몸의 기력 변화는 어느 쪽인가요?",
                "options": [
                    _opt("exhausting", "설사를 하면 기운이 쫙 빠지고 지쳐서 일상생활이 불편하다", cpv={"S032": 1.05, "S078": 0.55}, const_shift={"sasang_soeum": 2.0, "wangqi_qixu": 1.4, "sasang_taeeum": -1.2}, lineage_tags=["sasang"]),
                    _opt("unbothered", "그냥 하루 한두 번 무르게 보는 정도라서 체력에 지장 없고 별 신경 안 쓴다", cpv={"S090": 0.75}, const_shift={"sasang_taeeum": 1.6, "sasang_soeum": -1.0}, lineage_tags=["sasang"]),
                    _opt("rarely_diarrhea", "평소 설사를 거의 하지 않는다", cpv={"S032": -0.70}, const_shift={}, lineage_tags=["sasang"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec07_urine_edema",
        "order": 7,
        "short_title_ko": "07 · 소변·부종",
        "title_ko": "07. 소변 횟수(낮/밤) · 배뇨 불편 · 거품뇨 · 부종(붓기)",
        "subtitle_ko": "참고로 깨어 있는 낮 시간의 평균 소변 횟수는 오전 1~2번, 오후 1~2번, 저녁 1~2번으로 총 4~6회입니다.",
        "lineage_Pill": "상한 오령/팔미 · 사상 수액 · 현대 신장병",
        "questions": [
            {
                "id": "Q07_day_urine_count",
                "type": "numeric",
                "unit_ko": "회/낮",
                "min": 1,
                "max": 25,
                "step": 1,
                "placeholder": "5",
                "prompt_ko": "깨어 있는 낮 시간 총 소변 횟수 (평균 4~6회)",
            },
            {
                "id": "Q07_night_urine_count",
                "type": "numeric",
                "unit_ko": "회/밤",
                "min": 0,
                "max": 10,
                "step": 1,
                "placeholder": "0",
                "prompt_ko": "밤에 잠자리에 든 뒤 소변 때문에 깨서 화장실 가는 횟수",
            },
            {
                "id": "Q07_urine_signs",
                "type": "multi_check",
                "prompt_ko": "배뇨 상태에 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("residual_urine", "소변을 본 뒤에도 덜 본 듯 잔뇨감이 자주 있고 찜찜하다", cpv={"S034": 0.75, "S035": 0.65}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("weak_stream", "소변이 시원하게 잘 안 나와서 아랫배에 힘을 줘야 나온다", cpv={"S097": 1.10, "S034": 0.85}, const_shift={"wangqi_yangxu": 1.0}, lineage_tags=["shanghan"]),
                    _opt("urgency", "소변이 한번 마려우면 참을 수가 없다 (절박뇨)", cpv={"S035": 0.90, "S091": 0.65}, const_shift={}, lineage_tags=["modern"]),
                    _opt("incontinence", "기침·재채기·운동 시 소변이 조금씩 새는 요실금이 있다", cpv={"S097": 1.05, "S091": 0.75}, const_shift={"wangqi_qixu": 1.1, "wangqi_yangxu": 0.9}, lineage_tags=["modern", "shanghan"]),
                    _opt("freq_cystitis", "방광염이 자주 생기거나 소변 볼 때 찌릿하고 열감이 난다", cpv={"S035": 1.45}, const_shift={"wangqi_shire": 1.1}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("foamy_urine", "변기 물에 비누거품처럼 잘 꺼지지 않는 미세 거품뇨가 계속 보인다", cpv={"S121": 1.40, "S036": 0.85}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q07_edema_parts",
                "type": "multi_check",
                "prompt_ko": "평소 몸이 잘 붓는다면 부위와 시간대를 모두 표시해 주세요.",
                "options": [
                    _opt("morning_face_eyes", "아침에 일어나면 얼굴이나 눈꺼풀이 잘 붓는다", cpv={"S034": 1.05, "S121": 0.75}, const_shift={"wangqi_tanshi": 0.8}, lineage_tags=["shanghan", "modern"]),
                    _opt("hands_swelling", "손·손가락이 뻑뻑하게 잘 붓는다 (반지가 낌)", cpv={"S034": 0.85, "S106": 0.65}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("evening_legs", "오후·저녁이 되면 발·종아리가 붓고 양말 자국이 깊게 남는다", cpv={"S034": 1.20, "S016": 0.45}, const_shift={"wangqi_yangxu": 0.8, "wangqi_qixu": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("whole_body", "전신이 물먹은 스펀지처럼 무겁고 잘 붓는다", cpv={"S034": 1.35, "S020": 0.85}, const_shift={"wangqi_tanshi": 1.2, "sasang_taeeum": 0.7}, lineage_tags=["shanghan"]),
                    _opt("post_exercise_swell", "운동을 하고 나면 땀으로 빠지는 게 아니라 오히려 손이나 몸이 붓는 경향이 있다", cpv={"S106": 1.30, "S034": 0.80, "S010": 0.65}, const_shift={"wangqi_qixu": 1.2}, lineage_tags=["shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec08_chest_heart",
        "order": 8,
        "short_title_ko": "08 · 심흉·호흡",
        "title_ko": "08. 심흉(가슴 두근거림 · 흉부 답답함 · 흉통 · 목조임 불편)",
        "subtitle_ko": "심장 박동 감각과 기분 탓이 아닌 실제 흉곽의 물리적 답답함·호흡 깊이를 확인합니다.",
        "lineage_Pill": "상한 계지/영계/치자시/함흉 · 현대 심폐",
        "questions": [
            {
                "id": "Q08_chest_signs",
                "type": "multi_check",
                "prompt_ko": "가슴·호흡·심장 두근거림과 관련해 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("unprovoked_palp", "가슴이 두근거릴 상황이 아닌데도 걸핏하면 가슴이 두근거린다", cpv={"S042": 1.40}, const_shift={"sasang_soeum": 0.6, "wangqi_qixu": 0.7}, lineage_tags=["shanghan", "sasang"]),
                    _opt("exaggerated_palp", "가슴이 두근거릴 만한 상황이기는 하지만 두근거림·놀람의 정도가 남들보다 매우 심하다", cpv={"S042": 1.05, "S101": 1.15}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["shanghan"]),
                    _opt("physical_chest_block", "마음이 답답한 것 말고, 실제로 가슴이 막힌 것 같고 깊은 숨이 끝까지 안 쉬어지는 답답함이 있다", cpv={"S105": 1.10, "S040": 0.85, "S076": 0.65}, const_shift={"sasang_soyang": 0.6, "sasang_taeeum": 0.6}, lineage_tags=["shanghan", "modern"]),
                    _opt("chest_pain", "가슴이나 등 쪽이 뻐근하거나 찌르듯 통증을 느끼는 경우가 종종 있다", cpv={"S014": 1.35, "S076": 0.75}, const_shift={"wangqi_xueyu": 1.2}, lineage_tags=["shanghan", "modern"]),
                    _opt("tight_collar_hate", "목을 조이는 옷(목폴라·넥타이)이나 몸에 딱 붙는 옷은 답답해서 못 입는다", cpv={"S041": 1.05, "S103": 0.85, "S045": 0.65}, const_shift={"wangqi_qiyu": 1.3, "sasang_soyang": 0.6}, lineage_tags=["shanghan", "sasang"]),
                    _opt("umbilical_surge", "배꼽 주변에서 맥이 쿵쿵 뛰는 느낌이 들거나 아랫배에서 가슴·목으로 기운이 치밀어 오른다", cpv={"S069": 1.45, "S101": 0.90}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("exertional_dyspnea", "조금만 빨리 걷거나 계단을 올라도 숨이 차고 가슴이 버겁다", cpv={"S040": 1.20, "S133": 1.05}, const_shift={"wangqi_qixu": 1.2}, lineage_tags=["modern", "shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec09_sleep_caffeine",
        "order": 9,
        "short_title_ko": "09 · 수면·카페인",
        "title_ko": "09. 수면(잠) 구조 · 야간 각성 · 꿈 · 중요 일정 전 입면 · 커피 반응",
        "subtitle_ko": "잠드는 시간, 중간 각성, 재입면, 새벽 조기각성, 꿈/이갈이 및 카페인 자율신경 민감도를 정밀 확인합니다.",
        "lineage_Pill": "사상 수면소증 · 상한 산조인/용골모려/온담 · 수면의학",
        "questions": [
            {
                "id": "Q09_bedtime_hour",
                "type": "numeric",
                "unit_ko": "시 취침",
                "min": 0,
                "max": 24,
                "step": 0.5,
                "placeholder": "23.5",
                "prompt_ko": "평소 잠자리에 드는 시각 (24시간 기준, 예: 밤 11시 반 = 23.5, 새벽 1시 = 1)",
            },
            {
                "id": "Q09_waketime_hour",
                "type": "numeric",
                "unit_ko": "시 기상",
                "min": 0,
                "max": 24,
                "step": 0.5,
                "placeholder": "7.0",
                "prompt_ko": "평소 아침에 일어나는 시각 (예: 오전 7시 = 7)",
            },
            {
                "id": "Q09_sleep_worry",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 수면에 대한 전반적인 만족도는 어떠신가요?",
                "options": [
                    _opt("no_worry", "평소 수면 문제로 크게 고민하지 않는다 (잘 자는 편이다)", cpv={"S043": -0.85, "S092": -0.85}, const_shift={"sasang_taeeum": 0.7}, lineage_tags=["sasang"]),
                    _opt("mild_issue", "가끔 컨디션에 따라 잠이 얕거나 늦게 잠드는 편이다", cpv={"S043": 0.65, "S092": 0.55}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("high_stress", "걸핏하면 수면 상태가 좋지 않아서 수면 때문에 스트레스를 크게 받는다", cpv={"S043": 1.40, "S092": 1.25}, const_shift={"wangqi_qiyu": 0.9, "wangqi_yinxu": 0.8}, lineage_tags=["shanghan", "sasang"]),
                ],
            },
            {
                "id": "Q09_sleep_patterns",
                "type": "multi_check",
                "prompt_ko": "세부 수면 양상 중 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("sedative_history", "(예전 또는 현재) 수면제나 신경안정제를 복용한 적이 있다", cpv={"S043": 1.25, "S092": 0.85}, const_shift={}, lineage_tags=["modern"]),
                    _opt("freq_awakenings", "잠든 뒤 자다가 여러 번 깬다 (작은 소리·불빛에도 쉽게 깸)", cpv={"S092": 1.25, "S043": 0.95}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["sasang", "shanghan"]),
                    _opt("hard_re_sleep", "중간에 한번 깨면 말똥말똥해져 쉽게 다시 잠들지 못한다", cpv={"S043": 1.35, "S105": 0.70}, const_shift={"wangqi_yinxu": 0.9}, lineage_tags=["shanghan", "wenbing"]),
                    _opt("daytime_yawn", "낮 시간에 하품을 유난히 많이 하거나 오후에 졸음이 쏟아진다", cpv={"S132": 0.90, "S020": 0.70}, const_shift={"wangqi_qixu": 0.8, "wangqi_tanshi": 0.7}, lineage_tags=["modern"]),
                    _opt("early_fixed_wake", "피곤해서 더 자고 싶어도 아침(새벽) 일정한 시간에 눈이 떠져 잠이 안 온다 (원래 늦잠을 못 자는 스타일)", cpv={"S092": 1.05, "S043": 0.80}, const_shift={"sasang_soyang": 0.8, "wangqi_yinxu": 0.8}, lineage_tags=["sasang", "shanghan"]),
                    _opt("vivid_dreams", "밤새 꿈을 너무 많이 꾸거나 악몽에 시달려 자고 일어나도 뇌가 전혀 안 쉰 것 같다", cpv={"S043": 1.15, "S101": 0.75}, const_shift={"wangqi_qiyu": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("snore_apnea", "수면 중 코골이·무호흡이 있거나 자고 일어나면 입이 마르고 뒷머리가 무겁다", cpv={"S132": 1.40}, const_shift={"sasang_taeeum": 1.1, "wangqi_tanshi": 1.2}, lineage_tags=["modern"]),
                    _opt("bruxism_clench", "잠잘 때 이를 갈거나 이를 악물고 자서 아침에 턱관절·관자놀이가 뻐근하다", cpv={"S073": 1.10, "S045": 0.65}, const_shift={"wangqi_qiyu": 0.9}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q09_event_latency",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "걱정거리가 있거나, 내일 중요한 일이 있거나, 잠자리(베개·숙소)가 바뀌는 경우에는 어떠신가요?",
                "options": [
                    _opt("sleep_fast", "별로 영향받지 않고 평소처럼 금방 잠든다", cpv={"S092": -0.60}, const_shift={"sasang_taeeum": 0.8}, lineage_tags=["sasang"]),
                    _opt("think_30_60m", "30분~1시간 정도 생각하다가 어쨌든 자기는 잔다", cpv={"S092": 0.55}, const_shift={"sasang_soeum": 0.5}, lineage_tags=["sasang"]),
                    _opt("awake_2_3h_allnight", "아니다. 2~3시간 이상 뒤척이거나 거의 꼴딱 새운다", cpv={"S092": 1.40, "S043": 1.20, "S101": 0.75}, const_shift={"sasang_soeum": 1.3, "wangqi_qiyu": 1.2}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
            {
                "id": "Q09_coffee_cups",
                "type": "numeric",
                "unit_ko": "잔/일",
                "min": 0,
                "max": 10,
                "step": 0.5,
                "placeholder": "1",
                "prompt_ko": "하루에 커피를 평균 몇 잔 마시나요? (안 마시면 0)",
            },
            {
                "id": "Q09_coffee_reaction",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "커피(카페인)를 마셨을 때 수면이나 심장·위장 반응은 어떠신가요?",
                "options": [
                    _opt("no_effect", "저녁에 마셔도 수면과 전혀 상관없다", cpv={}, const_shift={"sasang_taeeum": 0.9, "sasang_soeum": -0.7}, lineage_tags=["sasang"]),
                    _opt("afternoon_mild", "오전에 마시는 건 괜찮고 오후 늦게 마시면 수면에 약간 지장이 있는 정도다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                    _opt("strong_insomnia", "오전에 한 잔만 마셔도 밤에 잠이 잘 안 와서 수면에 많은 지장을 준다", cpv={"S092": 0.90, "S043": 0.65}, const_shift={"sasang_soeum": 1.1}, lineage_tags=["sasang"]),
                    _opt("palpitation_tremor", "커피를 마시면 가슴이 두근거리거나 손이 떨리고 속이 쓰려 잘 못 마신다", cpv={"S042": 1.05, "S094": 0.95, "S048": 0.55}, const_shift={"sasang_soeum": 1.6, "sasang_taeeum": -1.0}, lineage_tags=["sasang", "shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec10_psycho_temperament",
        "order": 10,
        "short_title_ko": "10 · 심리·정서·성격",
        "title_ko": "10. 심리 · 정서 · 평소 성격/기질 · 스트레스 신체화 반응",
        "subtitle_ko": "타고난 일 처리 속도와 대인 성향, 정서적 긴장이 몸의 어디로 나타나는지를 함께 살펴 체질·자율신경 병태를 정밀화합니다.",
        "lineage_Pill": "사상 성정론(KS-15) · 상한 시호/반하후박/감맥대조 · 심신의학",
        "questions": [
            {
                "id": "Q10_temperament_pace",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "평소 본인의 일 처리 방식과 행동 속도(기질)는 어느 쪽에 가장 가깝나요?",
                "options": [
                    _opt("fast_driven", "생각이 떠오르면 바로 행동으로 옮기고 추진력이 빠르며 답답하거나 느린 것을 못 참는다", cpv={"S080": 0.65, "S084": 0.55}, const_shift={"sasang_soyang": 2.1, "sasang_taeyang": 1.4, "sasang_soeum": -1.3}, lineage_tags=["sasang"]),
                    _opt("careful_planner", "돌다리도 두드려 보듯 미리 계획을 세우고 꼼꼼·신중하게 확인하며 실수할까 대비한다", cpv={"S094": 0.45}, const_shift={"sasang_soeum": 2.1, "wangqi_qiyu": 0.7, "sasang_soyang": -1.2}, lineage_tags=["sasang"]),
                    _opt("steady_persistent", "시작은 신중하나 한번 정하면 묵직하고 끈기 있게 밀고 나가며 잦은 환경 변화를 싫어한다", cpv={"S081": 0.45}, const_shift={"sasang_taeeum": 2.1, "sasang_soyang": -0.9}, lineage_tags=["sasang"]),
                    _opt("easygoing", "특별히 급하거나 예민하지 않고 상황에 맞추어 무난한 편이다", cpv={}, const_shift={}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q10_social_emotion",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "대인관계에서의 에너지 방향과 감정 표현 스타일은 어떠신가요?",
                "options": [
                    _opt("extrovert_direct", "외향적이고 호불호·감정 표현이 솔직하며 사람들과 활발히 교류할 때 활력이 난다", cpv={}, const_shift={"sasang_soyang": 1.4, "sasang_taeyang": 0.8, "sasang_soeum": -0.9}, lineage_tags=["sasang"]),
                    _opt("introvert_sensitive", "타인의 말투·표정·분위기를 세심하게 살피는 편이고, 모임 뒤에는 혼자 쉬어야 충전된다", cpv={"S045": 0.45}, const_shift={"sasang_soeum": 1.5, "wangqi_qiyu": 0.8}, lineage_tags=["sasang"]),
                    _opt("reserved_stoic", "웬만한 불만이나 힘든 일이 있어도 겉으로 잘 내색하지 않고 묵묵히 참아 넘긴다", cpv={"S045": 0.65, "S103": 0.45}, const_shift={"sasang_taeeum": 1.4, "wangqi_qiyu": 0.9}, lineage_tags=["sasang"]),
                ],
            },
            {
                "id": "Q10_stress_somatization",
                "type": "multi_check",
                "prompt_ko": "스트레스·화·불안·정서적 부담이 쌓이면 주로 어떤 현상이 나타나나요?",
                "options": [
                    _opt("anger_heat_surge", "화가 나거나 억울하면 얼굴·귀·가슴으로 열이 확 치밀고 관자놀이 두통이나 뒷목 뻣뻣함이 온다", cpv={"S012": 1.15, "S084": 0.75, "S013": 0.65}, const_shift={"sasang_soyang": 1.0, "sasang_taeyang": 0.9}, lineage_tags=["shanghan", "sasang"]),
                    _opt("sigh_rib_stuffy", "나도 모르게 깊은 한숨이 자주 나오고 옆구리나 가슴·명치가 꽉 막힌 듯 답답하다", cpv={"S045": 1.40, "S068": 0.95, "S103": 0.85}, const_shift={"wangqi_qiyu": 1.8}, lineage_tags=["shanghan", "modern"]),
                    _opt("rumination_worry", "지나간 일이나 아직 일어나지 않은 걱정이 꼬리에 꼬리를 물고 계속 떠올라 머리가 못 쉰다", cpv={"S045": 0.95, "S043": 0.80, "S092": 0.75}, const_shift={"sasang_soeum": 1.3, "wangqi_qiyu": 1.2}, lineage_tags=["sasang", "modern"]),
                    _opt("throat_lump_mood", "신경 쓰거나 속상하면 목구멍에 매실씨·솜뭉치가 걸린 듯 답답하고 침 삼킬 때 이물감이 든다", cpv={"S041": 1.40, "S045": 0.75}, const_shift={"wangqi_qiyu": 1.4}, lineage_tags=["shanghan"]),
                    _opt("startle_sensory", "작은 인기척·큰 소리·밝은 빛에도 깜짝깜짝 잘 놀라고 가슴이 철렁 내려앉는다", cpv={"S101": 1.30, "S042": 0.85}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["shanghan"]),
                    _opt("burnout_apathy", "감정이 메마르고 만사가 귀찮으며 아무것도 하기 싫은 번아웃·무기력 상태가 이어진다", cpv={"S045": 1.05, "S082": 0.75, "S072": 0.70}, const_shift={"wangqi_qixu": 1.2, "wangqi_qiyu": 1.0}, lineage_tags=["modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec11_women_cycle",
        "order": 11,
        "short_title_ko": "11 · 부녀·생리",
        "title_ko": "11. 부녀 · 생리 주기/양/혈괴 · 생리 전후 동반 패턴 · 출산력",
        "subtitle_ko": "여성 환자의 경우 생리 전후 체온·소화·대소변·정서 변화와 생식기 점막 상태를 세밀하게 표시해 주세요 (남성은 건너뛰기 가능).",
        "lineage_Pill": "상한 열입혈실/어혈 · 현대 생식주기 4기·경부점막",
        "questions": [
            {
                "id": "Q11_status",
                "type": "single_choice",
                "allow_uncertain": False,
                "prompt_ko": "현재 생리·생식 상태 구분",
                "options": [
                    _opt("not_applicable", "해당 없음 (남성)", cpv={}, const_shift={}, lineage_tags=[]),
                    _opt("menstruating", "현재 생리 중 (가임기 여성)", cpv={}, const_shift={}, lineage_tags=["modern"]),
                    _opt("perimenopause_meno", "갱년기 이행 중 또는 완경(폐경)", cpv={"S056": 0.55}, const_shift={}, lineage_tags=["modern"]),
                    _opt("postpartum_lact", "출산 후 회복기 · 수유 중", cpv={"S125": 0.75}, const_shift={"wangqi_qixu": 0.5}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q11_cycle_days",
                "type": "numeric",
                "unit_ko": "일 주기",
                "min": 15,
                "max": 120,
                "step": 1,
                "placeholder": "28",
                "prompt_ko": "평균 생리 주기 (며칠 간격, 예: 28)",
            },
            {
                "id": "Q11_regularity_cramps",
                "type": "multi_check",
                "prompt_ko": "생리 주기 규칙성 · 생리통 · 생리혈 양상에 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("irregular_late", "생리 주기가 불규칙하거나 자꾸 늦어지고 건너뛸 때가 있다", cpv={"S055": 1.35}, const_shift={}, lineage_tags=["modern"]),
                    _opt("severe_cramps", "생리통이 심해서 진통제를 먹어야 하거나 일상생활이 힘들다", cpv={"S054": 1.45, "S070": 0.85}, const_shift={"wangqi_xueyu": 1.3}, lineage_tags=["shanghan", "modern"]),
                    _opt("scanty_flow", "생리혈 양이 예전보다 눈에 띄게 적다", cpv={"S055": 0.95, "S125": 0.90}, const_shift={}, lineage_tags=["modern"]),
                    _opt("heavy_flow", "생리혈 양이 너무 많아 어지럽거나 샐까 봐 불안하다", cpv={"S052": 0.85, "S125": 0.75}, const_shift={"wangqi_qixu": 0.7}, lineage_tags=["modern"]),
                    _opt("dark_clots", "생리혈 색이 검붉고 선지 같은 핏덩어리(혈괴)가 많이 섞여 나온다", cpv={"S054": 1.35, "S070": 0.95}, const_shift={"wangqi_xueyu": 1.5}, lineage_tags=["shanghan", "modern"]),
                ],
            },
            {
                "id": "Q11_pms_patterns",
                "type": "multi_check",
                "prompt_ko": "생리 전후로 반복해서 나타나는 동반 증상을 모두 표시해 주세요.",
                "options": [
                    _opt("catamenial_flu", "생리 때만 되면 으슬으슬 춥고 몸이 쑤시며 미열·두통이 감기 몸살처럼 온다", cpv={"S110": 1.50, "S007": 0.75}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("pms_constipation_gas", "생리 전 변비가 심해지고 배에 가스가 가득 찬다", cpv={"S127": 0.90, "S030": 0.65, "S136": 0.55}, const_shift={"wangqi_qiyu": 0.7}, lineage_tags=["modern"]),
                    _opt("pms_diarrhea", "생리가 시작되면 설사를 하거나 대변이 무르게 변한다", cpv={"S032": 0.85, "S085": 0.45}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["sasang", "modern"]),
                    _opt("pms_nausea_anorexia", "생리 전후 속이 메슥거리고 식욕부진·소화불량이 심해진다", cpv={"S028": 0.85, "S026": 0.70}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["shanghan"]),
                    _opt("pms_craving_sweet_meat", "생리 전 식욕이 폭발해 육류나 단 것·초콜릿이 몹시 당긴다", cpv={"S127": 0.85}, const_shift={"wangqi_qiyu": 0.6}, lineage_tags=["modern"]),
                    _opt("pms_urine_edema", "생리 전후 소변이 불편해지고 얼굴·손발·몸이 붓는다", cpv={"S127": 0.95, "S034": 0.75}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("pms_dry_nose_bitter", "생리 전후 코점막이 마르고 입안이 텁텁하거나 쓴맛이 난다", cpv={"S110": 0.95, "S025": 0.95, "S023": 0.55}, const_shift={}, lineage_tags=["shanghan", "wenbing"]),
                    _opt("post_period_exhaustion", "생리 중이나 생리가 끝난 직후 매우 피로하고 어지러우며 진이 다 빠진다", cpv={"S125": 1.40}, const_shift={"wangqi_qixu": 0.8}, lineage_tags=["modern"]),
                    _opt("pms_irritable_insomnia", "생리 전 신경이 매우 예민해지고 짜증·우울이 올라오거나 잠을 못 잔다", cpv={"S056": 1.25, "S127": 1.05, "S043": 0.65}, const_shift={"wangqi_qiyu": 1.2}, lineage_tags=["modern", "shanghan"]),
                    _opt("pms_cold_hotpack", "생리 전후 아랫배가 확실히 차가워지고 핫팩을 대면 편안해진다", cpv={"S054": 0.90, "S009": 0.75, "S107": 0.65}, const_shift={"sasang_soeum": 0.9, "wangqi_yangxu": 0.9}, lineage_tags=["shanghan", "sasang"]),
                    _opt("pms_breast_axilla_pain", "생리 전 유방통이나 겨드랑이까지 팽창하는 통증이 있다", cpv={"S127": 1.35, "S056": 1.10}, const_shift={"wangqi_qiyu": 1.3}, lineage_tags=["modern", "shanghan"]),
                ],
            },
            {
                "id": "Q11_reproductive_specialty",
                "type": "multi_check",
                "prompt_ko": "부인과·생식내분비 세부 관리 항목(해당 시 표시):",
                "options": [
                    _opt("ovulation_spotting", "배란기 무렵 아랫배 배란통이나 소량 출혈이 있거나 점액이 부족하다", cpv={"S126": 1.35}, const_shift={}, lineage_tags=["modern"]),
                    _opt("fertility_prep", "임신 준비 중(난임·시험관 시술 병행 또는 난소기능 저하 관리)이다", cpv={"S055": 1.30, "S125": 0.75}, const_shift={}, lineage_tags=["modern"]),
                    _opt("cervical_hpv_vaginitis", "만성 질염·골반염 또는 자궁경부 염증/이형성증/HPV 지속 감염으로 관리 중이다", cpv={"S128": 1.55}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec12_head_ent_eyes",
        "order": 12,
        "short_title_ko": "12 · 두면·안이비인후",
        "title_ko": "12. 뒷목/어깨 · 두통 · 어지럼증 · 안구 건조 · 인후/편도 · 비염",
        "subtitle_ko": "두경부 긴장, 어지럼이 유발되는 자세, 안구 피로·수술력, 편도·목 이물감과 비염 양상을 확인합니다.",
        "lineage_Pill": "상한 갈근/영계/맥문동 · 온병 상초점막 · 현대 신경혈관",
        "questions": [
            {
                "id": "Q12_head_neck",
                "type": "multi_check",
                "prompt_ko": "뒷목·어깨·두통·빈혈 관련 항목 중 해당하는 것을 표시해 주세요.",
                "options": [
                    _opt("stiff_neck_shoulder", "뒷목과 어깨(승모근)가 자주 뻐근하고 돌처럼 단단히 결린다", cpv={"S013": 1.35}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("heavy_brainfog_headache", "머리가 자주 무겁고 아프며(무거운 모자 쓴 듯) 집중력·기억력이 떨어진다", cpv={"S072": 1.35, "S131": 1.25}, const_shift={}, lineage_tags=["modern", "shanghan"]),
                    _opt("throbbing_migraine", "관자놀이나 한쪽 머리가 지끈거리며 욱신거리는 두통이 자주 온다", cpv={"S012": 1.10, "S073": 0.75}, const_shift={"wangqi_qiyu": 0.6}, lineage_tags=["shanghan", "modern"]),
                    _opt("anemia_diagnosed", "혈액검사에서 빈혈(또는 철분 부족)이 있다고 들었다", cpv={"S125": 0.90, "S074": 0.55}, const_shift={"sasang_soeum": 0.5}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q12_dizziness_triggers",
                "type": "multi_check",
                "prompt_ko": "자주 어지럽다면 주로 어떤 상황에서 어지러운가요?",
                "options": [
                    _opt("orthostatic", "앉았다가 일어설 때 순간 눈앞이 캄캄하거나 아찔하게 핑 돈다 (기립성)", cpv={"S102": 1.45}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["shanghan"]),
                    _opt("rotational_vertigo", "고개를 돌리거나 자려고 누울 때 천장이 빙글빙글 도는 어지럼이 있다", cpv={"S074": 1.40, "S102": 0.65}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("fatigue_fasting", "피곤하거나 끼니를 거르면 어지럽고 식은땀·기력 저하가 온다", cpv={"S082": 0.85, "S074": 0.65}, const_shift={"wangqi_qixu": 0.9}, lineage_tags=["sasang", "modern"]),
                    _opt("tinnitus_ear", "어지럼과 함께 귀에서 삐- 소리가 나거나(이명) 귀가 먹먹하다", cpv={"S074": 1.25, "S012": 0.85}, const_shift={}, lineage_tags=["modern", "shanghan"]),
                ],
            },
            {
                "id": "Q12_eye_signs",
                "type": "multi_check",
                "prompt_ko": "눈(안구) 관련 항목을 표시해 주세요.",
                "options": [
                    _opt("lasik_surgery", "과거 라식·라섹 등 시력교정/안과 수술을 받은 적이 있다", cpv={"S023": 0.45}, const_shift={}, lineage_tags=["modern"]),
                    _opt("eye_fatigue", "남들보다 안구 피로가 훨씬 쉽게 오고 오후면 눈이 침침하다", cpv={"S012": 0.65, "S123": 0.45}, const_shift={"wangqi_yinxu": 0.6}, lineage_tags=["modern"]),
                    _opt("dry_red_eyes", "눈이 뻑뻑하고 충혈이 잘 되거나 인공눈물을 자주 점안한다", cpv={"S135": 0.90, "S023": 0.85}, const_shift={"wangqi_yinxu": 1.0, "sasang_soyang": 0.5}, lineage_tags=["wenbing", "modern"]),
                ],
            },
            {
                "id": "Q12_throat_nose",
                "type": "multi_check",
                "prompt_ko": "입안 · 목(인후/편도) · 코(비염) 관련 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("dry_throat_mucosa", "입안, 목구멍, 목젖 부위, 코점막이 바짝 마를 때가 많다", cpv={"S023": 1.35, "S104": 0.65}, const_shift={"wangqi_yinxu": 1.2}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("oral_ulcers", "피곤하면 입안이나 혀에 구내염(입병)이 자주 돋고 쓰라리다", cpv={"S113": 1.40}, const_shift={"wangqi_yinxu": 0.8, "wangqi_shire": 0.6}, lineage_tags=["wenbing"]),
                    _opt("tonsil_first_signal", "피곤하거나 감기가 오려고 하면 일단 목(편도)에서부터 붓고 따가운 신호가 온다", cpv={"S024": 1.35, "S002": 0.75}, const_shift={"sasang_soyang": 0.6}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("throat_clearing", "감기가 아닌데도 목에 가래가 걸린 듯 혹은 간질간질한 이물감이 있어 흠흠거리거나 잔기침을 자주 한다", cpv={"S041": 1.25, "S104": 1.05, "S119": 0.55}, const_shift={"wangqi_tanshi": 0.6, "wangqi_qiyu": 0.7}, lineage_tags=["shanghan", "wenbing"]),
                    _opt("rhinitis_watery_sneeze", "비염이 있다 — 재채기·맑은 콧물·코/눈 가려움이 심하다 (환절기 또는 온도차에 즉시 반응)", cpv={"S051": 1.45, "S117": 0.85}, const_shift={"wangqi_tebing": 1.6, "wangqi_qixu": 0.7}, lineage_tags=["shanghan", "modern"]),
                    _opt("rhinitis_chronic_block", "비염이 있다 — 사계절 내내 코막힘과 끈적한 콧물(후비루)로 답답하다", cpv={"S051": 1.05, "S038": 0.65}, const_shift={"sasang_taeeum": 0.8, "wangqi_tanshi": 0.8}, lineage_tags=["wenbing", "modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec13_skin_neuromuscular",
        "order": 13,
        "short_title_ko": "13 · 피부·멍·저림",
        "title_ko": "13. 멍 · 금속/피부 알레르기 · 피로 근육통 · 손발 저림 · 근육 떨림",
        "subtitle_ko": "모세혈관 어혈 경향, 피부 면역 과민성(특품 체질), 말초신경 저림과 근육 경련(작약징/내풍)을 확인합니다.",
        "lineage_Pill": "현대 9체질(혈어·특품) · 약징 작약징 · 경락",
        "questions": [
            {
                "id": "Q13_skin_allergy",
                "type": "multi_check",
                "prompt_ko": "피부 · 멍 · 알레르기 과민성에 해당하는 항목을 모두 표시해 주세요.",
                "options": [
                    _opt("easy_bruising", "부딪힌 기억이 별로 없는데도 걸핏하면 멍이 잘 들고 오래 간다", cpv={"S116": 1.45, "S060": 0.65}, const_shift={"wangqi_xueyu": 2.0}, lineage_tags=["modern", "shanghan"]),
                    _opt("metal_allergy", "금이 아닌 귀걸이나 악세사리·시계를 하면 피부가 가렵거나 붉게 올라온다", cpv={"S117": 1.25, "S050": 0.85}, const_shift={"wangqi_tebing": 1.8}, lineage_tags=["modern"]),
                    _opt("sensitive_dermograph", "피부가 예민해서 긁거나, 합성섬유가 닿거나, 파스·테이프를 붙이면 쉽게 붉어지고 가렵다", cpv={"S117": 1.40, "S050": 1.15}, const_shift={"wangqi_tebing": 2.1}, lineage_tags=["modern", "wenbing"]),
                    _opt("seborrhea_acne", "얼굴·두피에 유분(피지)이 많고 뾰루지·화농성 여드름·모낭염이 자주 난다", cpv={"S115": 1.30, "S114": 1.05}, const_shift={"wangqi_shire": 1.7, "wangqi_tanshi": 1.1}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q13_neuromuscular",
                "type": "multi_check",
                "prompt_ko": "전신 근육통 · 저림 · 쥐남 · 근육 떨림에 해당하는 항목을 표시해 주세요.",
                "options": [
                    _opt("fatigue_myalgia", "몸이 피곤하거나 수면 시간이 부족하면 감기도 아닌데 온몸 근육통(몸살 기운)이 잘 생긴다", cpv={"S020": 0.90, "S066": 0.75, "S010": 0.65}, const_shift={"sasang_soeum": 0.7, "wangqi_qixu": 0.9}, lineage_tags=["shanghan", "sasang"]),
                    _opt("numbness_cramps", "손이나 발이 자주 저리거나 종아리·발에 쥐(근육 경련)가 잘 난다", cpv={"S019": 1.25, "S066": 1.10}, const_shift={"wangqi_xueyu": 0.8}, lineage_tags=["shanghan", "modern"]),
                    _opt("burning_plantar", "발바닥이나 손발 끝이 화끈거리거나 남의 살처럼 감각이 무디다", cpv={"S077": 1.35, "S124": 1.20}, const_shift={"wangqi_xueyu": 0.9}, lineage_tags=["modern"]),
                    _opt("muscle_twitching", "(눈꺼풀, 입 주위, 팔다리 어딘가) 근육이 자꾸 파르르 떨리고 오래 지속된다", cpv={"S048": 1.30, "S066": 0.70}, const_shift={}, lineage_tags=["modern", "shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec14_joints_pain",
        "order": 14,
        "short_title_ko": "14 · 관절·통증",
        "title_ko": "14. 관절 · 척추 통증 부위(13부위) 및 통증·강직 성질",
        "subtitle_ko": "현재 통증이 있는 부위를 모두 선택하면 경구 처방뿐 아니라 비경구 약침(식물 다중용매 추출 및 동물성 정제 분획) 추론에 자동 반영됩니다.",
        "lineage_Pill": "금궤 풍습/비증 · 현대 류마티스/통증 · 비경구 약침 Tier-A",
        "questions": [
            {
                "id": "Q14_joint_sites",
                "type": "multi_check",
                "prompt_ko": "현재 아픈 관절·척추 부위를 모두 표시해 주세요.",
                "options": [
                    _opt("neck", "목 (경추)", cpv={"S013": 1.15}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("shoulder", "어깨 (오십견·회전근개·승모근)", cpv={"S013": 0.95, "S017": 0.70}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("arm_elbow", "팔 · 팔꿈치 (엘보)", cpv={"S017": 0.75, "S019": 0.45}, const_shift={}, lineage_tags=["modern"]),
                    _opt("wrist", "손목", cpv={"S017": 0.75, "S129": 0.45}, const_shift={}, lineage_tags=["modern"]),
                    _opt("fingers", "손가락 마디", cpv={"S129": 0.95, "S018": 0.65}, const_shift={}, lineage_tags=["modern"]),
                    _opt("leg_thigh", "다리 (허벅지·종아리 방사통/당김)", cpv={"S075": 0.95, "S019": 0.65}, const_shift={}, lineage_tags=["modern"]),
                    _opt("knee", "무릎 (슬관절)", cpv={"S017": 1.05, "S016": 0.80}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("ankle", "발목", cpv={"S017": 0.75, "S016": 0.45}, const_shift={}, lineage_tags=["modern"]),
                    _opt("toes", "발가락 (엄지발가락·발바닥)", cpv={"S018": 0.75, "S122": 0.65}, const_shift={}, lineage_tags=["modern"]),
                    _opt("upper_back", "등 (흉추·날개뼈 주변)", cpv={"S076": 1.10}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("low_back", "허리 (요추)", cpv={"S016": 1.15, "S075": 0.95}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("hip_pelvis", "엉치 · 골반 · 고관절", cpv={"S075": 1.10, "S130": 0.85}, const_shift={}, lineage_tags=["modern"]),
                    _opt("tmj", "턱관절 (입 벌릴 때 소리·통증)", cpv={"S073": 1.25}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q14_joint_character",
                "type": "multi_check",
                "prompt_ko": "관절·척추 통증의 성질 중 해당하는 것을 표시해 주세요.",
                "options": [
                    _opt("cold_weather_worse", "찬 바람을 맞거나 비 오고 흐린 날에 더 시리고 쑤시며, 따뜻하게 하면 덜하다", cpv={"S017": 1.30, "S106": 1.10}, const_shift={"wangqi_yangxu": 0.7}, lineage_tags=["shanghan"]),
                    _opt("morning_stiffness_30m", "아침 기상 후 손가락·허리·관절이 30분 이상 뻣뻣하게 굳어 움직이기 힘들다 (조조강직)", cpv={"S129": 1.40, "S130": 0.95}, const_shift={}, lineage_tags=["modern"]),
                    _opt("hot_swollen_gout", "아픈 관절이 붉게 붓고 열감이 나거나 통풍(요산 수치 상승) 진단을 받았다", cpv={"S018": 1.35, "S122": 1.30}, const_shift={"wangqi_shire": 1.1}, lineage_tags=["modern", "wenbing"]),
                    _opt("radiating_sciatica", "목이나 허리에서 시작된 통증이 팔·손가락이나 엉치·다리까지 저릿하게 뻗친다", cpv={"S075": 1.40, "S019": 0.95}, const_shift={"wangqi_xueyu": 0.8}, lineage_tags=["modern", "shanghan"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec15_cold_overall",
        "order": 15,
        "short_title_ko": "15 · 감기·컨디션",
        "title_ko": "15. 감기 양상 · 과로/스트레스 악화 패턴 · 하루 컨디션 1순위 요소",
        "subtitle_ko": "감기에 걸렸을 때 열과 입맛(입안 쓴맛/식욕 저하)의 변화, 과로 시 무너지는 고리, 하루 컨디션의 핵심 축을 확인합니다.",
        "lineage_Pill": "상한 태양/소양 감별 · 면역 방어력 · 종합 패턴",
        "questions": [
            {
                "id": "Q15_cold_per_year",
                "type": "numeric",
                "unit_ko": "번/년",
                "min": 0,
                "max": 24,
                "step": 1,
                "placeholder": "2",
                "prompt_ko": "1년에 감기에 대략 몇 번 걸리시나요?",
            },
            {
                "id": "Q15_cold_types",
                "type": "multi_check",
                "prompt_ko": "감기에 걸리면 주로 어떤 증상이 가장 심한가요?",
                "options": [
                    _opt("throat_cold", "목감기 (인후·편도가 먼저 붓고 따가움)", cpv={"S024": 1.15, "S002": 0.75}, const_shift={}, lineage_tags=["wenbing"]),
                    _opt("fever_cold", "열감기 (열이 먼저 확 오름)", cpv={"S002": 1.05, "S003": 0.65}, const_shift={"sasang_soyang": 0.5}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("bodyache_cold", "몸살감기 (으슬으슬 춥고 온몸 뼈마디가 쑤심)", cpv={"S001": 1.15, "S013": 0.65}, const_shift={"sasang_soeum": 0.5}, lineage_tags=["shanghan"]),
                    _opt("nose_cold", "코감기 (콧물·코막힘·재채기)", cpv={"S051": 0.95}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("cough_cold", "기침감기 (감기 뒤 기침·가래가 몇 주씩 오래 남음)", cpv={"S037": 0.95, "S104": 0.95}, const_shift={}, lineage_tags=["shanghan", "wenbing"]),
                ],
            },
            {
                "id": "Q15_cold_fever_grade",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "감기에 걸렸을 때 열의 정도는 주로 어떠한가요?",
                "options": [
                    _opt("high_fever", "고열이 확 나는 편이다", cpv={"S003": 0.95}, const_shift={"sasang_soyang": 0.6}, lineage_tags=["wenbing", "shanghan"]),
                    _opt("moderate_fever", "보통이다", cpv={}, const_shift={}, lineage_tags=[]),
                    _opt("low_chill_only", "열은 거의 안 나거나 미열 정도이고 오한·몸살만 심하다", cpv={"S001": 0.85, "S009": 0.45}, const_shift={"sasang_soeum": 0.7, "wangqi_yangxu": 0.6}, lineage_tags=["shanghan"]),
                ],
            },
            {
                "id": "Q15_cold_appetite",
                "type": "single_choice",
                "allow_uncertain": True,
                "prompt_ko": "감기나 몸살에 걸렸을 때 입맛의 변화는 어떠한가요?",
                "options": [
                    _opt("no_change", "감기에 걸려도 입맛에는 큰 변화가 없다", cpv={}, const_shift={"sasang_taeeum": 0.6}, lineage_tags=["shanghan"]),
                    _opt("drop_sharply", "입맛이 뚝 떨어지고 소화가 안 된다", cpv={"S026": 0.85, "S087": 0.65}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["shanghan", "sasang"]),
                    _opt("bitter_thick", "입안이 텁텁하고 쓴맛이 나며 메슥거린다 (소시호탕 핵심 감별)", cpv={"S025": 1.35, "S007": 0.85, "S068": 0.75}, const_shift={}, lineage_tags=["shanghan"]),
                ],
            },
            {
                "id": "Q15_breakdown_pattern",
                "type": "multi_check",
                "prompt_ko": "잠을 못 자거나 스트레스·과로 후 몸 상태가 무너질 때 주로 나타나는 패턴을 표시해 주세요.",
                "options": [
                    _opt("indigestion_headache", "체하고 명치가 막히면서 머리가 아프다", cpv={"S029": 0.95, "S067": 0.75, "S072": 0.65}, const_shift={"sasang_soeum": 0.8}, lineage_tags=["shanghan", "sasang"]),
                    _opt("cold_sweat_bodyache", "식은땀이 나고 으슬으슬 몸살 기운이 생긴다", cpv={"S095": 1.05, "S010": 0.85}, const_shift={"wangqi_qixu": 0.9}, lineage_tags=["shanghan"]),
                    _opt("anorexia_nausea", "식욕이 뚝 떨어지고 속이 울렁거린다", cpv={"S026": 0.85, "S028": 0.85}, const_shift={"sasang_soeum": 0.9}, lineage_tags=["sasang"]),
                    _opt("mouth_sore_tonsil", "입병(구내염)·입술 물집이 나거나 편도가 붓고 눈이 충혈된다", cpv={"S113": 1.05, "S024": 0.85}, const_shift={"wangqi_yinxu": 0.8, "sasang_soyang": 0.5}, lineage_tags=["wenbing"]),
                    _opt("dizzy_palpitation", "어지럽고 귀가 먹먹해지거나 가슴이 두근거리고 잠이 안 온다", cpv={"S074": 0.85, "S042": 0.85, "S043": 0.65}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("cystitis_vaginitis_gut", "방광염·질염이 재발하거나 아랫배가 싸늘해지며 설사가 난다", cpv={"S035": 0.75, "S128": 0.70, "S032": 0.65}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
            {
                "id": "Q15_core_condition_driver",
                "type": "single_choice",
                "allow_uncertain": False,
                "prompt_ko": "본인의 하루 컨디션을 좌우하는 가장 중요한 핵심 요소 1가지를 꼽는다면 무엇인가요?",
                "options": [
                    _opt("bowel_first", "대변만 시원하게 잘 보면 하루 컨디션이 좋다", cpv={"S089": 0.65}, const_shift={"sasang_soyang": 1.1, "sasang_taeeum": 0.4}, lineage_tags=["sasang"]),
                    _opt("sleep_first", "잠만 푹 잘 자면 큰 문제가 없다", cpv={"S043": 0.55}, const_shift={}, lineage_tags=["shanghan", "modern"]),
                    _opt("digestion_first", "위장 소화만 편하게 잘 되면 컨디션이 좋다", cpv={"S087": 0.65}, const_shift={"sasang_soeum": 1.2}, lineage_tags=["sasang"]),
                    _opt("sweat_warmth_first", "몸이 따뜻하고 땀·혈액순환만 잘 돌면 컨디션이 좋다", cpv={"S083": 0.45}, const_shift={"sasang_taeeum": 0.7, "wangqi_yangxu": 0.5}, lineage_tags=["sasang"]),
                    _opt("pain_free_first", "목·어깨·허리·관절 통증만 덜하면 살 것 같다", cpv={"S017": 0.45}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
        ],
    },
    {
        "section_id": "sec16_clinician_exam",
        "order": 16,
        "short_title_ko": "16 · 진찰·검사(선택)",
        "title_ko": "16. [한의사 진찰 · 검사 보강 (선택)] 복진(腹診) · 설맥 · 내시경/혈액 확진 소견",
        "subtitle_ko": "환자 설문 응답 위에 진료실 복진·설맥 및 건강검진/내시경 소견을 추가로 체크하면 처방 특이도(Z_spec)가 한층 더 높아집니다.",
        "lineage_Pill": "약징 고방 복진 · 온병 설진 · 10대 분과 바이오마커",
        "questions": [
            {
                "id": "Q16_fukushin_signs",
                "type": "multi_check",
                "prompt_ko": "복진(腹診) 촉진 소견 (선택):",
                "options": [
                    _opt("simha_bigyeong", "명치 밑 저항·압통 [심하비경 · 반하/황련징]", cpv={"S067": 1.50}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("hyung_hyeop", "양측 갈비뼈 아래 저항·압통 [흉협고만 · 시호징]", cpv={"S068": 1.50}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("simha_geupman", "늑골하~명치가 단단히 뭉치고 변비 동반 [심하급만 · 대시호탕]", cpv={"S099": 1.50}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("rectus_spasm", "양측 복직근이 줄처럼 팽팽하게 긴장 [복직근구련 · 작약징]", cpv={"S066": 1.45}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("thin_peristalsis", "복벽이 얇고 차가우며 장 연동 파동 촉지 [복피박 · 대건중탕]", cpv={"S100": 1.50}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("para_umbilical_pulse", "배꼽 주위 복부 대동맥 박동 항진 [제하계 · 용골모려/계지복령]", cpv={"S101": 1.40, "S069": 1.15}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("sobok_geupgyeol", "좌측 하복부 저항·급결 압통 + 소변 정상 [소복급결/축혈 · 도인/대황징]", cpv={"S070": 1.50, "S098": 1.25}, const_shift={}, lineage_tags=["shanghan"]),
                    _opt("sobok_bulin", "배꼽 아래 하복부가 물렁하고 힘·감각이 약함 [소복불인 · 팔미지황환]", cpv={"S097": 1.50}, const_shift={}, lineage_tags=["shanghan"]),
                ],
            },
            {
                "id": "Q16_tongue_pulse",
                "type": "multi_check",
                "prompt_ko": "설진(舌診) · 맥진(脈診) 소견 (선택):",
                "options": [
                    _opt("pale_toothmark", "혀가 연하고 통통하며 가장자리에 이빨 자국 [설담반·치흔설]", cpv={"S057": 1.45}, const_shift={"wangqi_qixu": 0.9, "wangqi_yangxu": 0.9}, lineage_tags=["wenbing", "sasang"]),
                    _opt("red_yellow_greasy", "혀가 붉고 누렇고 끈적한 설태 [설홍·태황니]", cpv={"S058": 1.45}, const_shift={"wangqi_shire": 1.2}, lineage_tags=["wenbing"]),
                    _opt("crimson_scanty_coat", "혀가 진홍색이고 설태가 거의 없이 건조함 [설홍소태·경면설]", cpv={"S059": 1.50}, const_shift={"wangqi_yinxu": 1.4}, lineage_tags=["wenbing"]),
                    _opt("purple_stasis", "혀 색이 어두운 자색이거나 어점·설하정맥 확장 [설질자암·어반]", cpv={"S060": 1.50}, const_shift={"wangqi_xueyu": 1.5}, lineage_tags=["wenbing", "modern"]),
                    _opt("thick_white_powder", "하얗고 두껍게 분을 쌓은 듯한 설태 [백후적분태 · 막원]", cpv={"S061": 1.45}, const_shift={}, lineage_tags=["wenbing"]),
                    _opt("pulse_sunken_weak", "맥이 가라앉고 느리거나 힘이 약함 [맥침지무력]", cpv={"S062": 1.30}, const_shift={"sasang_soeum": 0.7}, lineage_tags=["shanghan"]),
                    _opt("pulse_rapid_slippery", "맥이 빠르고 힘차거나 매끄러움 [맥활삭·홍대]", cpv={"S063": 1.30}, const_shift={"sasang_soyang": 0.6}, lineage_tags=["wenbing"]),
                    _opt("pulse_wiry_choppy", "맥이 활시위처럼 팽팽하거나 거칠음 [맥현·삽]", cpv={"S065": 1.30}, const_shift={"wangqi_qiyu": 0.7, "wangqi_xueyu": 0.7}, lineage_tags=["shanghan"]),
                ],
            },
            {
                "id": "Q16_lab_endoscopy",
                "type": "multi_check",
                "prompt_ko": "내시경 · 혈액검사 · 특수 분과 확진 소견 (선택):",
                "options": [
                    _opt("atrophic_im", "위내시경 상 만성 위축성 위염 · 장상피화생 · 미란 소견", cpv={"S079": 1.50, "S027": 0.85}, const_shift={}, lineage_tags=["modern"]),
                    _opt("hba1c_diabetes", "당화혈색소(HbA1c)·공복혈당 상승 및 당뇨 미세혈관 관리", cpv={"S123": 1.45}, const_shift={}, lineage_tags=["modern"]),
                    _opt("ckd_proteinuria", "소변 단백뇨·혈뇨 또는 신장 사구체여과율(eGFR) 저하", cpv={"S036": 1.50, "S121": 0.90}, const_shift={}, lineage_tags=["modern"]),
                    _opt("post_oncology", "암 수술 · 항암 · 방사선 치료 후 면역/점막/기력 회복기", cpv={"S134": 1.50, "S053": 1.10}, const_shift={}, lineage_tags=["modern"]),
                ],
            },
        ],
    },
]

QUESTION_BY_ID: Dict[str, Dict[str, Any]] = {
    q["id"]: q
    for sec in CLINICAL_INTAKE_SECTIONS
    for q in sec["questions"]
}


# ==============================================================================
# 2. Realistic Patient-Answered Intake Scenario Presets (Populates Full Form!)
# ==============================================================================
CLINICAL_INTAKE_PRESETS: List[Dict[str, Any]] = [
    {
        "preset_id": "intake_soeum_fluid_dyspepsia_vertigo",
        "title_ko": "환자예시 1 · 추위·온수 선호·식후 더부룩·윗배 물소리·기립 어지럼 (소음 비위수음형)",
        "header": {
            "chief_complaint_1": "조금만 먹어도 체하고 일어설 때 아찔한 어지럼증, 1년 6개월",
            "chief_complaint_2": "손발·아랫배 냉증과 만성 피로, 3년",
            "chief_complaint_3": "",
            "current_medications": "위장운동조절제 간헐 복용",
            "past_history": "저혈압 경향, 경미한 빈혈",
            "sex": "female",
            "bmi": 18.6,
            "body_frame": "slender_lower",
        },
        "answers": {
            "Q01_cold_grade": {"value": "high"},
            "Q01_cold_parts": {"hands": "yes", "feet": "yes", "lower_abdomen": "yes"},
            "Q01_cold_habits": {"winter_socks": "yes", "electric_mat": "yes", "hate_ac_fan": "yes"},
            "Q02_sweat_amount": {"value": "low"},
            "Q02_post_sweat": {"value": "exhausted"},
            "Q02_stamina": {"value": "weak"},
            "Q03_water_liters": 0.8,
            "Q03_water_temp": {"value": "warm"},
            "Q03_thirst_signs": {"water_regurg": "yes"},
            "Q05_appetite": {"value": "poor_small"},
            "Q05_stomach_function": {"value": "bad"},
            "Q05_dyspepsia_pattern": {"value": "freq_block"},
            "Q05_upper_gi_signs": {"stomach_splash": "yes", "epigastric_stuffy": "yes", "smell_weak_stomach": "yes"},
            "Q05_nausea_triggers": {"stress_nervous": "yes", "motion_dizzy": "yes"},
            "Q06_stool_interval_days": 2,
            "Q06_stool_form": {"value": "loose"},
            "Q06_stool_psychology": {"value": "wait_for_signal"},
            "Q06_diarrhea_triggers": {"cold_dairy": "yes"},
            "Q06_diarrhea_impact": {"value": "exhausting"},
            "Q09_coffee_cups": 0.5,
            "Q09_coffee_reaction": {"value": "palpitation_tremor"},
            "Q09_event_latency": {"value": "awake_2_3h_allnight"},
            "Q10_temperament_pace": {"value": "careful_planner"},
            "Q10_social_emotion": {"value": "introvert_sensitive"},
            "Q10_stress_somatization": {"rumination_worry": "yes"},
            "Q12_dizziness_triggers": {"orthostatic": "yes", "fatigue_fasting": "yes"},
            "Q15_core_condition_driver": {"value": "digestion_first"},
        },
    },
    {
        "preset_id": "intake_soyang_heat_insomnia_constipation",
        "title_ko": "환자예시 2 · 상체열·찬물 선호·하루 변 못 보면 답답·흉중번열 불면 (소양 흉격열/음허형)",
        "header": {
            "chief_complaint_1": "가슴이 답답하고 열이 올라 잠들기 힘들고 자주 깸, 8개월",
            "chief_complaint_2": "안구·입안 건조 및 아침 배변 못 보면 하루 종일 불쾌함, 2년",
            "chief_complaint_3": "",
            "current_medications": "인공눈물, 유산균",
            "past_history": "라식 수술(5년 전)",
            "sex": "male",
            "bmi": 22.1,
            "body_frame": "upper_thoracic",
        },
        "answers": {
            "Q01_cold_grade": {"value": "none"},
            "Q01_heat_grade": {"value": "high"},
            "Q01_heat_habits": {"warm_hands_feet": "yes", "burning_palms_soles": "yes", "cool_bedding": "yes", "cold_shower": "yes"},
            "Q01_flush_triggers": {"stress_tension": "yes", "afternoon_evening": "yes"},
            "Q02_sweat_parts": {"head_scalp": "yes", "upper_body": "yes"},
            "Q03_water_liters": 2.4,
            "Q03_water_temp": {"value": "cold"},
            "Q03_thirst_signs": {"abnormal_thirst": "yes", "parched_mouth": "yes"},
            "Q05_appetite": {"value": "strong_fast"},
            "Q05_stomach_function": {"value": "good"},
            "Q05_dyspepsia_pattern": {"value": "neither"},
            "Q06_stool_interval_days": 2,
            "Q06_stool_form": {"value": "hard_dry"},
            "Q06_stool_psychology": {"value": "must_go_daily"},
            "Q08_chest_signs": {"physical_chest_block": "yes", "tight_collar_hate": "yes"},
            "Q09_sleep_worry": {"value": "high_stress"},
            "Q09_sleep_patterns": {"hard_re_sleep": "yes", "early_fixed_wake": "yes"},
            "Q10_temperament_pace": {"value": "fast_driven"},
            "Q10_social_emotion": {"value": "extrovert_direct"},
            "Q10_stress_somatization": {"anger_heat_surge": "yes"},
            "Q12_eye_signs": {"lasik_surgery": "yes", "dry_red_eyes": "yes"},
            "Q12_throat_nose": {"dry_throat_mucosa": "yes", "oral_ulcers": "yes"},
            "Q15_core_condition_driver": {"value": "bowel_first"},
        },
    },
    {
        "preset_id": "intake_taeeum_metabolic_liver_apnea",
        "title_ko": "환자예시 3 · 땀 빼면 개운·지방간·변기 붙는 잔변·코골이 뒷목두중 (태음 간열담습·탁독형)",
        "header": {
            "chief_complaint_1": "뒷목·어깨가 돌처럼 굳고 머리가 늘 무거우며 오후 졸림, 2년",
            "chief_complaint_2": "지방간·간수치 상승 및 끈적한 잔변감, 3년",
            "chief_complaint_3": "",
            "current_medications": "혈압약 1정, 밀크씨슬",
            "past_history": "지방간 및 경계성 고혈압(2023년 진단)",
            "sex": "male",
            "bmi": 27.4,
            "body_frame": "abdominal_robust",
        },
        "answers": {
            "Q01_cold_grade": {"value": "none"},
            "Q01_heat_grade": {"value": "high"},
            "Q01_flush_triggers": {"after_meal_spicy": "yes"},
            "Q02_sweat_amount": {"value": "high"},
            "Q02_sweat_parts": {"head_scalp": "yes", "face": "yes", "upper_body": "yes"},
            "Q02_post_sweat": {"value": "refreshing"},
            "Q02_stamina": {"value": "strong"},
            "Q04_cravings": {"greasy_meat": "yes"},
            "Q04_alcohol_freq": 3,
            "Q04_alcohol_amount": {"value": "heavy"},
            "Q04_liver_history": {"high_ast_alt": "yes", "fatty_liver": "yes", "ruq_heavy": "yes"},
            "Q05_appetite": {"value": "strong_fast"},
            "Q05_stomach_function": {"value": "good"},
            "Q05_dyspepsia_pattern": {"value": "neither"},
            "Q06_stool_interval_days": 1,
            "Q06_stool_per_day": 2,
            "Q06_stool_form": {"value": "loose"},
            "Q06_stool_psychology": {"value": "wait_for_signal"},
            "Q06_bowel_signs": {"incomplete_sense": "yes", "sticky_toilet": "yes"},
            "Q06_diarrhea_impact": {"value": "unbothered"},
            "Q09_sleep_worry": {"value": "no_worry"},
            "Q09_sleep_patterns": {"snore_apnea": "yes", "daytime_yawn": "yes"},
            "Q09_coffee_cups": 3,
            "Q09_coffee_reaction": {"value": "no_effect"},
            "Q10_temperament_pace": {"value": "steady_persistent"},
            "Q10_social_emotion": {"value": "reserved_stoic"},
            "Q12_head_neck": {"stiff_neck_shoulder": "yes", "heavy_brainfog_headache": "yes"},
            "Q13_skin_allergy": {"seborrhea_acne": "yes"},
            "Q15_core_condition_driver": {"value": "sweat_warmth_first"},
        },
    },
    {
        "preset_id": "intake_gastric_reflux_metaplasia",
        "title_ko": "환자예시 4 · 속쓰림·쓴물 역류·명치 답답·내시경 위축성위염/장상피화생 (상부소화기 한열착잡·탁독형)",
        "header": {
            "chief_complaint_1": "명치 밑이 늘 그득하게 막히고 속쓰림·쓴물 역류 반복, 3년",
            "chief_complaint_2": "위내시경 위축성위염 및 장상피화생 소견 관리",
            "chief_complaint_3": "",
            "current_medications": "위산분비억제제(PPI) 필요시 복용",
            "past_history": "만성 위축성 위염 · 장상피화생(2024년 내시경 조직검사)",
            "sex": "male",
            "bmi": 23.2,
            "body_frame": "",
        },
        "answers": {
            "Q05_dyspepsia_pattern": {"value": "bloating_no_block"},
            "Q05_upper_gi_signs": {"heartburn": "yes", "acid_food_reflux": "yes", "epigastric_stuffy": "yes", "freq_belch": "yes"},
            "Q05_nausea_triggers": {"morning_brush": "yes", "stress_nervous": "yes"},
            "Q06_bowel_signs": {"sticky_toilet": "yes", "bloating_gas": "yes", "borborygmi": "uncertain"},
            "Q10_stress_somatization": {"sigh_rib_stuffy": "yes"},
            "Q12_throat_nose": {"throat_clearing": "yes", "oral_ulcers": "yes"},
            "Q15_cold_appetite": {"value": "bitter_thick"},
            "Q16_fukushin_signs": {"simha_bigyeong": "yes"},
            "Q16_tongue_pulse": {"red_yellow_greasy": "yes", "purple_stasis": "yes"},
            "Q16_lab_endoscopy": {"atrophic_im": "yes"},
        },
    },
    {
        "preset_id": "intake_joint_radicular_pharmacopuncture",
        "title_ko": "환자예시 5 · 목·어깨·허리·무릎 시린 통증 & 다리 저림 방사통 (근골비통 · 약침 Tier-A 대상)",
        "header": {
            "chief_complaint_1": "허리에서 엉치·다리로 뻗치는 저린 통증과 양 무릎 시림, 1년",
            "chief_complaint_2": "뒷목·어깨 만성 결림과 비 오기 전 통증 악화, 4년",
            "chief_complaint_3": "",
            "current_medications": "소염진통제 통증 심할 때만 복용",
            "past_history": "요추 4-5번 추간판 팽윤 및 초기 퇴행성 슬관절염",
            "sex": "female",
            "bmi": 21.8,
            "body_frame": "",
        },
        "answers": {
            "Q01_cold_grade": {"value": "high"},
            "Q01_cold_parts": {"knees_legs": "yes", "feet": "yes"},
            "Q01_cold_habits": {"electric_mat": "yes"},
            "Q03_water_temp": {"value": "warm"},
            "Q12_head_neck": {"stiff_neck_shoulder": "yes"},
            "Q13_skin_allergy": {"easy_bruising": "yes"},
            "Q13_neuromuscular": {"numbness_cramps": "yes", "fatigue_myalgia": "yes"},
            "Q14_joint_sites": {"neck": "yes", "shoulder": "yes", "knee": "yes", "low_back": "yes", "hip_pelvis": "yes", "leg_thigh": "yes"},
            "Q14_joint_character": {"cold_weather_worse": "yes", "radiating_sciatica": "yes", "morning_stiffness_30m": "uncertain"},
            "Q15_core_condition_driver": {"value": "pain_free_first"},
            "Q16_tongue_pulse": {"purple_stasis": "yes", "pulse_sunken_weak": "yes"},
        },
    },
    {
        "preset_id": "intake_women_pelvic_hpv_dysmenorrhea",
        "title_ko": "환자예시 6 · 생리 전후 한열몸살·심한 생리통(혈괴)·하복냉증·자궁경부 점막/HPV 관리",
        "header": {
            "chief_complaint_1": "진통제 먹어도 아픈 생리통(검은 핏덩어리)과 하복부 냉증, 2년",
            "chief_complaint_2": "생리 때마다 감기 몸살처럼 춥고 열나며 자궁경부 염증/HPV 추적 관리 중",
            "chief_complaint_3": "",
            "current_medications": "생리 첫날 이부프로펜, 질 유산균",
            "past_history": "자궁경부 저등급 이형성 및 HPV 지속 양성 추적 관찰(2025년)",
            "sex": "female",
            "bmi": 19.8,
            "body_frame": "slender_lower",
        },
        "answers": {
            "Q01_cold_grade": {"value": "high"},
            "Q01_cold_parts": {"hands": "yes", "feet": "yes", "lower_abdomen": "yes"},
            "Q01_pelvic_cold": {"leukorrhea_freq": "yes", "leukorrhea_cold_gush": "yes", "non_period_clump_pain": "yes", "abdomen_hotpack": "yes"},
            "Q08_chest_signs": {"tight_collar_hate": "yes"},
            "Q10_stress_somatization": {"sigh_rib_stuffy": "yes"},
            "Q11_status": {"value": "menstruating"},
            "Q11_cycle_days": 33,
            "Q11_regularity_cramps": {"severe_cramps": "yes", "dark_clots": "yes"},
            "Q11_pms_patterns": {
                "catamenial_flu": "yes",
                "pms_cold_hotpack": "yes",
                "pms_breast_axilla_pain": "yes",
                "pms_irritable_insomnia": "yes",
                "pms_dry_nose_bitter": "yes",
            },
            "Q11_reproductive_specialty": {"cervical_hpv_vaginitis": "yes"},
            "Q13_skin_allergy": {"easy_bruising": "yes"},
            "Q16_fukushin_signs": {"sobok_geupgyeol": "yes", "hyung_hyeop": "yes"},
        },
    },
    {
        "preset_id": "intake_psycho_autonomic_insomnia_globus",
        "title_ko": "환자예시 7 · 예민·걱정 반추·심계불안·목 이물감(매핵기)·중요 일 전 꼴딱 새움 (심리·자율신경 울체형)",
        "header": {
            "chief_complaint_1": "작은 일에도 가슴이 두근거리고 걱정이 꼬리를 물어 잠을 설침, 1년",
            "chief_complaint_2": "목에 무언가 걸린 듯 답답하고 목폴라를 못 입으며 신경 쓰면 위가 멈춤",
            "chief_complaint_3": "",
            "current_medications": "신경안정제 필요시 반 알",
            "past_history": "역류성 인후두염 의심 소견(내시경상 큰 이상 없음)",
            "sex": "female",
            "bmi": 20.3,
            "body_frame": "",
        },
        "answers": {
            "Q01_cold_parts": {"hands": "yes", "feet": "yes"},
            "Q01_flush_triggers": {"stress_tension": "yes", "upper_heat_lower_cold": "yes"},
            "Q02_sweat_parts": {"hands_feet": "yes"},
            "Q05_upper_gi_signs": {"esophageal_stick": "yes"},
            "Q05_nausea_triggers": {"stress_nervous": "yes"},
            "Q06_diarrhea_triggers": {"nervous_ibs": "yes"},
            "Q08_chest_signs": {"unprovoked_palp": "yes", "exaggerated_palp": "yes", "tight_collar_hate": "yes", "umbilical_surge": "yes"},
            "Q09_sleep_worry": {"value": "high_stress"},
            "Q09_sleep_patterns": {"sedative_history": "yes", "freq_awakenings": "yes", "vivid_dreams": "yes", "bruxism_clench": "yes"},
            "Q09_event_latency": {"value": "awake_2_3h_allnight"},
            "Q09_coffee_reaction": {"value": "palpitation_tremor"},
            "Q10_temperament_pace": {"value": "careful_planner"},
            "Q10_social_emotion": {"value": "introvert_sensitive"},
            "Q10_stress_somatization": {"sigh_rib_stuffy": "yes", "rumination_worry": "yes", "throat_lump_mood": "yes", "startle_sensory": "yes"},
            "Q12_throat_nose": {"throat_clearing": "yes"},
            "Q13_neuromuscular": {"muscle_twitching": "yes"},
            "Q15_core_condition_driver": {"value": "sleep_first"},
        },
    },
    {
        "preset_id": "intake_renal_diabetic_foamy_edema",
        "title_ko": "환자예시 8 · 거품뇨·야간뇨 3회·하지부종·발바닥 모래감각·당뇨/신장 관리 (대사·사구체 어체형)",
        "header": {
            "chief_complaint_1": "꺼지지 않는 소변 거품뇨와 오후 종아리 부종, 야간뇨 3회, 1년",
            "chief_complaint_2": "발바닥이 모래 밟는 듯 저리고 허리가 시큰거림, 2년",
            "chief_complaint_3": "",
            "current_medications": "당뇨약(메트포르민), 혈압약(ARB)",
            "past_history": "제2형 당뇨병(8년 전 진단), 초기 미세알부민뇨 소견",
            "sex": "male",
            "bmi": 24.8,
            "body_frame": "",
        },
        "answers": {
            "Q01_cold_parts": {"feet": "yes", "knees_legs": "yes"},
            "Q03_thirst_signs": {"abnormal_thirst": "yes", "dry_lips_skin": "yes"},
            "Q07_day_urine_count": 8,
            "Q07_night_urine_count": 3,
            "Q07_urine_signs": {"foamy_urine": "yes", "weak_stream": "yes"},
            "Q07_edema_parts": {"morning_face_eyes": "yes", "evening_legs": "yes"},
            "Q12_eye_signs": {"eye_fatigue": "yes"},
            "Q13_skin_allergy": {"easy_bruising": "yes"},
            "Q13_neuromuscular": {"burning_plantar": "yes", "numbness_cramps": "yes"},
            "Q14_joint_sites": {"low_back": "yes", "knee": "yes"},
            "Q16_fukushin_signs": {"sobok_bulin": "yes"},
            "Q16_tongue_pulse": {"purple_stasis": "yes"},
            "Q16_lab_endoscopy": {"hba1c_diabetes": "yes", "ckd_proteinuria": "yes"},
        },
    },
]


# ==============================================================================
# 3. Deterministic Bayesian Question-to-CPV & Constitutional Log-Odds Compiler
# ==============================================================================
def _noisy_accumulate(cur: float, delta: float) -> float:
    """Smooth saturating evidence combination so redundant questions corroborate without linear explosion."""
    if abs(delta) < 1e-6:
        return cur
    if cur == 0.0:
        return float(max(-0.95, min(1.80, delta)))
    # Same sign -> sub-additive corroboration; opposite sign -> partial cancellation
    if (cur > 0 and delta > 0):
        rem = max(0.0, 1.85 - cur)
        return float(min(1.85, cur + delta * (rem / 1.85) * 0.88))
    if (cur < 0 and delta < 0):
        rem = max(0.0, 0.95 + cur)
        return float(max(-0.95, cur + delta * (rem / 0.95) * 0.82))
    return float(max(-0.95, min(1.85, cur + 0.72 * delta)))


def _analyze_medication_and_history_context(header: Dict[str, Any]) -> Tuple[Dict[str, float], List[str], str]:
    """Parses chief complaints, Western meds, and past medical/surgical history into CPV cues & safety alerts."""
    cc_parts = [
        str(header.get("chief_complaint_1") or "").strip(),
        str(header.get("chief_complaint_2") or "").strip(),
        str(header.get("chief_complaint_3") or "").strip(),
        str(header.get("extra_notes") or "").strip(),
    ]
    meds_txt = str(header.get("current_medications") or "").strip()
    hist_txt = str(header.get("past_history") or "").strip()
    combined = " / ".join([p for p in (cc_parts + [hist_txt]) if p])

    cpv_boost: Dict[str, float] = {}
    safety_notes: List[str] = []

    low_meds = meds_txt.lower()
    if any(k in low_meds for k in ("와파린", "아스피린", "엘리퀴스", "자렐토", "프라닥사", "클로피도그렐", "플라빅스", "항응고", "항혈소판", "warfarin", "aspirin")):
        safety_notes.append("항응고·항혈소판제 복용 확인: 강한 파혈·항트롬빈 소재(수질 히루딘 분획, 고용량 도인·맹충 등) 병용 시 출혈 위험 주의")
    if any(k in low_meds for k in ("수면제", "졸피뎀", "스틸녹스", "자낙스", "로라제팜", "클로나제팜", "안정제", "항우울")):
        safety_notes.append("중추신경 수면·안정제 복용 확인: 급격한 단약 없이 자율신경·수면 구조 안정 처방으로 점진 병행 권장")
    if any(k in low_meds for k in ("씬지로이드", "갑상선", "레보티록신")):
        safety_notes.append("갑상선 호르몬제 복용 확인: 공복 복용 시간과 한약 복용 간격을 최소 1~2시간 분리 권장")

    # Structured past history / chief complaint keyword triggers
    history_rules: List[Tuple[Tuple[str, ...], Dict[str, float]]] = [
        (("갑상선 기능저하", "갑상선기능저하", "하시모토"), {"S009": 0.70, "S034": 0.55, "S082": 0.55}),
        (("장상피화생", "위축성위염", "위축성 위염"), {"S079": 1.35, "S027": 0.65}),
        (("지방간", "간수치"), {"S120": 1.15}),
        (("당뇨", "당화혈색소"), {"S123": 1.10}),
        (("단백뇨", "사구체", "신부전", "신장병"), {"S036": 1.25, "S121": 0.85}),
        (("통풍", "요산"), {"S122": 1.25, "S018": 0.75}),
        (("자궁경부", "hpv", "이형성"), {"S128": 1.35}),
        (("산후풍", "출산 후 시림"), {"S009": 0.80, "S017": 0.90, "S095": 0.75}),
        (("항암", "방사선", "암 수술", "암수술"), {"S134": 1.35, "S053": 0.95}),
        (("쇼그렌", "레이노"), {"S135": 1.30}),
        (("류마티스", "강직성"), {"S129": 1.20}),
        (("안검하수", "근무력"), {"S046": 1.30}),
    ]
    low_comb = combined.lower()
    for kw_tuple, mapping in history_rules:
        if any(k in low_comb for k in kw_tuple):
            for scode, wt in mapping.items():
                cpv_boost[scode] = _noisy_accumulate(cpv_boost.get(scode, 0.0), wt)

    return cpv_boost, safety_notes, combined


def compile_intake_questionnaire(intake_payload: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """
    Compiles structured patient questionnaire answers (`header` + `answers`) into:
      - `symptom_inputs`: List[{"code": "S...", "severity": float}] (both positive and negative ruling-out!)
      - `const_priors`: Dict[constitution_id, log_odds_delta]
      - `anthropometrics`: {"bmi": float|None, "body_frame": str|None, "sex": str|None}
      - `synthesized_free_text`: concise Korean clinical narrative for transparency & NLP backup
      - `answered_summary`: counts of confirmed (`✓`), uncertain (`?`), numeric, and covered lineages
      - `medication_safety_notes`: clinical drug-herb caution banners
    """
    payload = intake_payload or {}
    header = payload.get("header") if isinstance(payload.get("header"), dict) else {}
    answers = payload.get("answers") if isinstance(payload.get("answers"), dict) else {}

    cpv_acc: Dict[str, float] = {}
    const_acc: Dict[str, float] = {}
    confirmed_labels: List[str] = []
    uncertain_labels: List[str] = []
    numeric_notes: List[str] = []
    lineage_hit_counts: Dict[str, int] = {"shanghan": 0, "sasang": 0, "wenbing": 0, "modern": 0}

    # 1. Header analysis (Chief complaints, meds, past diagnoses)
    hdr_cpv, med_notes, combined_hdr_text = _analyze_medication_and_history_context(header)
    for scode, wt in hdr_cpv.items():
        cpv_acc[scode] = _noisy_accumulate(cpv_acc.get(scode, 0.0), wt)

    sex = str(header.get("sex") or "").strip().lower()

    # 2. Evaluate all answered structured questions
    for q_id, raw_ans in answers.items():
        q_spec = QUESTION_BY_ID.get(q_id)
        if not q_spec or raw_ans is None:
            continue
        # Skip female-only section if explicitly male
        if sex == "male" and q_id.startswith("Q11_") and q_id != "Q11_status":
            continue

        q_type = q_spec["type"]
        if q_type == "single_choice":
            if isinstance(raw_ans, dict):
                sel_val = str(raw_ans.get("value") or "").strip()
                is_uncertain = bool(raw_ans.get("uncertain")) or (str(raw_ans.get("state") or "") == "uncertain")
            else:
                sel_val = str(raw_ans).strip()
                is_uncertain = False
            if not sel_val:
                continue
            opt = next((o for o in q_spec.get("options", []) if o["id"] == sel_val), None)
            if not opt:
                continue
            mult = UNCERTAIN_WEIGHT_FACTOR if is_uncertain else 1.0
            for scode, wt in opt["cpv"].items():
                cpv_acc[scode] = _noisy_accumulate(cpv_acc.get(scode, 0.0), float(wt) * mult)
            for cid, cdelta in opt["const_shift"].items():
                const_acc[cid] = const_acc.get(cid, 0.0) + float(cdelta) * mult
            for lt in opt.get("lineage_tags", []):
                if lt in lineage_hit_counts:
                    lineage_hit_counts[lt] += 1
            if opt["cpv"] or opt["const_shift"]:
                short_txt = f"{opt['label_ko']}"
                if is_uncertain:
                    uncertain_labels.append(short_txt)
                else:
                    confirmed_labels.append(short_txt)

        elif q_type == "multi_check" and isinstance(raw_ans, dict):
            for opt_id, state in raw_ans.items():
                if not state or state in ("no", "off", "false", False, 0):
                    continue
                opt = next((o for o in q_spec.get("options", []) if o["id"] == opt_id), None)
                if not opt:
                    continue
                is_uncertain = (str(state).lower() in ("uncertain", "?", "maybe"))
                mult = UNCERTAIN_WEIGHT_FACTOR if is_uncertain else 1.0
                for scode, wt in opt["cpv"].items():
                    cpv_acc[scode] = _noisy_accumulate(cpv_acc.get(scode, 0.0), float(wt) * mult)
                for cid, cdelta in opt["const_shift"].items():
                    const_acc[cid] = const_acc.get(cid, 0.0) + float(cdelta) * mult
                for lt in opt.get("lineage_tags", []):
                    if lt in lineage_hit_counts:
                        lineage_hit_counts[lt] += 1
                if is_uncertain:
                    uncertain_labels.append(opt["label_ko"])
                else:
                    confirmed_labels.append(opt["label_ko"])

    # 3. Quantitative Numeric Clinical Rules
    def _num(qid: str) -> Optional[float]:
        v = answers.get(qid)
        if isinstance(v, dict):
            v = v.get("value")
        if v is None or str(v).strip() == "":
            return None
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    water_l = _num("Q03_water_liters")
    if water_l is not None:
        numeric_notes.append(f"음수 {water_l:g}L/일")
        if water_l >= 2.4:
            cpv_acc["S021"] = _noisy_accumulate(cpv_acc.get("S021", 0.0), 0.75)
            const_acc["sasang_soyang"] = const_acc.get("sasang_soyang", 0.0) + 0.7
        elif water_l <= 0.7:
            cpv_acc["S022"] = _noisy_accumulate(cpv_acc.get("S022", 0.0), 0.55)
            const_acc["sasang_soeum"] = const_acc.get("sasang_soeum", 0.0) + 0.5

    alc_f = _num("Q04_alcohol_freq")
    if alc_f is not None and alc_f >= 3:
        numeric_notes.append(f"음주 주 {alc_f:g}회")
        cpv_acc["S120"] = _noisy_accumulate(cpv_acc.get("S120", 0.0), 0.55)
        const_acc["wangqi_shire"] = const_acc.get("wangqi_shire", 0.0) + 0.8

    smoke_p = _num("Q04_smoking_packs")
    if smoke_p is not None and smoke_p >= 0.5:
        numeric_notes.append(f"흡연 {smoke_p:g}갑/일")
        cpv_acc["S037"] = _noisy_accumulate(cpv_acc.get("S037", 0.0), 0.45)

    stool_days = _num("Q06_stool_interval_days")
    stool_per_day = _num("Q06_stool_per_day")
    if stool_days is not None and stool_days >= 3:
        numeric_notes.append(f"대변 {stool_days:g}일 1회")
        psych_ans = answers.get("Q06_stool_psychology")
        psych_val = psych_ans.get("value") if isinstance(psych_ans, dict) else psych_ans
        if psych_val == "wait_for_signal":
            cpv_acc["S088"] = _noisy_accumulate(cpv_acc.get("S088", 0.0), 1.15)
            const_acc["sasang_soeum"] = const_acc.get("sasang_soeum", 0.0) + 1.1
        else:
            cpv_acc["S030"] = _noisy_accumulate(cpv_acc.get("S030", 0.0), 0.95)
    elif stool_days == 1 and stool_per_day is not None and stool_per_day >= 3:
        numeric_notes.append(f"대변 1일 {stool_per_day:g}회")
        cpv_acc["S032"] = _noisy_accumulate(cpv_acc.get("S032", 0.0), 0.80)

    day_u = _num("Q07_day_urine_count")
    if day_u is not None:
        numeric_notes.append(f"주간뇨 {day_u:g}회")
        if day_u >= 8:
            cpv_acc["S091"] = _noisy_accumulate(cpv_acc.get("S091", 0.0), 0.70)
        elif day_u <= 2:
            cpv_acc["S034"] = _noisy_accumulate(cpv_acc.get("S034", 0.0), 0.75)

    night_u = _num("Q07_night_urine_count")
    if night_u is not None and night_u >= 1:
        numeric_notes.append(f"야간뇨 {night_u:g}회")
        if night_u >= 2:
            cpv_acc["S091"] = _noisy_accumulate(cpv_acc.get("S091", 0.0), 1.25)
            cpv_acc["S097"] = _noisy_accumulate(cpv_acc.get("S097", 0.0), 0.65)
            const_acc["wangqi_yangxu"] = const_acc.get("wangqi_yangxu", 0.0) + 1.0
        else:
            cpv_acc["S091"] = _noisy_accumulate(cpv_acc.get("S091", 0.0), 0.50)

    bed_h = _num("Q09_bedtime_hour")
    wake_h = _num("Q09_waketime_hour")
    if bed_h is not None and wake_h is not None:
        dur = (wake_h - bed_h) % 24.0
        if 1.0 <= dur <= 16.0:
            numeric_notes.append(f"수면 약 {dur:.1f}시간")
            if dur <= 5.5:
                cpv_acc["S043"] = _noisy_accumulate(cpv_acc.get("S043", 0.0), 0.75)

    cyc_d = _num("Q11_cycle_days")
    if cyc_d is not None and sex != "male":
        numeric_notes.append(f"생리주기 {cyc_d:g}일")
        if cyc_d >= 36 or cyc_d <= 22:
            cpv_acc["S055"] = _noisy_accumulate(cpv_acc.get("S055", 0.0), 0.90)

    colds_yr = _num("Q15_cold_per_year")
    if colds_yr is not None and colds_yr >= 4:
        numeric_notes.append(f"감기 연 {colds_yr:g}회")
        cpv_acc["S010"] = _noisy_accumulate(cpv_acc.get("S010", 0.0), min(1.35, 0.55 + 0.12 * colds_yr))
        const_acc["wangqi_qixu"] = const_acc.get("wangqi_qixu", 0.0) + 0.9

    # Joint pain count boost: multiple painful joints strongly elevate musculoskeletal LPF demand
    j_ans = answers.get("Q14_joint_sites")
    if isinstance(j_ans, dict):
        n_joints = sum(1 for v in j_ans.values() if v and v not in ("no", "off", False))
        if n_joints >= 3:
            cpv_acc["S017"] = _noisy_accumulate(cpv_acc.get("S017", 0.0), min(0.75, 0.18 * n_joints))

    # 4. Anthropometrics extraction
    bmi_val: Optional[float] = None
    if header.get("bmi") not in (None, ""):
        try:
            bmi_val = float(header["bmi"])
        except (TypeError, ValueError):
            bmi_val = None
    body_frame = str(header.get("body_frame") or "").strip() or None
    if body_frame == "upper_thoracic":
        cpv_acc["S080"] = _noisy_accumulate(cpv_acc.get("S080", 0.0), 0.95)
    elif body_frame == "abdominal_robust":
        cpv_acc["S081"] = _noisy_accumulate(cpv_acc.get("S081", 0.0), 1.05)
    elif body_frame == "slender_lower":
        cpv_acc["S082"] = _noisy_accumulate(cpv_acc.get("S082", 0.0), 0.95)

    # 5. Finalize sorted CPV inputs (keep meaningful positive >= 0.28 and explicit negative <= -0.35)
    symptom_inputs: List[Dict[str, Any]] = []
    for scode, val in sorted(cpv_acc.items()):
        if val >= 0.28 or val <= -0.35:
            symptom_inputs.append({"code": scode, "severity": round(val, 3)})

    # Build concise human-readable intake summary
    summary_bits: List[str] = []
    if combined_hdr_text:
        summary_bits.append(f"[주소증·병력] {combined_hdr_text}")
    if numeric_notes:
        summary_bits.append(f"[정량지표] {', '.join(numeric_notes)}")
    if confirmed_labels:
        summary_bits.append(f"[확인응답 {len(confirmed_labels)}건] " + " · ".join(confirmed_labels[:10]))
    if uncertain_labels:
        summary_bits.append(f"[애매(?) {len(uncertain_labels)}건] " + " · ".join(uncertain_labels[:5]))

    return {
        "symptom_inputs": symptom_inputs,
        "const_priors": {k: round(v, 3) for k, v in const_acc.items() if abs(v) >= 0.1},
        "anthropometrics": {
            "bmi": bmi_val,
            "body_frame": body_frame,
            "sex": sex or None,
            "const_priors": {k: round(v, 3) for k, v in const_acc.items() if abs(v) >= 0.1},
        },
        "synthesized_free_text": " | ".join(summary_bits),
        "medication_safety_notes": med_notes,
        "answered_summary": {
            "confirmed_count": len(confirmed_labels),
            "uncertain_count": len(uncertain_labels),
            "numeric_count": len(numeric_notes),
            "derived_positive_cpv_count": sum(1 for x in symptom_inputs if x["severity"] > 0),
            "derived_negative_cpv_count": sum(1 for x in symptom_inputs if x["severity"] < 0),
            "lineage_signal_counts": lineage_hit_counts,
        },
    }


def get_clinical_intake_schema() -> Dict[str, Any]:
    """Exports the complete 16-section patient intake questionnaire schema & realistic patient presets."""
    total_q = sum(len(s["questions"]) for s in CLINICAL_INTAKE_SECTIONS)
    total_opts = sum(
        len(q.get("options", [])) if q["type"] != "numeric" else 1
        for s in CLINICAL_INTAKE_SECTIONS
        for q in s["questions"]
    )
    return {
        "version": "5.3",
        "total_sections": len(CLINICAL_INTAKE_SECTIONS),
        "total_questions": total_q,
        "total_selectable_items": total_opts,
        "uncertain_weight_factor": UNCERTAIN_WEIGHT_FACTOR,
        "sections": [
            {
                "section_id": sec["section_id"],
                "order": sec["order"],
                "short_title_ko": sec["short_title_ko"],
                "title_ko": sec["title_ko"],
                "subtitle_ko": sec["subtitle_ko"],
                "lineage_pill": sec["lineage_Pill"],
                "questions": [
                    {
                        "id": q["id"],
                        "type": q["type"],
                        "prompt_ko": q["prompt_ko"],
                        "allow_uncertain": bool(q.get("allow_uncertain", True)),
                        "unit_ko": q.get("unit_ko", ""),
                        "min": q.get("min"),
                        "max": q.get("max"),
                        "step": q.get("step"),
                        "placeholder": q.get("placeholder", ""),
                        "options": [
                            {"id": o["id"], "label_ko": o["label_ko"]}
                            for o in q.get("options", [])
                        ],
                    }
                    for q in sec["questions"]
                ],
            }
            for sec in CLINICAL_INTAKE_SECTIONS
        ],
        "intake_presets": CLINICAL_INTAKE_PRESETS,
    }
