"""
Zhengsu Syndrome-Element Differentiation × NP Quad-Axis Transcriptomic & Systems Pharmacology Inference Engine
(`zhengsu_quad_axis_engine.py` — v4.9).

Harmonizes Prof. Zhu Wenfeng's *Zhengsu Differentiation System* (朱文鋒 《證素辨證學》, People's Medical Publishing House, 2008:
Three-Tier Dual-Network `證候 → 證素 → 證名`, 53 Syndrome Elements = 20 `病位證素` + 33 `病性證素`, signed dual-weight scale,
Scissors-Cross specificity calibration, and adaptive floating thresholds `70 / 100 / 150`) with the **NP Quad-Axis Workstation**:

  1. Four-Tier Triple-Network Coupling (`문진·증상·설맥·복진 + 체질 → 53 증소 → 전사체·장기귀경 수요 벡터 → 처방·가감·신규배오·약침`):
     - 20 Disease-Location Zhengsu (`ZS01..ZS20`) -> Stage 8 6-Organ Tropism Atlas + Anatomical Compartment Gut-Wing Gating (`gamma_gut`)
       + Parenteral Local-Depot Targetability Classification.
     - 33 Disease-Nature Zhengsu (`ZS21..ZS53`) -> Stage 9 Signed Host-Gene Pathological Perturbation Signature (`v_patient`, + overexpressed
       disease drivers to suppress, - depleted protective hubs to restore) + Thermal/Deficiency-Excess Vector.
     - Constitutional Priors (`사상체질 4종` + Wang Qi `구종체질 9종`) -> Baseline Zhengsu Prior Shift + Herb-Constitution Safety Gate (`Phi_const`).
     - Yoshimasu Todo's *Yakjing* (`《약징》 주치·방치`) Somatic/Abdominal Sign Direct Herb-Occupancy Coupling.

  2. Fast Cached Vectorized Quad-Axis Mechanistic Evaluator (750 Prescriptions × 220 Materia Medica × 141 Phytochemicals):
     - Evaluates Stage 1 RDKit SMIRKS gut metabolism/ADME, Stage 2 calibrated targets, Stage 3 MASI/gutMGene signed propagation,
       Stage 4 Dual-Wing Noisy-OR & Harmonic Convergence, Stage 8 6-organ tropism & clean ADMET, and Stage 9 k-herb null-standardized
       patient transcriptome cosine reversal (`TRS_patient`, `Z_spec`) in <50 ms.

  3. Four Probabilistic Clinical-Mechanistic Outputs:
     - [Oral Mode A] Ranked Posterior Probability over all 750 Prescriptions (filterable by `전체 / 상한금궤 / 사상체질 / 온병전수 / 국의대사10인`).
     - [Oral Mode B] Within-Prescription Herb Addition (`+가미`), Removal (`-거제`), and Hill Dose-Occupancy Gram-Ratio Optimization (`Δg`).
     - [Oral Mode C] De Novo Personalized Multi-Herb Synthesis (`군·신·좌·사` 5~6미 새로운 약재 구성 도출).
     - [Injectable / Pharmacopuncture Mode D] 3-Tier Clinical-Biophysical Parenteral Feasibility Classifier (`Tier A 적합 / Tier B 조건부 보조 /
       Tier C 단독 부적합·경구필수`) + `parenteral_extraction_engine.py` Multi-Solvent Thermodynamic Yield (`eta_total`), `0.22 um` WFI
       Sterile Retention, `MRGPRX2` Mast-Cell Pseudo-Allergy QSAR, and `e-Hemolytic-Saponin` RBC Lysis (`pHC50`) Constrained Proposal Engine.
"""

from __future__ import annotations

import hashlib
import json
import logging
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import duckdb
import numpy as np
import pandas as pd

from parenteral_extraction_engine import (
    EXTRACTION_METHODS_CATALOG,
    PARENTERAL_INTACT_CURATED_TARGETS,
    PARENTERAL_ROUTES_CATALOG,
    PARENTERAL_WING_B_RULES,
    compute_compound_extraction_profile,
    evaluate_parenteral_compound_safety,
    normalize_parenteral_config,
)
from shanghan_jingui_yakjing_catalog import get_yakjing_for_herb
from stage8_pk_admet_organ_axis import ORGAN_GENE_ATLAS
from stage89_specificity_calibrator import (
    COLON_LOCAL_BARRIER_GENES,
    NOCICEPTOR_DESENSITIZATION_GENES,
    ORGAN_COMPARTMENT_SPECS,
    REGULARIZED_COSINE_TAU,
)
from wenbing_master_formulas_catalog import GUOYI_DASHI_10_ROSTER

logger = logging.getLogger("zhengsu_quad_axis_engine")

# Canonical Stage 8 Organ Keys
ORG_COLON = "Colon_Mucosal_Barrier (대장·점막장벽)"
ORG_KIDNEY = "Kidney_Renal_Fluid (신장·수분전해질)"
ORG_LIVER = "Liver_Hepatobiliary (간·담즙대사)"
ORG_IMMUNE = "Immune_Macrophage_Treg (면역·항염)"
ORG_VASC = "Vascular_Endothelium (심혈관·내피)"
ORG_BRAIN = "Brain_Neuro_Vagal (뇌신경·자율신경)"
ALL_ORGANS = [ORG_COLON, ORG_KIDNEY, ORG_LIVER, ORG_IMMUNE, ORG_VASC, ORG_BRAIN]


# ==============================================================================
# 1. Complete 53 Syndrome Elements (《證素辨證學》 Ch.3 Verbatim #01..#53)
#    #01..#20: 病位證素 (Disease-Location Zhengsu)
#    #21..#53: 病性證素 (Disease-Nature Zhengsu)
# ==============================================================================
ZHENGSU_53_CATALOG: Dict[str, Dict[str, Any]] = {
    # --- 20 Disease-Location Syndrome Elements (病位證素 #01..#20) ---
    "ZS01": {
        "id": "ZS01", "book_no": "01", "kind": "location", "ko": "심신[뇌]", "hanja": "心神[腦]",
        "organ_weights": {ORG_BRAIN: 0.58, ORG_VASC: 0.24, ORG_IMMUNE: 0.18},
        "gamma_gut": 0.10, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["신혼", "섬어", "실면", "불면", "경계", "건망", "전광", "두풍", "뇌", "치매", "중풍", "심번"],
        "desc_ko": "대뇌 피질·변연계·자율신경 각성 및 뇌혈관-신경면역 축",
    },
    "ZS02": {
        "id": "ZS02", "book_no": "02", "kind": "location", "ko": "심", "hanja": "心",
        "organ_weights": {ORG_VASC: 0.62, ORG_BRAIN: 0.26, ORG_IMMUNE: 0.12},
        "gamma_gut": 0.08, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["심계", "정충", "흉통", "심통", "관상동맥", "심부전", "심양", "심음", "구설생창", "맥결대"],
        "desc_ko": "심근 대사·관상동맥 내피(eNOS) 및 심장 자율신경 박동 조절 축",
    },
    "ZS03": {
        "id": "ZS03", "book_no": "03", "kind": "location", "ko": "폐", "hanja": "肺",
        "organ_weights": {ORG_IMMUNE: 0.54, ORG_VASC: 0.26, ORG_BRAIN: 0.20},
        "gamma_gut": 0.24, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["해수", "천촉", "천식", "폐", "인통", "비색", "객담", "기단", "비염", "상기도"],
        "desc_ko": "호흡기 상피·기관지 평활근·폐포 선천면역 및 폐-장 점막 축",
    },
    "ZS04": {
        "id": "ZS04", "book_no": "04", "kind": "location", "ko": "비", "hanja": "脾",
        "organ_weights": {ORG_COLON: 0.52, ORG_IMMUNE: 0.28, ORG_LIVER: 0.20},
        "gamma_gut": 0.88, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["비허", "식소", "변당", "설사", "복만", "건비", "소화", "기함", "권태", "중기"],
        "desc_ko": "장관 영양 흡수·장내 미생물 생태계(SCFA)·점막 Treg 면역 및 대사 항상성 축",
    },
    "ZS05": {
        "id": "ZS05", "book_no": "05", "kind": "location", "ko": "간", "hanja": "肝",
        "organ_weights": {ORG_LIVER: 0.56, ORG_BRAIN: 0.24, ORG_VASC: 0.20},
        "gamma_gut": 0.28, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["간", "협통", "협늑", "현훈", "소간", "울결", "지방간", "간경변", "목적", "구련"],
        "desc_ko": "간-담즙 핵수용체(FXR/PPAR)·간성상세포 섬유화 제어 및 자율신경 긴장도 축",
    },
    "ZS06": {
        "id": "ZS06", "book_no": "06", "kind": "location", "ko": "신", "hanja": "腎",
        "organ_weights": {ORG_KIDNEY: 0.58, ORG_VASC: 0.24, ORG_IMMUNE: 0.18},
        "gamma_gut": 0.14, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["신허", "신음", "신양", "요슬", "부종", "단백뇨", "신병", "이명", "골다공", "야뇨"],
        "desc_ko": "사구체 내피·세뇨관 수분전해질(AQP2) 및 시상하부-뇌하수체-부신/성선(HPA/HPG) 축",
    },
    "ZS07": {
        "id": "ZS07", "book_no": "07", "kind": "location", "ko": "위", "hanja": "胃",
        "organ_weights": {ORG_COLON: 0.54, ORG_BRAIN: 0.24, ORG_IMMUNE: 0.22},
        "gamma_gut": 0.78, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["위완", "구토", "오심", "심하비", "탄산", "애기", "위염", "위음", "조열", "장상피화생"],
        "desc_ko": "위점막 상피 방어벽·미주신경 위배출 운동 및 상부 위장관 염증 제어 축",
    },
    "ZS08": {
        "id": "ZS08", "book_no": "08", "kind": "location", "ko": "담", "hanja": "膽",
        "organ_weights": {ORG_LIVER: 0.58, ORG_BRAIN: 0.26, ORG_IMMUNE: 0.16},
        "gamma_gut": 0.30, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["구고", "황달", "담열", "경계", "온담", "흉협고만", "인진"],
        "desc_ko": "담즙산 분비·장간순환(FXR/GPBAR1) 및 신경성 경계·수면 조율 축",
    },
    "ZS09": {
        "id": "ZS09", "book_no": "09", "kind": "location", "ko": "소장", "hanja": "小腸",
        "organ_weights": {ORG_COLON: 0.50, ORG_KIDNEY: 0.30, ORG_IMMUNE: 0.20},
        "gamma_gut": 0.80, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["소장", "도적", "소변적삽", "분청별탁", "복통설사"],
        "desc_ko": "소장 상피 수분·영양 분별 흡수 및 점막 선천면역(IL-22/AHR) 축",
    },
    "ZS10": {
        "id": "ZS10", "book_no": "10", "kind": "location", "ko": "대장", "hanja": "大腸",
        "organ_weights": {ORG_COLON: 0.68, ORG_IMMUNE: 0.22, ORG_LIVER: 0.10},
        "gamma_gut": 1.00, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["변비", "조시", "이질", "리급후중", "농혈변", "대장", "결장염", "하리", "승기"],
        "desc_ko": "대장 점막 밀착연접(TJP1/OCLN/MUC2)·혐기성 공생균총 및 장관 운동 축",
    },
    "ZS11": {
        "id": "ZS11", "book_no": "11", "kind": "location", "ko": "방광", "hanja": "膀胱",
        "organ_weights": {ORG_KIDNEY: 0.64, ORG_IMMUNE: 0.20, ORG_VASC: 0.16},
        "gamma_gut": 0.12, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["소변불리", "소변단적", "혈뇨", "임증", "방광", "오령", "저령"],
        "desc_ko": "하부 요로·방광 요로상피 방어 및 배뇨 자율신경·수분 배출 축",
    },
    "ZS12": {
        "id": "ZS12", "book_no": "12", "kind": "location", "ko": "포궁", "hanja": "胞宮",
        "organ_weights": {ORG_VASC: 0.44, ORG_KIDNEY: 0.34, ORG_BRAIN: 0.22},
        "gamma_gut": 0.16, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["월경", "통경", "포궁", "난포", "배란", "붕루", "대하", "갱년기", "자궁"],
        "desc_ko": "자궁내막 혈관 재형성·난소 에스트로겐/프로게스테론(ESR2) 및 심-신-자궁 생식축",
    },
    "ZS13": {
        "id": "ZS13", "book_no": "13", "kind": "location", "ko": "정실", "hanja": "精室",
        "organ_weights": {ORG_KIDNEY: 0.48, ORG_VASC: 0.36, ORG_IMMUNE: 0.16},
        "gamma_gut": 0.14, "parenteral_loc_tier": "oral_luminal_mandatory",
        "ind_keywords": ["전립선", "유정", "실정", "양위", "남과", "정실"],
        "desc_ko": "전립선·생식선 미세순환 및 남성 생식내분비·골반저 신경혈관 축",
    },
    "ZS14": {
        "id": "ZS14", "book_no": "14", "kind": "location", "ko": "흉격[상초]", "hanja": "胸膈[上焦]",
        "organ_weights": {ORG_VASC: 0.40, ORG_IMMUNE: 0.36, ORG_BRAIN: 0.24},
        "gamma_gut": 0.18, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["흉만", "흉비", "흉격", "상초", "오뇌", "결흉", "대기하함"],
        "desc_ko": "흉곽·종격동·심폐 미세혈관 및 상초 미주신경 감각 축",
    },
    "ZS15": {
        "id": "ZS15", "book_no": "15", "kind": "location", "ko": "소복[하초]", "hanja": "少腹[下焦]",
        "organ_weights": {ORG_KIDNEY: 0.38, ORG_COLON: 0.32, ORG_VASC: 0.30},
        "gamma_gut": 0.34, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["소복", "하초", "산기", "축혈", "골반"],
        "desc_ko": "하복부·골반강 정맥총 미세순환 및 하초 장-비뇨생식 신경총 축",
    },
    "ZS16": {
        "id": "ZS16", "book_no": "16", "kind": "location", "ko": "표", "hanja": "表",
        "organ_weights": {ORG_IMMUNE: 0.52, ORG_BRAIN: 0.26, ORG_VASC: 0.22},
        "gamma_gut": 0.16, "parenteral_loc_tier": "local_depot_high",
        "ind_keywords": ["해표", "오한", "발열", "위분", "무한", "유한", "항배강", "풍온초기"],
        "desc_ko": "체표 체온조절 혈관·점막 1차 선천면역(TLR4/인터페론) 및 감각신경(TRPA1/V1) 축",
    },
    "ZS17": {
        "id": "ZS17", "book_no": "17", "kind": "location", "ko": "반표반리[막원]", "hanja": "半表半裏[膜原]",
        "organ_weights": {ORG_IMMUNE: 0.42, ORG_LIVER: 0.38, ORG_COLON: 0.20},
        "gamma_gut": 0.35, "parenteral_loc_tier": "segmental_visceral_moderate",
        "ind_keywords": ["한열왕래", "반표반리", "소양", "막원", "흉협고만", "시호", "달원"],
        "desc_ko": "장간막·담도·림프 면역 경계부(막원) 및 간-장 면역조절 축",
    },
    "ZS18": {
        "id": "ZS18", "book_no": "18", "kind": "location", "ko": "기부[피부]", "hanja": "肌膚",
        "organ_weights": {ORG_IMMUNE: 0.50, ORG_VASC: 0.32, ORG_BRAIN: 0.18},
        "gamma_gut": 0.22, "parenteral_loc_tier": "local_depot_high",
        "ind_keywords": ["발반", "발진", "두드러기", "소양", "피부", "창양", "부종", "황한"],
        "desc_ko": "피부 미세혈관·비만세포/각질세포 면역장벽 및 말초 소양·통각 수용체 축",
    },
    "ZS19": {
        "id": "ZS19", "book_no": "19", "kind": "location", "ko": "경락", "hanja": "經絡",
        "organ_weights": {ORG_BRAIN: 0.44, ORG_VASC: 0.38, ORG_IMMUNE: 0.18},
        "gamma_gut": 0.10, "parenteral_loc_tier": "local_depot_high",
        "ind_keywords": ["경락", "통락", "마목", "반신불수", "구안와사", "혈비", "신경병증"],
        "desc_ko": "말초 신경다발·신경영양 미세혈관(vasa nervorum) 및 근막 간질 신호전달 축",
    },
    "ZS20": {
        "id": "ZS20", "book_no": "20", "kind": "location", "ko": "근골[관절]", "hanja": "筋骨[關節]",
        "organ_weights": {ORG_IMMUNE: 0.42, ORG_BRAIN: 0.32, ORG_VASC: 0.26},
        "gamma_gut": 0.12, "parenteral_loc_tier": "local_depot_high",
        "ind_keywords": ["관절", "근골", "비증", "완비", "통풍", "류마티스", "구련", "골절통", "근무력"],
        "desc_ko": "관절 활막·연골하골·골격근 섬유 및 통각 C-섬유(TRPV1/P2RX7/MMP9) 축",
    },

    # --- 33 Disease-Nature Syndrome Elements (病性證素 #21..#53) ---
    # thermal_score: -1.0 (pure cold, requires warming) to +1.0 (pure heat, requires cooling)
    # deficiency_score: -1.0 (pure excess) to +1.0 (pure deficiency)
    # parenteral_nature_fit: +1.0 (ideal local/acute target) to -1.0 (requires chronic oral nutrition/microbiome)
    "ZS21": {
        "id": "ZS21", "book_no": "21", "kind": "nature", "ko": "(외)풍", "hanja": "(外)風",
        "thermal": 0.0, "deficiency": -0.6, "parenteral_fit": 0.45,
        "gene_sig": {"TLR4": 2.0, "TNF": 1.8, "IL6": 1.7, "TRPA1": 1.8, "PTGS2": 1.9, "ICAM1": 1.5, "HMOX1": -1.5, "NFE2L2": -1.5},
        "ind_keywords": ["외풍", "풍한", "풍열", "풍온", "오풍", "재채기", "비루", "소양", "두드러기", "해표"],
        "herb_cats": ["해표"],
        "desc_ko": "외부 병원체·알레르겐 침입에 따른 점막·피부 선천면역 및 감각신경 과민 반응",
    },
    "ZS22": {
        "id": "ZS22", "book_no": "22", "kind": "nature", "ko": "한", "hanja": "寒",
        "thermal": -1.0, "deficiency": -0.4, "parenteral_fit": 0.65,
        "gene_sig": {"TRPA1": 2.2, "TRPV1": 2.0, "PTGS2": 1.8, "PLA2G4A": 1.6, "NOS3": -2.4, "ADRB2": -1.8, "PRKAA1": -1.7, "PPARG": -1.6},
        "ind_keywords": ["한습", "한사", "오한", "냉통", "궐냉", "온중", "산한", "한음"],
        "herb_cats": ["온중", "온양", "산한"],
        "desc_ko": "혈관수축·미세순환 저하·냉각 통각수용체(TRPA1) 과흥분 및 대사 열생산 저하",
    },
    "ZS23": {
        "id": "ZS23", "book_no": "23", "kind": "nature", "ko": "혈한", "hanja": "血寒",
        "thermal": -0.95, "deficiency": -0.3, "parenteral_fit": 0.72,
        "gene_sig": {"TRPA1": 2.1, "ICAM1": 1.8, "PTGS2": 1.8, "ALOX5": 1.6, "NOS3": -2.6, "HMOX1": -1.9, "SIRT1": -1.7},
        "ind_keywords": ["혈한", "수족궐한", "당귀사역", "통경", "한응혈어", "냉통"],
        "herb_cats": ["활혈", "온경", "산한"],
        "desc_ko": "말초·골반 미세동맥 한성 연축, 내피 eNOS 저하 및 허혈성 통증",
    },
    "ZS24": {
        "id": "ZS24", "book_no": "24", "kind": "nature", "ko": "화[열]", "hanja": "火[熱]",
        "thermal": 1.0, "deficiency": -0.8, "parenteral_fit": 0.55,
        "gene_sig": {"TNF": 2.8, "IL1B": 2.7, "IL6": 2.6, "NLRP3": 2.5, "RELA": 2.4, "NFKB1": 2.2, "STAT3": 2.1, "NOS2": 2.3, "PTGS2": 2.2, "TLR4": 2.2, "HMOX1": -1.8, "IL10": -1.8},
        "ind_keywords": ["장열", "발열", "고열", "청열", "사화", "실열", "기분", "구갈", "심번", "황태"],
        "herb_cats": ["청열"],
        "desc_ko": "급·만성 NF-κB / NLRP3 / JAK-STAT 염증성 사이토카인 폭주 및 대사 항진",
    },
    "ZS25": {
        "id": "ZS25", "book_no": "25", "kind": "nature", "ko": "혈열", "hanja": "血熱",
        "thermal": 0.95, "deficiency": -0.6, "parenteral_fit": 0.30,
        "gene_sig": {"TNF": 2.6, "IL6": 2.5, "ICAM1": 2.5, "MMP9": 2.2, "NLRP3": 2.3, "RIPK1": 2.0, "PTGS2": 2.1, "NOS3": -2.0, "HMOX1": -2.1, "NFE2L2": -1.9},
        "ind_keywords": ["영분", "혈분", "혈열", "발반", "발진", "량혈", "설강", "어열", "출혈"],
        "herb_cats": ["청영량혈", "량혈"],
        "desc_ko": "혈관내피 염증 활성화(ICAM1/MMP9), 모세혈관 투과성 폭주 및 혈소판·보체 과활성",
    },
    "ZS26": {
        "id": "ZS26", "book_no": "26", "kind": "nature", "ko": "서", "hanja": "暑",
        "thermal": 0.85, "deficiency": -0.2, "parenteral_fit": -0.10,
        "gene_sig": {"IL6": 2.3, "TNF": 2.1, "NOS2": 2.0, "AQP2": 2.0, "HIF1A": 1.8, "PRKAA1": -1.9, "NOS3": -1.8, "HMOX1": -1.8, "SIRT1": -1.7},
        "ind_keywords": ["서온", "서열", "청서", "다한", "복서", "서습"],
        "herb_cats": ["청서", "청열"],
        "desc_ko": "고온 열스트레스에 의한 발한 탈수·전해질 소실 및 내피·미토콘드리아 피로",
    },
    "ZS27": {
        "id": "ZS27", "book_no": "27", "kind": "nature", "ko": "조", "hanja": "燥",
        "thermal": 0.45, "deficiency": 0.35, "parenteral_fit": -0.55,
        "gene_sig": {"IL1B": 1.8, "TNF": 1.7, "MMP9": 1.8, "TGFB1": 1.7, "MUC2": -2.6, "TJP1": -2.1, "OCLN": -2.0, "AQP2": 1.6, "IL10": -1.8},
        "ind_keywords": ["추조", "온조", "양조", "건해", "윤조", "변비", "구건", "인조"],
        "herb_cats": ["윤조", "양음"],
        "desc_ko": "호흡기·장관 점액층(MUC2) 고갈, 상피 건조 손상 및 장관 수분 결핍",
    },
    "ZS28": {
        "id": "ZS28", "book_no": "28", "kind": "nature", "ko": "습", "hanja": "濕",
        "thermal": -0.15, "deficiency": -0.5, "parenteral_fit": 0.10,
        "gene_sig": {"TLR4": 2.3, "MYD88": 2.0, "AQP2": 2.2, "PLA2G4A": 1.9, "TNF": 1.8, "UCP2": 1.7, "NR1H4": -2.1, "PPARG": -2.0, "PRKAA1": -2.0, "FFAR2": -1.9, "TJP1": -1.8},
        "ind_keywords": ["습온", "습열", "한습", "화습", "이습", "신중", "흉민", "태백니", "태황니"],
        "herb_cats": ["화습", "이습", "조습"],
        "desc_ko": "장관 투과성 증가·대사성 내독소혈증(LPS-TLR4)·간질 수분 저류 및 지질대사 정체",
    },
    "ZS29": {
        "id": "ZS29", "book_no": "29", "kind": "nature", "ko": "담", "hanja": "痰",
        "thermal": 0.05, "deficiency": -0.5, "parenteral_fit": 0.05,
        "gene_sig": {"IL6": 2.0, "STAT3": 2.0, "NLRP3": 1.9, "TGFB1": 1.8, "UCP2": 1.8, "GSK3B": 1.6, "PPARG": -2.1, "PRKAA1": -2.2, "LDLR": -2.0, "SIRT1": -1.8},
        "ind_keywords": ["담음", "화담", "담열", "풍담", "담습", "고지혈", "결절", "매핵기", "현훈"],
        "herb_cats": ["화담", "소담"],
        "desc_ko": "점액 과분비·지질대사 이상(이상지질혈증)·만성 대사염증 및 조직 증식성 결절",
    },
    "ZS30": {
        "id": "ZS30", "book_no": "30", "kind": "nature", "ko": "음", "hanja": "飲",
        "thermal": -0.55, "deficiency": -0.2, "parenteral_fit": -0.35,
        "gene_sig": {"AQP2": 2.4, "PLA2G4A": 2.0, "TRPA1": 1.7, "IL6": 1.6, "NOS3": -1.9, "PPARG": -1.8, "PRKAA1": -1.8},
        "ind_keywords": ["수음", "담음", "현음", "지음", "진수음", "희백담", "영계"],
        "herb_cats": ["이수", "온폐활담"],
        "desc_ko": "장막강(흉수·위내정수)·기관지 내 저단백 장액성 체액 저류 및 수분채널 불균형",
    },
    "ZS31": {
        "id": "ZS31", "book_no": "31", "kind": "nature", "ko": "수정", "hanja": "水停",
        "thermal": -0.30, "deficiency": -0.3, "parenteral_fit": -0.25,
        "gene_sig": {"AQP2": 2.7, "PLA2G4A": 2.2, "TGFB1": 1.8, "HIF1A": 1.7, "NOS3": -2.2, "NR1H4": -2.0, "HMOX1": -1.8},
        "ind_keywords": ["부종", "수종", "소변불리", "이수", "수역", "로뇌수어", "복수"],
        "herb_cats": ["이수", "이뇨"],
        "desc_ko": "신장·혈관·뇌간질의 삼투압 및 아쿠아포린(AQP2) 수분 배출 장애와 부종",
    },
    "ZS32": {
        "id": "ZS32", "book_no": "32", "kind": "nature", "ko": "기체", "hanja": "氣滯",
        "thermal": 0.10, "deficiency": -0.6, "parenteral_fit": 0.50,
        "gene_sig": {"TRPV1": 1.9, "TRPA1": 1.7, "P2RX7": 2.0, "PTGS2": 1.8, "PDE4B": 1.8, "RELA": 1.5, "NR1H4": -1.7, "GPBAR1": -1.8, "FFAR3": -1.7},
        "ind_keywords": ["기체", "기울", "창만", "창통", "행기", "소간", "태식", "협통"],
        "herb_cats": ["행기", "이기", "소간"],
        "desc_ko": "장관·담도·혈관 평활근 운동성 실조, 내장 과민성(TRPV1/P2RX7) 및 자율신경 울체",
    },
    "ZS33": {
        "id": "ZS33", "book_no": "33", "kind": "nature", "ko": "(기)폐", "hanja": "(氣)閉",
        "thermal": 0.50, "deficiency": -0.9, "parenteral_fit": 0.60,
        "gene_sig": {"NLRP3": 2.6, "TNF": 2.5, "IL1B": 2.5, "HIF1A": 2.2, "ICAM1": 2.1, "P2RX7": 2.2, "NOS3": -2.2, "BCL2": -1.8},
        "ind_keywords": ["폐증", "개규", "혼미", "신혼", "담열폐", "안궁", "지보"],
        "herb_cats": ["개규"],
        "desc_ko": "급성 신경염증·뇌부종·기도 또는 미세순환의 급격한 폐색 위기",
    },
    "ZS34": {
        "id": "ZS34", "book_no": "34", "kind": "nature", "ko": "혈어", "hanja": "血瘀",
        "thermal": -0.05, "deficiency": -0.6, "parenteral_fit": 0.88,
        "gene_sig": {"ICAM1": 2.5, "MMP9": 2.2, "TGFB1": 2.3, "PTGS2": 2.1, "ALOX5": 2.0, "ALOX15": 1.9, "HIF1A": 2.0, "P2RX7": 1.9, "NOS3": -2.7, "HMOX1": -2.1, "NFE2L2": -2.0, "SIRT1": -1.8},
        "ind_keywords": ["혈어", "어혈", "활혈", "화어", "축어", "자통", "설자암", "미형징가", "혈전", "섬유화"],
        "herb_cats": ["활혈", "화어", "파혈"],
        "desc_ko": "혈관내피 기능장애(eNOS 저하·ICAM1 상승), 혈전성 미세순환 장애, 조직 저산소증 및 섬유화(TGFB1)",
    },
    "ZS35": {
        "id": "ZS35", "book_no": "35", "kind": "nature", "ko": "농", "hanja": "膿",
        "thermal": 0.75, "deficiency": -0.7, "parenteral_fit": 0.20,
        "gene_sig": {"IL1B": 2.7, "TNF": 2.6, "MMP9": 2.5, "NLRP3": 2.4, "NOS2": 2.3, "TLR4": 2.2, "IL10": -1.9, "HMOX1": -1.8},
        "ind_keywords": ["배농", "농혈", "옹저", "폐옹", "장옹"],
        "herb_cats": ["청열해독"],
        "desc_ko": "호중구 침윤·기질금속단백분해효소(MMP9) 조직 융해 및 화농성 염증",
    },
    "ZS36": {
        "id": "ZS36", "book_no": "36", "kind": "nature", "ko": "충적", "hanja": "蟲積",
        "thermal": 0.0, "deficiency": -0.5, "parenteral_fit": -0.90,
        "gene_sig": {"IL6": 1.8, "TLR4": 1.9, "PTGS2": 1.7, "TJP1": -1.9, "MUC2": -1.8, "IL22": -1.7},
        "ind_keywords": ["회궐", "오매환", "충적", "구충"],
        "herb_cats": ["구충", "삽장"],
        "desc_ko": "장관 기생충·이상 미생물 증식 및 담도-장관 반사성 경련",
    },
    "ZS37": {
        "id": "ZS37", "book_no": "37", "kind": "nature", "ko": "식적", "hanja": "食積",
        "thermal": 0.15, "deficiency": -0.6, "parenteral_fit": -0.95,
        "gene_sig": {"TLR4": 1.9, "TNF": 1.6, "UCP2": 1.7, "PPARG": -1.9, "PRKAA1": -2.0, "NR1H4": -1.9, "FFAR2": -2.0, "FFAR3": -1.8},
        "ind_keywords": ["식적", "소식", "보화", "불소화", "복창", "애부탄산"],
        "herb_cats": ["소식"],
        "desc_ko": "소화효소·위장관 운동 정체 및 미소화 영양분에 의한 장내 이상발효",
    },
    "ZS38": {
        "id": "ZS38", "book_no": "38", "kind": "nature", "ko": "양항", "hanja": "陽亢",
        "thermal": 0.65, "deficiency": 0.15, "parenteral_fit": 0.25,
        "gene_sig": {"ICAM1": 2.0, "NLRP3": 1.9, "HIF1A": 1.8, "NOS2": 1.8, "PTGS2": 1.8, "NOS3": -2.5, "SIRT1": -1.9, "NFE2L2": -1.8},
        "ind_keywords": ["간양", "양항", "평간", "잠양", "고혈압", "두창통", "현훈이명"],
        "herb_cats": ["평간", "잠양"],
        "desc_ko": "교감신경 항진·뇌심혈관 저항 상승(eNOS 저하) 및 신경혈관 흥분성 증폭",
    },
    "ZS39": {
        "id": "ZS39", "book_no": "39", "kind": "nature", "ko": "기허", "hanja": "氣虛",
        "thermal": -0.25, "deficiency": 0.90, "parenteral_fit": -0.70,
        "gene_sig": {"HDAC1": 1.8, "IL6": 1.6, "UCP2": 1.7, "PRKAA1": -2.6, "SIRT1": -2.2, "SIRT3": -2.0, "PPARG": -2.0, "FOXP3": -2.2, "IL10": -2.1, "AKT1": -1.7, "HMOX1": -1.8},
        "ind_keywords": ["기허", "익기", "보중", "기단", "권태", "자한", "맥허", "부정"],
        "herb_cats": ["보익", "보중익기"],
        "desc_ko": "미토콘드리아 ATP 생합성(AMPK/SIRT1/3) 저하, 점막 Treg 면역 약화 및 조직 피로",
    },
    "ZS40": {
        "id": "ZS40", "book_no": "40", "kind": "nature", "ko": "기함", "hanja": "氣陷",
        "thermal": -0.30, "deficiency": 0.95, "parenteral_fit": -0.80,
        "gene_sig": {"HDAC1": 1.8, "TGFB1": 1.5, "PRKAA1": -2.5, "SIRT1": -2.2, "NOS3": -2.0, "TJP1": -2.1, "OCLN": -2.0, "FOXP3": -2.1},
        "ind_keywords": ["기함", "하함", "승함", "보중익기", "안검하수", "근무력", "구설탈항"],
        "herb_cats": ["보중익기"],
        "desc_ko": "평활근·골격근 신경근 접합부 긴장도 저하, 내장 지지력 약화 및 만성 점막 하수",
    },
    "ZS41": {
        "id": "ZS41", "book_no": "41", "kind": "nature", "ko": "기불고", "hanja": "氣不固",
        "thermal": -0.25, "deficiency": 0.85, "parenteral_fit": -0.75,
        "gene_sig": {"AQP2": 1.9, "IL6": 1.5, "PRKAA1": -2.1, "FOXP3": -2.1, "TJP1": -2.2, "CLDN1": -2.0, "NOS3": -1.8},
        "ind_keywords": ["불고", "자한", "옥병풍", "활설", "유뇨", "유정", "고표", "수삽"],
        "herb_cats": ["보익", "수삽"],
        "desc_ko": "상피 장벽 누수·자율신경 괄약근/한선 조절 약화 및 점막 방어력 저하",
    },
    "ZS42": {
        "id": "ZS42", "book_no": "42", "kind": "nature", "ko": "(기)탈", "hanja": "(氣)脫",
        "thermal": -0.50, "deficiency": 1.00, "parenteral_fit": 0.35,
        "gene_sig": {"HIF1A": 2.4, "NOS2": 2.2, "TNF": 2.0, "PRKAA1": -2.6, "ADRB2": -2.3, "NOS3": -2.4, "AKT1": -2.2, "SIRT1": -2.2},
        "ind_keywords": ["욕탈", "고탈", "생맥", "맥미욕절", "대한망양"],
        "herb_cats": ["보익"],
        "desc_ko": "순환성 쇼크 전단계 에너지 고갈 및 심혈관 긴장도 급락",
    },
    "ZS43": {
        "id": "ZS43", "book_no": "43", "kind": "nature", "ko": "혈허", "hanja": "血虛",
        "thermal": -0.20, "deficiency": 0.85, "parenteral_fit": -0.75,
        "gene_sig": {"GSK3B": 1.6, "TGFB1": 1.5, "AKT1": -2.2, "BCL2": -2.1, "NOS3": -2.2, "HMOX1": -2.0, "ESR2": -1.8, "FOXP3": -1.9, "IL10": -1.9},
        "ind_keywords": ["혈허", "양혈", "보혈", "면색창백", "심계", "조갑고", "월경량소"],
        "herb_cats": ["보익", "보혈"],
        "desc_ko": "조혈·미세혈관 산소공급 부족, 조직 영양인자(AKT1/BCL2/eNOS) 결핍",
    },
    "ZS44": {
        "id": "ZS44", "book_no": "44", "kind": "nature", "ko": "양허", "hanja": "陽虛",
        "thermal": -0.95, "deficiency": 0.90, "parenteral_fit": -0.55,
        "gene_sig": {"AQP2": 2.0, "UCP2": 1.8, "TGFB1": 1.7, "PRKAA1": -2.5, "PPARG": -2.3, "SIRT1": -2.2, "SIRT3": -2.2, "ADRB2": -2.1, "NOS3": -2.3, "NR1H4": -1.9},
        "ind_keywords": ["양허", "온양", "보신조양", "외한지냉", "사역", "진무", "오경설"],
        "herb_cats": ["보신조양", "온양", "보익"],
        "desc_ko": "미토콘드리아 산화적 인산화·열발생(SIRT3/PPARG) 저하, 신경내분비 대사율 감소 및 말초 저관류",
    },
    "ZS45": {
        "id": "ZS45", "book_no": "45", "kind": "nature", "ko": "망양", "hanja": "亡陽",
        "thermal": -1.00, "deficiency": 1.00, "parenteral_fit": 0.30,
        "gene_sig": {"HIF1A": 2.5, "NOS2": 2.2, "ADRB2": -2.7, "NOS3": -2.6, "PRKAA1": -2.5, "SIRT3": -2.3, "AKT1": -2.2},
        "ind_keywords": ["망양", "회양", "사역탕", "냉한림리", "사지궐역"],
        "herb_cats": ["온양"],
        "desc_ko": "급성 심혈관 허탈·말초 관류 부전 및 아드레날린성 혈역학 위기",
    },
    "ZS46": {
        "id": "ZS46", "book_no": "46", "kind": "nature", "ko": "양부", "hanja": "陽浮",
        "thermal": -0.40, "deficiency": 0.85, "parenteral_fit": -0.60,
        "gene_sig": {"NOS2": 2.0, "IL6": 1.8, "HIF1A": 1.9, "SIRT1": -2.2, "NOS3": -2.1, "HMOX1": -1.9, "FOXP3": -1.8},
        "ind_keywords": ["허양외월", "음성격양", "상열하한", "진가한열", "복맥"],
        "herb_cats": ["자음잠양", "온양"],
        "desc_ko": "심부 대사·자율신경 기반 약화에 동반된 상부 혈관 확장성 홍조 및 자율신경 불균형",
    },
    "ZS47": {
        "id": "ZS47", "book_no": "47", "kind": "nature", "ko": "음허", "hanja": "陰虛",
        "thermal": 0.65, "deficiency": 0.85, "parenteral_fit": -0.68,
        "gene_sig": {"IL6": 2.0, "TNF": 1.9, "STAT3": 1.9, "NLRP3": 1.8, "NOS2": 1.8, "HDAC1": 1.7, "SIRT1": -2.3, "FOXP3": -2.3, "IL10": -2.2, "MUC2": -2.1, "BCL2": -2.0, "ESR2": -1.9, "HMOX1": -1.9},
        "ind_keywords": ["음허", "자음", "양음", "오심번열", "도한", "야열조량", "설홍소태", "구건인조"],
        "herb_cats": ["양음", "자음"],
        "desc_ko": "항염증 제어축(Treg FOXP3/IL-10/SIRT1) 및 조직 수복 기질 고갈로 인한 만성 저등급 염증성 내열",
    },
    "ZS48": {
        "id": "ZS48", "book_no": "48", "kind": "nature", "ko": "진(액)휴", "hanja": "津(液)虧",
        "thermal": 0.50, "deficiency": 0.75, "parenteral_fit": -0.65,
        "gene_sig": {"AQP2": 2.0, "IL1B": 1.7, "MUC2": -2.5, "TJP1": -2.2, "OCLN": -2.1, "CLDN1": -2.0, "IL22": -1.9, "IL10": -1.8},
        "ind_keywords": ["진휴", "생진", "증액", "익위", "구갈", "조시", "설건"],
        "herb_cats": ["생진", "양음"],
        "desc_ko": "점막 세포외 수분·뮤신(MUC2) 고갈 및 상피 밀착연접 수복 지연",
    },
    "ZS49": {
        "id": "ZS49", "book_no": "49", "kind": "nature", "ko": "망음", "hanja": "亡陰",
        "thermal": 0.80, "deficiency": 1.00, "parenteral_fit": -0.30,
        "gene_sig": {"IL6": 2.3, "TNF": 2.2, "HIF1A": 2.1, "MUC2": -2.5, "BCL2": -2.3, "SIRT1": -2.3, "NOS3": -2.2},
        "ind_keywords": ["망음", "진음욕갈", "구역탕", "복맥", "설광여경"],
        "herb_cats": ["자음잠양"],
        "desc_ko": "중증 열성 탈수·전해질 및 세포 보호 기질의 급격한 고갈 상태",
    },
    "ZS50": {
        "id": "ZS50", "book_no": "50", "kind": "nature", "ko": "정휴", "hanja": "精虧",
        "thermal": 0.05, "deficiency": 0.95, "parenteral_fit": -0.85,
        "gene_sig": {"GSK3B": 1.8, "TGFB1": 1.7, "HDAC1": 1.8, "SIRT1": -2.5, "SIRT3": -2.2, "AKT1": -2.3, "BCL2": -2.3, "ESR2": -2.2, "NFE2L2": -2.0},
        "ind_keywords": ["정휴", "신정", "익정", "조기난소부전", "노화", "골위", "뇌수부족"],
        "herb_cats": ["보익", "자보간신"],
        "desc_ko": "줄기/전구세포 재생능·생식내분비(ESR2) 및 신경보호(SIRT1/BCL2/AKT1) 예비력 고갈",
    },
    "ZS51": {
        "id": "ZS51", "book_no": "51", "kind": "nature", "ko": "동풍[내풍]", "hanja": "動風",
        "thermal": 0.55, "deficiency": 0.25, "parenteral_fit": 0.35,
        "gene_sig": {"P2RX7": 2.3, "NLRP3": 2.1, "TRPV1": 1.9, "NOS2": 2.0, "MMP9": 2.0, "NOS3": -2.4, "BCL2": -2.1, "NFE2L2": -2.0},
        "ind_keywords": ["식풍", "정풍", "내풍", "경궐", "계종", "진전", "중풍", "천마", "조구등"],
        "herb_cats": ["식풍", "평간식풍"],
        "desc_ko": "중추·말초 운동신경 과흥분(경련·진전) 및 뇌혈관 연축·신경염증",
    },
    "ZS52": {
        "id": "ZS52", "book_no": "52", "kind": "nature", "ko": "동혈[출혈]", "hanja": "動血",
        "thermal": 0.60, "deficiency": -0.20, "parenteral_fit": -0.40,
        "gene_sig": {"ICAM1": 2.3, "MMP9": 2.4, "TNF": 2.2, "PTGS2": 2.0, "TJP1": -2.0, "OCLN": -1.9, "HMOX1": -2.0},
        "ind_keywords": ["출혈", "토혈", "뉵혈", "혈뇨", "변혈", "붕루", "지혈"],
        "herb_cats": ["지혈", "량혈지혈"],
        "desc_ko": "미세혈관 기저막 손상(MMP9)·내피 파열 및 응고-섬유소용해 불균형 출혈",
    },
    "ZS53": {
        "id": "ZS53", "book_no": "53", "kind": "nature", "ko": "독[열독·탁독·암독]", "hanja": "毒",
        "thermal": 0.70, "deficiency": -0.75, "parenteral_fit": 0.30,
        "gene_sig": {"TNF": 2.9, "IL6": 2.8, "IL1B": 2.7, "NLRP3": 2.7, "STAT3": 2.6, "RELA": 2.5, "CDK9": 2.1, "RIPK1": 2.2, "TLR4": 2.4, "TGFB1": 2.1, "NFE2L2": -2.2, "HMOX1": -2.1, "FOXP3": -1.9},
        "ind_keywords": ["해독", "온독", "열독", "탁독", "암독", "시독", "역독", "소암", "장상피화생"],
        "herb_cats": ["청열해독", "항암", "방향화탁"],
        "desc_ko": "고강도 병원성 내독소·요독/대사탁독·종양성 염증 미세환경(STAT3/NF-κB/NLRP3) 축적",
    },
}


# ==============================================================================
# 2. Four-Examination & Interrogation Scale (《證素辨證學》 Ch.2 Signed Dual-Weight Table)
#    Each symptom maps to {zhengsu_id: signed_complex_weight} where standard threshold = 100
#    (Grade I: 70..100, Grade II: 101..150, Grade III: >150; negative weights = 否定症 exclusion!)
# ==============================================================================
CLINICAL_SYMPTOM_SCALE: List[Dict[str, Any]] = [
    # --- Domain 1: 한열 · 발병 · 한출 (Chills, Fever, Sweating, Onset) ---
    {"code": "S001", "domain": "한열·한출·외감", "label_ko": "오한 중·발열 경·무한 (惡寒重發熱輕·無汗)", "keywords": ["오한무한", "오한이 심하고", "땀이 안 나", "풍한표실"], "weights": {"ZS16": 38, "ZS21": 24, "ZS22": 36, "ZS24": -16}},
    {"code": "S002", "domain": "한열·한출·외감", "label_ko": "발열 중·미오풍한·구미갈 (發熱重微惡風寒)", "keywords": ["발열미오한", "열이 나고 목이", "풍온초기", "미오풍"], "weights": {"ZS16": 36, "ZS03": 22, "ZS21": 26, "ZS24": 32, "ZS22": -18}},
    {"code": "S003", "domain": "한열·한출·외감", "label_ko": "장열(고열)·오열·대한출 (壯熱惡熱·大汗出)", "keywords": ["고열", "장열", "땀이 비오듯", "대한출", "열이 심하"], "weights": {"ZS07": 30, "ZS03": 22, "ZS24": 46, "ZS48": 24, "ZS22": -25}},
    {"code": "S004", "domain": "한열·한출·외감", "label_ko": "신열불양·오후열심·한출불해 (身熱不揚·午後熱甚)", "keywords": ["신열불양", "오후발열", "은은한 열", "땀나도 열이"], "weights": {"ZS04": 26, "ZS07": 22, "ZS28": 42, "ZS24": 26}},
    {"code": "S005", "domain": "한열·한출·외감", "label_ko": "야열조량·열퇴무한 (夜熱早涼·熱退無汗)", "keywords": ["야열조량", "밤에 열나고 아침에", "복음분"], "weights": {"ZS05": 24, "ZS06": 26, "ZS47": 40, "ZS25": 24}},
    {"code": "S006", "domain": "한열·한출·외감", "label_ko": "신열야심·심번시유섬어 (身熱夜甚·入營)", "keywords": ["신열야심", "밤마다 고열", "영분열"], "weights": {"ZS02": 28, "ZS01": 26, "ZS25": 44, "ZS24": 30, "ZS47": 20}},
    {"code": "S007", "domain": "한열·한출·외감", "label_ko": "한열왕래·발작유시/여학 (寒熱往來·如瘧)", "keywords": ["한열왕래", "오한과 발열이 교대", "학질처럼"], "weights": {"ZS17": 46, "ZS08": 28, "ZS05": 20, "ZS28": 18, "ZS24": 22}},
    {"code": "S008", "domain": "한열·한출·외감", "label_ko": "오심번열·골증조열·도한 (五心煩熱·盜汗)", "keywords": ["오심번열", "손발바닥 열", "도한", "식은땀", "골증"], "weights": {"ZS06": 30, "ZS05": 22, "ZS02": 18, "ZS47": 46, "ZS24": 18, "ZS44": -22}},
    {"code": "S009", "domain": "한열·한출·외감", "label_ko": "평소 외한지냉·사지궐냉 (畏寒肢冷·四肢厥冷)", "keywords": ["수족냉증", "손발이 차", "외한지냉", "사지궐냉", "추위를 많이"], "weights": {"ZS06": 30, "ZS04": 22, "ZS44": 44, "ZS22": 32, "ZS23": 24, "ZS24": -24}},
    {"code": "S010", "domain": "한열·한출·외감", "label_ko": "동칙자한·이감풍사 (自汗惡風·易感)", "keywords": ["자한", "조금만 움직여도 땀", "감기에 잘 걸리"], "weights": {"ZS16": 28, "ZS03": 28, "ZS39": 38, "ZS41": 36}},

    # --- Domain 2: 두신 · 흉협 · 근골 · 경락 통증 (Pain, Musculoskeletal, Neurovascular) ---
    {"code": "S011", "domain": "두신·흉협·근골통증", "label_ko": "두통여벽·안적면홍 (頭痛如劈·火毒上攻)", "keywords": ["두통여벽", "머리가 깨질 듯", "극심한 두통"], "weights": {"ZS01": 32, "ZS07": 24, "ZS24": 38, "ZS53": 36}},
    {"code": "S012", "domain": "두신·흉협·근골통증", "label_ko": "현훈두창·이명면홍 (眩暈頭脹·肝陽風動)", "keywords": ["어지럼", "현훈", "머리가 팽창", "고혈압", "귀울림"], "weights": {"ZS05": 38, "ZS01": 30, "ZS38": 42, "ZS51": 30, "ZS47": 20}},
    {"code": "S013", "domain": "두신·흉협·근골통증", "label_ko": "항배강급·경견통 (項背強急·목덜미 뻣뻣함)", "keywords": ["항배강", "목덜미", "승모근", "뒷목이 뻣뻣"], "weights": {"ZS16": 32, "ZS19": 34, "ZS20": 28, "ZS22": 22, "ZS34": 16}},
    {"code": "S014", "domain": "두신·흉협·근골통증", "label_ko": "흉민흉통·자통고정·야간심 (胸悶刺痛·固定不移)", "keywords": ["흉통", "가슴이 찌르듯", "협심", "고정통", "자통"], "weights": {"ZS02": 36, "ZS14": 34, "ZS34": 46, "ZS32": 24}},
    {"code": "S015", "domain": "두신·흉협·근골통증", "label_ko": "협늑창통·유주성 통증 (脅肋脹痛)", "keywords": ["옆구리 결림", "협통", "협늑창통"], "weights": {"ZS05": 40, "ZS08": 24, "ZS32": 42}},
    {"code": "S016", "domain": "두신·흉협·근골통증", "label_ko": "요슬산연·하지무력 (腰膝痠軟)", "keywords": ["요슬산연", "허리와 무릎이 시큰", "허리 약함"], "weights": {"ZS06": 44, "ZS20": 30, "ZS50": 32, "ZS47": 22, "ZS44": 22}},
    {"code": "S017", "domain": "두신·흉협·근골통증", "label_ko": "관절냉통·득온칙감·굴신불리 (關節冷痛·寒濕痹)", "keywords": ["관절냉통", "시리고 아픈 관절", "무릎 시림", "풍한습비"], "weights": {"ZS20": 46, "ZS19": 34, "ZS22": 38, "ZS28": 32, "ZS34": 20, "ZS24": -16}},
    {"code": "S018", "domain": "두신·흉협·근골통증", "label_ko": "관절홍종열통·통풍/완비 변형 (關節紅腫熱痛·頑痹)", "keywords": ["관절홍종", "관절이 붓고 열", "통풍", "류마티스", "강직"], "weights": {"ZS20": 46, "ZS19": 32, "ZS28": 30, "ZS24": 34, "ZS34": 30, "ZS53": 28}},
    {"code": "S019", "domain": "두신·흉협·근골통증", "label_ko": "사지마목·반신불수·신경통 (四肢麻木·半身不遂)", "keywords": ["저림", "마목", "감각저하", "반신불수", "말초신경", "혈비"], "weights": {"ZS19": 46, "ZS01": 28, "ZS20": 24, "ZS34": 40, "ZS39": 26, "ZS29": 22}},
    {"code": "S020", "domain": "두신·흉협·근골통증", "label_ko": "두중신곤·사지무겁고 나른함 (頭重如裹·身重困倦)", "keywords": ["몸이 천근만근", "머리가 무겁", "신중곤권", "습곤"], "weights": {"ZS04": 28, "ZS18": 22, "ZS28": 46, "ZS27": -20}},

    # --- Domain 3: 음식 · 구갈 · 인후 · 비위소화 (Thirst, Throat, GI Digestion) ---
    {"code": "S021", "domain": "구갈·인후·비위소화", "label_ko": "구갈희냉음·인음다음 (口渴喜冷飲)", "keywords": ["찬물을 많이", "갈증이 심해", "구갈희냉"], "weights": {"ZS07": 34, "ZS03": 20, "ZS24": 42, "ZS48": 30, "ZS22": -22}},
    {"code": "S022", "domain": "구갈·인후·비위소화", "label_ko": "구갈불욕음·함수욕토 (口渴不欲飲)", "keywords": ["입은 마른데 물은 안 먹", "구갈불욕음"], "weights": {"ZS04": 26, "ZS11": 24, "ZS28": 36, "ZS31": 30, "ZS34": 24}},
    {"code": "S023", "domain": "구갈·인후·비위소화", "label_ko": "구건인조·야간심 (口乾咽燥)", "keywords": ["입안이 바짝", "목이 건조", "구건인조"], "weights": {"ZS07": 26, "ZS03": 26, "ZS06": 20, "ZS47": 38, "ZS48": 38, "ZS27": 30}},
    {"code": "S024", "domain": "구갈·인후·비위소화", "label_ko": "인후종통·편도발적화농 (咽喉腫痛)", "keywords": ["목이 부어", "인후통", "인통", "편도염"], "weights": {"ZS03": 32, "ZS16": 24, "ZS24": 36, "ZS53": 34}},
    {"code": "S025", "domain": "구갈·인후·비위소화", "label_ko": "구고구점·입안이 쓰고 끈적함 (口苦口黏)", "keywords": ["입이 쓰", "구고", "입안이 텁텁"], "weights": {"ZS08": 34, "ZS05": 26, "ZS07": 22, "ZS24": 28, "ZS28": 30}},
    {"code": "S026", "domain": "구갈·인후·비위소화", "label_ko": "식소납매·식후복창 (食少納呆·食後腹脹)", "keywords": ["식욕부진", "입맛이 없", "소화가 안 되", "더부룩"], "weights": {"ZS04": 44, "ZS07": 32, "ZS39": 34, "ZS28": 24, "ZS32": 20}},
    {"code": "S027", "domain": "구갈·인후·비위소화", "label_ko": "위완작통·탄산조잡·장상피화생 (胃脘灼痛·嘈雜)", "keywords": ["속쓰림", "위염", "장상피화생", "위완작통", "역류성"], "weights": {"ZS07": 46, "ZS05": 20, "ZS24": 28, "ZS53": 32, "ZS34": 24, "ZS47": 22}},
    {"code": "S028", "domain": "구갈·인후·비위소화", "label_ko": "오심구토·식입즉토 (噁心嘔吐)", "keywords": ["구토", "메스꺼움", "오심", "헛구역질"], "weights": {"ZS07": 44, "ZS08": 20, "ZS29": 28, "ZS30": 24, "ZS32": 22}},
    {"code": "S029", "domain": "구갈·인후·비위소화", "label_ko": "애부탄산·과식체기 (噯腐吞酸·食積)", "keywords": ["체기", "과식", "트림 냄새", "식적"], "weights": {"ZS07": 40, "ZS04": 26, "ZS37": 48, "ZS32": 24}},

    # --- Domain 4: 대소변 · 수액 · 신장대사 (Bowel, Urinary, Fluid-Renal) ---
    {"code": "S030", "domain": "대소변·수액대사", "label_ko": "대변조결변비·복만경통 (大便燥結·痞滿實痛)", "keywords": ["심한 변비", "대변불통", "조시", "배가 단단"], "weights": {"ZS10": 44, "ZS07": 36, "ZS24": 34, "ZS27": 32, "ZS32": 26, "ZS44": -18}},
    {"code": "S031", "domain": "대소변·수액대사", "label_ko": "음허장조변비·양시여구 (津虧腸燥便秘)", "keywords": ["토끼똥", "마른 변비", "진액부족 변비"], "weights": {"ZS10": 42, "ZS07": 26, "ZS48": 42, "ZS47": 34, "ZS27": 34}},
    {"code": "S032", "domain": "대소변·수액대사", "label_ko": "만성 당설·수곡불화·새벽설사 (便溏泄瀉·五更泄)", "keywords": ["무른 변", "만성 설사", "찬 것 먹으면 설사", "오경설"], "weights": {"ZS04": 42, "ZS10": 32, "ZS06": 24, "ZS39": 32, "ZS44": 34, "ZS28": 32, "ZS27": -22}},
    {"code": "S033", "domain": "대소변·수액대사", "label_ko": "점액농혈변·리급후중·항문작열 (膿血便·裏急後重)", "keywords": ["혈변", "점액변", "리급후중", "대장염", "이질"], "weights": {"ZS10": 48, "ZS28": 36, "ZS24": 36, "ZS53": 34, "ZS34": 24, "ZS35": 26}},
    {"code": "S034", "domain": "대소변·수액대사", "label_ko": "소변불리·안면/하지부종 (小便不利·水腫)", "keywords": ["부종", "몸이 붓", "소변이 잘 안 나", "수종"], "weights": {"ZS11": 38, "ZS06": 38, "ZS04": 26, "ZS31": 48, "ZS44": 24}},
    {"code": "S035", "domain": "대소변·수액대사", "label_ko": "소변단적·배뇨작열통 (小便短赤澀痛)", "keywords": ["소변이 붉", "방광염", "배뇨통", "소변단적"], "weights": {"ZS11": 46, "ZS09": 28, "ZS28": 32, "ZS24": 36}},
    {"code": "S036", "domain": "대소변·수액대사", "label_ko": "단백뇨·혈뇨·크레아티닌 상승 (蛋白尿·腎絡瘀濁)", "keywords": ["단백뇨", "만성신부전", "사구체", "당뇨신병", "크레아티닌"], "weights": {"ZS06": 48, "ZS39": 28, "ZS47": 24, "ZS34": 38, "ZS28": 26, "ZS53": 30}},

    # --- Domain 5: 호흡 · 해수 · 천촉 · 담음 (Respiratory, Cough, Asthma) ---
    {"code": "S037", "domain": "호흡·해수·담음", "label_ko": "건해무담·또는 소량 점조담 (乾咳無痰·嗆咳)", "keywords": ["마른기침", "건해", "가래 없는 기침"], "weights": {"ZS03": 46, "ZS27": 40, "ZS47": 34, "ZS48": 26}},
    {"code": "S038", "domain": "호흡·해수·담음", "label_ko": "해수황조담·흉격열민 (咳嗽黃稠痰)", "keywords": ["누런 가래", "황담", "폐열기침"], "weights": {"ZS03": 46, "ZS14": 24, "ZS29": 38, "ZS24": 38}},
    {"code": "S039", "domain": "호흡·해수·담음", "label_ko": "해수다량희백담·한음천해 (咳嗽稀白痰)", "keywords": ["맑은 가래", "흰 가래", "찬 바람 맞으면 기침"], "weights": {"ZS03": 44, "ZS04": 24, "ZS30": 42, "ZS29": 30, "ZS22": 32}},
    {"code": "S040", "domain": "호흡·해수·담음", "label_ko": "호흡천촉·동칙천심·호다흡소 (喘促氣短·動則加甚)", "keywords": ["숨이 차", "호흡곤란", "천식", "조금만 걸어도 숨"], "weights": {"ZS03": 44, "ZS06": 32, "ZS14": 26, "ZS39": 36, "ZS40": 24}},
    {"code": "S041", "domain": "호흡·해수·담음", "label_ko": "인중매핵기·토지불출연지불하 (梅核氣)", "keywords": ["매핵기", "목에 이물감", "삼켜도 안 넘어"], "weights": {"ZS05": 32, "ZS14": 28, "ZS32": 40, "ZS29": 34}},

    # --- Domain 6: 정신 · 수면 · 신경근육 (Spirit, Sleep, Cognitive, Neuromuscular) ---
    {"code": "S042", "domain": "정신·수면·신경", "label_ko": "심계정충·가슴두근거림·불안 (心悸怔忡)", "keywords": ["두근거림", "심계", "정충", "부정맥"], "weights": {"ZS02": 46, "ZS01": 28, "ZS39": 26, "ZS43": 28, "ZS30": 18}},
    {"code": "S043", "domain": "정신·수면·신경", "label_ko": "허번불면·다몽이성 (虛煩不眠·多夢)", "keywords": ["불면", "잠을 못 자", "꿈이 많", "자주 깸"], "weights": {"ZS01": 44, "ZS02": 34, "ZS05": 20, "ZS47": 34, "ZS43": 24, "ZS24": 20}},
    {"code": "S044", "domain": "정신·수면·신경", "label_ko": "고열신혼·섬어·경궐 (神昏譫語·痙厥)", "keywords": ["의식혼미", "헛소리", "섬어", "경련발작", "신혼"], "weights": {"ZS01": 48, "ZS02": 34, "ZS33": 46, "ZS25": 38, "ZS51": 38, "ZS53": 32}},
    {"code": "S045", "domain": "정신·수면·신경", "label_ko": "정서억울·선태식·흉협답답 (情緒抑鬱·善太息)", "keywords": ["우울", "스트레스", "한숨", "가슴이 답답"], "weights": {"ZS05": 44, "ZS01": 24, "ZS32": 46}},
    {"code": "S046", "domain": "정신·수면·신경", "label_ko": "안검하수·사지근무력·연하피로 (眼瞼下垂·肌無力)", "keywords": ["안검하수", "근무력증", "눈꺼풀이 처지", "근육위축"], "weights": {"ZS04": 44, "ZS06": 30, "ZS20": 36, "ZS39": 40, "ZS40": 44}},
    {"code": "S047", "domain": "정신·수면·신경", "label_ko": "기억감퇴·뇌부종후유·인지저하 (記憶減退·腦髓瘀水)", "keywords": ["기억력 저하", "인지장애", "뇌경색 후유", "뇌부종"], "weights": {"ZS01": 48, "ZS06": 30, "ZS50": 34, "ZS34": 34, "ZS31": 28}},
    {"code": "S048", "domain": "정신·수면·신경", "label_ko": "수족계종·근육경련·진전 (手足瘛瘲·顫抖)", "keywords": ["손떨림", "진전", "근육경련", "허풍내동"], "weights": {"ZS05": 42, "ZS01": 28, "ZS20": 28, "ZS51": 48, "ZS47": 30, "ZS49": 22}},

    # --- Domain 7: 피부 · 출혈 · 알레르기 · 종괴 (Dermatology, Bleeding, Allergy, Oncology) ---
    {"code": "S049", "domain": "피부·출혈·종괴", "label_ko": "피부발반·자흑반진 (發斑發疹紫黑)", "keywords": ["반진", "자반", "피부발진", "홍반"], "weights": {"ZS18": 38, "ZS07": 24, "ZS25": 46, "ZS53": 36, "ZS52": 26}},
    {"code": "S050", "domain": "피부·출혈·종괴", "label_ko": "알레르기 두드러기·아토피 소양 (風疹塊·皮膚瘙癢)", "keywords": ["두드러기", "가려움", "아토피", "알레르기 피부"], "weights": {"ZS18": 44, "ZS03": 22, "ZS21": 40, "ZS25": 28, "ZS28": 20}},
    {"code": "S051", "domain": "피부·출혈·종괴", "label_ko": "발작성 재채기·수양성 비루·비소양 (噴嚏清涕·過敏鼻炎)", "keywords": ["알레르기 비염", "재채기", "맑은 콧물", "화분증"], "weights": {"ZS03": 44, "ZS16": 32, "ZS21": 40, "ZS39": 26, "ZS41": 24}},
    {"code": "S052", "domain": "피부·출혈·종괴", "label_ko": "토혈·뉵혈·혈뇨·피하출혈 (吐衄便血·動血)", "keywords": ["코피", "출혈", "토혈", "하혈"], "weights": {"ZS52": 48, "ZS25": 36, "ZS34": 22}},
    {"code": "S053", "domain": "피부·출혈·종괴", "label_ko": "종양·징가결절·방사선/항암 후 허손 (癥瘕積聚·癌毒)", "keywords": ["종양", "암", "항암", "방사선", "결절", "종괴"], "weights": {"ZS53": 46, "ZS34": 36, "ZS29": 32, "ZS39": 32, "ZS47": 28}},

    # --- Domain 8: 부인 · 생식내분비 (Gynecology & Reproductive Endocrinology) ---
    {"code": "S054", "domain": "부인·생식내분비", "label_ko": "통경·월경혈괴자암·소복자통 (痛經血塊)", "keywords": ["생리통", "통경", "생리혈 덩어리", "자궁내막"], "weights": {"ZS12": 46, "ZS15": 30, "ZS34": 44, "ZS23": 28, "ZS32": 24}},
    {"code": "S055", "domain": "부인·생식내분비", "label_ko": "월경희발/무월경·배란장애·난소예비력저하 (經遲閉經·不孕)", "keywords": ["배란장애", "난임", "조기난소부전", "생리불순", "무월경"], "weights": {"ZS12": 46, "ZS06": 42, "ZS50": 40, "ZS43": 28, "ZS44": 22}},
    {"code": "S056", "domain": "부인·생식내분비", "label_ko": "경전유방창통·심번이노·안면홍조 (經前乳脹·更年烘熱)", "keywords": ["생리전 증후군", "유방창통", "갱년기 홍조"], "weights": {"ZS12": 36, "ZS05": 36, "ZS02": 24, "ZS32": 34, "ZS47": 32, "ZS24": 22}},

    # --- Domain 9: 설진 · 맥진 (Tongue & Pulse Diagnostics — High Specificity Weights) ---
    {"code": "S057", "domain": "설진·맥진", "label_ko": "설담백·반대치흔·태백활 (舌淡胖齒痕·苔白滑)", "keywords": ["치흔설", "설담반", "태백활"], "weights": {"ZS04": 30, "ZS06": 24, "ZS39": 34, "ZS44": 38, "ZS28": 32, "ZS31": 26, "ZS24": -24}},
    {"code": "S058", "domain": "설진·맥진", "label_ko": "설홍·태황조 또는 황후니 (舌紅苔黃燥/黃膩)", "keywords": ["설홍태황", "태황니", "태황조"], "weights": {"ZS07": 26, "ZS05": 18, "ZS24": 42, "ZS28": 28, "ZS22": -24}},
    {"code": "S059", "domain": "설진·맥진", "label_ko": "설심강·소태 또는 경면광설 (舌絳少苔·鏡面舌)", "keywords": ["설강", "경면설", "설홍소태", "혀가 붉고 태가 없"], "weights": {"ZS02": 24, "ZS06": 28, "ZS07": 26, "ZS25": 38, "ZS47": 44, "ZS48": 36, "ZS49": 26, "ZS22": -25}},
    {"code": "S060", "domain": "설진·맥진", "label_ko": "설질자암·어반어점·설하정맥노장 (舌紫暗瘀斑)", "keywords": ["설자암", "어반", "설하정맥"], "weights": {"ZS34": 50, "ZS19": 20}},
    {"code": "S061", "domain": "설진·맥진", "label_ko": "설태백후니여적분 (苔白厚膩如積粉 · 막원징표)", "keywords": ["적분태", "설태가 하얗고 두꺼"], "weights": {"ZS17": 42, "ZS04": 24, "ZS28": 42, "ZS53": 26}},
    {"code": "S062", "domain": "설진·맥진", "label_ko": "맥부긴 또는 맥침지무력 (脈浮緊/沉遲)", "keywords": ["맥부긴", "맥침지"], "weights": {"ZS22": 36, "ZS44": 26, "ZS24": -20}},
    {"code": "S063", "domain": "설진·맥진", "label_ko": "맥홍대삭유력 또는 활삭 (脈洪大數/滑數)", "keywords": ["맥홍대", "맥활삭", "맥삭유력"], "weights": {"ZS24": 40, "ZS29": 24, "ZS28": 20, "ZS44": -22}},
    {"code": "S064", "domain": "설진·맥진", "label_ko": "맥세삭무력·또는 허대규산 (脈細數無力/虛大)", "keywords": ["맥세삭", "맥허대"], "weights": {"ZS47": 38, "ZS39": 28, "ZS48": 26}},
    {"code": "S065", "domain": "설진·맥진", "label_ko": "맥현·또는 맥삽결대 (脈弦/澀結代)", "keywords": ["맥현", "맥삽", "맥결대"], "weights": {"ZS05": 28, "ZS32": 28, "ZS34": 34}},

    # --- Domain 10: 《약징》 복진 · 체표 고유 징후 (Yoshimasu Todo Yakjing Somatic/Abdominal Signs) ---
    {"code": "S066", "domain": "약징 복진·체표징후", "label_ko": "[약징·작약징] 복직근 결실구련·복만시통 (腹直肌拘攣急痛)", "keywords": ["복직근구련", "배가 당기고 아픔", "작약징"], "weights": {"ZS04": 26, "ZS20": 24, "ZS32": 24, "ZS43": 22}, "yakjing_herbs": ["H16", "H13"]},
    {"code": "S067", "domain": "약징 복진·체표징후", "label_ko": "[약징·반하/황련징] 심하비경·오심심번 (心下痞硬)", "keywords": ["심하비경", "명치 밑이 그득", "황련징"], "weights": {"ZS07": 40, "ZS14": 22, "ZS24": 24, "ZS29": 26, "ZS28": 22}, "yakjing_herbs": ["H02", "H32", "H01"]},
    {"code": "S068", "domain": "약징 복진·체표징후", "label_ko": "[약징·시호징] 흉협고만·늑궁하 저항압통 (胸脅苦滿)", "keywords": ["흉협고만", "갈비뼈 아래 답답", "시호징"], "weights": {"ZS17": 42, "ZS05": 36, "ZS08": 32, "ZS32": 30}, "yakjing_herbs": ["H23", "H01"]},
    {"code": "S069", "domain": "약징 복진·체표징후", "label_ko": "[약징·계지/복령징] 제하계·기상충심·분돈 (臍下悸·氣上衝胸)", "keywords": ["기상충", "분돈", "배꼽 아래 두근", "계지징"], "weights": {"ZS02": 30, "ZS15": 28, "ZS30": 32, "ZS22": 24}, "yakjing_herbs": ["H25", "H33"]},
    {"code": "S070", "domain": "약징 복진·체표징후", "label_ko": "[약징·도인/대황징] 좌측 소복급결·소복경만 압통 (少腹急結/硬滿)", "keywords": ["소복급결", "소복경만", "아랫배 어혈압통"], "weights": {"ZS15": 40, "ZS12": 28, "ZS10": 26, "ZS34": 46}, "yakjing_herbs": ["H57", "H31", "H09"]},
    {"code": "S071", "domain": "약징 복진·체표징후", "label_ko": "[약징·출/령징] 심하진수음·위내출렁거림 (心下振水音)", "keywords": ["심하진수음", "위에서 물소리", "위내정수"], "weights": {"ZS07": 34, "ZS04": 32, "ZS30": 46, "ZS31": 30}, "yakjing_herbs": ["H33", "H12", "H37"]},
]

SYMPTOM_BY_CODE: Dict[str, Dict[str, Any]] = {s["code"]: s for s in CLINICAL_SYMPTOM_SCALE}


# ==============================================================================
# 3. Constitutional Priors (사상체질 4종 + 왕기 구종체질 9종)
# ==============================================================================
CONSTITUTION_CATALOG: Dict[str, Dict[str, Any]] = {
    "neutral": {
        "id": "neutral", "system": "common", "label_ko": "체질 미지정 / 평화질 (中立·平和質)",
        "prior_zhengsu": {}, "favored_herbs": [], "caution_herbs": [], "tradition_boost": {},
    },
    "sasang_taeyang": {
        "id": "sasang_taeyang", "system": "sasang", "label_ko": "[사상체질] 태양인 (太陽人 · 폐대간소)",
        "prior_zhengsu": {"ZS05": 18, "ZS14": 14, "ZS27": 16, "ZS47": 18},
        "favored_herbs": ["H94", "H95"],
        "caution_herbs": ["H47", "H26", "H30", "H138"],
        "tradition_boost": {"동의수세보원·태양인": 0.16},
    },
    "sasang_soyang": {
        "id": "sasang_soyang", "system": "sasang", "label_ko": "[사상체질] 소양인 (少陽人 · 비대신소 · 흉격열/신음허 경향)",
        "prior_zhengsu": {"ZS07": 16, "ZS06": 18, "ZS24": 18, "ZS47": 20, "ZS28": 12},
        "favored_herbs": ["H106", "H19", "H33", "H37", "H46", "H08", "H27", "H28", "H102", "H103", "H54"],
        "caution_herbs": ["H47", "H138", "H30", "H11", "H14"],
        "tradition_boost": {"동의수세보원·소양인": 0.15},
    },
    "sasang_taeeum": {
        "id": "sasang_taeeum", "system": "sasang", "label_ko": "[사상체질] 태음인 (太陰人 · 간대폐소 · 간열담습/호산부족 경향)",
        "prior_zhengsu": {"ZS05": 18, "ZS03": 16, "ZS28": 16, "ZS29": 18, "ZS24": 14},
        "favored_herbs": ["H24", "H01", "H115", "H117", "H62", "H20", "H51", "H18", "H119", "H42"],
        "caution_herbs": ["H47", "H74", "H75"],
        "tradition_boost": {"동의수세보원·태음인": 0.15},
    },
    "sasang_soeum": {
        "id": "sasang_soeum", "system": "sasang", "label_ko": "[사상체질] 소음인 (少陰人 · 신대비소 · 비위허한/양허기함 경향)",
        "prior_zhengsu": {"ZS04": 20, "ZS07": 18, "ZS22": 20, "ZS39": 18, "ZS44": 20},
        "favored_herbs": ["H11", "H14", "H12", "H25", "H30", "H44", "H36", "H15", "H40", "H110", "H111", "H47"],
        "caution_herbs": ["H46", "H49", "H31", "H08", "H03", "H54"],
        "tradition_boost": {"동의수세보원·소음인": 0.15},
    },
    "wangqi_qixu": {
        "id": "wangqi_qixu", "system": "wangqi", "label_ko": "[왕기 구종체질] 기허질 (氣虛質)",
        "prior_zhengsu": {"ZS03": 16, "ZS04": 18, "ZS39": 28, "ZS41": 16},
        "favored_herbs": ["H14", "H208", "H11", "H12", "H18", "H209"],
        "caution_herbs": ["H31", "H49", "H74", "H174"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_yangxu": {
        "id": "wangqi_yangxu", "system": "wangqi", "label_ko": "[왕기 구종체질] 양허질 (陽虛質)",
        "prior_zhengsu": {"ZS06": 20, "ZS04": 16, "ZS44": 30, "ZS22": 20},
        "favored_herbs": ["H47", "H25", "H30", "H172", "H212", "H195"],
        "caution_herbs": ["H46", "H49", "H03", "H08", "H159"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_yinxu": {
        "id": "wangqi_yinxu", "system": "wangqi", "label_ko": "[왕기 구종체질] 음허질 (陰虛質)",
        "prior_zhengsu": {"ZS06": 18, "ZS05": 16, "ZS47": 30, "ZS48": 18, "ZS27": 16},
        "favored_herbs": ["H106", "H20", "H161", "H213", "H214", "H155", "H156"],
        "caution_herbs": ["H47", "H26", "H30", "H34", "H180"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_tanshi": {
        "id": "wangqi_tanshi", "system": "wangqi", "label_ko": "[왕기 구종체질] 담습질 (痰濕質)",
        "prior_zhengsu": {"ZS04": 18, "ZS29": 28, "ZS28": 26},
        "favored_herbs": ["H32", "H33", "H34", "H36", "H37", "H182", "H115"],
        "caution_herbs": ["H17", "H53", "H88"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_shire": {
        "id": "wangqi_shire", "system": "wangqi", "label_ko": "[왕기 구종체질] 습열질 (濕熱質)",
        "prior_zhengsu": {"ZS04": 14, "ZS05": 14, "ZS28": 28, "ZS24": 24},
        "favored_herbs": ["H01", "H02", "H55", "H54", "H115", "H205", "H211"],
        "caution_herbs": ["H47", "H125", "H30", "H17"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_xueyu": {
        "id": "wangqi_xueyu", "system": "wangqi", "label_ko": "[왕기 구종체질] 혈어질 (血瘀質)",
        "prior_zhengsu": {"ZS19": 16, "ZS02": 14, "ZS34": 32},
        "favored_herbs": ["H39", "H170", "H57", "H149", "H171", "H40", "H167"],
        "caution_herbs": ["H71", "H197"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_qiyu": {
        "id": "wangqi_qiyu", "system": "wangqi", "label_ko": "[왕기 구종체질] 기울질 (氣鬱質)",
        "prior_zhengsu": {"ZS05": 22, "ZS01": 14, "ZS32": 30},
        "favored_herbs": ["H23", "H110", "H160", "H16", "H177", "H178"],
        "caution_herbs": [],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.08},
    },
    "wangqi_tebing": {
        "id": "wangqi_tebing", "system": "wangqi", "label_ko": "[왕기 구종체질] 특품질 / 알레르기 체질 (特稟質)",
        "prior_zhengsu": {"ZS03": 18, "ZS18": 18, "ZS21": 28, "ZS41": 18},
        "favored_herbs": ["H58", "H164", "H207", "H28", "H14", "H218"],
        "caution_herbs": ["H84", "H85"],
        "tradition_boost": {"국의대사10인·왕기(구종체질)·하계성(조주)": 0.12},
    },
}


# ==============================================================================
# 4. Curated Clinical Case Presets (One-Click End-to-End Verification Scenarios)
# ==============================================================================
CLINICAL_PRESET_CASES: List[Dict[str, Any]] = [
    {
        "preset_id": "case_wenbing_damp_heat",
        "title_ko": "케이스 1 · 습온/습열 시독 증후군 (신열불양·두중흉민·구고태황니)",
        "constitution": "wangqi_shire",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S004", "severity": 1.5},
            {"code": "S020", "severity": 1.5},
            {"code": "S022", "severity": 1.0},
            {"code": "S025", "severity": 1.0},
            {"code": "S035", "severity": 1.0},
            {"code": "S058", "severity": 1.5},
        ],
        "free_text": "오후에 은은한 발열이 심해지고 머리와 몸이 무거우며 가슴이 답답하고 설태가 황니함",
    },
    {
        "preset_id": "case_gastric_im_zhuodu",
        "title_ko": "케이스 2 · 만성위축성위염 동반 장상피화생 (위완작통·구고구점·설암홍태황니)",
        "constitution": "neutral",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S027", "severity": 1.5},
            {"code": "S025", "severity": 1.0},
            {"code": "S026", "severity": 1.0},
            {"code": "S067", "severity": 1.5},
            {"code": "S058", "severity": 1.0},
            {"code": "S060", "severity": 1.0},
        ],
        "free_text": "만성위염 장상피화생 진단, 명치 심하비경 및 속쓰림 작통, 입이 쓰고 설자암",
    },
    {
        "preset_id": "case_arthralgia_pharmacopuncture",
        "title_ko": "케이스 3 · 한습어혈 경견·무릎 관절비통 (약침 Tier-A 적합 검증)",
        "constitution": "sasang_soeum",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S017", "severity": 1.5},
            {"code": "S013", "severity": 1.5},
            {"code": "S019", "severity": 1.0},
            {"code": "S060", "severity": 1.0},
            {"code": "S062", "severity": 1.0},
        ],
        "free_text": "목덜미 항배강과 무릎 관절이 시리고 찌르듯 아프며 팔다리가 저림",
    },
    {
        "preset_id": "case_ckd_shenxu_xueyu",
        "title_ko": "케이스 4 · 당뇨병성 만성신장병 신허혈어·부종단백뇨 (경구 국의대사 검증)",
        "constitution": "wangqi_xueyu",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S036", "severity": 1.5},
            {"code": "S034", "severity": 1.5},
            {"code": "S016", "severity": 1.0},
            {"code": "S060", "severity": 1.5},
            {"code": "S010", "severity": 1.0},
        ],
        "free_text": "당뇨신병 단백뇨 및 하지부종, 허리 시큰거림, 설자암 어반",
    },
    {
        "preset_id": "case_spleen_qi_sinking",
        "title_ko": "케이스 5 · 비위기허하함 만성설사·안검하수 (약침 Tier-C 부적합 · 경구필수 검증)",
        "constitution": "sasang_soeum",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S026", "severity": 1.5},
            {"code": "S032", "severity": 1.5},
            {"code": "S046", "severity": 1.5},
            {"code": "S010", "severity": 1.0},
            {"code": "S057", "severity": 1.5},
        ],
        "free_text": "식욕부진 만성 설사, 눈꺼풀이 처지는 근무력감, 치흔설",
    },
]


# ==============================================================================
# 5. Cached Vectorized Quad-Axis Knowledgebase Index (750 Formulas + 220 Herbs)
# ==============================================================================
_ENGINE_MEM_CACHE: Dict[str, Any] = {}


def _herb_thermal_valence(category: str, ko_name: str) -> float:
    """Estimates intrinsic herb thermal valence in [-1.0 (cold), +1.0 (hot)] from pharmacopoeial class."""
    txt = f"{category} {ko_name}"
    if any(k in txt for k in ("부자", "오두", "건강", "육계", "고량강", "정향", "초과", "오수유", "촉초", "보신장양", "보신조양", "온중", "산한")):
        return 0.85
    if any(k in txt for k in ("계지", "마황", "생강", "곽향", "향유", "소엽", "강활", "독활", "방풍", "백지", "세신", "애엽", "당귀", "천궁", "황기", "인삼")):
        return 0.42
    if any(k in txt for k in ("석고", "황련", "황금", "황백", "치자", "대황", "망초", "수우각", "우황", "판람근", "청열", "량혈", "한수석", "용담")):
        return -0.88
    if any(k in txt for k in ("생지황", "현삼", "맥문동", "천문동", "지모", "목단피", "적작약", "금은화", "연교", "청호", "박하", "상엽", "국화", "우방자", "활석", "인진", "백화사설초", "반지련", "양음", "자음")):
        return -0.52
    return 0.0


def _build_or_load_mechanistic_index(project_root: Path) -> Dict[str, Any]:
    """
    Precomputes and caches Stage 1–4 + Stage 8 vectors for all 220 herbs and all 750 formulas
    with SHA-256 invalidation on `np_knowledgebase.duckdb` + curated CSVs.
    """
    root = project_root.resolve()
    db_path = root / "data/resolved/np_knowledgebase.duckdb"
    if not db_path.is_file():
        from np_duckdb_resolver import init_and_seed_duckdb
        init_and_seed_duckdb(root, force_reseed=False)

    h = hashlib.sha256()
    h.update(b"zhengsu_v49_index_v1")
    h.update(str(db_path.stat().st_size).encode("utf-8"))
    h.update(str(int(db_path.stat().st_mtime)).encode("utf-8"))
    fp_hash = h.hexdigest()

    if _ENGINE_MEM_CACHE.get("fp_hash") == fp_hash:
        return _ENGINE_MEM_CACHE["data"]

    cache_file = root / "data/resolved/zhengsu_quad_axis_index_v49.json"
    if cache_file.is_file():
        try:
            loaded = json.loads(cache_file.read_text(encoding="utf-8"))
            if loaded.get("fp_hash") == fp_hash:
                _ENGINE_MEM_CACHE["fp_hash"] = fp_hash
                _ENGINE_MEM_CACHE["data"] = loaded
                return loaded
        except Exception:
            pass

    import herbal_gut_metabolism_pipeline as s1
    import masi_gutmgene_network as s3
    import target_mapping_tiered_pipeline as s2
    from rdkit import Chem
    from rdkit.Chem import FilterCatalog

    s1._init_known_metabolite_lookup()
    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    con = duckdb.connect(str(db_path), read_only=True)
    try:
        herbs_df = con.execute(
            "SELECT herb_id, herb_slug, korean_name, english_name, latin_name, family AS pharmacopoeial_class, default_processing FROM herbs ORDER BY herb_id"
        ).fetchdf()
        comps_df = con.execute(
            "SELECT compound_id, compound_name, smiles AS canonical_smiles, default_is_blood_absorbed AS blood_absorbed_empirical, is_pharmacopoeia_marker AS pharmacopoeial_marker, compound_class AS structural_class FROM compounds ORDER BY compound_id"
        ).fetchdf()
        hc_df = con.execute(
            "SELECT herb_id, compound_id, base_content_mg_g AS content_mg_per_g, raw_multiplier AS mult_raw, wine_fried_multiplier AS mult_wine_fried, charred_multiplier AS mult_charred FROM herb_compounds"
        ).fetchdf()
        formulas_df = con.execute("SELECT formula_id, formula_slug, korean_name, english_name, indication, disease_context FROM formulas ORDER BY formula_id").fetchdf()
        fh_df = con.execute("SELECT formula_id, herb_id, weight_ratio, processing_method FROM formula_herbs ORDER BY formula_id, weight_ratio DESC").fetchdf()
    finally:
        con.close()

    # 1. Stage 1 standardization + SMIRKS gut metabolism for all 141 compounds
    cfg1 = s1.PipelineConfig()
    comp_stage1_rows: Dict[str, List[Dict[str, Any]]] = {}
    comp_raw_meta: Dict[str, Dict[str, Any]] = {}

    for _, crow in comps_df.iterrows():
        cid = str(crow["compound_id"])
        cname = str(crow["compound_name"])
        smi = str(crow["canonical_smiles"])
        is_blood = bool(crow["blood_absorbed_empirical"])
        is_marker = bool(crow["pharmacopoeial_marker"])
        s_cls = str(crow["structural_class"])
        comp_raw_meta[cid] = {"compound_id": cid, "compound_name": cname, "smiles": smi, "structural_class": s_cls}

        st = s1.standardize_smiles(smi)
        if st is None:
            continue
        mol = st["mol"]
        g_cls = s1.classify_glycoside(mol)
        adme = s1.calc_adme_properties(mol)
        has_basic_n = any(a.GetAtomicNum() == 7 and a.GetFormalCharge() >= 0 and not a.GetIsAromatic() for a in mol.GetAtoms())
        cns_mpo = bool(float(adme["MW"]) <= 380 and float(adme["TPSA"]) <= 76.0 and 1.0 <= float(adme["WLOGP"]) <= 4.2)
        brenk_n = len(brenk_cat.GetMatches(mol))
        herg_flag = bool(float(adme["WLOGP"]) > 4.3 and has_basic_n and float(adme["MW"]) > 280)
        clean_admet = not (bool(adme["PAINS_Alert"]) or brenk_n >= 2 or herg_flag)

        p_row = {
            "compound_name": cname,
            "std_smiles": st["std_smiles"],
            "inchikey": st["inchikey"],
            "inchikey_14": st["inchikey_14"],
            "source_type": "parent",
            "is_blood_absorbed": is_blood,
            "is_marker": is_marker,
            "is_pure_sugar": g_cls == "Pure_Carbohydrate",
            "glycoside_class": g_cls,
            "structural_class": s_cls,
            "has_basic_n": has_basic_n,
            "BBB_Penetrant_Likely": cns_mpo,
            "clean_admet": clean_admet,
            **adme,
        }
        p_tier, _ = s1.assign_tier(pd.Series(p_row), cfg1.min_metabolite_mw)
        p_row["compound_tier"] = p_tier
        rows_c = [p_row] if p_tier != "Excluded" else []

        if s1._should_biotransform(g_cls, bool(adme["ADME_Pass"]), is_blood, cfg1):
            seen_ik14 = {st["inchikey_14"]}
            cur_mols = [mol]
            for _ in range(cfg1.n_steps):
                nxt_mols = []
                for cm in cur_mols:
                    for _, _, rxn in s1._GUT_ENZYME_SMIRKS:
                        if rxn is None:
                            continue
                        try:
                            prods = rxn.RunReactants((cm,))
                        except Exception:
                            continue
                        for ptuple in prods:
                            for pm in ptuple:
                                try:
                                    psmi = Chem.MolToSmiles(pm, isomericSmiles=True)
                                except Exception:
                                    continue
                                pst = s1.standardize_smiles(psmi)
                                if not pst or pst["inchikey_14"] in seen_ik14:
                                    continue
                                seen_ik14.add(pst["inchikey_14"])
                                pmol = pst["mol"]
                                pg_cls = s1.classify_glycoside(pmol)
                                padme = s1.calc_adme_properties(pmol)
                                mname = s1._KNOWN_METABOLITE_NAMES.get(str(pst["inchikey_14"]), f"{cname}_GutMet_{str(pst['inchikey_14'])[:6]}")
                                m_basic = any(a.GetAtomicNum() == 7 and a.GetFormalCharge() >= 0 and not a.GetIsAromatic() for a in pmol.GetAtoms())
                                m_bbb = bool(float(padme["MW"]) <= 380 and float(padme["TPSA"]) <= 76.0 and 1.0 <= float(padme["WLOGP"]) <= 4.2)
                                m_brenk = len(brenk_cat.GetMatches(pmol))
                                m_herg = bool(float(padme["WLOGP"]) > 4.3 and m_basic and float(padme["MW"]) > 280)
                                m_row = {
                                    "compound_name": mname,
                                    "std_smiles": pst["std_smiles"],
                                    "inchikey": pst["inchikey"],
                                    "inchikey_14": pst["inchikey_14"],
                                    "source_type": "gut_metabolite",
                                    "is_blood_absorbed": False,
                                    "is_marker": False,
                                    "is_pure_sugar": pg_cls == "Pure_Carbohydrate",
                                    "glycoside_class": pg_cls,
                                    "structural_class": "Gut_Cleaved_Aglycone",
                                    "has_basic_n": m_basic,
                                    "BBB_Penetrant_Likely": m_bbb,
                                    "clean_admet": not (bool(padme["PAINS_Alert"]) or m_brenk >= 2 or m_herg),
                                    **padme,
                                }
                                mtier, _ = s1.assign_tier(pd.Series(m_row), cfg1.min_metabolite_mw)
                                m_row["compound_tier"] = mtier
                                if mtier != "Excluded":
                                    rows_c.append(m_row)
                                nxt_mols.append(pmol)
                cur_mols = nxt_mols
        comp_stage1_rows[cid] = rows_c

    # 2. Stage 2 & Stage 3 tables
    chembl_ref = s2._prepare_curated_df(root / "data/raw/curated_db/chembl_reference_actives.csv")
    herb2_df = s2._prepare_curated_df(root / "data/raw/curated_db/herb2_targets.csv")
    tmmc2_df = s2._prepare_curated_df(root / "data/raw/curated_db/tmmc2_targets.csv")

    ref_fps = []
    target_ligand_degree: Dict[str, int] = {}
    for g, ggrp in chembl_ref.groupby("gene_symbol"):
        target_ligand_degree[str(g)] = int(ggrp["inchikey_14"].nunique())
    for ik14, lgrp in chembl_ref.groupby("inchikey_14"):
        if ik14:
            fp = s2._calc_ecfp4(str(lgrp.iloc[0]["std_smiles"]))
            if fp is not None:
                ref_fps.append((str(ik14), fp, lgrp))

    tax = s3.NCBITaxonomyResolver(root / "data/raw/taxonomy/names.dmp", root / "data/raw/taxonomy/nodes.dmp")
    masi_df = pd.read_csv(root / "data/raw/curated_db/masi_v2_interactions.csv")
    mmi_df = pd.read_csv(root / "data/raw/curated_db/masi_v2_mmi.csv")
    l2_l3_df = pd.read_csv(root / "data/raw/curated_db/gutmgene_v2_microbe_metabolite.csv")
    l3_l4_df = pd.read_csv(root / "data/raw/curated_db/gutmgene_v2_metabolite_gene.csv")
    l2_l4_df = pd.read_csv(root / "data/raw/curated_db/gutmgene_v2_microbe_gene.csv")

    l2_to_l3: Dict[int, List[dict]] = {}
    all_gutmgene_species: Set[int] = set()
    for _, r in l2_l3_df.iterrows():
        tid, _, _, _ = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        all_gutmgene_species.add(tid)
        l2_to_l3.setdefault(tid, []).append({"metabolite": str(r["metabolite_name"]), "sign": int(r["effect_sign"]), "conf": float(r["confidence"])})
    l2_to_l4: Dict[int, List[dict]] = {}
    for _, r in l2_l4_df.iterrows():
        tid, _, _, _ = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        all_gutmgene_species.add(tid)
        l2_to_l4.setdefault(tid, []).append({"gene": str(r["gene_symbol"]).strip().upper(), "sign": int(r["effect_sign"]), "conf": float(r["confidence"])})
    l3_to_l4: Dict[str, List[dict]] = {}
    for _, r in l3_l4_df.iterrows():
        l3_to_l4.setdefault(str(r["metabolite_name"]), []).append({"gene": str(r["gene_symbol"]).strip().upper(), "sign": int(r["effect_sign"]), "conf": float(r["confidence"])})
    l2_to_l2: Dict[int, List[dict]] = {}
    for _, r in mmi_df.iterrows():
        s_tid, _, _, _ = tax.normalize(str(r["source_microbe"]), r.get("source_taxid"))
        t_tid, _, _, _ = tax.normalize(str(r["target_microbe"]), r.get("target_taxid"))
        l2_to_l2.setdefault(s_tid, []).append({"target_tid": t_tid, "sign": int(r["effect_sign"]), "conf": float(r["confidence"])})
    masi_pre: List[dict] = []
    for _, r in masi_df.iterrows():
        tid, _, rank, gid = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        masi_pre.append({"comp_lower": str(r["compound_name"]).strip().lower(), "tid": tid, "rank": rank, "gid": gid, "sign": int(r["effect_sign"]), "conf": float(r["confidence"])})

    sys_tiers = {"Tier1_Empirical_Blood", "Tier1_Marker_Bioavailable", "Tier2_Gut_Metabolite_Active", "Tier2_Parent_Bioavailable"}
    tier_weight_mult = {"Tier1_Empirical_Blood": 1.00, "Tier1_Marker_Bioavailable": 0.94, "Tier2_Gut_Metabolite_Active": 0.90, "Tier2_Parent_Bioavailable": 0.86}
    s2_cache: Dict[Tuple[str, str, str], List[Tuple[str, int, float]]] = {}

    def get_s2_hits(ik: str, ik14: str, cname: str, smi: str) -> List[Tuple[str, int, float]]:
        key = (ik, ik14, cname.lower())
        if key in s2_cache:
            return s2_cache[key]
        hits: List[Tuple[str, int, float]] = []

        def match_tbl(tbl: pd.DataFrame) -> pd.DataFrame:
            m = tbl[tbl["inchikey"] == ik]
            if m.empty and ik14:
                m = tbl[tbl["inchikey_14"] == ik14]
            if m.empty:
                m = tbl[tbl["compound_name"].astype(str).str.lower() == cname.lower()]
            return m

        for _, trow in match_tbl(chembl_ref).iterrows():
            pval = float(trow.get("pchembl_equiv", 6.5))
            if pval >= 6.0:
                bprob = min(0.97, max(0.55, 0.55 + 0.14 * (pval - 5.5)))
                hits.append((str(trow["gene_symbol"]).strip().upper(), int(trow.get("regulation_sign", -1)), bprob))
        for db_df in (herb2_df, tmmc2_df):
            for _, trow in match_tbl(db_df).iterrows():
                hits.append((str(trow["gene_symbol"]).strip().upper(), int(trow.get("regulation_sign", -1)), 0.76))

        q_fp = s2._calc_ecfp4(smi)
        if q_fp is not None:
            sim_hits = []
            for ref_ik14, r_fp, lgrp in ref_fps:
                if ref_ik14 == ik14:
                    continue
                sim = float(s2.DataStructs.TanimotoSimilarity(q_fp, r_fp))
                if sim >= 0.65:
                    sim_hits.append((sim, lgrp))
            sim_hits.sort(key=lambda x: x[0], reverse=True)
            for sim, lgrp in sim_hits[:12]:
                for _, trow in lgrp.iterrows():
                    pval = float(trow.get("pchembl_equiv", 6.2))
                    if pval < 6.0:
                        continue
                    gsym = str(trow["gene_symbol"]).strip().upper()
                    deg = target_ligand_degree.get(gsym, 1)
                    hub_pen = 1.0 / math.sqrt(1.0 + 0.15 * max(0, deg - 3))
                    pot_fac = min(1.0, max(0.45, (pval - 5.0) / 2.5))
                    hits.append((gsym, int(trow.get("regulation_sign", -1)), 0.62 * sim * pot_fac * hub_pen))
        s2_cache[key] = hits
        return hits

    herb_comp_map: Dict[str, List[Dict[str, Any]]] = {}
    for _, r in hc_df.iterrows():
        herb_comp_map.setdefault(str(r["herb_id"]), []).append({
            "compound_id": str(r["compound_id"]),
            "base_mg": float(r["content_mg_per_g"]),
            "raw": float(r["mult_raw"]),
            "wine_fried": float(r["mult_wine_fried"]),
            "charred": float(r["mult_charred"]),
        })

    def eval_composition(comp_items: List[Tuple[str, float, str]]) -> Dict[str, Any]:
        tot_g = sum(max(0.5, float(g)) for _, g, _ in comp_items) or 1.0
        n_h = max(1, len(comp_items))
        comp_eff_mg: Dict[str, float] = {}
        for hid, g, proc in comp_items:
            dose_ratio = (float(g) / tot_g) * n_h
            for hrow in herb_comp_map.get(hid, []):
                mult = float(hrow.get(proc, hrow["raw"]))
                eff = hrow["base_mg"] * mult * (dose_ratio ** 0.65)
                cid = hrow["compound_id"]
                comp_eff_mg[cid] = comp_eff_mg.get(cid, 0.0) + eff

        s1_by_ik: Dict[str, Dict[str, Any]] = {}
        for cid, eff_mg in comp_eff_mg.items():
            for r in comp_stage1_rows.get(cid, []):
                ik = r["inchikey"]
                if ik not in s1_by_ik:
                    cp = dict(r)
                    cp["effective_mg_g"] = eff_mg
                    s1_by_ik[ik] = cp
                else:
                    s1_by_ik[ik]["effective_mg_g"] += eff_mg
        s1_rows = list(s1_by_ik.values())

        pair_ev: Dict[Tuple[str, str], List[Tuple[int, float]]] = {}
        for crow in s1_rows:
            ctier = crow["compound_tier"]
            if ctier not in sys_tiers:
                continue
            molar_idx = (float(crow["effective_mg_g"]) / max(float(crow["MW"]), 100.0)) * 100.0
            hill_occ = 0.68 + 0.44 * ((molar_idx ** 0.75) / ((molar_idx ** 0.75) + (5.0 ** 0.75)))
            cmult = tier_weight_mult.get(ctier, 0.85) * hill_occ
            for gsym, rsign, bprob in get_s2_hits(crow["inchikey"], crow["inchikey_14"], crow["compound_name"], crow["std_smiles"]):
                p_cal = round(bprob * cmult, 4)
                if bprob < 0.55 and p_cal < 0.25:
                    continue
                pair_ev.setdefault((crow["compound_name"], gsym), []).append((rsign, min(0.99, max(0.0, p_cal))))

        gene_sys_pairs: Dict[str, List[Tuple[int, float]]] = {}
        for (_cn, gsym), glst in pair_ev.items():
            fused_p = float(1.0 - np.prod([1.0 - p for _, p in glst]))
            s_val = int(np.sign(sum(sg * p for sg, p in glst)) or -1)
            gene_sys_pairs.setdefault(gsym, []).append((s_val, round(min(0.99, fused_p), 4)))

        p_sys: Dict[str, float] = {}
        s_sys: Dict[str, float] = {}
        for gsym, plst in gene_sys_pairs.items():
            sp = float(1.0 - np.prod([1.0 - p for _, p in plst]))
            snum = sum(sg * p for sg, p in plst)
            sden = sum(p for _, p in plst) + 1e-9
            p_sys[gsym] = round(sp, 4)
            s_sys[gsym] = round(sp * (snum / sden), 4)

        l1_names: Dict[str, str] = {}
        l1_dose: Dict[str, float] = {}
        for crow in s1_rows:
            is_gut = (crow["compound_tier"] == "Tier3_Unabsorbed_Gut_Axis") or ("parent" in str(crow["source_type"]) and crow["glycoside_class"] != "Non_Glycoside")
            if is_gut:
                cn = crow["compound_name"].strip()
                l1_names[cn.lower()] = cn
                m_idx = (float(crow["effective_mg_g"]) / max(float(crow["MW"]), 120.0)) * 100.0
                l1_dose[cn] = 0.70 + 0.42 * ((m_idx ** 0.75) / ((m_idx ** 0.75) + (5.5 ** 0.75)))

        active_l2 = []
        for mr in masi_pre:
            if mr["comp_lower"] not in l1_names:
                continue
            cn = l1_names[mr["comp_lower"]]
            w1 = min(0.99, mr["conf"] * l1_dose.get(cn, 1.0))
            tid = mr["tid"]
            if tid in all_gutmgene_species or tid in l2_to_l2:
                active_l2.append((tid, mr["sign"], w1))
                for cf in l2_to_l2.get(tid, []):
                    cf_w = w1 * cf["conf"] * 0.72
                    if cf_w >= 0.12:
                        active_l2.append((cf["target_tid"], mr["sign"] * cf["sign"], cf_w))
            else:
                tgid = tid if mr["rank"] == "genus" else mr["gid"]
                if tgid is not None:
                    for sp_tid in tax.genus_to_species.get(tgid, []):
                        if sp_tid in all_gutmgene_species:
                            w_fb = round(w1 * 0.60, 4)
                            active_l2.append((sp_tid, mr["sign"], w_fb))

        gut_paths: Dict[str, List[Tuple[int, float]]] = {}
        for tid, csign, cw in active_l2:
            for e23 in l2_to_l3.get(tid, []):
                w23 = cw * e23["conf"] * 0.88
                if w23 < 0.12:
                    continue
                s23 = csign * e23["sign"]
                for e34 in l3_to_l4.get(e23["metabolite"], []):
                    w34 = w23 * e34["conf"] * 0.88
                    if w34 >= 0.12:
                        gut_paths.setdefault(e34["gene"], []).append((s23 * e34["sign"], round(w34, 4)))
            for e24 in l2_to_l4.get(tid, []):
                w24 = cw * e24["conf"] * 0.88
                if w24 >= 0.12:
                    gut_paths.setdefault(e24["gene"], []).append((csign * e24["sign"], round(w24, 4)))

        p_gut: Dict[str, float] = {}
        s_gut: Dict[str, float] = {}
        for gsym, plist in gut_paths.items():
            ws = np.clip(np.array([w for _, w in plist], dtype=float), 0.0, 0.98)
            gp = float(1.0 - np.prod(1.0 - 0.55 * ws))
            w_pos = sum(w for sg, w in plist if sg > 0)
            w_neg = sum(w for sg, w in plist if sg < 0)
            p_gut[gsym] = round(gp, 4)
            s_gut[gsym] = round(gp * ((w_pos - w_neg) / (w_pos + w_neg + 1e-9)), 4)

        # Dual-wing convergence & clean ADMET & 6-organ profile
        all_g = set(p_sys.keys()) | set(p_gut.keys())
        harm_vals = [
            (2.0 * p_sys[g] * p_gut[g] / (p_sys[g] + p_gut[g] + 1e-9))
            for g in all_g
            if p_sys.get(g, 0.0) > 0.15 and p_gut.get(g, 0.0) > 0.15
        ]
        dual_conv = round(float(np.mean(harm_vals)) if harm_vals else 0.0, 4)
        clean_frac = round(sum(1 for r in s1_rows if r["clean_admet"]) / max(len(s1_rows), 1), 4)

        organ_scores: Dict[str, float] = {}
        for org_name, ogenes in ORGAN_GENE_ATLAS.items():
            spec = ORGAN_COMPARTMENT_SPECS.get(org_name, {"gamma_gut": 0.15, "colon_tj_block": 0.0})
            gg = float(spec["gamma_gut"])
            btj = float(spec["colon_tj_block"])
            csum = 0.0
            for g in ogenes:
                ps_e = float(p_sys.get(g, 0.0))
                pg_e = float(p_gut.get(g, 0.0)) * gg * (0.20 if (btj > 0.5 and g in COLON_LOCAL_BARRIER_GENES) else 1.0)
                csum += 1.0 - (1.0 - ps_e) * (1.0 - min(0.99, pg_e))
            organ_scores[org_name] = round(csum / max(len(ogenes), 1), 4)

        return {
            "p_sys": p_sys,
            "s_sys": s_sys,
            "p_gut": p_gut,
            "s_gut": s_gut,
            "organ_scores": organ_scores,
            "dual_convergence": dual_conv,
            "clean_admet_fraction": clean_frac,
            "n_active_compounds": len(s1_rows),
        }

    # Build 220 herb profiles
    herbs_index: Dict[str, Dict[str, Any]] = {}
    for _, hr in herbs_df.iterrows():
        hid = str(hr["herb_id"])
        ko_n = str(hr["korean_name"])
        p_cls = str(hr["pharmacopoeial_class"])
        d_proc = str(hr["default_processing"])
        vec = eval_composition([(hid, 9.0, d_proc)])
        yj = get_yakjing_for_herb(ko_n)
        herbs_index[hid] = {
            "herb_id": hid,
            "slug": str(hr["herb_slug"]),
            "korean_name": ko_n,
            "english_name": str(hr["english_name"]),
            "latin_name": str(hr["latin_name"]),
            "category": p_cls,
            "default_processing": d_proc,
            "thermal_valence": _herb_thermal_valence(p_cls, ko_n),
            "yakjing_juchi": yj["juchi_ko"] if yj else "",
            "compounds": [
                {**comp_raw_meta[x["compound_id"]], "base_mg": x["base_mg"]}
                for x in herb_comp_map.get(hid, [])
                if x["compound_id"] in comp_raw_meta
            ],
            **vec,
        }

    # Build 750 formula profiles
    fh_grouped: Dict[str, List[Tuple[str, float, str]]] = {}
    for _, r in fh_df.iterrows():
        fh_grouped.setdefault(str(r["formula_id"]), []).append(
            (str(r["herb_id"]), float(r["weight_ratio"]), str(r["processing_method"]))
        )

    formulas_index: List[Dict[str, Any]] = []
    for _, fr in formulas_df.iterrows():
        fid = str(fr["formula_id"])
        slug = str(fr["formula_slug"])
        ko_n = str(fr["korean_name"])
        cat = str(fr["disease_context"])
        comp = fh_grouped.get(fid, [])
        if not comp:
            continue
        vec = eval_composition(comp)
        tot_g = sum(g for _, g, _ in comp) or 1.0
        therm = sum((g / tot_g) * herbs_index[h]["thermal_valence"] for h, g, _ in comp if h in herbs_index)
        tradition = (
            "shanghan"
            if cat.startswith("상한금궤") or slug.startswith(("SH", "SJ_"))
            else (
                "sasang"
                if cat.startswith("동의수세보원") or slug.startswith("SS_")
                else (
                    "wenbing"
                    if cat.startswith("온병") or slug.startswith("WB_")
                    else ("guoyi" if cat.startswith("국의대사") or slug.startswith("GD") else "classic")
                )
            )
        )
        formulas_index.append({
            "formula_id": fid,
            "slug": slug,
            "korean_name": ko_n,
            "english_name": str(fr["english_name"]),
            "indication": str(fr["indication"]),
            "category": cat,
            "tradition": tradition,
            "herbs": [
                {"herb_id": h, "herb_name": herbs_index[h]["korean_name"], "grams": g, "processing": p}
                for h, g, p in comp
                if h in herbs_index
            ],
            "thermal_valence": round(therm, 3),
            **vec,
        })

    payload = {
        "fp_hash": fp_hash,
        "herbs": herbs_index,
        "formulas": formulas_index,
    }
    try:
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    except Exception as exc:
        logger.warning("Could not write Zhengsu cache: %s", exc)

    _ENGINE_MEM_CACHE["fp_hash"] = fp_hash
    _ENGINE_MEM_CACHE["data"] = payload
    return payload


# Runtime fast single-composition evaluator reusing live index when needed for modifications/de novo
def _eval_arbitrary_herb_list_fast(
    comp_items: List[Tuple[str, float, str]],
    herbs_index: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    """Combines precomputed herb-level Stage 1–4 vectors with Hill dose-occupancy scaling in <0.5 ms."""
    tot_g = sum(max(0.5, g) for _, g, _ in comp_items) or 1.0
    n_h = max(1, len(comp_items))

    p_sys_acc: Dict[str, float] = {}
    s_sys_num: Dict[str, float] = {}
    s_sys_den: Dict[str, float] = {}
    p_gut_acc: Dict[str, float] = {}
    s_gut_num: Dict[str, float] = {}
    s_gut_den: Dict[str, float] = {}

    clean_acc = 0.0
    therm_acc = 0.0

    for hid, g, proc in comp_items:
        h = herbs_index.get(hid)
        if not h:
            continue
        w_share = float(g) / tot_g
        # Hill dose-occupancy factor relative to 9g reference
        phi = min(1.22, max(0.48, 0.62 + 0.56 * ((g ** 0.75) / ((g ** 0.75) + (8.0 ** 0.75)))))
        if proc == "charred":
            phi *= 0.92
        elif proc == "wine_fried":
            phi *= 1.06

        clean_acc += w_share * float(h["clean_admet_fraction"])
        therm_acc += w_share * float(h["thermal_valence"])

        for gsym, pval in h["p_sys"].items():
            pe = min(0.97, pval * phi * (0.82 + 0.18 * min(2.0, w_share * n_h)))
            p_sys_acc[gsym] = 1.0 - (1.0 - p_sys_acc.get(gsym, 0.0)) * (1.0 - pe)
            sgn = 1.0 if h["s_sys"].get(gsym, 0.0) >= 0 else -1.0
            s_sys_num[gsym] = s_sys_num.get(gsym, 0.0) + sgn * pe
            s_sys_den[gsym] = s_sys_den.get(gsym, 0.0) + pe

        for gsym, pval in h["p_gut"].items():
            pe = min(0.97, pval * phi * (0.82 + 0.18 * min(2.0, w_share * n_h)))
            p_gut_acc[gsym] = 1.0 - (1.0 - p_gut_acc.get(gsym, 0.0)) * (1.0 - 0.78 * pe)
            sgn = 1.0 if h["s_gut"].get(gsym, 0.0) >= 0 else -1.0
            s_gut_num[gsym] = s_gut_num.get(gsym, 0.0) + sgn * pe
            s_gut_den[gsym] = s_gut_den.get(gsym, 0.0) + pe

    s_sys = {g: round(p_sys_acc[g] * (s_sys_num[g] / (s_sys_den[g] + 1e-9)), 4) for g in p_sys_acc}
    s_gut = {g: round(p_gut_acc[g] * (s_gut_num[g] / (s_gut_den[g] + 1e-9)), 4) for g in p_gut_acc}

    organ_scores: Dict[str, float] = {}
    for org_name, ogenes in ORGAN_GENE_ATLAS.items():
        spec = ORGAN_COMPARTMENT_SPECS.get(org_name, {"gamma_gut": 0.15, "colon_tj_block": 0.0})
        gg = float(spec["gamma_gut"])
        btj = float(spec["colon_tj_block"])
        csum = 0.0
        for g in ogenes:
            ps_e = float(p_sys_acc.get(g, 0.0))
            pg_e = float(p_gut_acc.get(g, 0.0)) * gg * (0.20 if (btj > 0.5 and g in COLON_LOCAL_BARRIER_GENES) else 1.0)
            csum += 1.0 - (1.0 - ps_e) * (1.0 - min(0.99, pg_e))
        organ_scores[org_name] = round(csum / max(len(ogenes), 1), 4)

    all_g = set(p_sys_acc.keys()) | set(p_gut_acc.keys())
    harm_vals = [
        (2.0 * p_sys_acc[g] * p_gut_acc[g] / (p_sys_acc[g] + p_gut_acc[g] + 1e-9))
        for g in all_g
        if p_sys_acc.get(g, 0.0) > 0.15 and p_gut_acc.get(g, 0.0) > 0.15
    ]
    return {
        "p_sys": p_sys_acc,
        "s_sys": s_sys,
        "p_gut": p_gut_acc,
        "s_gut": s_gut,
        "organ_scores": organ_scores,
        "dual_convergence": round(float(np.mean(harm_vals)) if harm_vals else 0.0, 4),
        "clean_admet_fraction": round(clean_acc, 4),
        "thermal_valence": round(therm_acc, 3),
    }


# ==============================================================================
# 6. Zhengsu Floating-Threshold Engine + Transcriptomic Patient Vector Synthesis
# ==============================================================================
def parse_free_text_to_symptoms(free_text: str, already_selected: Set[str]) -> List[Dict[str, Any]]:
    """Matches Korean/Hanja clinical narrative tokens against `CLINICAL_SYMPTOM_SCALE` keywords."""
    txt = str(free_text or "").strip()
    if not txt:
        return []
    matched: List[Dict[str, Any]] = []
    for item in CLINICAL_SYMPTOM_SCALE:
        if item["code"] in already_selected:
            continue
        for kw in item["keywords"]:
            if kw and kw in txt:
                matched.append({"code": item["code"], "severity": 1.0, "matched_keyword": kw})
                break
    return matched


def compute_zhengsu_differentiation(
    symptom_inputs: List[Dict[str, Any]],
    constitution_id: str = "neutral",
    free_text: str = "",
) -> Dict[str, Any]:
    """
    Executes Prof. Zhu Wenfeng's 《證素辨證學》 Signed Weighted Sum + Scissors-Cross Specificity
    + Adaptive Floating-Threshold Operation (p. 68–72, 89–90).
    """
    const_meta = CONSTITUTION_CATALOG.get(constitution_id, CONSTITUTION_CATALOG["neutral"])
    selected_codes = {str(x.get("code", "")).strip() for x in symptom_inputs if x.get("code") in SYMPTOM_BY_CODE}
    parsed_extra = parse_free_text_to_symptoms(free_text, selected_codes)

    merged_inputs: List[Dict[str, Any]] = []
    for x in symptom_inputs:
        c = str(x.get("code", "")).strip()
        if c in SYMPTOM_BY_CODE:
            sev = float(x.get("severity", 1.0))
            sev = max(0.5, min(1.8, sev))
            merged_inputs.append({"code": c, "severity": sev, "source": "explicit"})
    for px in parsed_extra:
        merged_inputs.append({"code": px["code"], "severity": 1.0, "source": f"문진텍스트({px['matched_keyword']})"})

    # Scissors-Cross specificity factor: symptoms projecting to fewer Zhengsu carry slightly higher diagnostic specificity
    raw_scores: Dict[str, float] = {zid: 0.0 for zid in ZHENGSU_53_CATALOG}
    contrib_trace: Dict[str, List[str]] = {zid: [] for zid in ZHENGSU_53_CATALOG}
    yakjing_direct_herbs: Dict[str, float] = {}

    # Constitutional baseline prior (sub-threshold nudge <= 30 pts so clinical signs always govern!)
    for zid, p_wt in const_meta.get("prior_zhengsu", {}).items():
        if zid in raw_scores:
            raw_scores[zid] += float(p_wt) * 0.65
            contrib_trace[zid].append(f"체질소인({const_meta['label_ko'].split(']')[0].strip('[')}) +{p_wt * 0.65:.0f}")

    for item in merged_inputs:
        s_meta = SYMPTOM_BY_CODE[item["code"]]
        sev = float(item["severity"])
        w_map = s_meta["weights"]
        n_pos = max(1, sum(1 for v in w_map.values() if v > 0))
        # Scissors-cross specificity bonus (1.00 .. 1.16)
        scissors_mult = 1.0 + 0.16 * (1.0 / math.sqrt(n_pos))
        for zid, w_val in w_map.items():
            delta = float(w_val) * sev * (scissors_mult if w_val > 0 else 1.0)
            raw_scores[zid] += delta
            sgn = "+" if delta >= 0 else ""
            contrib_trace[zid].append(f"{s_meta['label_ko'].split(' (')[0]} ({sgn}{delta:.0f})")
        for yh in s_meta.get("yakjing_herbs", []):
            yakjing_direct_herbs[yh] = yakjing_direct_herbs.get(yh, 0.0) + 1.0 * sev

    # Adaptive Floating Threshold Operation (加權求和浮動閾值運算, Book p. 71–72):
    # Standard threshold S = 100; Grade I sub-threshold = 70.
    # If >8 Zhengsu >= 100, raise effective threshold so core active Zhengsu <= 8.
    # If 0 Zhengsu >= 100 (mild presentation), lower effective threshold down to min(70, max_score * 0.78).
    sorted_all = sorted(raw_scores.items(), key=lambda kv: kv[1], reverse=True)
    n_ge_100 = sum(1 for _, sc in sorted_all if sc >= 100.0)
    max_sc = sorted_all[0][1] if sorted_all else 0.0

    if n_ge_100 > 8:
        eff_threshold = max(100.0, sorted_all[7][1])
        threshold_mode = f"상향 부동역치 ({eff_threshold:.1f}점 · 다중증소 상위 8개 압축)"
    elif n_ge_100 >= 2:
        eff_threshold = 95.0
        threshold_mode = "표준 역치 (95~100점 기준 성립)"
    elif max_sc >= 65.0:
        eff_threshold = 68.0
        threshold_mode = "하향 부동역치 (68.0점 · 경증/아임상 보정 I급 채택)"
    else:
        eff_threshold = max(32.0, max_sc * 0.72)
        threshold_mode = f"초기 경증 탐색 역치 ({eff_threshold:.1f}점)"

    active_locations: List[Dict[str, Any]] = []
    active_natures: List[Dict[str, Any]] = []
    all_ranked_table: List[Dict[str, Any]] = []

    for zid, sc in sorted_all:
        z = ZHENGSU_53_CATALOG[zid]
        sc_r = round(sc, 1)
        if sc_r > 150.0:
            grade = "III급 (중증 >150)"
        elif sc_r >= 100.0:
            grade = "II급 (명현 100~150)"
        elif sc_r >= 70.0:
            grade = "I급 (경증 70~99)"
        else:
            grade = "미성립 (<70)"
        is_active = sc_r >= eff_threshold and sc_r >= 30.0
        rec = {
            "id": zid,
            "book_no": z["book_no"],
            "kind": z["kind"],
            "kind_ko": "병위증소(病位)" if z["kind"] == "location" else "병성증소(病性)",
            "name_ko": f"{z['ko']} ({z['hanja']})",
            "short_ko": z["ko"],
            "hanja": z["hanja"],
            "score": sc_r,
            "grade": grade,
            "established": is_active,
            "desc_ko": z["desc_ko"],
            "evidence": contrib_trace[zid][:5],
        }
        all_ranked_table.append(rec)
        if is_active:
            if z["kind"] == "location":
                active_locations.append(rec)
            else:
                active_natures.append(rec)

    # Guarantee at least 1 location and 1 nature if any symptoms were provided
    if merged_inputs and not active_locations:
        top_loc = next((r for r in all_ranked_table if r["kind"] == "location" and r["score"] > 0), None)
        if top_loc:
            top_loc["established"] = True
            active_locations.append(top_loc)
    if merged_inputs and not active_natures:
        top_nat = next((r for r in all_ranked_table if r["kind"] == "nature" and r["score"] > 0), None)
        if top_nat:
            top_nat["established"] = True
            active_natures.append(top_nat)

    # Standardized Composite Syndrome Name Synthesis (《證素辨證學》 Ch.4 證素組成的規範證名)
    loc_str = "·".join(x["short_ko"] for x in active_locations[:2]) if active_locations else "전신"
    primary_nats = "".join(x["short_ko"].replace("(외)", "외").replace("[열]", "열").split("[")[0] for x in active_natures[:2])
    sec_nats = "·".join(x["short_ko"].split("[")[0] for x in active_natures[2:4])
    composite_syndrome_ko = f"{loc_str} {primary_nats}증" + (f" (겸 {sec_nats})" if sec_nats else "")

    # Synthesize Patient Organ Demand Vector u_organ, Compartment gamma_gut, Thermal Demand, and Host-Gene Vector v_patient
    organ_demand = {org: 0.05 for org in ALL_ORGANS}
    loc_wt_sum = sum(max(10.0, x["score"]) for x in active_locations) or 1.0
    gamma_gut_patient = 0.25
    if active_locations:
        gamma_acc = 0.0
        for x in active_locations:
            w = max(10.0, x["score"]) / loc_wt_sum
            zm = ZHENGSU_53_CATALOG[x["id"]]
            gamma_acc += w * float(zm["gamma_gut"])
            for org, ow in zm["organ_weights"].items():
                organ_demand[org] = organ_demand.get(org, 0.0) + w * ow
        gamma_gut_patient = round(min(0.98, max(0.08, gamma_acc)), 3)
    tot_od = sum(organ_demand.values()) or 1.0
    organ_demand = {k: round(v / tot_od, 4) for k, v in organ_demand.items()}

    v_patient: Dict[str, float] = {}
    nat_wt_sum = sum(max(10.0, x["score"]) for x in active_natures) or 1.0
    patient_heat_excess = 0.0  # >0 means patient has heat syndrome -> requires cooling (-thermal herbs)
    patient_deficiency = 0.0
    for x in active_natures:
        w = max(10.0, x["score"]) / nat_wt_sum
        zm = ZHENGSU_53_CATALOG[x["id"]]
        patient_heat_excess += w * float(zm["thermal"])
        patient_deficiency += w * float(zm["deficiency"])
        for gsym, lfc in zm["gene_sig"].items():
            v_patient[gsym] = v_patient.get(gsym, 0.0) + w * float(lfc)
    # Also enrich organ-specific core genes slightly according to active location
    for org, ow in organ_demand.items():
        if ow >= 0.26:
            for gsym in ORGAN_GENE_ATLAS[org][:4]:
                if gsym not in v_patient:
                    v_patient[gsym] = -0.75 * ow if gsym in {"NOS3", "TJP1", "OCLN", "MUC2", "NR1H4", "PPARG", "FOXP3", "HMOX1"} else 0.75 * ow
    v_patient = {g: round(val, 4) for g, val in v_patient.items() if abs(val) >= 0.15}

    return {
        "constitution": const_meta,
        "resolved_symptoms": [
            {
                "code": m["code"],
                "label_ko": SYMPTOM_BY_CODE[m["code"]]["label_ko"],
                "domain": SYMPTOM_BY_CODE[m["code"]]["domain"],
                "severity": m["severity"],
                "source": m["source"],
            }
            for m in merged_inputs
        ],
        "floating_threshold": round(eff_threshold, 1),
        "threshold_mode": threshold_mode,
        "composite_syndrome_ko": composite_syndrome_ko,
        "active_locations": active_locations,
        "active_natures": active_natures,
        "top_zhengsu_table": all_ranked_table[:16],
        "organ_demand": organ_demand,
        "gamma_gut_patient": gamma_gut_patient,
        "patient_heat_index": round(patient_heat_excess, 3),
        "patient_deficiency_index": round(patient_deficiency, 3),
        "v_patient_signature": v_patient,
        "yakjing_direct_herbs": yakjing_direct_herbs,
    }


# ==============================================================================
# 7. Joint Transcriptomic + Zhengsu + Constitutional Scoring & Oral Optimizers
# ==============================================================================
def _score_transcriptomic_reversal(
    s_sys: Dict[str, float],
    s_gut: Dict[str, float],
    v_patient: Dict[str, float],
    gamma_gut: float,
) -> Tuple[float, List[str]]:
    """Computes compartment-gated regularized cosine reversal TRS against `v_patient`."""
    if not v_patient:
        return 0.0, []
    genes = sorted(set(v_patient.keys()) | set(s_sys.keys()) | set(s_gut.keys()))
    idx = {g: i for i, g in enumerate(genes)}
    d_vec = np.zeros(len(genes), dtype=np.float64)
    for g, val in v_patient.items():
        d_vec[idx[g]] = float(val)
    d_norm = float(np.linalg.norm(d_vec)) + 1e-9

    c_vec = np.zeros(len(genes), dtype=np.float64)
    for g in set(s_sys.keys()) | set(s_gut.keys()):
        ss = float(s_sys.get(g, 0.0))
        sg = float(s_gut.get(g, 0.0))
        if g in NOCICEPTOR_DESENSITIZATION_GENES and ss > 0 and float(v_patient.get(g, 0.0)) > 0:
            ss_eff = -abs(ss)
        else:
            ss_eff = ss
        c_vec[idx[g]] = np.clip(ss_eff + gamma_gut * sg, -1.5, 1.5)

    reg_norm = math.sqrt(float(np.sum(c_vec ** 2)) + REGULARIZED_COSINE_TAU ** 2)
    trs = float(-(c_vec @ d_vec) / (reg_norm * d_norm))
    rev_genes = [
        g for g, lfc in sorted(v_patient.items(), key=lambda kv: abs(kv[1]), reverse=True)
        if abs(c_vec[idx[g]]) > 0.05 and (c_vec[idx[g]] * float(lfc) < 0)
    ]
    return round(trs, 5), rev_genes


def _score_organ_alignment(organ_scores: Dict[str, float], organ_demand: Dict[str, float]) -> float:
    u = np.array([float(organ_demand.get(o, 0.0)) for o in ALL_ORGANS], dtype=np.float64)
    v = np.array([float(organ_scores.get(o, 0.0)) for o in ALL_ORGANS], dtype=np.float64)
    nu = float(np.linalg.norm(u)) + 1e-9
    nv = float(np.linalg.norm(v)) + 1e-9
    return round(float((u @ v) / (nu * nv)), 4)


def _score_constitutional_compatibility(
    comp_herbs: List[Dict[str, Any]],
    category: str,
    const_meta: Dict[str, Any],
    yakjing_direct_herbs: Dict[str, float],
) -> Tuple[float, List[str]]:
    tot_g = sum(float(x["grams"]) for x in comp_herbs) or 1.0
    fav = set(const_meta.get("favored_herbs", []))
    caut = set(const_meta.get("caution_herbs", []))
    notes: List[str] = []

    fav_share = sum(float(x["grams"]) / tot_g for x in comp_herbs if x["herb_id"] in fav)
    caut_share = sum(float(x["grams"]) / tot_g for x in comp_herbs if x["herb_id"] in caut)
    yak_share = sum((float(x["grams"]) / tot_g) * yakjing_direct_herbs.get(x["herb_id"], 0.0) for x in comp_herbs)

    trad_boost = float(const_meta.get("tradition_boost", {}).get(category, 0.0))
    score = 0.72 + 0.24 * fav_share - 0.48 * caut_share + 0.14 * min(1.0, yak_share) + trad_boost

    if fav_share >= 0.18:
        notes.append(f"체질 적합 본초({fav_share * 100:.0f}%)")
    if caut_share >= 0.12:
        caut_names = [x["herb_name"] for x in comp_herbs if x["herb_id"] in caut]
        notes.append(f"체질 주의 본초({','.join(caut_names[:2])}) 감점")
    if yak_share > 0.05:
        notes.append("《약징》 복진·체표 주치 일치")
    return round(max(0.15, min(1.0, score)), 4), notes


def _score_clinical_zhengsu_alignment(
    indication_text: str,
    title_ko: str,
    comp_herbs: List[Dict[str, Any]],
    formula_thermal: float,
    z_diff: Dict[str, Any],
    herbs_index: Dict[str, Dict[str, Any]],
) -> Tuple[float, List[str]]:
    full_txt = f"{title_ko} {indication_text}"
    active_all = z_diff["active_locations"] + z_diff["active_natures"]
    if not active_all:
        return 0.5, []

    tot_w = sum(max(10.0, x["score"]) for x in active_all) or 1.0
    hit_w = 0.0
    matched_zs: List[str] = []

    herb_cats_joined = " ".join(herbs_index[x["herb_id"]]["category"] for x in comp_herbs if x["herb_id"] in herbs_index)

    for x in active_all:
        zm = ZHENGSU_53_CATALOG[x["id"]]
        w = max(10.0, x["score"])
        kw_hits = sum(1 for kw in zm.get("ind_keywords", []) if kw in full_txt)
        cat_hits = sum(1 for hc in zm.get("herb_cats", []) if hc in herb_cats_joined)
        sub_s = min(1.0, 0.48 * kw_hits + 0.30 * cat_hits)
        if sub_s >= 0.28:
            matched_zs.append(x["short_ko"])
        hit_w += w * sub_s

    recall = hit_w / tot_w

    # Thermal opposition check: patient_heat_index > 0 needs cooling formula (formula_thermal < 0)
    p_heat = float(z_diff["patient_heat_index"])
    desired_herb_therm = -p_heat
    if abs(p_heat) >= 0.22:
        therm_prod = desired_herb_therm * formula_thermal
        if therm_prod >= 0:
            therm_bonus = min(0.22, 0.32 * therm_prod)
        else:
            # Strong penalty for thermal contradiction (e.g. Aconite/Ginger in acute heat, or Gypsum/Rhubarb in Yang-deficiency cold!)
            therm_bonus = max(-0.42, 0.65 * therm_prod)
    else:
        therm_bonus = 0.04

    score = max(0.05, min(0.99, 0.30 + 0.62 * recall + therm_bonus))
    return round(score, 4), matched_zs


def rank_oral_prescriptions(
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
    tradition_filter: str = "all",
    top_n: int = 15,
) -> List[Dict[str, Any]]:
    """Scores and ranks all 750 prescriptions with k-matched empirical TRS standardization."""
    formulas = mech_index["formulas"]
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    gamma_gut = float(z_diff["gamma_gut_patient"])
    org_dem = z_diff["organ_demand"]
    const_meta = z_diff["constitution"]
    yak_herbs = z_diff["yakjing_direct_herbs"]

    # First pass: compute raw TRS across all 750 formulas grouped by herb-count bucket to get exact empirical Z_spec!
    trs_by_k: Dict[int, List[float]] = {}
    pre_trs: List[Tuple[float, List[str]]] = []
    for f in formulas:
        trs_val, rev_g = _score_transcriptomic_reversal(f["s_sys"], f["s_gut"], v_pat, gamma_gut)
        pre_trs.append((trs_val, rev_g))
        k_b = min(12, max(1, len(f["herbs"])))
        trs_by_k.setdefault(k_b, []).append(trs_val)

    k_stats: Dict[int, Tuple[float, float]] = {}
    all_trs_flat = [x[0] for x in pre_trs] or [0.0]
    g_mu, g_sd = float(np.mean(all_trs_flat)), max(0.04, float(np.std(all_trs_flat)))
    for k_b, vals in trs_by_k.items():
        if len(vals) >= 8:
            k_stats[k_b] = (float(np.mean(vals)), max(0.035, float(np.std(vals))))
        else:
            k_stats[k_b] = (g_mu, g_sd)

    scored: List[Dict[str, Any]] = []
    for f, (trs_val, rev_g) in zip(formulas, pre_trs):
        if tradition_filter not in ("all", "", None) and f["tradition"] != tradition_filter:
            continue
        k_b = min(12, max(1, len(f["herbs"])))
        mu_k, sd_k = k_stats[k_b]
        z_spec = (trs_val - mu_k) / sd_k
        s_trs_norm = 1.0 / (1.0 + math.exp(-0.95 * (z_spec - 0.15)))
        if trs_val <= 0:
            s_trs_norm *= 0.35

        s_zs, matched_zs = _score_clinical_zhengsu_alignment(
            f["indication"], f["korean_name"], f["herbs"], float(f["thermal_valence"]), z_diff, herbs_idx
        )
        s_org = _score_organ_alignment(f["organ_scores"], org_dem)
        s_wing_org = min(0.99, 0.58 * s_org + 0.22 * float(f["dual_convergence"]) + 0.20 * float(f["clean_admet_fraction"]))
        s_const, const_notes = _score_constitutional_compatibility(f["herbs"], f["category"], const_meta, yak_herbs)

        # Calibrated 4-layer composite score -> softmax/logistic posterior probability
        composite = 0.38 * s_zs + 0.32 * s_trs_norm + 0.16 * s_wing_org + 0.14 * s_const
        scored.append({
            "formula_id": f["formula_id"],
            "slug": f["slug"],
            "korean_name": f["korean_name"],
            "tradition": f["tradition"],
            "category": f["category"],
            "indication": f["indication"],
            "herbs": f["herbs"],
            "herb_summary_ko": " · ".join(f"{h['herb_name']} {h['grams']:g}g" for h in f["herbs"][:8]) + (" …" if len(f["herbs"]) > 8 else ""),
            "composite_score": round(composite, 4),
            "s_zhengsu": round(s_zs, 4),
            "trs_patient": round(trs_val, 4),
            "z_spec": round(z_spec, 2),
            "s_trs_calibrated": round(s_trs_norm, 4),
            "s_organ_wing": round(s_wing_org, 4),
            "s_constitution": round(s_const, 4),
            "clean_admet_fraction": f["clean_admet_fraction"],
            "dual_convergence": f["dual_convergence"],
            "matched_zhengsu": matched_zs,
            "reversed_genes": rev_g[:8],
            "constitution_notes": const_notes,
        })

    scored.sort(key=lambda x: x["composite_score"], reverse=True)
    top_slice = scored[: max(top_n, 1)]
    # Temperature-scaled posterior probabilities across top candidate pool + tail mass
    if top_slice:
        logits = np.array([x["composite_score"] * 9.5 for x in scored[:40]], dtype=np.float64)
        logits -= np.max(logits)
        probs = np.exp(logits) / (np.sum(np.exp(logits)) + 1e-9)
        for idx_r, row in enumerate(top_slice):
            row["rank"] = idx_r + 1
            row["posterior_prob_pct"] = round(float(probs[idx_r]) * 100.0, 2)
            row["confidence_grade"] = (
                "High (임상증소·전사체 동시일치)"
                if (row["s_zhengsu"] >= 0.62 and row["z_spec"] >= 0.8)
                else ("Moderate (부분 병기일치)" if row["composite_score"] >= 0.56 else "Exploratory")
            )
    return top_slice


def optimize_within_formula_modifications(
    base_formula: Dict[str, Any],
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Proposes quantitative within-prescription additions (`+가미`), removals (`-거제`),
    and Hill molar dose-occupancy gram-ratio adjustments (`용량 비율 조정`) for the top prescription.
    """
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    gamma_gut = float(z_diff["gamma_gut_patient"])
    const_meta = z_diff["constitution"]
    caut_set = set(const_meta.get("caution_herbs", []))
    fav_set = set(const_meta.get("favored_herbs", []))
    p_heat = float(z_diff["patient_heat_index"])

    base_comp = [(x["herb_id"], float(x["grams"]), x["processing"]) for x in base_formula["herbs"]]
    base_hids = {x[0] for x in base_comp}
    base_vec = _eval_arbitrary_herb_list_fast(base_comp, herbs_idx)
    base_trs, base_rev = _score_transcriptomic_reversal(base_vec["s_sys"], base_vec["s_gut"], v_pat, gamma_gut)

    proposals: List[Dict[str, Any]] = []

    # 1. Check removal (-거제) of constitutionally cautioned or thermally opposing herbs (if len >= 4)
    if len(base_comp) >= 4:
        for hid, g, proc in base_comp:
            h_meta = herbs_idx.get(hid)
            if not h_meta:
                continue
            is_caut = hid in caut_set
            therm_conflict = (p_heat > 0.35 and h_meta["thermal_valence"] > 0.45) or (p_heat < -0.35 and h_meta["thermal_valence"] < -0.45)
            if is_caut or therm_conflict:
                cand_comp = [x for x in base_comp if x[0] != hid]
                c_vec = _eval_arbitrary_herb_list_fast(cand_comp, herbs_idx)
                c_trs, _ = _score_transcriptomic_reversal(c_vec["s_sys"], c_vec["s_gut"], v_pat, gamma_gut)
                reason = "체질 주의 약재 감량/거제" if is_caut else "한열 병성 충돌 약재 거제"
                proposals.append({
                    "mod_type": "-거제 (Removal)",
                    "action_ko": f"- {h_meta['korean_name']} ({g:g}g 거제)",
                    "delta_trs": round(c_trs - base_trs, 4),
                    "new_trs": round(c_trs, 4),
                    "rationale_ko": f"{reason} → Clean ADMET {c_vec['clean_admet_fraction']:.2f}",
                    "modified_herbs": [{"herb_id": x[0], "herb_name": herbs_idx[x[0]]["korean_name"], "grams": x[1], "processing": x[2]} for x in cand_comp],
                })

    # 2. Search best single-herb additions (+가미) targeting unreversed genes in v_patient & active Zhengsu
    unrev_genes = [g for g in v_pat if g not in set(base_rev)]
    best_adds: List[Tuple[float, str, float, List[str]]] = []
    for hid, h_meta in herbs_idx.items():
        if hid in base_hids or hid in caut_set:
            continue
        if p_heat > 0.35 and h_meta["thermal_valence"] > 0.45:
            continue
        if p_heat < -0.35 and h_meta["thermal_valence"] < -0.45:
            continue
        # Quick pre-filter on unreversed or high-demand genes
        cand_comp = base_comp + [(hid, 9.0, h_meta["default_processing"])]
        c_vec = _eval_arbitrary_herb_list_fast(cand_comp, herbs_idx)
        c_trs, c_rev = _score_transcriptomic_reversal(c_vec["s_sys"], c_vec["s_gut"], v_pat, gamma_gut)
        d_trs = c_trs - base_trs
        fav_bonus = 0.015 if hid in fav_set else 0.0
        yak_bonus = 0.020 if hid in z_diff["yakjing_direct_herbs"] else 0.0
        newly_rev = [g for g in c_rev if g in unrev_genes]
        if d_trs + fav_bonus + yak_bonus > 0.004:
            best_adds.append((d_trs + fav_bonus + yak_bonus, hid, c_trs, newly_rev))

    best_adds.sort(key=lambda x: x[0], reverse=True)
    for _, hid, c_trs, newly_rev in best_adds[:3]:
        h_meta = herbs_idx[hid]
        cand_comp = base_comp + [(hid, 9.0, h_meta["default_processing"])]
        rev_note = f"미역전 표적({', '.join(newly_rev[:3])}) 추가 역전" if newly_rev else f"{h_meta['category']} 보강"
        proposals.append({
            "mod_type": "+가미 (Addition)",
            "action_ko": f"+ {h_meta['korean_name']} 9g ({h_meta['category']})",
            "delta_trs": round(c_trs - base_trs, 4),
            "new_trs": round(c_trs, 4),
            "rationale_ko": f"{rev_note}" + (f" · 《약징》 {h_meta['yakjing_juchi'][:28]}" if h_meta["yakjing_juchi"] else ""),
            "modified_herbs": [{"herb_id": x[0], "herb_name": herbs_idx[x[0]]["korean_name"], "grams": x[1], "processing": x[2]} for x in cand_comp],
        })

    # 3. Hill Molar Dose-Occupancy Gram-Ratio Adjustment (용량 비율 조정: Sovereign 1.6x or Minister 1.5x)
    best_dose_mod = None
    best_dose_gain = -999.0
    for idx_h, (hid, g, proc) in enumerate(base_comp[:4]):
        for mult, tag in ((1.6, "1.6배 증량"), (0.6, "0.6배 감량")):
            new_g = round(max(1.5, min(36.0, g * mult)), 1)
            if abs(new_g - g) < 1.0:
                continue
            cand_comp = list(base_comp)
            cand_comp[idx_h] = (hid, new_g, proc)
            c_vec = _eval_arbitrary_herb_list_fast(cand_comp, herbs_idx)
            c_trs, _ = _score_transcriptomic_reversal(c_vec["s_sys"], c_vec["s_gut"], v_pat, gamma_gut)
            gain = c_trs - base_trs
            if gain > best_dose_gain:
                best_dose_gain = gain
                h_meta = herbs_idx[hid]
                best_dose_mod = {
                    "mod_type": "↑↓용량비율 조정 (Hill Dose-Occupancy)",
                    "action_ko": f"{h_meta['korean_name']} {g:g}g → {new_g:g}g ({tag})",
                    "delta_trs": round(gain, 4),
                    "new_trs": round(c_trs, 4),
                    "rationale_ko": f"Hill 수용체 점유율(φ_dose) 재분배로 환자 전사체 역전 코사인(TRS) 최적화",
                    "modified_herbs": [{"herb_id": x[0], "herb_name": herbs_idx[x[0]]["korean_name"], "grams": x[1], "processing": x[2]} for x in cand_comp],
                }
    if best_dose_mod is not None:
        proposals.append(best_dose_mod)

    proposals.sort(key=lambda x: x["delta_trs"], reverse=True)
    return {
        "base_slug": base_formula["slug"],
        "base_korean_name": base_formula["korean_name"],
        "base_trs": round(base_trs, 4),
        "proposals": proposals[:5],
    }


def synthesize_de_novo_prescription(
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
    target_herb_count: int = 5,
) -> Dict[str, Any]:
    """
    Synthesizes a de novo `군·신·좌·사` personalized multi-herb oral composition (`새로운 약재 자율 구성`)
    via greedy submodular optimization over `TRS_patient` + Dual-Wing convergence + Constitutional safety.
    """
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    gamma_gut = float(z_diff["gamma_gut_patient"])
    org_dem = z_diff["organ_demand"]
    const_meta = z_diff["constitution"]
    caut_set = set(const_meta.get("caution_herbs", []))
    fav_set = set(const_meta.get("favored_herbs", []))
    p_heat = float(z_diff["patient_heat_index"])

    # Exclude toxic/extreme cathartic/mineral herbs from automatic de novo synthesis
    excluded_denovo = {"H73", "H74", "H75", "H76", "H84", "H85", "H86", "H90", "H92", "H93", "H126", "H138", "H141", "H202"} | caut_set

    role_templates = [
        ("군약 (君 · 주병성·주병위 직격)", 15.0),
        ("신약 1 (臣 · 주병기 시너지 확장)", 12.0),
        ("신약 2 (臣 · 겸증·장기귀경 보강)", 9.0),
        ("좌약 (佐 · 양익[장내미생물·전신] 균형조율)", 8.0),
        ("사약 (使 · 약동학 가용화·완급조화)", 5.0),
    ][: max(3, min(6, target_herb_count))]

    chosen: List[Tuple[str, float, str, str]] = []
    chosen_ids: Set[str] = set()

    for step_i, (role_ko, role_g) in enumerate(role_templates):
        best_hid = None
        best_obj = -999.0
        for hid, h_meta in herbs_idx.items():
            if hid in chosen_ids or hid in excluded_denovo:
                continue
            if p_heat > 0.35 and h_meta["thermal_valence"] > 0.45:
                continue
            if p_heat < -0.35 and h_meta["thermal_valence"] < -0.45:
                continue

            trial_comp = [(x[0], x[1], x[2]) for x in chosen] + [(hid, role_g, h_meta["default_processing"])]
            t_vec = _eval_arbitrary_herb_list_fast(trial_comp, herbs_idx)
            t_trs, _ = _score_transcriptomic_reversal(t_vec["s_sys"], t_vec["s_gut"], v_pat, gamma_gut)
            t_org = _score_organ_alignment(t_vec["organ_scores"], org_dem)
            fav_b = 0.035 if hid in fav_set else 0.0
            yak_b = 0.045 if hid in z_diff["yakjing_direct_herbs"] else 0.0
            # Step 3 (좌약) encourages gut-systemic dual convergence; Step 4 (사약) encourages clean ADMET/harmonization
            conv_w = 0.28 if step_i == 3 else 0.14
            clean_w = 0.22 if step_i == 4 else 0.10
            obj = 0.54 * t_trs + 0.20 * t_org + conv_w * float(t_vec["dual_convergence"]) + clean_w * float(t_vec["clean_admet_fraction"]) + fav_b + yak_b
            if obj > best_obj:
                best_obj = obj
                best_hid = hid
        if best_hid is not None:
            chosen_ids.add(best_hid)
            chosen.append((best_hid, role_g, herbs_idx[best_hid]["default_processing"], role_ko))

    final_comp = [(x[0], x[1], x[2]) for x in chosen]
    f_vec = _eval_arbitrary_herb_list_fast(final_comp, herbs_idx)
    f_trs, f_rev = _score_transcriptomic_reversal(f_vec["s_sys"], f_vec["s_gut"], v_pat, gamma_gut)
    f_org = _score_organ_alignment(f_vec["organ_scores"], org_dem)

    return {
        "title_ko": f"[증소×4대축 맞춤 신방] {z_diff['composite_syndrome_ko']} 표적 {len(chosen)}미 자율배오",
        "trs_patient": round(f_trs, 4),
        "organ_alignment": round(f_org, 4),
        "dual_convergence": f_vec["dual_convergence"],
        "clean_admet_fraction": f_vec["clean_admet_fraction"],
        "reversed_genes": f_rev[:10],
        "herbs": [
            {
                "role_ko": role_ko,
                "herb_id": hid,
                "herb_name": herbs_idx[hid]["korean_name"],
                "grams": g,
                "processing": proc,
                "category": herbs_idx[hid]["category"],
                "yakjing_note": herbs_idx[hid]["yakjing_juchi"][:42] if herbs_idx[hid]["yakjing_juchi"] else "전사체·귀경 상보 배오",
            }
            for hid, g, proc, role_ko in chosen
        ],
    }


# ==============================================================================
# 8. Injectable / Pharmacopuncture Feasibility & Biophysical Proposal Engine
# ==============================================================================
# Safe, clinically established pharmacopuncture candidate Materia Medica pool (excluding toxic aconites, minerals, insects, cathartics)
SAFE_PHARMACOPUNCTURE_HERB_POOL: List[str] = [
    "H01", "H02", "H04", "H05", "H06", "H09", "H11", "H14", "H15", "H16",
    "H23", "H24", "H25", "H28", "H39", "H40", "H41", "H44", "H102", "H103",
    "H105", "H111", "H130", "H149", "H154", "H160", "H166", "H167", "H168", "H170", "H171",
]


def evaluate_pharmacopuncture_feasibility_and_proposals(
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Analyzes whether and how Injectable / Pharmacopuncture (`주사제·약침`) proposals can be derived
    from the patient's Zhengsu differentiation, coupling clinical location/nature gating with
    `parenteral_extraction_engine.py` multi-solvent thermodynamics and `MRGPRX2`/hemolysis QSAR.
    """
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    act_locs = z_diff["active_locations"]
    act_nats = z_diff["active_natures"]
    const_meta = z_diff["constitution"]
    caut_set = set(const_meta.get("caution_herbs", []))

    loc_tiers = [ZHENGSU_53_CATALOG[x["id"]]["parenteral_loc_tier"] for x in act_locs]
    has_high_depot_loc = any(t == "local_depot_high" for t in loc_tiers)
    all_luminal_chronic = bool(loc_tiers) and all(t == "oral_luminal_mandatory" for t in loc_tiers)

    nat_fit_scores = [float(ZHENGSU_53_CATALOG[x["id"]]["parenteral_fit"]) for x in act_nats] or [0.0]
    mean_nat_fit = float(np.mean(nat_fit_scores))
    def_idx = float(z_diff["patient_deficiency_index"])
    gamma_gut = float(z_diff["gamma_gut_patient"])

    # 3-Tier Clinical-Biophysical Parenteral Feasibility Decision
    if has_high_depot_loc and mean_nat_fit >= 0.15 and def_idx <= 0.55:
        tier_code = "Tier_A_Recommended"
        tier_badge_ko = "Tier A · 약침·국소 비경구 제안 적합 (High Biophysical Feasibility)"
        recommended_route = "intra_articular_local" if any(x["id"] == "ZS20" for x in act_locs) else "acupoint_pharmacopuncture"
        feasibility_summary_ko = (
            f"병위증소가 국소 표적 구획({', '.join(x['short_ko'] for x in act_locs[:2])})에 위치하고 "
            f"병성증소({', '.join(x['short_ko'] for x in act_nats[:2])})가 국소 신경-면역·미세혈관 데포(f_depot≥1.0) 기전과 직접 부합합니다. "
            "장관 초회통과를 우회하는 1~2미(최대 3미 이하) 정제 약침 설계가 과학적으로 유효합니다."
        )
    elif all_luminal_chronic or (def_idx >= 0.65 and not has_high_depot_loc) or (gamma_gut >= 0.72 and not has_high_depot_loc):
        tier_code = "Tier_C_Oral_Mandatory"
        tier_badge_ko = "Tier C · 약침 단독 부적합 — 경구 탕제 필수 (Oral-Mandatory / Parenteral Unsuitable)"
        recommended_route = "acupoint_pharmacopuncture"
        feasibility_summary_ko = (
            f"핵심 병기가 장관 내강·미생물 생태계(γ_gut={gamma_gut:.2f}) 또는 만성 정허·기음혈허(허실지수={def_idx:+.2f})에 있습니다. "
            "주사·약침 공정(수침법·증류·0.22 μm 제균여과)에서는 장내 유익균의 기질인 고분자 다당류(Tier 3)가 96~99.9% 제거되고 "
            "장내 미생물 β-글루쿠로니다제(gusA) 프로드럭 활성화 경로가 소실되므로 경구 처방이 필수이며, 아래 약침안은 국소 증상 보조 참고용으로만 제한됩니다."
        )
    else:
        tier_code = "Tier_B_Adjunctive"
        tier_badge_ko = "Tier B · 경구 주치료 + 조건부 보조 약침 병용 가능 (Adjunctive Pharmacopuncture)"
        recommended_route = "acupoint_pharmacopuncture"
        feasibility_summary_ko = (
            f"내상 장부 병기({z_diff['composite_syndrome_ko']})가 주축이므로 경구 처방을 주치료로 삼되, "
            "급성 통증·혈어 미세순환 장애·국소 염증 완화를 위해 1~2미 저자극 경혈 약침을 보조 병용할 수 있습니다."
        )

    # Index parenteral intact targets by compound name
    intact_tgt_by_comp: Dict[str, List[Tuple[str, int, float]]] = {}
    for _, cname, _, gsym, _, pval, rsign, _ in PARENTERAL_INTACT_CURATED_TARGETS:
        intact_tgt_by_comp.setdefault(cname.lower(), []).append((gsym.upper(), int(rsign), min(0.95, 0.55 + 0.14 * (float(pval) - 5.5))))

    # Evaluate candidate (1-herb & 2-herb) × extraction methods under real parenteral thermodynamics & safety gates!
    candidate_methods = [
        ("water_alcohol_precip", 70.0, "saline_wfi"),
        ("steam_distillation", 70.0, "saline_wfi"),
        ("supercritical_co2_etoh", 70.0, "cosolvent_micellar"),
        ("ethanol_gradient", 50.0, "saline_wfi"),
    ]

    p_heat = float(z_diff["patient_heat_index"])
    single_herb_evals: List[Dict[str, Any]] = []
    p_pool_cache: Dict[Tuple[str, str, float, str, str], Optional[Dict[str, Any]]] = _ENGINE_MEM_CACHE.setdefault("parenteral_pool", {})

    for hid in SAFE_PHARMACOPUNCTURE_HERB_POOL:
        if hid in caut_set or hid not in herbs_idx:
            continue
        h_meta = herbs_idx[hid]
        if p_heat > 0.38 and h_meta["thermal_valence"] > 0.45:
            continue
        if p_heat < -0.38 and h_meta["thermal_valence"] < -0.45:
            continue

        for m_id, etoh_pct, veh in candidate_methods:
            ckey = (hid, m_id, float(etoh_pct), recommended_route, veh)
            if ckey not in p_pool_cache:
                pcfg = normalize_parenteral_config({
                    "extraction_method": m_id,
                    "ethanol_pct": etoh_pct,
                    "parenteral_subtype": recommended_route,
                    "vehicle": veh,
                    "injection_volume_ml": 1.0,
                    "herb_to_solution_g_per_ml": 0.20,
                })

                retained_comps: List[str] = []
                filtered_comps: List[str] = []
                max_mrgprx2 = 0.0
                max_hemo = 0.0
                max_precip = 0.0
                tot_extracted_mg = 0.0
                parenteral_gene_sig: Dict[str, float] = {}

                for c in h_meta["compounds"]:
                    raw_mg = float(c["base_mg"]) * 0.20
                    ext = compute_compound_extraction_profile(c["smiles"], c["compound_name"], c["structural_class"], raw_mg, pcfg)
                    if ext["filter_status"] != "Retained_Sterile_Injectable":
                        filtered_comps.append(f"{c['compound_name']}({ext['filter_status'].replace('Filtered_', '')})")
                        continue
                    eff_mg = float(ext["extracted_mg"])
                    tot_extracted_mg += eff_mg
                    retained_comps.append(f"{c['compound_name']} ({eff_mg:.2f}mg, 수율 {ext['eta_total'] * 100:.0f}%)")

                    saf = evaluate_parenteral_compound_safety(c["smiles"], c["compound_name"], c["structural_class"], eff_mg, pcfg)
                    max_mrgprx2 = max(max_mrgprx2, float(saf["mrgprx2_anaphylactoid_risk"]))
                    max_hemo = max(max_hemo, float(saf["saponin_hemolysis_risk"]))
                    max_precip = max(max_precip, float(saf["wfi_precipitation_risk"]))

                    eta_w = min(1.0, 0.35 + 1.15 * float(ext["eta_total"]))
                    for gsym, rsign, bprob in intact_tgt_by_comp.get(c["compound_name"].lower(), []):
                        parenteral_gene_sig[gsym] = float(np.clip(parenteral_gene_sig.get(gsym, 0.0) + rsign * bprob * eta_w, -1.2, 1.2))
                    for gsym, sval in h_meta["s_sys"].items():
                        if not ext["is_glycoside"]:
                            parenteral_gene_sig[gsym] = float(np.clip(parenteral_gene_sig.get(gsym, 0.0) + float(sval) * eta_w * 0.85, -1.2, 1.2))

                    is_vol = float(ext["steam_volatility_idx"]) >= 0.08
                    tag_key = "volatile_nociceptor" if is_vol else ("terpene_saponin_trophic" if ext["is_glycoside"] else "phenolic_antioxidant")
                    for r_tag, _, _, _, g_l4, r_sgn, r_conf, _ in PARENTERAL_WING_B_RULES:
                        if r_tag == tag_key:
                            parenteral_gene_sig[g_l4] = float(np.clip(
                                parenteral_gene_sig.get(g_l4, 0.0) + r_sgn * r_conf * 0.32 * eta_w * float(pcfg["f_depot"]),
                                -1.2,
                                1.2,
                            ))

                if not retained_comps or tot_extracted_mg < 0.08 or max(max_mrgprx2, max_hemo, max_precip) >= 0.52:
                    p_pool_cache[ckey] = None
                else:
                    p_pool_cache[ckey] = {
                        "pcfg": pcfg,
                        "retained_comps": retained_comps[:3],
                        "filtered_comps": filtered_comps[:2],
                        "max_mrgprx2": round(max_mrgprx2, 3),
                        "max_hemo": round(max_hemo, 3),
                        "max_precip": round(max_precip, 3),
                        "tot_extracted_mg": round(tot_extracted_mg, 2),
                        "parenteral_gene_sig": parenteral_gene_sig,
                    }

            cached_unit = p_pool_cache[ckey]
            if cached_unit is None:
                continue
            pcfg = cached_unit["pcfg"]
            parenteral_gene_sig = cached_unit["parenteral_gene_sig"]
            max_mrgprx2 = cached_unit["max_mrgprx2"]
            max_hemo = cached_unit["max_hemo"]
            max_precip = cached_unit["max_precip"]
            tot_extracted_mg = cached_unit["tot_extracted_mg"]

            p_trs, p_rev = _score_transcriptomic_reversal(parenteral_gene_sig, {}, v_pat, 0.0)
            if p_trs <= 0.02:
                continue
            safety_margin = 1.0 - 0.55 * max(max_mrgprx2, max_hemo, max_precip)
            rank_score = 0.62 * p_trs + 0.24 * safety_margin + 0.14 * min(1.0, tot_extracted_mg / 3.5)

            single_herb_evals.append({
                "design_type": "단일 약침 (1미 고선택 추출)",
                "herbs_ko": f"{h_meta['korean_name']} 단독",
                "herb_ids": [hid],
                "extraction_method": pcfg["extraction_method"],
                "extraction_label_ko": pcfg["extraction_short_ko"],
                "ethanol_pct": pcfg["ethanol_pct"],
                "route_id": recommended_route,
                "route_label_ko": pcfg["route_short_ko"],
                "vehicle_id": veh,
                "vehicle_label_ko": "HP-β-CD 공용매" if veh == "cosolvent_micellar" else "0.9% NaCl WFI",
                "extracted_active_mg_per_ml": tot_extracted_mg,
                "retained_compounds": cached_unit["retained_comps"],
                "filtered_out": cached_unit["filtered_comps"],
                "trs_parenteral": round(p_trs, 4),
                "reversed_genes": p_rev[:6],
                "mrgprx2_risk": max_mrgprx2,
                "hemolysis_risk": max_hemo,
                "wfi_precip_risk": max_precip,
                "safety_grade": "Clean_Optimal" if max(max_mrgprx2, max_hemo, max_precip) < 0.28 else "Acupoint_IM_Eligible",
                "rank_score": round(rank_score, 4),
                "_gene_sig": parenteral_gene_sig,
            })

    single_herb_evals.sort(key=lambda x: x["rank_score"], reverse=True)

    # Deduplicate best extraction method per single herb, then synthesize top synergistic 2-herb pharmacopuncture pair (same solvent!)
    best_by_herb: Dict[str, Dict[str, Any]] = {}
    for ev in single_herb_evals:
        hid0 = ev["herb_ids"][0]
        if hid0 not in best_by_herb:
            best_by_herb[hid0] = ev

    top_singles = list(best_by_herb.values())[:6]
    pair_candidates: List[Dict[str, Any]] = []
    for i in range(min(4, len(top_singles))):
        for j in range(i + 1, min(5, len(top_singles))):
            a = top_singles[i]
            b = top_singles[j]
            if a["extraction_method"] != b["extraction_method"]:
                continue
            comb_mrg = round(min(0.95, max(a["mrgprx2_risk"], b["mrgprx2_risk"]) + 0.04), 3)
            comb_hem = round(min(0.95, max(a["hemolysis_risk"], b["hemolysis_risk"]) + 0.03), 3)
            comb_prc = round(min(0.95, max(a["wfi_precip_risk"], b["wfi_precip_risk"]) + 0.03), 3)
            if max(comb_mrg, comb_hem, comb_prc) >= 0.50:
                continue
            merged_sig: Dict[str, float] = {}
            for g in set(a["_gene_sig"].keys()) | set(b["_gene_sig"].keys()):
                merged_sig[g] = float(np.clip(0.6 * a["_gene_sig"].get(g, 0.0) + 0.6 * b["_gene_sig"].get(g, 0.0), -1.3, 1.3))
            p_trs, p_rev = _score_transcriptomic_reversal(merged_sig, {}, v_pat, 0.0)
            safety_m = 1.0 - 0.55 * max(comb_mrg, comb_hem, comb_prc)
            r_sc = 0.62 * p_trs + 0.24 * safety_m + 0.14 * min(1.0, (a["extracted_active_mg_per_ml"] + b["extracted_active_mg_per_ml"]) / 4.5)
            pair_candidates.append({
                "design_type": "복합 약침 (2미 동일공법 정제 배오)",
                "herbs_ko": f"{a['herbs_ko'].replace(' 단독', '')} + {b['herbs_ko'].replace(' 단독', '')} (1:1)",
                "herb_ids": a["herb_ids"] + b["herb_ids"],
                "extraction_method": a["extraction_method"],
                "extraction_label_ko": a["extraction_label_ko"],
                "ethanol_pct": a["ethanol_pct"],
                "route_id": a["route_id"],
                "route_label_ko": a["route_label_ko"],
                "vehicle_id": a["vehicle_id"],
                "vehicle_label_ko": a["vehicle_label_ko"],
                "extracted_active_mg_per_ml": round(0.5 * (a["extracted_active_mg_per_ml"] + b["extracted_active_mg_per_ml"]), 2),
                "retained_compounds": (a["retained_compounds"][:2] + b["retained_compounds"][:2]),
                "filtered_out": (a["filtered_out"][:1] + b["filtered_out"][:1]),
                "trs_parenteral": round(p_trs, 4),
                "reversed_genes": p_rev[:7],
                "mrgprx2_risk": comb_mrg,
                "hemolysis_risk": comb_hem,
                "wfi_precip_risk": comb_prc,
                "safety_grade": "Clean_Optimal" if max(comb_mrg, comb_hem, comb_prc) < 0.28 else "Acupoint_IM_Eligible",
                "rank_score": round(r_sc, 4),
            })

    combined_out = []
    for x in top_singles[:4] + sorted(pair_candidates, key=lambda r: r["rank_score"], reverse=True)[:2]:
        cp = {k: v for k, v in x.items() if not k.startswith("_")}
        combined_out.append(cp)
    combined_out.sort(key=lambda r: r["rank_score"], reverse=True)

    return {
        "feasibility_tier": tier_code,
        "feasibility_badge_ko": tier_badge_ko,
        "feasibility_summary_ko": feasibility_summary_ko,
        "scientific_constraints_ko": [
            "① 약재 수 상한(≤2~3미): 다미 탕제를 그대로 주사화하면 용해도 구(Hansen HSP) 불일치에 따른 미세입자 공침전(USP <788>)과 MRGPRX2 비만세포 가성알레르기 위험이 비선형 급증함.",
            "② 장내 프로드럭·프리바이오틱 경로 우회: 0.22 μm 제균여과 및 수침/증류 공정에서 고분자 다당류(Tier 3)는 배제되므로 장-미생물 축(비위허약·장점막 재생)은 반드시 경구 투여로 해결해야 함.",
            "③ 공법-성분 열역학 정합: 휘발성 정유·페닐프로파노이드(계지·당귀·천궁·곽향)는 수증기 증류 또는 초임계 CO₂+EtOH, 수용성 배당체·페놀산(단삼·작약·황금·삼칠)은 수침법(80% EtOH 침전) 또는 50% EtOH 정제가 필수임.",
        ],
        "proposals": combined_out[:5],
    }


# ==============================================================================
# 9. Unified Public Entry Points for FastAPI WebApp & CLI
# ==============================================================================
def get_zhengsu_studio_schema(project_root: Path) -> Dict[str, Any]:
    """Returns symptom scale grouped by domain, constitutions, presets, 10 Guoyi Dashi roster, and DB stats."""
    idx = _build_or_load_mechanistic_index(project_root)
    by_domain: Dict[str, List[Dict[str, Any]]] = {}
    for s in CLINICAL_SYMPTOM_SCALE:
        by_domain.setdefault(s["domain"], []).append({
            "code": s["code"],
            "label_ko": s["label_ko"],
            "keywords": s["keywords"],
        })
    trad_counts: Dict[str, int] = {}
    for f in idx["formulas"]:
        t = f["tradition"]
        trad_counts[t] = trad_counts.get(t, 0) + 1

    return {
        "total_formulas": len(idx["formulas"]),
        "total_herbs": len(idx["herbs"]),
        "total_zhengsu": len(ZHENGSU_53_CATALOG),
        "total_symptoms_scale": len(CLINICAL_SYMPTOM_SCALE),
        "tradition_counts": trad_counts,
        "symptom_domains": [{"domain": d, "items": items} for d, items in by_domain.items()],
        "constitutions": list(CONSTITUTION_CATALOG.values()),
        "presets": CLINICAL_PRESET_CASES,
        "guoyi_dashi_10_roster": GUOYI_DASHI_10_ROSTER,
    }


def run_zhengsu_quad_axis_inference(
    project_root: Path,
    symptom_inputs: List[Dict[str, Any]],
    constitution_id: str = "neutral",
    free_text: str = "",
    tradition_filter: str = "all",
    top_n: int = 12,
) -> Dict[str, Any]:
    """End-to-end probabilistic Zhengsu × Quad-Axis inference for Oral & Pharmacopuncture modes."""
    mech_index = _build_or_load_mechanistic_index(project_root)
    z_diff = compute_zhengsu_differentiation(symptom_inputs, constitution_id=constitution_id, free_text=free_text)
    ranked_oral = rank_oral_prescriptions(z_diff, mech_index, tradition_filter=tradition_filter, top_n=top_n)

    top_modifications = (
        optimize_within_formula_modifications(ranked_oral[0], z_diff, mech_index)
        if ranked_oral
        else {"base_slug": "", "base_korean_name": "", "base_trs": 0.0, "proposals": []}
    )
    de_novo = synthesize_de_novo_prescription(z_diff, mech_index, target_herb_count=5)
    pharmacopuncture = evaluate_pharmacopuncture_feasibility_and_proposals(z_diff, mech_index)

    return {
        "differentiation": z_diff,
        "oral_ranked_prescriptions": ranked_oral,
        "oral_within_formula_modifications": top_modifications,
        "oral_de_novo_synthesis": de_novo,
        "pharmacopuncture_analysis": pharmacopuncture,
        "catalog_scope": {
            "total_evaluated_formulas": len(mech_index["formulas"]),
            "tradition_filter": tradition_filter,
        },
    }
