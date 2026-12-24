"""
Quad-Layer Tripartite Mechanistic Inference Graph (QTMIG) × NP Quad-Axis Transcriptomic & Systems Pharmacology Engine
(`zhengsu_quad_axis_engine.py` — v5.0).

Harmonizes the Tri-Layer Bipartite Bayesian Network (`TBBN: Observable Clinical Phenotype Vector [CPV] -> Latent Pathophysiological
Factors [LPF] -> Composite Pathophysiological Endotype [CPE]`, 53 LPFs = 20 `Anatomical Compartment Factors [ACF]` + 33
`Pathophysiological Perturbation Factors [PPF]`, Signed Log-Likelihood & Specificity Cross-Calibration [`SLL-SCC`], and
Adaptive Sparsity Thresholding [`AST`, L0 <= 8]) with the **NP Quad-Axis Workstation**:

  1. Quad-Layer Tripartite Mechanistic Inference Graph (`QTMIG`: `CPV + Constitutional Prior -> 53 LPF -> Organ & Transcriptomic Demand -> Formulation`):
     - 20 Anatomical Compartment Factors (`ACF: ZS01..ZS20`) -> Stage 8 6-Organ Tropism Atlas + Anatomical Compartment Gut-Wing Gating (`gamma_gut`)
       + Parenteral Local-Depot Targetability Classification.
     - 33 Pathophysiological Perturbation Factors (`PPF: ZS21..ZS53`) -> Stage 9 Signed Host-Gene Pathological Perturbation Signature (`v_patient`, + overexpressed
       disease drivers to suppress, - depleted protective hubs to restore) + Thermal/Deficiency-Excess Vector.
     - Constitutional Priors (`Sasang 4 Types` + `9-Type Constitutional Phenotypes`) -> Baseline LPF Prior Shift + Herb-Constitution Safety Gate (`Phi_const`).
     - Yoshimasu Todo's *Yakjing* (`《약징》 주치·방치`) Somatic/Abdominal Sign Direct Herb-Occupancy Coupling.

  2. Fast Cached Vectorized Quad-Axis Mechanistic Evaluator (890 Prescriptions × 232 Materia Medica/Biologics × 151 Compounds):
     - Evaluates Stage 1 RDKit SMIRKS gut metabolism/ADME, Stage 2 calibrated targets, Stage 3 MASI/gutMGene signed propagation,
       Stage 4 Dual-Wing Noisy-OR & Harmonic Convergence, Stage 8 6-organ tropism & clean ADMET, and Stage 9 k-herb null-standardized
       patient transcriptome cosine reversal (`TRS_patient`, `Z_spec`) in <50 ms.

  3. Probabilistic Oral & Route-Separated Parenteral Outputs:
     - [Oral Mode A] Ranked Posterior Probability over all 890 Prescriptions + 4-Lineage Consensus Matrix (`shanghan / sasang / wenbing / modern_clinical`).
     - [Oral Mode B] Within-Prescription Herb Addition (`+가미`), Removal (`-거제`), and Hill Dose-Occupancy Gram-Ratio Optimization (`Δg`).
     - [Oral Mode C] De Novo Personalized Multi-Herb Synthesis (`5-Herb QTMIG De Novo Synthesis`).
     - [Injectable / Pharmacopuncture Mode D] 3-Tier Clinical-Biophysical Parenteral Feasibility Classifier (`Tier A / Tier B / Tier C`) +
       Prescription-Independent Botanical Single-Herb (`1미`) & Few-Herb (`2~3미`) Multi-Solvent Extractions + Route-Separated Purified
       Venom Peptide & Mammalian Animal-Cell/ECM Biologics (`UniProt Tox-Prot / VenomKB v2.0 / DBAASP v3 / THPdb2 / MatrisomeDB 2.0`).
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
from wenbing_master_formulas_catalog import MODERN_CLINICAL_10_ROSTER
from animal_venom_cell_db import (
    ANIMAL_VENOM_CELL_DB_REGISTRY,
    ORAL_ONLY_ANIMAL_HERB_IDS,
    PARENTERAL_BIOLOGIC_SPECS,
    PARENTERAL_ONLY_BIOLOGIC_HERB_IDS,
)
from human_organoid_transcriptome_registry import (
    load_organoid_transcriptome_corpus,
    match_organoid_transcriptome_evidence,
)
from clinical_intake_questionnaire import (
    compile_intake_questionnaire,
    get_clinical_intake_schema,
)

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

    # --- Domain 11: 현대 전문임상 장기병기 · 신경혈관 · 조직지표 표현형 (Modern Specialized Organ Pathology, Neurovascular & Clinical Biomarkers) ---
    {"code": "S072", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "만성 두중·뇌혈류 저하성 두통·인지피로 (Cerebrovascular Hypoperfusion Headache & Cognitive Fatigue)", "keywords": ["후두통", "두중", "뇌피로", "브레인포그", "머리가 무겁"], "weights": {"ZS01": 44, "ZS19": 32, "ZS34": 32, "ZS30": 26, "ZS32": 22}},
    {"code": "S073", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "안면·악안면 근막동통 및 삼차·안면신경 분지 과민 (Craniofacial Myofascial & Trigeminal Sensitivity)", "keywords": ["안면통", "삼차신경", "측두통", "저작통"], "weights": {"ZS20": 36, "ZS19": 38, "ZS05": 24, "ZS32": 28, "ZS34": 26}},
    {"code": "S074", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "체위성·회전성 현훈 및 이명·자율신경 불균형 (Vestibular-Autonomic Vertigo & Tinnitus)", "keywords": ["현훈", "어지럼증", "이명", "자율신경실조"], "weights": {"ZS01": 40, "ZS05": 30, "ZS19": 28, "ZS51": 32, "ZS30": 30}},
    {"code": "S075", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "요천추 신경근 방사통 및 만성 완비 관절변형통 (Lumbosacral Radiculopathy & Refractory Bi-Arthralgia)", "keywords": ["좌골신경통", "방사통", "완비", "류마티스 관절", "척추통"], "weights": {"ZS20": 46, "ZS19": 42, "ZS06": 24, "ZS34": 38, "ZS22": 24}},
    {"code": "S076", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "흉곽·배부 결림 및 호흡연동 흉협 긴장통 (Thoracic-Dorsal Oppression & Pleuritic Tension)", "keywords": ["등통증", "배부통", "숨쉴때 결림", "흉배통"], "weights": {"ZS14": 38, "ZS20": 34, "ZS05": 24, "ZS32": 34, "ZS34": 24}},
    {"code": "S077", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "말초 신경병증성 작열통·전격통·감각저하 (Peripheral Neuropathic Burning / Allodynia)", "keywords": ["신경병증", "당뇨신경병증", "화끈거림", "전격통", "시리고 저림"], "weights": {"ZS19": 48, "ZS34": 40, "ZS47": 24, "ZS22": 22}},
    {"code": "S078", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "[체질·자율신경] 발한 후 기력탈진·오한 악화 (Post-Diaphoresis Autonomic Exhaustion)", "keywords": ["땀흘리면 지침", "자한탈진", "소음한출"], "weights": {"ZS16": 28, "ZS39": 40, "ZS41": 38, "ZS44": 30, "ZS24": -22}},
    {"code": "S079", "domain": "현대 장기병기·신경혈관·임상지표", "label_ko": "[내시경·조직지표] 점막 위축·장상피화생·미란성 궤양 확인 (Endoscopic Mucosal Atrophy / IM)", "keywords": ["내시경 위축", "장상피화생 확진", "미란성위염", "조직검사"], "weights": {"ZS07": 48, "ZS34": 34, "ZS28": 32, "ZS53": 36, "ZS47": 24}},

    # --- Domain 12: 사상 체형 · 소증(素證) 정밀 설문 (KS-15 / SSCQ-P / QSCC II / 동의수세보원 소증) ---
    {"code": "S080", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·체형계측] 흉곽·견갑 상체 발달 우세 및 상부 열감 (Upper-Thoracic Somatotype Dominance)", "keywords": ["상체발달", "어깨넓음", "흉곽발달", "골반좁음"], "weights": {"ZS14": 30, "ZS07": 22, "ZS24": 24, "ZS38": 20}, "const_hints": {"sasang_soyang": 2.2, "sasang_taeyang": 1.8, "sasang_soeum": -1.5}},
    {"code": "S081", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·체형계측] 복부·요위 비만 경향 및 골격 장대함 (Abdominal-Waist Dominance & High BMI)", "keywords": ["복부비만", "허리굵음", "체격장대", "체중증가"], "weights": {"ZS04": 24, "ZS05": 24, "ZS28": 32, "ZS29": 32}, "const_hints": {"sasang_taeeum": 2.6, "wangqi_tanshi": 2.2, "sasang_soeum": -1.8}},
    {"code": "S082", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·체형계측] 체격 세장·소식 경향 및 기초 체력 예비력 저하 (Slender Hyposthenic Somatotype)", "keywords": ["마른체형", "저체중", "체격왜소", "기초체력약함"], "weights": {"ZS04": 28, "ZS39": 34, "ZS43": 24, "ZS44": 22}, "const_hints": {"sasang_soeum": 2.5, "wangqi_qixu": 1.9, "sasang_taeeum": -1.8}},
    {"code": "S083", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·한출소증] 평소 땀 배출 원활 및 발한 후 신체 개운함·쾌적감 (Refreshing Post-Perspiration Response)", "keywords": ["땀나면 개운", "운동후 상쾌", "태음한출"], "weights": {"ZS05": 22, "ZS18": 20, "ZS28": 22, "ZS24": 18, "ZS41": -24}, "const_hints": {"sasang_taeeum": 2.8, "sasang_soeum": -2.2}},
    {"code": "S084", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·한출소증] 두면부·흉격 국소 다한 및 조급·상열감 (Cranio-Thoracic Focal Hyperhidrosis & Agitation)", "keywords": ["머리땀", "얼굴땀", "가슴열감", "조급함"], "weights": {"ZS14": 30, "ZS07": 26, "ZS24": 34, "ZS38": 24, "ZS44": -20}, "const_hints": {"sasang_soyang": 2.4, "wangqi_shire": 1.5}},
    {"code": "S085", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·음수소증] 사계절 온수·미온수 선호 및 냉수 섭취 시 복통·설사 (Warm-Water Preference & Cold Intolerance)", "keywords": ["따뜻한물 선호", "찬물배탈", "냉수설사", "속이참"], "weights": {"ZS04": 36, "ZS07": 32, "ZS22": 36, "ZS44": 34, "ZS24": -26}, "const_hints": {"sasang_soeum": 2.7, "wangqi_yangxu": 2.4, "sasang_soyang": -2.0}},
    {"code": "S086", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·소화소증] 식사 속도 빠름·식욕 왕성 및 공복 시 위산 조잡감 (Rapid Eating & Strong Gastric Appetite)", "keywords": ["식사빠름", "식욕왕성", "공복속쓰림", "소화잘됨"], "weights": {"ZS07": 34, "ZS24": 28, "ZS37": 20, "ZS39": -16}, "const_hints": {"sasang_soyang": 2.2, "sasang_taeeum": 1.4, "sasang_soeum": -2.0}},
    {"code": "S087", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·소화소증] 소식·조기 포만감 및 밀가루·지방식 후 명치 정체 (Early Satiety & Rich-Food Dyspepsia)", "keywords": ["조기포만감", "밀가루소화불량", "소식가", "위무력"], "weights": {"ZS04": 40, "ZS07": 36, "ZS39": 34, "ZS32": 22}, "const_hints": {"sasang_soeum": 2.5, "wangqi_qixu": 1.8}},
    {"code": "S088", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·대변소증] 2~3일 1회 배변이나 복만·불쾌감 없는 완만 배변 (Non-Distressing Infrequent Stool)", "keywords": ["무불편 변비", "이삼일배변", "소음배변"], "weights": {"ZS10": 22, "ZS04": 24, "ZS39": 26, "ZS44": 22, "ZS24": -20}, "const_hints": {"sasang_soeum": 2.1}},
    {"code": "S089", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·대변소증] 변의 시 참기 힘든 급박감 또는 하루만 못 봐도 흉격 답답함 (Defecation Urgency or Thoracic Oppression on Retention)", "keywords": ["변의급박", "변비시 가슴답답", "소양대변"], "weights": {"ZS10": 34, "ZS14": 26, "ZS07": 24, "ZS24": 30}, "const_hints": {"sasang_soyang": 2.5}},
    {"code": "S090", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·대변소증] 배변 후 잔변감·무른 점액변 및 복부 중압감 (Incomplete Sticky Stool & Abdominal Heaviness)", "keywords": ["잔변감", "배변불상쾌", "점액무른변"], "weights": {"ZS10": 38, "ZS04": 28, "ZS28": 38, "ZS24": 20}, "const_hints": {"sasang_taeeum": 2.0, "wangqi_shire": 2.2}},
    {"code": "S091", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·소변소증] 야간뇨 2회 이상 및 하복 냉감 동반 청장뇨 (Nocturia ≥2x with Pale Copious Urine)", "keywords": ["야간뇨", "밤소변", "소변맑고많음", "빈뇨냉증"], "weights": {"ZS06": 40, "ZS11": 34, "ZS44": 38, "ZS41": 28, "ZS24": -22}, "const_hints": {"wangqi_yangxu": 2.2, "sasang_soeum": 1.6}},
    {"code": "S092", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·수면성정] 입면 지연·작은 소음에도 쉽게 깨는 예민 천면 (Hypervigilant Light Sleep & Latency)", "keywords": ["잠들기어려움", "예민수면", "작은소리에깸", "천면"], "weights": {"ZS01": 38, "ZS02": 28, "ZS08": 24, "ZS43": 24, "ZS47": 24}, "const_hints": {"sasang_soeum": 1.5, "wangqi_qiyu": 1.8}},
    {"code": "S093", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·상초표징] 배부·목덜미 열감 및 갑작스러운 하지 힘빠짐·구역 경향 (Dorsal Heat & Sudden Lower-Limb Weakness)", "keywords": ["등열감", "다리힘빠짐", "해역", "열격구역"], "weights": {"ZS14": 32, "ZS05": 28, "ZS20": 26, "ZS27": 28, "ZS47": 28}, "const_hints": {"sasang_taeyang": 3.0, "sasang_soyang": 1.2}},
    {"code": "S094", "domain": "사상 체형·소증(KS-15·QSCC)", "label_ko": "[사상·자율신경] 정신 긴장 시 심계·손발 축축한 냉한 및 위장 운동 정지 (Stress-Induced Clammy Cold Hands & Gastric Stasis)", "keywords": ["긴장시소화불량", "손발찬땀", "신경성위장"], "weights": {"ZS04": 30, "ZS05": 30, "ZS02": 24, "ZS32": 36, "ZS22": 22}, "const_hints": {"sasang_soeum": 2.0, "wangqi_qiyu": 2.2}},

    # --- Domain 13: 상한 · 금궤 육경 · 복진(腹診) · 수독 · 어혈 정밀 문진 (Classical Shanghan-Jingui Fukushin & Pattern Scale) ---
    {"code": "S095", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·영위불화] 유한오풍·피부 축축한 미한 지속 및 발한 후에도 오풍 미해소 (Perspiring Wind-Aversion · 계지탕증)", "keywords": ["유한오풍", "식은땀오풍", "계지탕증"], "weights": {"ZS16": 42, "ZS21": 30, "ZS41": 26, "ZS22": 20}, "yakjing_herbs": ["H25", "H16"]},
    {"code": "S096", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·수역지표] 갈증으로 물을 마시나 마신 직후 위 정체·구토(수역) 및 소변불리 (Water-Regurgitation Thirst & Oliguria · 오령산증)", "keywords": ["수역", "물마시면토함", "오령산증", "갈증과 소변불리"], "weights": {"ZS11": 42, "ZS07": 32, "ZS31": 46, "ZS30": 38}, "yakjing_herbs": ["H37", "H33", "H12", "H25"]},
    {"code": "S097", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·복진] 배꼽 아래 하복부 연약·감각둔마(소복불인) 및 야간 빈뇨 (Infra-Umbilical Hypotonia & Numbness · 팔미환 복진)", "keywords": ["소복불인", "제하무력", "아랫배힘없음", "팔미환복증"], "weights": {"ZS06": 46, "ZS15": 36, "ZS44": 42, "ZS50": 30}, "yakjing_herbs": ["H20", "H47", "H25"]},
    {"code": "S098", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·복진] 하복부 팽만·압통이 뚜렷하나 소변은 정상으로 시원함(소변자리·축혈) (Lower-Abdominal Fullness with Normal Diuresis · 축혈 감별)", "keywords": ["소변자리", "축혈증", "하복압통소변정상", "저당탕증"], "weights": {"ZS15": 44, "ZS12": 30, "ZS34": 48, "ZS31": -24}, "yakjing_herbs": ["H57", "H31", "H169"]},
    {"code": "S099", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·복진] 양측 늑골하~명치 단단한 저항압통(심하급만)과 변비·구토 동반 (Severe Costal-Epigastric Hardness & Constipation · 대시호탕 복진)", "keywords": ["심하급만", "대시호탕복증", "명치단단변비"], "weights": {"ZS08": 38, "ZS05": 34, "ZS07": 34, "ZS10": 30, "ZS24": 34, "ZS32": 34}, "yakjing_herbs": ["H23", "H31", "H111", "H01"]},
    {"code": "S100", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·복진] 복벽이 얇고 차가우며 장 연동 파동이 촉지되고 복통(복피박·장연동 항진) (Thin Cold Abdominal Wall with Visible Peristalsis · 대건중탕 복진)", "keywords": ["장연동항진", "대건중탕복증", "배가얇고차며통증"], "weights": {"ZS04": 42, "ZS09": 36, "ZS22": 44, "ZS44": 36}, "yakjing_herbs": ["H30", "H11"]},
    {"code": "S101", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·복진] 배꼽 주위 복부 대동맥 박동 항진 촉지 및 이경·수면 각성 (Palpable Para-Umbilical Aortic Pulsation · 용골모려제 복진)", "keywords": ["복부동계", "배꼽박동", "용골모려증", "잘놀람"], "weights": {"ZS01": 36, "ZS02": 36, "ZS05": 26, "ZS38": 30, "ZS46": 28}, "yakjing_herbs": ["H70", "H71", "H25", "H33"]},
    {"code": "S102", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·수음] 기립 시 아찔한 현훈(기립성 어지럼) 및 신체가 흔들리는 균형감 저하 (Orthostatic Vertigo & Postural Unsteadiness · 영계출감/진무탕 지표)", "keywords": ["기립성현훈", "일어설때어지럼", "몸이흔들림", "영계출감탕증", "진무탕증"], "weights": {"ZS01": 34, "ZS04": 32, "ZS06": 28, "ZS30": 46, "ZS44": 28}, "yakjing_herbs": ["H33", "H12", "H25", "H47"]},
    {"code": "S103", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·궐역감별] 손발 끝만 차가우나 흉협은 답답하고 복직근이 긴장됨(기울 사역) (Autonomic Distal Coldness with Costal-Rectus Tension · 사역산 감별)", "keywords": ["기울사역", "손발만차고답답", "사역산복증"], "weights": {"ZS05": 38, "ZS14": 26, "ZS32": 46, "ZS44": -18}, "yakjing_herbs": ["H23", "H16", "H111"]},
    {"code": "S104", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·기역해수] 발작적으로 치밀어 오르는 경련성 마른기침·인후 건조불리 (Paroxysmal Spasmodic Dry Cough · 맥문동탕 지표)", "keywords": ["발작성마른기침", "기역해수", "맥문동탕증", "목이칼칼기침"], "weights": {"ZS03": 44, "ZS07": 28, "ZS27": 38, "ZS47": 36, "ZS48": 30}, "yakjing_herbs": ["H61", "H32", "H11"]},
    {"code": "S105", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·허번] 흉격 중앙이 타듯 답답해 잠 못 이루나 복부 경만은 없음(흉중오뇌) (Retrosternal Restless Vexation without Abdominal Hardness · 치자시탕 지표)", "keywords": ["흉중오뇌", "가슴답답불면", "치자시탕증"], "weights": {"ZS14": 42, "ZS02": 30, "ZS24": 36, "ZS32": 18}, "yakjing_herbs": ["H03"]},
    {"code": "S106", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[금궤·풍습] 비·습한 날씨에 악화되는 다발 관절 부종·몸 무거움·다한 (Weather-Sensitive Edematous Polyarthralgia · 방기황기탕 지표)", "keywords": ["비오면관절통", "물살부종관절", "방기황기탕증"], "weights": {"ZS20": 42, "ZS18": 28, "ZS28": 40, "ZS31": 32, "ZS39": 30}, "yakjing_herbs": ["H14", "H12"]},
    {"code": "S107", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·건중] 과로·공복 시 복직근 당김 복통이 온열 찜질·단맛 섭취로 완화됨 (Crampy Abdominal Pain Relieved by Warmth · 소건중탕 지표)", "keywords": ["따뜻하면복통완화", "소건중탕증", "허로복통"], "weights": {"ZS04": 40, "ZS07": 28, "ZS39": 34, "ZS43": 32, "ZS22": 28}, "yakjing_herbs": ["H16", "H25", "H13"]},
    {"code": "S108", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·사심] 명치 막힘(심하비)과 꾸르륵거리는 장명(복중뇌명)·설사 동시 발현 (Epigastric Stuffiness with Borborygmi & Diarrhea · 사심탕 지표)", "keywords": ["복중뇌명", "배에서꾸르륵설사", "반하사심탕증", "생강사심탕증"], "weights": {"ZS07": 40, "ZS09": 32, "ZS10": 28, "ZS28": 34, "ZS24": 22, "ZS22": 20}, "yakjing_herbs": ["H32", "H02", "H01", "H30"]},
    {"code": "S109", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[금궤·담음] 등 한가운데가 손바닥 크기만큼 시리고 차가움(배한여장대) (Palm-Sized Interscapular Coldness · 한음 지표)", "keywords": ["등이시림", "배한여장대", "날개뼈사이시림"], "weights": {"ZS14": 32, "ZS03": 26, "ZS30": 44, "ZS22": 36, "ZS44": 30}, "yakjing_herbs": ["H30", "H47", "H33"]},
    {"code": "S110", "domain": "상한·금궤 육경·복진·수독", "label_ko": "[상한·혈실] 월경 시작·종료 시점마다 감기양 한열왕래·흉협 불편 반복(열입혈실) (Catamenial Fever-Chills & Costal Discomfort · 소시호탕 혈실 지표)", "keywords": ["생리때감기", "열입혈실", "월경한열왕래"], "weights": {"ZS12": 40, "ZS17": 40, "ZS05": 32, "ZS24": 24}, "yakjing_herbs": ["H23", "H01"]},

    # --- Domain 14: 온병 점막열증 · 위기영혈 정밀 문진 (Wenbing Four-Level, Triple-Burner & Mucosal Damp-Heat Scale) ---
    {"code": "S111", "domain": "온병 점막열증·위기영혈", "label_ko": "[온병·습온] 끈적한 땀이 나도 발열·신체 중압감이 전혀 풀리지 않음 (Sticky Non-Relieving Sweat & Heaviness · 삼인탕/감로소독단 지표)", "keywords": ["끈적한땀", "땀나도열안내림", "습온발한"], "weights": {"ZS04": 30, "ZS14": 24, "ZS28": 46, "ZS24": 28}},
    {"code": "S112", "domain": "온병 점막열증·위기영혈", "label_ko": "[온병·영혈분] 야간 구건이 심하나 물로 입만 헹구고 삼키지 않음(수수불욕연) (Mouth-Rinsing without Swallowing · 영혈분 어열 특이 지표)", "keywords": ["수수불욕연", "입만축임", "영혈어열"], "weights": {"ZS02": 26, "ZS12": 22, "ZS25": 42, "ZS34": 44, "ZS47": 24}},
    {"code": "S113", "domain": "온병 점막열증·위기영혈", "label_ko": "[온병·점막] 구강·설첨 반복성 아프타 궤양·미란 및 작열통 (Recurrent Painful Oral/Lingual Aphthous Ulceration)", "keywords": ["구내염", "혀궤양", "구설생창", "입안헐음"], "weights": {"ZS02": 36, "ZS07": 32, "ZS09": 24, "ZS24": 38, "ZS47": 24}},

    # --- Domain 15: 현대 9종체질(CCMQ) · 10대 전문임상 분과 정밀 문진 (Modern 9-Type CCMQ & 10-Specialty Clinical Scales) ---
    {"code": "S114", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[9종체질·담습] 안면·두피 피지 과다, 상검 미세 부종 및 인후 점담 상시 정체 (Facial Seborrhea, Eyelid Puffiness & Phlegm · CCMQ 담습형)", "keywords": ["얼굴기름", "피지과다", "가래상시", "담습체질"], "weights": {"ZS04": 28, "ZS18": 22, "ZS29": 44, "ZS28": 34}, "const_hints": {"wangqi_tanshi": 2.8, "sasang_taeeum": 1.4}},
    {"code": "S115", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[9종체질·습열] 화농성 여드름·모낭염 반복, 구취 및 회음/외음부 습열 소양 (Recurrent Acneiform Folliculitis, Halitosis & Perineal Damp-Heat · CCMQ 습열형)", "keywords": ["화농성여드름", "모낭염", "음낭습진", "습열체질"], "weights": {"ZS18": 34, "ZS15": 26, "ZS05": 22, "ZS28": 40, "ZS24": 36}, "const_hints": {"wangqi_shire": 2.8, "sasang_soyang": 1.2}},
    {"code": "S116", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[9종체질·혈어] 가벼운 충격에도 쉽게 멍이 들며 안색·입술·안주위 색소 침착 (Easy Bruising, Periorbital Darkening & Dusky Lips · CCMQ 혈어형)", "keywords": ["멍이잘듦", "입술검푸름", "다크서클어혈", "혈어체질"], "weights": {"ZS18": 24, "ZS19": 28, "ZS34": 48}, "const_hints": {"wangqi_xueyu": 2.9}},
    {"code": "S117", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[9종체질·과민] 꽃가루·음식·약물·온도차에 즉각 비염·천명·묘기증 발현 (Multi-Trigger Atopic & Dermographic Hypersensitivity · CCMQ 특품형)", "keywords": ["피부묘기증", "약물알레르기", "꽃가루알레르기", "과민체질"], "weights": {"ZS03": 32, "ZS18": 34, "ZS21": 40, "ZS41": 28}, "const_hints": {"wangqi_tebing": 3.0}},
    {"code": "S118", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[소화기·탁독] 대변이 변기에 끈적하게 달라붙고 악취·심한 구취 및 황후니태 동반 (Toilet-Adherent Foul Sticky Stool & Halitosis · 소화기 탁독 핵심)", "keywords": ["변기에붙는변", "끈적한대변", "심한구취", "탁독"], "weights": {"ZS07": 34, "ZS10": 38, "ZS28": 42, "ZS53": 38, "ZS24": 26}, "const_hints": {"wangqi_shire": 1.8}},
    {"code": "S119", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[소화기·역류] 만성 인후두 역류 작열감·쓴물 역류 및 내시경 담즙역류/바렛점막 소견 (Chronic Laryngopharyngeal Acid/Bile Reflux & Mucosal Erosion)", "keywords": ["역류성인후두염", "담즙역류", "쓴물역류", "식도염"], "weights": {"ZS07": 44, "ZS08": 34, "ZS14": 24, "ZS24": 30, "ZS32": 28, "ZS53": 24}},
    {"code": "S120", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[간담·대사] 우상복부 둔통·지방간/간효소(ALT·GGT) 상승 및 식후 극심한 피로 (Hepatic Steatosis, Elevated Transaminases & RUQ Heaviness)", "keywords": ["지방간", "간수치상승", "우상복부불편", "담즙정체"], "weights": {"ZS05": 46, "ZS08": 32, "ZS28": 34, "ZS29": 34, "ZS34": 22}, "const_hints": {"sasang_taeeum": 1.6, "wangqi_tanshi": 1.8}},
    {"code": "S121", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[신장·사구체] 오래 꺼지지 않는 미세 거품뇨 지속, 아침 눈꺼풀 부종 및 요부 산통 (Persistent Fine Foamy Urine & Morning Periorbital Edema · 신병 혈어탁독)", "keywords": ["거품뇨", "아침눈부종", "사구체염", "신기능저하"], "weights": {"ZS06": 48, "ZS11": 28, "ZS31": 34, "ZS34": 38, "ZS39": 28, "ZS53": 28}},
    {"code": "S122", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[대사·요산] 혈청 요산 상승·통풍 관절 발작력 및 고퓨린 식후 관절 열감 (Hyperuricemia & Urate Crystal Joint Flare)", "keywords": ["고요산혈증", "요산수치", "통풍발작", "엄지발가락부종"], "weights": {"ZS05": 30, "ZS06": 32, "ZS20": 40, "ZS28": 38, "ZS24": 30, "ZS34": 26}},
    {"code": "S123", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[당뇨·미세혈관] 당화혈색소(HbA1c) 상승, 식후 심한 졸음 및 시야 침침함·망막 미세혈관 변화 (Glycemic Dysregulation & Retinal/Microvascular Stasis)", "keywords": ["당화혈색소", "당뇨망막", "식후급격한졸음", "혈당상승"], "weights": {"ZS04": 34, "ZS06": 36, "ZS05": 24, "ZS47": 34, "ZS39": 30, "ZS34": 38}},
    {"code": "S124", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[당뇨·신경장관] 발바닥 모래 밟는 듯한 이상감각 또는 당뇨성 변비·설사 교대 (Plantar Foreign-Body Neuropathy or Autonomic Enteropathy)", "keywords": ["발바닥감각이상", "모래밟는느낌", "당뇨자율신경"], "weights": {"ZS19": 44, "ZS10": 28, "ZS06": 30, "ZS34": 38, "ZS43": 26, "ZS44": 24}},
    {"code": "S125", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[생식주기·경후기] 월경 직후(난포기) 현훈·건조·극심한 피로 및 내막 회복 지연 (Post-Menstrual Follicular Yin-Blood Depletion · 생식주기 경후기)", "keywords": ["생리후어지럼", "생리후피로", "내막얇음", "난포기건조"], "weights": {"ZS12": 44, "ZS06": 38, "ZS43": 38, "ZS47": 36, "ZS50": 32}},
    {"code": "S126", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[생식주기·배란기] 배란기 경관점액 감소 또는 배란통·배란기 소량 출혈 (Ovulatory Mucus Deficiency or Mittelschmerz Spotting · 생식주기 배란기)", "keywords": ["배란통", "배란혈", "배란점액부족"], "weights": {"ZS12": 46, "ZS05": 30, "ZS06": 32, "ZS34": 30, "ZS32": 28}},
    {"code": "S127", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[생식주기·경전기] 월경 1주 전 유방 팽창통·하복 냉감/부종 및 기초체온 황체기 불안정 (Luteal Mastalgia, Edema & Thermal Instability · 생식주기 경전기)", "keywords": ["황체기부종", "생리전유방통", "생리전하복냉", "황체기불안"], "weights": {"ZS12": 42, "ZS05": 36, "ZS02": 22, "ZS32": 38, "ZS44": 24, "ZS31": 22}, "const_hints": {"wangqi_qiyu": 1.8}},
    {"code": "S128", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[생식·경부점막] 만성 대하·골반 울혈통 또는 자궁경부 점막 이형성/HPV 지속 감염 관리 (Cervical Mucosal Dysplasia / Persistent HPV & Pelvic Stasis-Toxin)", "keywords": ["자궁경부이형성", "HPV", "자궁경부염", "만성대하", "골반울혈"], "weights": {"ZS12": 48, "ZS15": 36, "ZS28": 32, "ZS34": 36, "ZS53": 42, "ZS23": 20}},
    {"code": "S129", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[관절·완비] 기상 후 30분 이상 수지·관절 조조강직 및 대칭성 활막 부종 (Morning Joint Stiffness ≥30 min & Symmetric Synovitis)", "keywords": ["조조강직", "손가락강직", "활막부종", "류마티스강직"], "weights": {"ZS20": 48, "ZS19": 36, "ZS28": 34, "ZS29": 30, "ZS34": 36, "ZS53": 26}},
    {"code": "S130", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[관절·척추] 야간·안정 시 악화되고 활동 후 완화되는 척추·천장관절 강직통 (Nocturnal/Rest Inflammatory Axial Spine Stiffness)", "keywords": ["새벽허리강직", "천장관절통", "강직성척추", "움직이면완화"], "weights": {"ZS20": 46, "ZS06": 36, "ZS19": 34, "ZS34": 36, "ZS22": 26}},
    {"code": "S131", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[뇌신경·혈관] 머리에 무거운 모자를 쓴 듯한 두중혼몽·기억저하 및 뇌혈류 저하 (Helmet-Like Cephalic Heaviness, Brain Fog & Cerebral Hypoperfusion)", "keywords": ["두중혼몽", "머리모자쓴듯", "뇌혈류저하", "뇌안개"], "weights": {"ZS01": 48, "ZS19": 30, "ZS34": 38, "ZS31": 32, "ZS29": 30}},
    {"code": "S132", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[뇌신경·수면호흡] 수면 중 코골이·무호흡 후 기상 시 후두부 두통 및 주간 졸림 (Post-Apneic Morning Occipital Headache & Daytime Somnolence)", "keywords": ["수면무호흡", "코골이두통", "아침후두통", "주간졸림"], "weights": {"ZS01": 38, "ZS03": 32, "ZS14": 28, "ZS29": 40, "ZS34": 30}},
    {"code": "S133", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[심폐·오장상관] 노작성 흉부 압박·숨참과 하지 함요부종·소화불량 동반 (Exertional Chest Oppression, Dyspnea & Pitting Edema · 심비신 상관)", "keywords": ["계단숨참부종", "심부전피로", "함요부종", "가슴답답부종"], "weights": {"ZS02": 44, "ZS04": 30, "ZS06": 28, "ZS39": 40, "ZS31": 36, "ZS34": 32}},
    {"code": "S134", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[종양·면역회복] 수술·항암·방사선 치료 후 혈구감소·구강건조·극심한 피로 및 식욕소실 (Post-Chemo/Radiotherapy Cytopenia, Xerostomia & Anorexia)", "keywords": ["항암후유증", "방사선구강건조", "백혈구감소", "암수술후회복"], "weights": {"ZS04": 36, "ZS06": 34, "ZS39": 44, "ZS47": 40, "ZS43": 34, "ZS53": 28}},
    {"code": "S135", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[복합병기·자가면역] 안구·구강 심한 건조(쇼그렌 양상)와 수족 한랭 청자색 변화(레이노) 동반 (Sicca Mucosal Dryness with Raynaud Acral Vasospasm)", "keywords": ["안구구강건조", "쇼그렌", "레이노", "손끝창백청색"], "weights": {"ZS18": 32, "ZS19": 34, "ZS27": 40, "ZS47": 38, "ZS34": 36, "ZS23": 30}},
    {"code": "S136", "domain": "현대 9체질(CCMQ)·전공임상 문진", "label_ko": "[장내생태·점막] 항생제 투여·감염성 장염 이후 지속되는 복부 가스팽만·점액변·식이과민 (Post-Antibiotic Dysbiosis Bloating & Mucosal Intolerance)", "keywords": ["항생제후설사", "장내세균불균형", "과민성장증후군", "가스팽만"], "weights": {"ZS10": 44, "ZS04": 40, "ZS09": 30, "ZS28": 34, "ZS32": 30, "ZS39": 28}},
]

# Deterministic 4-Lineage Clinical Diagnostic Axis Mapping for every CPV Feature
DOMAIN_TO_LINEAGE_AXIS: Dict[str, str] = {
    "약징 복진·체표징후": "axis_shanghan_yakjing",
    "상한·금궤 육경·복진·수독": "axis_shanghan_yakjing",
    "한열·한출·외감": "axis_shanghan_yakjing",
    "두신·흉협·근골통증": "axis_shanghan_yakjing",
    "사상 체형·소증(KS-15·QSCC)": "axis_sasang_constitution",
    "대소변·수액대사": "axis_sasang_constitution",
    "정신·수면·신경": "axis_sasang_constitution",
    "부인·생식내분비": "axis_sasang_constitution",
    "온병 점막열증·위기영혈": "axis_wenbing_mucosal",
    "설진·맥진": "axis_wenbing_mucosal",
    "호흡·해수·담음": "axis_wenbing_mucosal",
    "피부·출혈·종괴": "axis_wenbing_mucosal",
    "구갈·인후·비위소화": "axis_modern_organ_neuro",
    "현대 장기병기·신경혈관·임상지표": "axis_modern_organ_neuro",
    "현대 9체질(CCMQ)·전공임상 문진": "axis_modern_organ_neuro",
}

CORE_TRIAGE_CPV_CODES: Set[str] = {
    "S001", "S004", "S007", "S008", "S009", "S012", "S014", "S017",
    "S020", "S021", "S025", "S026", "S027", "S030", "S032", "S034",
    "S038", "S042", "S043", "S045", "S054", "S057", "S058", "S060",
    "S066", "S067", "S068", "S070", "S071", "S078", "S083", "S085",
    "S096", "S118", "S121", "S128",
}

QUESTIONNAIRE_TEMPLATES_CATALOG: List[Dict[str, str]] = [
    {"id": "ALL", "label_ko": "전체 통합 정밀 문진 (136 CPV 전수)"},
    {"id": "core_triage", "label_ko": "1단계 핵심 선별 설문 (36 Anchor CPV)"},
    {"id": "sasang_ks15_sojeung", "label_ko": "사상체질·소증 정밀 설문 (KS-15·QSCC·동의수세보원)"},
    {"id": "shanghan_fukushin", "label_ko": "상한·금궤 육경·복진·수독 설문 (고방 복진·약징)"},
    {"id": "wenbing_mucosal", "label_ko": "온병 위기영혈·설맥·점막열증 설문"},
    {"id": "modern_specialty_ccmq", "label_ko": "현대 9체질(CCMQ)·10분과 전문임상 설문"},
]

for _sym in CLINICAL_SYMPTOM_SCALE:
    _dom = _sym["domain"]
    _ax = DOMAIN_TO_LINEAGE_AXIS.get(_dom, "axis_modern_organ_neuro")
    _sym["lineage_axis"] = _ax
    _tmpls: List[str] = ["ALL"]
    if _sym["code"] in CORE_TRIAGE_CPV_CODES:
        _tmpls.append("core_triage")
    if _dom in ("사상 체형·소증(KS-15·QSCC)", "대소변·수액대사", "정신·수면·신경") or _sym["code"] in ("S009", "S021", "S026", "S078"):
        _tmpls.append("sasang_ks15_sojeung")
    if _dom in ("약징 복진·체표징후", "상한·금궤 육경·복진·수독", "한열·한출·외감", "두신·흉협·근골통증"):
        _tmpls.append("shanghan_fukushin")
    if _dom in ("온병 점막열증·위기영혈", "설진·맥진", "호흡·해수·담음", "피부·출혈·종괴") or _sym["code"] in ("S002", "S003", "S004", "S005", "S006"):
        _tmpls.append("wenbing_mucosal")
    if _dom in ("현대 9체질(CCMQ)·전공임상 문진", "현대 장기병기·신경혈관·임상지표", "구갈·인후·비위소화", "부인·생식내분비"):
        _tmpls.append("modern_specialty_ccmq")
    _sym["templates"] = _tmpls

SYMPTOM_BY_CODE: Dict[str, Dict[str, Any]] = {s["code"]: s for s in CLINICAL_SYMPTOM_SCALE}


# ==============================================================================
# 3. Constitutional Priors (사상체질 4종 + 9-Type Phenotypes + Auto-Inference)
# ==============================================================================
CONSTITUTION_CATALOG: Dict[str, Dict[str, Any]] = {
    "auto": {
        "id": "auto", "system": "auto", "label_ko": "[문진 자동 판별] 선택된 소증·체형 CPV 기반 체질 자동 추정 (Auto-Inferred Prior)",
        "prior_zhengsu": {}, "favored_herbs": [], "caution_herbs": [], "tradition_boost": {},
    },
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
        "id": "wangqi_qixu", "system": "wangqi", "label_ko": "[9-Type Constitution] Qi-Deficient Phenotype (기허형)",
        "prior_zhengsu": {"ZS03": 16, "ZS04": 18, "ZS39": 28, "ZS41": 16},
        "favored_herbs": ["H14", "H208", "H11", "H12", "H18", "H209"],
        "caution_herbs": ["H31", "H49", "H74", "H174"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_yangxu": {
        "id": "wangqi_yangxu", "system": "wangqi", "label_ko": "[9-Type Constitution] Yang-Deficient Cold Phenotype (양허형)",
        "prior_zhengsu": {"ZS06": 20, "ZS04": 16, "ZS44": 30, "ZS22": 20},
        "favored_herbs": ["H47", "H25", "H30", "H172", "H212", "H195"],
        "caution_herbs": ["H46", "H49", "H03", "H08", "H159"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_yinxu": {
        "id": "wangqi_yinxu", "system": "wangqi", "label_ko": "[9-Type Constitution] Yin-Deficient Dryness Phenotype (음허형)",
        "prior_zhengsu": {"ZS06": 18, "ZS05": 16, "ZS47": 30, "ZS48": 18, "ZS27": 16},
        "favored_herbs": ["H106", "H20", "H161", "H213", "H214", "H155", "H156"],
        "caution_herbs": ["H47", "H26", "H30", "H34", "H180"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_tanshi": {
        "id": "wangqi_tanshi", "system": "wangqi", "label_ko": "[9-Type Constitution] Phlegm-Damp Metabolic Phenotype (담습형)",
        "prior_zhengsu": {"ZS04": 18, "ZS29": 28, "ZS28": 26},
        "favored_herbs": ["H32", "H33", "H34", "H36", "H37", "H182", "H115"],
        "caution_herbs": ["H17", "H53", "H88"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_shire": {
        "id": "wangqi_shire", "system": "wangqi", "label_ko": "[9-Type Constitution] Damp-Heat Inflammatory Phenotype (습열형)",
        "prior_zhengsu": {"ZS04": 14, "ZS05": 14, "ZS28": 28, "ZS24": 24},
        "favored_herbs": ["H01", "H02", "H55", "H54", "H115", "H205", "H211"],
        "caution_herbs": ["H47", "H125", "H30", "H17"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_xueyu": {
        "id": "wangqi_xueyu", "system": "wangqi", "label_ko": "[9-Type Constitution] Microvascular Stasis Phenotype (혈어형)",
        "prior_zhengsu": {"ZS19": 16, "ZS02": 14, "ZS34": 32},
        "favored_herbs": ["H39", "H170", "H57", "H149", "H171", "H40", "H167"],
        "caution_herbs": ["H71", "H197"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_qiyu": {
        "id": "wangqi_qiyu", "system": "wangqi", "label_ko": "[9-Type Constitution] Autonomic-Affective Stagnation Phenotype (기울형)",
        "prior_zhengsu": {"ZS05": 22, "ZS01": 14, "ZS32": 30},
        "favored_herbs": ["H23", "H110", "H160", "H16", "H177", "H178"],
        "caution_herbs": [],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.08},
    },
    "wangqi_tebing": {
        "id": "wangqi_tebing", "system": "wangqi", "label_ko": "[9-Type Constitution] Atopic-Hypersensitive Phenotype (특품·과민형)",
        "prior_zhengsu": {"ZS03": 18, "ZS18": 18, "ZS21": 28, "ZS41": 18},
        "favored_herbs": ["H58", "H164", "H207", "H28", "H14", "H218"],
        "caution_herbs": ["H84", "H85"],
        "tradition_boost": {"현대전문임상·왕기(체질의학)·하계성(생식조주)": 0.12},
    },
}


# ==============================================================================
# 4. Curated Clinical Case Presets (One-Click End-to-End Verification Scenarios)
# ==============================================================================
CLINICAL_PRESET_CASES: List[Dict[str, Any]] = [
    {
        "preset_id": "case_wenbing_damp_heat",
        "title_ko": "Case 1 · Mucosal Damp-Heat Inflammatory Endotype (장관·전신 습열 염증형)",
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
        "title_ko": "Case 2 · Chronic Atrophic Gastritis & Intestinal Metaplasia (만성위축성위염·장상피화생)",
        "constitution": "neutral",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S027", "severity": 1.5},
            {"code": "S025", "severity": 1.0},
            {"code": "S026", "severity": 1.0},
            {"code": "S067", "severity": 1.5},
            {"code": "S058", "severity": 1.0},
            {"code": "S060", "severity": 1.0},
            {"code": "S079", "severity": 1.5},
        ],
        "free_text": "만성위염 장상피화생 진단, 명치 심하비경 및 속쓰림 작통, 입이 쓰고 설자암",
    },
    {
        "preset_id": "case_arthralgia_pharmacopuncture",
        "title_ko": "Case 3 · Cold-Stasis Synovial & Radicular Joint Pain (경견·슬관절 비통 · Parenteral Tier-A)",
        "constitution": "sasang_soeum",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S017", "severity": 1.5},
            {"code": "S013", "severity": 1.5},
            {"code": "S019", "severity": 1.0},
            {"code": "S060", "severity": 1.0},
            {"code": "S062", "severity": 1.0},
            {"code": "S075", "severity": 1.0},
        ],
        "free_text": "목덜미 항배강과 무릎 관절이 시리고 찌르듯 아프며 팔다리가 저림",
    },
    {
        "preset_id": "case_ckd_shenxu_xueyu",
        "title_ko": "Case 4 · Diabetic Kidney Disease & Glomerular Stasis (당뇨신병 단백뇨·미세혈관 어체)",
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
        "title_ko": "Case 5 · Neuromuscular Bioenergetic Depletion & Gut-Barrier Hypotonia (만성설사·안검하수 근무력)",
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
    {
        "preset_id": "case_neurovascular_stasis_vertigo",
        "title_ko": "Case 6 · Cerebrovascular & Neuropathic Microvascular Stasis (만성 두중·현훈·말초신경병증 어체형)",
        "constitution": "wangqi_qiyu",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S072", "severity": 1.5},
            {"code": "S074", "severity": 1.5},
            {"code": "S077", "severity": 1.5},
            {"code": "S068", "severity": 1.0},
            {"code": "S043", "severity": 1.0},
            {"code": "S065", "severity": 1.0},
        ],
        "free_text": "만성 두중 두통과 회전성 어지럼증 이명, 말초 신경병증 저림과 불면",
    },
    {
        "preset_id": "case_sasang_shanghan_water_regurg",
        "title_ko": "Case 7 · Sasang Soeum & Shanghan Fukushin Fluid-Dysregulation (소음 소증 + 심하진수음·수역·기립현훈)",
        "constitution": "auto",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S082", "severity": 1.0},
            {"code": "S085", "severity": 1.5},
            {"code": "S087", "severity": 1.0},
            {"code": "S071", "severity": 1.5},
            {"code": "S096", "severity": 1.5},
            {"code": "S102", "severity": 1.5},
            {"code": "S078", "severity": 1.0},
        ],
        "free_text": "따뜻한 물만 선호하고 위에서 물소리가 나며 일어설 때 어지럽고 소변이 시원치 않음",
    },
    {
        "preset_id": "case_cervical_mucosal_reproductive_cycle",
        "title_ko": "Case 8 · Cervical Mucosal HPV/Dysplasia & Reproductive Cycle Stasis (경부점막 HPV·생식주기 울체 · GSE311189 연동)",
        "constitution": "wangqi_xueyu",
        "tradition_filter": "all",
        "symptoms": [
            {"code": "S128", "severity": 1.5},
            {"code": "S054", "severity": 1.5},
            {"code": "S070", "severity": 1.0},
            {"code": "S127", "severity": 1.0},
            {"code": "S009", "severity": 1.0},
            {"code": "S060", "severity": 1.0},
        ],
        "free_text": "자궁경부 점막 염증 및 HPV 지속 관리, 소복급결 생리통과 골반 한응어혈",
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
    h.update(b"zhengsu_v53_kr1cheop_calibrated_v2")
    h.update(str(db_path.stat().st_size).encode("utf-8"))
    h.update(str(int(db_path.stat().st_mtime)).encode("utf-8"))
    fp_hash = h.hexdigest()

    if _ENGINE_MEM_CACHE.get("fp_hash") == fp_hash:
        return _ENGINE_MEM_CACHE["data"]

    cache_file = root / "data/resolved/zhengsu_quad_axis_index_v53.json"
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

    from np_duckdb_resolver import classify_formula_dosage_regime

    def _round_cheop_grams(g_val: float) -> float:
        if g_val < 2.0:
            return round(max(0.2, g_val), 2)
        return round(g_val * 2.0) / 2.0

    def eval_composition(comp_items: List[Tuple[str, float, str]], kappa_dose: float = 1.0) -> Dict[str, Any]:
        n_h = max(1, len(comp_items))
        # Unified Korean 1-cheop equivalent molar dose scaling (6.5g single-herb 1-cheop reference)
        # with realistic co-decoction solvent saturation for large multi-herb broths
        co_decoction_atten = 1.0 / math.sqrt(1.0 + 0.085 * max(0, n_h - 5))
        comp_eff_mg: Dict[str, float] = {}
        for hid, g, proc in comp_items:
            g_eq = max(0.25, float(g) * float(kappa_dose))
            abs_cheop_unit = g_eq / 6.5
            for hrow in herb_comp_map.get(hid, []):
                mult = float(hrow.get(proc, hrow["raw"]))
                eff = hrow["base_mg"] * mult * (abs_cheop_unit ** 0.62) * co_decoction_atten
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
        vec = eval_composition([(hid, 6.5, d_proc)], kappa_dose=1.0)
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
        dosage_info = classify_formula_dosage_regime(
            slug, ko_n, cat, [g for _, g, _ in comp]
        )
        kappa_d = float(dosage_info["kappa_dose"])
        tradition = str(dosage_info["tradition"])
        vec = eval_composition(comp, kappa_dose=kappa_d)
        tot_g = sum(g for _, g, _ in comp) or 1.0
        therm = sum((g / tot_g) * herbs_index[h]["thermal_valence"] for h, g, _ in comp if h in herbs_index)
        formulas_index.append({
            "formula_id": fid,
            "slug": slug,
            "korean_name": ko_n,
            "english_name": str(fr["english_name"]),
            "indication": str(fr["indication"]),
            "category": cat,
            "tradition": tradition,
            "dosage_regime": dosage_info["regime_id"],
            "dosage_kappa": kappa_d,
            "raw_total_grams": dosage_info["raw_total_grams"],
            "korean_1cheop_total_grams": dosage_info["korean_1cheop_total_grams"],
            "dosage_basis_badge_ko": dosage_info["badge_ko"],
            "is_batch_bolus": bool(dosage_info["is_batch_bolus"]),
            "herbs": [
                {
                    "herb_id": h,
                    "herb_name": herbs_index[h]["korean_name"],
                    "grams": _round_cheop_grams(g * kappa_d),
                    "raw_grams": round(float(g), 2),
                    "processing": p,
                }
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
        # Hill dose-occupancy factor relative to Korean 1-cheop 6.5g single-herb reference (phi(6.5g) == 1.00)
        phi = min(1.24, max(0.48, 0.68 + 0.64 * ((g ** 0.75) / ((g ** 0.75) + (6.5 ** 0.75)))))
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


def estimate_constitution_from_cpv(
    merged_inputs: List[Dict[str, Any]],
    anthropometrics: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Infers quantitative Sasang 4-Type (KS-15 / SSCQ-P / QSCC II logic) and 9-Type (CCMQ logic)
    constitutional probabilities directly from selected CPV features + optional BMI/body-frame inputs.
    """
    sasang_logits: Dict[str, float] = {
        "sasang_taeyang": -0.55,
        "sasang_soyang": 0.05,
        "sasang_taeeum": 0.12,
        "sasang_soeum": 0.08,
    }
    ccmq_logits: Dict[str, float] = {
        "neutral": 0.25,
        "wangqi_qixu": 0.0,
        "wangqi_yangxu": 0.0,
        "wangqi_yinxu": 0.0,
        "wangqi_tanshi": 0.0,
        "wangqi_shire": 0.0,
        "wangqi_xueyu": 0.0,
        "wangqi_qiyu": 0.0,
        "wangqi_tebing": -0.15,
    }
    traces: List[str] = []
    anth = anthropometrics or {}
    bmi_raw = anth.get("bmi")
    if bmi_raw not in (None, "", 0):
        try:
            bmi = float(bmi_raw)
            if bmi >= 25.5:
                sasang_logits["sasang_taeeum"] += 1.65
                ccmq_logits["wangqi_tanshi"] += 1.35
                sasang_logits["sasang_soeum"] -= 1.10
                traces.append(f"BMI {bmi:.1f} (≥25.5 복부·체격 실증 경향 → 태음·담습 가중)")
            elif 14.0 <= bmi <= 20.2:
                sasang_logits["sasang_soeum"] += 1.45
                ccmq_logits["wangqi_qixu"] += 0.95
                sasang_logits["sasang_taeeum"] -= 1.15
                traces.append(f"BMI {bmi:.1f} (≤20.2 세장 체형 → 소음·기허 가중)")
            elif 20.2 < bmi < 25.5:
                sasang_logits["sasang_soyang"] += 0.45
        except Exception:
            pass

    b_frame = str(anth.get("body_frame") or "").strip()
    if b_frame == "upper_thoracic":
        sasang_logits["sasang_soyang"] += 1.35
        sasang_logits["sasang_taeyang"] += 1.05
        traces.append("흉곽·상체 발달 우세 체형 반영")
    elif b_frame == "abdominal_robust":
        sasang_logits["sasang_taeeum"] += 1.55
        ccmq_logits["wangqi_tanshi"] += 1.10
        traces.append("복부·요위 장대 체형 반영")
    elif b_frame == "slender_lower":
        sasang_logits["sasang_soeum"] += 1.45
        ccmq_logits["wangqi_yangxu"] += 0.75
        traces.append("세장·하체 중심 체형 반영")

    # Direct behavioral/physiological constitutional log-odds from structured patient intake answers
    c_priors = anth.get("const_priors") if isinstance(anth.get("const_priors"), dict) else {}
    for cid, c_delta in c_priors.items():
        if cid in sasang_logits:
            sasang_logits[cid] += float(c_delta) * 0.58
        if cid in ccmq_logits:
            ccmq_logits[cid] += float(c_delta) * 0.58
    if c_priors:
        traces.append("환자 문진(한출반응·음수온도·배변민감도·수면·기질) 체질 우도 직접 반영")

    # Implicit mapping from general CPV weights + explicit const_hints on KS-15 / CCMQ items
    for item in merged_inputs:
        s_meta = SYMPTOM_BY_CODE.get(item["code"])
        if not s_meta:
            continue
        sev = float(item["severity"])
        for cid, h_wt in s_meta.get("const_hints", {}).items():
            if cid in sasang_logits:
                sasang_logits[cid] += float(h_wt) * sev * 0.72
            if cid in ccmq_logits:
                ccmq_logits[cid] += float(h_wt) * sev * 0.72

        w = s_meta["weights"]
        if w.get("ZS44", 0) >= 30 or w.get("ZS22", 0) >= 32:
            sasang_logits["sasang_soeum"] += 0.48 * sev
            ccmq_logits["wangqi_yangxu"] += 0.68 * sev
        if w.get("ZS39", 0) >= 34 or w.get("ZS41", 0) >= 32:
            sasang_logits["sasang_soeum"] += 0.35 * sev
            ccmq_logits["wangqi_qixu"] += 0.72 * sev
        if w.get("ZS47", 0) >= 34 or w.get("ZS48", 0) >= 34:
            sasang_logits["sasang_soyang"] += 0.46 * sev
            ccmq_logits["wangqi_yinxu"] += 0.75 * sev
        if w.get("ZS24", 0) >= 34 and w.get("ZS07", 0) >= 24:
            sasang_logits["sasang_soyang"] += 0.50 * sev
        if w.get("ZS28", 0) >= 34 and w.get("ZS29", 0) >= 28:
            sasang_logits["sasang_taeeum"] += 0.55 * sev
            ccmq_logits["wangqi_tanshi"] += 0.74 * sev
        if w.get("ZS28", 0) >= 34 and w.get("ZS24", 0) >= 26:
            sasang_logits["sasang_taeeum"] += 0.32 * sev
            ccmq_logits["wangqi_shire"] += 0.78 * sev
        if w.get("ZS34", 0) >= 38:
            ccmq_logits["wangqi_xueyu"] += 0.82 * sev
        if w.get("ZS32", 0) >= 38:
            ccmq_logits["wangqi_qiyu"] += 0.80 * sev
        if w.get("ZS21", 0) >= 36 and (w.get("ZS03", 0) >= 20 or w.get("ZS18", 0) >= 20):
            ccmq_logits["wangqi_tebing"] += 0.85 * sev

    def _softmax_dict(d: Dict[str, float]) -> List[Dict[str, Any]]:
        keys = list(d.keys())
        arr = np.array([d[k] for k in keys], dtype=np.float64)
        arr -= np.max(arr)
        probs = np.exp(arr) / (np.sum(np.exp(arr)) + 1e-9)
        ranked = sorted(zip(keys, probs), key=lambda kv: kv[1], reverse=True)
        return [
            {
                "constitution_id": k,
                "label_ko": CONSTITUTION_CATALOG[k]["label_ko"],
                "probability_pct": round(float(p) * 100.0, 1),
            }
            for k, p in ranked
        ]

    sasang_ranked = _softmax_dict(sasang_logits)
    ccmq_ranked = _softmax_dict(ccmq_logits)
    top_s = sasang_ranked[0]
    top_c = ccmq_ranked[0]
    # Prioritize Korean Sasang 4-constitution diagnosis when Sasang probability is meaningful (>=34%),
    # preventing Chinese 9-type CCMQ tags from systematically overriding Sasang intake cues.
    if top_s["probability_pct"] >= 34.0 and top_c["probability_pct"] < top_s["probability_pct"] + 18.0:
        rec_id = top_s["constitution_id"]
    elif top_c["constitution_id"] != "neutral" and top_c["probability_pct"] >= 34.0:
        rec_id = top_c["constitution_id"]
    else:
        rec_id = "neutral"
    return {
        "recommended_constitution_id": rec_id,
        "recommended_label_ko": CONSTITUTION_CATALOG[rec_id]["label_ko"],
        "sasang_probabilities": sasang_ranked,
        "nine_type_probabilities": ccmq_ranked[:5],
        "evidence_notes_ko": traces[:4],
    }


def compute_zhengsu_differentiation(
    symptom_inputs: List[Dict[str, Any]],
    constitution_id: str = "neutral",
    free_text: str = "",
    anthropometrics: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Executes TBBN Signed Log-Likelihood & Specificity Cross-Calibration (SLL-SCC)
    + Adaptive Sparsity Thresholding (AST, L0 <= 8) + Multi-Lineage Constitutional Auto-Estimation.
    """
    selected_codes = {str(x.get("code", "")).strip() for x in symptom_inputs if x.get("code") in SYMPTOM_BY_CODE}
    parsed_extra = parse_free_text_to_symptoms(free_text, selected_codes)

    merged_inputs: List[Dict[str, Any]] = []
    for x in symptom_inputs:
        c = str(x.get("code", "")).strip()
        if c in SYMPTOM_BY_CODE:
            sev = float(x.get("severity", 1.0))
            if sev < 0:
                # Explicit negative ruling-out phenotype (-0.4 .. -1.0) for Signed Log-Likelihood Weighting
                sev = max(-1.0, min(-0.3, sev))
            else:
                sev = max(0.5, min(1.8, sev))
            merged_inputs.append({"code": c, "severity": sev, "source": "explicit"})
    for px in parsed_extra:
        merged_inputs.append({"code": px["code"], "severity": 1.0, "source": f"NLP-Phenotype({px['matched_keyword']})"})

    const_assessment = estimate_constitution_from_cpv(merged_inputs, anthropometrics=anthropometrics)
    effective_const_id = (
        const_assessment["recommended_constitution_id"]
        if constitution_id == "auto"
        else (constitution_id if constitution_id in CONSTITUTION_CATALOG else "neutral")
    )
    const_meta = CONSTITUTION_CATALOG.get(effective_const_id, CONSTITUTION_CATALOG["neutral"])

    # Likelihood-Specificity Cross-Calibration (LSCC) over 53 Latent Pathophysiological Factors (LPF)
    raw_scores: Dict[str, float] = {zid: 0.0 for zid in ZHENGSU_53_CATALOG}
    contrib_trace: Dict[str, List[str]] = {zid: [] for zid in ZHENGSU_53_CATALOG}
    yakjing_direct_herbs: Dict[str, float] = {}

    # Constitutional Bayesian prior shift
    for zid, p_wt in const_meta.get("prior_zhengsu", {}).items():
        if zid in raw_scores:
            raw_scores[zid] += float(p_wt) * 0.65
            contrib_trace[zid].append(f"Constitutional-Prior({const_meta['label_ko'].split(']')[0].strip('[')}) +{p_wt * 0.65:.0f}")

    for item in merged_inputs:
        s_meta = SYMPTOM_BY_CODE[item["code"]]
        sev = float(item["severity"])
        w_map = s_meta["weights"]
        n_pos = max(1, sum(1 for v in w_map.values() if v > 0))
        scissors_mult = 1.0 + 0.16 * (1.0 / math.sqrt(n_pos))
        for zid, w_val in w_map.items():
            if sev < 0 and w_val < 0:
                # Avoid double-negative boosting when ruling out a phenotype
                continue
            delta = float(w_val) * sev * (scissors_mult if (w_val > 0 and sev > 0) else 1.0)
            raw_scores[zid] += delta
            sgn = "+" if delta >= 0 else ""
            contrib_trace[zid].append(f"{s_meta['label_ko'].split(' (')[0]} ({sgn}{delta:.0f})")
        if sev > 0:
            for yh in s_meta.get("yakjing_herbs", []):
                yakjing_direct_herbs[yh] = yakjing_direct_herbs.get(yh, 0.0) + 1.0 * sev

    # Adaptive Sparsity Thresholding (AST, L0 <= 8 active LPFs)
    sorted_all = sorted(raw_scores.items(), key=lambda kv: kv[1], reverse=True)
    n_ge_100 = sum(1 for _, sc in sorted_all if sc >= 100.0)
    max_sc = sorted_all[0][1] if sorted_all else 0.0

    if n_ge_100 > 8:
        eff_threshold = max(100.0, sorted_all[7][1])
        threshold_mode = f"Adaptive Sparsity Thresholding — Upper L0<=8 Gate ({eff_threshold:.1f} pts)"
    elif n_ge_100 >= 2:
        eff_threshold = 95.0
        threshold_mode = "Standard Likelihood Threshold (tau = 95–100 pts)"
    elif max_sc >= 65.0:
        eff_threshold = 68.0
        threshold_mode = "Adaptive Sparsity Thresholding — Subclinical Tier-I Gate (68.0 pts)"
    else:
        eff_threshold = max(32.0, max_sc * 0.72)
        threshold_mode = f"Exploratory Low-Amplitude Gate ({eff_threshold:.1f} pts)"

    active_locations: List[Dict[str, Any]] = []
    active_natures: List[Dict[str, Any]] = []
    all_ranked_table: List[Dict[str, Any]] = []

    for zid, sc in sorted_all:
        z = ZHENGSU_53_CATALOG[zid]
        sc_r = round(sc, 1)
        if sc_r > 150.0:
            grade = "Tier-III High (>150)"
        elif sc_r >= 100.0:
            grade = "Tier-II Established (100–150)"
        elif sc_r >= 70.0:
            grade = "Tier-I Mild (70–99)"
        else:
            grade = "Sub-threshold (<70)"
        is_active = sc_r >= eff_threshold and sc_r >= 30.0
        rec = {
            "id": zid,
            "book_no": z["book_no"],
            "kind": z["kind"],
            "kind_en": "Anatomical Compartment Factor (ACF)" if z["kind"] == "location" else "Pathophysiological Perturbation Factor (PPF)",
            "kind_ko": "Anatomical Compartment Factor (ACF)" if z["kind"] == "location" else "Pathophysiological Perturbation Factor (PPF)",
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

    # Composite Pathophysiological Endotype (CPE) synthesis
    loc_str = "·".join(x["short_ko"] for x in active_locations[:2]) if active_locations else "Systemic"
    primary_nats = "·".join(x["short_ko"].replace("(외)", "외").replace("[열]", "열").split("[")[0] for x in active_natures[:2])
    sec_nats = "·".join(x["short_ko"].split("[")[0] for x in active_natures[2:4])
    composite_syndrome_ko = f"CPE [{loc_str} × {primary_nats}]" + (f" + [{sec_nats}]" if sec_nats else "")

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

    axis_counts = {
        "axis_shanghan_yakjing": 0,
        "axis_sasang_constitution": 1 if constitution_id != "neutral" else 0,
        "axis_wenbing_mucosal": 0,
        "axis_modern_organ_neuro": 0,
    }
    for m in merged_inputs:
        ax = SYMPTOM_BY_CODE[m["code"]].get("lineage_axis", "axis_modern_organ_neuro")
        axis_counts[ax] = axis_counts.get(ax, 0) + 1

    # Bayesian Active Differential Questions (Information-Gain / Discriminative Variance across top competing LPFs)
    already_codes = {m["code"] for m in merged_inputs}
    competing_lpfs = [zid for zid, sc in sorted_all[:10] if sc > 15.0]
    if len(competing_lpfs) < 4:
        competing_lpfs = [zid for zid, _ in sorted_all[:6]]
    unasked_Axes = {k for k, v in axis_counts.items() if v == 0}

    diff_question_candidates: List[Tuple[float, Dict[str, Any]]] = []
    for s_item in CLINICAL_SYMPTOM_SCALE:
        scode = s_item["code"]
        if scode in already_codes:
            continue
        w_vec = [float(s_item["weights"].get(zid, 0.0)) for zid in competing_lpfs]
        max_pos = max(w_vec) if w_vec else 0.0
        min_val = min(w_vec) if w_vec else 0.0
        if max_pos <= 0:
            continue
        # Discriminative spread + standard deviation across competing LPFs + bonus for uncovered diagnostic axes
        spread = max_pos - min_val
        std_w = float(np.std(w_vec)) if len(w_vec) > 1 else max_pos
        s_axis = s_item.get("lineage_axis", "axis_modern_organ_neuro")
        axis_bonus = 14.0 if s_axis in unasked_Axes else 0.0
        ig_score = 0.55 * spread + 0.85 * std_w + axis_bonus
        target_lpfs = [
            ZHENGSU_53_CATALOG[zid]["ko"]
            for zid in competing_lpfs
            if abs(float(s_item["weights"].get(zid, 0.0))) >= 22.0
        ][:3]
        diff_question_candidates.append((
            ig_score,
            {
                "code": scode,
                "label_ko": s_item["label_ko"],
                "domain": s_item["domain"],
                "lineage_axis": s_axis,
                "info_gain_score": round(ig_score, 1),
                "discriminates_lpfs": target_lpfs,
            },
        ))
    diff_question_candidates.sort(key=lambda x: x[0], reverse=True)
    active_differential_questions = [x[1] for x in diff_question_candidates[:6]]

    return {
        "nomenclature_framework": "Quad-Layer Tripartite Mechanistic Inference Graph (QTMIG: CPV -> LPF[ACF+PPF] -> v_patient -> Formulation)",
        "requested_constitution_mode": constitution_id,
        "constitution": const_meta,
        "constitutional_assessment": const_assessment,
        "axis_coverage": axis_counts,
        "active_differential_questions": active_differential_questions,
        "resolved_symptoms": [
            {
                "code": m["code"],
                "label_ko": SYMPTOM_BY_CODE[m["code"]]["label_ko"],
                "domain": SYMPTOM_BY_CODE[m["code"]]["domain"],
                "lineage_axis": SYMPTOM_BY_CODE[m["code"]].get("lineage_axis", "axis_modern_organ_neuro"),
                "severity": m["severity"],
                "source": m["source"],
            }
            for m in merged_inputs
        ],
        "floating_threshold": round(eff_threshold, 1),
        "threshold_mode": threshold_mode,
        "composite_endotype_en": composite_syndrome_ko,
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


# Multilingual / Multi-Lineage Synonym Expansion (Classical Wenbing Hanja + Shanghan-Jingui + Sasang Terminology)
LPF_MULTILINEAGE_LEXICON: Dict[str, List[str]] = {
    "ZS01": ["神昏", "譫語", "失眠", "不寐", "驚悸", "煩躁", "心煩", "癲狂", "뇌수", "건망", "예민", "천면", "불안", "불면", "번경", "장조", "희비", "욕곡", "정서", "산조인", "백합", "중풍", "뇌경색"],
    "ZS02": ["心悸", "怔忡", "胸痛", "心痛", "脈結代", "復脈", "심하계", "동계", "자감초", "교태", "심계", "번경", "경계"],
    "ZS03": ["咳嗽", "喘", "哮", "咽痛", "鼻塞", "痰涎", "肺", "청폐", "선폐", "해역", "호산지기", "폐원"],
    "ZS04": ["脾", "食少", "便溏", "泄瀉", "腹滿", "太陰", "태음병", "비수한", "위완", "이중", "건중", "소화불량", "무력", "관중", "양위", "군자"],
    "ZS05": ["肝", "脅", "眩暈", "鬱", "간열", "간수열", "흉협", "구련", "시호", "열다한소", "청폐사간", "해기", "소요", "억간", "기울"],
    "ZS06": ["腎", "腰膝", "水腫", "小便", "신음", "신양", "소복불인", "망음", "팔미", "지황", "신기", "진무", "소갈", "하소", "당뇨신", "사구체"],
    "ZS07": ["胃", "嘔", "吐", "心下痞", "嘈雜", "陽明", "양명", "위수열", "위완수한", "열격", "반위", "사심", "속쓰림", "조위", "양위"],
    "ZS08": ["口苦", "黃疸", "膽", "胸脅苦滿", "寒熱往來", "소양병", "소시호", "대시호", "온담"],
    "ZS09": ["小腸", "導赤", "分清", "소변적삽", "복중뇌명"],
    "ZS10": ["便秘", "燥屎", "下利", "痢", "裏急後重", "承氣", "大腸", "승기", "대변", "열리", "장풍"],
    "ZS11": ["小便不利", "淋", "尿", "膀胱", "五苓", "猪苓", "수역", "방광", "배뇨"],
    "ZS12": ["經", "崩漏", "帶下", "産後", "胞宮", "婦人", "산후", "부인", "임신", "열입혈실", "온경"],
    "ZS14": ["胸滿", "胸痹", "胸中", "結胸", "懊憹", "上焦", "흉격열", "흉만", "과루해백", "치자시", "매핵기", "인중", "이물감", "양격"],
    "ZS15": ["少腹", "下焦", "蓄血", "疝", "소복급결", "소복경만", "저당"],
    "ZS16": ["惡寒", "惡風", "發熱", "無汗", "汗出", "太陽", "衛分", "解表", "태양병", "표한", "표병", "영위", "계지탕", "마황탕", "은교", "상국"],
    "ZS17": ["寒熱往來", "少陽", "膜原", "胸脅", "소양", "화해", "달원"],
    "ZS18": ["斑", "疹", "瘙癢", "瘡", "黃汗", "발반", "양독", "풍진", "두드러기"],
    "ZS19": ["麻木", "不仁", "血痺", "通絡", "痙", "혈비", "신체불인", "저림", "방사통", "말초신경", "당뇨신경"],
    "ZS20": ["關節", "痹", "肢節煩痛", "身體疼痛", "拘攣", "지절번통", "신체동통", "요통", "슬통", "강척"],
    "ZS21": ["風溫", "風寒", "風熱", "惡風", "噴嚏", "풍사", "유한오풍", "형방"],
    "ZS22": ["惡寒", "厥冷", "寒", "溫中", "散寒", "한궐", "음한", "냉통", "표한", "수한"],
    "ZS23": ["手足厥寒", "血寒", "溫經", "당귀사역", "한응"],
    "ZS24": ["壯熱", "發熱", "大熱", "口渴", "清熱", "氣分", "瀉火", "白虎", "리열", "대열", "흉격열", "간열", "위열", "번열"],
    "ZS25": ["營分", "血分", "發斑", "舌絳", "涼血", "清營", "犀角", "양독", "출혈", "청영"],
    "ZS26": ["暑", "清暑", "향유", "익원산", "청서"],
    "ZS27": ["燥", "乾咳", "潤燥", "秋燥", "폐조", "인조", "마자인"],
    "ZS28": ["濕", "苔膩", "身重", "三仁", "甘露", "藿香", "습열", "수습", "화습", "이습", "대사비만", "지방간"],
    "ZS29": ["痰", "涎", "溫膽", "半夏", "栝樓", "한담", "담연", "매핵기"],
    "ZS30": ["飲", "水氣", "振水音", "痰飲", "支飲", "苓桂", "小青龍", "진수음", "수음", "위내정수", "수역", "위완정수"],
    "ZS31": ["水腫", "小便不利", "水逆", "利水", "五苓", "真武", "수독", "이수", "부종"],
    "ZS32": ["氣滯", "脹", "鬱", "四逆散", "厚朴", "枳實", "기울", "울체", "상충", "분돈", "매핵기", "이물감", "자련육", "반하후박", "향부자", "향사"],
    "ZS33": ["神昏", "閉", "開竅", "安宮", "至寶", "紫雪", "졸중풍", "심신혼미"],
    "ZS34": ["瘀", "蓄血", "癥", "桃仁", "牡丹", "抵當", "桂枝茯苓", "축혈", "징병", "혈괴"],
    "ZS35": ["膿", "癰", "排膿", "장옹", "폐옹", "화농"],
    "ZS37": ["食積", "宿食", "消食", "식체", "불소화", "한체"],
    "ZS38": ["肝陽", "頭脹", "眩暈", "상충", "두통안통"],
    "ZS39": ["氣虛", "益氣", "補中", "乏力", "허로", "기허하함", "보중익기", "승양익기", "군자"],
    "ZS40": ["下陷", "升陽", "補中益氣", "승양익기", "위하수", "탈항"],
    "ZS41": ["自汗", "不固", "亡陽", "울광", "자한오풍", "고표"],
    "ZS42": ["欲脫", "生脈", "脈微欲絕", "망양중증"],
    "ZS43": ["血虛", "養血", "補血", "建中", "혈허구련", "보혈", "당귀건중", "사물"],
    "ZS44": ["陽虛", "四逆", "真武", "附子", "理中", "망양", "소음병", "회양", "온양"],
    "ZS45": ["亡陽", "四逆", "厥逆", "한출지냉", "맥미"],
    "ZS46": ["戴陽", "格陽", "龍骨", "牡蠣", "음성격양", "통맥사역", "복부동계"],
    "ZS47": ["陰虛", "滋陰", "養陰", "盜汗", "五心煩熱", "夜熱早涼", "復脈", "망음", "음허열", "삼소", "신음보익"],
    "ZS48": ["津虧", "生津", "增液", "口渴", "口乾", "진액고갈", "대갈", "생진"],
    "ZS49": ["亡陰", "救逆", "真陰", "망음증"],
    "ZS50": ["精虧", "補腎", "원기허손", "공진", "녹용대보"],
    "ZS51": ["動風", "熄風", "痙", "瘛瘲", "경련", "진전", "중풍"],
    "ZS52": ["吐血", "衄血", "便血", "崩漏", "止血", "장풍하혈", "혈뇨", "교애"],
    "ZS53": ["毒", "瘟", "疫", "解毒", "열독", "패독", "소독"],
}

# Canonical Pharmacological Efficacy Tags for Core/Classical Herbs (eliminates H01..H150 vs H151..H220 category asymmetry)
CORE_HERB_FUNCTIONAL_TAGS: Dict[str, str] = {
    "황금": "청열 조습 사화 해독", "황련": "청열 조습 사화 해독", "황백": "청열 조습 사화 자음",
    "치자": "청열 사화 량혈 해독", "석고": "청열 사화 생진", "지모": "청열 사화 자음 윤조 생진",
    "생지황": "청열 량혈 양음 생진", "현삼": "청열 량혈 자음 해독", "목단피": "청열 량혈 활혈 화어",
    "적작약": "청열 량혈 활혈 화어", "금은화": "청열 해독 청열해독", "연교": "청열 해독 청열해독 소종",
    "인진호": "청열 이습 퇴황", "고삼": "청열 조습 이뇨", "백두옹": "청열 해독 청열해독 량혈",
    "인삼": "보익 익기 보중익기 생진", "황기": "보익 익기 보중익기 고표 수삽 이수", "당삼": "보익 익기 보중익기 생진",
    "백출": "보익 익기 건비 조습 이수", "창출": "조습 화습 건비 해표", "복령": "이수 이습 건비 안신",
    "저령": "이수 이습 이뇨", "택사": "이수 이습 이뇨 설열", "활석": "이수 이뇨 청서 청열",
    "차전자": "이수 이뇨 이습 청간", "의이인": "이수 이습 건비 화습", "방기": "이수 거풍습 진통",
    "감초": "보익 익기 완급 화해 해독", "대조": "보익 건비 양혈 안신", "교이": "보익 온중 완급",
    "계지": "해표 산한 온경 온양 통양", "마황": "해표 산한 선폐 평천 이수", "갈근": "해표 해기 생진 승양",
    "시호": "해표 화해 소간 승양", "생강": "해표 산한 온중 지구 온폐", "총백": "해표 산한 통양",
    "세신": "해표 산한 온폐 활담 진통", "강활": "해표 산한 거풍습 진통", "독활": "해표 산한 거풍습 진통",
    "방풍": "해표 거풍 승습 지경", "형개": "해표 거풍 투진 지혈", "박하": "해표 소간 청열 이인",
    "길경": "선폐 화담 배농 이인", "행인": "지해 평천 화담 윤조", "전호": "강기 화담 선폐",
    "반하": "화담 소담 조습 강역 지구", "진피": "이기 행기 건비 조습 화담", "후박": "행기 이기 조습 평천",
    "지실": "파기 행기 화담 소식", "곽향": "화습 방향화탁 지구 해표", "소엽": "해표 산한 행기 화위",
    "향부자": "소간 행기 이기 조경 진통", "사인": "화습 행기 온중", "나복자": "소식 하기 화담",
    "건강": "온중 산한 회양 온폐활담", "부자": "온양 회양 보신조양 산한 진통", "오두": "온양 산한 거풍습 진통",
    "오수유": "온중 산한 소간 강역 진통", "육계": "보신조양 온양 온중 산한 온경", "촉초": "온중 산한 진통 구충",
    "대황": "사하 청열 해독 활혈 화어", "망초": "사하 연견 청열", "마자인": "윤조 통변",
    "당귀": "보혈 양혈 활혈 조경 윤조", "천궁": "활혈 행기 거풍 진통", "백작약": "보혈 양혈 유간 완급 수렴",
    "숙지황": "보혈 자음 보익 익정 자보간신", "산수유": "자보간신 보익 수삽 고정", "산약": "보익 건비 익폐 고정 수삽",
    "맥문동": "양음 윤폐 익위 생진 청심", "천문동": "양음 윤조 청폐 생진", "아교": "보혈 자음 윤조 지혈",
    "오미자": "수삽 생진 보익 영심 안신", "산조인": "양혈 안신 수삽", "원지": "안신 화담 개규",
    "석창포": "개규 화습 화담 성신", "용골": "진경 안신 평간 잠양 수삽", "모려": "평간 잠양 연견 수삽",
    "도인": "활혈 화어 파혈 윤조", "홍화": "활혈 화어 통경", "단삼": "활혈 화어 량혈 양심 안신",
    "우슬": "활혈 화어 보간신 강근골", "오가피": "거풍습 보간신 강근골", "모과": "서근 활락 화습",
    "백하수오": "보익 건비 양혈 익정", "녹용": "보신조양 익정 보혈 강근골", "사향": "개규 성신 활혈 통락",
}


def _get_enriched_herb_category_text(ko_name: str, raw_category: str) -> str:
    base_k = ko_name.split("(")[0].strip()
    extra = CORE_HERB_FUNCTIONAL_TAGS.get(base_k, "")
    if not extra:
        for k_prefix, tags in CORE_HERB_FUNCTIONAL_TAGS.items():
            if k_prefix in ko_name:
                extra = tags
                break
    return f"{raw_category} {extra}".strip()


def _score_constitutional_compatibility(
    comp_herbs: List[Dict[str, Any]],
    category: str,
    tradition: str,
    const_meta: Dict[str, Any],
    const_assessment: Dict[str, Any],
    yakjing_direct_herbs: Dict[str, float],
    axis_coverage: Dict[str, int],
) -> Tuple[float, List[str]]:
    tot_g = sum(float(x["grams"]) for x in comp_herbs) or 1.0
    fav = set(const_meta.get("favored_herbs", []))
    caut = set(const_meta.get("caution_herbs", []))
    notes: List[str] = []

    # Also blend top Sasang caution/favored safety when Sasang posterior >= 38% even if neutral/CCMQ selected
    sasang_probs = const_assessment.get("sasang_probabilities") or []
    if sasang_probs and float(sasang_probs[0].get("probability_pct", 0.0)) >= 38.0:
        s_top_id = sasang_probs[0]["constitution_id"]
        if const_meta.get("system") != "sasang" and s_top_id in CONSTITUTION_CATALOG:
            s_cat = CONSTITUTION_CATALOG[s_top_id]
            caut = caut | set(s_cat.get("caution_herbs", []))
            fav = fav | set(s_cat.get("favored_herbs", []))

    fav_share = sum(float(x["grams"]) / tot_g for x in comp_herbs if x["herb_id"] in fav)
    caut_share = sum(float(x["grams"]) / tot_g for x in comp_herbs if x["herb_id"] in caut)
    yak_share = sum((float(x["grams"]) / tot_g) * min(1.8, yakjing_direct_herbs.get(x["herb_id"], 0.0)) for x in comp_herbs)

    # Gentle tie-breaking lineage congruence + Sasang Constitutional Exclusivity (사상 처방의 체질 전속성)
    raw_trad_boost = float(const_meta.get("tradition_boost", {}).get(category, 0.0))
    trad_boost = min(0.055, raw_trad_boost * 0.36)
    sasang_mismatch_pen = 0.0
    if tradition == "sasang":
        form_sasang_id = (
            "sasang_taeyang" if "태양인" in category else
            "sasang_soyang" if "소양인" in category else
            "sasang_taeeum" if "태음인" in category else
            "sasang_soeum" if "소음인" in category else ""
        )
        dom_sasang_id = const_meta.get("id", "") if const_meta.get("system") == "sasang" else ""
        dom_sasang_pct = 100.0 if dom_sasang_id else 0.0
        if not dom_sasang_id and sasang_probs:
            dom_sasang_id = str(sasang_probs[0].get("constitution_id", ""))
            dom_sasang_pct = float(sasang_probs[0].get("probability_pct", 0.0))
        if form_sasang_id and dom_sasang_id and dom_sasang_pct >= 52.0:
            if form_sasang_id == dom_sasang_id:
                trad_boost = max(trad_boost, 0.095 * min(1.0, dom_sasang_pct / 85.0))
                notes.append("사상 전속 처방 일치")
            else:
                sasang_mismatch_pen = 0.38 * min(1.0, dom_sasang_pct / 80.0)
                notes.append("타 사상체질 전속 처방 감점")
    elif tradition == "shanghan" and yak_share >= 0.18:
        trad_boost = max(trad_boost, 0.045)
    elif tradition == "wenbing" and axis_coverage.get("axis_wenbing_mucosal", 0) >= 2 and axis_coverage.get("axis_modern_organ_neuro", 0) <= 2:
        trad_boost = max(trad_boost, 0.035)

    score = 0.72 + 0.24 * fav_share - 0.50 * caut_share + 0.15 * min(1.0, yak_share) + trad_boost - sasang_mismatch_pen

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
    category_text: str,
    comp_herbs: List[Dict[str, Any]],
    formula_thermal: float,
    z_diff: Dict[str, Any],
    herbs_index: Dict[str, Dict[str, Any]],
) -> Tuple[float, List[str]]:
    full_txt = f"{title_ko} {category_text} {indication_text}"
    active_all = z_diff["active_locations"] + z_diff["active_natures"]
    if not active_all:
        return 0.5, []

    tot_w = sum(max(10.0, x["score"]) for x in active_all) or 1.0
    tot_g = sum(max(0.2, float(x["grams"])) for x in comp_herbs) or 1.0
    herb_enriched = [
        (
            max(0.2, float(x["grams"])) / tot_g,
            _get_enriched_herb_category_text(
                herbs_index[x["herb_id"]]["korean_name"],
                herbs_index[x["herb_id"]]["category"],
            ),
        )
        for x in comp_herbs
        if x["herb_id"] in herbs_index
    ]

    hit_w = 0.0
    matched_zs: List[str] = []
    relevant_herb_mass = 0.0
    all_needed_cats: Set[str] = set()
    primary_loc = z_diff["active_locations"][0] if z_diff.get("active_locations") else None
    primary_loc_matched = False

    for x in active_all:
        zid = x["id"]
        zm = ZHENGSU_53_CATALOG[zid]
        w = max(10.0, x["score"])
        kws = list(dict.fromkeys(list(zm.get("ind_keywords", [])) + LPF_MULTILINEAGE_LEXICON.get(zid, [])))
        kw_hits = sum(1 for kw in kws if kw and kw in full_txt)
        hcats = zm.get("herb_cats", [])
        if not hcats:
            # Anatomical Location LPFs (ZS01..ZS20) carry no herb_cats, so normalize text match onto full [0, 0.96] range
            sub_s = 0.0 if kw_hits == 0 else min(0.96, 0.68 + 0.14 * (kw_hits - 1))
            if primary_loc and zid == primary_loc["id"] and kw_hits > 0:
                primary_loc_matched = True
        else:
            # Pathophysiological Nature LPFs (ZS21..ZS53): saturation-calibrated text + 1-cheop mass-weighted herb functional match
            txt_s = 0.0 if kw_hits == 0 else min(0.74, 0.52 + 0.12 * (kw_hits - 1))
            for hc in hcats:
                all_needed_cats.add(hc)
            h_mass_match = sum(
                w_sh for w_sh, h_txt in herb_enriched if any(hc in h_txt for hc in hcats)
            )
            cat_s = min(0.46, 0.95 * h_mass_match)
            sub_s = min(1.0, txt_s + cat_s)

        if sub_s >= 0.28:
            matched_zs.append(x["short_ko"])
        hit_w += w * sub_s

    recall = hit_w / tot_w
    # Primary anatomical compartment specificity: prevent CNS/stroke-rehab formulas from displacing renal/hepatic/GI formulas when CNS is inactive
    active_loc_ids = {x["id"] for x in z_diff.get("active_locations", [])}
    loc_spec_adj = 0.0
    if primary_loc and float(primary_loc["score"]) >= 280.0:
        loc_spec_adj += 0.038 if primary_loc_matched else -0.024
    if ("중풍" in full_txt or "뇌경색" in full_txt or "반신불수" in full_txt) and not (active_loc_ids & {"ZS01"}):
        loc_spec_adj -= 0.075

    # Precision / parsimony: fraction of formula's 1-cheop herb mass dedicated to patient's active LPF categories
    if all_needed_cats and herb_enriched:
        relevant_herb_mass = sum(
            w_sh for w_sh, h_txt in herb_enriched if any(hc in h_txt for hc in all_needed_cats)
        )
    else:
        relevant_herb_mass = 0.5
    n_h = len(comp_herbs)
    parsimony_adj = 0.08 * (relevant_herb_mass - 0.45) - 0.012 * max(0, n_h - 8) + loc_spec_adj

    # Thermal opposition check: patient_heat_index > 0 needs cooling formula (formula_thermal < 0)
    p_heat = float(z_diff["patient_heat_index"])
    desired_herb_therm = -p_heat
    if abs(p_heat) >= 0.22:
        therm_prod = desired_herb_therm * formula_thermal
        if therm_prod >= 0:
            therm_bonus = min(0.22, 0.32 * therm_prod)
        else:
            therm_bonus = max(-0.42, 0.65 * therm_prod)
    else:
        therm_bonus = 0.04

    score = max(0.05, min(0.99, 0.28 + 0.62 * recall + parsimony_adj + therm_bonus))
    return round(score, 4), matched_zs


def rank_oral_prescriptions(
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
    tradition_filter: str = "all",
    top_n: int = 15,
) -> List[Dict[str, Any]]:
    """
    Scores and ranks all 890 prescriptions on the unified Korean 1-cheop equivalent dosage scale
    with 2D (herb-count k × active-compound-breadth m) OLS orthogonal null standardization.
    """
    formulas = mech_index["formulas"]
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    gamma_gut = float(z_diff["gamma_gut_patient"])
    org_dem = z_diff["organ_demand"]
    const_meta = z_diff["constitution"]
    const_assess = z_diff.get("constitutional_assessment") or {}
    axis_cov = z_diff.get("axis_coverage") or {}
    yak_herbs = z_diff["yakjing_direct_herbs"]
    active_lpf_ids = {x["id"] for x in (z_diff.get("active_locations", []) + z_diff.get("active_natures", []))}
    allow_heavy_bolus = bool(active_lpf_ids & {"ZS33", "ZS53"})

    # First pass: compute raw TRS and raw Wing-Organ score across all 890 formulas, then deconfound
    # against (ln(1 + n_herbs), ln(1 + n_active_compounds)) via exact OLS residual standardization!
    n_f = len(formulas)
    pre_trs: List[Tuple[float, List[str]]] = []
    raw_wing_arr = np.zeros(n_f, dtype=np.float64)
    trs_arr = np.zeros(n_f, dtype=np.float64)
    design_X = np.ones((n_f, 3), dtype=np.float64)

    for idx_f, f in enumerate(formulas):
        trs_val, rev_g = _score_transcriptomic_reversal(f["s_sys"], f["s_gut"], v_pat, gamma_gut)
        pre_trs.append((trs_val, rev_g))
        trs_arr[idx_f] = trs_val

        s_org = _score_organ_alignment(f["organ_scores"], org_dem)
        raw_wing_arr[idx_f] = (
            0.60 * s_org
            + 0.20 * float(f["dual_convergence"])
            + 0.20 * float(f["clean_admet_fraction"])
        )
        design_X[idx_f, 1] = math.log1p(max(1, len(f["herbs"])))
        design_X[idx_f, 2] = math.log1p(max(1, int(f.get("n_active_compounds", 6))))

    if n_f >= 12:
        beta_trs, _, _, _ = np.linalg.lstsq(design_X, trs_arr, rcond=None)
        trs_resid = trs_arr - (design_X @ beta_trs)
        sd_trs = max(0.035, float(np.std(trs_resid)))
        z_trs_all = trs_resid / sd_trs

        beta_wing, _, _, _ = np.linalg.lstsq(design_X, raw_wing_arr, rcond=None)
        wing_resid = raw_wing_arr - (design_X @ beta_wing)
        sd_wing = max(0.025, float(np.std(wing_resid)))
        z_wing_all = wing_resid / sd_wing
    else:
        z_trs_all = np.zeros(n_f, dtype=np.float64)
        z_wing_all = np.zeros(n_f, dtype=np.float64)

    norm_filter = "modern_clinical" if tradition_filter == "guoyi" else tradition_filter
    scored: List[Dict[str, Any]] = []
    for idx_f, (f, (trs_val, rev_g)) in enumerate(zip(formulas, pre_trs)):
        if norm_filter not in ("all", "", None) and f["tradition"] != norm_filter:
            continue
        z_spec = float(z_trs_all[idx_f])
        s_trs_norm = 1.0 / (1.0 + math.exp(-0.95 * (z_spec - 0.10)))
        if trs_val <= 0:
            s_trs_norm *= 0.35

        s_zs, matched_zs = _score_clinical_zhengsu_alignment(
            f["indication"],
            f["korean_name"],
            f["category"],
            f["herbs"],
            float(f["thermal_valence"]),
            z_diff,
            herbs_idx,
        )
        # Blend raw organ alignment (55%) with complexity-deconfounded specificity (45%) so polypharmacy gets zero unfair boost
        z_wing = float(z_wing_all[idx_f])
        s_wing_deconf = 1.0 / (1.0 + math.exp(-0.85 * z_wing))
        s_wing_org = min(0.99, max(0.12, 0.55 * float(raw_wing_arr[idx_f]) + 0.45 * s_wing_deconf))

        s_const, const_notes = _score_constitutional_compatibility(
            f["herbs"], f["category"], f["tradition"], const_meta, const_assess, yak_herbs, axis_cov
        )

        bolus_pen = 0.055 if (f.get("is_batch_bolus") and not allow_heavy_bolus) else 0.0
        # Guard acute resuscitation/emetic/drastic-cathartic/suppository formulas in routine oral decoction ranking unless acute/icteric LPF active
        ko_nm = f["korean_name"]
        if any(tok in ko_nm for tok in ("과체산", "파두단", "감수천일환", "사향산", "밀전도방", "저담즙방", "우황청심원", "자설", "지보단")) and not (active_lpf_ids & {"ZS33", "ZS45", "ZS49", "ZS51"}):
            bolus_pen += 0.085
        elif "웅담산" in ko_nm and not (active_lpf_ids & {"ZS08", "ZS33"}):
            bolus_pen += 0.070
        if "타 사상체질 전속 처방 감점" in const_notes:
            bolus_pen += 0.065

        composite = max(0.05, 0.38 * s_zs + 0.32 * s_trs_norm + 0.16 * s_wing_org + 0.14 * s_const - bolus_pen)

        d_badge = f.get("dosage_basis_badge_ko", "")
        herb_part = " · ".join(f"{h['herb_name']} {h['grams']:g}g" for h in f["herbs"][:8]) + (" …" if len(f["herbs"]) > 8 else "")
        herb_summary = f"{herb_part} [{d_badge}]" if d_badge else herb_part

        scored.append({
            "formula_id": f["formula_id"],
            "slug": f["slug"],
            "korean_name": f["korean_name"],
            "tradition": f["tradition"],
            "category": f["category"],
            "indication": f["indication"],
            "herbs": f["herbs"],
            "dosage_regime": f.get("dosage_regime", "kr_1cheop_standard"),
            "dosage_kappa": f.get("dosage_kappa", 1.0),
            "raw_total_grams": f.get("raw_total_grams", 0.0),
            "korean_1cheop_total_grams": f.get("korean_1cheop_total_grams", 0.0),
            "dosage_basis_badge_ko": d_badge,
            "herb_summary_ko": herb_summary,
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
        pool_size = max(40, len(top_slice))
        logits = np.array([x["composite_score"] * 9.5 for x in scored[:pool_size]], dtype=np.float64)
        logits -= np.max(logits)
        probs = np.exp(logits) / (np.sum(np.exp(logits)) + 1e-9)
        for idx_r, row in enumerate(top_slice):
            row["rank"] = idx_r + 1
            row["posterior_prob_pct"] = round(float(probs[idx_r]) * 100.0, 2)
            row["confidence_grade"] = (
                "High (LPF-Endotype & Transcriptome Concordant)"
                if (row["s_zhengsu"] >= 0.62 and row["z_spec"] >= 0.8)
                else ("Moderate (Partial Endotype Concordance)" if row["composite_score"] >= 0.56 else "Exploratory")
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
        if hid in base_hids or hid in caut_set or hid in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS:
            continue
        if p_heat > 0.35 and h_meta["thermal_valence"] > 0.45:
            continue
        if p_heat < -0.35 and h_meta["thermal_valence"] < -0.45:
            continue
        # Quick pre-filter on unreversed or high-demand genes (Korean 1-cheop +6.0g standard addition)
        cand_comp = base_comp + [(hid, 6.0, h_meta["default_processing"])]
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
        cand_comp = base_comp + [(hid, 6.0, h_meta["default_processing"])]
        rev_note = f"미역전 표적({', '.join(newly_rev[:3])}) 추가 역전" if newly_rev else f"{h_meta['category']} 보강"
        proposals.append({
            "mod_type": "+가미 (Addition)",
            "action_ko": f"+ {h_meta['korean_name']} 6g ({h_meta['category']})",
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

    # Exclude toxic/extreme cathartic/mineral herbs AND parenteral-only GI-degraded biologics from oral de novo synthesis
    excluded_denovo = (
        {"H73", "H74", "H75", "H76", "H84", "H85", "H86", "H90", "H92", "H93", "H126", "H138", "H141", "H202"}
        | PARENTERAL_ONLY_BIOLOGIC_HERB_IDS
        | caut_set
    )

    role_templates = [
        ("Primary Driver (주표적 역전 주약)", 10.0),
        ("Synergistic Co-Driver (보조 경로 확장)", 8.0),
        ("Compartment Modulator (장기 귀경 보강)", 6.0),
        ("Dual-Axis Harmonizer (전신·장내미생물 조율)", 6.0),
        ("PK/ADMET Stabilizer (가용화·안전성 완충)", 4.0),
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
        "title_ko": f"[QTMIG De Novo Oral Synthesis] {z_diff['composite_syndrome_ko']} 표적 {len(chosen)}미 자율배오",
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
# 8. Independent Parenteral Single-Herb (단방 1미) & Few-Herb (2~3미 소수 복합)
#    Multi-Solvent Extraction Probabilistic Inference Engine
# ==============================================================================
# Hard parenteral exclusion set: toxic aconites/cathartics, insoluble minerals/shells, and crude foreign-protein animal/insect/fermented matrices.
# All remaining ~180 botanical Materia Medica in the 220-herb pharmacopoeia are dynamically screened across 8 extraction regimes!
NON_INJECTABLE_HERB_EXCLUSIONS: Set[str] = (
    {
        # Toxic aconites, drastic cathartics, vesicant seeds, muscarinic/aristolochic irritants
        "H32", "H47", "H50", "H56", "H59", "H73", "H74", "H75", "H76", "H77",
        "H93", "H124", "H136", "H138", "H141", "H174", "H175", "H192", "H194",
        # Raw minerals, salts, clays, calcined shells
        "H46", "H49", "H54", "H63", "H64", "H70", "H71", "H144", "H150", "H202", "H217",
        # Fermented / crude food matrices
        "H65", "H86", "H88", "H92", "H179", "H184",
    }
    | ORAL_ONLY_ANIMAL_HERB_IDS
    | PARENTERAL_ONLY_BIOLOGIC_HERB_IDS  # Evaluated separately in Track D-3 Purified Venom & Animal-Cell Biologics!
)

# Anatomical / Somato-Autonomic Segmental Acupoint & Perilesional Target Guide for all 20 Location Zhengsu
SEGMENTAL_ACUPOINT_GUIDE: Dict[str, str] = {
    "ZS01": "백회(GV20)·풍지(GB20)·심수(BL15) 두경부·자율신경 경혈 약침",
    "ZS02": "심수(BL15)·궐음수(BL14)·내관(PC6)·단중(CV17) 심혈관 분절 약침",
    "ZS03": "폐수(BL13)·정천(EX-B1)·단중(CV17) 호흡기 분절 경혈 약침",
    "ZS04": "비수(BL20)·중완(CV12)·족삼리(ST36) 비위 자율신경 분절 약침",
    "ZS05": "간수(BL18)·기문(LR14)·태충(LR3) 간담 분절 경혈 약침",
    "ZS06": "신수(BL23)·지실(BL52)·관원(CV4) 신·내분비 분절 경혈 약침",
    "ZS07": "위수(BL21)·중완(CV12)·양구(ST34)·족삼리(ST36) 위점막·미주신경 분절 약침",
    "ZS08": "담수(BL19)·일월(GB24)·양릉천(GB34) 담도 분절 경혈 약침",
    "ZS09": "소장수(BL27)·관원(CV4)·하거허(ST39) 하복 분절 경혈 약침",
    "ZS10": "대장수(BL25)·천추(ST25)·상거허(ST37) 장관 분절 경혈 약침",
    "ZS11": "방광수(BL28)·중극(CV3)·삼음교(SP6) 비뇨 분절 경혈 약침",
    "ZS12": "관원(CV4)·차료(BL32)·자궁(EX-CA1)·삼음교(SP6) 골반·생식 분절 약침",
    "ZS13": "신수(BL23)·차료(BL32)·회음·관원(CV4) 골반저·생식 분절 약침",
    "ZS14": "단중(CV17)·폐수(BL13)·궐음수(BL14)·내관(PC6) 흉격 상초 약침",
    "ZS15": "관원(CV4)·기해(CV6)·차료(BL32) 하복·골반 미세순환 약침",
    "ZS16": "대추(GV14)·풍문(BL12)·합곡(LI4) 표부 면역·체온조절 경혈 약침",
    "ZS17": "간수(BL18)·담수(BL19)·지구(TE6) 소양·림프 경계 분절 약침",
    "ZS18": "병소 주위 피내·피하 약침 및 곡지(LI11)·혈해(SP10) 항염 약침",
    "ZS19": "이환 경락 아시혈(阿是穴)·협척혈(夾脊穴) 신경주위·근막 약침",
    "ZS20": "이환 관절강 주위·활막 병소 국소 주사 및 근골 아시혈 약침",
}

CANDIDATE_PARENTERAL_EXTRACTION_REGIMES: List[Tuple[str, float, str]] = [
    ("steam_distillation", 70.0, "saline_wfi"),
    ("water_alcohol_precip", 80.0, "saline_wfi"),
    ("water_ultrafiltered", 70.0, "saline_wfi"),
    ("ethanol_gradient", 30.0, "saline_wfi"),
    ("ethanol_gradient", 70.0, "saline_wfi"),
    ("supercritical_co2_etoh", 70.0, "cosolvent_micellar"),
    ("ethyl_acetate", 70.0, "cosolvent_micellar"),
    ("nades_choline_lactic", 70.0, "saline_wfi"),
]


def _compute_parenteral_organ_scores(parenteral_gene_sig: Dict[str, float]) -> Dict[str, float]:
    """Computes Stage 8 6-organ tropism strictly from parenteral bioavailability (zero luminal gut-microbiome inflation)."""
    scores: Dict[str, float] = {}
    for org_name, ogenes in ORGAN_GENE_ATLAS.items():
        vals = [min(0.99, abs(float(parenteral_gene_sig.get(g, 0.0)))) for g in ogenes]
        scores[org_name] = round(float(sum(vals)) / max(len(ogenes), 1), 4)
    return scores


def _get_or_build_parenteral_herb_method_unit(
    hid: str,
    h_meta: Dict[str, Any],
    m_id: str,
    etoh_pct: float,
    route_id: str,
    veh: str,
    intact_tgt_by_comp: Dict[str, List[Tuple[str, int, float]]],
    p_pool_cache: Dict[Tuple[str, str, float, str, str], Optional[Dict[str, Any]]],
) -> Optional[Dict[str, Any]]:
    """Precomputes and memoizes thermodynamic extraction yield, 0.22 um retention, Wing A+B signature, and safety QSAR for (herb, method, route)."""
    ckey = (hid, m_id, float(etoh_pct), route_id, veh)
    if ckey in p_pool_cache:
        return p_pool_cache[ckey]

    pcfg = normalize_parenteral_config({
        "extraction_method": m_id,
        "ethanol_pct": etoh_pct,
        "parenteral_subtype": route_id,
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
    weighted_ra_sum = 0.0
    parenteral_gene_sig: Dict[str, float] = {}
    f_sys = float(pcfg.get("f_sys", 0.84))
    f_depot = float(pcfg.get("f_depot", 1.0))

    comp_ext_cache: Dict[Tuple[str, str, float], Dict[str, Any]] = _ENGINE_MEM_CACHE.setdefault("parenteral_comp_ext", {})
    for c in h_meta["compounds"]:
        raw_mg = float(c["base_mg"]) * 0.20
        ce_key = (c["smiles"], m_id, float(etoh_pct))
        if ce_key not in comp_ext_cache:
            # Compute unit-normalized (1.0 mg) extraction thermodynamics once per unique compound & solvent!
            comp_ext_cache[ce_key] = compute_compound_extraction_profile(
                c["smiles"], c["compound_name"], c["structural_class"], 1.0, pcfg
            )
        base_ext = comp_ext_cache[ce_key]
        if base_ext["filter_status"] != "Retained_Sterile_Injectable":
            filtered_comps.append(f"{c['compound_name']}({base_ext['filter_status'].replace('Filtered_', '')})")
            continue
        eff_mg = raw_mg * float(base_ext["eta_total"])
        if eff_mg <= 1e-4:
            continue
        tot_extracted_mg += eff_mg
        weighted_ra_sum += eff_mg * float(base_ext.get("hsp_ra", 6.0))
        retained_comps.append(f"{c['compound_name']} ({eff_mg:.2f}mg, 수율 {base_ext['eta_total'] * 100:.0f}%)")

        saf = evaluate_parenteral_compound_safety(c["smiles"], c["compound_name"], c["structural_class"], eff_mg, pcfg)
        max_mrgprx2 = max(max_mrgprx2, float(saf["mrgprx2_anaphylactoid_risk"]))
        max_hemo = max(max_hemo, float(saf["saponin_hemolysis_risk"]))
        max_precip = max(max_precip, float(saf["wfi_precipitation_risk"]))

        eta_w = min(1.0, 0.34 + 1.15 * float(base_ext["eta_total"]))
        # Wing A: intact blood-circulating glycosides/alkaloids + directly active aglycones/volatiles
        for gsym, rsign, bprob in intact_tgt_by_comp.get(c["compound_name"].lower(), []):
            parenteral_gene_sig[gsym] = float(np.clip(
                parenteral_gene_sig.get(gsym, 0.0) + rsign * bprob * eta_w * f_sys,
                -1.25,
                1.25,
            ))
        for gsym, sval in h_meta["s_sys"].items():
            if not base_ext["is_glycoside"]:
                parenteral_gene_sig[gsym] = float(np.clip(
                    parenteral_gene_sig.get(gsym, 0.0) + float(sval) * eta_w * 0.88 * f_sys,
                    -1.25,
                    1.25,
                ))

        # Wing B: local acupoint / perilesional neuro-immune & microvascular depot + biliary axis
        is_vol = float(base_ext["steam_volatility_idx"]) >= 0.08
        tag_key = "volatile_nociceptor" if is_vol else ("terpene_saponin_trophic" if base_ext["is_glycoside"] else "phenolic_antioxidant")
        for r_tag, _, _, _, g_l4, r_sgn, r_conf, _ in PARENTERAL_WING_B_RULES:
            if r_tag == tag_key:
                parenteral_gene_sig[g_l4] = float(np.clip(
                    parenteral_gene_sig.get(g_l4, 0.0) + r_sgn * r_conf * 0.32 * eta_w * f_depot,
                    -1.25,
                    1.25,
                ))

    safety_cap = 0.36 if route_id == "intravenous" else 0.52
    if not retained_comps or tot_extracted_mg < 0.06 or max(max_mrgprx2, max_hemo, max_precip) >= safety_cap:
        p_pool_cache[ckey] = None
        return None

    method_label = pcfg["extraction_short_ko"]
    if m_id == "ethanol_gradient":
        method_label = f"{int(round(etoh_pct))}% 에탄올 맞춤추출"

    mean_ra = weighted_ra_sum / max(tot_extracted_mg, 1e-6)
    organ_scores_inj = _compute_parenteral_organ_scores(parenteral_gene_sig)

    unit = {
        "pcfg": pcfg,
        "method_id": m_id,
        "method_label_ko": method_label,
        "ethanol_pct": float(etoh_pct),
        "vehicle_id": veh,
        "vehicle_label_ko": "HP-β-CD/공용매 가용화" if veh == "cosolvent_micellar" else "0.9% NaCl WFI",
        "retained_comps": retained_comps[:3],
        "filtered_comps": filtered_comps[:2],
        "max_mrgprx2": round(max_mrgprx2, 3),
        "max_hemo": round(max_hemo, 3),
        "max_precip": round(max_precip, 3),
        "tot_extracted_mg": round(tot_extracted_mg, 2),
        "mean_hsp_ra": round(mean_ra, 2),
        "parenteral_gene_sig": parenteral_gene_sig,
        "organ_scores_inj": organ_scores_inj,
    }
    p_pool_cache[ckey] = unit
    return unit


def evaluate_pharmacopuncture_feasibility_and_proposals(
    z_diff: Dict[str, Any],
    mech_index: Dict[str, Any],
    preferred_route: str = "auto",
) -> Dict[str, Any]:
    """
    Independent Parenteral Extraction Composition Probabilistic Inference Engine (`단방 1미 · 소수 2~3미 약침 추출 구성 추론`).

    Does NOT convert classical oral multi-herb prescriptions into injections. Instead, directly couples the patient's
    53-Zhengsu differentiation (`병위·병성`), constitutional safety prior, and `v_patient` transcriptomic demand with
    `parenteral_extraction_engine.py` across ~180 botanical Materia Medica × 8 extraction processes to infer:
      1. `single_herb_ranked`: Top probabilistically ranked Single-Herb (`단방 1미`) extraction compositions.
      2. `few_herb_compositions`: Top de novo 2-Herb (`2미`) and 3-Herb (`3미`) extraction compositions with optimized
         gram ratios (`2:1`, `1:1`, `3:2:1`) and either Same-Solvent Co-Extraction (`동일공법 공추출`) or Dual-Fraction
         Sterile Blending (`증류 정유분획 + 수침 수용성분획 이원추출 무균배합`).
      3. Quantitative Parenteral Mechanistic Coverage (`parenteral_coverage_pct`), Segmental Acupoint Target Guide,
         and 3-Tier Clinical Role assessment.
    """
    herbs_idx = mech_index["herbs"]
    v_pat = z_diff["v_patient_signature"]
    org_dem = z_diff["organ_demand"]
    act_locs = z_diff["active_locations"]
    act_nats = z_diff["active_natures"]
    const_meta = z_diff["constitution"]
    caut_set = set(const_meta.get("caution_herbs", []))
    fav_set = set(const_meta.get("favored_herbs", []))
    yak_set = set(z_diff.get("yakjing_direct_herbs", []))

    loc_tiers = [ZHENGSU_53_CATALOG[x["id"]]["parenteral_loc_tier"] for x in act_locs]
    has_high_depot_loc = any(t == "local_depot_high" for t in loc_tiers)
    all_luminal_chronic = bool(loc_tiers) and all(t == "oral_luminal_mandatory" for t in loc_tiers)

    nat_fit_scores = [float(ZHENGSU_53_CATALOG[x["id"]]["parenteral_fit"]) for x in act_nats] or [0.0]
    mean_nat_fit = float(np.mean(nat_fit_scores))
    def_idx = float(z_diff["patient_deficiency_index"])
    gamma_gut = float(z_diff["gamma_gut_patient"])
    p_heat = float(z_diff["patient_heat_index"])

    # Determine target parenteral route (auto clinical selection or explicit user override)
    valid_routes = {"acupoint_pharmacopuncture", "intra_articular_local", "intramuscular_sc", "intravenous"}
    if preferred_route in valid_routes:
        recommended_route = preferred_route
    else:
        recommended_route = (
            "intra_articular_local"
            if any(x["id"] == "ZS20" for x in act_locs[:2]) and has_high_depot_loc
            else "acupoint_pharmacopuncture"
        )

    # Build anatomical / segmental acupoint target recommendation from active Location Zhengsu
    acupoint_targets = [
        SEGMENTAL_ACUPOINT_GUIDE[x["id"]]
        for x in act_locs[:3]
        if x["id"] in SEGMENTAL_ACUPOINT_GUIDE
    ]
    segmental_acupoint_guide_ko = (
        " / ".join(acupoint_targets)
        if acupoint_targets
        else "주증상 관련 배수혈(背兪穴)·모혈(募穴) 및 아시혈 경혈 약침"
    )

    # Index parenteral intact targets by compound name
    intact_tgt_by_comp: Dict[str, List[Tuple[str, int, float]]] = {}
    for _, cname, _, gsym, _, pval, rsign, _ in PARENTERAL_INTACT_CURATED_TARGETS:
        intact_tgt_by_comp.setdefault(cname.lower(), []).append(
            (gsym.upper(), int(rsign), min(0.95, 0.55 + 0.14 * (float(pval) - 5.5)))
        )

    p_pool_cache: Dict[Tuple[str, str, float, str, str], Optional[Dict[str, Any]]] = _ENGINE_MEM_CACHE.setdefault(
        "parenteral_pool_v2", {}
    )

    # Screen all ~180 eligible botanical herbs across 8 MODE 05 extraction regimes
    all_unit_evals: List[Dict[str, Any]] = []
    screened_botanical_count = 0

    for hid, h_meta in herbs_idx.items():
        if hid in NON_INJECTABLE_HERB_EXCLUSIONS:
            continue
        screened_botanical_count += 1
        if hid in caut_set:
            continue
        if p_heat > 0.42 and float(h_meta["thermal_valence"]) > 0.50:
            continue
        if p_heat < -0.42 and float(h_meta["thermal_valence"]) < -0.50:
            continue

        for m_id, etoh_pct, veh in CANDIDATE_PARENTERAL_EXTRACTION_REGIMES:
            unit = _get_or_build_parenteral_herb_method_unit(
                hid, h_meta, m_id, etoh_pct, recommended_route, veh, intact_tgt_by_comp, p_pool_cache
            )
            if unit is None:
                continue

            p_trs, p_rev = _score_transcriptomic_reversal(unit["parenteral_gene_sig"], {}, v_pat, 0.0)
            if p_trs <= 0.01:
                continue
            s_org_inj = _score_organ_alignment(unit["organ_scores_inj"], org_dem)
            max_risk = max(unit["max_mrgprx2"], unit["max_hemo"], unit["max_precip"])
            safety_margin = 1.0 - 0.60 * max_risk
            yield_norm = min(1.0, unit["tot_extracted_mg"] / 3.2)
            const_yak_bonus = (0.035 if hid in fav_set else 0.0) + (0.045 if hid in yak_set else 0.0)
            # Constitutional allergy sensitivity penalty for Wang Qi allergic constitution (특름질)
            if const_meta.get("id") in ("wangqi_tebing", "wq_allergic"):
                safety_margin -= 0.15 * unit["max_mrgprx2"]

            raw_utility = (
                0.54 * p_trs
                + 0.18 * s_org_inj
                + 0.18 * safety_margin
                + 0.10 * yield_norm
                + const_yak_bonus
            )
            all_unit_evals.append({
                "hid": hid,
                "herb_name": h_meta["korean_name"],
                "category": h_meta["category"],
                "yakjing_juchi": h_meta.get("yakjing_juchi", ""),
                "unit": unit,
                "trs_parenteral": round(p_trs, 4),
                "s_organ_inj": round(s_org_inj, 4),
                "reversed_genes": p_rev,
                "safety_margin": round(safety_margin, 4),
                "raw_utility": raw_utility,
            })

    # Null distribution stats across all valid single-herb extraction candidates for Z_spec_inj
    trs_pool = np.array([x["trs_parenteral"] for x in all_unit_evals], dtype=np.float64) if all_unit_evals else np.array([0.0])
    mu_inj1 = float(np.mean(trs_pool))
    sd_inj1 = max(0.035, float(np.std(trs_pool)))

    # Group by herb -> best extraction method + top alternate extraction methods for that herb
    by_herb_units: Dict[str, List[Dict[str, Any]]] = {}
    for ev in sorted(all_unit_evals, key=lambda x: x["raw_utility"], reverse=True):
        by_herb_units.setdefault(ev["hid"], []).append(ev)

    single_herb_candidates: List[Dict[str, Any]] = []
    for hid, ev_list in by_herb_units.items():
        best = ev_list[0]
        u = best["unit"]
        alt_methods = [
            f"{alt['unit']['method_label_ko']}(TRS {alt['trs_parenteral']:.3f})"
            for alt in ev_list[1:3]
        ]
        z_inj = round((best["trs_parenteral"] - mu_inj1) / sd_inj1, 2)
        max_risk = max(u["max_mrgprx2"], u["max_hemo"], u["max_precip"])
        single_herb_candidates.append({
            "composition_kind": "single_1herb",
            "design_type": "단방 추출 약침 (1미 최적 용매·공법 매칭)",
            "herbs_ko": f"{best['herb_name']} 단방 (10g 기준 추출)",
            "herb_ids": [hid],
            "herb_weights": [{"herb_id": hid, "herb_name": best["herb_name"], "grams": 10.0}],
            "herb_count": 1,
            "category": best["category"],
            "extraction_method": u["method_id"],
            "extraction_label_ko": u["method_label_ko"],
            "alternate_extractions_ko": alt_methods,
            "co_extraction_mode_ko": "단일 원약재 순수 추출 (공침전 ΔHSP=0)",
            "ethanol_pct": u["ethanol_pct"],
            "route_id": recommended_route,
            "route_label_ko": u["pcfg"]["route_short_ko"],
            "vehicle_id": u["vehicle_id"],
            "vehicle_label_ko": u["vehicle_label_ko"],
            "extracted_active_mg_per_ml": u["tot_extracted_mg"],
            "retained_compounds": u["retained_comps"],
            "filtered_out": u["filtered_comps"],
            "trs_parenteral": best["trs_parenteral"],
            "z_spec_inj": z_inj,
            "organ_alignment": best["s_organ_inj"],
            "reversed_genes": best["reversed_genes"][:7],
            "mrgprx2_risk": u["max_mrgprx2"],
            "hemolysis_risk": u["max_hemo"],
            "wfi_precip_risk": u["max_precip"],
            "safety_grade": "Clean_Optimal" if max_risk < 0.28 else "Acupoint_IM_Eligible",
            "rank_score": round(best["raw_utility"], 4),
            "rationale_ko": (
                f"{best['category']} · 비경구 직격 역전({', '.join(best['reversed_genes'][:3]) or '항염·미세순환'})"
                + (f" · 《약징》 {best['yakjing_juchi'][:26]}" if best["yakjing_juchi"] else "")
            ),
            "_gene_sig": u["parenteral_gene_sig"],
            "_mean_ra": u["mean_hsp_ra"],
        })

    single_herb_candidates.sort(key=lambda x: x["rank_score"], reverse=True)
    # Compute Softmax Posterior Probability P_inj(%) across top 35 single-herb extraction candidates
    if single_herb_candidates:
        s_pool = single_herb_candidates[:35]
        s_logits = np.array([x["rank_score"] * 10.5 for x in s_pool], dtype=np.float64)
        s_logits -= np.max(s_logits)
        s_probs = np.exp(s_logits) / (np.sum(np.exp(s_logits)) + 1e-9)
        for idx_s, item in enumerate(single_herb_candidates[:12]):
            item["rank"] = idx_s + 1
            item["posterior_prob_pct"] = round(float(s_probs[idx_s]) * 100.0, 2)

    # --------------------------------------------------------------------------
    # Synthesize De Novo Few-Herb (2-Herb & 3-Herb) Parenteral Extraction Compositions
    # --------------------------------------------------------------------------
    safety_limit_multi = 0.35 if recommended_route == "intravenous" else 0.50
    by_method_key: Dict[Tuple[str, float, str], List[Dict[str, Any]]] = {}
    for ev in sorted(all_unit_evals, key=lambda x: x["raw_utility"], reverse=True):
        u = ev["unit"]
        mkey = (u["method_id"], u["ethanol_pct"], u["vehicle_id"])
        lst = by_method_key.setdefault(mkey, [])
        if len(lst) < 10 and all(x["hid"] != ev["hid"] for x in lst):
            lst.append(ev)

    few_herb_raw: List[Dict[str, Any]] = []

    def _eval_multi_same_solvent(
        items_ev: List[Dict[str, Any]],
        grams_tuple: Tuple[float, ...],
        ratio_tag: str,
    ) -> Optional[Dict[str, Any]]:
        tot_g = sum(grams_tuple)
        shares = [g / tot_g for g in grams_tuple]
        u0 = items_ev[0]["unit"]
        # Hansen HSP co-extraction dispersion check: closer mean_hsp_ra => lower co-precipitation penalty
        ras = [ev["unit"]["mean_hsp_ra"] for ev in items_ev]
        ra_spread = max(ras) - min(ras)
        coprecip_add = 0.025 * (len(items_ev) - 1) + 0.012 * max(0.0, ra_spread - 2.5)
        comb_mrg = round(min(0.95, max(ev["unit"]["max_mrgprx2"] * (0.75 + 0.5 * sh) for ev, sh in zip(items_ev, shares)) + 0.03 * (len(items_ev) - 1)), 3)
        comb_hem = round(min(0.95, sum(ev["unit"]["max_hemo"] * sh for ev, sh in zip(items_ev, shares)) + 0.03 * (len(items_ev) - 1)), 3)
        comb_prc = round(min(0.95, max(ev["unit"]["max_precip"] for ev in items_ev) + coprecip_add), 3)
        if max(comb_mrg, comb_hem, comb_prc) >= safety_limit_multi:
            return None

        merged_sig: Dict[str, float] = {}
        all_genes = set().union(*(ev["unit"]["parenteral_gene_sig"].keys() for ev in items_ev))
        # Sub-linear Hill concentration scaling across multi-herb shares
        scale_k = 1.28 if len(items_ev) == 2 else 1.42
        for gsym in all_genes:
            acc = sum((sh ** 0.80) * ev["unit"]["parenteral_gene_sig"].get(gsym, 0.0) for ev, sh in zip(items_ev, shares))
            merged_sig[gsym] = float(np.clip(scale_k * acc, -1.30, 1.30))

        p_trs, p_rev = _score_transcriptomic_reversal(merged_sig, {}, v_pat, 0.0)
        if p_trs <= 0.03:
            return None
        org_sc = _score_organ_alignment(_compute_parenteral_organ_scores(merged_sig), org_dem)
        max_r = max(comb_mrg, comb_hem, comb_prc)
        saf_m = 1.0 - 0.60 * max_r
        hsp_compat = round(max(0.55, min(0.99, 1.0 - 0.055 * ra_spread)), 2)
        tot_mg = round(sum(ev["unit"]["tot_extracted_mg"] * sh for ev, sh in zip(items_ev, shares)) * (1.12 if len(items_ev) == 2 else 1.18), 2)
        # Reward genuine complementarity over single-herb baseline (enforce parenteral parsimony: no redundant herb dilution)
        best_single_trs = max(ev["trs_parenteral"] for ev in items_ev)
        if p_trs < best_single_trs - 0.002:
            return None
        synergy_gain = max(0.0, p_trs - best_single_trs)
        util = 0.54 * p_trs + 0.16 * org_sc + 0.18 * saf_m + 0.07 * hsp_compat + 0.05 * min(1.0, tot_mg / 3.5) + 0.35 * synergy_gain

        n_k = len(items_ev)
        herbs_label = " + ".join(f"{ev['herb_name']} {g:g}g" for ev, g in zip(items_ev, grams_tuple))
        ret_merged: List[str] = []
        flt_merged: List[str] = []
        for ev in items_ev:
            if ev["unit"]["retained_comps"]:
                ret_merged.append(f"[{ev['herb_name']}] {ev['unit']['retained_comps'][0]}")
            if ev["unit"]["filtered_comps"]:
                flt_merged.append(ev["unit"]["filtered_comps"][0])

        return {
            "composition_kind": f"multi_{n_k}herb_coextract",
            "design_type": f"{n_k}미 동일용매 공추출 약침 ({ratio_tag})",
            "herbs_ko": f"{herbs_label} ({ratio_tag})",
            "herb_ids": [ev["hid"] for ev in items_ev],
            "herb_weights": [
                {"herb_id": ev["hid"], "herb_name": ev["herb_name"], "grams": float(g)}
                for ev, g in zip(items_ev, grams_tuple)
            ],
            "herb_count": n_k,
            "extraction_method": u0["method_id"],
            "extraction_label_ko": u0["method_label_ko"],
            "co_extraction_mode_ko": f"동일공법 공추출 (Hansen 용매호환도 {int(hsp_compat * 100)}%)",
            "hsp_compatibility": hsp_compat,
            "ethanol_pct": u0["ethanol_pct"],
            "route_id": recommended_route,
            "route_label_ko": u0["pcfg"]["route_short_ko"],
            "vehicle_id": u0["vehicle_id"],
            "vehicle_label_ko": u0["vehicle_label_ko"],
            "extracted_active_mg_per_ml": tot_mg,
            "retained_compounds": ret_merged[:4],
            "filtered_out": flt_merged[:2],
            "trs_parenteral": round(p_trs, 4),
            "synergy_delta_trs": round(p_trs - best_single_trs, 4),
            "z_spec_inj": round((p_trs - mu_inj1) / sd_inj1, 2),
            "organ_alignment": round(org_sc, 4),
            "reversed_genes": p_rev[:8],
            "mrgprx2_risk": comb_mrg,
            "hemolysis_risk": comb_hem,
            "wfi_precip_risk": comb_prc,
            "safety_grade": "Clean_Optimal" if max_r < 0.28 else "Acupoint_IM_Eligible",
            "rank_score": round(util, 4),
            "rationale_ko": f"단방 최고 TRS 대비 ΔTRS {p_trs - best_single_trs:+.4f} 상보 역전 ({', '.join(p_rev[:4])})",
        }

    for _, m_list in by_method_key.items():
        # Top 2-herb co-extractions with ratio optimization (2:1 vs 1:1)
        for i in range(min(5, len(m_list))):
            for j in range(i + 1, min(7, len(m_list))):
                best_pair = None
                for g_tup, r_tag in (((8.0, 4.0), "2:1 주·보 배합"), ((6.0, 6.0), "1:1 등량 배합")):
                    cand_p = _eval_multi_same_solvent([m_list[i], m_list[j]], g_tup, r_tag)
                    if cand_p and (best_pair is None or cand_p["rank_score"] > best_pair["rank_score"]):
                        best_pair = cand_p
                if best_pair is not None:
                    few_herb_raw.append(best_pair)

        # Top 3-herb co-extractions with ratio optimization (3:2:1 balanced vs 4:2:1 sovereign-focused)
        for i in range(min(3, len(m_list))):
            for j in range(i + 1, min(5, len(m_list))):
                for k in range(j + 1, min(6, len(m_list))):
                    best_triad = None
                    for g_tup, r_tag in (((6.0, 4.0, 2.0), "3:2:1 표적·협동·안정"), ((8.0, 4.0, 2.0), "4:2:1 주약집중 배합")):
                        cand_t = _eval_multi_same_solvent([m_list[i], m_list[j], m_list[k]], g_tup, r_tag)
                        if cand_t and (best_triad is None or cand_t["rank_score"] > best_triad["rank_score"]):
                            best_triad = cand_t
                    if best_triad is not None:
                        few_herb_raw.append(best_triad)

    # Also evaluate Dual-Fraction Sterile Blending (수증기 증류 정유분획 1미 + 수침법 수용성분획 1미 → 무균 혼합)
    steam_top = by_method_key.get(("steam_distillation", 70.0, "saline_wfi"), [])[:3]
    wap_top = by_method_key.get(("water_alcohol_precip", 80.0, "saline_wfi"), [])[:3]
    for sv in steam_top:
        for wv in wap_top:
            if sv["hid"] == wv["hid"]:
                continue
            comb_mrg = round(min(0.95, max(sv["unit"]["max_mrgprx2"], wv["unit"]["max_mrgprx2"]) + 0.03), 3)
            comb_hem = round(min(0.95, 0.5 * (sv["unit"]["max_hemo"] + wv["unit"]["max_hemo"]) + 0.02), 3)
            comb_prc = round(min(0.95, max(sv["unit"]["max_precip"], wv["unit"]["max_precip"]) + 0.04), 3)
            if max(comb_mrg, comb_hem, comb_prc) >= safety_limit_multi:
                continue
            merged_sig = {}
            for gsym in set(sv["unit"]["parenteral_gene_sig"].keys()) | set(wv["unit"]["parenteral_gene_sig"].keys()):
                merged_sig[gsym] = float(np.clip(
                    0.65 * sv["unit"]["parenteral_gene_sig"].get(gsym, 0.0)
                    + 0.65 * wv["unit"]["parenteral_gene_sig"].get(gsym, 0.0),
                    -1.30,
                    1.30,
                ))
            p_trs, p_rev = _score_transcriptomic_reversal(merged_sig, {}, v_pat, 0.0)
            best_s = max(sv["trs_parenteral"], wv["trs_parenteral"])
            if p_trs <= best_s + 0.008:
                continue
            org_sc = _score_organ_alignment(_compute_parenteral_organ_scores(merged_sig), org_dem)
            max_r = max(comb_mrg, comb_hem, comb_prc)
            saf_m = 1.0 - 0.60 * max_r
            tot_mg = round(0.5 * (sv["unit"]["tot_extracted_mg"] + wv["unit"]["tot_extracted_mg"]) * 1.15, 2)
            util = 0.55 * p_trs + 0.16 * org_sc + 0.18 * saf_m + 0.11 * min(1.0, tot_mg / 3.2) + 0.35 * (p_trs - best_s)
            few_herb_raw.append({
                "composition_kind": "multi_2herb_dual_fraction",
                "design_type": "2미 이원분획 무균배합 약침 (증류분획 + 수침분획)",
                "herbs_ko": f"{sv['herb_name']} 6g(증류) + {wv['herb_name']} 6g(수침)",
                "herb_ids": [sv["hid"], wv["hid"]],
                "herb_weights": [
                    {"herb_id": sv["hid"], "herb_name": sv["herb_name"], "grams": 6.0},
                    {"herb_id": wv["hid"], "herb_name": wv["herb_name"], "grams": 6.0},
                ],
                "herb_count": 2,
                # Maps to supercritical_co2_etoh + cosolvent_micellar in single-process MODE 05 simulation
                "extraction_method": "supercritical_co2_etoh",
                "extraction_label_ko": "이원추출 무균배합 (증류+수침 / MODE05: 초임계CO₂+EtOH 모사)",
                "co_extraction_mode_ko": "휘발성 정유 증류액 + 수용성 수침 정제액 분리추출 후 등장 무균배합",
                "hsp_compatibility": 0.94,
                "ethanol_pct": 70.0,
                "route_id": recommended_route,
                "route_label_ko": sv["unit"]["pcfg"]["route_short_ko"],
                "vehicle_id": "cosolvent_micellar",
                "vehicle_label_ko": "HP-β-CD/등장 가용화 무균배합",
                "extracted_active_mg_per_ml": tot_mg,
                "retained_compounds": (
                    ([f"[{sv['herb_name']}·증류] {sv['unit']['retained_comps'][0]}"] if sv["unit"]["retained_comps"] else [])
                    + ([f"[{wv['herb_name']}·수침] {wv['unit']['retained_comps'][0]}"] if wv["unit"]["retained_comps"] else [])
                ),
                "filtered_out": (sv["unit"]["filtered_comps"][:1] + wv["unit"]["filtered_comps"][:1]),
                "trs_parenteral": round(p_trs, 4),
                "synergy_delta_trs": round(p_trs - best_s, 4),
                "z_spec_inj": round((p_trs - mu_inj1) / sd_inj1, 2),
                "organ_alignment": round(org_sc, 4),
                "reversed_genes": p_rev[:8],
                "mrgprx2_risk": comb_mrg,
                "hemolysis_risk": comb_hem,
                "wfi_precip_risk": comb_prc,
                "safety_grade": "Clean_Optimal" if max_r < 0.28 else "Acupoint_IM_Eligible",
                "rank_score": round(util, 4),
                "rationale_ko": f"휘발성 통각·혈류 분획({sv['herb_name']})과 수용성 항염·보호 분획({wv['herb_name']}) 직교 결합 (ΔTRS {p_trs - best_s:+.4f})",
            })

    # Deduplicate few-herb compositions by sorted herb_id set so top list shows diverse 2-herb & 3-herb designs
    few_herb_raw.sort(key=lambda x: x["rank_score"], reverse=True)
    seen_sets: Set[Tuple[str, ...]] = set()
    few_herb_compositions: List[Dict[str, Any]] = []
    for cand in few_herb_raw:
        skey = tuple(sorted(cand["herb_ids"]))
        if skey in seen_sets:
            continue
        seen_sets.add(skey)
        few_herb_compositions.append(cand)
        if len(few_herb_compositions) >= 12:
            break

    # Ensure at least two synergistic 3-herb compositions appear in the top few-herb showcase if available, then keep monotonic score order
    if sum(1 for x in few_herb_compositions[:6] if x["herb_count"] == 3) < 2:
        triads_extra = [
            x for x in few_herb_raw
            if x["herb_count"] == 3 and tuple(sorted(x["herb_ids"])) not in {tuple(sorted(c["herb_ids"])) for c in few_herb_compositions[:6]}
        ]
        if triads_extra:
            few_herb_compositions = few_herb_compositions[:5] + triads_extra[:2] + few_herb_compositions[5:]
            few_herb_compositions.sort(key=lambda x: x["rank_score"], reverse=True)
            few_herb_compositions = few_herb_compositions[:10]

    if few_herb_compositions:
        f_logits = np.array([x["rank_score"] * 10.5 for x in few_herb_compositions], dtype=np.float64)
        f_logits -= np.max(f_logits)
        f_probs = np.exp(f_logits) / (np.sum(np.exp(f_logits)) + 1e-9)
        for idx_f, item in enumerate(few_herb_compositions):
            item["rank"] = idx_f + 1
            item["posterior_prob_pct"] = round(float(f_probs[idx_f]) * 100.0, 2)

    single_out = [
        {k: v for k, v in x.items() if not k.startswith("_")}
        for x in single_herb_candidates[:8]
    ]
    few_out = few_herb_compositions[:8]

    # Compute quantitative Parenteral Mechanistic Coverage (% of v_patient directly reversed via Wing A + Wing B)
    best_all_sigs = (
        [x["_gene_sig"] for x in single_herb_candidates[:1]]
        + [x["trs_parenteral"] for x in few_out[:1]]
    )
    top_parenteral_trs = max(
        ([single_out[0]["trs_parenteral"]] if single_out else [0.0])
        + ([few_out[0]["trs_parenteral"]] if few_out else [0.0])
    )
    # Fraction of v_patient demand genes directly hit with reversing sign by top single or few-herb extract
    best_rev_genes: Set[str] = set()
    if single_out:
        best_rev_genes |= set(single_out[0]["reversed_genes"])
    if few_out:
        best_rev_genes |= set(few_out[0]["reversed_genes"])
    tot_v_weight = sum(abs(float(val)) for val in v_pat.values()) or 1.0
    hit_v_weight = sum(abs(float(val)) for g, val in v_pat.items() if g in best_rev_genes)
    parenteral_coverage_pct = round(min(98.0, max(12.0, (hit_v_weight / tot_v_weight) * 100.0 * (0.65 + 0.55 * top_parenteral_trs))), 1)
    luminal_only_share_pct = round(min(75.0, max(5.0, gamma_gut * 58.0 + max(0.0, def_idx) * 18.0)), 1)

    # --------------------------------------------------------------------------
    # Track D-3: Purified Venom Peptides & Mammalian Animal-Cell / ECM Biologics
    #            (UniProt Tox-Prot · VenomKB v2.0 · DBAASP v3 · THPdb2 · MatrisomeDB 2.0)
    # --------------------------------------------------------------------------
    biologic_candidates: List[Dict[str, Any]] = []
    for bio_hid, bspec in PARENTERAL_BIOLOGIC_SPECS.items():
        if bio_hid not in herbs_idx or bio_hid not in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS:
            continue
        # Enforce strict route gate (e.g., Sweet Bee Venom Melittin strictly blocked in IV due to DBAASP RBC pore hemolysis!)
        if recommended_route not in bspec["allowed_routes"]:
            continue
        bh_meta = herbs_idx[bio_hid]
        bio_sig: Dict[str, float] = {}
        for c in bh_meta["compounds"]:
            for gsym, rsign, bprob in intact_tgt_by_comp.get(c["compound_name"].lower(), []):
                bio_sig[gsym] = float(np.clip(bio_sig.get(gsym, 0.0) + rsign * bprob * 0.92, -1.30, 1.30))
            for gsym, sval in bh_meta["s_sys"].items():
                bio_sig[gsym] = float(np.clip(bio_sig.get(gsym, 0.0) + float(sval) * 0.75, -1.30, 1.30))

        b_trs, b_rev = _score_transcriptomic_reversal(bio_sig, {}, v_pat, 0.0)
        if b_trs <= 0.02:
            continue
        b_org = _score_organ_alignment(_compute_parenteral_organ_scores(bio_sig), org_dem)
        max_br = max(bspec["mrgprx2_risk"], bspec["hemolysis_risk"], bspec["wfi_precip_risk"])
        b_saf = 1.0 - 0.60 * max_br
        if const_meta.get("id") == "wangqi_tebing":
            b_saf -= 0.18 * bspec["mrgprx2_risk"]
        b_score = round(0.58 * b_trs + 0.20 * b_org + 0.22 * b_saf, 4)
        biologic_candidates.append({
            "composition_kind": "purified_venom_or_cell_biologic",
            "herb_id": bio_hid,
            "herb_ids": [bio_hid],
            "herb_weights": [{"herb_id": bio_hid, "herb_name": bh_meta["korean_name"], "grams": 6.0}],
            "herbs_ko": bspec["name_ko"],
            "biologic_class": bspec["biologic_class"],
            "source_db": bspec["source_db"],
            "purification_process_ko": bspec["purification_process_ko"],
            "extraction_method": bspec["mode05_method"],
            "extraction_label_ko": bspec["purification_process_ko"],
            "route_id": recommended_route,
            "route_label_ko": "관절강·병소 국소주사" if recommended_route == "intra_articular_local" else "경혈·근막/IM 비경구",
            "vehicle_id": "saline_wfi",
            "vehicle_label_ko": "등장 WFI 무균동결건조/완충액",
            "standard_conc_mg_ml": bspec["standard_conc_mg_ml"],
            "gi_oral_bioavailability_pct": bspec["gi_oral_bioavailability_pct"],
            "trs_parenteral": round(b_trs, 4),
            "organ_alignment": round(b_org, 4),
            "reversed_genes": b_rev[:7],
            "mrgprx2_risk": bspec["mrgprx2_risk"],
            "hemolysis_risk": bspec["hemolysis_risk"],
            "wfi_precip_risk": bspec["wfi_precip_risk"],
            "safety_grade": "Clean_Biologic_Optimal" if max_br < 0.20 else "MicroDose_SkinTest_Required",
            "safety_protocol_ko": bspec["safety_protocol_ko"],
            "primary_indications_ko": bspec["primary_indications_ko"],
            "rank_score": b_score,
        })
    biologic_candidates.sort(key=lambda x: x["rank_score"], reverse=True)
    if biologic_candidates:
        b_logits = np.array([x["rank_score"] * 10.0 for x in biologic_candidates], dtype=np.float64)
        b_logits -= np.max(b_logits)
        b_probs = np.exp(b_logits) / (np.sum(np.exp(b_logits)) + 1e-9)
        for idx_b, b_item in enumerate(biologic_candidates):
            b_item["rank"] = idx_b + 1
            b_item["posterior_prob_pct"] = round(float(b_probs[idx_b]) * 100.0, 2)

    # 3-Tier Clinical Role & Mechanistic Scope Verdict (Zero TCM coinage jargon — clean scientific terminology)
    if has_high_depot_loc and mean_nat_fit >= 0.15 and def_idx <= 0.55:
        tier_code = "Tier_A_Recommended"
        tier_badge_ko = f"Tier A · Primary Parenteral Targetable Endotype (비경구 직격 역전 커버리지 {parenteral_coverage_pct}%)"
        feasibility_summary_ko = (
            f"활성 Anatomical Compartment Factors({', '.join(x['short_ko'] for x in act_locs[:2])})와 "
            f"Pathophysiological Perturbation Factors({', '.join(x['short_ko'] for x in act_nats[:2])})가 "
            f"국소 신경-면역·미세혈관 데포(Wing B, f_depot≥1.0) 및 혈중 직격 순환(Wing A) 기전과 직접 정합됩니다. "
            f"{screened_botanical_count}종 식물성 본초 × 8종 추출공정 단방(1미)·소수(2~3미) 추출액 및 비경구 전용 동물성 약침(동물 조직·세포 재생 & 정제 동물독[베놈] 분획)이 주치료로 유효합니다."
        )
    elif all_luminal_chronic or (def_idx >= 0.65 and not has_high_depot_loc) or (gamma_gut >= 0.72 and not has_high_depot_loc):
        tier_code = "Tier_C_Oral_Mandatory"
        tier_badge_ko = f"Tier C · Segmental Parenteral Modulation + Oral Microbiome Co-Therapy (비경구 {parenteral_coverage_pct}% / 장내축 {luminal_only_share_pct}% 경구 분담)"
        feasibility_summary_ko = (
            f"병태 엔도타입 중 장관 미생물·고분자 다당류(Tier 3) 의존 분율({luminal_only_share_pct}%) 또는 만성 대사 결핍 비중이 높습니다. "
            f"장내 생태계·영양 기질 복원은 경구 제형으로 분담하되, 비경구 트랙에서는 체성-자율신경 분절 표적({segmental_acupoint_guide_ko})에서 "
            f"염증·통각·미세순환 및 조직재생(PDRN/매트리킨 등)을 역전시키는 단방(1미)·소수(2~3미) 정제 구성을 독립 도출했습니다."
        )
    else:
        tier_code = "Tier_B_Adjunctive"
        tier_badge_ko = f"Tier B · Dual-Route Synergistic Endotype — Segmental & Systemic Parenteral Viable (비경구 커버리지 {parenteral_coverage_pct}%)"
        feasibility_summary_ko = (
            f"Composite Pathophysiological Endotype({z_diff['composite_syndrome_ko']})의 전사체 수요 벡터(v_patient)에 대해 "
            f"배수·모혈 분절 경로({segmental_acupoint_guide_ko}) 및 전신 혈중 순환(F_sys=84~88%)으로 직격 가능한 단방(1미)·소수(2~3미) 식물 추출물 및 비경구 전용 동물성 약침(조직·세포 재생 & 정제 동물독 분획)을 독립 추론했습니다."
        )

    combined_out = sorted(single_out[:3] + few_out[:4], key=lambda r: r["rank_score"], reverse=True)

    return {
        "feasibility_tier": tier_code,
        "feasibility_badge_ko": tier_badge_ko,
        "feasibility_summary_ko": feasibility_summary_ko,
        "recommended_route": recommended_route,
        "segmental_acupoint_guide_ko": segmental_acupoint_guide_ko,
        "screened_botanical_herbs": screened_botanical_count,
        "screened_extraction_regimes": len(CANDIDATE_PARENTERAL_EXTRACTION_REGIMES),
        "screened_animal_biologics": len(PARENTERAL_ONLY_BIOLOGIC_HERB_IDS),
        "parenteral_coverage_pct": parenteral_coverage_pct,
        "luminal_only_share_pct": luminal_only_share_pct,
        "scientific_constraints_ko": [
            "① Prescription-Independent Formulation Inference: 경구 고방에 의존하지 않고 v_patient 전사체 수요로부터 식물성 본초(172종×8공정) 단방(1미)·소수(2~3미) 추출물과 비경구 전용 동물성 약침(동물 조직·세포 재생 & 정제 동물독[베놈] 분획)을 독립 확률 추론함.",
            "② Strict Oral vs. Parenteral Animal Biologic Separation: 위장 단백분해효소로 실활(F_oral < 2%)되는 동물성 조직·세포 재생 분획(PDRN·아텔로콜라겐·<5–10kDa 태반/녹용 매트리킨) 및 정제 동물독 펩타이드(봉독·사독·오공·히루딘)는 비경구 전용으로, 미정제 동물성 원약재는 경구 전용으로 엄격 분리함.",
            "③ Co-Extraction Hansen HSP & Toxicology Hard Gates: 0.22 μm 제균여과 보존 성분 기준 비만세포 가성알레르기(MRGPRX2), 사포닌·막활성 펩타이드 적혈구 용혈(DBAASP HC50 · 봉독/사독/아텔로콜라겐 IV 절대차단), 재용해 공침전 상한을 통과한 구성만 제안함.",
        ],
        "single_herb_ranked": single_out,
        "few_herb_compositions": few_out,
        "parenteral_venom_cell_biologics": biologic_candidates[:9],
        "proposals": combined_out[:6],
    }


# ==============================================================================
# 9. Unified Public Entry Points for FastAPI WebApp & CLI
# ==============================================================================
def get_zhengsu_studio_schema(project_root: Path) -> Dict[str, Any]:
    """Returns CPV feature scale grouped by domain & 4-lineage axis, questionnaire templates, organoid registry summary, constitutions, presets, 10 modern clinicians, animal/venom DBs, and stats."""
    idx = _build_or_load_mechanistic_index(project_root)
    org_corpus = load_organoid_transcriptome_corpus(project_root)
    by_domain: Dict[str, List[Dict[str, Any]]] = {}
    for s in CLINICAL_SYMPTOM_SCALE:
        by_domain.setdefault(s["domain"], []).append({
            "code": s["code"],
            "label_ko": s["label_ko"],
            "keywords": s["keywords"],
            "lineage_axis": s.get("lineage_axis", "axis_modern_organ_neuro"),
            "templates": s.get("templates", ["ALL"]),
        })
    trad_counts: Dict[str, int] = {}
    for f in idx["formulas"]:
        t = f["tradition"]
        trad_counts[t] = trad_counts.get(t, 0) + 1

    return {
        "nomenclature": {
            "cpv": "Observable Clinical Phenotype Vector (CPV)",
            "lpf": "Latent Pathophysiological Factor (LPF: 20 ACF + 33 PPF)",
            "cpe": "Composite Pathophysiological Endotype (CPE)",
            "tbbn": "Tri-Layer Bipartite Bayesian Network (TBBN)",
            "qtmig": "Quad-Layer Tripartite Mechanistic Inference Graph (QTMIG)",
            "ast": "Adaptive Sparsity Thresholding (AST)",
            "hotcs": "Human Organoid Transcriptome Concordance Score (HOTCS)",
        },
        "total_formulas": len(idx["formulas"]),
        "total_herbs": len(idx["herbs"]),
        "total_zhengsu": len(ZHENGSU_53_CATALOG),
        "total_lpf_factors": len(ZHENGSU_53_CATALOG),
        "total_symptoms_scale": len(CLINICAL_SYMPTOM_SCALE),
        "organoid_corpus_summary": {
            "total_studies": org_corpus["total_studies"],
            "last_routine_sync_utc": org_corpus["last_routine_sync_utc"],
            "tier_counts": org_corpus["tier_counts"],
        },
        "tradition_counts": trad_counts,
        "questionnaire_templates": QUESTIONNAIRE_TEMPLATES_CATALOG,
        "lineage_axes": [
            {"id": "ALL", "label_ko": f"4대 계열 통합 표현형 전체 ({len(CLINICAL_SYMPTOM_SCALE)} CPV Features)"},
            {"id": "axis_shanghan_yakjing", "label_ko": "Axis I · 상한·금궤 육경·복진(Yakjing)·수독 축"},
            {"id": "axis_sasang_constitution", "label_ko": "Axis II · 동의수세보원 사상·소증(KS-15·QSCC) 축"},
            {"id": "axis_wenbing_mucosal", "label_ko": "Axis III · 온병 위기영혈·점막염증·설맥 축"},
            {"id": "axis_modern_organ_neuro", "label_ko": "Axis IV · 현대 9체질(CCMQ)·10분과 장기병기 축"},
        ],
        "symptom_domains": [
            {
                "domain": d,
                "lineage_axis": DOMAIN_TO_LINEAGE_AXIS.get(d, "axis_modern_organ_neuro"),
                "items": items,
            }
            for d, items in by_domain.items()
        ],
        "constitutions": list(CONSTITUTION_CATALOG.values()),
        "presets": CLINICAL_PRESET_CASES,
        "modern_clinical_10_roster": MODERN_CLINICAL_10_ROSTER,
        "guoyi_dashi_10_roster": MODERN_CLINICAL_10_ROSTER,
        "animal_venom_cell_db_registry": ANIMAL_VENOM_CELL_DB_REGISTRY,
        "clinical_intake_questionnaire": get_clinical_intake_schema(),
        "parenteral_route_options": [
            {"id": "auto", "label_ko": "자동 최적 비경구 경로 (ACF 구획 기반 경혈·분절 / 관절·병소 자동 선택)"},
            {"id": "acupoint_pharmacopuncture", "label_ko": "경혈·배수/모혈 분절 약침 (F_sys=84% · 국소 신경면역 데포)"},
            {"id": "intra_articular_local", "label_ko": "관절강·국소 병소 주사 (F_sys=62% · 활막·인대 고농도 데포)"},
            {"id": "intramuscular_sc", "label_ko": "근육·피하 주사 IM/SC (F_sys=88% · 서방 전신 순환)"},
            {"id": "intravenous", "label_ko": "정맥 주사 IV (F_sys=100% · 초엄격 MRGPRX2/용혈 게이트 · 봉독 원천차단)"},
        ],
    }


def run_zhengsu_quad_axis_inference(
    project_root: Path,
    symptom_inputs: List[Dict[str, Any]],
    constitution_id: str = "neutral",
    free_text: str = "",
    tradition_filter: str = "all",
    parenteral_route: str = "auto",
    top_n: int = 12,
    anthropometrics: Optional[Dict[str, Any]] = None,
    intake_payload: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """End-to-end QTMIG probabilistic inference across 890 Oral Prescriptions, Route-Separated Parenteral Formulations, and Empirical Human Organoid Raw-Transcriptome Evidence."""
    mech_index = _build_or_load_mechanistic_index(project_root)

    compiled_intake: Optional[Dict[str, Any]] = None
    eff_symptoms = list(symptom_inputs or [])
    eff_free_text = str(free_text or "")
    eff_anth = dict(anthropometrics or {})

    if isinstance(intake_payload, dict) and (intake_payload.get("answers") or intake_payload.get("header")):
        compiled_intake = compile_intake_questionnaire(intake_payload)
        explicit_codes = {str(x.get("code", "")).strip() for x in eff_symptoms if x.get("code")}
        for c_item in compiled_intake["symptom_inputs"]:
            if c_item["code"] not in explicit_codes:
                eff_symptoms.append(c_item)
        c_anth = compiled_intake.get("anthropometrics") or {}
        if not eff_anth.get("bmi") and c_anth.get("bmi") is not None:
            eff_anth["bmi"] = c_anth["bmi"]
        if not eff_anth.get("body_frame") and c_anth.get("body_frame"):
            eff_anth["body_frame"] = c_anth["body_frame"]
        if c_anth.get("const_priors"):
            eff_anth["const_priors"] = c_anth["const_priors"]
        if compiled_intake.get("synthesized_free_text"):
            eff_free_text = (eff_free_text + " " + compiled_intake["synthesized_free_text"]).strip()

    z_diff = compute_zhengsu_differentiation(
        eff_symptoms,
        constitution_id=constitution_id,
        free_text=eff_free_text,
        anthropometrics=eff_anth or None,
    )
    ranked_oral = rank_oral_prescriptions(z_diff, mech_index, tradition_filter=tradition_filter, top_n=top_n)

    # Compute 4-Lineage Best-Matched Consensus Matrix (Top #1 prescription from each of the 4 major lineages)
    all_ranked_pool = (
        ranked_oral if tradition_filter in ("all", "", None)
        else rank_oral_prescriptions(z_diff, mech_index, tradition_filter="all", top_n=120)
    )
    if len(all_ranked_pool) < 60:
        all_ranked_pool = rank_oral_prescriptions(z_diff, mech_index, tradition_filter="all", top_n=160)

    lineage_labels = {
        "shanghan": "Lineage I · 상한·금궤 고방 (273방)",
        "sasang": "Lineage II · 동의수세보원 사상방 (69방)",
        "wenbing": "Lineage III · 온병 4대경전 전수 (317방)",
        "modern_clinical": "Lineage IV · 현대 전문임상 전집 (214방)",
    }
    best_per_lineage: List[Dict[str, Any]] = []
    for lin_key, lin_title in lineage_labels.items():
        match_f = next((r for r in all_ranked_pool if r["tradition"] == lin_key), None)
        if match_f is None:
            sub = rank_oral_prescriptions(z_diff, mech_index, tradition_filter=lin_key, top_n=1)
            match_f = sub[0] if sub else None
        if match_f is not None:
            best_per_lineage.append({
                "lineage_key": lin_key,
                "lineage_label_ko": lin_title,
                "slug": match_f["slug"],
                "korean_name": match_f["korean_name"],
                "composite_score": match_f["composite_score"],
                "s_zhengsu": match_f["s_zhengsu"],
                "trs_patient": match_f["trs_patient"],
                "z_spec": match_f["z_spec"],
                "s_organ_wing": match_f["s_organ_wing"],
                "s_constitution": match_f["s_constitution"],
                "herb_summary_ko": match_f["herb_summary_ko"],
                "herbs": match_f["herbs"],
            })

    top_modifications = (
        optimize_within_formula_modifications(ranked_oral[0], z_diff, mech_index)
        if ranked_oral
        else {"base_slug": "", "base_korean_name": "", "base_trs": 0.0, "proposals": []}
    )
    de_novo = synthesize_de_novo_prescription(z_diff, mech_index, target_herb_count=5)
    pharmacopuncture = evaluate_pharmacopuncture_feasibility_and_proposals(
        z_diff, mech_index, preferred_route=parenteral_route
    )

    # Match Empirical Human Organoid & Mucosal Raw-Transcriptome Reference Evidence (GEO / SRA / GSA)
    herbs_idx = mech_index["herbs"]
    cand_herb_names: List[str] = []
    cand_comp_names: List[str] = []
    for r in ranked_oral[:4]:
        for h in r.get("herbs", []):
            cand_herb_names.append(h["herb_name"])
            for c in herbs_idx.get(h["herb_id"], {}).get("compounds", []):
                cand_comp_names.append(c["compound_name"])
    for p in pharmacopuncture.get("single_herb_ranked", [])[:3]:
        for hid in p.get("herb_ids", []):
            hm = herbs_idx.get(hid)
            if hm:
                cand_herb_names.append(hm["korean_name"])
                for c in hm.get("compounds", []):
                    cand_comp_names.append(c["compound_name"])

    active_lpfs = [x["id"] for x in (z_diff.get("active_locations", []) + z_diff.get("active_natures", []))]
    organoid_evidence = match_organoid_transcriptome_evidence(
        project_root=project_root,
        herb_names_ko=list(dict.fromkeys(cand_herb_names)),
        compound_names=list(dict.fromkeys(cand_comp_names)),
        active_lpf_ids=active_lpfs,
        organ_demand=z_diff.get("organ_demand", {}),
        patient_demand_genes=z_diff.get("v_patient_signature", {}),
        top_k=6,
    )

    # Attach direct study accession badges onto top oral & parenteral recommendations
    for r in ranked_oral[:8]:
        r_herbs = {h["herb_name"] for h in r.get("herbs", [])}
        badges = []
        for ev in organoid_evidence:
            if any(mh in r_herbs for mh in ev.get("matched_herbs_ko", [])):
                badges.append(f"{ev['primary_accession']} ({ev['matched_herbs_ko'][0]})")
        r["organoid_evidence_badges"] = badges[:3]

    for p in pharmacopuncture.get("single_herb_ranked", [])[:6]:
        p_herbs = {w["herb_name"] for w in p.get("herb_weights", [])}
        badges = []
        for ev in organoid_evidence:
            if any(mh in p_herbs for mh in ev.get("matched_herbs_ko", [])):
                badges.append(f"{ev['primary_accession']} ({ev['matched_herbs_ko'][0]})")
        p["organoid_evidence_badges"] = badges[:2]

    return {
        "differentiation": z_diff,
        "intake_compilation": compiled_intake,
        "oral_best_per_lineage": best_per_lineage,
        "oral_ranked_prescriptions": ranked_oral,
        "oral_within_formula_modifications": top_modifications,
        "oral_de_novo_synthesis": de_novo,
        "pharmacopuncture_analysis": pharmacopuncture,
        "human_organoid_evidence": organoid_evidence,
        "catalog_scope": {
            "total_evaluated_formulas": len(mech_index["formulas"]),
            "total_cpv_features": len(CLINICAL_SYMPTOM_SCALE),
            "tradition_filter": tradition_filter,
            "parenteral_route": pharmacopuncture["recommended_route"],
        },
    }
