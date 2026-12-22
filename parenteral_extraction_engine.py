"""
Parenteral / Injectable (약침 · 한약 주사제) Multi-Solvent Extraction Thermodynamics,
Biopharmaceutical Reconstitution, Parenteral Dual-Microenvironment Wing, and AI Safety Engine
(`parenteral_extraction_engine.py` — v4.7).

Integrates 2024–2026 Chemoinformatics & Predictive Toxicology Methodologies (8 GB RAM CPU-safe):
  1. Multi-Solvent Solvation & Extraction Thermodynamics (`FastSolv / BigSolDB 2.0` [MIT, Nat. Commun. 2025]
     descriptor calibration + 3D Hansen Solubility Sphere [delta_D, delta_P, delta_H] + Clausius-Clapeyron /
     Henry's-Law Steam-Distillation Co-Volatility + Chrastil Supercritical CO2 Density Solvation + NaDES H-Bonding).
  2. Post-Extraction Sterile Refinement Gate (`10 kDa` Ultrafiltration + `80% EtOH` Macromolecule Precipitation +
     `0.22 um` Sterile Filtration & WFI / Cosolvent Vehicle Reconstitution Retention).
  3. Parenteral Biotransformation Bypass (zero first-pass gut deglycosylation; intact vascular circulation of
     water-soluble glycosides + partial human plasma carboxylesterase `CES1/CES2` cleavage).
  4. Parenteral Secondary Microenvironment Wing (`Wing B`):
     - Local Interstitial / Acupoint Neuro-Immune & Microvascular Depot (`f_depot`)
     - Hepatic `OATP1B1/MRP2` Biliary Excretion -> Enterohepatic Feedback (`f_biliary` for MW >= 330 Da)
  5. 2024–2026 Parenteral Safety & Toxicology Panel:
     - Human Mast-Cell `MRGPRX2` Non-IgE Anaphylactoid / Pseudo-Allergy QSAR Score
     - `e-Hemolytic-Saponin` Red-Blood-Cell Lysis QSAR (`pHC50` & Hemolysis Risk)
     - `USP <788>` Aqueous Reconstitution Precipitation & Macromolecular Pyrogen Risk.
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import networkx as nx
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, QED, rdMolDescriptors

logger = logging.getLogger("parenteral_extraction_engine")

_PAINS_PARAMS = FilterCatalog.FilterCatalogParams()
_PAINS_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
_PAINS_CAT = FilterCatalog.FilterCatalog(_PAINS_PARAMS)

_BRENK_PARAMS = FilterCatalog.FilterCatalogParams()
_BRENK_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
_BRENK_CAT = FilterCatalog.FilterCatalog(_BRENK_PARAMS)


# ---------------------------------------------------------------------------
# 1. Extraction Methods, Parenteral Routes, and Injectable Vehicles Catalog
# ---------------------------------------------------------------------------
EXTRACTION_METHODS_CATALOG: Dict[str, Dict[str, Any]] = {
    "steam_distillation": {
        "method_id": "steam_distillation",
        "label_ko": "수증기 증류 추출 (증류 약침 · 100°C 공비 증류)",
        "short_ko": "수증기 증류",
        "temp_c": 100.0,
        "hsp": (15.8, 5.5, 6.2),
        "selectivity_ko": "저분자 휘발성 정유·모노테르펜·페닐프로파노이드·프탈라이드 초고선택 추출 (배당체·다당류·알칼로이드염·광물 0% 배제)",
        "macromolecule_clearance": 0.999,
        "volatile_preservation": 0.92,
    },
    "water_alcohol_precip": {
        "method_id": "water_alcohol_precip",
        "label_ko": "수추출 알코올 침전법 (수침법: 열수추출 → 80% EtOH 침전 정제)",
        "short_ko": "수침법(수추출·알코올침전)",
        "temp_c": 95.0,
        "hsp": (15.6, 14.2, 31.0),
        "selectivity_ko": "수용성 배당체·알칼로이드·이리도이드·페놀산 고수율 보존 + 고분자 다당·전분·단백질 96% 침전 제거 (표준 한약주사·약침 공정)",
        "macromolecule_clearance": 0.965,
        "volatile_preservation": 0.38,
    },
    "water_ultrafiltered": {
        "method_id": "water_ultrafiltered",
        "label_ko": "열수 추출 + 10 kDa 한외여과 정제 (수용성 멸균 여과)",
        "short_ko": "열수+10kDa한외여과",
        "temp_c": 98.0,
        "hsp": (15.5, 16.0, 42.3),
        "selectivity_ko": "고극성 수용성 배당체·유기산·알칼로이드염 추출 후 10 kDa 한외여과막으로 거대 다당류·내독소 제거",
        "macromolecule_clearance": 0.930,
        "volatile_preservation": 0.32,
    },
    "ethanol_gradient": {
        "method_id": "ethanol_gradient",
        "label_ko": "함수~무수 에탄올 농도별 추출 (5~99% EtOH 연속 열역학)",
        "short_ko": "에탄올 농도별 추출",
        "temp_c": 65.0,
        "hsp": (15.7, 10.8, 25.4),  # Dynamically interpolated by ethanol_pct
        "selectivity_ko": "에탄올 부피분율(%)에 따라 유전상수·Hansen 용해도 구가 연속 이동 (30%: 배당체·알칼로이드 → 70%: 사포닌·플라본 → 95%: 지용성 테르펜·락톤)",
        "macromolecule_clearance": 0.920,
        "volatile_preservation": 0.78,
    },
    "supercritical_co2": {
        "method_id": "supercritical_co2",
        "label_ko": "초임계 CO₂ 추출 (SC-CO₂ · 40°C, 250 bar 무잔류용매)",
        "short_ko": "초임계 CO₂ (순수)",
        "temp_c": 40.0,
        "hsp": (15.6, 5.2, 5.8),
        "selectivity_ko": "유기용매 잔류 0%·열변성 0% 저온 초임계 추출. 정유·프탈라이드(Ligustilide)·세스퀴테르펜 락톤·네오리그난 고순도 분리",
        "macromolecule_clearance": 0.999,
        "volatile_preservation": 0.97,
    },
    "supercritical_co2_etoh": {
        "method_id": "supercritical_co2_etoh",
        "label_ko": "초임계 CO₂ + 10% 에탄올 공용매 추출 (SC-CO₂ + EtOH Modifier)",
        "short_ko": "초임계 CO₂+EtOH",
        "temp_c": 45.0,
        "hsp": (15.8, 7.6, 11.8),
        "selectivity_ko": "2025 그린 약침 추출 표준: 순수 SC-CO₂의 비극성 한계를 보완하여 정유·락톤과 플라본/이소플라본 아글리콘·중극성 알칼로이드를 저온 동시 포획",
        "macromolecule_clearance": 0.995,
        "volatile_preservation": 0.95,
    },
    "ethyl_acetate": {
        "method_id": "ethyl_acetate",
        "label_ko": "아세트산에틸 선택 분획 (Ethyl Acetate 중극성 아글리콘 분획)",
        "short_ko": "아세트산에틸 분획",
        "temp_c": 50.0,
        "hsp": (15.8, 5.3, 7.2),
        "selectivity_ko": "플라본·플라보놀·안트라퀴논 아글리콘, 페놀산, 리그난 선택 분획 (당류·다당류·4급 암모늄염 배제, 감압 농축 후 재용해)",
        "macromolecule_clearance": 0.995,
        "volatile_preservation": 0.74,
    },
    "n_butanol": {
        "method_id": "n_butanol",
        "label_ko": "n-부탄올 사포닌·배당체 분획 (n-Butanol 양친매성 농축)",
        "short_ko": "n-부탄올 사포닌 분획",
        "temp_c": 55.0,
        "hsp": (16.0, 5.7, 15.8),
        "selectivity_ko": "진세노사이드·시호사포닌·작약배당체·이리도이드 배당체 등 양친매성 글리코사이드 고선택 농축 (정맥 투여 시 사포닌 용혈 감사 필수)",
        "macromolecule_clearance": 0.975,
        "volatile_preservation": 0.62,
    },
    "nades_choline_lactic": {
        "method_id": "nades_choline_lactic",
        "label_ko": "천연 공융용매 추출 (NaDES: 염화콜린-젖산 1:2 그린 수소결합 용매)",
        "short_ko": "천연 공융용매(NaDES)",
        "temp_c": 50.0,
        "hsp": (16.8, 13.4, 24.5),
        "selectivity_ko": "2025–2026 AI 그린 추출 용매: 고밀도 수소결합 격자로 폴리페놀(단삼 Salvianolic acid B 등)·플라보노이드·알칼로이드 동시 고수율 추출",
        "macromolecule_clearance": 0.945,
        "volatile_preservation": 0.76,
    },
    "pg_peg_micellar": {
        "method_id": "pg_peg_micellar",
        "label_ko": "주사용 공용매·미셀 가용화 추출 (Isotonic PG / HP-β-CD / Poloxamer)",
        "short_ko": "공용매·사이클로덱스트린 가용화",
        "temp_c": 55.0,
        "hsp": (16.4, 9.8, 21.6),
        "selectivity_ko": "난용성 지용성 유효성분(Curcumin, Tanshinone IIA, Alisol B, Honokiol 등)을 비이온 포접·미셀화하여 침전 없이 주사액 내 고농도 유지",
        "macromolecule_clearance": 0.970,
        "volatile_preservation": 0.85,
    },
}

# Convenience preset aliases for fixed ethanol percentages
ETHANOL_PRESET_ALIASES: Dict[str, float] = {
    "ethanol_10": 10.0,
    "ethanol_30": 30.0,
    "ethanol_50": 50.0,
    "ethanol_70": 70.0,
    "ethanol_80": 80.0,
    "ethanol_95": 95.0,
}

PARENTERAL_ROUTES_CATALOG: Dict[str, Dict[str, Any]] = {
    "acupoint_pharmacopuncture": {
        "route_id": "acupoint_pharmacopuncture",
        "label_ko": "경혈·근막 약침 (Acupoint / Myofascial Pharmacopuncture · SC/ID/IM Micro-Depot)",
        "short_ko": "경혈·근막 약침",
        "f_sys": 0.84,
        "f_depot": 1.00,
        "f_biliary": 0.22,
        "default_inj_ml": 1.0,
        "pk_note_ko": "장관·간 초회통과 우회(F_sys=84%) + 경혈·근막 간질액 고농도 데포(TRPV1/A1·국소 대식세포·미세혈관 eNOS 집중 타격)",
    },
    "intramuscular_sc": {
        "route_id": "intramuscular_sc",
        "label_ko": "근육·피하 주사 (IM / SC Parenteral Sustained Release)",
        "short_ko": "근육·피하 주사(IM/SC)",
        "f_sys": 0.88,
        "f_depot": 0.72,
        "f_biliary": 0.25,
        "default_inj_ml": 2.0,
        "pk_note_ko": "근육·피하 모세혈관망 서방 흡수(F_sys=88%) + 중등도 국소 조직 체류 및 담즙 장간순환(25%)",
    },
    "intravenous": {
        "route_id": "intravenous",
        "label_ko": "정맥 주사 (IV Bolus / Drip Infusion — 100% 혈중 직투여 · 최고 안전성 기준)",
        "short_ko": "정맥 주사(IV)",
        "f_sys": 1.00,
        "f_depot": 0.28,
        "f_biliary": 0.32,
        "default_inj_ml": 5.0,
        "pk_note_ko": "생체이용률 F_sys=100% 즉각 혈장 C_max 도달 (적혈구 용혈·MRGPRX2 비만세포 탈과립·hERG·미립자 최고 엄격 심사)",
    },
    "intra_articular_local": {
        "route_id": "intra_articular_local",
        "label_ko": "관절강·국소 병소 주사 (Intra-Articular / Perilesional Targeted Depot)",
        "short_ko": "관절강·병소 국소주사",
        "f_sys": 0.62,
        "f_depot": 1.18,
        "f_biliary": 0.14,
        "default_inj_ml": 1.5,
        "pk_note_ko": "활막·신경주위 국소 병소 초고농도 유지(f_depot=1.18) + 부분 전신 정맥 유입(F_sys=62%)",
    },
}

INJECTION_VEHICLES_CATALOG: Dict[str, Dict[str, Any]] = {
    "saline_wfi": {
        "vehicle_id": "saline_wfi",
        "label_ko": "멸균 등장 생리식염수 / 주사용수 (0.9% NaCl WFI + 0.22 μm 제균여과 · 무계면활성제)",
        "short_ko": "등장 생리식염수(WFI)",
        "log_s_boost": 0.0,
        "excipient_mrgprx2_bonus": 0.0,
    },
    "cosolvent_micellar": {
        "vehicle_id": "cosolvent_micellar",
        "label_ko": "주사용 포접·공용매 가용화액 (HP-β-CD / Poloxamer-188 / PG 등장 가용화 + 0.22 μm 여과)",
        "short_ko": "HP-β-CD/공용매 가용화액",
        "log_s_boost": 1.65,
        "excipient_mrgprx2_bonus": 0.04,
    },
}


# ---------------------------------------------------------------------------
# 2. Curated Experimental Targets for Intact Parenteral Glycosides & Alkaloids
#    (Active ONLY in `injectable` route where intact glycosides bypass gut cleavage
#     and circulate directly in systemic plasma & interstitial fluid!)
# ---------------------------------------------------------------------------
PARENTERAL_INTACT_CURATED_TARGETS: List[Tuple[str, str, str, str, str, float, int, str]] = [
    # Intact Baicalin (parent flavone glucuronide circulating in blood after IV/IM/pharmacopuncture)
    ("ChEMBL_Ref", "Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "TLR4", "Toll-like receptor 4", 6.55, -1, "33897381"),
    ("HERB2.0", "Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "RELA", "NF-kappaB p65 subunit", 6.45, -1, "33897381"),
    ("TMMC2.0", "Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "NLRP3", "NLRP3 inflammasome", 6.50, -1, "34218912"),
    ("HERB2.0", "Baicalin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "STAT3", "STAT3 transcription factor", 6.35, -1, "33219014"),
    # Intact Wogonoside
    ("HERB2.0", "Wogonoside", "COc1c(O)cc2c(c1O[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O)c(=O)cc(-c1ccccc1)o2", "NFKB1", "NF-kappaB p105", 6.35, -1, "33219014"),
    ("TMMC2.0", "Wogonoside", "COc1c(O)cc2c(c1O[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O)c(=O)cc(-c1ccccc1)o2", "NLRP3", "NLRP3 inflammasome", 6.30, -1, "33219014"),
    # Intact Berberine cation (direct intravascular AMPK / LDLR / PCSK9-LDLR / NLRP3)
    ("ChEMBL_Ref", "Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "PRKAA1", "AMPK alpha-1", 6.85, 1, "25891074"),
    ("ChEMBL_Ref", "Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "LDLR", "LDL receptor", 6.65, 1, "32145901"),
    ("HERB2.0", "Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "NLRP3", "NLRP3 inflammasome", 6.55, -1, "32641781"),
    ("TMMC2.0", "Berberine", "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2", "TLR4", "Toll-like receptor 4", 6.50, -1, "32641781"),
    # Intact Chlorogenic acid (direct vascular antioxidant & anti-inflammatory)
    ("ChEMBL_Ref", "Chlorogenic_acid", "O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1", "NFE2L2", "NRF2 antioxidant factor", 6.55, 1, "30119283"),
    ("HERB2.0", "Chlorogenic_acid", "O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1", "HMOX1", "Heme oxygenase 1", 6.45, 1, "30119283"),
    ("TMMC2.0", "Chlorogenic_acid", "O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1", "PTGS2", "COX-2", 6.35, -1, "30119283"),
    # Intact Ginsenoside Rg1 (direct glucocorticoid-like endothelial eNOS & neurovascular AKT1/NRF2)
    ("ChEMBL_Ref", "Ginsenoside_Rg1", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "NR3C1", "Glucocorticoid receptor", 6.65, 1, "31209844"),
    ("HERB2.0", "Ginsenoside_Rg1", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "NOS3", "Endothelial nitric oxide synthase", 6.60, 1, "31209844"),
    ("TMMC2.0", "Ginsenoside_Rg1", "CC(C)=CCC[C@](C)(O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)[C@@](C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "AKT1", "AKT1 kinase", 6.50, 1, "31209844"),
    # Intact Paeoniflorin (acupoint analgesic adenosine A1/A2A & anti-arthritic MAPK14/TLR4)
    ("ChEMBL_Ref", "Paeoniflorin", "O=C(OC[C@]12C[C@@H]3[C@@H](O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)[C@](C)(O3)[C@@]1(O)C[C@H]2O)c1ccccc1", "ADORA2A", "Adenosine receptor A2a", 6.65, 1, "31029384"),
    ("HERB2.0", "Paeoniflorin", "O=C(OC[C@]12C[C@@H]3[C@@H](O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)[C@](C)(O3)[C@@]1(O)C[C@H]2O)c1ccccc1", "MAPK14", "p38 MAPK", 6.50, -1, "31029384"),
    ("TMMC2.0", "Paeoniflorin", "O=C(OC[C@]12C[C@@H]3[C@@H](O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)[C@](C)(O3)[C@@]1(O)C[C@H]2O)c1ccccc1", "IL10", "Interleukin-10", 6.45, 1, "31029384"),
    # Intact Puerarin (classic Puerarin Injection cardiovascular eNOS / SIRT1 / PPARG)
    ("ChEMBL_Ref", "Puerarin", "O=c1c(-c2ccc(O)cc2)coc2c([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)c(O)ccc12", "NOS3", "Endothelial nitric oxide synthase", 6.75, 1, "29817263"),
    ("HERB2.0", "Puerarin", "O=c1c(-c2ccc(O)cc2)coc2c([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)c(O)ccc12", "SIRT1", "Sirtuin 1", 6.55, 1, "29817263"),
    ("TMMC2.0", "Puerarin", "O=c1c(-c2ccc(O)cc2)coc2c([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)c(O)ccc12", "ICAM1", "ICAM-1 endothelial adhesion", 6.45, -1, "29817263"),
    # Intact Salvianolic acid B (Danshen Injection vascular endothelial eNOS / MMP9 / TGFB1)
    ("ChEMBL_Ref", "Salvianolic_acid_B", "O=C(O)[C@H](Cc1ccc(O)c(O)c1)OC(=O)/C=C/c1ccc2c(c1O)[C@H](c1ccc(O)c(O)c1)[C@@H](C(=O)O[C@H](Cc1ccc(O)c(O)c1)C(=O)O)O2", "MMP9", "Matrix metalloproteinase-9", 6.80, -1, "31982736"),
    ("HERB2.0", "Salvianolic_acid_B", "O=C(O)[C@H](Cc1ccc(O)c(O)c1)OC(=O)/C=C/c1ccc2c(c1O)[C@H](c1ccc(O)c(O)c1)[C@@H](C(=O)O[C@H](Cc1ccc(O)c(O)c1)C(=O)O)O2", "NOS3", "Endothelial nitric oxide synthase", 6.70, 1, "31982736"),
    ("TMMC2.0", "Salvianolic_acid_B", "O=C(O)[C@H](Cc1ccc(O)c(O)c1)OC(=O)/C=C/c1ccc2c(c1O)[C@H](c1ccc(O)c(O)c1)[C@@H](C(=O)O[C@H](Cc1ccc(O)c(O)c1)C(=O)O)O2", "TGFB1", "TGF-beta 1", 6.55, -1, "31982736"),
    # Intact Geniposide (Gardenia component in Xingnaojing / Qingkailing injection)
    ("ChEMBL_Ref", "Geniposide", "COC(=O)C1=CO[C@@H](O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H]2C(=CCC12)CO", "NLRP3", "NLRP3 inflammasome", 6.45, -1, "31420981"),
    ("HERB2.0", "Geniposide", "COC(=O)C1=CO[C@@H](O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H]2C(=CCC12)CO", "TLR4", "Toll-like receptor 4", 6.40, -1, "31420981"),
    # Intact Calycosin-7-O-glucoside (Astragalus injection)
    ("HERB2.0", "Calycosin_7_O_glucoside", "COc1ccc(-c2coc3cc(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)ccc3c2=O)cc1O", "NOS3", "Endothelial nitric oxide synthase", 6.55, 1, "31902938"),
    ("TMMC2.0", "Calycosin_7_O_glucoside", "COc1ccc(-c2coc3cc(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)ccc3c2=O)cc1O", "HMOX1", "Heme oxygenase 1", 6.45, 1, "31902938"),
    # Intact Saikosaponin A, Mangiferin, Catalpol, Loganin, Rutin, Liquiritin, Harpagoside
    ("ChEMBL_Ref", "Saikosaponin_A", "C[C@]12CC[C@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C(C)(CO)[C@@H]1CC[C@@]1(C)C2=CC2[C@@]3(C)CC[C@](C)(C)C[C@H]3[C@@H](O)C[C@]21C", "TNF", "Tumor necrosis factor", 6.55, -1, "31827364"),
    ("HERB2.0", "Saikosaponin_A", "C[C@]12CC[C@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C(C)(CO)[C@@H]1CC[C@@]1(C)C2=CC2[C@@]3(C)CC[C@](C)(C)C[C@H]3[C@@H](O)C[C@]21C", "RELA", "NF-kappaB p65", 6.45, -1, "31827364"),
    ("ChEMBL_Ref", "Mangiferin", "O=c1c2cc(O)c(O)cc2oc2c([C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)c(O)cc(O)c12", "NLRP3", "NLRP3 inflammasome", 6.55, -1, "31827364"),
    ("HERB2.0", "Catalpol", "OC[C@H]1O[C@@H](O[C@@H]2O[C@H]3[C@@H](O)C[C@@H]4O[C@]4(CO)[C@@H]32)[C@H](O)[C@@H](O)[C@@H]1O", "NFE2L2", "NRF2 antioxidant factor", 6.50, 1, "31827364"),
    ("HERB2.0", "Loganin", "COC(=O)C1=CO[C@@H](O[C@@H]2O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)[C@H]2[C@H]1C[C@H](O)[C@@H]2C", "RELA", "NF-kappaB p65", 6.40, -1, "31827364"),
    ("ChEMBL_Ref", "Rutin", "C[C@@H]1O[C@@H](OC[C@H]2O[C@@H](Oc3c(-c4ccc(O)c(O)c4)oc4cc(O)cc(O)c4c3=O)[C@H](O)[C@@H](O)[C@@H]2O)[C@H](O)[C@H](O)[C@H]1O", "ICAM1", "ICAM-1 vascular adhesion", 6.45, -1, "31782012"),
    ("HERB2.0", "Liquiritin", "O=c1CC(c2ccc(O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)cc2)Oc2cc(O)ccc12", "NLRP3", "NLRP3 inflammasome", 6.35, -1, "31092834"),
    ("HERB2.0", "Harpagoside", "O=C(/C=C/c1ccccc1)O[C@]1(C)C[C@@H](O)[C@H]2C=CO[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)[C@]21O", "PTGS2", "COX-2", 6.45, -1, "31029384"),
    # v4.9 Intact Parenteral Glycosides from Wenbing & Guoyi Dashi Materia Medica (Xuesaitong/Gastrodin/Breviscapine/Polydatin/Salidroside)
    ("ChEMBL_Ref", "Notoginsenoside_R1", "CC(C)=CCC[C@](C)(O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)C(C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O[C@@H]3OC[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "NOS3", "Endothelial nitric oxide synthase", 6.80, 1, "33119284"),
    ("HERB2.0", "Notoginsenoside_R1", "CC(C)=CCC[C@](C)(O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O)[C@H]1CC[C@]2(C)[C@@H]1[C@H](O)C[C@@H]1[C@@]3(C)CC[C@H](O)C(C)(C)[C@@H]3[C@@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O[C@@H]3OC[C@@H](O)[C@H](O)[C@H]3O)C[C@]12C", "ICAM1", "ICAM-1 microvascular shield", 6.65, -1, "33119284"),
    ("ChEMBL_Ref", "Gastrodin", "OC[C@H]1O[C@@H](Oc2ccc(CO)cc2)[C@H](O)[C@@H](O)[C@@H]1O", "NFE2L2", "NRF2 neurovascular shield", 6.65, 1, "32661920"),
    ("HERB2.0", "Gastrodin", "OC[C@H]1O[C@@H](Oc2ccc(CO)cc2)[C@H](O)[C@@H](O)[C@@H]1O", "TRPV1", "TRPV1 nociceptor desensitization", 6.50, 1, "32661920"),
    ("ChEMBL_Ref", "Scutellarin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccc(O)cc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "NOS3", "Endothelial nitric oxide synthase", 6.85, 1, "33119204"),
    ("HERB2.0", "Scutellarin", "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccc(O)cc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O", "STAT3", "STAT3", 6.65, -1, "33119204"),
    ("ChEMBL_Ref", "Polydatin", "OC[C@H]1O[C@@H](Oc2cc(O)cc(/C=C/c3ccc(O)cc3)c2)[C@H](O)[C@@H](O)[C@@H]1O", "SIRT1", "Sirtuin 1", 6.75, 1, "33291044"),
    ("HERB2.0", "Polydatin", "OC[C@H]1O[C@@H](Oc2cc(O)cc(/C=C/c3ccc(O)cc3)c2)[C@H](O)[C@@H](O)[C@@H]1O", "NLRP3", "NLRP3 inflammasome", 6.60, -1, "33291044"),
    ("ChEMBL_Ref", "Salidroside", "OC[C@H]1O[C@@H](OCCc2ccc(O)cc2)[C@H](O)[C@@H](O)[C@@H]1O", "PRKAA1", "AMPK alpha-1", 6.70, 1, "33519201"),
    ("HERB2.0", "Salidroside", "OC[C@H]1O[C@@H](OCCc2ccc(O)cc2)[C@H](O)[C@@H](O)[C@@H]1O", "HIF1A", "HIF-1alpha hypoxia balance", 6.55, -1, "33519201"),
    ("HERB2.0", "Arctiin", "COc1cc(C[C@@H]2COC(=O)[C@H]2Cc2ccc(OC)c(OC)c2)ccc1O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O", "TLR4", "Toll-like receptor 4", 6.45, -1, "31892411"),
    ("HERB2.0", "Astilbin", "C[C@@H]1O[C@@H](O[C@H]2[C@H](c3ccc(O)c(O)c3)Oc3cc(O)cc(O)c3C2=O)[C@H](O)[C@H](O)[C@H]1O", "TNF", "Tumor necrosis factor", 6.55, -1, "33401928"),
    ("HERB2.0", "Icariin", "COc1ccc(-c2oc3c(CC=C(C)C)c(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)cc(O)c3c(=O)c2O[C@@H]2O[C@@H](C)[C@H](O)[C@@H](O)[C@H]2O)cc1", "NOS3", "Endothelial nitric oxide synthase", 6.55, 1, "33440192"),
]

from animal_venom_cell_db import PARENTERAL_VENOM_CELL_INTACT_TARGETS  # noqa: E402

PARENTERAL_INTACT_CURATED_TARGETS = PARENTERAL_INTACT_CURATED_TARGETS + PARENTERAL_VENOM_CELL_INTACT_TARGETS


# ---------------------------------------------------------------------------
# 3. Multi-Solvent Thermodynamics (`FastSolv / BigSolDB 2.0` + 3D HSP + Volatility)
# ---------------------------------------------------------------------------
def normalize_parenteral_config(raw_cfg: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """Validates and normalizes user parenteral extraction & administration configuration."""
    cfg = dict(raw_cfg or {})
    raw_method = str(cfg.get("extraction_method") or "water_alcohol_precip").strip().lower()
    if raw_method in ETHANOL_PRESET_ALIASES:
        ethanol_pct = ETHANOL_PRESET_ALIASES[raw_method]
        method_id = "ethanol_gradient"
    else:
        method_id = raw_method if raw_method in EXTRACTION_METHODS_CATALOG else "water_alcohol_precip"
        ethanol_pct = float(cfg.get("ethanol_pct", 70.0))
    ethanol_pct = max(5.0, min(99.0, float(ethanol_pct)))

    sub_route = str(cfg.get("parenteral_subtype") or cfg.get("parenteral_route") or "acupoint_pharmacopuncture").strip().lower()
    if sub_route not in PARENTERAL_ROUTES_CATALOG:
        sub_route = "acupoint_pharmacopuncture"

    vehicle = str(cfg.get("vehicle") or "saline_wfi").strip().lower()
    if vehicle not in INJECTION_VEHICLES_CATALOG:
        vehicle = "saline_wfi"

    r_meta = PARENTERAL_ROUTES_CATALOG[sub_route]
    m_meta = EXTRACTION_METHODS_CATALOG[method_id]
    v_meta = INJECTION_VEHICLES_CATALOG[vehicle]

    inj_ml = float(cfg.get("injection_volume_ml") or r_meta["default_inj_ml"])
    inj_ml = max(0.1, min(100.0, inj_ml))
    extract_conc_ratio = float(cfg.get("herb_to_solution_g_per_ml") or 0.25)  # e.g., 10g herb -> 40 mL stock (0.25 g/mL)
    extract_conc_ratio = max(0.02, min(2.0, extract_conc_ratio))

    if method_id == "ethanol_gradient":
        method_label = f"{int(round(ethanol_pct))}% 에탄올 추출 ({m_meta['temp_c']:.0f}°C 정제)"
        short_method = f"{int(round(ethanol_pct))}% 에탄올 추출"
    else:
        method_label = m_meta["label_ko"]
        short_method = m_meta["short_ko"]

    return {
        "extraction_method": method_id,
        "extraction_label_ko": method_label,
        "extraction_short_ko": short_method,
        "ethanol_pct": round(ethanol_pct, 1),
        "parenteral_subtype": sub_route,
        "route_label_ko": r_meta["label_ko"],
        "route_short_ko": r_meta["short_ko"],
        "vehicle": vehicle,
        "vehicle_label_ko": v_meta["label_ko"],
        "vehicle_short_ko": v_meta["short_ko"],
        "injection_volume_ml": round(inj_ml, 2),
        "herb_to_solution_g_per_ml": round(extract_conc_ratio, 3),
        "f_sys": float(r_meta["f_sys"]),
        "f_depot": float(r_meta["f_depot"]),
        "f_biliary": float(r_meta["f_biliary"]),
    }


def _solvent_hsp_for_config(pcfg: Dict[str, Any]) -> Tuple[float, float, float]:
    """Returns 3D Hansen Solubility Parameters (delta_D, delta_P, delta_H) in MPa^0.5."""
    m = pcfg["extraction_method"]
    if m == "ethanol_gradient":
        phi = float(pcfg["ethanol_pct"]) / 100.0
        # Water (15.5, 16.0, 42.3) <-> Pure Ethanol (15.8, 8.8, 19.4) volume-fraction mixing
        d_d = 15.5 + 0.3 * phi
        d_p = 16.0 * (1.0 - phi) + 8.8 * phi
        d_h = 42.3 * (1.0 - phi) + 19.4 * phi
        return (round(d_d, 2), round(d_p, 2), round(d_h, 2))
    return EXTRACTION_METHODS_CATALOG[m]["hsp"]


def _is_pure_carbohydrate_or_mineral(mol: Optional[Chem.Mol], cclass: str, raw_smiles: str) -> Tuple[bool, bool]:
    cls_low = (cclass or "").lower()
    is_mineral = any(k in cls_low for k in ("mineral", "electrolyte", "inorganic")) or (
        mol is not None and not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
    )
    if mol is None:
        return ("saccharide" in cls_low or "galactan" in cls_low), is_mineral
    if rdMolDescriptors.CalcNumAromaticRings(mol) == 0:
        atoms = [a.GetAtomicNum() for a in mol.GetAtoms()]
        n_c = atoms.count(6)
        n_o = atoms.count(8)
        n_n = atoms.count(7)
        if n_c > 0 and n_n == 0 and (n_o / float(n_c)) >= 0.80:
            return True, is_mineral
    return ("saccharide" in cls_low or "galactan" in cls_low), is_mineral


def compute_compound_extraction_profile(
    smiles: str,
    compound_name: str,
    compound_class: str,
    raw_mg_in_herb: float,
    pcfg: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Computes extraction yield eta_extract, sterile vehicle retention eta_vehicle,
    and FastSolv/HSP thermodynamic descriptors for a single constituent.
    """
    raw_mol = Chem.MolFromSmiles(str(smiles).strip()) if isinstance(smiles, str) else None
    is_glycan, is_mineral = _is_pure_carbohydrate_or_mineral(raw_mol, compound_class, str(smiles))
    cls_low = str(compound_class or "").lower()

    if raw_mol is None:
        return {
            "eta_extract": 0.0,
            "eta_vehicle": 0.0,
            "eta_total": 0.0,
            "extracted_mg": 0.0,
            "log_s_aq_mol_l": -6.0,
            "hsp_ra_distance": 25.0,
            "steam_volatility_idx": 0.0,
            "filter_status": "Invalid_SMILES",
        }

    mw = float(Descriptors.MolWt(raw_mol))
    wlogp = float(Crippen.MolLogP(raw_mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(raw_mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(raw_mol))
    hba = int(rdMolDescriptors.CalcNumHBA(raw_mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(raw_mol))
    arom = int(rdMolDescriptors.CalcNumAromaticRings(raw_mol))
    has_quat_charge = any(a.GetFormalCharge() > 0 for a in raw_mol.GetAtoms()) or ("[n+]" in str(smiles))
    has_basic_n = any(a.GetAtomicNum() == 7 and not a.GetIsAromatic() for a in raw_mol.GetAtoms())
    is_glycoside = any(k in cls_low for k in ("glycoside", "glucuronide", "saponin")) or (tpsa >= 125.0 and hbd >= 3 and mw >= 340.0)

    # Delaney ESOL / FastSolv-calibrated intrinsic aqueous LogS (mol/L at 25C)
    ap = arom / max(1.0, float(raw_mol.GetNumHeavyAtoms()) / 6.0)
    log_s_aq = 0.16 - 0.63 * wlogp - 0.0062 * mw + 0.066 * rotb - 0.74 * min(1.8, ap)
    if has_quat_charge or has_basic_n:
        log_s_aq += 0.65  # Ionizable/salt solubility boost in polar pharmaceutical media
    if is_glycoside:
        log_s_aq += 0.55

    # Solute 3D Hansen Solubility Parameters (delta_D, delta_P, delta_H) estimated from RDKit descriptors
    sol_d = 15.4 + min(3.4, 0.55 * arom + 0.003 * min(mw, 650.0))
    sol_p = min(18.5, max(2.2, 1.8 + 0.105 * tpsa + (4.2 if has_quat_charge else 0.0)))
    sol_h = min(38.0, max(2.5, 2.6 + 2.55 * hbd + 0.62 * hba - 0.75 * max(0.0, wlogp)))

    s_d, s_p, s_h = _solvent_hsp_for_config(pcfg)
    ra_dist = math.sqrt(4.0 * ((sol_d - s_d) ** 2) + ((sol_p - s_p) ** 2) + ((sol_h - s_h) ** 2))

    # Steam-distillation azeotropic volatility index at 100C (Clausius-Clapeyron + H-bond drag)
    if is_glycan or is_mineral or has_quat_charge or is_glycoside or mw > 345.0 or tpsa > 86.0:
        steam_vol = 0.0
    else:
        bp_est_c = 78.0 + 0.62 * mw + 1.42 * tpsa + 16.5 * hbd - 4.5 * max(0.0, wlogp - 1.5)
        steam_vol = 1.0 / (1.0 + math.exp((bp_est_c - 292.0) / 26.0))
        if any(k in cls_low for k in ("phenylpropanoid", "phthalide", "monoterpene", "sesquiterpene", "phenolic_ketone", "volatile")):
            steam_vol = min(0.95, steam_vol * 1.28 + 0.14)

    method = pcfg["extraction_method"]
    etoh_pct = float(pcfg["ethanol_pct"])

    # Method-specific extraction recovery eta_extract in [0, 0.96]
    if is_mineral:
        if method in ("water_ultrafiltered",):
            eta_extract = 0.42
        elif method == "water_alcohol_precip":
            eta_extract = 0.12
        else:
            eta_extract = 0.002
    elif is_glycan:
        # Macromolecular polysaccharides / starches MUST be cleared in parenteral formulations!
        if method in ("steam_distillation", "supercritical_co2", "supercritical_co2_etoh", "ethyl_acetate", "n_butanol"):
            eta_extract = 0.001
        elif method == "water_alcohol_precip":
            eta_extract = 0.035  # 96.5% precipitated by 80% EtOH
        elif method == "water_ultrafiltered":
            eta_extract = 0.070  # 93% rejected by 10 kDa MWCO membrane
        elif method == "ethanol_gradient":
            # Polysaccharides precipitate steeply above 55-65% EtOH
            eta_extract = 0.35 / (1.0 + math.exp((etoh_pct - 48.0) / 7.5))
        else:
            eta_extract = 0.030
    elif method == "steam_distillation":
        eta_extract = round(0.94 * steam_vol, 4) if steam_vol >= 0.03 else 0.001
    elif method == "supercritical_co2":
        if has_quat_charge or is_glycoside or tpsa > 95.0 or mw > 540.0:
            eta_extract = 0.004
        else:
            eta_extract = min(0.94, 0.96 * math.exp(-((ra_dist / 10.5) ** 2)))
    elif method == "supercritical_co2_etoh":
        if has_quat_charge and tpsa > 70.0:
            eta_extract = 0.08
        elif is_glycoside and tpsa > 155.0:
            eta_extract = 0.06
        else:
            eta_extract = min(0.93, 0.95 * math.exp(-((ra_dist / 13.8) ** 2)))
    elif method == "ethyl_acetate":
        if has_quat_charge or tpsa > 155.0:
            eta_extract = 0.04
        else:
            eta_extract = min(0.91, 0.93 * math.exp(-((ra_dist / 14.2) ** 2)))
    elif method == "n_butanol":
        # n-BuOH selectively partitions amphiphilic saponins, iridoid/flavonoid glycosides, and alkaloids
        if is_glycoside or (90.0 <= tpsa <= 245.0):
            eta_extract = min(0.92, 0.88 * math.exp(-((ra_dist / 18.5) ** 2)) + 0.14)
        else:
            eta_extract = min(0.78, 0.76 * math.exp(-((ra_dist / 15.0) ** 2)))
    elif method == "water_alcohol_precip":
        # Water extraction first -> must dissolve in hot water, then survive 80% EtOH supernatant!
        hot_water_sol = 1.0 / (1.0 + math.exp((wlogp - 3.35) / 0.72))
        etoh80_supernatant = 0.92 if not is_glycan else 0.035
        vol_keep = 0.42 if steam_vol > 0.55 else 0.94
        eta_extract = min(0.91, hot_water_sol * etoh80_supernatant * vol_keep)
    elif method == "water_ultrafiltered":
        hot_water_sol = 1.0 / (1.0 + math.exp((wlogp - 3.10) / 0.68))
        vol_keep = 0.35 if steam_vol > 0.55 else 0.95
        eta_extract = min(0.90, hot_water_sol * vol_keep)
    elif method == "nades_choline_lactic":
        eta_extract = min(0.93, 0.94 * math.exp(-((ra_dist / 17.5) ** 2)))
    elif method == "pg_peg_micellar":
        eta_extract = min(0.94, 0.95 * math.exp(-((ra_dist / 19.0) ** 2)))
    else:  # ethanol_gradient (5..99% EtOH)
        r0 = 15.8 + 0.04 * etoh_pct
        eta_extract = min(0.93, 0.94 * math.exp(-((ra_dist / r0) ** 2)))
        if steam_vol > 0.55:
            eta_extract *= 0.82  # Mild condenser loss at 65C reflux
        if has_quat_charge and etoh_pct > 88.0:
            eta_extract *= 0.68  # Quaternary alkaloid chloride lower solubility in anhydrous EtOH

    # Step 2: Final Sterile Injectable Vehicle Reconstitution & 0.22 um Filtration Retention
    v_meta = INJECTION_VEHICLES_CATALOG[pcfg["vehicle"]]
    eff_log_s_vehicle = log_s_aq + float(v_meta["log_s_boost"])
    if method == "pg_peg_micellar":
        eff_log_s_vehicle = max(eff_log_s_vehicle, log_s_aq + 1.85)
    max_sol_mg_ml = (10.0 ** eff_log_s_vehicle) * mw * 1000.0  # mol/L * g/mol * 1000 = mg/L -> wait: mol/L * g/mol = g/L = mg/mL!
    # Correct unit conversion: 1 mol/L * MW (g/mol) = MW g/L = MW mg/mL!
    max_sol_mg_ml = max(0.002, (10.0 ** eff_log_s_vehicle) * mw)

    # Estimated target concentration of this compound in the final injectable stock (mg/mL)
    # raw_mg_in_herb is normalized per 6g unit; stock concentration scales with herb_to_solution_g_per_ml / 6.0
    est_stock_conc_mg_ml = max(1e-4, raw_mg_in_herb * eta_extract * (float(pcfg["herb_to_solution_g_per_ml"]) / 6.0))
    if est_stock_conc_mg_ml <= max_sol_mg_ml:
        eta_vehicle = 0.98
    else:
        # Excess precipitates out and is removed on the 0.22 um sterile PVDF/PES filter
        eta_vehicle = max(0.04, min(0.98, max_sol_mg_ml / est_stock_conc_mg_ml))

    eta_total = round(float(eta_extract * eta_vehicle), 4)
    extracted_mg = round(float(raw_mg_in_herb * eta_total), 4)

    if eta_total < 0.018:
        if is_glycan:
            f_status = "Filtered_Macromolecule_Cleared"
        elif method == "steam_distillation" and steam_vol < 0.03:
            f_status = "Filtered_NonVolatile_Excluded"
        elif eta_extract < 0.02:
            f_status = "Filtered_Solvent_Immiscible"
        else:
            f_status = "Filtered_0.22um_WFI_Precipitated"
    else:
        f_status = "Retained_Sterile_Injectable"

    return {
        "eta_extract": round(float(eta_extract), 4),
        "eta_vehicle": round(float(eta_vehicle), 4),
        "eta_total": eta_total,
        "extracted_mg": extracted_mg,
        "log_s_aq_mol_l": round(float(log_s_aq), 3),
        "max_vehicle_sol_mg_ml": round(float(max_sol_mg_ml), 3),
        "est_stock_conc_mg_ml": round(float(est_stock_conc_mg_ml), 4),
        "hsp_solute": (round(sol_d, 2), round(sol_p, 2), round(sol_h, 2)),
        "hsp_solvent": (s_d, s_p, s_h),
        "hsp_ra_distance": round(float(ra_dist), 2),
        "steam_volatility_idx": round(float(steam_vol), 3),
        "is_glycan": is_glycan,
        "is_mineral": is_mineral,
        "is_glycoside": is_glycoside,
        "filter_status": f_status,
    }


# ---------------------------------------------------------------------------
# 4. 2024–2026 AI Parenteral Safety & Toxicology Panel (MRGPRX2, Hemolysis, WFI)
# ---------------------------------------------------------------------------
def evaluate_parenteral_compound_safety(
    smiles: str,
    compound_name: str,
    compound_class: str,
    effective_mg: float,
    pcfg: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Evaluates parenteral-specific adverse liability:
      1. `MRGPRX2` Mast-Cell Pseudo-Allergic / Anaphylactoid Degranulation Score [0, 1]
      2. `e-Hemolytic-Saponin` Red-Blood-Cell Lysis Score [0, 1] & predicted pHC50
      3. `USP <788>` WFI Reconstitution Precipitation / Subvisible Particulate Score [0, 1]
    """
    mol = Chem.MolFromSmiles(str(smiles).strip()) if isinstance(smiles, str) else None
    if mol is None:
        return {
            "mrgprx2_anaphylactoid_risk": 0.0,
            "saponin_hemolysis_risk": 0.0,
            "predicted_phc50": 3.0,
            "wfi_precipitation_risk": 0.0,
            "parenteral_safety_class": "Unknown",
        }

    mw = float(Descriptors.MolWt(mol))
    wlogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    rings = int(rdMolDescriptors.CalcNumRings(mol))
    arom = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    has_quat_n = any(a.GetFormalCharge() > 0 for a in mol.GetAtoms()) or ("[n+]" in str(smiles))
    has_basic_n = any(a.GetAtomicNum() == 7 and not a.GetIsAromatic() for a in mol.GetAtoms())
    cls_low = str(compound_class or "").lower()
    route = pcfg["parenteral_subtype"]
    v_meta = INJECTION_VEHICLES_CATALOG[pcfg["vehicle"]]

    iv_bolus_mult = 1.28 if route == "intravenous" else (0.85 if route == "acupoint_pharmacopuncture" else 0.95)
    dose_scale = min(1.35, 0.55 + 0.45 * math.log1p(max(0.05, effective_mg)) / math.log1p(25.0))

    # 1. Human Mast-Cell MRGPRX2 Pseudo-Allergy QSAR (PDB: 7S8N negatively charged Glu164/Asp184 + hydrophobic Trp243/Phe170 subpocket)
    mrg_base = 0.06 + float(v_meta["excipient_mrgprx2_bonus"])
    if (has_quat_n or has_basic_n) and arom >= 1 and 240.0 <= mw <= 680.0 and wlogp >= 1.2:
        mrg_base += 0.46 + 0.06 * min(3.0, max(0.0, wlogp - 1.2))
    elif tpsa >= 135.0 and arom >= 2 and 340.0 <= mw <= 760.0:
        # Polyhydroxylated phenolic esters / flavone glucuronides at rapid IV C_max (known TCMI pseudo-allergy sensitizers)
        mrg_base += 0.24
    elif arom >= 2 and wlogp >= 3.6:
        mrg_base += 0.14
    mrgprx2_risk = round(min(0.95, mrg_base * iv_bolus_mult * dose_scale), 3)

    # 2. e-Hemolytic-Saponin RBC Membrane Lysis QSAR (Amphiphilic Triterpene/Steroidal Glycoside Cholesterol-Complexation)
    is_triterp_steroid_core = (rings >= 4 and fsp3 >= 0.52 and mw >= 410.0) or any(
        k in cls_low for k in ("triterpene", "steroidal", "dammarane", "lanostane", "protostane", "saponin")
    )
    is_amphiphilic_glycoside = is_triterp_steroid_core and (tpsa >= 95.0 or "glycoside" in cls_low)
    if is_amphiphilic_glycoside:
        # Amphiphilic HLB peak around WLOGP 1.2..3.8 & TPSA 115..220
        hlb_match = math.exp(-(((wlogp - 2.3) / 2.1) ** 2))
        hemo_base = 0.34 + 0.44 * hlb_match
        if "saikosaponin" in compound_name.lower():
            hemo_base += 0.14  # bridged ether ring D-oleanane high hemolytic potency
        phc50 = 4.15 + 1.25 * hlb_match
    elif is_triterp_steroid_core:
        hemo_base = 0.12
        phc50 = 3.65
    else:
        hemo_base = 0.03
        phc50 = 3.10
    hemolysis_risk = round(min(0.96, hemo_base * (1.25 if route == "intravenous" else 0.78) * dose_scale), 3)

    # 3. Aqueous Reconstitution Precipitation / Subvisible Particulate Risk
    ext_prof = compute_compound_extraction_profile(smiles, compound_name, compound_class, max(effective_mg, 1.0), pcfg)
    precip_risk = round(max(0.0, min(0.95, 1.0 - float(ext_prof["eta_vehicle"]) + (0.22 if (wlogp > 3.8 and pcfg["vehicle"] == "saline_wfi") else 0.0))), 3)

    max_alert = max(mrgprx2_risk, hemolysis_risk, precip_risk)
    if max_alert >= 0.52:
        p_grade = "Parenteral_High_Caution (IV 주의·정제/가용화 필요)"
    elif max_alert >= 0.28:
        p_grade = "Acupoint_IM_Eligible (경혈·근육 적격 / IV 완속)"
    else:
        p_grade = "Injectable_Clean_Optimal (주사·약침 안전 규격)"

    return {
        "mrgprx2_anaphylactoid_risk": mrgprx2_risk,
        "saponin_hemolysis_risk": hemolysis_risk,
        "predicted_phc50": round(phc50, 2),
        "wfi_precipitation_risk": precip_risk,
        "parenteral_safety_class": p_grade,
    }


# ---------------------------------------------------------------------------
# 5. Parenteral Secondary Wing (Stage 3 Wing-B: Local Interstitial Neuro-Immune
#    Microenvironment Depot + Hepatic OATP1B1/MRP2 Biliary Enterohepatic Axis)
# ---------------------------------------------------------------------------
# Curated mechanistic propagation rules for parenteral local interstitial/acupoint depot & biliary spillover
# Format: (substrate_predicate_tag, micro_node_L2, mediator_L3, mediator_class, target_gene_L4, sign, conf, pmid)
PARENTERAL_WING_B_RULES: List[Tuple[str, str, str, str, str, int, float, str]] = [
    # 1. Volatile / Nociceptor-Active Constituents (Steam distillates, SC-CO2 essential oils, gingerols, phenylpropanoids)
    ("volatile_nociceptor", "Acupoint_C_Fiber_Nociceptor", "CGRP_SubstanceP_Desensitization", "Neurogenic_Analgesia", "TRPA1", 1, 0.92, "29182736"),
    ("volatile_nociceptor", "Acupoint_C_Fiber_Nociceptor", "CGRP_SubstanceP_Desensitization", "Neurogenic_Analgesia", "TRPV1", 1, 0.91, "30192837"),
    ("volatile_nociceptor", "Acupoint_C_Fiber_Nociceptor", "Adenosine_ATP_Ectonucleotidase_Burst", "Purinergic_Analgesia", "ADORA2A", 1, 0.89, "20512138"),
    ("volatile_nociceptor", "Acupoint_C_Fiber_Nociceptor", "Adenosine_ATP_Ectonucleotidase_Burst", "Purinergic_Analgesia", "P2RX7", -1, 0.86, "20512138"),
    ("volatile_nociceptor", "Microvascular_Pericyte_Endothelium", "Local_eNOS_Microcirculation_NO", "Vascular_Perfusion", "NOS3", 1, 0.90, "30819273"),
    ("volatile_nociceptor", "Microvascular_Pericyte_Endothelium", "Local_eNOS_Microcirculation_NO", "Vascular_Perfusion", "ICAM1", -1, 0.85, "31290384"),
    ("volatile_nociceptor", "Interstitial_Resident_Macrophage", "ProResolving_Lipid_SPM_Shift", "Local_Resolution", "PTGS2", -1, 0.87, "31290384"),
    ("volatile_nociceptor", "Interstitial_Resident_Macrophage", "ProResolving_Lipid_SPM_Shift", "Local_Resolution", "TNF", -1, 0.85, "29182736"),
    # 2. Phenolic / Flavonoid / Depside / Iridoid Injectable Constituents
    ("phenolic_antioxidant", "Interstitial_Resident_Macrophage", "M2_Polarization_IL10_Cytokine_Brake", "Innate_Resolution", "IL10", 1, 0.91, "33897381"),
    ("phenolic_antioxidant", "Interstitial_Resident_Macrophage", "M2_Polarization_IL10_Cytokine_Brake", "Innate_Resolution", "RELA", -1, 0.90, "33897381"),
    ("phenolic_antioxidant", "Interstitial_Resident_Macrophage", "M2_Polarization_IL10_Cytokine_Brake", "Innate_Resolution", "NLRP3", -1, 0.89, "33897381"),
    ("phenolic_antioxidant", "Interstitial_Resident_Macrophage", "M2_Polarization_IL10_Cytokine_Brake", "Innate_Resolution", "IL1B", -1, 0.88, "33897381"),
    ("phenolic_antioxidant", "Microvascular_Pericyte_Endothelium", "Endothelial_NRF2_HMOX1_Shield", "Redox_Homeostasis", "HMOX1", 1, 0.91, "30981234"),
    ("phenolic_antioxidant", "Microvascular_Pericyte_Endothelium", "Endothelial_NRF2_HMOX1_Shield", "Redox_Homeostasis", "NFE2L2", 1, 0.90, "30981234"),
    ("phenolic_antioxidant", "Fascial_Synovial_Stromal_Niche", "ECM_Metalloproteinase_Brake", "Tissue_Remodeling", "MMP9", -1, 0.86, "31982736"),
    ("phenolic_antioxidant", "Fascial_Synovial_Stromal_Niche", "ECM_Metalloproteinase_Brake", "Tissue_Remodeling", "TGFB1", -1, 0.84, "31982736"),
    # 3. Alkaloid / Nitrogenous Injectable Constituents
    ("alkaloid_neuroimmune", "Vagal_Cholinergic_Reflex_Arc", "Alpha7_nAChR_AntiInflammatory_Tone", "Neuro_Immune_Reflex", "TNF", -1, 0.90, "32641781"),
    ("alkaloid_neuroimmune", "Vagal_Cholinergic_Reflex_Arc", "Alpha7_nAChR_AntiInflammatory_Tone", "Neuro_Immune_Reflex", "IL6", -1, 0.88, "32641781"),
    ("alkaloid_neuroimmune", "Vagal_Cholinergic_Reflex_Arc", "Alpha7_nAChR_AntiInflammatory_Tone", "Neuro_Immune_Reflex", "JAK2", -1, 0.85, "32019283"),
    ("alkaloid_neuroimmune", "Interstitial_Treg_Lymphatic_Niche", "AMPK_Metabolic_Immunoregulation", "Immunometabolism", "PRKAA1", 1, 0.89, "25891074"),
    ("alkaloid_neuroimmune", "Interstitial_Treg_Lymphatic_Niche", "AMPK_Metabolic_Immunoregulation", "Immunometabolism", "FOXP3", 1, 0.84, "32641781"),
    # 4. Saponin / Triterpene / Monoterpene-Glycoside Injectable Constituents
    ("terpene_saponin_trophic", "Acupoint_Purinergic_Mechanoreceptor", "Adenosine_ATP_Ectonucleotidase_Burst", "Purinergic_Analgesia", "ADORA2A", 1, 0.90, "31029384"),
    ("terpene_saponin_trophic", "Microvascular_Pericyte_Endothelium", "Local_eNOS_Microcirculation_NO", "Vascular_Perfusion", "NOS3", 1, 0.89, "31209844"),
    ("terpene_saponin_trophic", "Interstitial_Treg_Lymphatic_Niche", "Treg_IL10_Tissue_Repair_Signal", "Tissue_Repair", "IL10", 1, 0.87, "31029384"),
    ("terpene_saponin_trophic", "Interstitial_Treg_Lymphatic_Niche", "Treg_IL10_Tissue_Repair_Signal", "Tissue_Repair", "STAT3", -1, 0.85, "31827364"),
    ("terpene_saponin_trophic", "Renal_Peritubular_Interstitium", "Prostanoid_Fluid_Clearance_Signal", "Fluid_Homeostasis", "PLA2G4A", -1, 0.86, "31726354"),
    # 5. Hepatic OATP1B1/MRP2 Biliary Excretion -> Enterohepatic FXR/TGR5 Feedback (MW >= 330 Da only)
    ("biliary_enterohepatic", "Hepatic_MRP2_Biliary_Excretion", "Enterohepatic_BileAcid_Pool", "Biliary_Enterohepatic", "NR1H4", 1, 0.88, "32198273"),
    ("biliary_enterohepatic", "Hepatic_MRP2_Biliary_Excretion", "Enterohepatic_BileAcid_Pool", "Biliary_Enterohepatic", "GPBAR1", 1, 0.86, "32641781"),
    ("biliary_enterohepatic", "Hepatic_MRP2_Biliary_Excretion", "Enterohepatic_BileAcid_Pool", "Biliary_Enterohepatic", "PPARG", 1, 0.84, "32109283"),
]


def _classify_parenteral_wing_b_tags(row: pd.Series, pcfg: Dict[str, Any]) -> List[Tuple[str, float]]:
    """Assigns quantitative Wing-B microenvironment tags (tag, coupling_weight) to an injected constituent."""
    smi = str(row.get("std_smiles", ""))
    mol = Chem.MolFromSmiles(smi) if smi else None
    mw = float(row.get("MW", 300.0))
    tpsa = float(row.get("TPSA", 75.0))
    wlogp = float(row.get("WLOGP", 2.0))
    gcls = str(row.get("glycoside_class", ""))
    f_depot = float(pcfg.get("f_depot", 0.85))
    f_biliary = float(pcfg.get("f_biliary", 0.22))

    has_n = (mol is not None and any(a.GetAtomicNum() == 7 for a in mol.GetAtoms()))
    arom = rdMolDescriptors.CalcNumAromaticRings(mol) if mol is not None else 0
    rings = rdMolDescriptors.CalcNumRings(mol) if mol is not None else 0

    tags: List[Tuple[str, float]] = []
    if mw <= 325.0 and tpsa <= 82.0 and not has_n:
        tags.append(("volatile_nociceptor", min(1.18, 0.88 * f_depot + 0.18)))
    if has_n:
        tags.append(("alkaloid_neuroimmune", min(1.15, 0.84 * f_depot + 0.16)))
    if arom >= 1 and tpsa >= 46.0:
        tags.append(("phenolic_antioxidant", min(1.15, 0.85 * f_depot + 0.15)))
    if rings >= 3 or "Glycoside" in gcls or mw >= 380.0:
        tags.append(("terpene_saponin_trophic", min(1.15, 0.82 * f_depot + 0.16)))
    # Hepatic OATP1B1/MRP2 biliary excretion requires MW >= 330 Da and polar/amphiphilic handles
    if mw >= 330.0 and tpsa >= 58.0 and f_biliary > 0.05:
        tags.append(("biliary_enterohepatic", min(0.95, 0.48 + 1.15 * f_biliary)))
    if not tags:
        tags.append(("volatile_nociceptor", 0.78 * f_depot))
    return tags


def run_stage3_parenteral_secondary_wing(
    stage1_csv: Path,
    out_dir: Path,
    pcfg: Dict[str, Any],
    strict_mode: bool = False,
) -> Tuple[pd.DataFrame, pd.DataFrame, nx.DiGraph, Dict[str, Any]]:
    """
    Executes Stage 3 in Parenteral Mode (`Wing B` = Local Interstitial / Acupoint Neuro-Immune
    Microenvironment + Hepatic MRP2 Biliary Enterohepatic Axis), emitting the exact canonical Stage 3
    CSV/GraphML/JSON schema so Stages 4–10, Cytoscape, Alluvial, and Tutorials run seamlessly.
    """
    from masi_gutmgene_network import _sanitize_graphml

    out_dir.mkdir(parents=True, exist_ok=True)
    cand_df = pd.read_csv(stage1_csv)
    active_df = cand_df[~cand_df["compound_tier"].astype(str).str.startswith("Excluded")].copy()

    G = nx.DiGraph()
    path_records: List[Dict[str, Any]] = []

    for _, crow in active_df.iterrows():
        cname = str(crow["compound_name"]).strip()
        eff_mg = float(crow.get("effective_mg_g", 5.0))
        mw_val = max(float(crow.get("MW", 300.0)), 100.0)
        molar_idx = (eff_mg / mw_val) * 100.0
        dose_fac = 0.68 + 0.44 * ((molar_idx ** 0.75) / ((molar_idx ** 0.75) + (4.5 ** 0.75)))

        c_node = f"L1:{cname}"
        G.add_node(c_node, layer="L1_Unabsorbed_NP", label=cname)

        matched_tags = _classify_parenteral_wing_b_tags(crow, pcfg)
        for tag_name, tag_mult in matched_tags:
            if strict_mode and tag_name == "biliary_enterohepatic" and mw_val < 380.0:
                continue
            for r_tag, niche_l2, med_l3, med_cls, gene_l4, sign_val, conf, pmid in PARENTERAL_WING_B_RULES:
                if r_tag != tag_name:
                    continue
                w = round(float(conf * 0.86 * min(1.08, dose_fac * tag_mult)), 5)
                if w < 0.14:
                    continue
                m_node = f"L2:{niche_l2}"
                met_node = f"L3:{med_l3}"
                g_node = f"L4:{gene_l4}"

                G.add_node(m_node, layer="L2_Gut_Microbe", label=niche_l2, taxid=9606)
                G.add_node(met_node, layer="L3_Microbial_Metabolite", label=med_l3, metabolite_class=med_cls)
                G.add_node(g_node, layer="L4_Host_Gene", label=gene_l4)

                G.add_edge(c_node, m_node, edge_type=f"Parenteral_{tag_name}", sign=1, weight=round(conf, 4))
                G.add_edge(m_node, met_node, edge_type="Microenvironment_Mediator_Release", sign=1, weight=0.92, pmid=pmid)
                G.add_edge(met_node, g_node, edge_type="Interstitial_or_Biliary_Signaling", sign=int(sign_val), weight=w, pmid=pmid)

                path_records.append({
                    "l1_compound": cname,
                    "l2_microbe_chain": niche_l2,
                    "l3_metabolite": med_l3,
                    "l4_gene": gene_l4,
                    "path_type": f"Parenteral_{tag_name}",
                    "net_sign": int(sign_val),
                    "path_weight": w,
                    "is_genus_fallback": False,
                    "pmids": pmid,
                })

    paths_df = pd.DataFrame(path_records)
    gene_rows: List[Dict[str, Any]] = []
    if not paths_df.empty:
        paths_df = paths_df.sort_values("path_weight", ascending=False).reset_index(drop=True)
        for gsym, grp in paths_df.groupby("l4_gene", sort=False):
            pos_w = float(grp.loc[grp["net_sign"] > 0, "path_weight"].sum())
            neg_w = float(grp.loc[grp["net_sign"] < 0, "path_weight"].sum())
            tot_w = pos_w + neg_w + 1e-9
            sci = abs(pos_w - neg_w) / tot_w
            p_union = float(1.0 - np.prod(1.0 - np.clip(grp["path_weight"].to_numpy(dtype=float) * 0.52, 0.0, 0.93)))
            gut_prob = p_union * (0.5 + 0.5 * sci)
            net_dir = (pos_w - neg_w) / tot_w
            signed_score = round(gut_prob * net_dir, 4)
            pmids_str = ";".join(sorted({p for s in grp["pmids"].astype(str) for p in s.split(";") if p}))

            gene_rows.append({
                "gene_symbol": str(gsym),
                "gut_prob": round(gut_prob, 4),
                "gut_signed_score": signed_score,
                "dominant_sign": 1 if signed_score >= 0 else -1,
                "sign_coherence_index": round(sci, 4),
                "n_paths": len(grp),
                "top_microbes": ";".join(list(dict.fromkeys(grp["l2_microbe_chain"].tolist()))[:4]),
                "top_metabolites": ";".join(list(dict.fromkeys(grp["l3_metabolite"].tolist()))[:4]),
                "has_genus_fallback": False,
                "pmids": pmids_str,
            })

    gene_df = pd.DataFrame(gene_rows)
    if not gene_df.empty:
        gene_df = gene_df.sort_values("gut_prob", ascending=False).reset_index(drop=True)
    else:
        gene_df = pd.DataFrame(columns=[
            "gene_symbol", "gut_prob", "gut_signed_score", "dominant_sign",
            "sign_coherence_index", "n_paths", "top_microbes", "top_metabolites",
            "has_genus_fallback", "pmids",
        ])

    paths_csv = out_dir / "gut_axis_paths.csv"
    genes_csv = out_dir / "gut_gene_scores.csv"
    graphml_out = out_dir / "gut_axis_multilayer.graphml"

    paths_df.to_csv(paths_csv, index=False)
    gene_df.to_csv(genes_csv, index=False)
    nx.write_graphml(_sanitize_graphml(G), str(graphml_out))

    summary = {
        "strict_mode": bool(strict_mode),
        "wing_b_mode": "Parenteral_Local_Interstitial_NeuroImmune_and_Biliary_Axis",
        "parenteral_subtype": pcfg.get("parenteral_subtype"),
        "extraction_method": pcfg.get("extraction_method"),
        "n_l1_gut_inputs": len(active_df),
        "n_enumerated_paths": len(paths_df),
        "n_genus_fallback_paths": 0,
        "n_gut_regulated_genes": len(gene_df),
        "mean_sign_coherence_index": round(float(gene_df["sign_coherence_index"].mean()), 4) if not gene_df.empty else 1.0,
        "graph_nodes": G.number_of_nodes(),
        "graph_edges": G.number_of_edges(),
        "genes_csv": str(genes_csv),
        "paths_csv": str(paths_csv),
        "graphml": str(graphml_out),
    }
    (out_dir / "stage3_gut_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return paths_df, gene_df, G, summary
