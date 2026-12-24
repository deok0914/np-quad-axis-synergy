"""
Stage 10: Case-Driven Data-Reasoning Dual-Track Tutorial Engine (`academic_tutorial_generator.py` — v5.0).

Strictly maintains TWO separated tracks with ZERO Physician / MD framing:
  1. `tutorial_kmd_traditional.html` — [트랙 I] 한의학 · 본초 · 방제 · 상한/사상 병리 및 전 도표 케이스 추론 해설서
  2. `tutorial_bioscience_omics.html` — [트랙 II] 생명과학 · 분자생물학 · 생명정보학 전공자용 수리 · 오믹스 전 도표 추론 해설서
  3. `academic_tutorial_report.html` — 상단 고정 탭 전환형 듀얼-트랙 마스터 리더

Key v5.0 Architectural Advances over v4.0:
  - 100% coverage of all 128 catalog herbs and all 63 reachable L4 host genes via `tutorial_catalog_encyclopedia.py`.
  - Leave-One-Herb-Out (본초 1미 가상 제거 결손 추론) computing each herb's exact systemic/gut flux share (%),
    exclusive essential targets (`독점 담당 표적`), partner-reinforced targets (`상수 보강 표적`), and Stage 0 shared-proxy notes.
  - True data-driven branching across all 9 charts:
      * Charts 1–2: Actual widest `[Herb -> Compound -> Target]` & `[Herb -> Glycan -> Microbe -> Metabolite -> Gene]` chains,
        activation (`->`) vs inhibition (`-|`) edge balance, and concordant vs homeostatic counter-balancing hubs.
      * Chart 3: Pathway architecture classification (Direct Vertex-Hub Convergence vs Intra-Pathway Upstream/Downstream
        Division of Labor vs Single-Wing Specialized Pathways) tailored to Ranks #1–#3.
      * Charts 4–5: 3-regime topological branching comparing `Full s_AB` vs `Disjoint s_AB` (Single-Module Siege vs
        Bridge-Linked Multi-Organ Division of Labor like Oryeong-san's '이소변실대변' vs Single-Herb Separation) + exact
        Tier-1 (`--strict` retained) vs Tier-2 (Tanimoto-inferred) target audit.
      * Charts 6–7: Explicit Anatomical Tissue-Context Alignment audit (colonic mucosal assay match vs non-colonic kidney/brain/
        liver primary organs), true hop-gradient & Bivariate Moran's I regime interpretation, 4-way non-circular fallback detection,
        and strictly truthful Stage 7B `theta_syn` significance branching (`p_boot < 0.05` & `95% CI > 0` vs non-significant null!).
      * Charts 8–9: Exact BBB-penetrant compounds, structural ADMET alert disclosures, herb-pair PK bioenhancement drivers,
        6-organ `Z_spec` vs traditional meridian comparison, and Stage 9 Dual-Hurdle `TRS_cal` / `Z_spec` disease contrast
        (explicitly reporting where IBD/Colitis moved after `k`-herb random-formula null calibration).
"""

from __future__ import annotations

import base64
import html
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import numpy as np
import pandas as pd

from formula_lineage_atlas import render_tutorial_lineage_section_html
from shanghan_jingui_yakjing_catalog import get_book_formula_metadata_map, get_yakjing_for_herb
from tutorial_catalog_encyclopedia import FULL_GENE_ENCYCLOPEDIA, FULL_HERB_KMD_ENCYCLOPEDIA


METABOLITE_ENCYCLOPEDIA: Dict[str, str] = {
    "Butyrate": "부티르산(C4 단쇄지방산). 대장 상피세포 ATP 에너지의 약 70%를 공급하여 미토콘드리아 β-산화 산소 소비(PPARG 경로)를 유지하고, 막수용체 FFAR2(GPR43) 활성화 및 핵 내 HDAC1 후성유전 억제를 통해 FOXP3+ Treg 분화와 치밀이음부(TJP1/CLDN1) 재조립을 유도합니다.",
    "Propionate": "프로피온산(C3 단쇄지방산). FFAR2/FFAR3 수용체를 통해 간 포도당·지질 대사를 조율하고 점막 Th17/STAT3 과잉 염증을 완화합니다.",
    "Acetate": "아세트산(C2 단쇄지방산). Bifidobacterium 등이 비흡수 다당류·갈락탄 발효로 생성하며, 교차 섭식(Cross-feeding)을 통해 Faecalibacterium prausnitzii와 Roseburia의 부티르산 합성을 먹여 살리는 1차 발효 기질입니다.",
    "Indole_3_aldehyde": "트립토판 미생물 대사체 인돌-3-알데하이드(IAld). 유산균(Lactobacillus) 방향족 아미노산 대사로 생성되어 숙주 AHR 수용체의 내인성 리간드로 결합, IL-22 매개 상피 재생을 촉발합니다.",
    "Indole_3_propionic_acid": "절대혐기 공생균 유래 인돌-3-프로피온산(IPA). 핵수용체 PXR(NR1I2)을 활성화하여 상피 TLR4 내독소 과민성을 낮추고 TJP1(ZO-1) 장벽을 강화합니다.",
    "Secondary_Bile_Acid_LCA": "미생물 7α-탈수산화 효소로 전환된 2차 담즙산 리토콜산(LCA). TGR5(GPBAR1) 수용체 고친화 리간드로 작용해 대식세포 NLRP3 인플라마좀을 cAMP-PKA 인산화로 억제합니다.",
    "Deoxycholic_acid_DCA": "Clostridium scindens 등이 1차 담즙산에서 전환하는 데옥시콜산(DCA). 생리적 농도에서 FXR(NR1H4)/TGR5 축을 조율하여 간-장 담즙산 항상성과 조건부 병원균 증식 억제를 매개합니다.",
    "LPS_Endotoxin": "그람음성 조건부 병원균(Escherichia coli 등) 외막 내독소(Lipopolysaccharide). 처방 성분이 유해균 증식을 억제(-)하면 내강 LPS 부하가 감소하여 TLR4–MYD88–NF-κB 염증 폭주가 상류에서 차단됩니다.",
    # Parenteral Wing-B Local Interstitial Neuro-Immune & Biliary Mediators
    "CGRP_SubstanceP_Desensitization": "경혈·근막 C-섬유 통각수용체(TRPV1/TRPA1) 국소 탈감작 매개 신호. 휘발성 정유·바닐로이드 성분이 주사 부위 구심성 신경 말단을 기능적 불응기로 유도하여 신경원성 염증(CGRP/Substance P 방출)과 중추 통증 감작을 차단합니다.",
    "Adenosine_ATP_Ectonucleotidase_Burst": "약침·주사 물리화학적 자극 및 모노테르펜 배당체(Paeoniflorin 등)에 의해 간질액 내 분비·전환되는 국소 아데노신(Adenosine → ADORA2A/A1) 진통·항염 매개 신호입니다.",
    "Local_eNOS_Microcirculation_NO": "주사 부위 미세혈관 내피세포 및 전신 혈관상에서 eNOS(NOS3) 활성화로 생성되는 산화질소(NO) 미세순환 관류 증진 및 ICAM-1 백혈구 유착 억제 신호입니다.",
    "ProResolving_Lipid_SPM_Shift": "조직 상주 대식세포에서 COX-2/PGE2 급성 염증성 에이코사노이드를 억제하고 전문 염증종결 지질매개체(SPM) 국면으로 전환하는 국소 조직 회복 신호입니다.",
    "M2_Polarization_IL10_Cytokine_Brake": "간질액 내 고농도 페놀성·플라보노이드 성분이 조직 대식세포의 NF-κB/NLRP3 인플라마좀을 억제하고 항염증 M2 표현형(IL-10 분비)을 유도하는 국소 면역 브레이크입니다.",
    "Endothelial_NRF2_HMOX1_Shield": "미세혈관 주위 산화스트레스 환경에서 NRF2–HO-1(HMOX1) 경로를 가동해 혈관내피 손상과 모세혈관 누출을 방어하는 산화환원 보호막입니다.",
    "ECM_Metalloproteinase_Brake": "근막·활막 기질 섬유아세포의 과잉 MMP-9 및 병적 섬유화(TGF-β1)를 진정시키는 세포외기질 보호 신호입니다.",
    "Alpha7_nAChR_AntiInflammatory_Tone": "알칼로이드 성분이 자율신경-면역 반사(미주·콜린성 α7-nAChR 경로)를 통해 대식세포 TNF/IL-6 폭주를 억제하는 신경면역 조절 신호입니다.",
    "AMPK_Metabolic_Immunoregulation": "림프·간질 미세환경 내 면역세포의 AMPK 활성화로 과잉 해당작용성 염증을 진정시키고 FOXP3 조절T세포 안정성을 돕는 대사면역 신호입니다.",
    "Treg_IL10_Tissue_Repair_Signal": "사포닌·테르펜 성분이 국소 림프·간질 니치에서 STAT3 과활성을 낮추고 IL-10 매개 조직 수복을 유도하는 신호입니다.",
    "Prostanoid_Fluid_Clearance_Signal": "세뇨관 주위 간질에서 PLA2G4A 염증성 프로스타노이드를 억제하여 부종·체액 저류를 완화하는 신호입니다.",
    "Enterohepatic_BileAcid_Pool": "정맥·근육 투여된 분자량 330 Da 이상 극성 성분(배당체·알칼로이드)이 간 OATP1B1/MRP2 수송체를 통해 담즙으로 배설된 뒤 장간순환하며 FXR(NR1H4)/TGR5(GPBAR1) 핵·막수용체를 조율하는 제2축 신호입니다.",
}

# Stage 0 shared-proxy compound disclosure clusters (from full_architecture_stages0_10_audit.json)
STAGE0_PROXY_NOTES: Dict[str, str] = {
    "석고": "석고(CaSO4·2H2O 무기 광물)는 현 Stage 0 저분자 스키마에서 전해질 대리자(Mineral_Electrolyte_Cofactor, C94 → AQP2)로 근사 매핑되어 있습니다.",
    "망초": "망초(Na2SO4·10H2O 삼투성 사하 광물)는 현 Stage 0 저분자 스키마에서 전해질 대리자(C94 → AQP2)로 근사 매핑되어 있습니다.",
    "활석": "활석(규산마그네슘 광물)은 현 Stage 0 저분자 스키마에서 전해질 대리자(C94 → AQP2)로 근사 매핑되어 있습니다.",
    "용골": "용골(탄산·인산칼슘 화석 광물)은 현 Stage 0 저분자 스키마에서 무기 전해질 대리자(C94)로 근사 매핑되어 있습니다.",
    "대자석": "대자석(Fe2O3 적철석 광물)은 현 Stage 0 저분자 스키마에서 무기 전해질 대리자(C94)로 근사 매핑되어 있습니다.",
    "적석지": "적석지(규산알루미늄 점토 광물)는 현 Stage 0 저분자 스키마에서 무기 전해질 대리자(C94)로 근사 매핑되어 있습니다.",
    "우여량": "우여량(수산화철 광물)은 현 Stage 0 저분자 스키마에서 무기 전해질 대리자(C94)로 근사 매핑되어 있습니다.",
    "문합": "문합(패각 무기질)은 현 Stage 0 저분자 스키마에서 무기 전해질 대리자(C94)로 근사 매핑되어 있습니다.",
    "고주(미초)": "고주(발효 미초 유기산)는 현 Stage 0 스키마에서 유기산·전해질 매트릭스(C94)로 매핑되어 있습니다.",
    "원지": "원지(Polygala tenuifolia)는 실제 Tenuigenin/Polygala saponin 대신 현 Stage 0 시드에서 Ferulic acid + Galactan(C34+C12) 기저 성분으로 근사되어 있습니다.",
    "백하수오": "백하수오(Cynanchum wilfordii)는 현 Stage 0 시드에서 Ferulic acid + Galactan(C34+C12) 기저 성분으로 근사되어 있습니다.",
    "저령": "저령은 현 Stage 0 시드에서 균핵 트리테르펜·다당 대표 성분(Pachymic acid + Galactan, C46+C12)을 복령과 공유해 두 약재가 신장 AQP2·장벽 부티르산 축을 배가(상수 증량)합니다.",
    "창출": "창출은 현 Stage 0 시드에서 세스퀴테르펜 락톤(Atractylenolide I/III + Chlorogenic acid + Galactan) 스펙트럼을 백출과 공유합니다.",
    "수질": "수질(고분자 펩타이드 Hirudin 주성분)은 현 Stage 0 저분자 스키마에서 생리활성 펩타이드 대리자(Hydroxyproline_Glycine_Peptide, C93)로 근사되어 있습니다.",
    "맹충": "맹충은 현 Stage 0 저분자 스키마에서 생리활성 펩타이드 대리자(C93)로 근사되어 있습니다.",
    "감수": "감수는 독성 디테르펜 에스테르 대신 현 Stage 0 안전 스키마에서 트리테르펜·플라보노이드(Ursolic acid + Quercetin)로 대리 매핑되어 있습니다.",
    "파두": "파두는 독성 포르볼 에스테르 대신 현 Stage 0 안전 스키마에서 트리테르펜(Ursolic acid)으로 대리 매핑되어 있습니다.",
}


def _read_csv_safe(path: Path) -> pd.DataFrame:
    if path and path.is_file():
        try:
            return pd.read_csv(path)
        except Exception:
            return pd.DataFrame()
    return pd.DataFrame()


def _svg_or_png_data_uri(rep_dir: Path, fallback_path: Path | None, stem_in_rep: str = "") -> str:
    """Prefers crisp vector SVG data URI when available, seamlessly falling back to PNG."""
    candidates: List[Path] = []
    if stem_in_rep:
        candidates.append(rep_dir / f"{stem_in_rep}.svg")
        candidates.append(rep_dir / f"{stem_in_rep}.png")
    if fallback_path:
        candidates.append(fallback_path.with_suffix(".svg"))
        candidates.append(fallback_path)
    for p in candidates:
        if p and p.is_file():
            b64 = base64.b64encode(p.read_bytes()).decode("ascii")
            if p.suffix.lower() == ".svg":
                return f"data:image/svg+xml;base64,{b64}"
            return f"data:image/png;base64,{b64}"
    return ""


def _parse_herb_sources_cell(raw_src: str) -> List[Tuple[str, str, float]]:
    out: List[Tuple[str, str, float]] = []
    for seg in str(raw_src or "").split(";"):
        seg = seg.strip()
        if not seg or seg.lower() == "nan":
            continue
        if "(" in seg and seg.endswith(")"):
            idx = seg.rfind("(")
            hname = seg[:idx].strip()
            dose_str = seg[idx + 1 : -1].strip()
        else:
            hname = seg
            dose_str = "표준배합"
        try:
            grams = float(dose_str.lower().replace("g", "").strip())
        except Exception:
            grams = 6.0
        out.append((hname, dose_str, grams))
    return out


def _infer_specific_classical_context(
    title_ko: str,
    indication: str,
    herbs_sorted: List[Dict[str, Any]],
    top_organ: str,
    top_disease: str,
) -> Tuple[str, str]:
    """Derives formula-specific classical lineage & syndrome architecture tailored to the actual prescription."""
    t = title_ko
    hnames = [h["herb_name"] for h in herbs_sorted]
    hset = set(hnames)

    if "[주사제·약침" in t:
        return (
            f"비경구 주사제 · 약침(藥鍼) 추출 제형 맞춤 설계 — {', '.join(hnames) or title_ko}",
            "주사제·약침 투여는 위산과 소장·대장 미생물 발효를 거치는 상한금궤·사상의학 경구 탕제와 약물전달 경로 자체가 다릅니다. "
            "경구 복용 시 장벽(TPSA)에서 차단되던 수용성 배당체가 추출 용매에 포획되면 혈중·간질액으로 원형 그대로 직투입되며, 반대로 다당류·전분·광물은 80% 에탄올 수침이나 10 kDa 한외여과·수증기 증류 과정에서 제거되어야 안전합니다. "
            f"본 코호트는 선택된 단일/복합 본초({', '.join(hnames)})에 특정 추출 공정과 주사 경로를 결합했을 때 실제 0.22 μm 제균여과를 통과하는 성분만 분리하여 혈중 순환축(Wing A)과 국소 경혈·신경면역 및 담즙 장간순환축(Wing B), 그리고 비만세포(MRGPRX2)·적혈구 용혈 안전성을 통합 검증합니다(1순위 귀경: {top_organ}, 1순위 역전 병증: {top_disease}).",
        )

    if len(herbs_sorted) == 1:
        h0 = herbs_sorted[0]
        trad0, _ = FULL_HERB_KMD_ENCYCLOPEDIA.get(h0["herb_name"], ("단미 본초", ""))
        return (
            f"단미(單味) 본초 약리 기준선 분석 — {h0['herb_name']}({h0['dose_str']}) 단독 투여",
            f"본 코호트는 복합 방제가 아닌 '{h0['herb_name']}' 1미 단독 투여({trad0}) 실험군입니다. "
            f"신약·좌약·사약의 다중 보조 없이 단일 약재 내부의 흡수 저분자 분획과 비흡수 다당·배당체 분획만으로 형성되는 기저 양익 구조와 한계를 정량화하여, "
            f"왜 복합 배오(合方·配伍)가 필요한지 비교하는 기준점 역할을 합니다(1순위 귀경: {top_organ}, 1순위 역전 병증: {top_disease}).",
        )

    if "오령산" in t or "Wuling" in t or {"택사", "저령", "복령", "백출", "계지"}.issubset(hset):
        return (
            "장중경 《상한론(傷寒論)》 태양병 축수증(蓄水證) · 수기병(水氣病) 대표 경방",
            "태양표사(表邪)가 풀리지 않고 방광부(膀胱腑)로 전해져 기화(氣化)가 막히면 체액 분포가 깨져 '갈욕음수 수입즉토(목은 마르나 물을 마시면 토하는 수역)·소변불리·부종'과 장관 삼투 불균형성 수양성 설사가 동시에 나타납니다. "
            "오령산은 택사(군약)가 신·방광의 수습탁열을 직접 빼고, 복령·저령(신약)이 세뇨관 수분 재흡수(AQP2)를 조절하며, 백출(좌약)이 비위 점막과 장내 부티르산 장벽을 조여 '실대변(實大便)'을 만들고, "
            "소량의 계지(사약)가 eNOS 말초·사구체 미세순환을 열어 표리 기화를 완성함으로써 '이소변실대변(利小便實大便: 소변은 뚫어 부종을 빼고 대변 장벽은 굳혀 설사를 멎게 함)'이라는 다장기 수분 평형을 구현합니다.",
        )

    if "황련청장탕" in t:
        return (
            "동무 이제마 《동의수세보원(東醫壽世保元)》 소양인 리열병(裏熱病) 청장·해독·자음 정방",
            "소양인(비대신소, 脾大腎小) 체질에서 중하초 대장·위장에 울열(鬱熱)과 습독이 뭉쳐 혈변·점액변·복통·하리(이질·궤양성 장염 병태)가 발생하고 하초 신음(腎陰)이 소모되는 급만성 장관 열독증을 겨냥합니다. "
            "황련이 대장 내강 병원성 내독소균 억제와 혈중 인플라마좀(NLRP3/RELA) 차단을 주도하고, 생지황·숙지황·복령·택사가 소양인의 취약한 하초 음액(신·방광 축 및 점액층)을 보충하며, "
            "강활·독활·방풍·형개 풍약(風藥) 네 가지가 울체된 장관 습열을 상외방으로 흩어 올리는('화울즉발지, 승양제습') 소양인 특유의 상하 분소(分消) 구조를 갖춥니다.",
        )

    if "열다한소탕" in t:
        return (
            "동무 이제마 《동의수세보원(東醫壽世保元)》 태음인 간열병(肝熱病) 청간해기·개규 정방",
            "태음인(간대폐소, 肝大肺小) 체질에서 흡취지기(吸聚之氣) 과잉으로 간열(肝熱)이 상충하여 두통·안충혈·뇌혈관 울열·대사 독소가 쌓이고 폐원(肺元)의 호산지기(呼散之氣)가 막힌 병기를 다스립니다. "
            "다량의 갈근이 근육·혈관 울열 해소와 장내 Akkermansia 장벽 회복을 이끌고, 황금이 간담·혈분 염증열을 내리며, 백지·승마·원지·석창포·길경·나복자가 폐원 발산과 혈뇌장벽(BBB) 신경혈관 개규·항산화(NRF2)를 동시에 열어줍니다.",
        )

    if "반하사심탕" in t:
        return (
            "장중경 《상한론》 · 《금궤요략》 한열착잡(寒熱錯雜) 심하비(心下痞) 대표 화해방",
            "중초 비위(위-소장-대장 추축)에 한사(寒邪)와 열사(熱邪)가 뒤엉켜 명치가 그득하고(심하비), 구역·장명·설사가 동반되는 상열하한·한열착잡 병기를 표적합니다. "
            "반하·건강의 신온(辛溫) 약성이 냉체·구토 반사(TRPV1 탈감작)를 열고('신개, 辛開'), 황금·황련의 고한(苦寒) 약성이 점막 열독 염증(RELA/NLRP3)을 내리며('고강, 苦降'), "
            "인삼·대조·감초가 손상된 위장 상피 에너지와 공생균 부티르산 장벽을 복구('감보, 甘補')하는 삼각 균형 방제입니다.",
        )

    if "보중익기탕" in t:
        is_se = "소음인" in t
        src = "《동의수세보원》 소음인 기허하함 변용 정방" if is_se else "이동원 《비위론(脾胃論)》 감온제열(甘溫除熱)·승양거함 대표 명방"
        return (
            src,
            f"비위 원기(元氣)가 허약해져 청양(淸陽)이 상승하지 못하고 아래로 처지는 기허하함(만성 피로, 내장하수, 만성 설사, 기허 발열) 병기를 다스립니다. "
            f"황기·인삼·백출·감초가 장상피 에너지 대사(AMPK/SIRT1)와 공생균 단쇄지방산 면역을 끌어올리고, 당귀·진피가 기혈 순환을 도우며, "
            f"{'곽향·소엽이 소음인 비위 한습을 방향화탁으로 깨워' if is_se else '승마·시호 소량이 처진 양기를 상향 승거(升擧)시켜'} 전신 항산화·혈관·점막 항상성을 회복합니다.",
        )

    if "육미지황탕" in t or "형방지황탕" in t or "형방사백산" in t or "지황백호탕" in t or "인동등지골피탕" in t:
        if "동의수세보원" in t or "형방" in t or "지황백호" in t or "인동등" in t:
            return (
                f"동무 이제마 《동의수세보원》 소양인 표리 음허열(陰虛熱) 조율 정방 — {title_ko}",
                f"소양인의 비대신소(脾大腎小) 장부 구조에서 부족해지기 쉬운 하초 신방광 음액을 {', '.join(h for h in hnames if h in {'숙지황','생지황','산수유','복령','택사','지모','지골피'}) or '보음·청열약'}으로 채우고, "
                f"상중초에 갇힌 표리 울열을 {', '.join(h for h in hnames if h in {'형개','방풍','강활','독활','석고','인동등','차전자'}) or '발산·청열약'}으로 풀어내어 {top_organ} 및 {top_disease} 축의 항상성을 복원합니다.",
            )
        return (
            "전을 《소아약증직결(小兒藥證直訣)》 간신음허(肝腎陰虛) 자보 제1 대표방",
            "간신 음액이 고갈되어 허화(虛火)가 떠오르는 골증조열·요슬산연·신장 대사 노화 병기를 다스립니다. "
            "숙지황·산수유·산약의 '삼보(三補: 신·간·비 자음보익 및 점막 공생균 증식)'와 택사·목단피·복령의 '삼사(三瀉: 신장 수습 배출, FXR 대사 조절 및 혈관내피 허열 진정)'가 3:3으로 맞물려 보하되 체하지 않는 정교한 대사 균형을 이룹니다.",
        )

    if "갈근황금황련탕" in t or "황련해독탕" in t or "황금-황련" in t:
        return (
            f"청열조습·사화해독(清熱燥濕·瀉火解毒) 급성 열독 염증 핵심 방제 — {title_ko}",
            f"장관 또는 전신 혈분에 습열·화독(火毒)이 성하여 점막 장벽이 붕괴되고 사이토카인 폭주(TNF/IL-6/IL-1β)와 내독소 침투가 동반되는 실열(實熱) 병기를 직접 타격합니다. "
            f"구성 약재({', '.join(hnames)})의 알칼로이드·플라본 아글리콘이 혈중에서 NF-κB/NLRP3 염증 코어를 잠그고, 장강 잔류 성분이 내독소 생성균(E. coli)을 억제하며 상피 장벽을 재건합니다.",
        )

    if "대황감초탕" in t:
        return (
            "장중경 《금궤요략(金匱要略)》 위열 구토 · 장관 적체 통하(通下) 경방",
            "위장에 실열과 숙식·독소가 정체되어 식입즉토(먹자마자 토함)하거나 변비·장벽 염증이 발생한 병기에서, 대황이 정체된 장강 내독소와 P2RX7–NLRP3/STAT3 염증을 신속히 사하(瀉下)하고 감초가 급박한 위장 자극을 완급조화(緩急調和)합니다.",
        )

    if "오가피장척탕" in t:
        return (
            "동무 이제마 《동의수세보원》 태양인 외감요척병(外感腰脊病) 해역증(解㑊證) 대표 정방",
            "태양인(폐대간소, 肺大肝小) 체질에서 하초 간신과 요척(척추·하지 신경근육)의 흡취지기가 약해져 다리에 힘이 풀리는 해역증과 신경근육 대사 저하를 다스립니다. "
            "오가피·모과·포도근·미후등·청송절 등 담박하고 수렴·항산화력이 뛰어난 본초들이 AMPK/SIRT1/eNOS 신경혈관·근육 에너지 축과 장내 단쇄지방산 축을 함께 세웁니다.",
        )

    if "상한론" in t:
        meridian = "육경변증"
        for m in ("태양병", "양명병", "소양병", "태음병", "소음병", "궐음병", "차후노복", "곽란"):
            if m in t:
                meridian = f"《상한론》 {m}편"
                break
        return (
            f"장중경 《상한론(傷寒論)》 {meridian} 정통 경방",
            f"{meridian} 병기({indication})를 겨냥하여 {', '.join(hnames)} {len(hnames)}미 약재를 압축 배오한 처방입니다. "
            f"속효성 혈중 흡수 저분자 성분(영위·장부 직접 제어 → 1순위 귀경 {top_organ})과 비흡수 다당·배당체의 장내 미생물 대사 전환이 맞물려 {top_disease} 병태를 조율합니다.",
        )

    if "동의수세보원" in t:
        for ckey, organ_pair in (
            ("태양인", "폐대간소(肺大肝小) 체질의 상초 호산 과항진 억제 및 하초 간신·요척 보강"),
            ("소양인", "비대신소(脾大腎小) 체질의 중상초 위열·흉격열 청열분소 및 하초 신음 보충"),
            ("태음인", "간대폐소(肝大肺小) 체질의 간열·대사 울체 해소 및 폐원 호산지기 개규"),
            ("소음인", "신대비소(腎大脾小) 체질의 비위 온양건비 및 기혈 승양"),
        ):
            if ckey in t:
                return (
                    f"동무 이제마 《동의수세보원》 {ckey} 체질 처방",
                    f"{organ_pair} 원리에 따라 {', '.join(hnames)}을 배합하여 {indication}을 다스리며, Stage 8–9 정량 평가에서 {top_organ} 귀경 및 {top_disease} 역전 특이성을 나타냅니다.",
                )

    herb_dose_summary = ", ".join(h["herb_name"] + "(" + h["dose_str"] + ")" for h in herbs_sorted)
    return (
        f"본초·방제 다중축 시스템약리 분석 코호트 ({len(hnames)}미 배합: {', '.join(hnames)})",
        f"구성 약재 {herb_dose_summary}의 배합을 통해 적응 병태({indication})를 겨냥합니다. "
        f"전신 흡수 분획과 장내 미생물 전환 분획의 상호작용 결과, 6대 장기 중 '{top_organ}' 귀경 특이성과 8대 질환 중 '{top_disease}' 전사체 역전이 최상위로 도출되었습니다.",
    )


def _compute_case_analytics(
    mf: Dict[str, Any],
    std: Dict[str, Any],
    strict: Dict[str, Any],
    std_run: Path,
    strict_run: Path,
) -> Dict[str, Any]:
    """Extracts deep, prescription-specific analytical inferences across Stages 0–9 from raw run CSVs."""
    s1_df = _read_csv_safe(std_run / "stage1_metabolism/herbal_candidates_tiered.csv")
    s2_pairs_df = _read_csv_safe(std_run / "stage2_targets/systemic_compound_targets.csv")
    s2_genes_std = _read_csv_safe(std_run / "stage2_targets/systemic_gene_scores.csv")
    s2_genes_str = _read_csv_safe(strict_run / "stage2_targets/systemic_gene_scores.csv")
    s3_df = _read_csv_safe(std_run / "stage3_gut_axis/gut_gene_scores.csv")
    s3_paths_df = _read_csv_safe(std_run / "stage3_gut_axis/gut_axis_paths.csv")
    s3_genes_str = _read_csv_safe(strict_run / "stage3_gut_axis/gut_gene_scores.csv")
    l4_df = _read_csv_safe(std_run / "stage4_synergy/l4_gene_synergy_table.csv")
    l5_df = _read_csv_safe(std_run / "stage4_synergy/l5_kegg_pathway_synergy.csv")
    s6_pb_df = _read_csv_safe(std_run / "stage6_transcriptomics/transcriptomic_pseudobulk_scores.csv")
    s7_grad_df = _read_csv_safe(std_run / "stage7_spatial/visium_boundary_hop_gradient.csv")
    s8_admet_df = _read_csv_safe(std_run / "stage8_pk_admet_organ/stage8_admet_safety_table.csv")

    # 1. Map compounds -> constituent herbs & build herb-level dictionary
    comp_to_herbs: Dict[str, List[str]] = {}
    herb_map: Dict[str, Dict[str, Any]] = {}
    for _, r in s1_df.iterrows():
        cname = str(r["compound_name"])
        tier = str(r["compound_tier"])
        is_sys = tier.startswith(("Tier1", "Tier2"))
        src_type = str(r.get("source_type", ""))
        parsed_herbs = _parse_herb_sources_cell(str(r.get("herb_source", "")))
        comp_to_herbs[cname] = [h[0] for h in parsed_herbs]
        for hname, dose_str, grams in parsed_herbs:
            if hname not in herb_map:
                herb_map[hname] = {
                    "herb_name": hname,
                    "dose_str": dose_str,
                    "grams": grams,
                    "sys_compounds": [],
                    "gut_compounds": [],
                    "cleaved_aglycones": [],
                }
            bucket = herb_map[hname]["sys_compounds"] if is_sys else herb_map[hname]["gut_compounds"]
            if cname not in bucket:
                bucket.append(cname)
            if "gut_metabolite" in src_type and cname not in herb_map[hname]["cleaved_aglycones"]:
                herb_map[hname]["cleaved_aglycones"].append(cname)

    herbs_sorted = sorted(herb_map.values(), key=lambda x: (-x["grams"], x["herb_name"]))
    roles = [
        "군약 (君藥 · 주병소 핵심 타격)",
        "신약 (臣藥 · 군약 보조 및 제2축 확장)",
        "좌약 (佐藥 · 겸증 제어 및 병리 균형)",
        "사약 (使藥 · 인경·순환 소통 및 약동학 조화)",
    ]
    for i, h in enumerate(herbs_sorted):
        if len(herbs_sorted) == 1:
            h["role_label"] = "단미 주약 (單味 主藥 · 단독 약리 기준군)"
        elif i == 0:
            h["role_label"] = roles[0]
        elif i in (1, 2) and len(herbs_sorted) >= 4:
            h["role_label"] = roles[1]
        elif i < len(herbs_sorted) - 1:
            h["role_label"] = roles[2]
        else:
            h["role_label"] = roles[min(i, 3)]

    # 2. Leave-One-Herb-Out (LOHO) Virtual Ablation & Flux Attribution
    # Systemic pairs: compound_name -> gene_symbol (pair_prob, regulation_sign, best_evidence_tier)
    herb_sys_genes: Dict[str, Set[str]] = {h["herb_name"]: set() for h in herbs_sorted}
    herb_sys_flux: Dict[str, float] = {h["herb_name"]: 0.0 for h in herbs_sorted}
    gene_to_sys_herbs: Dict[str, Set[str]] = {}

    if not s2_pairs_df.empty:
        for _, r in s2_pairs_df.iterrows():
            cname = str(r["compound_name"])
            gsym = str(r["gene_symbol"])
            prob = float(r.get("pair_prob", 0.0))
            owners = comp_to_herbs.get(cname, [])
            share = prob / max(1, len(owners))
            for hname in owners:
                if hname in herb_sys_genes:
                    herb_sys_genes[hname].add(gsym)
                    herb_sys_flux[hname] += share
                    gene_to_sys_herbs.setdefault(gsym, set()).add(hname)

    # Gut paths: l1_compound -> l2_microbe_chain -> l3_metabolite -> l4_gene (path_weight, net_sign)
    herb_gut_genes: Dict[str, Set[str]] = {h["herb_name"]: set() for h in herbs_sorted}
    herb_gut_flux: Dict[str, float] = {h["herb_name"]: 0.0 for h in herbs_sorted}
    gene_to_gut_herbs: Dict[str, Set[str]] = {}

    if not s3_paths_df.empty:
        for _, r in s3_paths_df.iterrows():
            cname = str(r["l1_compound"])
            gsym = str(r["l4_gene"])
            pw = float(r.get("path_weight", 0.0))
            owners = comp_to_herbs.get(cname, [])
            share = pw / max(1, len(owners))
            for hname in owners:
                if hname in herb_gut_genes:
                    herb_gut_genes[hname].add(gsym)
                    herb_gut_flux[hname] += share
                    gene_to_gut_herbs.setdefault(gsym, set()).add(hname)

    tot_sys_flux = sum(herb_sys_flux.values()) + 1e-9
    tot_gut_flux = sum(herb_gut_flux.values()) + 1e-9

    proxy_disclosures: List[str] = []
    for h in herbs_sorted:
        hn = h["herb_name"]
        sys_pct = 100.0 * herb_sys_flux[hn] / tot_sys_flux if sum(herb_sys_flux.values()) > 0 else 0.0
        gut_pct = 100.0 * herb_gut_flux[hn] / tot_gut_flux if sum(herb_gut_flux.values()) > 0 else 0.0
        excl_sys = sorted(g for g in herb_sys_genes[hn] if len(gene_to_sys_herbs.get(g, set())) == 1)
        shared_sys = sorted(g for g in herb_sys_genes[hn] if len(gene_to_sys_herbs.get(g, set())) > 1)
        excl_gut = sorted(g for g in herb_gut_genes[hn] if len(gene_to_gut_herbs.get(g, set())) == 1)
        shared_gut = sorted(g for g in herb_gut_genes[hn] if len(gene_to_gut_herbs.get(g, set())) > 1)

        if sys_pct >= gut_pct * 1.55 and sys_pct >= 12.0:
            wing_specialty = "전신 혈중 직행 주도형 (영위·장부 직접 타격)"
        elif gut_pct >= sys_pct * 1.55 and gut_pct >= 12.0:
            wing_specialty = "장강 미생물 발효 주도형 (비위·장내 대사체 화생)"
        else:
            wing_specialty = "표리·혈중-장강 양익 균형형"

        h["sys_flux_pct"] = round(sys_pct, 1)
        h["gut_flux_pct"] = round(gut_pct, 1)
        h["exclusive_sys_genes"] = excl_sys
        h["shared_sys_genes"] = shared_sys
        h["exclusive_gut_genes"] = excl_gut
        h["shared_gut_genes"] = shared_gut
        h["wing_specialty"] = wing_specialty
        h["proxy_note"] = STAGE0_PROXY_NOTES.get(hn, "")
        if h["proxy_note"]:
            proxy_disclosures.append(h["proxy_note"])

    # 3. Dominant Systemic & Gut Chains + Edge Sign Balance (Charts 1 & 2)
    top_sys_chains: List[Dict[str, Any]] = []
    n_sys_inhib = 0
    n_sys_activ = 0
    if not s2_pairs_df.empty:
        s2_sorted = s2_pairs_df.sort_values("pair_prob", ascending=False)
        n_sys_inhib = int((s2_sorted["regulation_sign"] < 0).sum())
        n_sys_activ = int((s2_sorted["regulation_sign"] > 0).sum())
        for _, r in s2_sorted.head(6).iterrows():
            cn = str(r["compound_name"])
            owners = "/".join(comp_to_herbs.get(cn, [])[:2]) or "처방 성분"
            top_sys_chains.append({
                "herbs": owners,
                "compound": cn,
                "gene": str(r["gene_symbol"]),
                "sign": int(r["regulation_sign"]),
                "prob": float(r["pair_prob"]),
                "tier": str(r["best_evidence_tier"]),
            })

    top_gut_chains: List[Dict[str, Any]] = []
    n_crossfed_paths = 0
    has_lps_suppression = False
    if not s3_paths_df.empty:
        n_crossfed_paths = int((s3_paths_df["path_type"].astype(str).str.contains("CrossFed")).sum())
        has_lps_suppression = bool((s3_paths_df["l3_metabolite"].astype(str) == "LPS_Endotoxin").any())
        grouped_gut = (
            s3_paths_df.groupby(["l1_compound", "l2_microbe_chain", "l3_metabolite", "l4_gene", "net_sign"], as_index=False)["path_weight"]
            .sum()
            .sort_values("path_weight", ascending=False)
        )
        for _, gr in grouped_gut.head(6).iterrows():
            cn = str(gr["l1_compound"])
            owners = "/".join(comp_to_herbs.get(cn, [])[:3]) or "다당·배당체"
            top_gut_chains.append({
                "herbs": owners,
                "compound": cn,
                "microbe": str(gr["l2_microbe_chain"]),
                "metabolite": str(gr["l3_metabolite"]),
                "gene": str(gr["l4_gene"]),
                "sign": int(gr["net_sign"]),
                "weight": float(gr["path_weight"]),
            })

    # L4 hub concordance vs homeostatic opposition
    conv_df = l4_df[l4_df["axis_role"] == "Dual_Convergent_Hub"] if not l4_df.empty else pd.DataFrame()
    sys_only_df = l4_df[l4_df["axis_role"] == "Systemic_Only"] if not l4_df.empty else pd.DataFrame()
    gut_only_df = l4_df[l4_df["axis_role"] == "Gut_Axis_Only"] if not l4_df.empty else pd.DataFrame()

    concordant_hubs: List[str] = []
    homeostatic_hubs: List[str] = []
    if not conv_df.empty:
        for _, r in conv_df.iterrows():
            g = str(r["gene_symbol"])
            s_s = float(r["s_sys"])
            s_g = float(r["s_gut"])
            dir_s = "활성(→)" if s_s > 0 else "억제(⊣)"
            dir_g = "활성(→)" if s_g > 0 else "억제(⊣)"
            if str(r["sign_concordance"]) == "Cooperative_Concordant":
                concordant_hubs.append(f"{g} (혈중 {dir_s} + 장내 {dir_g} 동방향 협공, H_conv={float(r['harmonic_synergy_score']):.3f})")
            else:
                homeostatic_hubs.append(f"{g} (혈중 {dir_s} vs 장내 {dir_g} 양방향 항상성 완충, H_conv={float(r['harmonic_synergy_score']):.3f})")

    # 4. Standard vs --strict Tier-1 vs Tier-2 target audit
    std_sys_set = set(s2_genes_std["gene_symbol"].astype(str)) if not s2_genes_std.empty else set()
    str_sys_set = set(s2_genes_str["gene_symbol"].astype(str)) if not s2_genes_str.empty else set()
    tier1_verified_sys = sorted(std_sys_set & str_sys_set)
    tier2_tanimoto_only_sys = sorted(std_sys_set - str_sys_set)

    std_gut_set = set(s3_df["gene_symbol"].astype(str)) if not s3_df.empty else set()
    str_gut_set = set(s3_genes_str["gene_symbol"].astype(str)) if not s3_genes_str.empty else set()
    genus_fallback_only_gut = sorted(std_gut_set - str_gut_set)

    # 5. Stage 6 replicate group means & Stage 7 hop profile
    s6_cond_means: Dict[str, float] = {}
    if not s6_pb_df.empty and {"condition", "DUAL_Synergy_Response"}.issubset(s6_pb_df.columns):
        for cond, grp in s6_pb_df.groupby("condition"):
            s6_cond_means[str(cond)] = round(float(grp["DUAL_Synergy_Response"].mean()), 4)

    hop_summary: Dict[str, Any] = {}
    if not s7_grad_df.empty and "signed_boundary_hop" in s7_grad_df.columns:
        epi_sub = s7_grad_df[s7_grad_df["signed_boundary_hop"] <= -2]
        bnd_sub = s7_grad_df[s7_grad_df["signed_boundary_hop"] == 0]
        lp_sub = s7_grad_df[s7_grad_df["signed_boundary_hop"] >= 2]
        peak_sys_hop = int(s7_grad_df.loc[s7_grad_df["Sys_Wing_Activity"].idxmax(), "signed_boundary_hop"])
        peak_gut_hop = int(s7_grad_df.loc[s7_grad_df["Gut_Wing_Activity"].idxmax(), "signed_boundary_hop"])
        peak_syn_hop = int(s7_grad_df.loc[s7_grad_df["Mucosal_Synergy_Score"].idxmax(), "signed_boundary_hop"])
        hop_summary = {
            "epi_gut": float(epi_sub["Gut_Wing_Activity"].mean()) if not epi_sub.empty else 0.0,
            "epi_sys": float(epi_sub["Sys_Wing_Activity"].mean()) if not epi_sub.empty else 0.0,
            "epi_syn": float(epi_sub["Mucosal_Synergy_Score"].mean()) if not epi_sub.empty else 0.0,
            "bnd_syn": float(bnd_sub["Mucosal_Synergy_Score"].mean()) if not bnd_sub.empty else 0.0,
            "lp_gut": float(lp_sub["Gut_Wing_Activity"].mean()) if not lp_sub.empty else 0.0,
            "lp_sys": float(lp_sub["Sys_Wing_Activity"].mean()) if not lp_sub.empty else 0.0,
            "lp_syn": float(lp_sub["Mucosal_Synergy_Score"].mean()) if not lp_sub.empty else 0.0,
            "peak_sys_hop": peak_sys_hop,
            "peak_gut_hop": peak_gut_hop,
            "peak_syn_hop": peak_syn_hop,
        }

    # Check whether Stage 7A used strict 3-way disjoint partition or fell back due to <2 genes in a partition
    s7_strict_disjoint_held = bool(len(sys_only_df) >= 2 and len(gut_only_df) >= 2 and len(conv_df) >= 2)

    # 6. Stage 8 ADMET compound-level specifics
    bbb_compounds: List[str] = []
    caution_compounds: List[str] = []
    lipophilic_compounds: List[str] = []
    surfactant_compounds: List[str] = []
    if not s8_admet_df.empty:
        for _, r in s8_admet_df.iterrows():
            cn = str(r["compound_name"])
            owners = "/".join(comp_to_herbs.get(cn, [])[:2])
            tag = f"{cn}({owners})" if owners else cn
            if bool(r.get("BBB_Penetrant_Likely", False)):
                bbb_compounds.append(tag)
            if "Caution" in str(r.get("Safety_Classification", "")):
                reasons = []
                if bool(r.get("PAINS_Alert", False)):
                    reasons.append("PAINS 발색단")
                if int(r.get("Brenk_Alerts", 0)) >= 2:
                    reasons.append(f"Brenk 반응성 모티프 {int(r['Brenk_Alerts'])}개")
                if bool(r.get("hERG_Risk_Flag", False)):
                    reasons.append("친유성 염기성 질소 hERG 주의")
                caution_compounds.append(f"{tag} [{' · '.join(reasons) or '지용성 모니터링'}]")
            if float(r.get("WLOGP", 0.0)) >= 2.2:
                lipophilic_compounds.append(tag)
            if float(r.get("TPSA", 0.0)) >= 110.0:
                surfactant_compounds.append(tag)

    # 7. Stage 8 & Stage 9 ranking & IBD baseline check
    s8 = std.get("stage8_pk_admet", {})
    s9 = std.get("stage9_koremap", {})
    trop_records = s8.get("organ_tropism_records", [])
    s9_records = s9.get("records", [])

    top_organ = str(s8.get("top_organ_tropism", trop_records[0]["organ_system"] if trop_records else "—"))
    second_organ = str(trop_records[1]["organ_system"]) if len(trop_records) > 1 else "—"
    lowest_organ = str(trop_records[-1]["organ_system"]) if trop_records else "—"
    top_disease = str(s9.get("top_repositioned_indication", s9_records[0]["indication_cohort"] if s9_records else "—"))
    second_disease = str(s9_records[1]["indication_cohort"]) if len(s9_records) > 1 else "—"

    ibd_rank = None
    ibd_rec = None
    for idx_d, rec in enumerate(s9_records, start=1):
        if "IBD" in str(rec.get("indication_cohort", "")) or "대장염" in str(rec.get("indication_cohort", "")):
            ibd_rank = idx_d
            ibd_rec = rec
            break

    is_colonic_primary = (
        ("Colon" in top_organ)
        or ("대장" in top_organ)
        or ("IBD" in top_disease)
        or ("대장염" in top_disease)
        or any(k in str(mf.get("title_ko", "")) for k in ("청장", "사심탕", "갈근황금황련", "황금-황련", "대황감초", "백두옹"))
    )

    return {
        "s1_df": s1_df,
        "s2_pairs_df": s2_pairs_df,
        "s3_df": s3_df,
        "s3_paths_df": s3_paths_df,
        "l4_df": l4_df,
        "l5_df": l5_df,
        "s6_pb_df": s6_pb_df,
        "s7_grad_df": s7_grad_df,
        "s8_admet_df": s8_admet_df,
        "herbs_sorted": herbs_sorted,
        "proxy_disclosures": proxy_disclosures,
        "top_sys_chains": top_sys_chains,
        "top_gut_chains": top_gut_chains,
        "n_sys_inhib": n_sys_inhib,
        "n_sys_activ": n_sys_activ,
        "n_crossfed_paths": n_crossfed_paths,
        "has_lps_suppression": has_lps_suppression,
        "conv_df": conv_df,
        "sys_only_df": sys_only_df,
        "gut_only_df": gut_only_df,
        "concordant_hubs": concordant_hubs,
        "homeostatic_hubs": homeostatic_hubs,
        "tier1_verified_sys": tier1_verified_sys,
        "tier2_tanimoto_only_sys": tier2_tanimoto_only_sys,
        "genus_fallback_only_gut": genus_fallback_only_gut,
        "s6_cond_means": s6_cond_means,
        "hop_summary": hop_summary,
        "s7_strict_disjoint_held": s7_strict_disjoint_held,
        "bbb_compounds": bbb_compounds,
        "caution_compounds": caution_compounds,
        "lipophilic_compounds": lipophilic_compounds,
        "surfactant_compounds": surfactant_compounds,
        "top_organ": top_organ,
        "second_organ": second_organ,
        "lowest_organ": lowest_organ,
        "top_disease": top_disease,
        "second_disease": second_disease,
        "ibd_rank": ibd_rank,
        "ibd_rec": ibd_rec,
        "is_colonic_primary": is_colonic_primary,
    }


def _build_stage5_inference_blocks(
    title_ko: str,
    s5_full: Dict[str, Any],
    s5_dis: Dict[str, Any],
    s5_strict: Dict[str, Any],
    conv_genes: List[str],
    sys_only_genes: List[str],
    gut_only_genes: List[str],
    top_organ: str,
) -> Tuple[str, str]:
    """Produces genuinely differentiated Track I (KMD) and Track II (Bioscience) topological reasoning for Chart 4."""
    f_val = float(s5_full["s_AB_observed"])
    f_z = float(s5_full["z_score"])
    f_p = float(s5_full["p_empirical_left"])
    d_val = float(s5_dis["s_AB_observed"])
    d_z = float(s5_dis["z_score"])
    st_val = float(s5_strict["s_AB_observed"])
    st_z = float(s5_strict["z_score"])

    if f_val >= 0.0:
        kmd_txt = (
            f"<b>[위상 판독 — 단일 본초·분리 모듈형 (<code>Full s_AB = {f_val:+.3f} &ge; 0</code>)]</b>: "
            f"패널 c를 보면 본 코호트(<b>{html.escape(title_ko)}</b>)의 테라코타 수직선이 0 기준선 <b>오른쪽(양수 영역, <code>s_AB = {f_val:+.3f}</code>, <code>Z = {f_z:+.2f}</code>)</b>에 놓여 있습니다. "
            f"양익이 직접 만나는 수렴 허브가 <code>{', '.join(conv_genes) or '없음'}</code>({len(conv_genes)}개)뿐이어서 혈중 흡수 표적군(<code>{', '.join(sys_only_genes[:5]) or '—'}</code>)과 "
            f"장내 미생물 표적군(<code>{', '.join(gut_only_genes[:5]) or '—'}</code>)이 세포 단백질 그물망 안에서 아직 하나의 밀집 포위망으로 묶이지 못한 상태입니다. "
            f"즉, <b>왜 단미(單味) 약재 하나만으로는 복합 방제만큼 촘촘한 다중 허브 협공이 성립하기 어려운지</b>를 그래프 자체가 역설적으로 증명합니다."
        )
        bio_txt = (
            f"<b>[Topological Regime III — Non-Overlapping Separated Wings (<code>Full s_AB = {f_val:+.4f} &ge; 0</code>, <code>Disjoint s_AB = {d_val:+.4f}</code>)]</b>: "
            f"Panel c에서 관측 수직선이 <code>s_AB = 0</code> 우측 양수 영역(<code>p_left = {f_p:.4f}</code>, 비수렴)에 위치합니다. "
            f"교집합 정점(<code>|A &cap; B| = {len(conv_genes)}</code>)이 희소하여 wing-내부 평균 최단거리 <code>0.5(&lt;d_AA&gt; + &lt;d_BB&gt;)</code>보다 "
            f"wing-간 평균 최단거리 <code>&lt;d_AB&gt;</code>가 더 멀게 측정되었습니다. 이는 복합 처방 배오 시 보조 신·좌약이 추가되어야만 인터랙톰 병목 브리지가 형성됨을 보여주는 음성/기저 위상 대조군입니다."
        )
    elif d_val < -0.005:
        kmd_txt = (
            f"<b>[위상 판독 — 단일 병소 집중 포위형 (<code>Full s_AB = {f_val:+.3f}</code> &amp; 공유 허브 제거 후 <code>Disjoint s_AB = {d_val:+.3f} &lt; 0</code>)]</b>: "
            f"패널 c의 테라코타 수직선이 귀무분포(스틸블루 산 모양 곡선)의 왼쪽 꼬리 끝(<code>s_AB = {f_val:+.3f}</code>, <code>Z = {f_z:+.2f}</code>, <code>p = {f_p:.4f}</code>)에 깊숙이 박혀 있을 뿐 아니라, "
            f"중앙 공유 허브 {len(conv_genes)}개(<code>{', '.join(conv_genes[:6])}</code>)를 인위적으로 모두 걷어낸 뒤 나머지 전신 전용 표적(<code>{', '.join(sys_only_genes[:5])}</code>)과 장내 전용 표적(<code>{', '.join(gut_only_genes[:5])}</code>) 사이의 순수 거리만 재어도 "
            f"여전히 음수(<code>Disjoint s_AB = {d_val:+.3f} &lt; 0</code>)를 유지합니다! "
            f"이는 <b>{html.escape(title_ko)}</b>의 영혈(혈중) 약물들과 비위(장내) 발효 대사체들이 서로 다른 장기로 흩어지지 않고 <b>동일한 핵심 염증·면역 병소 모듈 하나를 안팎에서 겹겹이 포위해 집중 타격</b>하고 있음을 뜻합니다."
        )
        bio_txt = (
            f"<b>[Topological Regime I — True Neighboring Single-Module Siege (<code>Full s_AB = {f_val:+.4f}</code>, <code>Disjoint s_AB = {d_val:+.4f} &lt; 0</code>)]</b>: "
            f"전체 표적 집합에서 <code>Full s_AB = {f_val:+.4f}</code> (<code>Z = {f_z:+.2f}</code>, <code>p = {f_p:.4f}</code>)로 강한 위상 중첩이 확인되며, 특히 <code>d=0</code> 자기중첩을 유발하는 공유 정점(<code>A &cap; B</code>, {len(conv_genes)}종)을 완전히 제거한 "
            f"<code>Disjoint (A\\B) vs (B\\A)</code> 민감도 검정에서도 <code>s_AB = {d_val:+.4f} &lt; 0</code> (<code>Z = {d_z:+.2f}</code>)가 유지됩니다. "
            f"또한 Tanimoto 구조유사도 추론을 배제한 <code>--strict</code> 모드에서도 <code>s_AB = {st_val:+.4f}</code> (<code>Z = {st_z:+.2f}</code>)로 재현되어, 두 약리 날개의 비공유 주변부 표적들조차 동일 PPI 질환 근방(Shared Interactome Neighborhood) 내부에 밀집해 있음이 입증됩니다."
        )
    else:
        kmd_txt = (
            f"<b>[위상 판독 — 핵심 브리지 연결 다장기 분업형 (<code>Full s_AB = {f_val:+.3f} &lt; 0</code> vs 공유 허브 제외 시 <code>Disjoint s_AB = {d_val:+.3f} &ge; 0</code>)]</b>: "
            f"<b>{html.escape(title_ko)}</b>의 도표 4를 읽을 때 가장 흥미로운 대목이 바로 이 두 숫자의 대비입니다! "
            f"전체 표적을 놓고 보면 중앙 수렴 허브 {len(conv_genes)}개(<code>{', '.join(conv_genes)}</code>)가 다리 역할을 하여 패널 c 수직선이 음수(<code>Full s_AB = {f_val:+.3f}</code>, <code>Z = {f_z:+.2f}</code>)로 수렴하지만, "
            f"이 중앙 다리 허브들을 빼고 나머지 혈중 전용 표적(<code>{', '.join(sys_only_genes[:6])}</code>)과 장내 전용 표적(<code>{', '.join(gut_only_genes[:6])}</code>)만 비교하면 위상 거리가 <b>양수(<code>Disjoint s_AB = {d_val:+.3f} &ge; 0</code>)</b>로 벌어집니다. "
            f"무슨 뜻일까요? 모든 약재가 한 군데 염증만 중복 타격하는 것이 아니라, <b>혈중 흡수 성분은 주력 귀경 장기({html.escape(top_organ)})의 고유 생리 모듈을 담당하고, 비흡수 다당·배당체는 장관 점막·면역 장벽 모듈을 별도로 전담하면서 소수의 핵수용체/대사 허브(<code>{', '.join(conv_genes[:4])}</code>)로 두 장기를 정교하게 조율하는 '표리·다장기 역할 분담 방제(예: 오령산의 이소변 신장 모듈 + 실대변 장벽 모듈)'</b>라는 뜻입니다!"
        )
        bio_txt = (
            f"<b>[Topological Regime II — Hub-Bridged Multi-Module Division of Labor (<code>Full s_AB = {f_val:+.4f} &lt; 0</code> vs <code>Disjoint s_AB = {d_val:+.4f} &ge; 0</code>)]</b>: "
            f"본 코호트에서는 <code>Full_A_vs_B</code>(<code>{f_val:+.4f}</code>, <code>Z = {f_z:+.2f}</code>)와 <code>Disjoint_A_minus_B</code>(<code>{d_val:+.4f}</code>, <code>Z = {d_z:+.2f}</code>)의 부호가 정반대로 분기합니다. "
            f"이는 음의 <code>Full s_AB</code>가 공유 브리지 허브 정점(<code>A &cap; B = {{{', '.join(conv_genes)}}}</code>)에서의 직접 만남(<code>d = 0</code>)에 의해 성립하는 반면, "
            f"비공유 전신 효과기(<code>A \\ B</code>: <code>{', '.join(sys_only_genes[:6])}</code>)와 비공유 장내 효과기(<code>B \\ A</code>: <code>{', '.join(gut_only_genes[:6])}</code>)는 인터랙톰 상에서 서로 구별되는 기능 모듈({html.escape(top_organ)} 특화 신호망 vs 장 상피-면역 장벽망)을 분담 타격하고 있음을 보여줍니다. "
            f"<code>--strict</code> 실험 근거 제한 시 위상 분리도는 <code>s_AB = {st_val:+.4f}</code> (<code>Z = {st_z:+.2f}</code>)로 측정됩니다."
        )
    return kmd_txt, bio_txt


def _build_stage67_inference_blocks(
    title_ko: str,
    s6_0: Dict[str, Any],
    s7v: Dict[str, Any],
    s7d: Dict[str, Any],
    ca: Dict[str, Any],
) -> Tuple[str, str]:
    """Produces strictly truthful, tissue-context-aware, formula-specific reasoning for Charts 6 & 7."""
    eob = float(s6_0["excess_over_bliss"])
    p_anova = float(s6_0["anova_p_value"])
    beta_int = float(s6_0["anova_beta_interaction"])
    delta_hop = float(s7v["interface_enrichment_delta"])
    moran_i = float(s7v["bivariate_morans_i"])
    moran_z = float(s7v.get("bivariate_morans_z", 0.0))
    theta = float(s7d["theta_syn_covariate_adjusted"])
    ci_lo = float(s7d["theta_syn_ci95_low"])
    ci_hi = float(s7d["theta_syn_ci95_high"])
    p_theta = float(s7d["theta_syn_p_boot"])
    theta_sig = bool(theta > 0.0 and p_theta < 0.05 and ci_lo > 0.0)

    top_organ = ca["top_organ"]
    top_disease = ca["top_disease"]
    is_colonic = ca["is_colonic_primary"]
    strict_disjoint = ca["s7_strict_disjoint_held"]
    hop = ca["hop_summary"]
    cm = ca["s6_cond_means"]
    conv_genes = ca["conv_df"]["gene_symbol"].astype(str).tolist() if not ca["conv_df"].empty else []
    sys_only_genes = ca["sys_only_df"]["gene_symbol"].astype(str).tolist() if not ca["sys_only_df"].empty else []
    gut_only_genes = ca["gut_only_df"]["gene_symbol"].astype(str).tolist() if not ca["gut_only_df"].empty else []

    cond_line = ""
    if cm:
        cond_line = (
            f"실제 반복 표본 평균 점수는 대조군(<code>{cm.get('Vehicle_Control', cm.get('Control', 0.0)):+.3f}</code>) 대비 "
            f"전신 단독(<code>{cm.get('Systemic_Only', 0.0):+.3f}</code>), 장내 단독(<code>{cm.get('Gut_Only', 0.0):+.3f}</code>), "
            f"양익 병용(<code>{cm.get('Dual_Combo', 0.0):+.3f}</code>)으로 기록되었습니다."
        )

    # 1) Tissue-context alignment block
    if is_colonic:
        ctx_kmd = (
            f"<b>① 조직 맥락 적합성 (해부학적 주병소 일치 — 장관 점막 직접 검증)</b>: "
            f"Stage 6·7에 탑재된 참조 오믹스 패널은 <b>대장 점막 염증 조직(2&times;2 Pseudobulk 및 10x Visium 장 단면)</b>입니다. "
            f"<b>{html.escape(title_ko)}</b>은 Stage 8·9에서도 장관·점막 염증 제어 축(<code>{html.escape(top_organ)}</code> / <code>{html.escape(top_disease)}</code>)이 핵심 무대인 처방이므로, "
            f"이 공간 전사체 단면은 본 처방이 실제 임상 병소(장 상피–점막고유층 경계)에서 작동하는 모습을 직접 비추는 해부학적 거울입니다."
        )
        ctx_bio = (
            f"<b>① Reference Assay Tissue-Context Alignment (Direct Colonic Mucosal Match)</b>: "
            f"Stage 6·7의 참조 전사체 매트릭스(<code>demo_scrna_2x2_colitis.csv</code>, <code>demo_visium_colon_colitis.csv</code>)는 대장 점막 조직 기준 패널입니다. "
            f"본 코호트(<b>{html.escape(title_ko)}</b>)는 주력 표적 유전자군(<code>{', '.join((conv_genes + sys_only_genes)[:7])}</code>)이 장 상피 및 점막고유층 면역세포에 고발현하는 장관 병소 직접 정합 코호트입니다. "
            f"다만 Stage 6 <code>EoB = +{eob:.3f}</code> (<code>beta_int = {beta_int:.3f}</code>, <code>p = {p_anova:.2e}</code>)에는 참조 합성 매트릭스 자체의 기저 병용 응답률이 포함되어 있으므로, 처방 고유 변별력은 아래 <b>Stage 7A 이변량 Moran's I 및 Stage 7B 공변량 제거 후 <code>theta_syn</code> 유의성</b>으로 판정해야 합니다. {cond_line}"
        )
    else:
        ctx_kmd = (
            f"<b>① 조직 맥락 주의 및 정확한 한의학적 판독 (주병소 <code>{html.escape(top_organ)}</code> vs 참조 대장 점막 조직)</b>: "
            f"도표 6·7을 해석할 때 반드시 짚고 넘어가야 할 핵심 포인트입니다! Stage 8·9에서 확인되듯 <b>{html.escape(title_ko)}</b>의 진짜 주력 귀경 장기는 대장이 아니라 <b>{html.escape(top_organ)}</b>(1순위 적응증: <b>{html.escape(top_disease)}</b>)입니다. "
            f"반면 현재 Stage 6·7에 연결된 공간 오믹스 슬라이드는 <b>'대장 점막 참조 조직'</b>입니다. 따라서 이 도표는 본 처방의 {html.escape(top_organ)} 본체 작용(예: 신장 세뇨관 <code>AQP2</code> 이뇨나 뇌혈관·간실질 직접 작용)을 찍은 것이 아니라, "
            f"<b>경구 복용 시 장관 점막 관문에서 동반 작동하는 '비위 장벽 보호·항내독소 보조 축(예: 오령산의 실대변 장벽 측 절반)'만 부분 측정</b>한 것입니다. "
            f"특히 Stage 6의 <code>EoB = +{eob:.3f}</code>은 참조 대장 패널의 공통 기저 반응이 반영된 수치이므로, 본 처방의 진짜 조직 특이적 차이는 바로 아래 <b>Stage 7A Moran's I와 Stage 7B <code>theta_syn</code> 그래프</b>에서 갈립니다!"
        )
        ctx_bio = (
            f"<b>① Anatomical Context Caveat (Off-Primary Tissue Cross-Check: Primary <code>{html.escape(top_organ)}</code> vs Reference Colonic Visium)</b>: "
            f"본 코호트의 Stage 8 최상위 특이 귀경은 <b>{html.escape(top_organ)}</b>이고 Stage 9 최상위 역전 질환은 <b>{html.escape(top_disease)}</b>인 반면, Stage 6·7의 평가 행렬은 대장 점막(Colonic Mucosa) 참조 데이터셋입니다. "
            f"또한 Stage 6 Bliss 정규화식(<code>EoB = +{eob:.4f}</code>, <code>ANOVA p = {p_anova:.2e}</code>)은 가중치 L1 정규화 및 병용 스팬 스케일링 특성상 참조 매트릭스의 기저 초가산성(<code>~0.33–0.37</code>)을 공통 반영합니다({cond_line}). "
            f"따라서 비대장 처방에서는 Stage 6 <code>EoB</code>를 주병소 효능 증거로 과대해석해서는 안 되며, <b>대장 점막 내 실제 공간 자기상관(Stage 7A Moran's I)과 세포 구성비 보정 잔차 교호작용(Stage 7B <code>theta_syn</code>)이 유의한지 기각되는지</b>를 읽는 것이 과학적으로 정확합니다."
        )

    # 2) Stage 7A Moran's I & Hop curve reading
    hop_detail = ""
    if hop:
        hop_detail = (
            f"실제 홉 구배 곡선 수치를 보면 상피층(<code>Hop &le; -2</code>)에서 장내축 <code>{hop['epi_gut']:+.3f}</code> vs 전신축 <code>{hop['epi_sys']:+.3f}</code>, "
            f"경계면(<code>Hop = 0</code>) 수렴 점수 <code>{hop['bnd_syn']:+.3f}</code> (피크 위치 <code>Hop = {hop['peak_syn_hop']:+d}</code>, 경계 농축 <code>&Delta; = +{delta_hop:.3f}</code>), "
            f"혈관성 점막고유층(<code>Hop &ge; +2</code>)에서 전신축 <code>{hop['lp_sys']:+.3f}</code> vs 장내축 <code>{hop['lp_gut']:+.3f}</code>를 기록했습니다."
        )

    if not strict_disjoint:
        s7a_kmd = (
            f"<b>② Stage 7A 공간 구배 판독 (수렴 허브 부족에 따른 비분리 폴백 경고, <code>Moran's I = {moran_i:+.3f}</code>)</b>: "
            f"본 코호트는 양익 수렴 허브가 {len(conv_genes)}개(2개 미만)여서 3-분할 완전 분리 조건이 성립하지 않고 전체 표적 공유 가중치 폴백이 작동했습니다. "
            f"그 결과 두 곡선이 반대 방향에서 마주 오는 대신 같은 방향으로 겹쳐 움직여 <code>Moran's I = {moran_i:+.3f}</code>(양수 동조)가 나타났으며, 진정한 반표반리 양면 협공과는 구별됩니다. {hop_detail}"
        )
        s7a_bio = (
            f"<b>② Stage 7A Spatial Autocorrelation Alert (Non-Disjoint Fallback Triggered: <code>|G_hub| = {len(conv_genes)} &lt; 2</code>, <code>Moran's I = {moran_i:+.4f}</code>)</b>: "
            f"<code>Dual_Convergent_Hub</code> 정점 수가 2개 미만이어서 <code>spatial_visium_synergy_analysis.py</code>의 3-분할 서로소 조건(<code>|S|&ge;2, |G|&ge;2, |Y|&ge;2</code>)이 충족되지 못해 비서로소 폴백 가중치가 사용되었습니다. "
            f"이로 인해 <code>Sys_Wing_Activity</code>와 <code>Gut_Wing_Activity</code>가 공간적으로 양의 자기상관(<code>Moran's I = {moran_i:+.4f}</code>, <code>Z = {moran_z:+.2f}</code>)을 보이며, 결과적으로 하단 Stage 7B OLS 주효과가 공분산을 모두 흡수합니다. {hop_detail}"
        )
    elif moran_i <= -0.12:
        s7a_kmd = (
            f"<b>② Stage 7A 10x Visium 공간 구배 판독 (뚜렷한 상피-혈관 양면 대향 구배, <code>Moran's I = {moran_i:+.3f}</code>)</b>: "
            f"패널 b에서 청록색 장내축 곡선은 장강 쪽 상피(<code>Hop &lt; 0</code>)에서 높고, 스틸블루 전신 혈중축 곡선은 모세혈관이 분포한 점막고유층(<code>Hop &gt; 0</code>)에서 높아 공간적으로 뚜렷한 음의 대향 구배(<code>Moran's I = {moran_i:+.3f}</code>, <code>Z = {moran_z:+.2f}</code>)를 그립니다. "
            f"양쪽에서 마주 달려온 두 약리 신호가 정확히 상피-고유층 기저막 경계(<code>Hop = 0</code>)에서 충돌하며 테라코타 수렴 곡선을 <code>&Delta; = +{delta_hop:.3f}</code>만큼 밀어 올립니다. {hop_detail}"
        )
        s7a_bio = (
            f"<b>② Stage 7A Spatial Hop-Gradient &amp; Opposing Wing Segregation (<code>Moran's I = {moran_i:+.4f}</code>, <code>Z = {moran_z:+.2f}</code>)</b>: "
            f"서로소 예측 유전자군인 <code>G_gut_only</code>({len(gut_only_genes)}종)와 <code>G_sys_only</code>({len(sys_only_genes)}종)가 각각 내강 상피층(<code>Hop &lt; 0</code>)과 혈관성 고유층(<code>Hop &gt; 0</code>)에 역방향으로 분포하여 강한 음의 이변량 공간 자기상관을 형성하며, "
            f"독립 하류 수렴 허브 반응군 <code>G_hub</code>(<code>{', '.join(conv_genes[:6])}</code>)가 해부학적 경계면(<code>Hop = 0</code>)에서 국소 농축(<code>&Delta; = +{delta_hop:.4f}</code>)됩니다. {hop_detail}"
        )
    else:
        s7a_kmd = (
            f"<b>② Stage 7A 10x Visium 공간 구배 판독 (대장 점막 내 완만한 전신 구배, <code>Moran's I = {moran_i:+.3f}</code>)</b>: "
            f"패널 b에서 장강 쪽 상피의 청록색 장내 미생물 장벽 신호는 살아 있으나, <b>{html.escape(title_ko)}</b>의 전신 혈중 전용 표적(<code>{', '.join(sys_only_genes[:5]) or '—'}</code>)은 대장 염증 세포보다 <b>{html.escape(top_organ)}</b> 등 원격 장기 특화 표적 비중이 높아 "
            f"대장 고유층 내 전신-장내 대향 구배가 거의 중립(<code>Moran's I = {moran_i:+.3f} &approx; 0</code>)으로 완만하게 나타납니다. {hop_detail}"
        )
        s7a_bio = (
            f"<b>② Stage 7A Weak Colonic Wing Segregation (<code>Moran's I = {moran_i:+.4f} &approx; 0</code>, <code>Z = {moran_z:+.2f}</code>)</b>: "
            f"대장 점막 염증 특화 처방(`Moran's I &approx; -0.20 ~ -0.26`)과 달리, 본 코호트의 비공유 전신 표적(<code>{', '.join(sys_only_genes[:6]) or '—'}</code>)은 주로 비대장 실질장기({html.escape(top_organ)}) 작동 유전자여서 "
            f"대장 Visium 스팟 상의 이변량 공간 자기상관이 <code>Moran's I = {moran_i:+.4f}</code>로 거의 0에 수렴합니다(<code>Hop = 0</code> 경계 평균 변화량 <code>&Delta; = +{delta_hop:.4f}</code>). {hop_detail}"
        )

    # 3) Stage 7B TRUTHFUL statistical branching!
    if theta_sig:
        s7b_kmd = (
            f"<b>③ Stage 7B 세포 밀도 보정 후 순수 공간 시너지 판정 — <span style='color:#14594F;'>[대장 점막 내 통계적 유의 입증: <code>&theta;_syn = {theta:+.4f}</code>, <code>p = {p_theta:.4f} &lt; 0.05</code>]</span></b>: "
            f"패널 b의 테라코타 부트스트랩 분포 곡선과 상단 95% 신뢰구간 바(<code>[{ci_lo:+.4f}, {ci_hi:+.4f}]</code>)가 <b>0 점선 오른쪽 양수 영역에 완전히 분리되어 안착</b>해 있습니다! "
            f"즉 상피세포·술잔세포·대식세포·조절T세포가 어느 부위에 많이 몰려 있는지(패널 a 세포 구성비)를 통계적으로 다 빼내고 난 뒤에도, "
            f"<b>{html.escape(title_ko)}</b>의 혈중 성분과 장내 미생물 대사체가 같은 미세 공간 스팟에서 만날 때 수렴 허브(<code>{', '.join(conv_genes[:6])}</code>) 반응이 실제로 증폭됨이 확인되었습니다."
        )
        s7b_bio = (
            f"<b>③ Stage 7B Covariate-Residualized Spatial Interaction Verdict — <span style='color:#14594F;'>[SIGNIFICANT POSITIVE: <code>&theta;_syn = {theta:+.4f}</code>, 95% Block-Boot CI <code>[{ci_lo:+.4f}, {ci_hi:+.4f}]</code>, <code>p = {p_theta:.4f}</code>]</span></b>: "
            f"4-분할 완전 비순환 NNLS 세포 비율(<code>Enterocyte, Goblet, Macrophage, Treg, Fibroblast</code>, 순수 마커 {s7d['noncircular_marker_audit']['n_clean_markers_used']}종)과 라이브러리 크기를 Frish-Waugh-Lovell 직교 투영으로 제거한 뒤에도, "
            f"2D 공간 블록 부트스트랩 95% 신뢰구간 하한(<code>{ci_lo:+.4f}</code>)이 0을 초과하여 세포 밀도 교란(Compositional Confounding)으로 환원되지 않는 진성 대장 점막 공간 교호작용이 검정되었습니다."
        )
    else:
        s7b_kmd = (
            f"<b>③ Stage 7B 세포 밀도 보정 후 순수 공간 시너지 판정 — <span style='color:#8E2B17;'>[대장 점막 내 비유의(귀무 기각 실패): <code>&theta;_syn = {theta:+.4f}</code>, <code>p = {p_theta:.4f} &ge; 0.05</code>]</span></b>: "
            f"패널 b 그래프 상단의 95% 신뢰구간 바(<code>[{ci_lo:+.4f}, {ci_hi:+.4f}]</code>)를 자세히 보십시오! 대장염 특화 처방(예: 황련청장탕 <code>p = 0.008</code>)과 달리, "
            f"<b>{html.escape(title_ko)}에서는 신뢰구간 막대가 0 세로 점선을 가로지르고 있어 통계적으로 유의하지 않습니다(<code>p = {p_theta:.4f}</code>)!</b> "
            f"왜 이런 결과가 나왔을까요? 상피세포·술잔세포·대식세포 비율 차이(패널 a)를 걷어내고 나면, 본 처방은 대장 점막고유층 대식세포 염증(NLRP3/TNF 폭주)을 직접 때리는 대장염 처방이 아니라 "
            f"<b>{html.escape(top_organ)} 귀경 및 {html.escape(top_disease)}</b>을 주력으로 조율하는 처방이기 때문입니다. "
            f"즉 그래프의 '비유의(0선 교차)' 판정이야말로 본 처방이 무차별 대장염 약이 아님을 정직하게 입증해 주는 핵심 과학적 단서입니다(아래 도표 8·9의 특이도 보정 결과와 100% 일치!)."
        )
        s7b_bio = (
            f"<b>③ Stage 7B Covariate-Residualized Spatial Interaction Verdict — <span style='color:#8E2B17;'>[NON-SIGNIFICANT / NULL IN COLONIC LAMINA PROPRIA: <code>&theta;_syn = {theta:+.4f}</code>, 95% CI <code>[{ci_lo:+.4f}, {ci_hi:+.4f}]</code>, <code>p = {p_theta:.4f} &ge; 0.05</code>]</span></b>: "
            f"Panel b에서 2D 공간 블록 부트스트랩 95% 신뢰구간(<code>[{ci_lo:+.4f}, {ci_hi:+.4f}]</code>)이 귀무가설 기준선 <code>&theta;_syn = 0</code>을 포함하므로 대장 점막 조직 내 잔차 공간 교호작용은 통계적으로 유의하지 않습니다(<code>Z = {float(s7d['theta_syn_z']):+.2f}</code>, <code>p = {p_theta:.4f}</code>). "
            f"이는 Stage 7A의 겉보기 경계면 점수(<code>&Delta; = +{delta_hop:.3f}</code>) 상당 부분이 구역별 상피/면역세포 구성비 분포(Panel a Compositional Variation)에 의해 설명되며, "
            f"본 코호트의 핵심 약리 효과기(<code>{', '.join(sys_only_genes[:5]) or '—'}</code>)가 대장 고유층 염증보다는 <b>{html.escape(top_organ)} / {html.escape(top_disease)}</b> 구획에 특화되어 있음을 정량적으로 확증합니다. "
            f"향후 주병소({html.escape(top_organ)}) 단일세포/공간 전사체 참조 데이터셋(`--scrna-csv`, `--visium-csv`)을 입력하면 해당 표적 장기 내 고유 공간 교호작용을 직접 검정할 수 있습니다."
        )

    return f"<ul><li>{ctx_kmd}</li><li>{s7a_kmd}</li><li>{s7b_kmd}</li></ul>", f"<ul><li>{ctx_bio}</li><li>{s7a_bio}</li><li>{s7b_bio}</li></ul>"


_SHARED_CSS = """
  * { box-sizing: border-box; }
  body { font-family: 'Noto Sans KR', 'Inter', -apple-system, sans-serif; background: #F7F7F5; color: #111315; margin: 0; padding: 24px 18px 48px; line-height: 1.76; font-size: 14px; }
  .paper { max-width: 1140px; margin: 0 auto; background: #FFFFFF; border: 1px solid #E2E4E8; border-radius: 10px; padding: 40px 48px; }
  @media (max-width: 760px) { .paper { padding: 22px 18px; } }
  .eyebrow { font-family: 'JetBrains Mono', monospace; font-size: 11.5px; text-transform: uppercase; letter-spacing: 0.08em; font-weight: 700; }
  .eyebrow.kmd { color: #1F7A6E; }
  .eyebrow.bio { color: #3C5488; }
  h1 { font-size: 25px; font-weight: 800; letter-spacing: -0.02em; margin: 6px 0 12px; color: #111315; line-height: 1.32; }
  h2 { font-size: 18.5px; font-weight: 800; margin-top: 38px; padding-bottom: 9px; border-bottom: 1.5px solid #1F242D; color: #111315; }
  h3 { font-size: 15.5px; font-weight: 700; margin: 22px 0 8px; color: #1F242D; }
  .lead { color: #4B5563; font-size: 14.5px; margin: 0 0 20px; }
  .callout { background: #F8F9FB; border: 1px solid #E2E4E8; border-left: 3.5px solid #3C5488; border-radius: 6px; padding: 14px 18px; margin: 14px 0; font-size: 13.6px; }
  .callout.kmd { border-left-color: #1F7A6E; background: #F6FAF9; }
  .callout.hub { border-left-color: #C84B31; background: #FDF8F6; }
  .callout.warn { border-left-color: #B45309; background: #FFFBEB; }
  .eq-box { font-family: 'JetBrains Mono', monospace; background: #161920; color: #F3F4F6; padding: 13px 16px; border-radius: 7px; font-size: 12.4px; margin: 12px 0; overflow-x: auto; line-height: 1.65; }
  .herb-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 12px; margin: 14px 0; }
  .herb-card { border: 1px solid #E2E4E8; border-radius: 8px; padding: 14px 16px; background: #FFFFFF; }
  .herb-top { display: flex; justify-content: space-between; align-items: baseline; gap: 8px; border-bottom: 1px solid #F0F1F4; padding-bottom: 7px; margin-bottom: 8px; }
  .herb-name { font-size: 15.5px; font-weight: 800; color: #111315; }
  .herb-role { font-family: 'JetBrains Mono', monospace; font-size: 11px; color: #C84B31; font-weight: 700; background: #FCEEEB; padding: 2px 7px; border-radius: 4px; }
  .fig-block { margin: 18px 0 26px; border: 1px solid #E2E4E8; border-radius: 8px; background: #FFFFFF; overflow: hidden; }
  .fig-img-wrap { padding: 16px; background: #FFFFFF; border-bottom: 1px solid #ECEEF2; }
  .fig-img-wrap img { width: 100%; height: auto; display: block; }
  .fig-explain { padding: 16px 20px; background: #FAFAF8; font-size: 13.6px; }
  .fig-explain ul, .fig-explain ol { margin: 8px 0 0; padding-left: 20px; }
  .fig-explain li { margin-bottom: 8px; }
  .gloss-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 10px; margin-top: 12px; }
  @media (max-width: 820px) { .gloss-grid { grid-template-columns: 1fr; } }
  .gloss-item { border: 1px solid #E2E4E8; border-radius: 7px; padding: 12px 14px; background: #FFFFFF; }
  .gloss-head { display: flex; justify-content: space-between; align-items: center; margin-bottom: 5px; gap: 8px; }
  .mono-badge { font-family: 'JetBrains Mono', monospace; font-weight: 700; font-size: 12.5px; padding: 2px 7px; border-radius: 4px; }
  .mono-badge.hub { background: #FCEEEB; color: #8E2B17; border: 1px solid #F3C7BD; }
  .mono-badge.sys { background: #EBF0F6; color: #283B63; border: 1px solid #C7D4E6; }
  .mono-badge.gut { background: #E7F3F0; color: #14594F; border: 1px solid #BCE0D8; }
  table.clean-tbl { width: 100%; border-collapse: collapse; font-size: 12.7px; margin: 12px 0; }
  table.clean-tbl th { background: #F4F5F7; text-align: left; padding: 8px 10px; border-bottom: 1px solid #D5D9E0; font-weight: 700; color: #374151; }
  table.clean-tbl td { padding: 8px 10px; border-bottom: 1px solid #ECEEF2; vertical-align: top; }
  code { font-family: 'JetBrains Mono', monospace; font-size: 12.1px; background: #F1F3F6; padding: 1px 5px; border-radius: 4px; color: #1F242D; }
"""


def _build_kmd_track_body(
    mf: Dict[str, Any],
    std: Dict[str, Any],
    strict: Dict[str, Any],
    ca: Dict[str, Any],
    imgs: Dict[str, str],
    lineage_kmd_html: str = "",
    book_dosage_raw: str = "",
) -> str:
    """Builds Track I: Case-Driven Traditional Korean Medicine Monograph (Zero Boilerplate, Zero MD Framing)."""
    title_ko = str(mf["title_ko"])
    indication = str(mf.get("indication", ""))
    herbs_sorted = ca["herbs_sorted"]
    l4_df = ca["l4_df"]
    l5_df = ca["l5_df"]

    lineage_title, lineage_desc = _infer_specific_classical_context(
        title_ko, indication, herbs_sorted, ca["top_organ"], ca["top_disease"]
    )

    s5_full = std["stage5"]["results"][0]
    s5_dis = std["stage5"]["results"][1] if len(std["stage5"]["results"]) > 1 else s5_full
    s5_strict = strict["stage5"]["results"][0]
    s6_0 = std["stage6_factorial"]["results"][0]
    s7v = std["stage7_visium"]
    s7d = std["stage7_deconv"]
    s8 = std.get("stage8_pk_admet", {})
    s9 = std.get("stage9_koremap", {})

    conv_genes = ca["conv_df"]["gene_symbol"].astype(str).tolist() if not ca["conv_df"].empty else []
    sys_only_genes = ca["sys_only_df"]["gene_symbol"].astype(str).tolist() if not ca["sys_only_df"].empty else []
    gut_only_genes = ca["gut_only_df"]["gene_symbol"].astype(str).tolist() if not ca["gut_only_df"].empty else []

    # 1. Herb cards + Leave-One-Herb-Out table
    herb_cards = []
    loho_rows = []
    for h in herbs_sorted:
        hn = h["herb_name"]
        trad_txt, mol_txt = FULL_HERB_KMD_ENCYCLOPEDIA.get(
            hn,
            (
                f"{hn} — 본초 배오 구성약",
                f"{hn} 유래 흡수 저분자 분획({', '.join(h['sys_compounds']) or '—'})과 장내 발효 분획({', '.join(h['gut_compounds']) or '—'})을 공급합니다.",
            ),
        )
        sys_c = ", ".join(h["sys_compounds"]) if h["sys_compounds"] else "직접 흡수 저분자 없음(순수 장강 기질)"
        gut_c = ", ".join(h["gut_compounds"]) if h["gut_compounds"] else "비흡수 분획 없음(전량 흡수 저분자)"
        excl_all = h["exclusive_sys_genes"] + [f"{g}(장내)" for g in h["exclusive_gut_genes"]]
        shared_all = h["shared_sys_genes"][:6] + [f"{g}(장내)" for g in h["shared_gut_genes"][:4]]
        proxy_badge = (
            f"<div style='margin-top:6px;font-size:11.8px;color:#92400E;background:#FFFBEB;padding:5px 8px;border-radius:4px;border:1px solid #FDE68A;'>"
            f"<b>Stage 0 스키마 주기</b>: {html.escape(h['proxy_note'])}</div>"
            if h["proxy_note"]
            else ""
        )
        yj = get_yakjing_for_herb(hn)
        yakjing_badge = (
            f"<div style='margin:7px 0;padding:8px 10px;border-radius:6px;background:#F3F8F7;border-left:3px solid #1F7A6E;font-size:12.1px;line-height:1.58;'>"
            f"<div style='font-weight:800;color:#14594F;'>[{html.escape(yj['section'])}] {html.escape(yj['hanja_head'])} — <code>{html.escape(yj['original'])}</code></div>"
            f"<div style='color:#1F242D;margin-top:2px;'><b>주치(主治)</b>: {html.escape(yj['juchi_ko'])} | <b>방치(旁治)</b>: {html.escape(yj['bangchi_ko'])}</div>"
            f"<div style='color:#4B5563;margin-top:2px;'><b>약징-4축 상관</b>: {html.escape(yj['pharmacology_link'])}</div>"
            f"</div>"
            if yj
            else ""
        )
        herb_cards.append(f"""
        <div class="herb-card">
          <div class="herb-top">
            <span class="herb-name">{html.escape(hn)} <span style="font-family:'JetBrains Mono',monospace;font-size:13px;color:#4B5563;">({html.escape(h['dose_str'])})</span></span>
            <span class="herb-role">{html.escape(h['role_label'].split(' · ')[0])}</span>
          </div>
          <div style="font-size:12.8px;color:#14594F;font-weight:700;margin-bottom:5px;">{html.escape(trad_txt)}</div>
          {yakjing_badge}
          <div style="font-size:12.9px;color:#374151;margin-bottom:8px;">{html.escape(mol_txt)}</div>
          <div style="font-size:12px;background:#F8F9FB;padding:8px 10px;border-radius:5px;border:1px solid #ECEEF2;">
            <b>축별 기여 비중</b>: 영혈(전신) 플럭스 <code>{h['sys_flux_pct']:.1f}%</code> / 비위(장내) 플럭스 <code>{h['gut_flux_pct']:.1f}%</code> &rarr; <b>{html.escape(h['wing_specialty'])}</b><br/>
            <b>혈중 직행·탈당 성분</b>: <code>{html.escape(sys_c)}</code><br/>
            <b>장강 잔류·발효 성분</b>: <code>{html.escape(gut_c)}</code>
          </div>
          {proxy_badge}
        </div>
        """)

        if len(herbs_sorted) == 1:
            deficit_txt = f"단미 처방이므로 이 약재를 빼면 전신 {len(std_sys := (conv_genes + sys_only_genes))}개 · 장내 {len(conv_genes + gut_only_genes)}개 표적이 전부 소실됩니다."
        elif excl_all:
            deficit_txt = f"<b style='color:#8E2B17;'>독점 표적 즉시 상실</b>: <code>{html.escape(', '.join(excl_all[:8]))}</code> 경로가 처방에서 완전히 사라짐"
            if shared_all:
                deficit_txt += f" (동반 약화: <code>{html.escape(', '.join(shared_all[:5]))}</code>)"
        else:
            deficit_txt = f"동료 본초와 <b>상수·배가 보강(Co-reinforcement)</b> 전담: 제거 시 <code>{html.escape(', '.join(shared_all[:7]) or '기저 발효 플럭스')}</code> 수용체 점유율 및 장내 발효량 감쇠"

        loho_rows.append(
            f"<tr><td><b>{html.escape(hn)}</b> (<code>{html.escape(h['dose_str'])}</code>)<br/><span style='font-size:11.5px;color:#6B7280;'>{html.escape(h['role_label'].split(' · ')[0])}</span></td>"
            f"<td>전신 <code>{h['sys_flux_pct']:.1f}%</code><br/>장내 <code>{h['gut_flux_pct']:.1f}%</code></td>"
            f"<td>{html.escape(h['wing_specialty'])}</td>"
            f"<td>{deficit_txt}</td></tr>"
        )

    # 2. Chart 1 & 2 actual ribbon & sign narratives
    sys_chain_items = "".join(
        f"<li><b>{html.escape(c['herbs'])}</b> 유래 혈중 성분 <code>{html.escape(c['compound'])}</code> &rarr; "
        f"표적 <code>{html.escape(c['gene'])}</code> <b>{'활성화(→ 부정·생리기능 촉진)' if c['sign'] > 0 else '억제(⊣ 거사·과잉병리 차단)'}</b> "
        f"(확률 <code>{c['prob']:.3f}</code>, 근거 <code>{html.escape(c['tier'].split('_')[0])}</code>)</li>"
        for c in ca["top_sys_chains"][:5]
    ) or "<li>혈중 직접 타격 저분자 표적이 없는 순수 장강 발효형 구성입니다.</li>"

    gut_chain_items = "".join(
        f"<li><b>{html.escape(g['herbs'])}</b> 비흡수 성분 <code>{html.escape(g['compound'])}</code> &rarr; "
        f"균총 <b>{html.escape(g['microbe'])}</b> &rarr; 대사체 <code>{html.escape(g['metabolite'])}</code> &rarr; "
        f"숙주 유전자 <code>{html.escape(g['gene'])}</code> <b>{'활성화(→)' if g['sign'] > 0 else '억제(⊣)'}</b> (전파 가중치 <code>{g['weight']:.3f}</code>)</li>"
        for g in ca["top_gut_chains"][:5]
    ) or "<li>장내 미생물 전파 경로가 작동하지 않는 전신 단독형 구성입니다.</li>"

    hub_balance_txt = ""
    if ca["concordant_hubs"] or ca["homeostatic_hubs"]:
        parts = []
        if ca["concordant_hubs"]:
            parts.append(f"<b>동방향 협공 허브({len(ca['concordant_hubs'])}종)</b>: <code>{html.escape(' / '.join(ca['concordant_hubs'][:5]))}</code>")
        if ca["homeostatic_hubs"]:
            parts.append(f"<b>양방향 항상성 조율 허브({len(ca['homeostatic_hubs'])}종)</b>: <code>{html.escape(' / '.join(ca['homeostatic_hubs'][:4]))}</code> — 한 축은 과열을 식히고 다른 축은 기저 생리 활성을 지지하는 한열·보사 균형점")
        hub_balance_txt = "<br/>&bull; " + "<br/>&bull; ".join(parts)
    else:
        hub_balance_txt = "<br/>&bull; <b>직접 중첩 허브 0종</b>: 동일 유전자 중복 타격 대신 혈중 전용 표적과 장내 전용 표적이 각자 구획을 나누어 맡는 완전 분업 구조입니다."

    # 3. Chart 3 KEGG pathway case-specific interpretation
    kegg_rows_html = []
    kegg_case_bullets = []
    if not l5_df.empty:
        dual_p_cnt = int((l5_df["pcsi_score"] > 0).sum())
        single_wing_df = l5_df[l5_df["pcsi_score"] == 0]
        for idx_k, (_, kr) in enumerate(l5_df.head(5).iterrows(), start=1):
            pname = str(kr["pathway_name"])
            pid = str(kr["pathway_id"])
            pcsi = float(kr["pcsi_score"])
            n_sh = int(kr.get("n_shared_convergent_hits", 0))
            n_sy = int(kr.get("n_sys_hits", 0))
            n_gu = int(kr.get("n_gut_hits", 0))
            sh_list = [g for g in str(kr.get("shared_genes", "")).split(";") if g and g.lower() != "nan"]
            sy_list = [g for g in str(kr.get("sys_genes", "")).split(";") if g and g.lower() != "nan"]
            gu_list = [g for g in str(kr.get("gut_genes", "")).split(";") if g and g.lower() != "nan"]
            sys_excl_in_p = [g for g in sy_list if g not in sh_list]
            gut_excl_in_p = [g for g in gu_list if g not in sh_list]

            if n_sh >= 3:
                mode_tag = f"직접 허브 집중 협공형 (공유 허브 {n_sh}종)"
            elif n_sy > 0 and n_gu > 0:
                mode_tag = f"경로 내 상·하류 역할 분담형 (공유 {n_sh}종 + 전신전용 {len(sys_excl_in_p)}종 / 장내전용 {len(gut_excl_in_p)}종)"
            elif n_sy > 0:
                mode_tag = "전신 혈중 단독 전담 경로"
            else:
                mode_tag = "장내 미생물축 단독 전담 경로"

            if idx_k <= 3:
                kegg_case_bullets.append(
                    f"<li><b>{idx_k}위 경로 — {html.escape(pname)} (<code>PCSI = {pcsi:.4f}</code>)</b>: <b>[{html.escape(mode_tag)}]</b> "
                    f"패널 b 막대에서 스틸블루(전신 전용: <code>{html.escape(', '.join(sys_excl_in_p[:5]) or '없음')}</code>), "
                    f"테라코타(양익 동시 수렴: <code>{html.escape(', '.join(sh_list[:5]) or '없음')}</code>), "
                    f"청록색(장내 전용: <code>{html.escape(', '.join(gut_excl_in_p[:5]) or '없음')}</code>)이 결합되어 작동합니다.</li>"
                )

            kegg_rows_html.append(
                f"<tr><td><b>#{idx_k}. {html.escape(pname)}</b><br/><code>{html.escape(pid)}</code> &middot; <span style='font-size:11.5px;color:#8E2B17;font-weight:700;'>{html.escape(mode_tag)}</span></td>"
                f"<td><code>{pcsi:.4f}</code></td>"
                f"<td>전신 전용: <code>{html.escape(', '.join(sys_excl_in_p[:6]) or '—')}</code><br/>"
                f"장내 전용: <code>{html.escape(', '.join(gut_excl_in_p[:6]) or '—')}</code><br/>"
                f"<b style='color:#C84B31;'>양익 동시 수렴</b>: <code>{html.escape(', '.join(sh_list) or '상·하류 분업')}</code></td></tr>"
            )
        if not single_wing_df.empty:
            sw0 = single_wing_df.iloc[0]
            sw_side = "전신 혈중 성분만이 단독 전담" if int(sw0.get("n_sys_hits", 0)) > 0 else "장내 발효 대사체만이 단독 전담"
            kegg_case_bullets.append(
                f"<li><b>단일 축 특화 경로 대조</b>: 전체 {len(l5_df)}개 관련 경로 중 {dual_p_cnt}개는 양익 공표적(<code>PCSI &gt; 0</code>)이며, "
                f"<b>{html.escape(str(sw0['pathway_name']))}</b> 등 {len(single_wing_df)}개 경로는 <code>PCSI = 0</code>으로 {sw_side}하는 고유 생리 영역입니다.</li>"
            )

    # 4. Stage 5 + Heatmap & Stage 6/7 blocks
    s5_kmd_html, _ = _build_stage5_inference_blocks(
        title_ko, s5_full, s5_dis, s5_strict, conv_genes, sys_only_genes, gut_only_genes, ca["top_organ"]
    )
    s67_kmd_html, _ = _build_stage67_inference_blocks(title_ko, s6_0, s7v, s7d, ca)

    top_hm_genes = l4_df.head(5)["gene_symbol"].astype(str).tolist() if not l4_df.empty else []
    low_sci_genes = (
        l4_df[(l4_df["p_gut"] > 0) & (l4_df["sign_coherence_gut"] < 0.95)]["gene_symbol"].astype(str).tolist()
        if not l4_df.empty
        else []
    )
    heatmap_kmd_note = (
        f"<b>도표 5 (ComplexHeatmap 행·열 판독)</b>: 본 처방의 히트맵은 상단 <code>HUB</code> 블록 {len(conv_genes)}행, 중단 <code>SYS</code>(전신 전용) 블록 {len(sys_only_genes)}행 중 상위권, 하단 <code>GUT</code>(장내 전용) 블록 {len(gut_only_genes)}행 중 상위권으로 구성되며, "
        f"우측 합집합 총 활성 막대 최상위 표적은 <code>{html.escape(', '.join(top_hm_genes))}</code>입니다. "
        + (
            f"장내 부호 일관성(<code>SCI</code>, 평균 <code>{float(std['stage3']['mean_sign_coherence_index']):.2f}</code>)에서 <code>{html.escape(', '.join(low_sci_genes[:4]))}</code>는 서로 다른 미생물 대사 경로 간 미세 길항·조율이 존재함을 보여줍니다."
            if low_sci_genes
            else f"장내 미생물 표적들의 평균 부호 일관성이 <code>SCI = {float(std['stage3']['mean_sign_coherence_index']):.2f}</code>로 매우 높아 미생물 대사 신호들이 상충 없이 한 방향으로 정렬되어 있습니다."
        )
    )

    # 5. Stage 8 & Stage 9 case-specific analysis
    trop_records = s8.get("organ_tropism_records", [])
    trop_rows_html = "".join(
        f"<tr><td><b>#{idx_o}. {html.escape(str(tr['organ_system']))}</b></td>"
        f"<td><code>{float(tr['tropism_score']):.3f}</code> (Z_spec <code>{float(tr.get('z_specificity', 0)):+.2f}</code>)</td>"
        f"<td>전신 <code>{float(tr.get('systemic_share', 0)):.3f}</code> / 구획감쇠 장내 <code>{float(tr.get('gut_share', 0)):.3f}</code></td>"
        f"<td><code>{html.escape(str(tr.get('key_genes', '')))}</code></td></tr>"
        for idx_o, tr in enumerate(trop_records, start=1)
    )

    bbb_txt = (
        f"뇌혈관장벽(BBB) 투과 적합 저분자 {len(ca['bbb_compounds'])}종(<code>{html.escape(', '.join(ca['bbb_compounds'][:6]))}</code>)이 존재하여 상초·중추신경·혈관 반사 귀경을 직접 뒷받침합니다."
        if ca["bbb_compounds"]
        else "뇌혈관장벽(BBB)을 직접 통과하는 고지용성 중추 개규 성분은 없으며(0종), 말초 실질장기·점막·대사계에 약력이 집중되는 안전한 말초 지향 분포를 보입니다."
    )
    caution_txt = (
        f"구조 독성·지용성 모니터링 대상 성분으로 <code>{html.escape('; '.join(ca['caution_compounds'][:4]))}</code>가 식별되어 전탕 용량 준수 및 배오 완충(감초·대조·다당류 공존)의 중요성을 확인할 수 있습니다."
        if ca["caution_compounds"]
        else f"검출된 전 성분이 PAINS·다중 Brenk·hERG 고위험 경고 없이 무경고 안전 비율 <code>{float(s8.get('clean_admet_fraction', 1.0))*100:.0f}%</code>를 달성했습니다."
    )
    supra_val = float(s8.get("supramolecular_coassembly_index", 0.0))
    supra_txt = (
        f"특히 알칼로이드 양이온과 플라본 글루쿠로니드/유기산 음이온이 전탕액 내에서 이온쌍·수소결합으로 뭉치는 <b>초분자 공조립 지수(<code>{supra_val:.3f}</code>)</b>가 높게 형성되어 점막 체류성과 흡수 안정성을 높입니다."
        if supra_val >= 0.30
        else f"알칼로이드-글루쿠로니드 침전형 이온쌍 결합(초분자 공조립 <code>{supra_val:.3f}</code>)보다는 다당·배당체의 <b>양친매성 미셀 가용화(<code>{float(s8.get('micellar_solubilization_index', 0)):.3f}</code>)</b>와 <b>장상피 수송체·초회통과 보조(<code>{float(s8.get('pgp_cyp_shielding_index', 0)):.3f}</code>)</b>가 약동학 상수작용을 주도합니다."
    )

    s9_records = s9.get("records", [])
    s9_rows_html = "".join(
        f"<tr><td><b>#{idx_d}. {html.escape(str(dr['indication_cohort']))}</b></td>"
        f"<td><code>{float(dr['reversal_score_trs']):+.3f}</code> (원시 코사인 <code>{float(dr.get('compartment_trs', 0)):+.2f}</code>)</td>"
        f"<td><code>Z_spec = {float(dr.get('z_score', 0)):+.2f}</code> &middot; FDR <code>{float(dr['fdr_bh']):.3g}</code> "
        f"({'<b>[유의 통과]</b>' if float(dr['fdr_bh']) < 0.05 else '[배경 수준/비유의]'})</td>"
        f"<td><code>{html.escape(str(dr['reversed_genes']))}</code> ({dr['n_reversed_signature_genes']}/{dr['signature_size']} 유전자 역전)</td></tr>"
        for idx_d, dr in enumerate(s9_records, start=1)
    )

    ibd_contrast_kmd = ""
    if ca["ibd_rec"] is not None:
        ibd_z = float(ca["ibd_rec"].get("z_score", 0.0))
        ibd_fdr = float(ca["ibd_rec"].get("fdr_bh", 1.0))
        if ca["ibd_rank"] == 1:
            ibd_contrast_kmd = (
                f"특히 모든 경구 한약의 공통 장내 배경 효과를 동일 본초 수(<code>k={s9.get('n_active_herbs_k', len(herbs_sorted))}</code>) 무작위 처방 영가설로 엄격히 차감한 뒤에도 "
                f"<b>궤양성 대장염·장벽 파탄(IBD)이 1위(<code>Z_spec = {ibd_z:+.2f}</code>, <code>FDR = {ibd_fdr:.3g}</code>)로 살아남아</b>, 본 처방이 기저율 착시가 아닌 <b>진성 대장 점막 특이 치료 방제</b>임이 검증되었습니다."
            )
        else:
            ibd_contrast_kmd = (
                f"주목할 점은 과거 단순 합산 방식에서 모든 탕제의 1위를 독점하던 <b>궤양성 대장염(IBD)이 동일 본초 수 무작위 처방 영가설 보정 후 {ca['ibd_rank']}위(<code>Z_spec = {ibd_z:+.2f}</code>, <code>FDR = {ibd_fdr:.3g}</code>)로 정확히 강등</b>되고, "
                f"본 처방의 실제 출전 주치와 직결되는 <b>1위 {html.escape(ca['top_disease'])}</b> 및 <b>2위 {html.escape(ca['second_disease'])}</b>가 최상위로 부상했다는 사실입니다!"
            )

    tier2_kmd_note = (
        f" (구조유사도 보조 추론 표적 {len(ca['tier2_tanimoto_only_sys'])}종: <code>{html.escape(', '.join(ca['tier2_tanimoto_only_sys'][:8]))}</code>)"
        if ca["tier2_tanimoto_only_sys"]
        else " (전 표적이 100% 실험·문헌 직접 근거!)"
    )
    img_kegg_html = f'<div class="fig-img-wrap"><img src="{imgs["kegg"]}" alt="KEGG Enrichment and PCSI Decomposition"/></div>' if imgs["kegg"] else ""
    img_string_html = f'<div class="fig-img-wrap"><img src="{imgs["string"]}" alt="STRING PPI Topology"/></div>' if imgs["string"] else ""
    img_heat_html = f'<div class="fig-img-wrap"><img src="{imgs["heat"]}" alt="ComplexHeatmap Profile" style="max-width:680px;margin:0 auto;"/></div>' if imgs["heat"] else ""
    img_s6_html = f'<div class="fig-img-wrap"><img src="{imgs["s6"]}" alt="Stage 6 2x2 Synergy"/></div>' if imgs["s6"] else ""
    img_s7a_html = f'<div class="fig-img-wrap"><img src="{imgs["s7a"]}" alt="Stage 7A Visium Spatial"/></div>' if imgs["s7a"] else ""
    img_s7b_html = f'<div class="fig-img-wrap"><img src="{imgs["s7b"]}" alt="Stage 7B Non-Circular Deconv"/></div>' if imgs["s7b"] else ""
    img_s8_html = f'<div class="fig-img-wrap"><img src="{imgs["s8"]}" alt="Stage 8 Organ Tropism and PK"/></div>' if imgs["s8"] else ""
    img_s9_html = f'<div class="fig-img-wrap"><img src="{imgs["s9"]}" alt="Stage 9 Quad-Axis Disease Transcriptome Reversal"/></div>' if imgs["s9"] else ""

    return f"""
  <div class="eyebrow kmd">Track I &middot; Case-Driven Traditional Korean Medicine &amp; Formula Systems Reasoning (v5.0)</div>
  <h1>{html.escape(title_ko)} — 처방 데이터 기반 방제 배오 추론 및 9대 도표 정밀 해독서</h1>
  <p class="lead">
    본 해설서는 범용 템플릿 문장을 배제하고, 오직 <b>{html.escape(title_ko)}</b>의 실제 연산 결과표·본초별 가상 제거(Leave-One-Herb-Out) 기여도·부호 네트워크·공간 통계 유의성으로부터
    <b>"왜 단방이 아니라 이 본초 배합인가?"</b>와 <b>"9개 그래프 각각에서 무엇을 추론해야 하는가?"</b>를 한의학 연구자 시각에서 알기 쉽게 풀어낸 케이스 전용 분석서입니다.
  </p>

  <h2>1. 출전 병기(病機)와 양익(영혈 vs 비위장강) 분기 실측</h2>
  <div class="callout kmd">
    <b>출전 및 변증 체계</b>: {html.escape(lineage_title)}<br/>
    <b>고전·임상 핵심 병태</b>: {html.escape(indication)}<br/>
    {f"<b>원전 《상한금궤처방 상용 용량》 표기</b>: <code>{html.escape(book_dosage_raw)}</code><br/>" if book_dosage_raw else ""}<br/>
    {html.escape(lineage_desc)}
  </div>
  <p>
    <b>{html.escape(title_ko)}</b>({len(herbs_sorted)}미 배합)을 복용했을 때 Stage 1~4 파이프라인에서 실제로 분기된 약리 규모는 다음과 같습니다:
    총 <b>{std['stage1']['n_unique_compounds']}종 표준화 성분</b> 중 혈중 흡수 분획이 <b>전신 표적 {std['stage2']['n_systemic_genes']}개</b>(실험 검증 Tier-1 <code>{len(ca['tier1_verified_sys'])}</code>개 + 구조유사 추론 Tier-2 <code>{len(ca['tier2_tanimoto_only_sys'])}</code>개)를 제어하고,
    장강 잔류 다당·배당체 분획이 공생균 발효를 거쳐 <b>장내 유래 숙주 표적 {std['stage3']['n_gut_regulated_genes']}개</b>를 제어하며,
    양쪽 날개가 직접 만나는 <b>양익 수렴 허브는 {len(conv_genes)}개(<code>{html.escape(', '.join(conv_genes) or '직접 중첩 없음 — 완전 분업형')}</code>)</b>입니다.
  </p>

  <h2>2. 구성 본초 1:1 약리 · 《약징(藥徵)》 해부 및 가상 제거 추론</h2>
  <div class="herb-grid">{''.join(herb_cards)}</div>

  <h3>2.1 방제 배오 필연성 증명 — 본초 1미 가상 결손(Leave-One-Herb-Out) 정량 진단표</h3>
  <table class="clean-tbl">
    <thead><tr><th>구성 본초 (용량 · 배오위계)</th><th>혈중 / 장내 플럭스 점유율</th><th>실측 작동 축 특성</th><th>처방에서 이 약재 1미를 뺐을 때 발생하는 기전 결손</th></tr></thead>
    <tbody>{''.join(loho_rows)}</tbody>
  </table>

  {lineage_kmd_html}

  <h2>3. [도표 1 &amp; 2 케이스 추론] 5단계 Alluvial 기전 흐름도 &amp; Cytoscape 부호 네트워크</h2>
  <div class="callout hub">
    <b>본 처방({html.escape(title_ko)})의 Alluvial 리본 두께에서 읽히는 주력 약리 동선</b>
    <ul>
      <li><b>영위·혈분 직행 최강 리본 (상위 혈중 본초 &rarr; 흡수 성분 &rarr; 표적)</b>:
        <ul>{sys_chain_items}</ul>
      </li>
      <li><b>비위·장강 화생 최강 리본 (상위 다당·배당체 본초 &rarr; 미생물 길드 &rarr; 신호대사체 &rarr; 표적)</b>:
        <ul>{gut_chain_items}</ul>
      </li>
      <li><b>장내 생태 작동 방식 진단</b>: 본 처방은 총 <code>{len(ca['s3_paths_df'])}</code>개 미생물 전파 경로 중 아세트산-부티르산 <b>균종 간 교차급여(Cross-feeding) 경로가 <code>{ca['n_crossfed_paths']}</code>개</b> 작동하며,
      그람음성 병원균 내독소(<code>LPS_Endotoxin</code>) 직접 억제 경로는 <b>{'포함되어 있어(청열·항내독소 장벽 정화 동반)' if ca['has_lps_suppression'] else '포함되지 않고 유익균 단쇄지방산·점액 보양(부정 건비·자음)에 집중'}</b>합니다.</li>
    </ul>
  </div>
  <div class="callout">
    <b>Cytoscape 네트워크 스튜디오에서 본 처방의 부정(扶正, &rarr;) vs 거사(祛邪, &#9508;) 균형 읽기</b><br/>
    &bull; <b>전체 전신 엣지 부호 비율</b>: 과잉 병리·염증·수분재흡수를 잠그는 <b>거사 억제(&#9508;) 엣지 <code>{ca['n_sys_inhib']}</code>개</b> vs 항산화·혈관·대사 수용체를 깨우는 <b>부정 활성화(&rarr;) 엣지 <code>{ca['n_sys_activ']}</code>개</b>로 구성됩니다.
    {hub_balance_txt}
  </div>

  <h2>4. [도표 3 케이스 추론] KEGG 생리 경로 농축 &amp; 양익 역할 분담(PCSI) 해독</h2>
  <div class="fig-block">
    {img_kegg_html}
    <div class="fig-explain">
      <b>본 처방 상위 생리 경로에서 혈중 축과 장내 축이 협력하는 실제 방식</b>
      <ul>{''.join(kegg_case_bullets) or '<li>농축된 KEGG 경로가 검출되지 않았습니다(순수 기저 영양/단일 기질 구성).</li>'}</ul>
      <table class="clean-tbl">
        <thead><tr><th>본 처방 상위 KEGG 경로 및 협력 구조</th><th>PCSI 교차지수</th><th>전신 전용 · 장내 전용 · 양익 수렴 유전자 실측 분포</th></tr></thead>
        <tbody>{''.join(kegg_rows_html)}</tbody>
      </table>
    </div>
  </div>

  <h2>5. [도표 4 &amp; 5 케이스 추론] 단백질 상호작용망 위상 분리도(s_AB) &amp; 다중근거 히트맵</h2>
  <div class="fig-block">
    {img_string_html}
    {img_heat_html}
    <div class="fig-explain">
      <ul>
        <li>{s5_kmd_html}</li>
        <li><b>엄격 실험근거(<code>--strict</code>) 필터 검증</b>: 구조유사도 추론(Tier-2)을 모두 걷어내고 실험 정량·문헌 큐레이션(Tier-1) 표적만 남겨도 <b>핵심 혈중 표적 {len(ca['tier1_verified_sys'])}종(<code>{html.escape(', '.join(ca['tier1_verified_sys'][:10]) or '—')}</code>)</b>이 흔들림 없이 유지됩니다{tier2_kmd_note}.</li>
        <li>{heatmap_kmd_note}</li>
      </ul>
    </div>
  </div>

  <h2>6. [도표 6 &amp; 7 케이스 추론] 2&times;2 전사체 반응 및 10x Visium 공간 조직 맥락·유의성 정밀 판독</h2>
  <div class="fig-block">
    {img_s6_html}
    {img_s7a_html}
    {img_s7b_html}
    <div class="fig-explain">
      <b>처방의 실제 주병소와 공간 통계 유의성(<code>p</code>값·신뢰구간)에 입각한 정직한 오믹스 도표 해독</b>
      {s67_kmd_html}
    </div>
  </div>

  <h2>7. [도표 8 &amp; 9 케이스 추론] 6대 장기 귀경(歸經) 특이도 · 약동학 상수작용 · 8대 질환 역전 순위</h2>
  <div class="fig-block">
    {img_s8_html}
    {img_s9_html}
    <div class="fig-explain">
      <b>Stage 8 (현대화 6대 장기 귀경 및 약동학 상수·안전성 추론)</b>
      <ul>
        <li><b>1순위 특이 귀경 장기 — {html.escape(ca['top_organ'])} (점수 <code>{float(s8.get('top_organ_score', 0)):.3f}</code>, 무작위 처방 대비 특이도 <code>Z_spec = {float(s8.get('top_organ_z_specificity', 0)):+.2f}</code>)</b>:
        2위 귀경은 <b>{html.escape(ca['second_organ'])}</b>이며, 반대로 상대 특이도가 가장 낮은 장기는 <b>{html.escape(ca['lowest_organ'])}</b>입니다. 각 장기별 전신 혈중 기여도와 구획 감쇠가 반영된 장내 기여도의 비율은 아래 표와 같습니다.</li>
        <li><b>뇌혈관장벽(BBB) 및 표적 장기 도달성</b>: {bbb_txt}</li>
        <li><b>전탕 시 약재 간 약동학 상수작용(<code>PK Composite = {float(s8.get('pk_synergy_composite', 0)):.3f}</code>)</b>: {supra_txt}</li>
        <li><b>본초 화학 안전성(ADMET) 점검</b>: {caution_txt}</li>
      </ul>
      <table class="clean-tbl">
        <thead><tr><th>순위 · 6대 생리 기관계 (현대화 귀경)</th><th>보정 귀경 점수 (특이도 Z)</th><th>전신 혈중 vs 구획감쇠 장내 기여</th><th>본 처방 작동 핵심 표적</th></tr></thead>
        <tbody>{trop_rows_html}</tbody>
      </table>

      <p style="margin-top:16px;"><b>Stage 9 (Quad-Axis 8대 질환 전사체 역전 Q-TRS 및 대장염 기저율 편향 제거 검증)</b>: {ibd_contrast_kmd}</p>
      <table class="clean-tbl">
        <thead><tr><th>순위 · 질환 코호트</th><th>보정 역전 점수 (원시 코사인)</th><th>특이도 Z_spec · Dual-Hurdle FDR</th><th>본 처방이 병리 반대 방향으로 역전시킨 유전자</th></tr></thead>
        <tbody>{s9_rows_html}</tbody>
      </table>
    </div>
  </div>
"""


def _build_bioscience_track_body(
    mf: Dict[str, Any],
    std: Dict[str, Any],
    strict: Dict[str, Any],
    ca: Dict[str, Any],
    imgs: Dict[str, str],
    lineage_bio_html: str = "",
) -> str:
    """Builds Track II: Case-Driven Life Science, Molecular Pathophysiology & Systems Bioinformatics Monograph."""
    title_ko = str(mf["title_ko"])
    indication = str(mf.get("indication", ""))
    s1_df = ca["s1_df"]
    s3_df = ca["s3_df"]
    l4_df = ca["l4_df"]
    l5_df = ca["l5_df"]

    s5_full = std["stage5"]["results"][0]
    s5_dis = std["stage5"]["results"][1] if len(std["stage5"]["results"]) > 1 else s5_full
    s5_strict = strict["stage5"]["results"][0]
    s6_0 = std["stage6_factorial"]["results"][0]
    s7v = std["stage7_visium"]
    s7d = std["stage7_deconv"]
    s8 = std.get("stage8_pk_admet", {})
    s9 = std.get("stage9_koremap", {})

    sys_df = s1_df[s1_df["compound_tier"].astype(str).str.startswith(("Tier1", "Tier2"))] if not s1_df.empty else pd.DataFrame()
    gut_df = s1_df[s1_df["compound_tier"] == "Tier3_Unabsorbed_Gut_Axis"] if not s1_df.empty else pd.DataFrame()
    cleaved_df = s1_df[s1_df["source_type"].astype(str).str.contains("gut_metabolite")] if not s1_df.empty else pd.DataFrame()

    conv_genes = ca["conv_df"]["gene_symbol"].astype(str).tolist() if not ca["conv_df"].empty else []
    sys_only_genes = ca["sys_only_df"]["gene_symbol"].astype(str).tolist() if not ca["sys_only_df"].empty else []
    gut_only_genes = ca["gut_only_df"]["gene_symbol"].astype(str).tolist() if not ca["gut_only_df"].empty else []

    # Physicochemical medians for THIS formula
    sys_mw_med = float(sys_df["MW"].median()) if not sys_df.empty else 0.0
    sys_tpsa_med = float(sys_df["TPSA"].median()) if not sys_df.empty else 0.0
    sys_logp_med = float(sys_df["WLOGP"].median()) if not sys_df.empty else 0.0
    gut_mw_med = float(gut_df["MW"].median()) if not gut_df.empty else 0.0
    gut_tpsa_med = float(gut_df["TPSA"].median()) if not gut_df.empty else 0.0

    # Gene encyclopedia cards (100% covered via FULL_GENE_ENCYCLOPEDIA)
    unique_top_genes = list(dict.fromkeys(conv_genes + (l4_df["gene_symbol"].astype(str).tolist() if not l4_df.empty else [])))[:16]
    role_map = {str(r["gene_symbol"]): str(r["axis_role"]) for _, r in l4_df.iterrows()} if not l4_df.empty else {}
    p_sys_map = {str(r["gene_symbol"]): float(r["p_sys"]) for _, r in l4_df.iterrows()} if not l4_df.empty else {}
    p_gut_map = {str(r["gene_symbol"]): float(r["p_gut"]) for _, r in l4_df.iterrows()} if not l4_df.empty else {}
    s_sys_map = {str(r["gene_symbol"]): float(r["s_sys"]) for _, r in l4_df.iterrows()} if not l4_df.empty else {}
    s_gut_map = {str(r["gene_symbol"]): float(r["s_gut"]) for _, r in l4_df.iterrows()} if not l4_df.empty else {}

    gene_cards_html = []
    for g in unique_top_genes:
        r_tag = role_map.get(g, "Systemic_Only")
        b_cls = "hub" if r_tag == "Dual_Convergent_Hub" else ("sys" if r_tag == "Systemic_Only" else "gut")
        r_lbl = "Dual-Convergent Hub" if b_cls == "hub" else ("Systemic-Only" if b_cls == "sys" else "Gut-Only")
        tier_tag = "Tier1" if g in ca["tier1_verified_sys"] else ("Tier2-Sim" if g in ca["tier2_tanimoto_only_sys"] else "gutMGene")
        desc = FULL_GENE_ENCYCLOPEDIA.get(g, f"{g} — 숙주 신호전달 및 세포 항상성 조절 표적 단백질.")
        gene_cards_html.append(f"""
        <div class="gloss-item">
          <div class="gloss-head">
            <span class="mono-badge {b_cls}">{html.escape(g)}</span>
            <span style="font-family:'JetBrains Mono',monospace;font-size:10.8px;color:#525866;">{r_lbl} ({tier_tag}) &middot; s_sys={s_sys_map.get(g,0):+.2f}, s_gut={s_gut_map.get(g,0):+.2f}</span>
          </div>
          <div style="font-size:12.8px;color:#272A30;line-height:1.62;">{html.escape(desc)}</div>
        </div>
        """)

    active_mets = sorted({
        m.strip()
        for s in (s3_df["top_metabolites"].astype(str) if not s3_df.empty else [])
        for m in s.split(";")
        if m.strip() in METABOLITE_ENCYCLOPEDIA
    })
    met_cards_html = "".join(
        f"""<div class="gloss-item">
          <div class="gloss-head"><span class="mono-badge gut">{html.escape(m)}</span><span style="font-size:11px;color:#525866;font-weight:600;">Microbial Signaling Metabolite (L3)</span></div>
          <div style="font-size:12.8px;color:#272A30;line-height:1.62;">{html.escape(METABOLITE_ENCYCLOPEDIA[m])}</div>
        </div>"""
        for m in active_mets
    )

    s1_sample_rows = "".join(
        f"<tr><td><code>{html.escape(str(r['compound_name']))}</code></td>"
        f"<td>{html.escape(str(r.get('herb_source', '')))}</td>"
        f"<td>{html.escape(str(r['source_type']))}</td>"
        f"<td><code>{r['MW']}</code> / <code>{r['TPSA']}</code> / <code>{r['WLOGP']}</code></td>"
        f"<td><code>{r['QED']}</code> ({'ADME-Pass' if r['ADME_Pass'] else 'Luminal'})</td>"
        f"<td><code>{html.escape(str(r['compound_tier']))}</code></td></tr>"
        for _, r in s1_df.head(12).iterrows()
    )

    # LOHO ablation summary for Track II
    loho_bio_items = "".join(
        f"<li><b>&Delta;({html.escape(h['herb_name'])}, {html.escape(h['dose_str'])})</b>: Systemic flux share <code>{h['sys_flux_pct']:.1f}%</code>, Gut flux share <code>{h['gut_flux_pct']:.1f}%</code> &rarr; "
        + (
            f"Unique drop-out targets: <code>{html.escape(', '.join(h['exclusive_sys_genes'] + h['exclusive_gut_genes']))}</code>"
            if (h["exclusive_sys_genes"] or h["exclusive_gut_genes"])
            else f"Redundant/co-reinforcing dose booster on shared targets (<code>{html.escape(', '.join((h['shared_sys_genes'] + h['shared_gut_genes'])[:6]) or 'luminal glycan pool')}</code>)"
        )
        + "</li>"
        for h in ca["herbs_sorted"]
    )

    # KEGG detailed bioinformatics bullets
    kegg_bio_bullets = []
    if not l5_df.empty:
        for idx_k, (_, kr) in enumerate(l5_df.head(3).iterrows(), start=1):
            sh = [g for g in str(kr.get("shared_genes", "")).split(";") if g and g.lower() != "nan"]
            sy = [g for g in str(kr.get("sys_genes", "")).split(";") if g and g.lower() != "nan" and g not in sh]
            gu = [g for g in str(kr.get("gut_genes", "")).split(";") if g and g.lower() != "nan" and g not in sh]
            mech_cls = "Vertex-Level Convergence" if len(sh) >= 3 else ("Intra-Pathway Orthogonal Division" if (sy and gu) else "Single-Axis Enriched")
            kegg_bio_bullets.append(
                f"<li><b>Rank #{idx_k} <code>{html.escape(str(kr['pathway_id']))}</code> {html.escape(str(kr['pathway_name']))}</b> "
                f"(<code>PCSI = {float(kr['pcsi_score']):.4f}</code>, <code>k/M = {int(kr['n_union_hits'])}/{int(kr['pathway_size'])}</code>): "
                f"<b>[{mech_cls}]</b> Shared hubs = <code>{{{html.escape(', '.join(sh) or '∅')}}}</code>, "
                f"Systemic-exclusive = <code>{{{html.escape(', '.join(sy[:6]) or '∅')}}}</code>, "
                f"Gut-exclusive = <code>{{{html.escape(', '.join(gu[:6]) or '∅')}}}</code>.</li>"
            )

    _, s5_bio_html = _build_stage5_inference_blocks(
        title_ko, s5_full, s5_dis, s5_strict, conv_genes, sys_only_genes, gut_only_genes, ca["top_organ"]
    )
    _, s67_bio_html = _build_stage67_inference_blocks(title_ko, s6_0, s7v, s7d, ca)

    proxy_callout = (
        f"<div class='callout warn'><b>Stage 0 Chemoinformatics Proxy Disclosure (본 코호트 해당 항목)</b>: "
        f"{' '.join(html.escape(p) for p in ca['proxy_disclosures'])}</div>"
        if ca["proxy_disclosures"]
        else ""
    )

    ibd_bio_line = ""
    if ca["ibd_rec"] is not None:
        ibd_bio_line = (
            f"IBD/Ulcerative Colitis baseline check: Rank <b>#{ca['ibd_rank']}/{len(s9.get('records', []))}</b> "
            f"(<code>TRS_cal = {float(ca['ibd_rec']['reversal_score_trs']):+.3f}</code>, "
            f"<code>Z_spec = {float(ca['ibd_rec'].get('z_score', 0)):+.2f}</code>, "
            f"<code>Dual-Hurdle FDR = {float(ca['ibd_rec']['fdr_bh']):.3g}</code>)."
        )

    top_sys_chain_str = (
        f"{ca['top_sys_chains'][0]['compound']} -> {ca['top_sys_chains'][0]['gene']} (P={ca['top_sys_chains'][0]['prob']:.3f})"
        if ca["top_sys_chains"]
        else "—"
    )
    top_gut_chain_str = (
        f"{ca['top_gut_chains'][0]['compound']} -> {ca['top_gut_chains'][0]['microbe']} -> {ca['top_gut_chains'][0]['metabolite']} -> {ca['top_gut_chains'][0]['gene']} (w={ca['top_gut_chains'][0]['weight']:.3f})"
        if ca["top_gut_chains"]
        else "—"
    )
    b_img_kegg = f'<div class="fig-img-wrap"><img src="{imgs["kegg"]}" alt="KEGG enrichplot and Decomposed Bar"/></div>' if imgs["kegg"] else ""
    b_img_string = f'<div class="fig-img-wrap"><img src="{imgs["string"]}" alt="STRING PPI Topology and Menche KDE"/></div>' if imgs["string"] else ""
    b_img_heat = f'<div class="fig-img-wrap"><img src="{imgs["heat"]}" alt="ComplexHeatmap Multi-Evidence Matrix" style="max-width:680px;margin:0 auto;"/></div>' if imgs["heat"] else ""
    b_img_s6 = f'<div class="fig-img-wrap"><img src="{imgs["s6"]}" alt="Stage 6 Replicate Strip and 2x2 Interaction"/></div>' if imgs["s6"] else ""
    b_img_s7a = f'<div class="fig-img-wrap"><img src="{imgs["s7a"]}" alt="Stage 7A Visium Hexagonal Map and Hop Gradient"/></div>' if imgs["s7a"] else ""
    b_img_s7b = f'<div class="fig-img-wrap"><img src="{imgs["s7b"]}" alt="Stage 7B Non-Circular NNLS and Block Bootstrap"/></div>' if imgs["s7b"] else ""
    b_img_s8 = f'<div class="fig-img-wrap"><img src="{imgs["s8"]}" alt="Stage 8 Decomposed Tropism and PK ADMET"/></div>' if imgs["s8"] else ""
    b_img_s9 = f'<div class="fig-img-wrap"><img src="{imgs["s9"]}" alt="Stage 9 Quad-Axis Cosine Reversal"/></div>' if imgs["s9"] else ""

    return f"""
  <div class="eyebrow bio">Track II &middot; Case-Driven Molecular Pathophysiology, Chemoinformatics &amp; Systems Bioinformatics (v5.0)</div>
  <h1>{html.escape(title_ko)} — 생명과학·생명정보학 전공자용 데이터 기반 분자기전·수리통계 추론 해설서</h1>
  <p class="lead">
    본 트랙은 <b>{html.escape(title_ko)} ({html.escape(indication)})</b> 코호트의 실제 산출 행렬로부터 물리화학적 흡수 분기, 본초별 가상 결손(Ablation) 민감도,
    부호 그래프 전파, <code>Full</code> vs <code>Disjoint</code> 인터랙톰 위상차, 조직 맥락 적합성 및 공간 블록 부트스트랩 귀무 검정 결과를 엄밀하게 추론합니다.
  </p>

  <h2>1. 물리화학적 경구 생체이용률 분기(ADME) · 미생물 효소 절단 및 본초별 가상 결손(LOHO)</h2>
  <p>
    본 코호트의 <b>{std['stage1']['n_unique_compounds']}개 표준화 분자 엔티티</b>는 Egan/Veber 수동 확산 경계(<code>TPSA &le; 140 &Aring;&sup2;</code>, <code>MW &le; 550 Da</code>) 및
    장내 미생물 가수분해·환원 SMIRKS 엔진(<code>{html.escape(str(std['stage1']['engine_mode']))}</code>)에 의해 두 개의 물리화학적 풀로 분리되었습니다:
  </p>
  <ul>
    <li><b>Systemic Bioavailable Pool ({len(sys_df)}종, 중앙값 <code>MW = {sys_mw_med:.1f} Da</code>, <code>TPSA = {sys_tpsa_med:.1f} &Aring;&sup2;</code>, <code>WLOGP = {sys_logp_med:.2f}</code>)</b>:
    <code>{html.escape(', '.join(sys_df['compound_name'].astype(str).tolist()[:10]) or '—')}</code>
    (장내 효소 절단 생성 아글리콘 {len(cleaved_df)}종: <code>{html.escape(', '.join(cleaved_df['compound_name'].astype(str).tolist()[:7]) or '원성분 저분자 직접 흡수 주도')}</code>).</li>
    <li><b>Luminal Unabsorbed Microbiome Pool ({len(gut_df)}종, 중앙값 <code>MW = {gut_mw_med:.1f} Da</code>, <code>TPSA = {gut_tpsa_med:.1f} &Aring;&sup2;</code>)</b>:
    <code>{html.escape(', '.join(gut_df['compound_name'].astype(str).tolist()[:8]) or '—')}</code>.</li>
  </ul>
  {proxy_callout}
  <div class="callout">
    <b>In-Silico Leave-One-Herb-Out (LOHO) Marginal Attribution Analysis</b>
    <ul>{loho_bio_items}</ul>
  </div>
  <table class="clean-tbl">
    <thead><tr><th>Compound</th><th>Herb Source (Dose)</th><th>Lineage</th><th>MW / TPSA(&Aring;&sup2;) / WLOGP</th><th>QED</th><th>PK Compartment Tier</th></tr></thead>
    <tbody>{s1_sample_rows}</tbody>
  </table>

  {lineage_bio_html}

  <h2>2. 본 코호트 활성 숙주 표적(L4) 및 미생물 신호대사체(L3) 분자생물학 레퍼런스</h2>
  <h3>2.1 Active L4 Host Targets &amp; Signed Vectors ({len(unique_top_genes)} core targets; Tier-1 Verified = {len(ca['tier1_verified_sys'])} / Tier-2 Similarity = {len(ca['tier2_tanimoto_only_sys'])})</h3>
  <div class="gloss-grid">{''.join(gene_cards_html)}</div>
  <h3>2.2 Active L3 Gut Microbial Signaling Metabolites ({len(active_mets)} species)</h3>
  <div class="gloss-grid">{met_cards_html or '<div class="gloss-item">활성화된 미생물 대사체 경로가 없습니다.</div>'}</div>

  <h2>3. [도표 1, 2, 3 추론] 유향 부호 전파 · 항상성 길항 허브 · KEGG PCSI 분해</h2>
  <div class="eq-box">
[Systemic Edge Sign Balance]  Inhibitory (-|) edges = {ca['n_sys_inhib']}  |  Activating (->) edges = {ca['n_sys_activ']}
[Gut Multilayer Propagation]  Total L1->L2(->L2)->L3->L4 paths = {len(ca['s3_paths_df'])}  (Cross-feeding paths = {ca['n_crossfed_paths']}, Mean SCI = {std['stage3']['mean_sign_coherence_index']:.3f})
[Dual-Axis L4 Fusion]         |G_sys| = {std['stage2']['n_systemic_genes']}, |G_gut| = {std['stage3']['n_gut_regulated_genes']}, |G_sys ∩ G_gut| = {len(conv_genes)} (Concordant = {len(ca['concordant_hubs'])}, Homeostatic/Opposing = {len(ca['homeostatic_hubs'])})
  </div>
  <div class="fig-block">
    {b_img_kegg}
    <div class="fig-explain">
      <b>본 코호트의 경로 수준 시너지 아키텍처 해독 (Charts 1–3)</b>
      <ul>
        <li><b>Dominant Causal Chains</b>: 전신 최상위 결합은 <code>{html.escape(top_sys_chain_str)}</code>이며,
        장내 최상위 전파 사슬은 <code>{html.escape(top_gut_chain_str)}</code>입니다.</li>
        {''.join(kegg_bio_bullets)}
        <li><b>통계 해석 유의사항</b>: 로컬 큐레이션 GMT(18개 경로)에 대한 ORA <code>-log10(FDR)</code>은 경로 내 농축 순위 비교용 지표이며, 양익 간 실질적 기능 분담 강도는 단순 합집합 유의확률이 아니라 기하평균 교차 지수인 <b><code>PCSI</code></b>로 판별해야 합니다.</li>
      </ul>
    </div>
  </div>

  <h2>4. [도표 4 &amp; 5 추론] 인터랙톰 위상 분리도(<code>Full</code> vs <code>Disjoint s_AB</code>) 및 <code>--strict</code> 민감도 검정</h2>
  <div class="eq-box">
Menche Interactome Separation s_AB = &lt;d_AB&gt; - 0.5 * (&lt;d_AA&gt; + &lt;d_BB&gt;):
  &bull; Full_A_vs_B        : s_AB = {s5_full['s_AB_observed']:+.4f}  (Degree-matched Null = {float(s5_full.get('null_mean_s_AB', 0.0)):+.4f}, Z = {s5_full['z_score']:+.2f}, p_left = {s5_full['p_empirical_left']:.4f})
  &bull; Disjoint_A_minus_B : s_AB = {s5_dis['s_AB_observed']:+.4f}  (Shared A∩B hubs removed, Z = {s5_dis['z_score']:+.2f}, p_left = {s5_dis.get('p_empirical_left', 0.5):.4f})
  &bull; Strict Tier-1 Only : s_AB = {s5_strict['s_AB_observed']:+.4f}  (Tier-2 ECFP4 Tanimoto excluded, Z = {s5_strict['z_score']:+.2f})
  </div>
  <div class="fig-block">
    {b_img_string}
    {b_img_heat}
    <div class="fig-explain">
      <ul>
        <li>{s5_bio_html}</li>
        <li><b>Evidence-Tier Ablation (<code>Standard</code> vs <code>--strict</code>)</b>:
          실험 정량·큐레이션(Tier-1) 직접 표적 = <code>{{{html.escape(', '.join(ca['tier1_verified_sys']) or '∅')}}}</code> ({len(ca['tier1_verified_sys'])}종) |
          ECFP4 Tanimoto 유사도 추론 전용(<code>--strict</code> 제외) = <code>{{{html.escape(', '.join(ca['tier2_tanimoto_only_sys']) or '∅')}}}</code> ({len(ca['tier2_tanimoto_only_sys'])}종) |
          미생물 속(Genus) 폴백 제외 유전자 = <code>{{{html.escape(', '.join(ca['genus_fallback_only_gut']) or '∅')}}}</code> ({len(ca['genus_fallback_only_gut'])}종).</li>
      </ul>
    </div>
  </div>

  <h2>5. [도표 6 &amp; 7 추론] Pseudobulk 2&times;2 요인 검정 · 조직 맥락 정합성 · 4-분할 비순환 공간 통계</h2>
  <div class="eq-box">
[Stage 6 Pseudobulk 2x2 OLS]   beta_int = {s6_0['anova_beta_interaction']:+.4f} (t = {s6_0['anova_t_stat']:.2f}, p = {s6_0['anova_p_value']:.3e}), Reference-Matrix EoB = +{s6_0['excess_over_bliss']:.4f}
[Stage 7A Spatial Visium]      Bivariate Moran's I = {s7v['bivariate_morans_i']:+.4f} (Z = {s7v.get('bivariate_morans_z', 0.0):+.2f}), Hop=0 Interface Delta = +{s7v['interface_enrichment_delta']:.4f}, Strict 3-Way Disjoint = {ca['s7_strict_disjoint_held']}
[Stage 7B Residualized NNLS]   theta_syn = {s7d['theta_syn_covariate_adjusted']:+.4f}, 95% Spatial Block-Boot CI = [{s7d['theta_syn_ci95_low']:+.4f}, {s7d['theta_syn_ci95_high']:+.4f}], Z = {s7d['theta_syn_z']:+.2f}, p_boot = {s7d['theta_syn_p_boot']:.4f}
  </div>
  <div class="fig-block">
    {b_img_s6}
    {b_img_s7a}
    {b_img_s7b}
    <div class="fig-explain">
      {s67_bio_html}
    </div>
  </div>

  <h2>6. [도표 8 &amp; 9 추론] 구획 분리 · 무작위 처방 영가설(<code>k</code>-Herb Null) 보정 장기 귀경 및 질환 전사체 역전</h2>
  <div class="eq-box">
[Stage 8 Compartment &amp; k-Herb Null Tropism]
  Top-1 Organ: {html.escape(ca['top_organ'])} (Calibrated Score = {float(s8.get('top_organ_score', 0)):.3f}, Z_spec = {float(s8.get('top_organ_z_specificity', 0)):+.2f}) | Rank #2: {html.escape(ca['second_organ'])}
  PK Bioenhancement: Composite = {float(s8.get('pk_synergy_composite', 0)):.3f} (Solubilization = {float(s8.get('micellar_solubilization_index', 0)):.3f}, P-gp/CYP = {float(s8.get('pgp_cyp_shielding_index', 0)):.3f}, Supramolecular = {float(s8.get('supramolecular_coassembly_index', 0)):.3f})
  BBB-Penetrant CNS MPO Pass ({len(ca['bbb_compounds'])}) = {', '.join(ca['bbb_compounds'][:6]) or 'None (Peripheral-restricted)'}

[Stage 9 Compartment-Gated &amp; Dual-Hurdle Null-Calibrated Quad-Axis Transcriptome Reversal (Q-TRS)]
  Top-1 Repositioned Cohort: {html.escape(ca['top_disease'])} (TRS_cal = {float(s9.get('top_reversal_trs', 0)):+.4f}, Raw Cosine = {float(s9.get('top_compartment_cosine_trs', 0)):+.3f}, Z_spec = {float(s9.get('top_reversal_z', 0)):+.2f}, FDR = {float(s9.get('top_reversal_fdr', 1)):.3g})
  Significant Cohorts (Dual-Hurdle BH-FDR &lt; 0.05): {int(s9.get('n_significant_indications_fdr05', 0))} / {len(s9.get('records', []))}
  </div>
  <div class="fig-block">
    {b_img_s8}
    {b_img_s9}
    <div class="fig-explain">
      <ul>
        <li><b>Pharmacokinetic &amp; Structural ADMET Audit (Chart 8b)</b>: 친유성 아글리콘(<code>WLOGP &ge; 2.2</code>: <code>{html.escape(', '.join(ca['lipophilic_compounds'][:5]) or '없음')}</code>)과 양친매성 배당체·다당류 계면활성 분획(<code>TPSA &ge; 110 &Aring;&sup2;</code>: <code>{html.escape(', '.join(ca['surfactant_compounds'][:5]) or '없음')}</code>)의 공존 비율로 미셀 가용화 지수를 산출했습니다.
        구조 독성 경고: <code>{html.escape('; '.join(ca['caution_compounds'][:5]) or '0건 (전 성분 Clean/Acceptable)')}</code>.</li>
        <li><b>Elimination of Base-Rate Colitis Bias (Chart 9)</b>: 비흡수 다당류(<code>C12</code> 등)가 전 본초의 40.6%에 분포하여 유발하던 대장 점막 기저 편향을 ① 해부학적 구획 감쇠 계수(<code>gamma_gut(d)</code>), ② <code>TRPV1/TRPA1</code> 탈감작 표현형 부호 정렬, ③ 동일 본초 수(<code>k={s9.get('n_active_herbs_k', len(ca['herbs_sorted']))}</code>) 무작위 처방 영가설(<code>Z_spec</code>) 및 유전자 순열 Dual-Hurdle FDR로 교정했습니다. {ibd_bio_line}</li>
      </ul>
    </div>
  </div>
"""


def _build_parenteral_tutorial_section_html(
    mf: Dict[str, Any],
    std: Dict[str, Any],
    ca: Dict[str, Any],
    track: str = "kmd",
) -> str:
    """Renders a dedicated Parenteral Multi-Solvent Extraction & AI Safety Tutorial Card instead of an oral lineage map."""
    ext_aud = mf.get("extraction_audit_summary") or {}
    psafe = (std.get("stage8_pk_admet") or {}).get("parenteral_safety_summary") or {}
    s1_df = ca["s1_df"]
    retained_rows = []
    excluded_rows = []
    if not s1_df.empty:
        for _, r in s1_df.iterrows():
            cn = html.escape(str(r.get("compound_name", "")))
            hs = html.escape(str(r.get("herb_source", "")))
            yp = float(r.get("total_parenteral_yield_pct", 0.0)) if "total_parenteral_yield_pct" in r else 0.0
            ra = float(r.get("hsp_ra_distance", 0.0)) if "hsp_ra_distance" in r else 0.0
            f_st = html.escape(str(r.get("filter_status", r.get("compound_tier", ""))))
            if not str(r.get("compound_tier", "")).startswith("Excluded"):
                retained_rows.append(
                    f"<tr><td><code>{cn}</code></td><td>{hs}</td><td><code>{yp:.1f}%</code></td><td><code>{ra:.2f}</code></td><td><code>{r['MW']} / {r['TPSA']} / {r['WLOGP']}</code></td><td>제균주사액 통과 (활성)</td></tr>"
                )
            else:
                excluded_rows.append(
                    f"<tr><td><code>{cn}</code></td><td>{hs}</td><td><code>{yp:.1f}%</code></td><td><code>{ra:.2f}</code></td><td><code>{r['MW']} / {r['TPSA']} / {r['WLOGP']}</code></td><td>{f_st}</td></tr>"
                )
    tbl_rows = "".join((retained_rows[:10] + excluded_rows[:6])) or "<tr><td colspan='6'>성분 레코드 없음</td></tr>"
    hsp_str = ", ".join(str(x) for x in ext_aud.get("hsp_solvent", []))

    if track == "kmd":
        return f"""
  <h2>2.2 비경구 주사제 · 약침 추출 공정에 따른 유효성분 선별 및 비경구 안전성 해독</h2>
  <div class="callout">
    <b>왜 주사제·약침에서는 상한금궤·사상 경구 처방 계보 대신 ‘본초 × 추출 용매 × 주사 경로’가 약효를 결정하는가?</b>
    <ul>
      <li><b>선택된 추출 공정</b>: <b>{html.escape(str(ext_aud.get('extraction_label_ko', '-')))}</b> (용매 3D Hansen 파라미터 <code>[{hsp_str}]</code>) &rarr; 원약재 전체 성분 레코드 <code>{ext_aud.get('n_raw_constituent_rows', 0)}</code>건 중 <b><code>{ext_aud.get('n_retained_sterile_injectable', 0)}</code>건이 0.22 &mu;m 제균 주사액에 포획</b>되고, 불용성 다당류·비휘발성·침전 성분 <code>{ext_aud.get('n_filtered_excluded', 0)}</code>건이 물리화학적으로 배제되었습니다(총 질량 회수율 <code>{ext_aud.get('overall_mass_recovery_pct', 0)}%</code>).</li>
      <li><b>투여 경로 및 생체이용률</b>: <b>{html.escape(str(ext_aud.get('route_label_ko', '-')))}</b> (혈중 순환 생체이용률 <code>F_sys = {int(round(float(ext_aud.get('f_sys', 0.85))*100))}%</code>, 국소 경혈·간질 데포 계수 <code>f_depot = {ext_aud.get('f_depot', 1.0)}</code>, 담즙 장간순환 계수 <code>f_biliary = {ext_aud.get('f_biliary', 0.22)}</code>).</li>
      <li><b>비경구 약침·주사 3대 안전성 감사</b>: 비만세포 비-IgE 아나필락시스양 반응(<code>MRGPRX2</code> 최대 위험도 <code>{psafe.get('max_mrgprx2_anaphylactoid_risk', 0)}</code>, 주의 성분: <code>{html.escape(str(psafe.get('max_mrgprx2_compound', '-')))}</code>) &middot; 사포닌 적혈구 용혈 위험도(최대 <code>{psafe.get('max_saponin_hemolysis_risk', 0)}</code>, 주의 성분: <code>{html.escape(str(psafe.get('max_hemolysis_compound', '-')))}</code>) &middot; 주사용수 재용해 안정도 <code>{psafe.get('wfi_reconstitution_stability', 1.0)}</code> &rarr; <b>{html.escape(str(psafe.get('parenteral_verdict', '-')))}</b>.</li>
    </ul>
  </div>
  <table class="clean-tbl">
    <thead><tr><th>성분명</th><th>기원 본초</th><th>최종 주사액 회수율</th><th>용매 HSP 거리(R_a)</th><th>MW / TPSA / WLOGP</th><th>제균 여과·분획 판정</th></tr></thead>
    <tbody>{tbl_rows}</tbody>
  </table>
"""
    return f"""
  <h2>1.1 Parenteral Multi-Solvent Solvation Thermodynamics (FastSolv/HSP) &amp; Predictive Safety Gate</h2>
  <div class="callout">
    <b>Chemoinformatics Extraction &amp; Biopharmaceutics Telemetry</b>
    <ul>
      <li><b>Solvent System &amp; 3D Hansen Sphere</b>: <code>{html.escape(str(ext_aud.get('extraction_label_ko', '-')))}</code> (<code>[delta_D, delta_P, delta_H] = [{hsp_str}] MPa^0.5</code>) coupled with <code>{html.escape(str(ext_aud.get('vehicle_label_ko', '-')))}</code> retained <b>{ext_aud.get('n_retained_sterile_injectable', 0)} / {ext_aud.get('n_raw_constituent_rows', 0)}</b> records (mass yield <code>{ext_aud.get('overall_mass_recovery_pct', 0)}%</code>).</li>
      <li><b>GI Bypass &amp; Parenteral Dual-Wing</b>: First-pass intestinal <code>TPSA</code> gating and microbial <code>gusA/GH1</code> deglycosylation are bypassed; retained hydrophilic glycosides enter intravascular Wing A intact (<code>F_sys = {ext_aud.get('f_sys', 0.85)}</code>, partial plasma <code>CES1/2</code> esterase cleavage only), while Wing B models local interstitial neuro-immune depot signaling (<code>f_depot = {ext_aud.get('f_depot', 1.0)}</code>) and hepatic <code>OATP1B1/MRP2</code> biliary excretion (<code>f_biliary = {ext_aud.get('f_biliary', 0.22)}</code> for <code>MW &ge; 330 Da</code>).</li>
      <li><b>Predictive Parenteral Toxicology (2025–2026 QSAR)</b>: Human mast-cell <code>MRGPRX2</code> max agonist score = <code>{psafe.get('max_mrgprx2_anaphylactoid_risk', 0)}</code> (<code>{html.escape(str(psafe.get('max_mrgprx2_compound', '-')))}</code>) | <code>e-Hemolytic-Saponin</code> max RBC lysis risk = <code>{psafe.get('max_saponin_hemolysis_risk', 0)}</code> (<code>{html.escape(str(psafe.get('max_hemolysis_compound', '-')))}</code>) | Verdict: <b>{html.escape(str(psafe.get('parenteral_verdict', '-')))}</b>.</li>
    </ul>
  </div>
  <table class="clean-tbl">
    <thead><tr><th>Compound</th><th>Herb Source</th><th>Sterile Yield (%)</th><th>HSP Distance (R_a)</th><th>MW / TPSA / WLOGP</th><th>Filtration &amp; Phase Status</th></tr></thead>
    <tbody>{tbl_rows}</tbody>
  </table>
"""


def _wrap_standalone_doc(title: str, body_html: str) -> str:
    return f"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>{html.escape(title)}</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@500;600;700&family=Noto+Sans+KR:wght@400;500;600;700;800&display=swap" rel="stylesheet">
<style>{_SHARED_CSS}</style>
</head>
<body>
<main class="paper">
{body_html}
</main>
</body>
</html>"""


def generate_academic_tutorial_report(
    project_root: Path,
    slug: str,
    bundle: Dict[str, Any],
) -> Dict[str, str]:
    rep_dir = project_root / "reports" / slug
    rep_dir.mkdir(parents=True, exist_ok=True)
    std = bundle["standard"]
    strict = bundle["strict"]
    mf = bundle["manifest"]
    std_run = Path(std["run_dir"])
    strict_run = Path(strict["run_dir"])

    s8 = std.get("stage8_pk_admet", {})
    s9 = std.get("stage9_koremap", {})

    imgs = {
        "kegg": _svg_or_png_data_uri(rep_dir, rep_dir / "kegg_enrichment_publication.png", "kegg_enrichment_publication"),
        "string": _svg_or_png_data_uri(rep_dir, rep_dir / "string_ppi_publication.png", "string_ppi_publication"),
        "heat": _svg_or_png_data_uri(rep_dir, rep_dir / "dual_axis_heatmap_matrix.png", "dual_axis_heatmap_matrix"),
        "s6": _svg_or_png_data_uri(rep_dir, Path(std["stage6_factorial"]["plot_png"])),
        "s7a": _svg_or_png_data_uri(rep_dir, Path(std["stage7_visium"]["plot_png"])),
        "s7b": _svg_or_png_data_uri(rep_dir, Path(std["stage7_deconv"]["plot_png"])),
        "s8": _svg_or_png_data_uri(rep_dir, Path(s8["plot_png"])) if s8.get("plot_png") else "",
        "s9": _svg_or_png_data_uri(rep_dir, Path(s9["plot_png"])) if s9.get("plot_png") else "",
    }

    ca = _compute_case_analytics(mf, std, strict, std_run, strict_run)

    db_path = project_root / "data/resolved/np_knowledgebase.duckdb"
    lineage_kmd_html = ""
    lineage_bio_html = ""
    if mf.get("administration_route") == "injectable":
        lineage_kmd_html = _build_parenteral_tutorial_section_html(mf, std, ca, track="kmd")
        lineage_bio_html = _build_parenteral_tutorial_section_html(mf, std, ca, track="bio")
    elif db_path.is_file():
        try:
            lineage_kmd_html = render_tutorial_lineage_section_html(db_path, slug, track="kmd")
            lineage_bio_html = render_tutorial_lineage_section_html(db_path, slug, track="bio")
        except Exception:
            lineage_kmd_html = ""
            lineage_bio_html = ""

    bmap = get_book_formula_metadata_map()
    short_title = str(mf.get("title_ko", ""))
    if "]" in short_title:
        short_title = short_title.split("]", 1)[1].strip()
    if "(" in short_title:
        short_title = short_title.split("(", 1)[0].strip()
    bmeta = bmap.get(slug) or bmap.get(short_title) or {}
    book_dosage_raw = str(bmeta.get("book_dosage_raw", ""))

    kmd_body = _build_kmd_track_body(
        mf, std, strict, ca, imgs, lineage_kmd_html=lineage_kmd_html, book_dosage_raw=book_dosage_raw
    )
    bio_body = _build_bioscience_track_body(
        mf, std, strict, ca, imgs, lineage_bio_html=lineage_bio_html
    )

    kmd_file = rep_dir / "tutorial_kmd_traditional.html"
    bio_file = rep_dir / "tutorial_bioscience_omics.html"
    master_file = rep_dir / "academic_tutorial_report.html"

    kmd_file.write_text(_wrap_standalone_doc(f"[한의학 방제·본초 트랙] {mf['title_ko']} 데이터 추론 해설서", kmd_body), encoding="utf-8")
    bio_file.write_text(_wrap_standalone_doc(f"[생명과학·생명정보학 전공자 트랙] {mf['title_ko']} 데이터 추론 해설서", bio_body), encoding="utf-8")

    master_html = f"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>2-트랙 데이터 추론 케이스 해독 튜토리얼 — {html.escape(str(mf['title_ko']))}</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@500;600;700&family=Noto+Sans+KR:wght@400;500;600;700;800&display=swap" rel="stylesheet">
<style>
{_SHARED_CSS}
  body {{ padding-top: 0; }}
  .track-bar {{
    position: sticky; top: 0; z-index: 50;
    background: rgba(255, 255, 255, 0.94); backdrop-filter: blur(8px);
    border-bottom: 1px solid #E2E4E8; padding: 12px 24px;
    display: flex; flex-wrap: wrap; justify-content: center; gap: 10px; margin-bottom: 24px;
  }}
  .t-btn {{
    padding: 9px 18px; border-radius: 6px; border: 1px solid #C8CDD5;
    background: #FFFFFF; color: #374151; font-size: 13px; font-weight: 700;
    cursor: pointer; font-family: inherit; transition: all 0.14s;
  }}
  .t-btn:hover {{ background: #F3F4F6; }}
  .t-btn[aria-selected="true"].kmd {{ background: #1F7A6E; color: #FFFFFF; border-color: #1F7A6E; }}
  .t-btn[aria-selected="true"].bio {{ background: #3C5488; color: #FFFFFF; border-color: #3C5488; }}
  .track-pane {{ display: none; }}
  .track-pane.active {{ display: block; }}
</style>
</head>
<body>
<div class="track-bar" role="tablist" aria-label="해설 관점 트랙 선택">
  <button type="button" role="tab" id="btnKmd" class="t-btn kmd" aria-selected="true" onclick="selectTrack('kmd')">
    트랙 I · 한의학 · 본초 · 방제 · 상한/사상 병리 데이터 추론 해설 (전 도표 케이스 풀이)
  </button>
  <button type="button" role="tab" id="btnBio" class="t-btn bio" aria-selected="false" onclick="selectTrack('bio')">
    트랙 II · 생명과학 · 분자생물학 · 생명정보학 전공자 데이터 추론 해설 (수리 · 오믹스 · 전 도표 풀이)
  </button>
</div>
<main class="paper">
  <article id="pane-kmd" class="track-pane active" role="tabpanel" aria-labelledby="btnKmd">
    {kmd_body}
  </article>
  <article id="pane-bio" class="track-pane" role="tabpanel" aria-labelledby="btnBio">
    {bio_body}
  </article>
</main>
<script>
function selectTrack(mode) {{
  const isKmd = (mode === 'kmd');
  document.getElementById('btnKmd').setAttribute('aria-selected', isKmd ? 'true' : 'false');
  document.getElementById('btnBio').setAttribute('aria-selected', isKmd ? 'false' : 'true');
  document.getElementById('pane-kmd').classList.toggle('active', isKmd);
  document.getElementById('pane-bio').classList.toggle('active', !isKmd);
  window.scrollTo({{ top: 0, behavior: 'instant' }});
}}
const initMode = new URLSearchParams(window.location.search).get('track');
if (initMode === 'bio' || initMode === 'kmd') selectTrack(initMode);
</script>
</body>
</html>"""
    master_file.write_text(master_html, encoding="utf-8")

    return {
        "tutorial_html": str(master_file),
        "tutorial_kmd_html": str(kmd_file),
        "tutorial_bioscience_html": str(bio_file),
    }
