"""
Interactive Formula Lineage Atlas & Pairwise Modification / Dosage Differential Engine
(`formula_lineage_atlas.py`).

Covers:
  1. Complete *Shanghan-Jingui* (상한금궤처방 273방) & *Donguisusebowon* Sasang (동의수세보원 69방 + 고전 모방 앵커)
     Directed Formula Lineage Graph with deterministic 2D cluster-radial coordinates (`x, y`),
     family territorial regions, and modification edge badges (`+가미`, `-거제`, `↑증량`, `↓감량`, `⇄약량역전`).
  2. Real-time Pairwise Differential Pharmacology Engine (`compare_formula_pair`):
     - Exact gram-level Herb Addition (`+加`), Removal (`-去`), and Dosage Shift (`Δg`, fold ratio)
     - Yoshimasu Todo's *Yakjing* (`《약징》 주치·방치`) & Sasang constitutional Fangyi (`방의 변화`) interpretation
     - Hill Dose-Occupancy (`phi_dose`) 4-Axis Network Perturbation: Systemic vs Gut-Microbiome wing shift,
       diverging L4 host target gene delta (`ΔP_dual`), KEGG pathway reallocation, and 6-organ tropism shift.
  3. Self-contained SVG Mini-Atlas & Diverging Delta Bar Chart generator for embedding directly inside
     Track I (KMD) and Track II (Bioscience) case tutorials (`academic_tutorial_generator.py`).
"""

from __future__ import annotations

import html
import math
from collections import defaultdict, deque
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import duckdb

from shanghan_jingui_yakjing_catalog import get_book_formula_metadata_map, get_yakjing_for_herb


# ==============================================================================
# 1. Curated Iconic Pairwise Classical Commentaries (KMD Fangyi + Bioscience Mechanism)
# ==============================================================================
CURATED_PAIR_COMMENTARIES: Dict[Tuple[str, str], Dict[str, str]] = {
    ("SH001_Gyeji_Tang", "SH004_Gyeji_Geo_Jakyak_Tang"): {
        "headline": "계지탕 → 계지거작약탕: 백작약(-6g) 거제로 구심성 수렴을 풀어 흉양(胸陽)을 해방",
        "kmd_fangyi": (
            "《약징》에서 계지는 '主治 衝逆(상충 평정·원심성 발산)', 작약은 '主治 結實而拘攣(복직근·평활근 구심성 수렴·완경)'을 담당합니다. "
            "태양병 오하(誤下) 후 사기가 흉부로 몰려 맥촉·흉만(가슴 답답함)이 생겼을 때 음유·수렴성인 백작약 6g을 빼면, "
            "계지6·생강6·대조8·감초4의 신감발산(辛甘發散) 양기가 구속 없이 흉격과 체표로 뻗어 나가 흉만을 즉시 해소합니다."
        ),
        "bio_mech": (
            "백작약 제거로 장내 미생물 유산균-인돌/IL-10 수렴 축(Paeoniflorin)과 COX-2/p38 억제 분획(Paeonol)이 빠지면서 "
            "전체 네트워크 비중이 전신 혈중 흡수 축(Cinnamaldehyde·6-Gingerol → TRPA1/TRPV1 감각신경 탈감작 및 NOS3 혈관내피 확장)으로 이동하여 "
            "흉부·상초 혈관-자율신경 관류 비율이 상승합니다."
        ),
    },
    ("SJ_P1_Gyeji_Ga_Hwanggi_Tang", "SJ_P7_Hwanggi_Gyeji_Omul_Tang"): {
        "headline": "계지가황기탕 ↔ 황기계지오물탕: 감초(-4g) 제거 + 생강(6→12g)·황기(4→6g) 증량으로 '기표 황한'에서 '말초 혈비·신체불인'으로 전환",
        "kmd_fangyi": (
            "두 처방은 구성 약재가 거의 같아 보이지만 약징과 용량 배오에서 결정적 차이가 납니다. "
            "① 계지가황기탕(대조8 계지6 작약6 생강6 감초4 황기4)은 감초 4g이 중초에 머물며 완급·수렴 균형을 잡고 황기 4g(《약징》 主治 肌表之水)이 표부 습열·황한(黃汗)·피수를 정돈합니다. "
            "② 반면 황기계지오물탕(생강12 대조8 황기6 작약6 계지6)은 중초에 약력을 붙잡아 두는 감초(主治 急迫)를 과감히 빼고, "
            "생강을 6g→12g으로 2배 증량하며 황기를 6g으로 높여 계지·황기·생강의 추동력을 사지 말단 혈맥까지 직진시킴으로써 혈비(血痺: 팔다리 저림·감각마비 身體不仁)를 치료합니다."
        ),
        "bio_mech": (
            "감초(Liquiritin/Liquiritigenin) 제거로 중초 점막 완충 비중이 줄어드는 동시에, 생강 2배 증량(6→12g)과 황기 1.5배 증량(4→6g)이 "
            "Hill 용량-점유율 φ_dose를 비선형 상승시켜 6-Gingerol(TRPV1 말초 신경혈관 반사) + Calycosin/Formononetin(HMOX1·NOS3·SIRT1 내피 보호) 신호를 극대화합니다. "
            "그 결과 장기 귀경 프로파일이 위장·점막 중심에서 혈관내피(Vascular_Endothelium) 및 말초 신경혈관 축으로 뚜렷하게 이동합니다."
        ),
    },
    ("SH001_Gyeji_Tang", "SH007_Gyeji_Gamcho_Tang"): {
        "headline": "계지탕 → 계지감초탕: 작약·생강·대조 3미 거제 + 계지(6→8g) 증량으로 급성 심하계(心下悸)·충역을 단번에 진정",
        "kmd_fangyi": (
            "발한 과다로 심양(心陽)이 급격히 손상되어 환자가 두 손을 가슴에 얹고 두근거림을 진정시키려 할 때(叉手自冒心), "
            "소화관 조화약인 작약·생강·대조를 모두 덜어내고 계지 8g(主治 衝逆)과 감초 4g(主治 急迫) 2:1 단일 핵심 약대만 남겨 "
            "신감합화양(辛甘合化陽)의 속효성 심흉 자율신경 안정 작용을 집중시킵니다."
        ),
        "bio_mech": (
            "다당류·배당체 위주의 대조·백작약·생강이 제거되면서 장내 발효 지연 경로가 대폭 축소되고, "
            "저분자 고투과성 Cinnamaldehyde/Ferulic acid(계지 8g 증량)와 Liquiritigenin(감초 4g)에 몰 농도가 집중되어 "
            "심혈관 내피 NOS3·SIRT1 및 자율신경 TRPA1/TLR4 안정화 응답 속도와 특이도가 극대화됩니다."
        ),
    },
    ("SH001_Gyeji_Tang", "SH003_Gyeji_Ga_Gye_Tang"): {
        "headline": "계지탕 → 계지가계탕: 동일 5미 구성에서 오직 계지만 6g → 10g 증량하여 분돈(奔豚) 기상충심을 제압",
        "kmd_fangyi": (
            "약재 가감 없이 오직 군약 계지의 용량만 6g에서 10g으로 높인 대표적 용량 변방입니다. "
            "《약징》에서 계지는 '主治 衝逆, 旁治 奔豚'이므로 하복부에서 가슴으로 치밀어 오르는 분돈(자율신경성 상충 발작)에 계지 몰 농도를 높여 하초 한수를 평정합니다."
        ),
        "bio_mech": (
            "구성 성분 집합은 동일하나 계지 그램수 증가(6→10g, 1.67배)로 Hill 수용체 점유율 φ_dose(계지)가 상승하여 "
            "Cinnamaldehyde·Ferulic acid 의존적 TRPA1 탈감작 및 eNOS(NOS3)·뇌-미주신경 축 가중치가 선택적으로 증폭됩니다."
        ),
    },
    ("SH001_Gyeji_Tang", "SH018_Gyeji_Ga_Jakyak_Tang"): {
        "headline": "계지탕 → 계지가작약탕: 동일 5미에서 백작약만 6g → 12g 배량하여 태양 표방에서 태음 복만시통(腹滿時痛) 치료방으로 전환",
        "kmd_fangyi": (
            "계지탕의 백작약을 6g에서 12g으로 2배 증량하면 방제의 중심축이 표(表)에서 리(裏: 태음 비위·장관)로 이동합니다. "
            "《약징》 '芍藥 主治 結實而拘攣, 旁治 腹痛 腹滿' 원리 그대로 장관 평활근과 복직근의 경련성 복통을 풀어줍니다."
        ),
        "bio_mech": (
            "백작약 2배 증량(12g)에 의해 Paeoniflorin의 장내 미생물 트립토판-인돌(AHR/IL-22)·IL-10 Treg 경로 플럭스와 "
            "Paeonol의 혈중 PTGS2(COX-2)·MAPK14 내장통 억제 점유율이 상승하여 장 점막(Colon_Mucosal_Barrier) 귀경이 강화됩니다."
        ),
    },
    ("SH018_Gyeji_Ga_Jakyak_Tang", "SH008_Sogeonjung_Tang"): {
        "headline": "계지가작약탕 → 소건중탕: 교이(+36g)·감초(4→6g) 투입으로 허로 복중급통을 보양하는 건중(建中) 명방 완성",
        "kmd_fangyi": (
            "계지가작약탕에 《약징 속편》 '能緩諸急'의 교이(조청 32~40g)를 군약량으로 넣고 감초를 6g으로 높여, "
            "단순 진통을 넘어 점막 영양 고갈과 자율신경 피로가 겹친 허로(虛勞) 복통·심계·번열을 부드럽게 복구합니다."
        ),
        "bio_mech": (
            "고용량 맥아당·올리고당 매트릭스(교이 36g)와 감초 증량이 장내 Bifidobacterium–Faecalibacterium 부티르산(SCFA) 교차섭식 플럭스를 크게 확장하여 "
            "장상피 에너지(PPARG/HDAC1 억제)와 점막 방어벽 복구 축을 극대화합니다."
        ),
    },
    ("SH043_Soseunggi_Tang", "SJ_P7_Hubak_Sammul_Tang"): {
        "headline": "소승기탕 ↔ 후박삼물탕: 대황·후박·지실 동일 3미의 약량 역전(대황8·지실6·후박4 vs 후박16·지실10·대황8)",
        "kmd_fangyi": (
            "세 약재가 100% 동일하지만 군약이 뒤바뀐 상한금궤 용량학의 백미입니다. "
            "소승기탕은 대황(8g, 主通利結毒)이 군약이라 양명 실열 변비를 사하하는 데 초점이 있고, "
            "후박삼물탕은 후박(16g, 4배 증량! 主治 胸腹脹滿)과 지실(10g)이 군약이라 장마비성 복만·기체 통증을 먼저 뚫어 통변시킵니다."
        ),
        "bio_mech": (
            "후박 4→16g(4배), 지실 6→10g 증량으로 바이페닐 리그난(Honokiol/Magnolol → SIRT3·PPARG·항-RELA)과 플라바논(Naringin/Synephrine → 장운동·부티르산 축)의 "
            "점유율이 안트라퀴논(Emodin/Rhein) 대비 크게 역전되어 사하 자극보다 장관 운동·점막 항산화 조율이 우세해집니다."
        ),
    },
    ("SH072_Sayeok_Tang", "SH074_Tongmaek_Sayeok_Tang"): {
        "headline": "사역탕 → 통맥사역탕: 동일 3미에서 건강만 3g → 6g 배량하여 음성격양(陰盛格陽)·맥미욕절을 파음회양",
        "kmd_fangyi": (
            "감초4·포부자3은 그대로 두고 건강(《약징》 主治 結滯水毒)만 3g에서 6g으로 2배 증량합니다. "
            "속은 극도로 차가운데 겉으로 가짜 열이 뜨는 리한외열·맥미욕절 위기에서 중초 온양 추진력을 배가해 끊어지려는 맥을 다시 잇습니다."
        ),
        "bio_mech": (
            "건강 2배 증량으로 6-Gingerol의 Hill 점유율이 상승하여 부자 Higenamine(ADRB2/NOS3 심박출·혈관확장)과 결합할 때 "
            "TRPV1 내장혈관 감각신경 조율 및 RELA/PTGS2 억제 시너지가 증폭됩니다."
        ),
    },
    ("SH072_Sayeok_Tang", "SH077_Baektong_Tang"): {
        "headline": "사역탕 ↔ 백통탕: 감초(-4g)를 빼고 총백(+4g)을 넣어 완급 지체 없이 상하 양기를 직통(破陰通陽)",
        "kmd_fangyi": (
            "감초는 급박을 늦추는 장점이 있으나 초응급 소음 하리·궐역에서는 약세를 완만하게 만듭니다. "
            "백통탕은 감초를 빼고 매운 총백 4g을 투입해 부자·건강의 온양 약력을 막힌 상하 혈맥으로 즉시 관통시킵니다."
        ),
        "bio_mech": (
            "감초 배당체 제거와 총백 Allicin/Quercetin 투입으로 장강 내독소(TLR4) 차단과 혈관내피 신속 관류 신호가 직결됩니다."
        ),
    },
    ("SH068_Oryeong_San_SH", "SH069_Jeoryeong_Tang"): {
        "headline": "오령산 ↔ 저령탕: 백출·계지를 빼고 활석·아교를 넣어 '양허 기화불리 수역'에서 '음허 수열호결 혈뇨·불면'으로 전환",
        "kmd_fangyi": (
            "두 처방 모두 택사·저령·복령 3미 이수약을 공유하지만 병태가 정반대입니다. "
            "오령산(택사10 저령6 백출6 복령6 계지4)은 온양화기하는 계지·백출로 표리 수분 기화를 열어 수역·설사·부종을 다스리고, "
            "저령탕(저령6 복령6 택사6 활석6 아교6)은 온조한 계지·백출을 빼고 청열이뇨하는 활석과 자음지혈하는 아교(《약징 속편》 主治 諸血證, 兼治 心煩不得眠)를 넣어 음허열결 방광염·혈뇨·심번불면을 치료합니다."
        ),
        "bio_mech": (
            "계지(Cinnamaldehyde)·백출(Atractylenolide) 제거로 온성 혈관확장 축이 빠지는 대신, 아교 생리활성 콜라겐 펩타이드(MUC2 상피 점액 수복)와 활석(AQP2 이뇨 보조)이 결합하여 "
            "신장-요로(Kidney_Renal_Fluid) 이수 기능은 유지하면서 요로·장 상피 재생 프로파일로 재편됩니다."
        ),
    },
    ("SH001_Gyeji_Tang", "SH031_Siho_Gyeji_Tang"): {
        "headline": "[계지탕 ∩ 시호탕 교차 합방] 계지탕 + 소시호탕 각 반량 → 시호계지탕: 태양 표증(지절번통)과 소양 반표반리(심하계급) 동시 화해",
        "kmd_fangyi": (
            "상한 6~7일에 발열·미오한·지절번통(태양 계지탕증)이 아직 남아 있는데 구토·심하지구(소양 소시호탕증)가 함께 나타나는 태양·소양 병병(倂病)의 대표 교차 합방입니다. "
            "계지탕(영위 조화·충역 완해)과 소시호탕(흉협 담열 화해)이 절반씩 중첩되어 두 군집 경계의 핵심 가교 역할을 합니다."
        ),
        "bio_mech": (
            "계지탕의 혈관내피·감각신경 조율 축(Cinnamaldehyde·Paeoniflorin → TRPA1/NOS3)과 소시호탕의 간담도·면역 염증 조절 축(Saikosaponin·Baicalin → NR1H4/TLR4/STAT3)이 "
            "단일 처방 안에서 결합하여 표초 말초혈관과 간-장-면역 축을 동시 공표적화합니다."
        ),
    },
    ("SH001_Gyeji_Tang", "SH011_Gyeji_Mahwang_Gakban_Tang"): {
        "headline": "[계지탕 ∩ 마황탕 교차 합방] 계지탕 + 마황탕 반량 합방 → 계마각반탕: 표울 소한(小汗)으로 신양(身痒)·면열색적을 경청 발산",
        "kmd_fangyi": (
            "태양병이 오래되어 땀을 제대로 내지 못해 사기가 표피에 얕게 울체(면색적·몸 가려움 身必痒)되었을 때, "
            "마황탕 단독은 발한이 너무 준열하고 계지탕 단독은 개표력이 부족하므로 두 군집 원방을 소량씩 반반 합방해 경미하게 울열을 풀어냅니다."
        ),
        "bio_mech": (
            "Ephedrine/Amygdalin(마황탕 ADRB2 기관지·한선 개방 축)과 Cinnamaldehyde/Paeoniflorin(계지탕 미세혈류·Treg 완충 축)이 절반 용량(Hill φ_dose 중등도 구간)에서 결합해 "
            "과도한 교감신경 흥분 없이 말초 피부 미세순환과 항소양·항염 균형을 달성합니다."
        ),
    },
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE04_Yeolda_Hanso_Tang"): {
        "headline": "[사상·태음인] 갈근해기탕 → 열다한소탕: 나복자(+4g)·길경(+4g) 가미로 간열 해기에 폐원 호산지기(呼散之氣) 개규를 결합",
        "kmd_fangyi": (
            "동의수세보원 태음인 간수열리열병의 핵심 진화 단계입니다. 갈근해기탕(갈근16 황금8 강활4 백지4 승마4)이 간열 상충 두통·항배강을 먼저 풀고, "
            "여기에 나복자 4g(하기소식)과 길경 4g(개제폐기)을 더한 열다한소탕은 태음인의 약한 호산지기(폐·피부 발산력)를 열어 속열을 밖으로 흩어냅니다."
        ),
        "bio_mech": (
            "나복자의 고생체이용률 이소티오시아네이트 Sulforaphene(초강력 NFE2L2/NRF2 항산화 마스터 활성화)과 길경 Platycodin D(TLR4 억제·MUC2 보호)가 추가되어, "
            "기존 갈근(Puerarin/Daidzein)·황금(Baicalein)의 간-장 항염 축 위에 강력한 전신 항산화 해독망이 덧입혀집니다."
        ),
    },
    ("SS_TE04_Yeolda_Hanso_Tang", "SS_TE25_Cheongpye_Sagan_Tang"): {
        "headline": "[사상·태음인] 열다한소탕 → 청폐사간탕: 대황(+4g) 1미 추가로 간열·대장조결 및 급성 뇌심혈관 염증을 통리 사하",
        "kmd_fangyi": (
            "열다한소탕 7미에 대황 4g만 더하면 청폐사간탕이 됩니다. 간열이 대장 조결(변비)로 굳어지거나 중풍·대사열독이 급박할 때 "
            "폐기를 열어 위로 흩는(길경·갈근·승마) 동시에 대황으로 아래 대장 열독을 뽑아내는 상하 분소(上下分消) 구조입니다."
        ),
        "bio_mech": (
            "대황 4g 추가로 안트라퀴논 Emodin·Rhein이 유입되어 P2RX7–NLRP3 인플라마좀, STAT3 및 TGFB1 섬유화 억제 경로가 새로 열리며, "
            "장강 내독소 배출과 간-뇌혈관 염증 역전 점수가 동반 상승합니다."
        ),
    },
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE16_Handa_Yeolso_Tang"): {
        "headline": "[사상·태음인] 태음조위탕 → 한다열소탕: 건율(-12g)을 빼고 행인(+4g)을 넣어 보익수렴에서 온폐강기·한설 제어로 전환",
        "kmd_fangyi": (
            "태음조위탕(의이인12 건율12 나복자8 오미자4 맥문동4 석창포4 길경4 마황4)에서 달고 수렴 보위하는 건율(밤) 12g을 빼고 "
            "행인 4g을 넣으면 한다열소탕이 되어, 위완 한습 정체와 폐기 불선으로 인한 한설(냉설사)·해수를 경쾌하게 소통시킵니다."
        ),
        "bio_mech": (
            "건율(Epicatechin + 고함량 전분 다당) 제거와 행인(Amygdalin + Ferulic acid) 투입으로 과도한 당류 발효 부하를 줄이고 호흡기·장 점막 미생물 균형을 재조율합니다."
        ),
    },
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE02_Jowi_Seungcheong_Tang"): {
        "headline": "[사상·태음인] 태음조위탕 → 조위승청탕: 원지·산조인·용안육 가미 + 마황·나복자 감량으로 심비 안신·뇌신경 보호 강화",
        "kmd_fangyi": (
            "태음조위탕의 위완 조리 골격은 유지하되 소모성인 나복자(8→6g)·마황(4→3g)을 줄이고 원지4·산조인4·용안육6을 더해, "
            "대사 비만·식후비만 처방에서 심계·불면·건망·자율신경 피로를 다스리는 승청안신(升清安神) 처방으로 확장합니다."
        ),
        "bio_mech": (
            "마황 Ephedrine(ADRB2 교감 자극) 비중을 낮추고 산조인 Jujuboside A·용안육 Epicatechin을 보강하여 뇌-자율신경(Brain_Neuro_Vagal) 항산화·신경안정 귀경을 높입니다."
        ),
    },
    ("Yukmi_Jihwang_Tang", "SS_SY04_Hyeongbang_Jihwang_Tang"): {
        "headline": "[사상·소양인] 육미지황탕 → 형방지황탕: 산약·목단피를 빼고 형개·방풍·강활·독활·차전자를 넣어 소양인 망음(亡陰) 설사를 구제",
        "kmd_fangyi": (
            "이제마 선생이 고방 육미지황탕을 소양인 체질 병리에 맞게 재창조한 대표 변방입니다. "
            "비위를 둔하게 하는 산약과 혈분약 목단피를 빼고, 숙지황·산수유·복령·택사로 신음(腎陰)을 지키는 동시에 "
            "강활·독활·형개·방풍 4미로 표양을 끌어올리고 차전자(삼습지사)로 설사를 굳혀 소양인 신한복통 망음설사를 치료합니다."
        ),
        "bio_mech": (
            "차전자(Acteoside/Luteolin + 점액 다당)와 강활·독활(Osthole/Imperatorin → PPARG 활성·TNF/NOS2 억제), 형개(Hesperidin)가 결합하여 "
            "육미지황탕의 신장 보음 축(Kidney_Renal_Fluid) 위에 장벽 밀폐(Colon_Mucosal_Barrier)와 전신 항염 해표 축이 입체적으로 추가됩니다."
        ),
    },
    ("SS_SY10_Hyeongbang_Dojeok_San", "SS_SY18_Dojeok_Ganggi_Tang"): {
        "headline": "[사상·소양인] 형방도적산 → 도적강기탕: 복령(+6g)·택사(+6g) 추가 및 목통(6→8g) 증량으로 흉격열을 신·방광 이수로 직결 배출",
        "kmd_fangyi": (
            "형방도적산이 상중초 흉격 번열과 두통을 식혀 준다면, 도적강기탕은 여기에 소양인 하초 방광 이수약인 복령 6g·택사 6g을 더하고 목통을 8g으로 늘려 "
            "상초에 갇힌 열독과 수습을 소변 길로 시원하게 끌어내리는(降氣利水) 표리 관통 처방입니다."
        ),
        "bio_mech": (
            "복령(Pachymic acid → AQP2/PLA2G4A 억제 + 다당류 부티르산 증식)과 택사(Alisol B 23-acetate → FXR/LDLR 활성화) 추가로 "
            "신장 수분·전해질 및 간-대사 핵수용체 경로 점유율이 대폭 상승합니다."
        ),
    },
    ("SS_SE04_Hwanggi_Gyeji_Tang", "SS_SE01_Hwanggi_Gyeji_Buja_Tang"): {
        "headline": "[사상·소음인] 황기계지탕 → 황기계지부자탕: 백하수오(-4g)를 빼고 포부자(+6g)를 투입해 울광초증에서 망양(亡陽) 탈한 구급으로 전환",
        "kmd_fangyi": (
            "소음인 표병에서 땀이 새어 나와 양기가 빠져나가는 망양증으로 진행할 때, 평온한 보익약 백하수오를 빼고 대열 회양약 포부자 6g과 구자감초를 투입해 "
            "황기·계지와 함께 식어가는 표리 양기를 긴급 고표(固表)합니다."
        ),
        "bio_mech": (
            "포부자 6g 투입으로 Higenamine(ADRB2 강심·말초순환 및 NOS3 내피 활성, NLRP3 억제)이 전신 혈중 축에 강력 가세하여 심혈관·자율신경 온양 프로파일이 급상승합니다."
        ),
    },
    ("Bojung_Ikgi_Tang", "SS_SE14_Soeumin_Bojung_Ikgi_Tang"): {
        "headline": "[고전 ↔ 사상·소음인] 보중익기탕 → 소음인 보중익기탕: 시호·승마를 배제하고 곽향(+3g)·소엽(+3g)으로 치환한 체질 약리 전환",
        "kmd_fangyi": (
            "이동원의 보중익기탕은 시호·승마로 양기를 끌어올리지만, 이제마 선생은 시호·승마의 서늘한 발산성이 소음인의 비위 양기를 오히려 손상시킬 수 있음을 간파하고 "
            "이를 빼는 대신 방향화습·온중행기하는 곽향 3g과 소엽 3g을 배오하여 소음인 맞춤형 승양익기법을 완성했습니다."
        ),
        "bio_mech": (
            "시호(Saikosaponin)·승마 제거 후 곽향(Patchouli alcohol → 상피 치밀이음부 TJP1/ZO-1 직접 복구 및 RELA 억제)과 소엽(Rosmarinic acid/Luteolin)이 유입되어 "
            "간담도 자극 없이 위장 상피 장벽 밀폐능과 미생물 인돌-AHR 항상성을 정밀 강화합니다."
        ),
    },
    ("WB_TB002", "WB_TB003"): {
        "headline": "[온병조변·상초위분] 은교산 ↔ 상국음: 금은화·우방자·형개·향시의 '신량해표·청열해독'에서 상엽·국화·행인의 '청폐선강·지해'로 초점 이동",
        "kmd_fangyi": (
            "오국통 《온병조변》에서 은교산은 '신량평제(辛涼平劑)'로 풍온 초기 위분 울열·발열·인통을 투표해독하는 반면, "
            "상국음은 '신량경제(辛涼輕劑)'로 표열은 가볍고 폐락 해수가 주증일 때 상엽·국화·행인을 중심으로 폐기를 부드럽게 선강시킵니다."
        ),
        "bio_mech": (
            "은교산의 Arctigenin(우방자 → STAT3/NLRP3 강력 억제) 및 Chlorogenic acid 고함량 해독 축에서, "
            "상국음의 1-Deoxynojirimycin(상엽)·3,5-Dicaffeoylquinic acid(국화)·Amygdalin(행인) 기관지 점막 보호 및 AMPK 항염 축으로 전이됩니다."
        ),
    },
    ("WB_TB056", "WB_TB065"): {
        "headline": "[온병조변·자음통부] 증액탕 → 증액승기탕: 현삼·맥문동·생지황 '증수행주(增水行舟)' 기질 위에 대황·망초를 얹어 음허열결 조시를 통하",
        "kmd_fangyi": (
            "양명 온병에서 진액이 말라 배가 좌초된 상태에서는 승기탕만 쓰면 통변되지 않고 음액만 더 고갈됩니다. "
            "증액탕 3미로 장관 진액을 먼저 채운 뒤 대황·망초를 결합한 증액승기탕은 온병학 자음공하법의 정수를 보여줍니다."
        ),
        "bio_mech": (
            "Harpagoside/Catalpol/Acteoside 및 맥문동 다당류의 점막 수복·프리바이오틱 장벽 보호 위에 Emodin/Rhein(P2RX7-NLRP3 차단)과 삼투성 수분 유입이 결합됩니다."
        ),
    },
    ("WB_TB026", "WB_TB148"): {
        "headline": "[온병 위기영혈] 청영탕 → 서각지황탕: 금은화·연교·죽엽 '투열전기(透熱轉氣)'를 거두고 백작약/적작약·목단피 고농도 '량혈산어(涼血散瘀)'로 전환",
        "kmd_fangyi": (
            "영분증(청영탕)에서는 아직 열을 기분으로 되돌려 내보낼(透熱轉氣: 은화·연교·죽엽) 여지가 있으나, "
            "혈분증(서각지황탕)에 이르면 출혈과 어열이 이미 형성되었으므로 작약·목단피를 중용하여 량혈과 산어를 동시에 수행해 열입혈분 어혈화를 막습니다."
        ),
        "bio_mech": (
            "작약·목단피(Paeonol·Gallic acid·Paeoniflorin) 유입으로 혈관내피 ICAM1·PTGS2 염증 유착 및 미세혈전 억제 신호가 혈관내피 축(Vascular_Endothelium)에서 급상승합니다."
        ),
    },
    ("WB_TB138", "WB_TB145"): {
        "headline": "[온병조변·하초복맥] 가감복맥탕 → 삼갑복맥탕: 자감초·생지황·백작약·맥문동·아교 자음 기질 위에 모려·별갑·귀판 3갑(三甲)을 순차 적층해 열심궐심·허풍내동을 진잠",
        "kmd_fangyi": (
            "오국통 《온병조변·하초편》 자음식풍법의 핵심 계보입니다. 가감복맥탕 6미가 하초 간신 진음을 복구한 뒤, "
            "모려를 더하면 일갑복맥탕, 별갑을 더하면 이갑복맥탕, 귀판까지 3갑을 모두 갖추면 삼갑복맥탕이 되어 진음 고갈로 손가락이 떨리고 심중대동하는 허풍내동을 잠재웁니다."
        ),
        "bio_mech": (
            "생지황·백작약·맥문동(Catalpol·Paeoniflorin·다당류)의 점막·신경항산화 축 위에 모려·별갑·귀판 유래 생리활성 콜라겐 펩타이드와 미네랄 보조인자가 결합하여 "
            "자율신경 흥분(Brain_Neuro_Vagal) 안정화 및 상피·내피 복구 프로파일이 단계적으로 증폭됩니다."
        ),
    },
    ("WB_TB145", "WB_TB147"): {
        "headline": "[온병조변·정풍주] 삼갑복맥탕 → 대정풍주: 계자황(+1.5g)·오미자(+2.3g) 추가로 삼갑 잠양에 산수렴음(酸收斂陰)·혈육유정 진액 봉합을 완성",
        "kmd_fangyi": (
            "삼갑복맥탕의 자음잠양 골격에 계자황과 오미자를 더하고 전체 약량을 허탈 환자가 감당할 수 있도록 세밀히 감량 조율한 처방이 대정풍주입니다. "
            "열사구기(熱邪久羈)로 진음이 마르고 맥기허약·시시욕탈하는 말기 허풍을 거두어 봉합합니다."
        ),
        "bio_mech": (
            "오미자 Schisandrin A(NFE2L2/SIRT1 신경·간세포 보호)가 삼갑복맥탕 기질에 합류하면서 과도한 용량 부하를 낮추고 신경보호·항산화 수렴 효율을 높입니다."
        ),
    },
    ("WB_JW069", "WB_TB096"): {
        "headline": "[온병·정기산 가감] 곽향정기산 → 일가감정기산: 표발산약(소엽·백지·길경·감초)을 덜고 행인·인진호·신곡·맥아를 넣어 삼초 기분 습열 분소로 전환",
        "kmd_fangyi": (
            "오국통은 고방 곽향정기산의 백지·소엽·자감초가 습온병에서는 표기를 지나치게 흩거나 중초 습열을 감완(甘緩) 정체시킨다고 보고, "
            "《온병조변·중초편》에서 곽향·후박·진피·복령·대복피 핵심만 남긴 뒤 일가감~오가감정기산 5단계 변방을 설계했습니다. 일가감정기산은 행인·인진·신곡으로 삼초 기기를 열고 습체 담열을 나눕니다."
        ),
        "bio_mech": (
            "감초 제거로 습열 체류 완충이 줄어들고 인진호(Scoparone/Chlorogenic acid → NR1H4·담즙배설)와 행인·산사·신곡 플라보노이드가 유입되어 간담도-장관(Liver_Hepatobiliary · Colon_Mucosal_Barrier) 대사 소통이 강화됩니다."
        ),
    },
    ("WB_YL01", "WB_YLS01"): {
        "headline": "[온역 막원 ↔ 승강해독] 달원음 ↔ 승강산: 빈랑·후박·초과의 '막원 파결(開達膜原)'에서 백강잠·선퇴·강황·대황의 '표리삼초 승청강탁(升清降濁)'으로 전환",
        "kmd_fangyi": (
            "오유성 《온역론》 달원음이 반표반리 막원에 숨은 습열예탁을 빈랑·초과·후박으로 쪼개어 끌어낸다면, "
            "양율산 《상한온역조변》 승강산은 백강잠·선퇴로 청양을 위로 올리고 강황·대황으로 울화탁독을 아래로 사하하여 온역 삼초 기기울폐를 위아래로 관통시킵니다."
        ),
        "bio_mech": (
            "Arecoline/Magnolol·Honokiol(장관 운동·막원 항염) 중심에서 Curcumin(강황)+Emodin(대황)+N-Acetyldopamine(선퇴)의 강력한 NF-κB/NLRP3/STAT3 다중 염증 폭풍 차단 축으로 전환됩니다."
        ),
    },
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_02_Nizhuan_Changhua"): {
        "headline": "[현대전문임상·이전규 탁독론] 화탁해독기본방 → 역전장화방: 삼릉·아출·현호색·지룡·인삼 가미로 단순 위습열탁독에서 위암전병변(장상피화생) 미세환경 역전으로 심화",
        "kmd_fangyi": (
            "이전규 대사의 탁독론에서 초기 만성위염은 곽향·패란·황련·백화사설초로 기분 습탁독을 화탁해독하지만, "
            "장상피화생(IM)·이형증생 단계에서는 탁독이 위락 혈분에 고착되므로 삼릉·현호색·삼칠·지룡으로 파어통락하고 인삼으로 정기를 북돋아 점막 재분화를 유도합니다."
        ),
        "bio_mech": (
            "Apigenin/Scutellarin(반지련 → STAT3/CDK9 억제) + Tetrahydropalmatine/Notoginsenoside R1(내피 eNOS 및 P2RX7 염증 차단) 결합으로 점막 이형성 증식 신호 역전 폭이 커집니다."
        ),
    },
    ("GD06_ZhangDaning_01_Bushen_Huoxue", "GD06_ZhangDaning_02_Shenshuai_Paidu"): {
        "headline": "[현대전문임상·장대녕 신허혈어론] 보신활혈기본방 → 신쇠배독탕: 숙지황·산수유 자보약을 덜고 대황·토복령·동충하초를 투입해 만성신부전 요독 배설로 전환",
        "kmd_fangyi": (
            "장대녕 대사의 보신활혈법에서 CKD 초기(보신활혈기본방)는 보신익정과 활혈화어를 병행하나, "
            "CKD 3~4기 질소혈증(신쇠배독탕)에 진입하면 자니한 숙지황을 빼고 대황·토복령·반하·진피로 장관-신장 축의 습탁요독을 통부설탁하면서 황기30g·동충하초·단삼으로 사구체 잔여 기능을 지킵니다."
        ),
        "bio_mech": (
            "Cordycepin(동충하초 ADORA2A/AMPK·항-TGFB1 섬유화 억제) + Astilbin(토복령 장내 부티르산·요산/탁독 배설) + Emodin 장관 요독소 차단 축이 결합되어 신장-장 축 귀경 특이도가 상승합니다."
        ),
    },
}


# ==============================================================================
# 2. Explicit Classical Lineage Edges (Parent -> Child)
# ==============================================================================
CURATED_LINEAGE_EDGES: List[Tuple[str, str, str]] = [
    # --- 상한금궤: 1. 계지탕 · 건중 · 황기 대계보 ---
    ("SH001_Gyeji_Tang", "SH004_Gyeji_Geo_Jakyak_Tang", "-작약6 (흉만 해방)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SH005_Gyeji_Geo_Jakyak_Ga_Buja_Tang", "+포부자3 (흉양허)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P1_Gyeji_Geo_Jakyak_Ga_Yeongchul_Tang", "+복령6·백출6"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P1_Gyeji_Geo_Jakyak_Ga_Johyeop_Tang", "+조각4"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SH015_Gyeji_Geo_Jakyak_Ga_Chokchil_Moryeo_Yonggol_Gunyeok_Tang", "+모려10·용골8·촉칠6"),
    ("SH001_Gyeji_Tang", "SH007_Gyeji_Gamcho_Tang", "-작약·생강·대조, 계지6→8"),
    ("SH007_Gyeji_Gamcho_Tang", "SH016_Gyeji_Gamcho_Yonggol_Moryeo_Tang", "계지8→2, +용골4·모려4"),
    ("SH001_Gyeji_Tang", "SH003_Gyeji_Ga_Gye_Tang", "계지 6→10g 증량 (분돈)"),
    ("SH001_Gyeji_Tang", "SH018_Gyeji_Ga_Jakyak_Tang", "작약 6→12g 배량 (복통)"),
    ("SH018_Gyeji_Ga_Jakyak_Tang", "SH019_Gyeji_Ga_Daehwang_Tang", "+대황2 (대실통)"),
    ("SH018_Gyeji_Ga_Jakyak_Tang", "SH008_Sogeonjung_Tang", "+교이36, 감초4→6"),
    ("SH008_Sogeonjung_Tang", "SJ_P7_Hwanggi_Geonjung_Tang", "+황기4.5 (허로자한)"),
    ("SJ_P7_Hwanggi_Geonjung_Tang", "SJ_P7_Hwanggi_Geonjung_Ga_Banha_Tang", "+반하6"),
    ("SJ_P7_Hwanggi_Geonjung_Tang", "SJ_P7_Hwanggi_Geonjung_Ga_Saenggang_Tang", "생강 6→10.5g"),
    ("SJ_P7_Hwanggi_Geonjung_Tang", "SJ_P7_Hwanggi_Geonjung_Geodaejo_Ga_Bokryeong_Tang", "-대조 +복령5.5"),
    ("SH018_Gyeji_Ga_Jakyak_Tang", "SJ_P2_Danggwi_Geonjung_Tang", "+당귀8 (혈허복통)"),
    ("SJ_P2_Danggwi_Geonjung_Tang", "SJ_P2_Danggwi_Geonjung_Ga_Gyoi_Tang", "+교이32"),
    ("SJ_P2_Danggwi_Geonjung_Tang", "SJ_P2_Danggwi_Geonjung_Ga_Jihwang_Agyo_Tang", "+생지황12·아교4"),
    ("SH001_Gyeji_Tang", "SJ_P1_Gyeji_Ga_Hwanggi_Tang", "+황기4 (황한·기표수)"),
    ("SJ_P1_Gyeji_Ga_Hwanggi_Tang", "SJ_P7_Hwanggi_Gyeji_Omul_Tang", "-감초4, 생강6→12·황기4→6 (혈비)"),
    ("SJ_P7_Hwanggi_Gyeji_Omul_Tang", "SJ_P2_Gijak_Gyeju_Tang", "-생강·대조, 황기10+고주"),
    ("SH001_Gyeji_Tang", "SH002_Gyeji_Ga_Buja_Tang", "+포부자3 (누풍)"),
    ("SH002_Gyeji_Ga_Buja_Tang", "SH088_Gyeji_Buja_Tang", "-작약6, 부자7.5·계지8"),
    ("SH088_Gyeji_Buja_Tang", "SH089_Baekchul_Buja_Tang", "-계지8 +백출8"),
    ("SH089_Baekchul_Buja_Tang", "SH087_Gamcho_Buja_Tang", "-생강·대조 +계지8"),
    ("SH001_Gyeji_Tang", "SH006_Gyeji_Ga_Hubak_Haengja_Tang", "+후박4·행인4 (천해)"),
    ("SH001_Gyeji_Tang", "SJ_P1_Gyeji_Ga_Yonggol_Moryeo_Tang", "+용골6·모려6 (실정동계)"),
    ("SH001_Gyeji_Tang", "SH009_Gyeji_Singa_Tang", "작약·생강6→8 +인삼6"),
    ("SH001_Gyeji_Tang", "SH014_Gyeji_Geo_Gye_Ga_Bokryeong_Baekchul_Tang", "-계지6 +복령6·백출6"),
    ("SH001_Gyeji_Tang", "SJ_P2_Gwaru_Gyeji_Tang", "+과루근4 (유경)"),
    ("SH001_Gyeji_Tang", "SJ_P5_Odu_Gyeji_Tang", "+오두7.5·밀16 (한산)"),
    ("SH001_Gyeji_Tang", "SH081_Danggwi_Sayeok_Tang", "-생강 +당귀6·세신6·목통4"),
    ("SH081_Danggwi_Sayeok_Tang", "SH082_Danggwi_Sayeok_Ga_Osuyu_Saenggang_Tang", "+생강16·오수유4"),
    ("SH001_Gyeji_Tang", "SH094_Jakyak_Gamcho_Tang_SH", "작약8·감초8 핵심약대"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SH091_Jakyak_Gamcho_Buja_Tang", "+포부자3"),
    ("SH001_Gyeji_Tang", "SH017_Gyeji_Ga_Galgeun_Tang", "+갈근8 (유한 항배강)"),
    ("SH017_Gyeji_Ga_Galgeun_Tang", "SH026_Galgeun_Tang", "+마황6, 계지·작약6→4 (무한)"),
    ("SH026_Galgeun_Tang", "SH027_Galgeun_Ga_Banha_Tang", "+반하12 (구토)"),
    ("SH026_Galgeun_Tang", "SH028_Galgeun_Hwanggeum_Hwangnyeon_Tang_SH", "갈근16 +황련6·황금6 (협열하리)"),
    ("SH001_Gyeji_Tang", "SH011_Gyeji_Mahwang_Gakban_Tang", "+마황탕 등분 합방"),
    ("SH011_Gyeji_Mahwang_Gakban_Tang", "SH012_Gyeji_I_Mahwang_Il_Tang", "계지2:마황1 감량비"),
    ("SH001_Gyeji_Tang", "SH013_Gyeji_I_Wolbi_Il_Tang", "+마황4·석고5.4 (표울내열)"),

    # --- 상한금궤: 2. 마황 · 청룡 · 월비 계보 ---
    ("SH020_Mahwang_Tang", "SJ_P7_Hwanhon_Tang", "-계지5"),
    ("SH020_Mahwang_Tang", "SJ_P1_Gamcho_Mahwang_Tang", "-행인6·계지5, 마황8"),
    ("SH020_Mahwang_Tang", "SJ_P3_Mahwang_Gachul_Tang", "+백출8 (습가신번동)"),
    ("SH020_Mahwang_Tang", "SH021_Mahwang_Haengin_Gamcho_Seokgo_Tang", "-계지5 +석고16 (폐열천해)"),
    ("SH021_Mahwang_Haengin_Gamcho_Seokgo_Tang", "SJ_P3_Munhap_Tang", "+문합10·생강6·대조8"),
    ("SH020_Mahwang_Tang", "SJ_P3_Mahaeng_Uigam_Tang", "-계지5 +의이인16 (풍습)"),
    ("SH020_Mahwang_Tang", "SH022_Daecheongryong_Tang", "마황6→12 +석고16·생강·대조"),
    ("SH020_Mahwang_Tang", "SJ_P5_Wolbi_Tang", "-행인·계지 +석고16·생강·대조"),
    ("SJ_P5_Wolbi_Tang", "SJ_P5_Wolbi_Ga_Chul_Tang", "+백출8 (피수부종)"),
    ("SJ_P5_Wolbi_Tang", "SJ_P5_Wolbi_Ga_Banha_Tang", "+반하12 (폐창천식)"),
    ("SH020_Mahwang_Tang", "SH023_Socheongryong_Tang", "-행인 +반하12·세신·건강·오미·작약"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Socheongryong_Ga_Seokgo_Tang", "+석고4 (번조울열)"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Socheongryong_Geobanha_Ga_Gwarugeun_Tang", "-반하12 +과루근6 (구갈)"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Socheongryong_Geoma_Ga_Bokryeong_Tang", "-마황6 +복령8"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Socheongryong_Geoma_Ga_Haengin_Tang", "-마황6 +행인6"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Socheongryong_Geoma_Buja_Tang", "-마황6 +포부자2.5"),
    ("SH023_Socheongryong_Tang", "SJ_P4_Sagan_Mahwang_Tang", "-계지·작약·감초 +사간6·생강·대조"),
    ("SH023_Socheongryong_Tang", "SJ_P7_Hubak_Mahwang_Tang", "+소맥32·석고16·후박10·행인6"),
    ("SH020_Mahwang_Tang", "SH024_Mahwang_Seshin_Buja_Tang", "마황4 +세신4·포부자2.5 (소음표한)"),
    ("SH024_Mahwang_Seshin_Buja_Tang", "SH025_Mahwang_Buja_Gamcho_Tang", "-세신4 +감초4"),
    ("SH024_Mahwang_Seshin_Buja_Tang", "SJ_P1_Gyegang_Jocho_Hwangsinbu_Tang", "+계지6·생강6·대조8·감초4"),

    # --- 상한금궤: 3. 시호탕 · 사역산 계보 ---
    ("SH029_Sosiho_Tang_SH", "SH030_Daesiho_Tang", "-인삼·감초 +지실8·작약6·대황2"),
    ("SH030_Daesiho_Tang", "SJ_P2_Daesiho_Ga_Mangcho_Tang", "+망초12, 시호12→16"),
    ("SH029_Sosiho_Tang_SH", "SH034_Siho_Ga_Mangcho_Tang", "+망초9"),
    ("SH029_Sosiho_Tang_SH", "SH031_Siho_Gyeji_Tang", "+계지6·작약6 (태양소양 병병)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siryeong_Tang", "+오령산 5미 합방"),
    ("SH029_Sosiho_Tang_SH", "SH032_Siho_Ga_Yonggol_Moryeo_Tang", "-감초 +계지·복령·용골·모려·대황"),
    ("SH029_Sosiho_Tang_SH", "SH033_Siho_Gyeji_Geongang_Tang", "-반하·인삼·생강·대조 +과루근8·계지6·건강4·모려4"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geohwanggeum_Ga_Jakyak_Tang", "-황금6 +작약6 (복중통)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geohwanggeum_Ga_Bokryeong_Tang", "-황금6 +복령8 (소변불리)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geosam_Ga_Gyeji_Tang", "-인삼6 +계지6 (표증잔류)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geobanha_Ga_Insam_Gwarugeun_Tang", "-반하12, 인삼9+과루근8 (구갈)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geobanha_Insam_Ga_Gwarusil_Tang", "-반하·인삼 +과루실7.5 (흉통)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geodaejo_Ga_Moryeo_Tang", "-대조8 +모려8 (협하비견)"),
    ("SH029_Sosiho_Tang_SH", "SJ_P5_Siho_Geosamgangjo_Ga_Omi_Geongang_Tang", "-인삼·생강·대조 +오미자6·건강4 (해수)"),
    ("SH029_Sosiho_Tang_SH", "SH080_Sayeok_San", "시호·지실·작약·감초 4미 기기소통"),
    ("SH080_Sayeok_San", "SJ_P4_Sayeok_Ga_Gyeji_San", "+계지4.5"),
    ("SH080_Sayeok_San", "SJ_P4_Sayeok_Ga_Bokryeong_San", "+복령4.5"),
    ("SH080_Sayeok_San", "SJ_P4_Sayeok_Ga_Buja_San", "+포부자3"),
    ("SH080_Sayeok_San", "SJ_P4_Sayeok_Ga_Omi_Geongang_San", "+오미자4.5·건강4.5"),
    ("SH080_Sayeok_San", "SJ_P4_Sayeok_Ga_Haebaek_San", "+해백9 (설리하중)"),
    ("SH080_Sayeok_San", "SJ_P6_Jisil_Jakyak_San", "-시호·감초 (지실6·작약6)"),

    # --- 상한금궤: 4. 사심탕 · 황련 · 황금 계보 ---
    ("SH057_Banha_Sasim_Tang_SH", "SH055_Saenggang_Sasim_Tang", "+생강8, 건강6→4 (수기비)"),
    ("SH057_Banha_Sasim_Tang_SH", "SH056_Gamcho_Sasim_Tang", "-인삼6, 감초6→8 (위허급박)"),
    ("SH057_Banha_Sasim_Tang_SH", "SH058_Hwangnyeon_Tang", "-황금6 +계지6, 황련4→6 (복통욕토)"),
    ("SH057_Banha_Sasim_Tang_SH", "SJ_P5_Yukmul_Hwanggeum_Tang", "-황련·감초 +계지4"),
    ("SH057_Banha_Sasim_Tang_SH", "SH061_Geongang_Hwangnyeon_Hwanggeum_Insam_Tang", "-반하·대조·감초 (식입즉토)"),
    ("SH057_Banha_Sasim_Tang_SH", "SH108_Omae_Hwan", "+오매·세신·촉초·당귀·부자·황백 (궐음구리)"),
    ("SH053_Daehwang_Hwangnyeon_Sasim_Tang", "SJ_P4_Samhwang_Sasim_Tang", "+황금3 (삼초실열)"),
    ("SJ_P4_Samhwang_Sasim_Tang", "SH054_Buja_Sasim_Tang", "+포부자3 (양허열비)"),
    ("SH059_Hwanggeum_Tang", "SH060_Hwanggeum_Ga_Banha_Saenggang_Tang", "+반하12·생강6 (하리겸구토)"),
    ("SH109_Baekduong_Tang", "SJ_P3_Baekduong_Ga_Agyo_Gamcho_Tang", "+감초4·아교4 (허약혈리)"),

    # --- 상한금궤: 5. 승기 · 함흉 · 대황 계보 ---
    ("SJ_P2_Daehwang_Gamcho_Tang", "SH044_Jowi_Seunggi_Tang", "+망초4 (조열변폐)"),
    ("SH044_Jowi_Seunggi_Tang", "SH045_Dohaek_Seunggi_Tang", "+도인4·계지4 (태양축혈)"),
    ("SH043_Soseunggi_Tang", "SH042_Daeseunggi_Tang", "+망초12, 후박4→16·지실6→10"),
    ("SH043_Soseunggi_Tang", "SJ_P7_Hubak_Sammul_Tang", "⇄약량역전: 후박4→16·지실6→10"),
    ("SJ_P7_Hubak_Sammul_Tang", "SJ_P7_Hubak_Chilmul_Tang", "+계지거작약탕 합방 (표리동병)"),
    ("SJ_P7_Hubak_Chilmul_Tang", "SJ_P7_Hubak_Chilmul_Geodaehwang_Tang", "-대황6, 생강10→15"),
    ("SJ_P7_Hubak_Chilmul_Tang", "SJ_P7_Hubak_Chilmul_Ga_Saenggang_Tang", "생강 10→15g 증량"),
    ("SJ_P7_Hubak_Chilmul_Tang", "SJ_P7_Hubak_Chilmul_Ga_Banha_Tang", "+반하12 (구토)"),
    ("SH043_Soseunggi_Tang", "SH052_Majain_Hwan", "+마자인10·행인6·작약4 (비약변비)"),
    ("SH049_Daehamhyung_Tang", "SH050_Daehamhyung_Hwan", "+행인6·정력5 (상초결흉)"),

    # --- 상한금궤: 6. 오령 · 저령 · 영계 이수 계보 ---
    ("SH068_Oryeong_San_SH", "SJ_P6_Injin_Oryeong_San", "+인진호32 (습열황달)"),
    ("SH068_Oryeong_San_SH", "SH069_Jeoryeong_Tang", "-백출·계지 +활석6·아교6 (음허수열)"),
    ("SH068_Oryeong_San_SH", "SJ_P4_Bokryeong_Taeksa_Tang", "-저령 +생강8·감초4, 복령16"),
    ("SH068_Oryeong_San_SH", "SJ_P6_Taeksa_Tang", "택사10·백출4 핵심약대 (모현)"),
    ("SH068_Oryeong_San_SH", "SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "-택사·저령 +감초4 (심하역만 현훈)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SH010_Bokryeong_Gyeji_Gamcho_Daejo_Tang", "-백출6 +대조11, 복령16 (제하계)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P5_Yeonggye_Migam_Tang", "-백출6 +오미자6 (기충해수)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P5_Yeonggang_Chulgam_Tang", "-계지6 +건강8 (신착요냉)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SH070_Bokryeong_Gamcho_Tang", "-백출6 +생강6 (위내정수)"),
    ("SJ_P5_Yeonggye_Migam_Tang", "SJ_P5_Yeonggam_Gangmisin_Tang", "-계지8 +건강6·세신6 (한음해만)"),
    ("SJ_P5_Yeonggam_Gangmisin_Tang", "SJ_P5_Yeonggam_Gangmisinha_Tang", "+반하12"),
    ("SJ_P5_Yeonggam_Gangmisinha_Tang", "SJ_P5_Yeonggam_Gangmisin_Hain_Tang", "+행인6"),
    ("SJ_P5_Yeonggam_Gangmisin_Hain_Tang", "SJ_P5_Yeonggam_Gangmisin_Hainhwang_Tang", "+대황4 (면열상충)"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SJ_P3_Banggi_Hwanggi_Ga_Gyeji_Tang", "+계지6"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SJ_P3_Banggi_Hwanggi_Ga_Mahwang_Tang", "+마황6"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SJ_P3_Banggi_Hwanggi_Ga_Jakyak_Tang", "+작약6"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SJ_P3_Banggi_Hwanggi_Ga_Seshin_Tang", "+지실(세신)6"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SJ_P3_Banggi_Bokryeong_Tang", "-백출·생강·대조 +복령12·계지6"),
    ("SJ_P3_Mokbanggi_Tang", "SJ_P3_Mokbanggi_Geo_Seokgo_Ga_Yeongcho_Tang", "-석고27 +복령8·망초8"),

    # --- 상한금궤: 7. 이중탕 계보 ---
    ("SH084_Ijung_Hwan", "SJ_P6_Ijung_Ga_Insam_Tang", "인삼 6→9g 증량 (심하허비)"),
    ("SH084_Ijung_Hwan", "SJ_P5_Ijung_Ga_Geongang_Tang", "건강 6→9g 증량 (중한복만)"),
    ("SH084_Ijung_Hwan", "SJ_P6_Ijung_Ga_Chul_Tang", "백출 6→9g 증량 (수습하리)"),
    ("SH084_Ijung_Hwan", "SJ_P5_Ijung_Ga_Bokryeong_Tang", "+복령8 (수음동계)"),
    ("SH084_Ijung_Hwan", "SJ_P5_Ijung_Ga_Saenggang_Tang", "+생강6 (구토흉비)"),
    ("SH084_Ijung_Hwan", "SJ_P4_Buja_Ijung_Tang", "+포부자4 (비신양허)"),
    ("SH084_Ijung_Hwan", "SH092_Gyeji_Insam_Tang", "+계지8, 감초6→8 (표리동병)"),
    ("SH084_Ijung_Hwan", "SJ_P6_Ijung_Geochul_Ga_Gyeji_Tang", "-백출6 +계지8 (상충심계)"),
    ("SH084_Ijung_Hwan", "SJ_P6_Ijung_Geochul_Ga_Buja_Tang", "-백출6 +포부자3 (한결궐냉)"),
    ("SH084_Ijung_Hwan", "SJ_P6_Ijung_Geochul_Ga_Saenggang_Tang", "-백출6 +생강6 (구토다)"),

    # --- 상한금궤: 8. 사역 · 백통 · 진무 계보 ---
    ("SH093_Gamcho_Geongang_Tang", "SH072_Sayeok_Tang", "+포부자3, 감초4·건강3"),
    ("SH076_Geongang_Buja_Tang", "SH072_Sayeok_Tang", "+감초4 (온양완급)"),
    ("SH072_Sayeok_Tang", "SH073_Sayeok_Ga_Insam_Tang", "+인삼5 (기진망혈)"),
    ("SH072_Sayeok_Tang", "SH079_Bokryeong_Sayeok_Tang", "+복령12·인삼2 (번조수음)"),
    ("SH072_Sayeok_Tang", "SH074_Tongmaek_Sayeok_Tang", "건강 3→6g 배량 (음성격양)"),
    ("SH074_Tongmaek_Sayeok_Tang", "SJ_P7_Tongmaek_Sayeok_Ga_Chongbaek_Tang", "+총백9 (면색적)"),
    ("SH074_Tongmaek_Sayeok_Tang", "SJ_P7_Tongmaek_Sayeok_Ga_Insam_Tang", "+인삼3 (맥불출)"),
    ("SH074_Tongmaek_Sayeok_Tang", "SJ_P7_Tongmaek_Sayeok_Ga_Jakyak_Tang", "+작약4 (복통)"),
    ("SH074_Tongmaek_Sayeok_Tang", "SJ_P7_Tongmaek_Sayeok_Ga_Gilgyeong_Tang", "+길경2 (인통)"),
    ("SH074_Tongmaek_Sayeok_Tang", "SH075_Tongmaek_Sayeok_Ga_Jeodamjeup_Tang", "+저담즙2 (반좌인입)"),
    ("SH072_Sayeok_Tang", "SH077_Baektong_Tang", "-감초4 +총백4 (급속통양)"),
    ("SH077_Baektong_Tang", "SH078_Baektong_Ga_Jeodamjeup_Tang", "+저담즙4"),
    ("SH085_Jinmu_Tang", "SH086_Buja_Tang", "-생강6 +인삼4, 백출8·부자5"),
    ("SH085_Jinmu_Tang", "SJ_P6_Jinmu_Geobokryeong_Tang", "-복령6 (소변자리)"),
    ("SH085_Jinmu_Tang", "SJ_P6_Jinmu_Geobuja_Ga_Saenggang_Tang", "-포부자, 생강6→16 (구토)"),
    ("SH085_Jinmu_Tang", "SJ_P6_Jinmu_Geojakyak_Ga_Geongang_Tang", "-작약6 +건강4 (하리)"),
    ("SH085_Jinmu_Tang", "SJ_P6_Jinmu_Ga_Omi_Geongang_Seshin_Tang", "+오미자6·세신2·건강2 (해수)"),

    # --- 상한금궤: 9. 백호 · 치자 · 반하 · 귤피 계보 ---
    ("SH065_Baekho_Tang", "SH066_Baekho_Ga_Insam_Tang", "+인삼6 (기진대갈)"),
    ("SH065_Baekho_Tang", "SJ_P3_Baekho_Ga_Gyeji_Tang", "+계지6 (온학골절통)"),
    ("SH065_Baekho_Tang", "SH067_Jukyeop_Seokgo_Tang", "-지모 +맥문동·반하·인삼·죽엽"),
    ("SH035_Chija_Si_Tang", "SH036_Chija_Gamcho_Si_Tang", "+감초6 (소기)"),
    ("SH035_Chija_Si_Tang", "SH037_Chija_Saenggang_Si_Tang", "+생강15 (구토)"),
    ("SH035_Chija_Si_Tang", "SH041_Jisil_Chija_Si_Tang", "+지실8 (식체노복)"),
    ("SH041_Jisil_Chija_Si_Tang", "SJ_P6_Chija_Daehwang_Si_Tang", "+대황3 (주황달)"),
    ("SH035_Chija_Si_Tang", "SH039_Chija_Hubak_Tang", "-향시 +후박8·지실8 (심번복만)"),
    ("SH035_Chija_Si_Tang", "SH038_Chija_Geongang_Tang", "-향시 +건강4 (상열하한)"),
    ("SH035_Chija_Si_Tang", "SH040_Chija_Baekpi_Tang", "-향시 +황백4·감초2 (발황)"),
    ("SJ_P4_Sobanha_Tang", "SJ_P4_Sobanha_Ga_Bokryeong_Tang", "+복령6 (수음현계)"),
    ("SJ_P4_Sobanha_Tang", "SJ_P2_Daebanha_Tang", "-생강 +인삼6·백밀16 (위반)"),
    ("SJ_P4_Sobanha_Tang", "SJ_P3_Banha_Hubak_Tang", "+복령8·후박6·소엽4 (매핵기)"),
    ("SJ_P4_Sobanha_Tang", "SH062_Seonbok_Daejaseok_Tang", "+선복화6·대자석2·인삼·대조·감초"),
    ("SJ_P4_Sobanha_Tang", "SH063_Hubak_Saenggang_Banha_Gamcho_Insam_Tang", "+후박16·인삼6·감초4 (허만)"),
    ("SJ_P2_Gyulpi_Tang", "SJ_P2_Gyuljigang_Tang", "귤피8→32 +지실6 (흉비)"),
    ("SJ_P2_Gyulpi_Tang", "SJ_P2_Gyulpi_Jukyeo_Tang", "+대조20·감초10·죽여8·인삼2 (애역)"),
    ("SJ_P2_Gwaru_Haebaek_Baekju_Tang", "SJ_P2_Gwaru_Haebaek_Banha_Tang", "+반하12, 해백16→6"),
    ("SJ_P2_Gwaru_Haebaek_Baekju_Tang", "SJ_P6_Jisil_Haebaek_Gyeji_Tang", "+지실8·후박8·계지2"),
    ("SJ_P3_Baenong_Tang", "SJ_P3_Baenong_San_Geup_Tang", "+지실·작약·계자황 합방"),
    ("SJ_P3_Baenong_San", "SJ_P3_Baenong_San_Geup_Tang", "+대조·생강·감초 합방"),

    # --- 상한금궤 추가 완명·약칭 및 고립 방지 정밀 계보 ---
    ("SH009_Gyeji_Singa_Tang", "SJ_P5_Singa_Tang", "동일방 임상약칭 (신가탕)"),
    ("SH015_Gyeji_Geo_Jakyak_Ga_Chokchil_Moryeo_Yonggol_Gunyeok_Tang", "SJ_P1_Gyeji_Geo_Jakyak_Ga_Chokchil_Yonggol_Moryeo_Tang", "동일방 완명"),
    ("SJ_P2_Danggwi_San", "SJ_P2_Geumgwe_Danggwi_San", "동일방 금궤원명"),
    ("SH082_Danggwi_Sayeok_Ga_Osuyu_Saenggang_Tang", "SJ_P2_Dangsao", "동일방 임상약칭 (당사오)"),
    ("SJ_P4_Socheongryong_Geoma_Ga_Haengin_Tang", "SJ_P4_Socheongryong_Geoma_Haengin_Tang", "동일방 이명"),
    ("SJ_P5_Siho_Geosam_Ga_Gyeji_Tang", "SJ_P5_Siho_Geoinsam_Ga_Gyeji_Tang", "동일방 완명"),
    ("SH063_Hubak_Saenggang_Banha_Gamcho_Insam_Tang", "SJ_P7_Husaeng_Bangamin_Tang", "동일방 임상약칭"),
    ("SH105_Gamcho_Tang", "SH106_Gilgyeong_Tang", "+길경14 (소음인통)"),
    ("SH105_Gamcho_Tang", "SJ_P1_Gamcho_Bunmil_Tang", "+갱미2·봉밀8 (회충복통)"),
    ("SH105_Gamcho_Tang", "SJ_P1_Gammaek_Daejo_Tang", "+소맥32·대조7 (장조)"),
    ("SH008_Sogeonjung_Tang", "SH096_Jagamcho_Tang", "-교이·작약 +생지황32·맥동16·인삼·아교·마인"),
    ("SH008_Sogeonjung_Tang", "SJ_P2_Daegeonjung_Tang", "교이32 +건강8·인삼4·촉초3"),
    ("SH049_Daehamhyung_Tang", "SH048_Sipjo_Tang", "-대황·망초 +대극·원화·대조 (현음준하)"),
    ("SH049_Daehamhyung_Tang", "SJ_P1_Gamsu_Banha_Tang", "-대황·망초 +반하·작약·감초·밀 (유음)"),
    ("SH049_Daehamhyung_Tang", "SJ_P2_Daehwang_Gamsu_Tang", "-망초 +아교4 (수혈구결)"),
    ("SH045_Dohaek_Seunggi_Tang", "SH046_Jeodang_Tang", "-망초·계지·감초 +수질4·맹충4 (중증축혈)"),
    ("SH045_Dohaek_Seunggi_Tang", "SJ_P7_Haeohyeol_Tang", "-망초·계지·감초 +지충12·밀10"),
    ("SH045_Dohaek_Seunggi_Tang", "SJ_P2_Daehwang_Mokdanpi_Tang", "-계지·감초 +동과자12·목단피6 (장옹)"),
    ("SJ_P2_Daeodujeon", "SJ_P5_Odu_Tang", "+마황6·작약6·황기6·감초6 (역절한통)"),
    ("SJ_P2_Daeodujeon", "SJ_P6_Jeokhwan", "+복령8·반하8·세신2 (한기궐역)"),
    ("SH021_Mahwang_Haengin_Gamcho_Seokgo_Tang", "SJ_P6_Jeongnyeok_Daejo_Sapye_Tang", "정력4·대조9 (사폐행수)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P4_Bokryeong_Haengin_Gamcho_Tang", "-계지·백출 +행인4 (흉비단기)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P4_Bokryeong_Yungyeom_Tang", "-계지·감초 +융염2 (소변불리)"),
    ("SH068_Oryeong_San_SH", "SJ_P2_Gwaru_Gumaek_Hwan", "-저령·백출·계지 +과루근·산약·구맥·부자"),
    ("SH068_Oryeong_San_SH", "SJ_P7_Palmi_Hwan", "-저령·백출 +건지황16·산약·산수유·목단피·부자"),
    ("SH068_Oryeong_San_SH", "SH110_Moryeo_Taeksa_San", "택사6 +모려·촉칠·정력·상륙·해조·과루근"),
    ("SH072_Sayeok_Tang", "SJ_P4_Sayeok_Ga_Insam_Yonggol_Tang", "+인삼5·용골4 (망양동계)"),
    ("SH072_Sayeok_Tang", "SJ_P4_Buja_Gaengmi_Tang", "-건강 +갱미21·반하12·대조7 (복중뢰명)"),
    ("SH102_Dohwa_Tang", "SH095_Jeokseokji_Uyeoryang_Tang", "적석지32·우여량32 (하초활탈)"),
    ("SH102_Dohwa_Tang", "SJ_P7_Hwangto_Tang", "황토16 +백출·부자·아교·지황·황금·감초 (원혈)"),
    ("SH102_Dohwa_Tang", "SJ_P3_Baekyeop_Tang", "건강6 +측백엽6·애엽6 (토혈부지)"),
    ("SH084_Ijung_Hwan", "SJ_P1_Geongang_Insam_Banha_Tang", "-백출·감초 +반하12·생강6 (임신오조)"),
    ("SJ_P1_Geongang_Insam_Banha_Tang", "SJ_P1_Geongang_Insam_Banha_Hwan", "생강즙 환제 전환"),
    ("SH084_Ijung_Hwan", "SJ_P4_Bokryeong_Eum", "-건강·감초 +복령6·생강8·진피5·지실4"),
    ("SH084_Ijung_Hwan", "SJ_P4_Saenggang_Gamcho_Tang", "-백출·건강 +생강10·대조10"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SJ_P2_Danggwi_Jakyak_San", "-계지·목단피·도인 +당귀·천궁·백출·택사"),
    ("SJ_P2_Danggwi_Jakyak_San", "SJ_P2_Danggwi_San", "-복령·택사 +황금12 (임신상복)"),
    ("SJ_P2_Danggwi_Jakyak_San", "SJ_P2_Gunggwi_Gyoae_Tang", "-복령·백출·택사 +생지황·아교·애엽·감초"),
    ("SJ_P2_Danggwi_Jakyak_San", "SJ_P5_Ongyeong_Tang", "-복령·백출·택사 +오수유·계지·인삼·맥동·반하·단피·아교"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SJ_P7_Togwageun_San", "-복령·목단피·도인 +토과근6·지충6"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SJ_P7_Hongnamhwaju", "홍화+청주 단방 활혈지통"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SJ_P4_Sanjoin_Tang", "복령10 +산조인36·천궁6·지모6·감초2 (허번불면)"),

    # --- 동의수세보원 사상처방: 1. 태양인 계보 ---
    ("SS_TY01_Ogapi_Jangcheok_Tang", "SS_TY02_Mihudeung_Sikjang_Tang", "군약 오가피15→미후등15, 포도근4→8"),

    # --- 동의수세보원 사상처방: 2. 소양인 계보 ---
    ("SS_SY01_Hyeongbang_Paedok_San", "SS_SY02_Hyeongbang_Sabaek_San", "+생지황12·석고8·지모4·택사8 (표리겸청)"),
    ("SS_SY01_Hyeongbang_Paedok_San", "SS_SY10_Hyeongbang_Dojeok_San", "+생지황12·목통6·현삼6·과루실6 (흉격열)"),
    ("SS_SY10_Hyeongbang_Dojeok_San", "SS_SY18_Dojeok_Ganggi_Tang", "+복령6·택사6, 목통6→8 (강기이수)"),
    ("SS_SY10_Hyeongbang_Dojeok_San", "SS_SY16_Moktong_Daean_Tang", "-강활·독활·전호·과루실 +복령·택사·지모"),
    ("Yukmi_Jihwang_Tang", "SS_SY12_Dokhwal_Jihwang_Tang", "-산약 +방풍4·독활4 (소양보음)"),
    ("SS_SY12_Dokhwal_Jihwang_Tang", "SS_SY04_Hyeongbang_Jihwang_Tang", "-목단피 +강활·형개·차전자 (망음설사)"),
    ("SS_SY12_Dokhwal_Jihwang_Tang", "SS_SY13_Sibimi_Jihwang_Tang", "-독활 +지골피·형개·차전자·구기자 (삼소)"),
    ("SS_SY12_Dokhwal_Jihwang_Tang", "SS_SY07_Sukjihwang_Gosam_Tang", "-목단피·방풍·독활 +지모·황백·고삼 (음허열)"),
    ("SS_SY07_Sukjihwang_Gosam_Tang", "SS_SY15_Indongdeung_Jigolpi_Tang", "+인동등12·지골피8·형개·방풍 (하소)"),
    ("SS_SY04_Hyeongbang_Jihwang_Tang", "SS_SY09_Gamsu_Cheonil_Hwan", "숙지황12·택사6 +감수2 (결흉수종)"),
    ("SH065_Baekho_Tang", "SS_SY05_Jihwang_Baekho_Tang", "-갱미·감초 +생지황16·방풍4·독활4"),
    ("SS_SY05_Jihwang_Baekho_Tang", "SS_SY14_Yangdok_Baekho_Tang", "+현삼6·형개4·금은화6·연교6 (발반)"),
    ("SS_SY05_Jihwang_Baekho_Tang", "SS_SY06_Yanggyeok_Sanhwa_Tang", "석고20→8 +인동등8·연교8·치자·박하·형개"),
    ("SS_SY03_Hwalseok_Gosam_Tang", "SS_SY08_Hwangnyeon_Cheongjang_Tang", "-활석·고삼·황백 +목통·황금·복령·차전자·방풍"),
    ("SS_SY03_Hwalseok_Gosam_Tang", "SS_SY11_Jeoryeong_Chajeonja_Tang", "-생지황·고삼·황련 +복령·차전자·강활·독활·지모"),
    ("SS_SY03_Hwalseok_Gosam_Tang", "SS_SY17_Jusa_Igwon_San", "활석18 +치자6·지모6 (서열번갈)"),

    # --- 동의수세보원 사상처방: 3. 태음인 계보 ---
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE16_Handa_Yeolso_Tang", "-건율12 +행인4 (위완한설)"),
    ("SS_TE16_Handa_Yeolso_Tang", "SS_TE15_Mahwang_Jeongtong_Tang", "-의이인·맥문동 +원지4·사인4, 마황8"),
    ("SS_TE16_Handa_Yeolso_Tang", "SS_TE03_Mahwang_Jeongcheon_Tang", "마황4→10·행인6 +황금4·백자인4 (한천)"),
    ("SS_TE03_Mahwang_Jeongcheon_Tang", "SS_TE06_Mahwang_Balpyo_Tang", "길경10·마황6 (배추표병 발한)"),
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE02_Jowi_Seungcheong_Tang", "+원지4·산조인4·용안육6 (승청안신)"),
    ("SS_TE02_Jowi_Seungcheong_Tang", "SS_TE14_Cheongsim_Yeonja_Tang", "+연자육8·산약8·천문동·황금·승마 (심열허로)"),
    ("SS_TE14_Cheongsim_Yeonja_Tang", "SS_TE24_Uhwang_Cheongsim_Won", "+갈근8·길경4·웅담계3·사향1 (중풍열증)"),
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE09_Geonyul_Jejo_Tang", "건율16·의이인12·맥문동6·오미자4"),
    ("SS_TE01_Taeeum_Jowi_Tang", "SS_TE17_Jori_Pyewon_Tang", "맥문동8·길경8·의이인8 +황금4"),
    ("SS_TE17_Jori_Pyewon_Tang", "SS_TE18_Bopyewon_Tang", "맥문동12·오미자8·길경8 +산약8"),
    ("SS_TE18_Bopyewon_Tang", "SS_TE07_Nogyong_Daebo_Tang", "+녹용10·의이인8·행인4·마황2"),
    ("SS_TE07_Nogyong_Daebo_Tang", "SS_TE19_Gongjin_Heugwon_Dan", "+사향1·산약12·산수유8"),
    ("SS_TE02_Jowi_Seungcheong_Tang", "SS_TE12_Maekmundong_Wonji_San", "맥문동12·원지6·오미자6·길경6"),
    ("SS_TE12_Maekmundong_Wonji_San", "SS_TE23_Seokchangpo_Wonji_San", "+석창포10·원지10 (개규익지)"),
    ("SS_TE23_Seokchangpo_Wonji_San", "SS_TE11_Sahyang_San", "+사향1 (구급개규)"),
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE04_Yeolda_Hanso_Tang", "+나복자4·길경4 (호산개규)"),
    ("SS_TE04_Yeolda_Hanso_Tang", "SS_TE25_Cheongpye_Sagan_Tang", "+대황4 (간열조결 사하)"),
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE05_Galgeun_Seunggi_Tang", "-강활4 +대황6 (양명조열)"),
    ("SS_TE05_Galgeun_Seunggi_Tang", "SS_TE08_Jogak_Daehwang_Tang", "-백지 +조각6 (장옹실열)"),
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE20_Galgeun_Bupyeong_Tang", "-강활·백지 +부평8·마황4 (풍열부종)"),
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE21_Geonyul_Jeogeunpi_Tang", "+건율16 -강활·백지 (장풍하혈)"),
    ("SS_TE13_Galgeun_Haegi_Tang", "SS_TE22_Ungdam_San", "갈근12·황금8 +웅담계6 (간담열울)"),
    ("SH100_Gwache_San" if False else "SS_TE22_Ungdam_San", "SS_TE10_Gwache_San_TE", "과체3·적소두4 (졸중풍 거담)"),

    # --- 동의수세보원 사상처방: 4. 소음인 계보 ---
    ("SH001_Gyeji_Tang", "SS_SE04_Hwanggi_Gyeji_Tang", "계지12·작약8 +황기8·당귀4·백하수오4"),
    ("SS_SE04_Hwanggi_Gyeji_Tang", "SS_SE01_Hwanggi_Gyeji_Buja_Tang", "-백하수오4 +포부자6 (망양고표)"),
    ("SS_SE01_Hwanggi_Gyeji_Buja_Tang", "SS_SE12_Insam_Gyeji_Buja_Tang", "-당귀4 +인삼10 (표리양한)"),
    ("SS_SE12_Insam_Gyeji_Buja_Tang", "SS_SE13_Insam_Gwangye_Buja_Tang", "-황기·생강·대조 +당귀4, 인삼12·부자8"),
    ("SS_SE04_Hwanggi_Gyeji_Tang", "SS_SE03_Seungyang_Ikgi_Tang", "+인삼8·백출4, 계지12→8 (승양익기)"),
    ("SS_SE03_Seungyang_Ikgi_Tang", "SS_SE02_Seungyang_Ikgi_Buja_Tang", "-생강·대조 +포부자6 (망양중증)"),
    ("SS_SE03_Seungyang_Ikgi_Tang", "SS_SE06_Palmul_Gunja_Tang", "-계지·백하수오 +천궁4·진피4, 백출8"),
    ("SS_SE06_Palmul_Gunja_Tang", "SS_SE14_Soeumin_Bojung_Ikgi_Tang", "-작약·천궁 +곽향3·소엽3 (소음승양)"),
    ("Bojung_Ikgi_Tang", "SS_SE14_Soeumin_Bojung_Ikgi_Tang", "-시호2·승마2 +곽향3·소엽3·생강·대조"),
    ("SH084_Ijung_Hwan", "SS_SE23_Baekhasuo_Ijung_Tang", "인삼→백하수오12 +계지4·작약4·진피4"),
    ("SS_SE23_Baekhasuo_Ijung_Tang", "SS_SE11_Baekhasuo_Buja_Ijung_Tang", "-작약·진피 +인삼8·포부자6"),
    ("SS_SE23_Baekhasuo_Ijung_Tang", "SS_SE08_Jeokbaekhao_Gwanjung_Tang", "+적하수오8·후박4·대조6 -계지·작약·감초"),
    ("SH084_Ijung_Hwan", "SS_SE09_Gyesamgo_Insam_Jinpi_Tang", "+진피6·계지6 (심복냉통)"),
    ("SS_SE09_Gyesamgo_Insam_Jinpi_Tang", "SS_SE10_Gwangye_Buja_Ijung_Tang", "인삼12 +포부자6·작약4 (음한하리)"),
    ("SS_SE10_Gwangye_Buja_Ijung_Tang", "SS_SE22_Osuyu_Buja_Ijung_Tang", "-작약·진피 +오수유6 (궐음한리)"),
    ("SS_SE22_Osuyu_Buja_Ijung_Tang", "SS_SE21_Insam_Osuyu_Tang", "-백출·부자 +작약4·생강8·대조6"),
    ("SH072_Sayeok_Tang", "SS_SE24_Gangbu_Tang", "건강12·부자8 +인삼6"),
    ("SS_SE24_Gangbu_Tang", "SS_SE19_Sanmil_Tang", "총백12·봉밀18·건강4 (냉결변폐)"),
    ("SS_SE24_Gangbu_Tang", "SS_SE20_Padu_Dan", "파두1·건강6·진피6 (한실결흉)"),
    ("SS_SE15_Cheongung_Gyeji_Tang", "SS_SE05_Gunggwi_Hyangso_San", "-계지8 +향부자8·소엽6·당귀4"),
    ("SS_SE15_Cheongung_Gyeji_Tang", "SS_SE07_Gyeji_Banha_Saenggang_Tang", "-천궁·창출·총백 +반하8·백출4, 생강12"),
    ("SS_SE05_Gunggwi_Hyangso_San", "SS_SE17_Hyangbuja_Palmul_Tang", "-소엽·창출·총백 +작약8·백출4·백하수오4"),
    ("SS_SE05_Gunggwi_Hyangso_San", "SS_SE16_Gwakhyang_Jeonggi_San", "+곽향8·백출·반하·후박·계지·건강 (곽란)"),
    ("SS_SE16_Gwakhyang_Jeonggi_San", "SS_SE18_Hyangsa_Yangwi_Tang", "-소엽·창출·계지 +인삼4·사인4·향부자4·작약4"),
    # --- 온병 4대 경전 방제 전수 (317방 · 12대 전문 계보) 정밀 계보선 ---
    # 1) 은교·상국 신량해표 계보
    ("WB_TB002", "WB_TB041", "-우방자·형개·박하·길경 +현삼·맥동·수우각"),
    ("WB_TB002", "WB_TB058", "-박하·형개·우방자·길경·향시 +생지황·맥동"),
    ("WB_TB002", "WB_TB012", "-향시 +생지황12·단피9·대청엽9, 현삼30"),
    ("WB_TB002", "WB_TB028", "-우방자 +활석·의이인·행인·반하·복령·목통"),
    ("WB_TB002", "WB_TB029", "+생지황18·맥동18·적작약12·목단피12 (영혈겸청)"),
    ("WB_TB002", "WB_TB030", "-우방자·형개 +석고36·행인18·황금15 (기분겸청)"),
    ("WB_TB002", "WB_TB034", "연교30·우방자18·은화15 +사간9·마발6 (인후종통)"),
    ("WB_TB002", "WB_TB044", "연교·박하·길경·감초 +치자·녹두피 (두목청리)"),
    ("WB_TB002", "WB_JW051", "향시15·총백4.5 경한 신량투표"),
    ("WB_TB002", "WB_TB001", "태음풍온 맥완유한 고방 계지탕 대조"),
    ("WB_TB002", "WB_TB003", "-은화·우방자·형개·향시 +상엽·국화·행인·노근"),
    ("WB_TB003", "WB_TB040", "+활석·복령·황금·백두구·수리 (습열겸폐)"),
    ("WB_TB003", "WB_JW054", "상백피30·지골피30·감초15 (사백청폐)"),
    ("WB_TB003", "WB_JW053", "노근31.7 +의이인·동과자·도인 (폐옹배농)"),
    ("WB_JW053", "WB_TB036", "+활석9·행인9 (습온폐비)"),

    # 2) 상행·사삼맥동 추조윤폐 계보
    ("WB_TB003", "WB_TB042", "+북사삼·패모·치자·이피 (온조상폐)"),
    ("WB_TB042", "WB_TB045", "+석고·맥동·아교·인삼·비파엽·마인 (중증온조)"),
    ("WB_TB042", "WB_TB046", "소엽·반하·복령·전호·진피·지각 (양조외감)"),
    ("WB_TB042", "WB_TB043", "북사삼9·맥동9 +옥죽·편두·천화분 (폐위음상)"),
    ("WB_TB043", "WB_TB137", "옥죽9·맥동9·북사삼6·감초3 (추조위음)"),
    ("WB_TB043", "WB_TB057", "+생지황15·빙당 (양명위음복구)"),
    ("WB_TB043", "WB_TB008", "이즙·노근즙·맥동즙·연근즙 (오즙감한생진)"),
    ("WB_TB008", "WB_TB007", "설리장 단방 청윤생진"),
    ("WB_TB043", "WB_TB022", "인삼9·맥동6·오미자3 (기음양탈 생맥)"),
    ("WB_TB022", "WB_TB031", "-인삼 +북사삼9·생지황9·목단피6 (여열미청)"),
    ("WB_TB022", "WB_TB167", "-맥동·오미자 +생지황15·천문동6 (삼재탕)"),
    ("WB_TB043", "WB_JW095", "맥동30·감초36·죽엽6·대조4"),
    ("WB_TB154", "WB_TB155", "+길경24 (소음온병 인통)"),
    ("WB_TB154", "WB_TB153", "아교36 자윤인후 (저부탕)"),
    ("WB_TB155", "WB_TB156", "반하6·계자황3 (인창성불출)"),

    # 3) 백호·청서 기분청열 계보
    ("WB_TB004", "WB_TB005", "+인삼9 (한출기진 번갈)"),
    ("WB_TB004", "WB_TB021", "+창출9 (습온한출 신중)"),
    ("WB_TB021", "WB_TB113", "+초과6 (습열태탁 학질양)"),
    ("WB_TB004", "WB_TB039", "+계지9 (온학골절동통)"),
    ("WB_TB004", "WB_TB052", "-지모·갱미 +맥문동18·죽엽15"),
    ("WB_TB052", "WB_JW055", "+반하8.5·인삼3.2·갱미 (여열기역)"),
    ("WB_TB004", "WB_TB074", "+활석9·한수석9·행인·금은화·죽여·목통"),
    ("WB_TB004", "WB_JW052", "+연교12·황금·치자·박하·길경·죽엽"),
    ("WB_JW052", "WB_JW044", "-석고·길경·죽엽 +대황·망초 (상중초양격)"),
    ("WB_TB005", "WB_JW001", "+서과취의·석곡·맥동·하엽·죽엽·황련 (왕씨청서익기)"),
    ("WB_TB005", "WB_TB019", "+황기·백출·창출·맥동·오미자·황백·승마·갈근"),
    ("WB_JW086", "WB_TB175", "석고9·마황9·행인9·감초6 (담열폐옹)"),
    ("WB_JW086", "WB_TB110", "+반하15·치자9·황백9·지실·생강"),
    ("WB_JW086", "WB_JW059", "-행인 +생강7.4·대조 (월비선폐)"),
    ("WB_JW059", "WB_JW025", "+문합12·행인 (풍수갈음)"),
    ("WB_JW024", "WB_JW025", "+석고·마황·생강·감초·행인·대조"),
    ("WB_JW086", "WB_TB176", "정력자9·대조10 (사폐축음)"),

    # 4) 승기·증액 자음통부 계보
    ("WB_TB056", "WB_TB065", "+대황9·망초4.5 (증수행주 자음통변)"),
    ("WB_TB065", "WB_TB061", "+인삼·당귀·아교·생강·감초 (기음양허 열결)"),
    ("WB_TB061", "WB_YL11", "-현삼·맥동·아교 +지실·후박 (온역황룡탕)"),
    ("WB_TB065", "WB_TB060", "-망초 +목단피6·지모6 (호위승기)"),
    ("WB_TB065", "WB_TB063", "-현삼·맥동 +적작약9·황련6·황백6 (소장열결)"),
    ("WB_TB056", "WB_TB059", "+지모6·판람근4.5 (양명온조)"),
    ("WB_TB056", "WB_TB071", "+노근·금은화·삼황·감초 (열결음상 소변불리)"),
    ("WB_TB056", "WB_TB116", "-현삼·생지황 +마자인·백작약·하수오·오매·지모"),
    ("WB_JW048", "WB_TB006", "-숙지황·우슬 +생지황18·현삼12 (기혈양청)"),
    ("WB_JW048", "WB_TB157", "숙지→생지12 +죽엽9 (열입혈실 기분겸청)"),
    ("WB_TB053", "WB_TB051", "+망초9, 대황18·후박9·지실9 (양명부실)"),
    ("WB_TB051", "WB_TB062", "-망초·후박·지실 +석고15·행인6·과루피4.5 (폐위동치)"),
    ("WB_TB051", "WB_TB064", "안궁우황환 +대황9 (열폐심포 겸 양명부실)"),
    ("WB_TB053", "WB_TB055", "+반하9·과루실9·황련6 (결흉겸부실)"),
    ("WB_TB054", "WB_JW080", "+도인2.3·계지9.1 (하초축혈)"),
    ("WB_JW080", "WB_TB149", "-계지·감초 +당귀9·백작약9·목단피9"),
    ("WB_TB149", "WB_TB160", "-망초·당귀·작약 +생지황18·택란6"),
    ("WB_TB149", "WB_TB150", "대황15·도인15 +수질·맹충 (축혈중증)"),

    # 5) 사심·치자 고신통강 계보
    ("WB_TB009", "WB_TB066", "+감초6 (허번겸소기)"),
    ("WB_TB009", "WB_TB067", "+생강즙4.5 (허번겸구토)"),
    ("WB_TB009", "WB_TB069", "-향시 +황백15·감초6 (습열발황)"),
    ("WB_TB037", "WB_TB010", "+적소두6·치자6 (상초담화용토)"),
    ("WB_JW026", "WB_TB072", "+지실6 (담열심하비결)"),
    ("WB_JW039", "WB_JW038", "+생강14.5 (수기비장명)"),
    ("WB_JW039", "WB_JW035", "감초12.8 증량 (위허객기상역)"),
    ("WB_JW039", "WB_TB073", "-인삼·건강·대조·감초 +지실6·행인9 (서습탁담비)"),
    ("WB_JW039", "WB_TB103", "-인삼·건강·대조·감초 +지실9·생강9 (습열심하비)"),
    ("WB_JW039", "WB_TB092", "-반하·대조·감초 +백작약6·지실3"),
    ("WB_TB092", "WB_TB115", "-황금·작약 +생강6·모려6 (하리허활)"),
    ("WB_JW039", "WB_TB117", "-인삼·건강·대조·감초 +백작약9·지실·생강"),
    ("WB_JW040", "WB_JW083", "+황금6 (삼초실화)"),
    ("WB_JW083", "WB_JW041", "+포부자3 (열비겸양허)"),
    ("WB_JW083", "WB_TB018", "-황금 +황백12·유향6·몰약6 (온독외부종통)"),
    ("WB_JW040", "WB_TB068", "-대황 +황금6·향시6·울금4.5 (기분울화개울)"),
    ("WB_JW020", "WB_JW021", "+반하9·생강9 (열리겸구)"),
    ("WB_JW020", "WB_TB127", "-대조·감초 +황련·후박·진피·목향 (습열체하)"),
    ("WB_JW087", "WB_TB136", "+황금9·백작약6 (열리하중복통)"),

    # 6) 삼인·선비 삼초습온 계보
    ("WB_TB032", "WB_JW003", "-죽엽·목통 +곽향·복령·저령·택사·향시 (표습우세)"),
    ("WB_TB032", "WB_TB094", "-행인·백두구·반하·후박 +복령피·저령·대복피"),
    ("WB_TB032", "WB_TB105", "-반하·후박·행인 +복령15·연교9 (기분습열투표)"),
    ("WB_TB032", "WB_TB076", "-의이인·백두구·죽엽 +황금·황련·울금·진피"),
    ("WB_TB032", "WB_TB101", "-행인·의이인·반하·후박·죽엽 +황금·복령·저령·대복피"),
    ("WB_TB032", "WB_TB128", "-행인·의이인·반하·죽엽 +곽향·복령·저령·진피"),
    ("WB_TB032", "WB_TB035", "비파엽·울금·향시·사간·통초 (상초태음습비)"),
    ("WB_TB035", "WB_TB104", "+방기·행인·활석·의이인·치자·반하·백강잠·적소두"),
    ("WB_TB104", "WB_TB106", "의이인·행인·방기·반하 +신이·후박·생강·계지"),
    ("WB_TB035", "WB_TB093", "+과루피·길경·치자·지각·강향 (삼초기울선통)"),
    ("WB_JW068", "WB_TB107", "-인삼 +활석12·행인12·의이인9·통초6 (습열서비)"),
    ("WB_JW068", "WB_JW065", "-인삼·석고 +복령16.9·황기8.5·감초 (피수통양)"),

    # 7) 정기산(1~5가감)·방향화습 계보
    ("WB_JW078", "WB_JW070", "+곽향1.3 (불환금정기산)"),
    ("WB_JW070", "WB_JW069", "-창출 +복령·대복피·반하·백출·길경·소엽·백지 (곽향정기원방)"),
    ("WB_JW069", "WB_TB096", "표발산약 거제 +행인·인진·신곡·맥아 (1가감정기산)"),
    ("WB_TB096", "WB_TB097", "-행인·인진·신곡·산사 +방기·의이인·대두황권·통초 (2가감정기산)"),
    ("WB_TB097", "WB_TB098", "-방기·의이인·황권·통초 +활석15·행인9 (3가감정기산)"),
    ("WB_TB098", "WB_TB099", "-활석·행인 +산사15·신곡6·초과3 (4가감정기산)"),
    ("WB_TB099", "WB_TB100", "-신곡·초과 +창출6·대복피4.5 (5가감정기산)"),
    ("WB_JW015", "WB_JW014", "+백편두9 (서습겸열 사미향유음)"),
    ("WB_JW014", "WB_TB020", "-황련 +금은화9·연교6 (신가향유음)"),
    ("WB_JW015", "WB_JW016", "-황련 +백편두9·복령9·감초3 (오물향유음)"),
    ("WB_JW016", "WB_JW071", "+인삼·곽향·반하·행인·목과·생강·대조 (육화탕)"),
    ("WB_TB023", "WB_TB024", "+감초·길경·행인·맥동·지모 (서상폐위기음)"),
    ("WB_TB023", "WB_TB027", "+행인·의이인·활석 (서온협습)"),
    ("WB_TB023", "WB_JW006", "+노근·동과자·비파엽·패란·곽향·박하 (설씨오엽노근탕)"),
    ("WB_JW018", "WB_TB179", "+천련자·소회향·고량강·파두 (한체산통)"),

    # 8) 감로소독·설씨습열·분소이수 계보
    ("WB_JW056", "WB_JW017", "+청대(판람근)3 (벽옥산 청서이습)"),
    ("WB_JW056", "WB_JW084", "+인진호·황금·석창포·목통·곽향·연교·박하·백두구·패모 (감로소독단)"),
    ("WB_JW084", "WB_JW002", "황련·후박·석창포·반하·향시·치자·노근 (왕씨련박음)"),
    ("WB_JW084", "WB_JW009", "활석·복령·백편두·창출·곽향·하엽·통초·길경 (설씨양습기육)"),
    ("WB_JW009", "WB_JW008", "곽향·창출·향유·강활·우방자·박하 (설씨음습상표)"),
    ("WB_JW009", "WB_JW012", "+울금·행인·후박·반하·패란·지각·백두구 (설씨중초습복)"),
    ("WB_JW009", "WB_JW013", "활석·복령·저령·택사·비해·통초 (설씨하초분리)"),
    ("WB_JW009", "WB_JW010", "활석·사과락·비해·독활·자초·지룡·황련 (설씨습열입락)"),
    ("WB_JW002", "WB_JW007", "황련3·소엽2 경청화습 (설씨천련소엽탕)"),
    ("WB_TB070", "WB_TB109", "-치자·대황 +오령산 5미 (습중열경 발황)"),
    ("WB_TB070", "WB_TB081", "-치자·대황 +초과·복령·저령·택사·후박·대복피·진피 (한습발황)"),
    ("WB_TB070", "WB_TB111", "치자 +연교·적소두·목통·천화분·향시"),
    ("WB_TB070", "WB_TB188", "인진호 +백지·진피·복령·황백·곽향"),
    ("WB_TB079", "WB_TB088", "+방기9·의이인15, 계지4.7→9 (곽란전근)"),
    ("WB_TB079", "WB_TB129", "+한수석12 (습온하리탈항)"),
    ("WB_TB079", "WB_JW079", "+평위산 합방 (위령탕)"),
    ("WB_TB079", "WB_JW019", "-창출·계지 +활석·아교 (음허수열 저령탕)"),
    ("WB_TB079", "WB_TB078", "-계지 +후박9·진피(물푸레)6"),
    ("WB_TB079", "WB_TB080", "-계지 +반하·목과·후박·초과"),
    ("WB_TB079", "WB_TB125", "-계지 +백작약·황금·후박·진피·목향"),
    ("WB_TB079", "WB_JW063", "복령36·계지30 핵심2미 (계령환)"),

    # 9) 한습온양·화위강역 계보
    ("WB_TB086", "WB_JW046", "백출22.5·건강22.5 환제 배량"),
    ("WB_TB086", "WB_TB084", "-감초 +부자·후박·진피 (양명한습)"),
    ("WB_TB086", "WB_TB131", "-인삼·감초 +부자6·복령9·후박6 (태음자리아만)"),
    ("WB_TB086", "WB_TB087", "-백출 +포부자1, 감초·건강 증량 (곽란궐역)"),
    ("WB_TB087", "WB_TB082", "-인삼 +인진호18 (음황사지궐)"),
    ("WB_TB087", "WB_TB083", "-인삼·감초 +촉초·총백·저담즙 (초부백통탕)"),
    ("WB_TB087", "WB_TB132", "+갱미15 (태음자리애역)"),
    ("WB_TB086", "WB_JW047", "-건강 +복령6·생강·대조 (사군자탕)"),
    ("WB_JW047", "WB_TB183", "+진피·당귀·계지 (가미이공탕)"),
    ("WB_JW047", "WB_TB191", "+백편두·의이인·사인·길경·건강·육두구 (가미삼령백출산)"),
    ("WB_JW047", "WB_JW075", "+반하·진피·담남성·포부자 (성부육군탕)"),
    ("WB_JW047", "WB_JW082", "-생강·대조 +산약9·백편두9 (육신탕)"),
    ("WB_JW047", "WB_TB120", "+황기·당귀·진피·승마·시호 (보중익기탕)"),
    ("WB_TB120", "WB_TB135", "-백출·시호·생강·대조 +백작약9·방풍1.5 (기허하함)"),
    ("WB_TB085", "WB_TB172", "-생강·계지 +포부자9·건강9 (출부강령탕)"),
    ("WB_TB172", "WB_TB182", "-복령 +인삼6·후박9·진피9 (출부탕)"),
    ("WB_TB085", "WB_TB038", "-복령·생강 +건강9·부자9 (계지강부탕)"),
    ("WB_TB172", "WB_TB170", "-백출·건강 +녹용15·토사자9·초과3 (녹부탕)"),
    ("WB_TB170", "WB_TB171", "-초과 +창출6·소회향6, 토사자30 (안신탕)"),
    ("WB_TB170", "WB_TB186", "-복령·토사자·초과 +인삼·당귀·계지·촉칠 (부양탕)"),
    ("WB_TB102", "WB_TB025", "+후박9·행인9 (습체상중초)"),
    ("WB_TB102", "WB_TB077", "-생강 +목통24·후박9·황련3 (반령탕)"),
    ("WB_TB102", "WB_JW085", "-생강 +진피·죽여·지실·감초 (온담탕)"),
    ("WB_JW085", "WB_TB095", "진피·죽여 +시체(녹두)14·생강4.5 (신제귤피죽여탕)"),
    ("WB_JW085", "WB_JW076", "-복령·지실·감초 +황련4.5"),
    ("WB_TB118", "WB_TB119", "+반하·초과·진피·청피 (가미로강음)"),
    ("WB_TB122", "WB_TB123", "+건강6·진피6 (학질겸한습)"),
    ("WB_TB122", "WB_TB133", "-반하·생강·대조·감초 +백작약·당귀·목단피·산사"),
    ("WB_TB151", "WB_TB152", "-건강 +인삼9·감초9 (도화죽)"),

    # 10) 청영·개규삼보·서각량혈 계보
    ("WB_TB026", "WB_TB013", "-생지황·단삼·황련·은화 +연자심 (청궁탕)"),
    ("WB_TB013", "WB_TB075", "+금은화9·지모6·죽력6 (가미청궁탕)"),
    ("WB_TB013", "WB_TB033", "-연자심·맥문동 +금은화6·적소두피9"),
    ("WB_TB013", "WB_TB014", "우황·사향·빙편·수우각·황련·황금·치자·울금·주사·진주 (안궁우황환)"),
    ("WB_JW042", "WB_TB014", "+수우각·진주·빙편·사향 (개규성신 강화)"),
    ("WB_TB013", "WB_TB015", "석고·한수석·활석·자석·수우각·영양각·현삼·망초·사향 (자설단)"),
    ("WB_TB016", "WB_JW043", "+침향6·빙편6 (지보단 화탁개규)"),
    ("WB_TB013", "WB_TB016", "수우각·대모/영양각·호박·주사·우황·사향 (국방지보단)"),
    ("WB_TB026", "WB_JW004", "+판람근·황금·석창포·향시·천화분·자초 (신서단)"),
    ("WB_TB026", "WB_TB148", "생지황30·수우각9 +백작약9·목단피9 (서각지황탕)"),
    ("WB_TB148", "WB_TB011", "-작약·목단피 +석고30·지모·현삼·갱미·감초 (화반탕)"),
    ("WB_TB011", "WB_JW005", "+황련·황금·치자·연교·적작약·목단피·길경·죽엽 (청온패독음)"),
    ("WB_JW045", "WB_JW093", "-목통 +당귀6·황련1.5·주사 (주사안신환)"),

    # 11) 복맥(일·이·삼갑)·정풍주·청호별갑 계보
    ("WB_JW022", "WB_TB138", "-인삼·계지·생강·대조 +백작약18 (가감복맥탕)"),
    ("WB_TB138", "WB_TB159", "+인삼9 (가감복맥탕잉용삼)"),
    ("WB_TB138", "WB_TB139", "-마자인 +용골12·모려24 (구역탕)"),
    ("WB_TB140", "WB_TB141", "+가감복맥탕(거마인) 자음기질 결합"),
    ("WB_TB138", "WB_TB141", "-마자인 +모려30 (일갑복맥탕)"),
    ("WB_TB141", "WB_TB144", "+별갑24·마자인9, 모려15 (이갑복맥탕)"),
    ("WB_TB144", "WB_TB145", "+귀판30 (삼갑복맥탕)"),
    ("WB_TB145", "WB_TB147", "+계자황1.5·오미자2.3 (대정풍주)"),
    ("WB_TB145", "WB_TB146", "귀판18·아교15·계자황3 정련 (소정풍주)"),
    ("WB_TB147", "WB_TB192", "+숙지황·인삼·복령·구기자·봉밀 (전흡대생고)"),
    ("WB_TB145", "WB_JW089", "귀판·별갑·모려 +백강잠·선퇴·지충·당귀 (삼갑산)"),
    ("WB_TB138", "WB_TB158", "-아교·마자인 +인삼6 (호양화음탕)"),
    ("WB_TB138", "WB_TB143", "생지황12 +별갑15·청호6·지모6·목단피9 (청호별갑탕)"),
    ("WB_TB143", "WB_TB121", "-생지황 +상엽6·천화분6 (중초청호별갑탕)"),
    ("WB_TB142", "WB_TB134", "-계자황 +생지황12·감초4.5, 백작약15"),
    ("WB_TB142", "WB_TB164", "-황금·작약·계자황 +오매9·맥문동9·생지황9 (연매탕)"),
    ("WB_TB164", "WB_TB165", "+촉초·건강·인삼·반하·황금·백작약·지실 (초매탕)"),
    ("WB_TB165", "WB_TB187", "-인삼·황금·지실 +계지·복령 (감미오매환법)"),
    ("WB_JW030", "WB_JW029", "-계자황 +지모36 (한후백합병)"),
    ("WB_JW030", "WB_JW032", "-계자황 +생지황21 (불경토하 백합원방)"),
    ("WB_JW033", "WB_JW031", "+대자석3 (하후백합병)"),
    ("WB_TB161", "WB_TB162", "+계지탕 5미 합방 (반하계지탕)"),

    # 12) 온역막원(달원음)·승강산(치온15방) 계보
    ("WB_YL01", "WB_YL02", "+대황6·갈근6·강활4·시호4 (표리삼소)"),
    ("WB_YL01", "WB_JW011", "+활석·시호·곽향·창출·반하·석창포 (설씨막원습조)"),
    ("WB_YL01", "WB_YL10", "반하·곽향·복령·진피·백출·건강·감초"),
    ("WB_YL01", "WB_YL15", "+당귀·황련·대황·목향 -지모·초과 (오씨작약탕)"),
    ("WB_YL13", "WB_YL08", "-생강·대조 +지모6·천화분8 (시호청조탕)"),
    ("WB_YL08", "WB_YL05", "+생지황10·당귀6·백작약6 (시호양영탕)"),
    ("WB_YL04", "WB_YL05", "+시호6·황금5 (여열미진 양영)"),
    ("WB_YL04", "WB_YL06", "-천화분·진피·감초 +대황6·지실4·후박4 (승기양영탕)"),
    ("WB_YL04", "WB_YL07", "-생지황·감초 +과루실9·패모6·소자6 (루패양영탕)"),
    ("WB_YL04", "WB_YL09", "-지모·천화분·진피·감초 +인삼6·건강5·포부자4 (삼부양영탕)"),
    ("WB_YL04", "WB_YL12", "-천화분 +인삼6·맥문동6·오미자6 (인삼양영탕)"),
    ("WB_YL01", "WB_YLS01", "백강잠6·선퇴3·강황9·대황12 (승청강탁 총방)"),
    ("WB_YLS01", "WB_YLS02", "+금은화·연교·생지황·지모·황금·황련 (청화탕)"),
    ("WB_YLS01", "WB_YLS03", "+석고18·현삼9·지모·황금·황련·치자·목단피 (방향음)"),
    ("WB_YLS01", "WB_YLS05", "+생지황·황금·치자·연교·감초 (소청량산)"),
    ("WB_YLS05", "WB_YLS04", "-연교 +맥문동9·황련5·황백5 (대청량산)"),
    ("WB_YLS01", "WB_YLS06", "+황금·황련·현삼·판람근·연교·우방자·길경·박하·마발 (증손보제소독음)"),
    ("WB_TB017", "WB_YLS06", "+승강산 4미·황금·황련"),
    ("WB_YLS01", "WB_YLS07", "+석고·활석·백작약·황금·연교·형개·박하·감초 (증손쌍해산)"),
    ("WB_YLS01", "WB_YLS08", "+연교·치자·황금·망초·죽엽·박하·감초 (가미량격산)"),
    ("WB_YLS01", "WB_YLS09", "+석고20·황금·황련·황백·치자·향시 (증손삼황석고탕)"),
    ("WB_YLS01", "WB_YLS10", "+시호·황금·반하·지실·백작약 (증손대시호탕)"),
    ("WB_YLS01", "WB_YLS11", "+활석15·망초·지실·후박·시호·황금·감초 (가감육일순기탕)"),
    ("WB_YLS11", "WB_YLS12", "-시호·황금·감초 +현삼9·황련5·치자6 (가미육일순기탕)"),
    ("WB_YLS01", "WB_YLS13", "+망초·지실·후박·황금·황련·황백·치자 (해독승기탕)"),
    ("WB_YLS01", "WB_YLS14", "+생지황·당귀·마자인·도인·지실·망초 (윤조승기탕)"),
    ("WB_YLS01", "WB_YLS15", "+생지황·인삼·당귀·후박·지실·망초·감초 (양씨가미황룡탕)"),
    ("WB_JW092", "WB_TB126", "+인삼5.1 (활인패독산)"),

    # --- 현대 전문임상 10인 전집 내부 진화 계보 (무순환 정방향 계보) ---
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_09_Tuomin_Tang", "+목단피·생지황·적작약 (혈열풍조 탈민)"),
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_10_Tuomin_Zhiti", "+백지·세신 (알레르기 비염 통규)"),
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_14_Tuomin_Pingchuan", "+마황·행인 (알레르기 천식 평천)"),
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_15_Tuomin_Xiaofeng", "+계지·백작약 (만성 두드러기 조영위)"),
    ("GD01_WangQi_03_Qixu_Tiaoti", "GD01_WangQi_24_Yupingfeng_Qixu_Fang", "+계지·백작약·대조 (기허고표)"),
    ("GD01_WangQi_01_Yangxu_Tiaoti", "GD01_WangQi_16_Shengjing_Zanyu", "+구기자·단삼·오미자 (보신생정)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_02_Nizhuan_Changhua", "+삼릉·현호색·지룡·인삼 (장상피화생 역전)"),
    ("GD02_LiDiangui_02_Nizhuan_Changhua", "GD02_LiDiangui_14_Yixian_Jiedu", "+황기18·전갈3 (중증 이형증생 파어)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_03_Huazhuo_Baowei", "+북사삼·석곡·백합·백작약 (위음휴손 보위)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_04_Huazhuo_Xiaoji", "+와릉자·반하·패모·삼릉 (위용종 소적)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_08_Banxia_Xiexin_Huazhuo", "+당삼·반하·건강 (한열착잡 심하비)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_11_Shashi_Youmen", "+과루실·백작약 (헬리코박터 청유)"),
    ("GD03_LvRenhe_03_Zhixiao_Pingtang", "GD03_LvRenhe_02_Zhixiao_Baoshen", "+황기·여정자·호장근·산수유 (신락보호)"),
    ("GD03_LvRenhe_02_Zhixiao_Baoshen", "GD03_LvRenhe_01_Zhixiao_Tongmai", "+수질·지룡·익모초·현삼 (신락미형징가 파어)"),
    ("GD03_LvRenhe_01_Zhixiao_Tongmai", "GD03_LvRenhe_07_Zhixiao_Xiezhuo", "+대황·토복령·반하 (신부전 설탁배독)"),
    ("GD03_LvRenhe_02_Zhixiao_Baoshen", "GD03_LvRenhe_05_Zhixiao_Mingmu", "+구기자·국화·하고초·포황 (당뇨망막)"),
    ("GD03_LvRenhe_01_Zhixiao_Tongmai", "GD03_LvRenhe_06_Zhixiao_Huoluo", "+백작약·현호색·모과·계지 (당뇨신경병증)"),
    ("GD04_XiaGuicheng_01_Jingqi_Huoxue", "GD04_XiaGuicheng_02_Jinghou_Ziyin", "행경기→경후초기 자음양혈 전환"),
    ("GD04_XiaGuicheng_02_Jinghou_Ziyin", "GD04_XiaGuicheng_08_Jinghou_Zhongqi", "+토사자·단삼 (경후중기 음중겸양)"),
    ("GD04_XiaGuicheng_08_Jinghou_Zhongqi", "GD04_XiaGuicheng_03_Jinghou_Culuan", "+파극천·여정자 (경후말기 촉난포)"),
    ("GD04_XiaGuicheng_03_Jinghou_Culuan", "GD04_XiaGuicheng_04_Jingjian_Pailuan", "+단삼·적작약·익모초·홍화·계지 (보신활혈 촉배란)"),
    ("GD04_XiaGuicheng_04_Jingjian_Pailuan", "GD04_XiaGuicheng_05_Jingqian_Zhuyang", "+당삼·백출·음양곽·산약 (경전전반 조양)"),
    ("GD04_XiaGuicheng_05_Jingqian_Zhuyang", "GD04_XiaGuicheng_06_Jingqian_Qingxin", "조구등·시호·단피·치자·황련 (경전후반 청심소간)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_02_Ziyin_Shengjin", "+백합·석곡·생지황·상엽 (방사선 폐음복구)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_03_Wenyang_Kangai", "+토사자·파극천·당삼·영지 (비신양허 항암)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_05_Qingre_Sanjie", "+동충하초·과루실·황금·패모 (담열폐암)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_07_Fangzhuanyi", "+영지·삼칠근 (항전이 면역감시)"),
    ("GD06_ZhangDaning_01_Bushen_Huoxue", "GD06_ZhangDaning_02_Shenshuai_Paidu", "+대황·토복령·동충하초 (만성신부전 배독)"),
    ("GD06_ZhangDaning_01_Bushen_Huoxue", "GD06_ZhangDaning_03_Tangshen_Kang", "+당삼·익모초·여정자·삼칠 (당뇨신병)"),
    ("GD06_ZhangDaning_01_Bushen_Huoxue", "GD06_ZhangDaning_06_Bushen_Shexue", "+백모근·선학초·포황·단피 (혈뇨단백뇨)"),
    ("GD06_ZhangDaning_02_Shenshuai_Paidu", "GD06_ZhangDaning_20_Guanchang_Paidu", "+모려30·황금9 (장신축 배독)"),
    ("GD07_ZhouZhongying_01_Xiaoai_Jiedu", "GD07_ZhouZhongying_07_Sanqi_Kangliu", "+백출·북사삼·삼칠 (부정화담소류)"),
    ("GD07_ZhouZhongying_01_Xiaoai_Jiedu", "GD07_ZhouZhongying_13_Feiai_Aidu", "+북사삼·패모·행인 (폐암암독)"),
    ("GD07_ZhouZhongying_01_Xiaoai_Jiedu", "GD07_ZhouZhongying_14_Ganai_Aidu", "+별갑·단삼·울금·시호 (간암암독)"),
    ("GD07_ZhouZhongying_02_Liangxue_Sanyu", "GD07_ZhouZhongying_09_Yure_Huang_Tuuhuang", "+인진호24·울금·치자 (어열퇴황)"),
    ("GD07_ZhouZhongying_02_Liangxue_Sanyu", "GD07_ZhouZhongying_12_Chuxuere_Qingwen", "+석고30·황금·황련 (출혈열 기혈양청)"),
    ("GD08_DengTietao_04_Wuzhi_Jianpi", "GD08_DengTietao_01_Qiangji_Jianli", "오지모도30·황기30 +승마·시호 (중증근무력증)"),
    ("GD08_DengTietao_01_Qiangji_Jianli", "GD08_DengTietao_11_Weixiang_Qiangji", "황기45·인삼12 배량 (근무력 위기 구급)"),
    ("GD08_DengTietao_04_Wuzhi_Jianpi", "GD08_DengTietao_03_Jianpi_Yangxin", "+인삼·계지·단삼·맥동·오미자 (심비양허 심부전)"),
    ("GD08_DengTietao_04_Wuzhi_Jianpi", "GD08_DengTietao_05_Wuzang_Qiangjin", "+숙지황·산약·파극천·음양곽 (운동신경원)"),
    ("GD09_ZhuLiangchun_01_Yishen_Juanbi", "GD09_ZhuLiangchun_09_Qiangzhi_Jizhu", "+녹용6·전갈3·천궁 (강직성척추염 장독)"),
    ("GD09_ZhuLiangchun_01_Yishen_Juanbi", "GD09_ZhuLiangchun_02_Tongfeng_Xiezhuo", "토복령30·의이인20·차전자·황백 (통풍설탁)"),
    ("GD09_ZhuLiangchun_01_Yishen_Juanbi", "GD09_ZhuLiangchun_03_Fufang_Xianlingpi", "+황기·여정자·토사자 -충류약 (온신면역 유지)"),
    ("GD10_ZhangXuewen_01_Naoqiaotong", "GD10_ZhangXuewen_07_Naogeng_Jixing", "+천마10·대황6 (급성뇌경색 수어통부)"),
    ("GD10_ZhangXuewen_01_Naoqiaotong", "GD10_ZhangXuewen_02_Qingnao_Tongluo", "+천마·조구등·하고초·차전자 (간열풍양 로뇌수어)"),
    ("GD10_ZhangXuewen_01_Naoqiaotong", "GD10_ZhangXuewen_03_Xiaozhongfeng", "+황기20·삼칠·천마·반하 (TIA 익기활혈)"),
    ("GD10_ZhangXuewen_03_Xiaozhongfeng", "GD10_ZhangXuewen_09_Zhongfeng_Huifu", "황기30 +당귀·우슬·모과 (회복기 신경가소성)"),

    # ==========================================================================
    # Multi-Cluster Hybrid / 합방 / Cross-Lineage Bridge Edges (Shanghan 273방)
    # ==========================================================================
    # 1) 계지탕 계보 <--> 시호탕 계보 (태양·소양 병병 / 화해표리)
    ("SH001_Gyeji_Tang", "SH031_Siho_Gyeji_Tang", "+소시호탕 반량 합방 (태양·소양 병병)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P5_Siho_Geoinsam_Ga_Gyeji_Tang", "+시호·황금·반하 (표리쌍해)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P5_Siho_Geosam_Ga_Gyeji_Tang", "+시호·황금·반하 (시호거삼가계지)"),
    ("SJ_P1_Gyeji_Ga_Yonggol_Moryeo_Tang", "SH032_Siho_Ga_Yonggol_Moryeo_Tang", "+소시호·복령·대황 -작약·감초 (삼양병치)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH033_Siho_Gyeji_Geongang_Tang", "+시호·황금·과루근·건강·모려 (소양겸양허)"),
    ("SH007_Gyeji_Gamcho_Tang", "SJ_P4_Sayeok_Ga_Gyeji_San", "+시호·지실·작약 (사역산+계지)"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SH080_Sayeok_San", "+시호6·지실6 (작약감초+소간이기)"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SJ_P5_Siho_Geohwanggeum_Ga_Jakyak_Tang", "+소시호 거황금 (복중급통)"),

    # 2) 계지탕 계보 <--> 마황·청룡·월비 계보 (계마합방 · 영위쌍해)
    ("SH020_Mahwang_Tang", "SH011_Gyeji_Mahwang_Gakban_Tang", "+계지탕 반량 합방 (계마각반탕)"),
    ("SH020_Mahwang_Tang", "SH012_Gyeji_I_Mahwang_Il_Tang", "+계지탕 2 : 마황탕 1 합방"),
    ("SJ_P5_Wolbi_Tang", "SH013_Gyeji_I_Wolbi_Il_Tang", "+계지탕 2 : 월비탕 1 합방"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P2_Gobon_Mahwang_Tang", "+마황6·행인6 (고본마황탕)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SH022_Daecheongryong_Tang", "+마황12·석고16·행인4 (표한리열)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P1_Gyegang_Jocho_Hwangsinbu_Tang", "+마황·세신·포부자 (양허음응)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH020_Mahwang_Tang", "+마황6·행인6 (표실무한)"),
    ("SH006_Gyeji_Ga_Hubak_Haengja_Tang", "SJ_P2_Gobon_Mahwang_Tang", "-작약·후박 +마황6"),
    ("SH025_Mahwang_Buja_Gamcho_Tang", "SJ_P1_Gyejak_Jimo_Tang", "+계지·작약·백출·방풍·생강·지모 (풍습역절)"),
    ("SH015_Gyeji_Geo_Jakyak_Ga_Chokchil_Moryeo_Yonggol_Gunyeok_Tang", "SJ_P3_Moryeo_Tang", "-계지·생강·대조·용골 +마황8 (모려탕)"),

    # 3) 갈근탕 계보 <--> 계지탕 / 마황탕 / 사심탕 / 기역 계보
    ("SH020_Mahwang_Tang", "SH026_Galgeun_Tang", "-행인 +갈근8·작약4·생강6·대조8"),
    ("SH001_Gyeji_Tang", "SH026_Galgeun_Tang", "+갈근8·마황6 (태양항배강)"),
    ("SH017_Gyeji_Ga_Galgeun_Tang", "SH027_Galgeun_Ga_Banha_Tang", "+마황6·반하12 (태양양명 합병구토)"),
    ("SJ_P4_Sobanha_Tang", "SH027_Galgeun_Ga_Banha_Tang", "+갈근탕 합방 (항배강·구토)"),
    ("SH057_Banha_Sasim_Tang_SH", "SH028_Galgeun_Hwanggeum_Hwangnyeon_Tang_SH", "-반하·인삼·건강·대조 +갈근16 (협열하리)"),
    ("SJ_P7_Hwangnyeon_Bun", "SH028_Galgeun_Hwanggeum_Hwangnyeon_Tang_SH", "+갈근16·황금6"),

    # 4) 시호탕 계보 <--> 오령·이수 / 승기·대황 / 사심·황련 / 이중 / 사역 / 기역
    ("SH068_Oryeong_San_SH", "SJ_P5_Siryeong_Tang", "+소시호탕 7미 합방 (시령탕)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P5_Siryeong_Tang", "+소시호·사령 합방"),
    ("SH043_Soseunggi_Tang", "SH030_Daesiho_Tang", "-후박 +소시호(거인삼·감초)·작약 (소양·양명 합병)"),
    ("SH042_Daeseunggi_Tang", "SJ_P2_Daesiho_Ga_Mangcho_Tang", "-후박 +시호·황금·반하·작약·생강·대조"),
    ("SH044_Jowi_Seunggi_Tang", "SH034_Siho_Ga_Mangcho_Tang", "-대황 +소시호탕 합방 (흉협만·조열)"),
    ("SJ_P2_Daehwang_Gamcho_Tang", "SH032_Siho_Ga_Yonggol_Moryeo_Tang", "-감초 +소시호·계지·복령·용골·모려"),
    ("SH070_Bokryeong_Gamcho_Tang", "SH032_Siho_Ga_Yonggol_Moryeo_Tang", "-감초 +소시호·용골·모려·대황"),
    ("SH070_Bokryeong_Gamcho_Tang", "SJ_P5_Siho_Geohwanggeum_Ga_Bokryeong_Tang", "-계지 +시호·반하·인삼·대조"),
    ("SH093_Gamcho_Geongang_Tang", "SH033_Siho_Gyeji_Geongang_Tang", "+시호·황금·계지·과루근·모려"),
    ("SH093_Gamcho_Geongang_Tang", "SJ_P4_Sayeok_Ga_Omi_Geongang_San", "+시호·지실·작약·오미자"),
    ("SH091_Jakyak_Gamcho_Buja_Tang", "SJ_P4_Sayeok_Ga_Buja_San", "+시호6·지실6 (사역산+부자)"),
    ("SH055_Saenggang_Sasim_Tang", "SH029_Sosiho_Tang_SH", "-황련·건강 +시호12 (화해↔화위소비)"),
    ("SH060_Hwanggeum_Ga_Banha_Saenggang_Tang", "SH029_Sosiho_Tang_SH", "-작약 +시호12·인삼6"),
    ("SH060_Hwanggeum_Ga_Banha_Saenggang_Tang", "SH031_Siho_Gyeji_Tang", "+시호12·계지6·인삼6"),
    ("SH056_Gamcho_Sasim_Tang", "SJ_P5_Siho_Geosamgangjo_Ga_Omi_Geongang_Tang", "-황련·대조 +시호12·오미자6"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SH029_Sosiho_Tang_SH", "+시호12·황금6·반하12"),
    ("SJ_P4_Sobanha_Ga_Bokryeong_Tang", "SJ_P5_Siho_Geohwanggeum_Ga_Bokryeong_Tang", "+시호·인삼·감초·대조"),

    # 5) 계지탕 계보 <--> 건중·황기 / 오령·영계 / 사역·부자 / 이중 / 승기 / 백호 / 기역 / 활혈
    ("SH001_Gyeji_Tang", "SH008_Sogeonjung_Tang", "작약6→12 +교이36 (소건중탕)"),
    ("SH001_Gyeji_Tang", "SJ_P7_Hwanggi_Geonjung_Tang", "작약12 +교이36·황기6"),
    ("SH001_Gyeji_Tang", "SJ_P7_Hwanggi_Gyeji_Omul_Tang", "-감초4 +황기6, 생강6→12 (혈비)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SH096_Jagamcho_Tang", "+생지황·맥문동·인삼·아교·마자인"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P3_Banggi_Hwanggi_Ga_Gyeji_Tang", "+방기·황기·백출 (풍수맥부)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "+복령8·백출6 (영계출감탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH010_Bokryeong_Gyeji_Gamcho_Daejo_Tang", "+복령16·대조11 (영계감조탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH070_Bokryeong_Gamcho_Tang", "+복령6·생강6 (복령감초탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SJ_P5_Yeonggye_Migam_Tang", "+복령8·오미자6 (영계미감탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SJ_P3_Banggi_Bokryeong_Tang", "+방기·황기·복령 (방기복령탕)"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P1_Gyeji_Geo_Jakyak_Ga_Yeongchul_Tang", "+생강6·대조8"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SH014_Gyeji_Geo_Gye_Ga_Bokryeong_Baekchul_Tang", "-계지 +작약6·생강6·대조8"),
    ("SH005_Gyeji_Geo_Jakyak_Ga_Buja_Tang", "SH088_Gyeji_Buja_Tang", "계지6→8·포부자3→7.5 (풍습신통)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH087_Gamcho_Buja_Tang", "+백출6·포부자5 (감초부자탕)"),
    ("SJ_P2_Daeodujeon", "SJ_P5_Odu_Gyeji_Tang", "+계지탕 합방 (오두계지탕)"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SJ_P7_Tongmaek_Sayeok_Ga_Jakyak_Tang", "+건강6·포부자3 (통맥사역가작약)"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SJ_P5_Odu_Tang", "+대오두전·마황·황기 (오두탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH092_Gyeji_Insam_Tang", "+건강6·백출6·인삼6 (계지인삼탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SJ_P6_Ijung_Geochul_Ga_Gyeji_Tang", "+건강6·인삼6 (표리양허)"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SH009_Gyeji_Singa_Tang", "+계지6·작약8 (신가탕)"),
    ("SJ_P2_Daehwang_Gamcho_Tang", "SH019_Gyeji_Ga_Daehwang_Tang", "+계지6·작약12·생강6·대조8 (태음대실통)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P7_Hubak_Chilmul_Tang", "+후박삼물탕 합방 (후박칠물탕)"),
    ("SH004_Gyeji_Geo_Jakyak_Tang", "SJ_P7_Hubak_Chilmul_Geodaehwang_Tang", "+후박16·지실10"),
    ("SH007_Gyeji_Gamcho_Tang", "SH045_Dohaek_Seunggi_Tang", "+대황8·망초4·도인6 (도인승기탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SJ_P3_Baekho_Ga_Gyeji_Tang", "+석고32·지모12·갱미26 (백호가계지탕)"),
    ("SH007_Gyeji_Gamcho_Tang", "SH103_Banha_San_Geup_Tang", "+반하6 (반하산급탕)"),
    ("SH094_Jakyak_Gamcho_Tang_SH", "SH059_Hwanggeum_Tang", "+황금6·대조8 (황금탕)"),
    ("SJ_P2_Danggwi_Geonjung_Tang", "SH081_Danggwi_Sayeok_Tang", "-생강 +세신6·목통6 (당귀사역탕)"),
    ("SJ_P2_Danggwi_Geonjung_Tang", "SH082_Danggwi_Sayeok_Ga_Osuyu_Saenggang_Tang", "+세신6·목통6·오수유8"),
    ("SH083_Osuyu_Tang", "SH082_Danggwi_Sayeok_Ga_Osuyu_Saenggang_Tang", "-인삼 +당귀사역탕 합방"),
    ("SJ_P2_Danggwi_Geonjung_Ga_Jihwang_Agyo_Tang", "SJ_P2_Gunggwi_Gyoae_Tang", "-계지·생강·대조 +천궁6·애엽6"),
    ("SJ_P2_Danggwi_Geonjung_Tang", "SJ_P5_Ongyeong_Tang", "-대조 +천궁·목단피·아교·맥동·반하·인삼·오수유"),
    ("SJ_P1_Gyeji_Geo_Jakyak_Ga_Johyeop_Tang", "SJ_P6_Johyeop_Hwan", "-계지·생강·감초 +봉밀 (조협환)"),

    # 6) 마황·청룡·월비 <--> 백호·석고 / 사역·부자 / 오령·이수 / 기역 / 이중
    ("SH065_Baekho_Tang", "SH022_Daecheongryong_Tang", "-지모·갱미 +마황12·계지·행인·생강·대조"),
    ("SH065_Baekho_Tang", "SH021_Mahwang_Haengin_Gamcho_Seokgo_Tang", "-지모·갱미 +마황8·행인6 (마행감석탕)"),
    ("SH065_Baekho_Tang", "SJ_P5_Wolbi_Tang", "-지모·갱미 +마황12·생강6·대조11 (월비탕)"),
    ("SH065_Baekho_Tang", "SJ_P4_Socheongryong_Ga_Seokgo_Tang", "-지모·갱미 +소청룡탕 합방"),
    ("SH072_Sayeok_Tang", "SH025_Mahwang_Buja_Gamcho_Tang", "-건강3 +마황4 (소음표한)"),
    ("SH088_Gyeji_Buja_Tang", "SJ_P1_Gyegang_Jocho_Hwangsinbu_Tang", "+마황4·세신4 (계강조초황신부탕)"),
    ("SH024_Mahwang_Seshin_Buja_Tang", "SJ_P3_Daehwang_Buja_Seshin_Tang", "-마황4 +대황6 (온하한적)"),
    ("SH072_Sayeok_Tang", "SJ_P4_Socheongryong_Geoma_Buja_Tang", "+계지·작약·반하·세신·오미자"),
    ("SJ_P7_Tongmaek_Sayeok_Ga_Jakyak_Tang", "SJ_P4_Socheongryong_Geoma_Buja_Tang", "+계지·반하·세신·오미자"),
    ("SH023_Socheongryong_Tang", "SJ_P5_Yeonggam_Gangmisinha_Tang", "-마황·계지·작약 +복령8 (지음변방)"),
    ("SJ_P4_Socheongryong_Geoma_Ga_Bokryeong_Tang", "SJ_P5_Yeonggam_Gangmisinha_Tang", "-계지·작약 (영감강미신하탕)"),
    ("SJ_P4_Socheongryong_Geoma_Ga_Haengin_Tang", "SJ_P5_Yeonggam_Gangmisin_Hain_Tang", "-계지·작약 +복령8"),
    ("SJ_P5_Yeonggam_Gangmisin_Hain_Tang", "SJ_P7_Hubak_Mahwang_Tang", "-복령·감초 +마황·석고·후박·소맥"),
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SJ_P3_Mahwang_Gachul_Tang", "-복령 +마황6·행인6 (마황가출탕)"),
    ("SJ_P7_Hwanhon_Tang", "SJ_P4_Bokryeong_Haengin_Gamcho_Tang", "-마황 +복령6 (복령행인감초탕)"),
    ("SH020_Mahwang_Tang", "SJ_P3_Banha_Mahwang_Hwan", "-계지·행인·감초 +반하8 (반하마황환)"),
    ("SJ_P4_Sobanha_Tang", "SJ_P5_Wolbi_Ga_Banha_Tang", "+월비탕 합방 (월비가반하탕)"),
    ("SJ_P4_Sobanha_Tang", "SJ_P4_Sagan_Mahwang_Tang", "+마황·사간·세신·오미·대조"),
    ("SJ_P6_Ijung_Geochul_Ga_Gyeji_Tang", "SJ_P5_Sokmyeong_Tang", "+마황·석고·행인·당귀·천궁 (속명탕)"),

    # 7) 이중탕 <--> 사역·부자 / 오령·이수 / 사심·황련 / 건중 / 백호 / 기역
    ("SH072_Sayeok_Tang", "SJ_P4_Buja_Ijung_Tang", "+인삼4·백출4 (부자이중탕)"),
    ("SH073_Sayeok_Ga_Insam_Tang", "SJ_P4_Buja_Ijung_Tang", "+백출4 (부자이중)"),
    ("SH073_Sayeok_Ga_Insam_Tang", "SJ_P6_Ijung_Geochul_Ga_Buja_Tang", "동일 4미 배량 (사역가인삼↔이중거출가부자)"),
    ("SJ_P7_Tongmaek_Sayeok_Ga_Insam_Tang", "SJ_P6_Ijung_Geochul_Ga_Buja_Tang", "건강 배량 호응"),
    ("SJ_P4_Buja_Ijung_Tang", "SH079_Bokryeong_Sayeok_Tang", "-백출 +복령12 (복령사역탕)"),
    ("SJ_P5_Yeonggang_Chulgam_Tang", "SH079_Bokryeong_Sayeok_Tang", "-백출 +인삼2·포부자2.5 (복령+사역+인삼)"),
    ("SH093_Gamcho_Geongang_Tang", "SH084_Ijung_Hwan", "+인삼6·백출6 (이중탕)"),
    ("SH084_Ijung_Hwan", "SJ_P5_Yeonggang_Chulgam_Tang", "-인삼6 +복령8 (영강출감탕)"),
    ("SJ_P5_Yeonggang_Chulgam_Tang", "SJ_P5_Ijung_Ga_Bokryeong_Tang", "+인삼6 (이중가복령탕)"),
    ("SH084_Ijung_Hwan", "SH061_Geongang_Hwangnyeon_Hwanggeum_Insam_Tang", "-백출·감초 +황금6·황련6 (한열착잡)"),
    ("SJ_P6_Ijung_Geochul_Ga_Gyeji_Tang", "SH058_Hwangnyeon_Tang", "+황련6·반하12·대조8 (황련탕)"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SH096_Jagamcho_Tang", "+계지·생지황·맥문동·아교·마자인"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SJ_P3_Maekmundong_Tang", "-생강 +맥문동15·반하10·갱미10"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SH062_Seonbok_Daejaseok_Tang", "+반하12·선복화6·대자석2"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SJ_P2_Gyulpi_Jukyeo_Tang", "+진피16·죽여8 (귤피죽여탕)"),
    ("SJ_P4_Saenggang_Gamcho_Tang", "SH083_Osuyu_Tang", "-감초 +오수유10 (오수유탕)"),
    ("SJ_P1_Geongang_Insam_Banha_Tang", "SH055_Saenggang_Sasim_Tang", "+황금·황련·감초·대조"),
    ("SJ_P1_Geongang_Insam_Banha_Tang", "SH063_Hubak_Saenggang_Banha_Gamcho_Insam_Tang", "-건강 +후박16·감초4"),
    ("SJ_P3_Banha_Geongang_San", "SJ_P1_Geongang_Insam_Banha_Tang", "+인삼6·생강6 (건강인삼반하탕)"),
    ("SJ_P2_Gyuljigang_Tang", "SJ_P4_Bokryeong_Eum", "+인삼·백출·복령 (복령음)"),

    # 8) 사역·부자·진무 <--> 오령·이수 / 건중 / 백호 / 기역 / 활혈
    ("SH090_Bokryeong_Gyeji_Baekchul_Gamcho_Tang", "SH085_Jinmu_Tang", "-계지·감초 +작약6·생강6·포부자3 (진무탕)"),
    ("SH014_Gyeji_Geo_Gye_Ga_Bokryeong_Baekchul_Tang", "SH085_Jinmu_Tang", "-감초·대조 +포부자3"),
    ("SJ_P5_Yeonggang_Chulgam_Tang", "SJ_P6_Jinmu_Geojakyak_Ga_Geongang_Tang", "-감초 +생강6·포부자3"),
    ("SJ_P3_Banggi_Hwanggi_Tang", "SH089_Baekchul_Buja_Tang", "-방기·황기 +포부자4.5 (출부자탕)"),
    ("SJ_P7_Hwanggi_Geonjung_Geodaejo_Ga_Bokryeong_Tang", "SH070_Bokryeong_Gamcho_Tang", "-황기·작약·교이"),
    ("SJ_P3_Maekmundong_Tang", "SJ_P4_Buja_Gaengmi_Tang", "-맥문동·인삼 +포부자3 (부자갱미탕)"),
    ("SH106_Gilgyeong_Tang", "SJ_P7_Tongmaek_Sayeok_Ga_Gilgyeong_Tang", "+건강6·포부자3"),
    ("SJ_P5_Uiiin_Buja_San", "SJ_P5_Uiiin_Buja_Paejang_San", "+패장10 (의이인부자패장산)"),

    # 9) 승기·함흉·대황 <--> 사심·황련 / 치자시탕 / 기역 / 오령·이수 / 활혈·어혈
    ("SH043_Soseunggi_Tang", "SH039_Chija_Hubak_Tang", "-대황8 +치자7 (치자후박탕)"),
    ("SH043_Soseunggi_Tang", "SJ_P6_Chija_Daehwang_Si_Tang", "-후박 +치자7·향시8 (치자대황시탕)"),
    ("SH044_Jowi_Seunggi_Tang", "SJ_P3_Daehwang_Soseok_Tang", "-감초 +황백6·치자4 (대황소석탕)"),
    ("SH040_Chija_Baekpi_Tang", "SJ_P3_Daehwang_Soseok_Tang", "-감초 +대황8·망초8 (황달습열)"),
    ("SH040_Chija_Baekpi_Tang", "SH109_Baekduong_Tang", "-치자·감초 +백두옹4·황련6·진피6"),
    ("SJ_P2_Daehwang_Gamcho_Tang", "SH053_Daehwang_Hwangnyeon_Sasim_Tang", "-감초 +황련4.5 (대황황련사심탕)"),
    ("SH072_Sayeok_Tang", "SH054_Buja_Sasim_Tang", "-건강·감초 +대황6·황련4.5·황금3 (부자사심탕)"),
    ("SJ_P3_Daehwang_Buja_Seshin_Tang", "SH054_Buja_Sasim_Tang", "-세신 +황련4.5·황금3 (한열병용)"),
    ("SH051_Sohamhyung_Tang", "SJ_P2_Gwaru_Haebaek_Banha_Tang", "-황련4 +해백6·백주 (과루해백반하탕)"),
    ("SH057_Banha_Sasim_Tang_SH", "SH051_Sohamhyung_Tang", "-황금·인삼·건강·감초·대조 +과루실6 (소함흉탕)"),
    ("SJ_P2_Gyeji_Saenggang_Jisil_Tang", "SJ_P7_Hubak_Chilmul_Tang", "+후박16·대황8·대조8·감초4"),
    ("SJ_P2_Gyeji_Saenggang_Jisil_Tang", "SJ_P6_Jisil_Haebaek_Gyeji_Tang", "-생강 +후박·과루실·해백"),
    ("SJ_P2_Gyulpi_Tang", "SJ_P2_Gyulpi_Daehwang_Bakcho_Tang", "-생강 +대황·망초"),
    ("SJ_P2_Daehwang_Gamcho_Tang", "SJ_P5_Yeonggam_Gangmisin_Hainhwang_Tang", "+복령·건강·오미·세신·반하·행인"),
    ("SJ_P6_Jisil_Jakyak_San", "SH052_Majain_Hwan", "+소승기탕·마자인10·행인6 (마자인환)"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SH045_Dohaek_Seunggi_Tang", "-복령·목단피·작약 +대황8·망초4·감초4"),
    ("SJ_P1_Gyeji_Bokryeong_Hwan", "SJ_P2_Daehwang_Mokdanpi_Tang", "-계지·복령·작약 +대황8·망초·동과자12"),
    ("SH046_Jeodang_Tang", "SJ_P7_Haeohyeol_Tang", "-수질·맹충 +지충·봉밀 (하어혈탕)"),
    ("SJ_P7_Haeohyeol_Tang", "SJ_P7_Togwageun_San", "-대황·도인 +계지·작약·토과근"),
    ("SH065_Baekho_Tang", "SJ_P3_Mokbanggi_Tang", "-지모·갱미·감초 +목방기6·계지4·인삼8"),
    ("SH097_Injinho_Tang", "SJ_P6_Injin_Oryeong_San", "-치자·대황 +오령산 5미 (인진오령산)"),
    ("SH106_Gilgyeong_Tang", "SJ_P3_Baenong_Tang", "+생강2·대조7 (배농탕)"),
    ("SJ_P6_Jisil_Jakyak_San", "SJ_P3_Baenong_San", "+길경2·계자황 (배농산)"),
    ("SJ_P6_Taeksa_Tang", "SJ_P2_Danggwi_Jakyak_San", "+당귀·천궁·작약·복령 (당귀작약산)"),
    ("SH059_Hwanggeum_Tang", "SJ_P2_Danggwi_San", "-감초·대조 +당귀·천궁·백출 (당귀산)"),
    ("SH070_Bokryeong_Gamcho_Tang", "SJ_P4_Sanjoin_Tang", "-계지·생강 +산조인·지모·천궁 (산조인탕)"),
    ("SH065_Baekho_Tang", "SJ_P4_Sanjoin_Tang", "-석고·갱미 +산조인·복령·천궁 (허번불면)"),

    # ==========================================================================
    # Multi-Cluster Hybrid / 합방 / Cross-Lineage Bridge Edges (Wenbing 317방)
    # ==========================================================================
    ("WB_TB002", "WB_TB026", "위분→영분 전변 (은교산→청영탕 투열전기)"),
    ("WB_TB041", "WB_TB026", "+서각·생지황·단삼·황련 (가감은교→청영탕)"),
    ("WB_TB041", "WB_TB013", "+현삼·연자심·맥동 (가감은교→청궁탕)"),
    ("WB_TB041", "WB_TB075", "+지모·죽여 (가감은교→가미청궁탕)"),
    ("WB_TB004", "WB_TB011", "+서각·현삼 (백호탕→화반탕 기영양청)"),
    ("WB_TB004", "WB_TB052", "+대황·망초 (백호승기 기분통부)"),
    ("WB_TB014", "WB_TB064", "+대황·망초 (안궁우황환+조위승기→우황승기탕)"),
    ("WB_JW043", "WB_TB064", "개규삼보+승기 통부개규 교차"),
    ("WB_TB056", "WB_TB138", "+자감초·백작약·아교·마자인 (증액→복맥 자음)"),
    ("WB_TB063", "WB_TB138", "신가황룡탕↔가감복맥탕 (자음응하 교차)"),
    ("WB_TB072", "WB_TB055", "+대황·망초 (소함흉+승기→승기합소함흉탕)"),
    ("WB_JW026", "WB_TB055", "+조위승기 합방 (승기합소함흉탕)"),
    ("WB_TB127", "WB_TB125", "+사령산 합방 (가감금작→사령합금작탕)"),
    ("WB_TB092", "WB_TB165", "+오매·작약 (인삼사심탕→초매탕 산감화음)"),
    ("WB_JW044", "WB_TB054", "-연교·치자·황금·박하·죽엽 (양격산↔조위승기탕)"),
    ("WB_JW044", "WB_YLS08", "+백강잠·선퇴·강황 (양격산→가미량격산)"),
    ("WB_YL11", "WB_YLS15", "+백강잠·선퇴·강황 (황룡탕→양씨가미황룡탕)"),
    ("WB_JW083", "WB_YLS13", "+승강산·지실·후박·망초 (삼황탕→해독승기탕)"),
    ("WB_TB069", "WB_YLS04", "+승강산 합방 (치자백피→대청량산)"),
    ("WB_JW078", "WB_JW079", "+오령산 합방 (평위산→위령탕)"),
    ("WB_JW069", "WB_YL10", "곽향·반하·진피·복령·후박 (곽향정기→반하곽향탕)"),
    ("WB_JW075", "WB_YL10", "+곽향·후박 (성부육군탕→반하곽향탕)"),
    ("WB_TB120", "WB_TB019", "+맥동·오미·황백·창출·택사·갈근 (보중익기→청서익기)"),
    ("WB_YL14", "WB_TB019", "황기·인삼·백출·진피·당귀·감초 (오씨황기→청서익기)"),
    ("WB_TB001", "WB_TB163", "+교이 (온병조변 계지탕→소건중탕)"),
    ("WB_TB001", "WB_TB162", "+반하 (계지탕→반하계지탕)"),
    ("WB_TB001", "WB_JW050", "+홍화 (계지탕→계지홍화탕)"),
    ("WB_YL13", "WB_TB123", "+건강·진피 (오씨시호탕→소시호가건강진피탕)"),
    ("WB_JW038", "WB_TB123", "-황련 +시호·진피 (생강사심↔소시호가건강진피)"),
    ("WB_JW021", "WB_TB047", "+시호·계지·오수유·연자·회향·목향 (시호계지각반 가감)"),
    ("WB_TB167", "WB_JW094", "+복령·구기자·우슬 (삼재탕→집령고)"),
    ("WB_JW063", "WB_TB085", "+건강·백출 (계령환→령강출계탕)"),
    ("WB_TB098", "WB_TB124", "후박·진피·복령·초과 (삼가감정기↔후박초과탕)"),
    ("WB_TB032", "WB_TB096", "후박·행인·반하·복령·의이인 (삼인탕↔일가감정기산)"),
    ("WB_TB032", "WB_JW084", "활석·인진·황금·목통·백두구 (삼인탕↔감로소독단)"),
    ("WB_TB026", "WB_TB138", "생지황·맥동 (청영탕→가감복맥탕 영분입하초)"),
]


# ==============================================================================
# 3. Overlapping Relationship-Network Sector Layout Definitions (2440 x 1720 Canvas)
# ==============================================================================
CANVAS_BY_TRADITION: Dict[str, Tuple[int, int]] = {
    "shanghan": (2440, 1720),
    "sasang": (2440, 1720),
    "wenbing": (2440, 1720),
    "modern_clinical": (2440, 1720),
}

# Clusters with strong hybrid/합방 sharing are positioned close together so halos & outer rings overlap
SHANGHAN_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "갈근탕 계보": (330.0, 410.0, "#3C5488", "SH026_Galgeun_Tang"),
    "계지탕 계보": (670.0, 520.0, "#C84B31", "SH001_Gyeji_Tang"),
    "건중·황기 계보": (810.0, 305.0, "#B85D19", "SH008_Sogeonjung_Tang"),
    "마황·청룡·월비 계보": (385.0, 845.0, "#2B6CB0", "SH020_Mahwang_Tang"),
    "백호·석고·맥문동 계보": (365.0, 1275.0, "#4A5568", "SH065_Baekho_Tang"),
    "사역·부자·진무 계보": (675.0, 1225.0, "#7B341E", "SH072_Sayeok_Tang"),
    "오령·저령·영계 이수 계보": (985.0, 865.0, "#2F6F9F", "SH068_Oryeong_San_SH"),
    "이중탕 계보": (1115.0, 1235.0, "#8C6D46", "SH084_Ijung_Hwan"),
    "시호탕 계보": (1115.0, 455.0, "#1F7A6E", "SH029_Sosiho_Tang_SH"),
    "사심·황련·황금 계보": (1535.0, 455.0, "#2A7B88", "SH057_Banha_Sasim_Tang_SH"),
    "치자시탕 계보": (1935.0, 365.0, "#B7791F", "SH035_Chija_Si_Tang"),
    "반하·귤피·후박 기역 계보": (1455.0, 865.0, "#5B7FA6", "SJ_P4_Sobanha_Tang"),
    "승기·함흉·대황 계보": (1920.0, 805.0, "#9B2C2C", "SH043_Soseunggi_Tang"),
    "활혈·어혈·부인·잡병 계보": (1645.0, 1275.0, "#6B46C1", "SJ_P1_Gyeji_Bokryeong_Hwan"),
}

SASANG_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "동의수세보원·태양인": (340.0, 350.0, "#B85D19", "SS_TY01_Ogapi_Jangcheok_Tang"),
    "동의수세보원·소양인": (1080.0, 430.0, "#2B6CB0", "SS_SY01_Hyeongbang_Paedok_San"),
    "고전 원류 모방(상한·후세방)": (1800.0, 350.0, "#4A5568", "SH001_Gyeji_Tang"),
    "동의수세보원·태음인": (640.0, 1180.0, "#1F7A6E", "SS_TE01_Taeeum_Jowi_Tang"),
    "동의수세보원·소음인": (1740.0, 1100.0, "#C84B31", "SS_SE04_Hwanggi_Gyeji_Tang"),
}

WENBING_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "온병·은교·상국 신량해표 계보": (410.0, 385.0, "#1F7A6E", "WB_TB002"),
    "온병·상행·사삼맥동 추조윤폐 계보": (375.0, 805.0, "#2F6F9F", "WB_TB042"),
    "온병·백호·청서 기분청열 계보": (835.0, 415.0, "#C84B31", "WB_TB004"),
    "온병·청영·개규삼보·서각량혈 계보": (765.0, 885.0, "#A8324A", "WB_TB026"),
    "온병·복맥(일·이·삼갑)·정풍주·청호별갑 계보": (745.0, 1305.0, "#6B46C1", "WB_TB138"),
    "온병·승기·증액 자음통부 계보": (1225.0, 525.0, "#9B2C2C", "WB_TB056"),
    "온병·온역막원(달원음)·승강산(치온15방) 계보": (1435.0, 345.0, "#B85D19", "WB_YL01"),
    "온병·사심·치자 고신통강 계보": (1245.0, 965.0, "#B7791F", "WB_JW039"),
    "온병·삼인·선비 삼초습온 계보": (1845.0, 445.0, "#2A7B88", "WB_TB032"),
    "온병·정기산(1~5가감)·방향화습 계보": (1955.0, 865.0, "#3C5488", "WB_JW069"),
    "온병·감로소독·설씨습열·분소이수 계보": (1595.0, 1220.0, "#2B6CB0", "WB_JW084"),
    "온병·한습온양·화위강역 계보": (1995.0, 1295.0, "#8C6D46", "WB_TB086"),
}

MODERN_CLINICAL_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "현대임상·왕기 (9종체질·탈민·남과 24방)": (430.0, 430.0, "#1F7A6E", "GD01_WangQi_08_Tebing_Guominkang"),
    "현대임상·이전규 (화탁해독·장화역전 22방)": (950.0, 420.0, "#C84B31", "GD02_LiDiangui_01_Huazhuo_Jiedu"),
    "현대임상·여인화 (당뇨신병·미형징가 22방)": (1480.0, 420.0, "#2B6CB0", "GD03_LvRenhe_02_Zhixiao_Baoshen"),
    "현대임상·장대녕 (신허혈어·신쇠배독 20방)": (1990.0, 440.0, "#2F6F9F", "GD06_ZhangDaning_01_Bushen_Huoxue"),
    "현대임상·하계성 (생식조주·심신자궁 22방)": (680.0, 860.0, "#A8324A", "GD04_XiaGuicheng_02_Jinghou_Ziyin"),
    "현대임상·장학문 (뇌혈관수어·청뇌통락 20방)": (1240.0, 860.0, "#6B46C1", "GD10_ZhangXuewen_01_Naoqiaotong"),
    "현대임상·주양춘 (충류통락·완비설탁 22방)": (1800.0, 860.0, "#3C5488", "GD09_ZhuLiangchun_01_Yishen_Juanbi"),
    "현대임상·등철도 (오장상관·중증근무력 20방)": (460.0, 1280.0, "#B85D19", "GD08_DengTietao_04_Wuzhi_Jianpi"),
    "현대임상·유가상 (부정치암·종양면역 20방)": (1080.0, 1280.0, "#8C6D46", "GD05_LiuJiaxiang_01_Yifei_Jinfukang"),
    "현대임상·주중영 (어열암독·복합병기 22방)": (1720.0, 1280.0, "#9B2C2C", "GD07_ZhouZhongying_01_Xiaoai_Jiedu"),
}
GUOYI_FAMILY_SECTORS = MODERN_CLINICAL_FAMILY_SECTORS


_WENBING_EXPLICIT_SECTOR_MAP: Dict[str, str] = {
    # 1. 은교·상국 신량해표
    **{s: "온병·은교·상국 신량해표 계보" for s in (
        "WB_TB001", "WB_TB002", "WB_TB003", "WB_TB012", "WB_TB028", "WB_TB029", "WB_TB030",
        "WB_TB034", "WB_TB036", "WB_TB040", "WB_TB041", "WB_TB044", "WB_TB058",
        "WB_JW023", "WB_JW051", "WB_JW053", "WB_JW054",
    )},
    # 2. 상행·사삼맥동 추조윤폐
    **{s: "온병·상행·사삼맥동 추조윤폐 계보" for s in (
        "WB_TB007", "WB_TB008", "WB_TB022", "WB_TB031", "WB_TB042", "WB_TB043", "WB_TB045",
        "WB_TB046", "WB_TB057", "WB_TB137", "WB_TB153", "WB_TB154", "WB_TB155", "WB_TB156",
        "WB_TB167", "WB_JW095",
    )},
    # 3. 백호·청서 기분청열
    **{s: "온병·백호·청서 기분청열 계보" for s in (
        "WB_TB004", "WB_TB005", "WB_TB019", "WB_TB021", "WB_TB039", "WB_TB052", "WB_TB074",
        "WB_TB110", "WB_TB113", "WB_TB174", "WB_TB175", "WB_TB176",
        "WB_JW001", "WB_JW024", "WB_JW025", "WB_JW044", "WB_JW052", "WB_JW055", "WB_JW057",
        "WB_JW059", "WB_JW086",
    )},
    # 4. 승기·증액 자음통부
    **{s: "온병·승기·증액 자음통부 계보" for s in (
        "WB_TB006", "WB_TB051", "WB_TB053", "WB_TB054", "WB_TB055", "WB_TB056", "WB_TB059",
        "WB_TB060", "WB_TB061", "WB_TB062", "WB_TB063", "WB_TB064", "WB_TB065", "WB_TB071",
        "WB_TB116", "WB_TB149", "WB_TB150", "WB_TB157", "WB_TB160", "WB_TB178",
        "WB_JW048", "WB_JW080", "WB_YL11",
    )},
    # 5. 사심·치자 고신통강
    **{s: "온병·사심·치자 고신통강 계보" for s in (
        "WB_TB009", "WB_TB010", "WB_TB018", "WB_TB037", "WB_TB066", "WB_TB067", "WB_TB068",
        "WB_TB069", "WB_TB072", "WB_TB073", "WB_TB092", "WB_TB103", "WB_TB115", "WB_TB117",
        "WB_TB127", "WB_TB136",
        "WB_JW020", "WB_JW021", "WB_JW026", "WB_JW035", "WB_JW038", "WB_JW039", "WB_JW040",
        "WB_JW041", "WB_JW083", "WB_JW087",
    )},
    # 6. 삼인·선비 삼초습온
    **{s: "온병·삼인·선비 삼초습온 계보" for s in (
        "WB_TB032", "WB_TB035", "WB_TB076", "WB_TB093", "WB_TB094", "WB_TB101", "WB_TB104",
        "WB_TB105", "WB_TB106", "WB_TB107", "WB_TB108", "WB_TB114", "WB_TB124", "WB_TB128",
        "WB_TB166", "WB_TB168", "WB_TB169", "WB_TB180", "WB_TB181",
        "WB_JW003", "WB_JW037", "WB_JW060", "WB_JW061", "WB_JW062", "WB_JW065", "WB_JW068",
    )},
    # 7. 정기산(1~5가감)·방향화습
    **{s: "온병·정기산(1~5가감)·방향화습 계보" for s in (
        "WB_TB020", "WB_TB023", "WB_TB024", "WB_TB027", "WB_TB047", "WB_TB050", "WB_TB089",
        "WB_TB091", "WB_TB096", "WB_TB097", "WB_TB098", "WB_TB099", "WB_TB100", "WB_TB112",
        "WB_TB122", "WB_TB123", "WB_TB133", "WB_TB177", "WB_TB179",
        "WB_JW006", "WB_JW014", "WB_JW015", "WB_JW016", "WB_JW018", "WB_JW064", "WB_JW069",
        "WB_JW070", "WB_JW071", "WB_JW072", "WB_JW077", "WB_JW078", "WB_JW088",
    )},
    # 8. 감로소독·설씨습열·분소이수
    **{s: "온병·감로소독·설씨습열·분소이수 계보" for s in (
        "WB_TB070", "WB_TB078", "WB_TB079", "WB_TB080", "WB_TB081", "WB_TB088", "WB_TB109",
        "WB_TB111", "WB_TB125", "WB_TB129", "WB_TB188", "WB_TB190",
        "WB_JW002", "WB_JW007", "WB_JW008", "WB_JW009", "WB_JW010", "WB_JW012", "WB_JW013",
        "WB_JW017", "WB_JW019", "WB_JW056", "WB_JW058", "WB_JW063", "WB_JW066", "WB_JW067",
        "WB_JW079", "WB_JW084",
    )},
    # 10. 청영·개규삼보·서각량혈
    **{s: "온병·청영·개규삼보·서각량혈 계보" for s in (
        "WB_TB011", "WB_TB013", "WB_TB014", "WB_TB015", "WB_TB016", "WB_TB026", "WB_TB033",
        "WB_TB075", "WB_TB148",
        "WB_JW004", "WB_JW005", "WB_JW042", "WB_JW043", "WB_JW045", "WB_JW093",
    )},
    # 11. 복맥(일·이·삼갑)·정풍주·청호별갑
    **{s: "온병·복맥(일·이·삼갑)·정풍주·청호별갑 계보" for s in (
        "WB_TB048", "WB_TB049", "WB_TB121", "WB_TB134", "WB_TB138", "WB_TB139", "WB_TB140",
        "WB_TB141", "WB_TB142", "WB_TB143", "WB_TB144", "WB_TB145", "WB_TB146", "WB_TB147",
        "WB_TB158", "WB_TB159", "WB_TB161", "WB_TB162", "WB_TB163", "WB_TB164", "WB_TB165",
        "WB_TB184", "WB_TB187", "WB_TB189", "WB_TB192",
        "WB_JW022", "WB_JW027", "WB_JW028", "WB_JW029", "WB_JW030", "WB_JW031", "WB_JW032",
        "WB_JW033", "WB_JW034", "WB_JW036", "WB_JW049", "WB_JW050", "WB_JW089", "WB_JW094",
    )},
    # 12. 온역막원(달원음)·승강산(치온15방)
    **{s: "온병·온역막원(달원음)·승강산(치온15방) 계보" for s in (
        "WB_TB017", "WB_TB126", "WB_JW011", "WB_JW092",
        "WB_YL01", "WB_YL02", "WB_YL03", "WB_YL04", "WB_YL05", "WB_YL06", "WB_YL07",
        "WB_YL08", "WB_YL09", "WB_YL10", "WB_YL12", "WB_YL13", "WB_YL14", "WB_YL15",
        "WB_YLS01", "WB_YLS02", "WB_YLS03", "WB_YLS04", "WB_YLS05", "WB_YLS06", "WB_YLS07",
        "WB_YLS08", "WB_YLS09", "WB_YLS10", "WB_YLS11", "WB_YLS12", "WB_YLS13", "WB_YLS14",
        "WB_YLS15",
    )},
}


_MODERN_CLINICIAN_SECTOR_BY_PREFIX: Dict[str, str] = {
    "GD01_": "현대임상·왕기 (9종체질·탈민·남과 24방)",
    "GD02_": "현대임상·이전규 (화탁해독·장화역전 22방)",
    "GD03_": "현대임상·여인화 (당뇨신병·미형징가 22방)",
    "GD04_": "현대임상·하계성 (생식조주·심신자궁 22방)",
    "GD05_": "현대임상·유가상 (부정치암·종양면역 20방)",
    "GD06_": "현대임상·장대녕 (신허혈어·신쇠배독 20방)",
    "GD07_": "현대임상·주중영 (어열암독·복합병기 22방)",
    "GD08_": "현대임상·등철도 (오장상관·중증근무력 20방)",
    "GD09_": "현대임상·주양춘 (충류통락·완비설탁 22방)",
    "GD10_": "현대임상·장학문 (뇌혈관수어·청뇌통락 20방)",
}


def _resolve_atlas_family(slug: str, cat: str, tradition: str) -> str:
    if tradition == "shanghan":
        return cat.replace("상한금궤·", "") if cat.startswith("상한금궤·") else "활혈·어혈·부인·잡병 계보"
    if tradition == "sasang":
        return cat if cat.startswith("동의수세보원") else "고전 원류 모방(상한·후세방)"
    if tradition == "wenbing":
        if slug in _WENBING_EXPLICIT_SECTOR_MAP:
            return _WENBING_EXPLICIT_SECTOR_MAP[slug]
        if slug.startswith(("WB_YL", "WB_YLS")):
            return "온병·온역막원(달원음)·승강산(치온15방) 계보"
        return "온병·한습온양·화위강역 계보"
    if tradition == "modern_clinical":
        for pref, sec_name in _MODERN_CLINICIAN_SECTOR_BY_PREFIX.items():
            if slug.startswith(pref):
                return sec_name
        return "현대임상·왕기 (9종체질·탈민·남과 24방)"
    return "고전 원류 모방(상한·후세방)"


def _short_formula_label(title_ko: str, slug: str) -> str:
    s = str(title_ko or slug)
    if "]" in s:
        s = s.split("]", 1)[1].strip()
    if "(" in s:
        s = s.split("(", 1)[0].strip()
    return s or slug


def _load_all_formulas_from_duckdb(db_path: Path) -> Tuple[Dict[str, Dict[str, Any]], Dict[str, str]]:
    con = duckdb.connect(str(db_path), read_only=True)
    try:
        fdf = con.execute(
            "SELECT formula_id, formula_slug, korean_name, english_name, indication, disease_context AS disease_category FROM formulas ORDER BY formula_id"
        ).fetchdf()
        fhdf = con.execute(
            """
            SELECT f.formula_slug, fh.herb_id, h.korean_name AS herb_name, fh.weight_ratio AS grams, fh.processing_method AS processing
            FROM formula_herbs fh
            JOIN formulas f ON fh.formula_id = f.formula_id
            JOIN herbs h ON fh.herb_id = h.herb_id
            ORDER BY f.formula_id, fh.weight_ratio DESC
            """
        ).fetchdf()
        hdf = con.execute("SELECT herb_id, korean_name FROM herbs").fetchdf()
    finally:
        con.close()

    herb_id_to_ko = {str(r["herb_id"]): str(r["korean_name"]) for _, r in hdf.iterrows()}
    book_meta = get_book_formula_metadata_map()

    formulas: Dict[str, Dict[str, Any]] = {}
    for _, r in fdf.iterrows():
        slug = str(r["formula_slug"])
        ko_full = str(r["korean_name"])
        cat = str(r["disease_category"])
        tradition = (
            "shanghan"
            if cat.startswith("상한금궤") or slug.startswith(("SH", "SJ_"))
            else (
                "sasang"
                if cat.startswith("동의수세보원") or slug.startswith("SS_")
                else (
                    "wenbing"
                    if cat.startswith("온병") or slug.startswith("WB_")
                    else ("modern_clinical" if cat.startswith(("현대전문임상", "현대임상")) or slug.startswith("GD") else "classic")
                )
            )
        )
        family = _resolve_atlas_family(slug, cat, tradition)
        bm = book_meta.get(slug, {})
        formulas[slug] = {
            "formula_id": str(r["formula_id"]),
            "slug": slug,
            "title_ko": ko_full,
            "short_name": bm.get("ko_name") or _short_formula_label(ko_full, slug),
            "hanja_name": bm.get("hanja_name", ""),
            "book_dosage_raw": bm.get("book_dosage_raw", ""),
            "english_name": str(r["english_name"]),
            "indication": str(r["indication"]),
            "category": cat,
            "family": family,
            "tradition": tradition,
            "herbs": [],
            "herb_map": {},
        }

    for _, r in fhdf.iterrows():
        slug = str(r["formula_slug"])
        if slug not in formulas:
            continue
        hid = str(r["herb_id"])
        hname = str(r["herb_name"])
        g = float(r["grams"])
        proc = str(r["processing"])
        formulas[slug]["herbs"].append({"herb_id": hid, "herb_name": hname, "grams": g, "processing": proc})
        formulas[slug]["herb_map"][hid] = (hname, g, proc)

    return formulas, herb_id_to_ko


def _summarize_edge_badge(f_src: Dict[str, Any], f_dst: Dict[str, Any]) -> Tuple[str, str]:
    """Derives concise modification badge & edge type (`add`, `remove`, `dose`, `rebalance`) between two formulas."""
    m_a: Dict[str, Tuple[str, float, str]] = f_src["herb_map"]
    m_b: Dict[str, Tuple[str, float, str]] = f_dst["herb_map"]
    set_a, set_b = set(m_a.keys()), set(m_b.keys())
    added = [m_b[h] for h in sorted(set_b - set_a, key=lambda k: -m_b[k][1])]
    removed = [m_a[h] for h in sorted(set_a - set_b, key=lambda k: -m_a[k][1])]
    dose_diffs = []
    for h in set_a & set_b:
        ga, gb = m_a[h][1], m_b[h][1]
        if abs(gb - ga) >= 0.4:
            dose_diffs.append((m_b[h][0], ga, gb))

    if not added and not removed and dose_diffs:
        dose_diffs.sort(key=lambda x: -abs(x[2] - x[1]))
        h0, ga, gb = dose_diffs[0]
        arrow = "↑" if gb > ga else "↓"
        return f"{arrow}{h0} {ga:g}→{gb:g}g", "dose"
    parts = []
    if added:
        parts.append("+" + "·".join(f"{x[0]}{x[1]:g}" for x in added[:2]) + ("…" if len(added) > 2 else ""))
    if removed:
        parts.append("-" + "·".join(f"{x[0]}" for x in removed[:2]) + ("…" if len(removed) > 2 else ""))
    if dose_diffs and len(parts) < 2:
        h0, ga, gb = sorted(dose_diffs, key=lambda x: -abs(x[2] - x[1]))[0]
        parts.append(f"{h0}{ga:g}→{gb:g}")
    etype = "add" if (added and not removed) else ("remove" if (removed and not added) else "rebalance")
    return (" ".join(parts) if parts else "동일구성·약칭"), etype


def _can_reach(adj: Dict[str, List[str]], start: str, goal: str) -> bool:
    if start == goal:
        return True
    seen: Set[str] = {start}
    dq: deque[str] = deque([start])
    while dq:
        cur = dq.popleft()
        for nxt in adj.get(cur, ()):
            if nxt == goal:
                return True
            if nxt not in seen:
                seen.add(nxt)
                dq.append(nxt)
    return False


def build_formula_atlas_graph(
    db_path: Path,
    tradition: str = "shanghan",
    completed_slugs: Optional[Set[str]] = None,
) -> Dict[str, Any]:
    """
    Builds a complete, 100%-DAG (cycle-free), 0-orphan, parent-angle-aligned, collision-free
    2D Formula Lineage Atlas JSON payload for `tradition` in
    `{"shanghan", "sasang", "wenbing", "modern_clinical"}`.
    """
    norm_trad = "modern_clinical" if tradition == "guoyi" else tradition
    if norm_trad not in ("shanghan", "sasang", "wenbing", "modern_clinical"):
        norm_trad = "shanghan"

    formulas, _ = _load_all_formulas_from_duckdb(db_path)
    completed = completed_slugs or set()

    sasang_anchors = {
        "SH001_Gyeji_Tang",
        "SH084_Ijung_Hwan",
        "SH072_Sayeok_Tang",
        "SH065_Baekho_Tang",
        "Yukmi_Jihwang_Tang",
        "Bojung_Ikgi_Tang",
    }
    if norm_trad == "sasang":
        for s_anc in sasang_anchors:
            if s_anc in formulas:
                formulas[s_anc]["family"] = "고전 원류 모방(상한·후세방)"
        active_slugs = {
            s for s, f in formulas.items()
            if f["tradition"] == "sasang" or s in sasang_anchors
        }
        sectors = SASANG_FAMILY_SECTORS
    elif norm_trad == "wenbing":
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "wenbing"}
        sectors = WENBING_FAMILY_SECTORS
    elif norm_trad == "modern_clinical":
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "modern_clinical"}
        sectors = MODERN_CLINICAL_FAMILY_SECTORS
    else:
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "shanghan"}
        sectors = SHANGHAN_FAMILY_SECTORS

    canvas_w, canvas_h = CANVAS_BY_TRADITION[norm_trad]

    edges: List[Dict[str, Any]] = []
    connected_in: Set[str] = set()
    connected_intra_in: Set[str] = set()
    edge_pairs: Set[Tuple[str, str]] = set()
    adj_all: Dict[str, List[str]] = defaultdict(list)
    curated_intra_out: Dict[str, int] = defaultdict(int)

    for src, dst, custom_label in CURATED_LINEAGE_EDGES:
        if src in active_slugs and dst in active_slugs and src != dst and (src, dst) not in edge_pairs:
            if _can_reach(adj_all, dst, src):
                continue
            auto_badge, etype = _summarize_edge_badge(formulas[src], formulas[dst])
            edges.append({
                "source": src,
                "target": dst,
                "label": custom_label or auto_badge,
                "auto_diff": auto_badge,
                "edge_type": etype,
                "curated": True,
            })
            edge_pairs.add((src, dst))
            adj_all[src].append(dst)
            connected_in.add(dst)
            if formulas[src]["family"] == formulas[dst]["family"]:
                connected_intra_in.add(dst)
                curated_intra_out[src] += 1

    # Protected roots & intra-sector curated sub-roots: never attach backwards incoming auto-edges to founding roots!
    sector_roots = {root_slug for _, _, _, root_slug in sectors.values() if root_slug in active_slugs}
    curated_subroots = {s for s in active_slugs if curated_intra_out[s] > 0 and s not in connected_intra_in}
    protected_roots: Set[str] = set(sector_roots) | curated_subroots
    if norm_trad == "sasang":
        protected_roots |= (sasang_anchors & active_slugs)

    # Auto-connect any formula lacking an intra-cluster parent in increasing order of herb count,
    # even if it already has a cross-cluster hybrid edge!
    unconnected = sorted(
        [s for s in active_slugs if s not in connected_intra_in and s not in protected_roots],
        key=lambda s: (len(formulas[s]["herb_map"]), s),
    )

    for slug in unconnected:
        f_cur = formulas[slug]
        set_cur = set(f_cur["herb_map"].keys())
        n_cur = len(set_cur)

        def _pick_parent(same_family_only: bool, max_extra_herbs: int) -> Tuple[Optional[str], float]:
            b_parent: Optional[str] = None
            b_score = -1.0
            for cand in active_slugs:
                if cand == slug or (cand, slug) in edge_pairs or (slug, cand) in edge_pairs:
                    continue
                f_cand = formulas[cand]
                if same_family_only and f_cand["family"] != f_cur["family"]:
                    continue
                set_cand = set(f_cand["herb_map"].keys())
                if not set_cand:
                    continue
                if len(set_cand) > n_cur + max_extra_herbs:
                    continue
                if _can_reach(adj_all, slug, cand):
                    continue
                inter = len(set_cur & set_cand)
                if inter == 0:
                    continue
                union = len(set_cur | set_cand)
                jacc = inter / union
                contain = inter / max(1, min(n_cur, len(set_cand)))
                same_fam_bonus = 0.35 if f_cand["family"] == f_cur["family"] else 0.0
                tree_bonus = 0.16 if (cand in protected_roots or cand in connected_in) else 0.0
                simplicity_bonus = (
                    0.18 if len(set_cand) <= n_cur
                    else (0.04 if len(set_cand) == n_cur + 1 else -0.14)
                )
                score = 0.65 * jacc + 0.35 * contain + same_fam_bonus + tree_bonus + simplicity_bonus
                if score > b_score:
                    b_score = score
                    b_parent = cand
            return b_parent, b_score

        # Tier 1: Same family, parent has <= n_cur + 2 herbs
        best_parent, best_score = _pick_parent(same_family_only=True, max_extra_herbs=2)
        # Tier 2: Same family, relax herb count difference if 1-2 herb specialty formula shares herb with larger anchor
        if best_parent is None:
            best_parent, _ = _pick_parent(same_family_only=True, max_extra_herbs=4)
            # Prefer sector root directly over an arbitrary large formula when cur is tiny (<=2 herbs)
            sec_tuple = sectors.get(f_cur["family"])
            if sec_tuple and n_cur <= 2 and sec_tuple[3] in active_slugs and not _can_reach(adj_all, slug, sec_tuple[3]):
                best_parent = sec_tuple[3]
        # Tier 3: Cross-family only when zero same-family overlap exists (forbidden in 10-clinician modern_clinical)
        if best_parent is None and norm_trad != "modern_clinical":
            best_parent, best_score = _pick_parent(same_family_only=False, max_extra_herbs=2)
            if best_score < 0.30:
                best_parent = None
        # Tier 4: Deterministic sector-root anchor fallback so zero isolated nodes ever occur
        if best_parent is None:
            sec_tuple = sectors.get(f_cur["family"])
            cand_root = sec_tuple[3] if sec_tuple else None
            if cand_root and cand_root in active_slugs and cand_root != slug and not _can_reach(adj_all, slug, cand_root):
                best_parent = cand_root

        if best_parent:
            auto_badge, etype = _summarize_edge_badge(formulas[best_parent], f_cur)
            if len(set_cur & set(formulas[best_parent]["herb_map"].keys())) == 0:
                auto_badge = "동계열 병기 분화"
            edges.append({
                "source": best_parent,
                "target": slug,
                "label": auto_badge,
                "auto_diff": auto_badge,
                "edge_type": etype,
                "curated": False,
            })
            edge_pairs.add((best_parent, slug))
            adj_all[best_parent].append(slug)
            connected_in.add(slug)
            if formulas[best_parent]["family"] == f_cur["family"]:
                connected_intra_in.add(slug)

    # Tether any intra-sector curated sub-roots (`in_deg == 0` within their sector, excluding the sector's primary root
    # and classical cross-lineage anchors) to the sector's primary root so every sector stays internally coherent
    for fam_name, (_, _, _, sec_root) in sectors.items():
        if sec_root not in active_slugs:
            continue
        for s_sub in sorted(active_slugs):
            if s_sub == sec_root or s_sub in connected_intra_in:
                continue
            if formulas[s_sub]["family"] != fam_name:
                continue
            if norm_trad == "sasang" and fam_name == "고전 원류 모방(상한·후세방)":
                continue
            if (sec_root, s_sub) in edge_pairs or (s_sub, sec_root) in edge_pairs:
                continue
            if _can_reach(adj_all, s_sub, sec_root):
                continue
            auto_badge, _ = _summarize_edge_badge(formulas[sec_root], formulas[s_sub])
            edges.append({
                "source": sec_root,
                "target": s_sub,
                "label": "동계열 병렬 원방",
                "auto_diff": auto_badge,
                "edge_type": "sublineage",
                "curated": False,
            })
            edge_pairs.add((sec_root, s_sub))
            adj_all[sec_root].append(s_sub)
            connected_in.add(s_sub)

    # Systematic Multi-Parent Cross-Cluster Hybrid Detector (`shanghan`, `wenbing`, `modern_clinical`;
    # explicitly disabled for `sasang` because Sasang constitutions never cross-hybridize across constitutions!)
    shanghan_cluster_signatures: Dict[str, Set[str]] = {
        "계지탕 계보": {"계지", "백작약"},
        "건중·황기 계보": {"황기", "교이(조청)", "방기"},
        "갈근탕 계보": {"갈근"},
        "마황·청룡·월비 계보": {"마황"},
        "시호탕 계보": {"시호"},
        "사심·황련·황금 계보": {"황련", "황금", "황백", "백두옹"},
        "승기·함흉·대황 계보": {"대황", "망초", "감수", "파두"},
        "오령·저령·영계 이수 계보": {"복령", "택사", "저령", "방기"},
        "이중탕 계보": {"인삼"},
        "사역·부자·진무 계보": {"부자(포부자)", "오두", "건강"},
        "백호·석고·맥문동 계보": {"석고", "지모", "맥문동", "인진호"},
        "치자시탕 계보": {"치자", "향시"},
        "반하·귤피·후박 기역 계보": {"반하", "진피", "후박", "길경", "과루실", "해백", "오수유", "선복화"},
        "활혈·어혈·부인·잡병 계보": {"당귀", "천궁", "도인", "목단피", "홍화", "수질", "지충", "패장", "산조인"},
    }
    if norm_trad != "sasang":
        base_excipients = {"감초", "생강", "대조", "갱미", "봉밀(꿀)", "봉밀"}
        linked_clusters: Dict[str, Set[str]] = defaultdict(set)
        for e in edges:
            fu = formulas[e["source"]]["family"]
            fv = formulas[e["target"]]["family"]
            if fu != fv:
                linked_clusters[e["source"]].add(fv)
                linked_clusters[e["target"]].add(fu)

        for slug in sorted(active_slugs, key=lambda s: (len(formulas[s]["herb_map"]), s)):
            f_cur = formulas[slug]
            fam_cur = f_cur["family"]
            set_cur = set(f_cur["herb_map"].keys())
            n_cur = len(set_cur)
            if n_cur < 3:
                continue

            best_by_other_fam: Dict[str, Tuple[float, str]] = {}
            for cand in active_slugs:
                if cand == slug or (cand, slug) in edge_pairs or (slug, cand) in edge_pairs:
                    continue
                f_cand = formulas[cand]
                fam_cand = f_cand["family"]
                if fam_cand == fam_cur or fam_cand in linked_clusters[slug]:
                    continue
                set_cand = set(f_cand["herb_map"].keys())
                n_cand = len(set_cand)
                if n_cand < 2 or n_cand > n_cur:
                    continue
                if _can_reach(adj_all, slug, cand):
                    continue
                inter = set_cur & set_cand
                if len(inter) < 2:
                    continue
                inter_names = {f_cur["herb_map"][h][0] for h in inter}
                sig_herbs = inter_names - base_excipients
                if norm_trad == "shanghan":
                    req_sig = shanghan_cluster_signatures.get(fam_cand)
                    if req_sig and not (inter_names & req_sig):
                        continue
                jacc = len(inter) / len(set_cur | set_cand)
                is_full_module = (len(inter) == n_cand)
                qualifies = False
                if is_full_module and n_cand >= 3 and len(sig_herbs) >= 2 and n_cur <= n_cand + 5:
                    qualifies = True
                elif is_full_module and n_cand == 2 and len(sig_herbs) >= 1 and (cand in protected_roots) and n_cur <= 5:
                    qualifies = True
                elif jacc >= 0.50 and len(sig_herbs) >= 3:
                    qualifies = True

                if not qualifies:
                    continue
                sc = jacc + (0.28 if is_full_module else 0.0) + (0.14 if cand in protected_roots else 0.0)
                prev = best_by_other_fam.get(fam_cand)
                if prev is None or sc > prev[0]:
                    best_by_other_fam[fam_cand] = (sc, cand)

            for fam_cand, (_, cand_parent) in sorted(best_by_other_fam.items(), key=lambda kv: -kv[1][0])[:2]:
                if _can_reach(adj_all, slug, cand_parent):
                    continue
                auto_badge, etype = _summarize_edge_badge(formulas[cand_parent], f_cur)
                edges.append({
                    "source": cand_parent,
                    "target": slug,
                    "label": auto_badge,
                    "auto_diff": auto_badge,
                    "edge_type": etype,
                    "curated": False,
                })
                edge_pairs.add((cand_parent, slug))
                adj_all[cand_parent].append(slug)
                connected_in.add(slug)
                linked_clusters[slug].add(fam_cand)
                linked_clusters[cand_parent].add(fam_cur)

    # Group nodes by sector for overlapping concentric-ring relationship layout (restored pre-v5.2 style + hybrid cross-cluster pull)
    by_family: Dict[str, List[str]] = defaultdict(list)
    for s in sorted(active_slugs):
        fam = formulas[s]["family"]
        if fam not in sectors:
            fam = next(iter(sectors.keys()))
        by_family[fam].append(s)

    intra_adj: Dict[str, List[str]] = defaultdict(list)
    indeg_intra: Dict[str, int] = {s: 0 for s in active_slugs}
    cross_neighbors: Dict[str, List[str]] = defaultdict(list)
    for e in edges:
        u, v = e["source"], e["target"]
        if formulas[u]["family"] == formulas[v]["family"]:
            intra_adj[u].append(v)
            indeg_intra[v] = indeg_intra.get(v, 0) + 1
        else:
            cross_neighbors[u].append(v)
            cross_neighbors[v].append(u)

    placed_coords: Dict[str, List[float]] = {}
    node_meta_list: List[Tuple[str, str, bool]] = []
    sector_halos: List[Dict[str, Any]] = []

    for fam, (cx, cy, color, root_slug) in sectors.items():
        members = by_family.get(fam, [])
        if not members:
            continue
        member_set = set(members)
        depths: Dict[str, int] = {}
        q: deque[str] = deque()
        if root_slug in member_set:
            depths[root_slug] = 0
            q.append(root_slug)
        while q:
            u = q.popleft()
            for v in intra_adj.get(u, []):
                if v in member_set and v not in depths:
                    depths[v] = min(3, depths[u] + 1)
                    q.append(v)
        for m in sorted(members, key=lambda x: (indeg_intra.get(x, 0), len(formulas[x]["herbs"]), x)):
            if m not in depths:
                depths[m] = 1 if root_slug in member_set else 0
                q.append(m)
                while q:
                    u = q.popleft()
                    for v in intra_adj.get(u, []):
                        if v in member_set and v not in depths:
                            depths[v] = min(3, depths[u] + 1)
                            q.append(v)

        rings: Dict[int, List[str]] = defaultdict(list)
        for m in members:
            rings[depths.get(m, 1)].append(m)

        # Preferred angle for each node: point directly toward its cross-cluster partner sector(s) if any!
        def _preferred_angle(s_node: str, fallback_idx: int, total_n: int) -> float:
            c_peers = cross_neighbors.get(s_node, [])
            if c_peers:
                vx, vy = 0.0, 0.0
                for p in c_peers:
                    pfam = formulas[p]["family"]
                    if pfam in sectors and pfam != fam:
                        pcx, pcy, _, _ = sectors[pfam]
                        vx += (pcx - cx)
                        vy += (pcy - cy)
                if abs(vx) > 1.0 or abs(vy) > 1.0:
                    ang = math.atan2(vy, vx)
                    return ang if ang >= 0 else (ang + 2.0 * math.pi)
            # Deterministic spread by short_name hash/order
            return (2.0 * math.pi * fallback_idx) / max(1, total_n)

        base_r = 80.0 if norm_trad in ("shanghan", "wenbing") else 92.0
        max_r_used = 98.0
        for ring_idx in sorted(rings.keys()):
            alpha_sorted = sorted(rings[ring_idx], key=lambda s: formulas[s]["short_name"])
            if ring_idx == 0 and len(alpha_sorted) == 1:
                s0 = alpha_sorted[0]
                placed_coords[s0] = [cx, cy]
                node_meta_list.append((s0, color, True))
                continue

            ring_nodes = sorted(
                enumerate(alpha_sorted),
                key=lambda iv: _preferred_angle(iv[1], iv[0], len(alpha_sorted)),
            )
            ordered_slugs = [iv[1] for iv in ring_nodes]
            chunk_size = 13 if ring_idx == 1 else 18
            sub_chunks = [ordered_slugs[i : i + chunk_size] for i in range(0, len(ordered_slugs), chunk_size)]
            for sub_i, chunk in enumerate(sub_chunks):
                r = base_r * max(1, ring_idx) + sub_i * 54.0
                max_r_used = max(max_r_used, r + 42.0)
                n_c = len(chunk)
                angle_offset = (ring_idx * 0.35) + (sub_i * 0.24)
                for k, s_node in enumerate(chunk):
                    # Blend slot angle with cross-cluster target direction so bridge nodes sit on the facing border!
                    slot_theta = angle_offset + (2.0 * math.pi * k / max(1, n_c))
                    c_peers = cross_neighbors.get(s_node, [])
                    if c_peers and norm_trad != "sasang":
                        pref = _preferred_angle(s_node, k, n_c)
                        dx_b = 0.62 * math.cos(pref) + 0.38 * math.cos(slot_theta)
                        dy_b = 0.62 * math.sin(pref) + 0.38 * math.sin(slot_theta)
                        theta = math.atan2(dy_b, dx_b)
                    else:
                        theta = slot_theta
                    nx = cx + r * math.cos(theta) * 1.14
                    ny = cy + r * math.sin(theta) * 0.92
                    placed_coords[s_node] = [nx, ny]
                    node_meta_list.append((s_node, color, s_node == root_slug))

        sector_halos.append({
            "family": fam,
            "cx": cx,
            "cy": cy,
            "rx": round(max_r_used * 1.18, 1),
            "ry": round(max_r_used * 0.96, 1),
            "color": color,
            "count": len(members),
            "root_slug": root_slug,
        })

    # Barycentric Cross-Cluster Hybrid Pull: pull multi-cluster bridge formulas directly into the overlapping
    # border/intersection zone between their connected clusters (while keeping founding cluster roots anchored)!
    if norm_trad != "sasang":
        initial_snapshot = {s: (xy[0], xy[1]) for s, xy in placed_coords.items()}
        for s_node, c_peers in cross_neighbors.items():
            if s_node in sector_roots or not c_peers:
                continue
            distinct_peer_fams = {formulas[p]["family"] for p in c_peers if formulas[p]["family"] != formulas[s_node]["family"]}
            if not distinct_peer_fams:
                continue
            # Outgoing-target hybrid (e.g. 시호계지탕, 계마각반탕, 시령탕, 후박칠물탕) gets strong pull into overlap zone;
            # parent hubs with cross-children get gentle pull toward the shared border
            has_incoming_cross = any(
                (e["target"] == s_node and formulas[e["source"]]["family"] != formulas[s_node]["family"])
                for e in edges
            )
            tx_sum = sum(initial_snapshot[p][0] for p in c_peers if p in initial_snapshot)
            ty_sum = sum(initial_snapshot[p][1] for p in c_peers if p in initial_snapshot)
            n_p = max(1, sum(1 for p in c_peers if p in initial_snapshot))
            mean_px, mean_py = tx_sum / n_p, ty_sum / n_p
            pull_alpha = (
                min(0.46, 0.32 + 0.07 * (len(distinct_peer_fams) - 1))
                if has_incoming_cross
                else 0.16
            )
            ox, oy = initial_snapshot[s_node]
            placed_coords[s_node][0] = (1.0 - pull_alpha) * ox + pull_alpha * mean_px
            placed_coords[s_node][1] = (1.0 - pull_alpha) * oy + pull_alpha * mean_py

    # Light exact-overlap de-stacking (< 22px only) so two circles never sit on the exact same pixel while preserving organic overlap!
    all_placed_slugs = [m[0] for m in node_meta_list]
    for _ in range(8):
        nudged = False
        for i in range(len(all_placed_slugs)):
            si = all_placed_slugs[i]
            xi, yi = placed_coords[si]
            for j in range(i + 1, len(all_placed_slugs)):
                sj = all_placed_slugs[j]
                xj, yj = placed_coords[sj]
                dx, dy = xj - xi, yj - yi
                dist = math.hypot(dx, dy)
                if dist < 22.0:
                    nudged = True
                    if dist < 0.5:
                        dx, dy, dist = 1.0, 0.6, 1.166
                    push = 0.52 * (22.5 - dist)
                    ux, uy = (dx / dist) * push, (dy / dist) * push
                    if si not in sector_roots:
                        placed_coords[si][0] -= ux
                        placed_coords[si][1] -= uy
                    if sj not in sector_roots:
                        placed_coords[sj][0] += ux
                        placed_coords[sj][1] += uy
                    xi, yi = placed_coords[si]
        if not nudged:
            break

    for s_node in all_placed_slugs:
        placed_coords[s_node][0] = min(canvas_w - 48.0, max(48.0, placed_coords[s_node][0]))
        placed_coords[s_node][1] = min(canvas_h - 42.0, max(42.0, placed_coords[s_node][1]))

    nodes_out: List[Dict[str, Any]] = []
    for s_node, col, is_rt in node_meta_list:
        px, py = placed_coords[s_node]
        fn = formulas[s_node]
        nodes_out.append(
            _format_atlas_node(
                fn,
                round(px, 1),
                round(py, 1),
                col,
                is_rt or (s_node in curated_subroots),
                s_node in completed,
            )
        )

    if norm_trad == "sasang":
        featured_pairs = [
            {"base": "SS_TE13_Galgeun_Haegi_Tang", "target": "SS_TE04_Yeolda_Hanso_Tang", "title": "갈근해기탕 vs 열다한소탕 (+나복자·길경)"},
            {"base": "SS_TE04_Yeolda_Hanso_Tang", "target": "SS_TE25_Cheongpye_Sagan_Tang", "title": "열다한소탕 vs 청폐사간탕 (+대황4)"},
            {"base": "SS_TE01_Taeeum_Jowi_Tang", "target": "SS_TE16_Handa_Yeolso_Tang", "title": "태음조위탕 vs 한다열소탕 (-건율 +행인)"},
            {"base": "SS_TE01_Taeeum_Jowi_Tang", "target": "SS_TE02_Jowi_Seungcheong_Tang", "title": "태음조위탕 vs 조위승청탕 (+안신3미)"},
            {"base": "Yukmi_Jihwang_Tang", "target": "SS_SY04_Hyeongbang_Jihwang_Tang", "title": "육미지황탕 vs 형방지황탕 (소양 망음변방)"},
            {"base": "SS_SY10_Hyeongbang_Dojeok_San", "target": "SS_SY18_Dojeok_Ganggi_Tang", "title": "형방도적산 vs 도적강기탕 (+복령·택사)"},
            {"base": "SS_SE04_Hwanggi_Gyeji_Tang", "target": "SS_SE01_Hwanggi_Gyeji_Buja_Tang", "title": "황기계지탕 vs 황기계지부자탕 (+부자6)"},
            {"base": "Bojung_Ikgi_Tang", "target": "SS_SE14_Soeumin_Bojung_Ikgi_Tang", "title": "보중익기탕 vs 소음인 보중익기탕 (시호·승마→곽향·소엽)"},
        ]
    elif norm_trad == "wenbing":
        featured_pairs = [
            {"base": "WB_TB002", "target": "WB_TB003", "title": "은교산 vs 상국음 (풍온투표 vs 청폐지해)"},
            {"base": "WB_TB056", "target": "WB_TB065", "title": "증액탕 vs 증액승기탕 (+대황·망초 증수행주)"},
            {"base": "WB_TB138", "target": "WB_TB145", "title": "가감복맥탕 vs 삼갑복맥탕 (+모려·별갑·귀판 3갑)"},
            {"base": "WB_TB145", "target": "WB_TB147", "title": "삼갑복맥탕 vs 대정풍주 (+계자황·오미자 식풍)"},
            {"base": "WB_TB026", "target": "WB_TB148", "title": "청영탕 vs 서각지황탕 (투열전기 vs 량혈산어)"},
            {"base": "WB_JW069", "target": "WB_TB096", "title": "곽향정기산 vs 일가감정기산 (오국통 정기산 가감)"},
            {"base": "WB_TB032", "target": "WB_JW003", "title": "삼인탕 vs 곽박하령탕 (삼초습온 vs 표습해표)"},
            {"base": "WB_YL01", "target": "WB_YLS01", "title": "달원음 vs 승강산 (막원개달 vs 승청강탁)"},
            {"base": "WB_TB011", "target": "WB_JW005", "title": "화반탕 vs 청온패독음 (기혈양번 12경 설화)"},
        ]
    elif norm_trad == "modern_clinical":
        featured_pairs = [
            {"base": "GD01_WangQi_08_Tebing_Guominkang", "target": "GD01_WangQi_09_Tuomin_Tang", "title": "[왕기] 특품질 과민강방 vs 탈민탕"},
            {"base": "GD02_LiDiangui_01_Huazhuo_Jiedu", "target": "GD02_LiDiangui_02_Nizhuan_Changhua", "title": "[이전규] 화탁해독기본방 vs 역전장화방(IM역전)"},
            {"base": "GD03_LvRenhe_02_Zhixiao_Baoshen", "target": "GD03_LvRenhe_01_Zhixiao_Tongmai", "title": "[여인화] 지소보신녕 vs 지소통맥녕(미형징가)"},
            {"base": "GD04_XiaGuicheng_03_Jinghou_Culuan", "target": "GD04_XiaGuicheng_04_Jingjian_Pailuan", "title": "[하계성] 경후말기 촉난포탕 vs 경간기 촉배란탕"},
            {"base": "GD05_LiuJiaxiang_01_Yifei_Jinfukang", "target": "GD05_LiuJiaxiang_03_Wenyang_Kangai", "title": "[유가상] 익폐소적탕(금복강) vs 온양보신항암방"},
            {"base": "GD06_ZhangDaning_01_Bushen_Huoxue", "target": "GD06_ZhangDaning_02_Shenshuai_Paidu", "title": "[장대녕] 보신활혈기본방 vs 신쇠배독탕(CKD)"},
            {"base": "GD07_ZhouZhongying_01_Xiaoai_Jiedu", "target": "GD07_ZhouZhongying_07_Sanqi_Kangliu", "title": "[주중영] 소암해독방 vs 부정한화소류방"},
            {"base": "GD08_DengTietao_04_Wuzhi_Jianpi", "target": "GD08_DengTietao_01_Qiangji_Jianli", "title": "[등철도] 오지모도건비방 vs 강기건력음(MG)"},
            {"base": "GD09_ZhuLiangchun_01_Yishen_Juanbi", "target": "GD09_ZhuLiangchun_02_Tongfeng_Xiezhuo", "title": "[주양춘] 익신견비탕 vs 통풍설탁화어탕"},
            {"base": "GD10_ZhangXuewen_01_Naoqiaotong", "target": "GD10_ZhangXuewen_02_Qingnao_Tongluo", "title": "[장학문] 뇌규통활혈이수탕 vs 청뇌통락평간방"},
        ]
    else:
        featured_pairs = [
            {"base": "SH001_Gyeji_Tang", "target": "SH031_Siho_Gyeji_Tang", "title": "계지탕+소시호탕 → 시호계지탕 (교차합방)"},
            {"base": "SH001_Gyeji_Tang", "target": "SH011_Gyeji_Mahwang_Gakban_Tang", "title": "계지탕+마황탕 → 계마각반탕 (반반합방)"},
            {"base": "SH068_Oryeong_San_SH", "target": "SJ_P5_Siryeong_Tang", "title": "오령산+소시호탕 → 시령탕 (수열합방)"},
            {"base": "SH001_Gyeji_Tang", "target": "SH004_Gyeji_Geo_Jakyak_Tang", "title": "계지탕 vs 계지거작약탕 (-작약)"},
            {"base": "SJ_P1_Gyeji_Ga_Hwanggi_Tang", "target": "SJ_P7_Hwanggi_Gyeji_Omul_Tang", "title": "계지가황기탕 vs 황기계지오물탕 (-감초·생강배량)"},
            {"base": "SH001_Gyeji_Tang", "target": "SH007_Gyeji_Gamcho_Tang", "title": "계지탕 vs 계지감초탕 (2미 압축)"},
            {"base": "SH018_Gyeji_Ga_Jakyak_Tang", "target": "SH008_Sogeonjung_Tang", "title": "계지가작약탕 vs 소건중탕 (+교이36)"},
            {"base": "SH043_Soseunggi_Tang", "target": "SJ_P7_Hubak_Sammul_Tang", "title": "소승기탕 vs 후박삼물탕 (동일3미 용량역전)"},
            {"base": "SH072_Sayeok_Tang", "target": "SH074_Tongmaek_Sayeok_Tang", "title": "사역탕 vs 통맥사역탕 (건강 3→6g)"},
            {"base": "SH068_Oryeong_San_SH", "target": "SH069_Jeoryeong_Tang", "title": "오령산 vs 저령탕 (온양기화 vs 자음청열)"},
        ]

    return {
        "tradition": norm_trad,
        "canvas": {"width": canvas_w, "height": canvas_h},
        "node_count": len(nodes_out),
        "edge_count": len(edges),
        "sectors": sector_halos,
        "nodes": nodes_out,
        "edges": edges,
        "featured_pairs": featured_pairs,
    }


def _format_atlas_node(
    f: Dict[str, Any],
    x: float,
    y: float,
    color: str,
    is_root: bool,
    has_report: bool,
) -> Dict[str, Any]:
    dose_summary = " · ".join(f"{h['herb_name']} {h['grams']:g}g" for h in f["herbs"])
    return {
        "slug": f["slug"],
        "short_name": f["short_name"],
        "title_ko": f["title_ko"],
        "hanja_name": f["hanja_name"],
        "book_dosage_raw": f["book_dosage_raw"],
        "family": f["family"],
        "tradition": f["tradition"],
        "indication": f["indication"],
        "herb_count": len(f["herbs"]),
        "total_grams": round(sum(h["grams"] for h in f["herbs"]), 1),
        "dose_summary": dose_summary,
        "herbs": f["herbs"],
        "x": x,
        "y": y,
        "color": color,
        "is_root": is_root,
        "has_report": has_report,
    }


# ==============================================================================
# 4. Fast Quantitative 4-Axis Hill Dose-Occupancy Simulator & Pairwise Comparator
# ==============================================================================
ORGAN_GENE_WEIGHTS: Dict[str, Tuple[str, Set[str]]] = {
    "Colon_Mucosal_Barrier": ("대장·점막장벽", {"TJP1", "OCLN", "CLDN1", "MUC2", "FFAR2", "FFAR3", "HDAC1", "AHR", "IL22", "NOD2", "NR1I2", "TLR4"}),
    "Kidney_Renal_Fluid": ("신장·수분전해질", {"AQP2", "NR1H4", "PLA2G4A", "NOS3", "PPARG", "SIRT1", "NFE2L2", "TGFB1"}),
    "Liver_Hepatobiliary": ("간·담즙대사", {"NR1H4", "GPBAR1", "LDLR", "PRKAA1", "PPARG", "UCP2", "STAT3", "HMOX1", "AKT1"}),
    "Immune_Macrophage_Treg": ("선천면역·항염(Treg)", {"RELA", "NFKB1", "NLRP3", "TNF", "IL6", "IL1B", "IL10", "FOXP3", "MYD88", "PTGS2", "JAK2"}),
    "Vascular_Endothelium": ("심혈관·말초내피", {"NOS3", "HMOX1", "ICAM1", "NFE2L2", "SIRT1", "NOS2", "MMP9", "HIF1A", "ESR2"}),
    "Brain_Neuro_Vagal": ("뇌신경·자율신경", {"TRPA1", "TRPV1", "ADRB2", "ADORA2A", "BCL2", "GSK3B", "MAPK14", "P2RX7", "PDE4B"}),
}


def _simulate_formula_4axis_profile(con: duckdb.DuckDBPyConnection, herb_map: Dict[str, Tuple[str, float, str]]) -> Dict[str, Any]:
    """
    Computes rapid (<15ms) dose-weighted Systemic (`P_sys`), Gut-Microbiome (`P_gut`),
    Dual Noisy-OR (`P_dual`), KEGG pathway scores, and 6-organ tropism profile for any formula!
    Hill dose scaling: `phi_dose(g) = (g / 6.0)^1.15 / (0.65 + (g / 6.0)^1.15)`
    """
    if not herb_map:
        return {"p_sys": {}, "p_gut": {}, "p_dual": {}, "sys_total": 0.0, "gut_total": 0.0, "organs": {}, "kegg": {}}

    hids = list(herb_map.keys())
    placeholders = ",".join(["?"] * len(hids))
    hc_df = con.execute(
        f"""
        SELECT hc.herb_id, hc.compound_id, c.compound_name,
               (c.default_is_blood_absorbed OR hc.empirical_blood_detected) AS empirical_blood_absorbed,
               hc.base_content_mg_g AS content_mg_per_g,
               hc.raw_multiplier AS raw_factor,
               hc.wine_fried_multiplier AS wine_fried_factor,
               hc.charred_multiplier AS charred_factor
        FROM herb_compounds hc
        JOIN compounds c ON hc.compound_id = c.compound_id
        WHERE hc.herb_id IN ({placeholders})
        """,
        hids,
    ).fetchdf()

    comp_sys_load: Dict[str, float] = defaultdict(float)
    comp_gut_load: Dict[str, float] = defaultdict(float)

    for _, r in hc_df.iterrows():
        hid = str(r["herb_id"])
        _, grams, proc = herb_map[hid]
        d_norm = max(0.05, grams / 6.0)
        phi_dose = (d_norm ** 1.15) / (0.65 + (d_norm ** 1.15))
        pfac = float(
            r["wine_fried_factor"] if proc == "wine_fried"
            else (r["charred_factor"] if proc == "charred" else r["raw_factor"])
        )
        content_scale = min(1.35, 0.45 + math.log1p(float(r["content_mg_per_g"])) / 4.2)
        cname = str(r["compound_name"])
        if bool(r["empirical_blood_absorbed"]):
            comp_sys_load[cname] += phi_dose * pfac * content_scale
        else:
            comp_gut_load[cname] += phi_dose * pfac * content_scale
            # Aglycone cleavage spillover into systemic circulation (32% efficiency)
            comp_sys_load[cname] += 0.32 * phi_dose * pfac * content_scale

    # Systemic targets (`curated_targets`)
    ct_df = con.execute("SELECT compound_name, gene_symbol, pchembl_equiv FROM curated_targets").fetchdf()
    sys_evid: Dict[str, List[float]] = defaultdict(list)
    for _, r in ct_df.iterrows():
        cn = str(r["compound_name"])
        if cn in comp_sys_load:
            load = min(1.45, comp_sys_load[cn])
            aff = min(0.95, max(0.25, (float(r["pchembl_equiv"]) - 4.8) / 3.4))
            sys_evid[str(r["gene_symbol"])].append(min(0.94, load * aff * 0.72))

    p_sys: Dict[str, float] = {}
    for g, probs in sys_evid.items():
        prod = 1.0
        for p in probs:
            prod *= (1.0 - p)
        p_sys[g] = round(1.0 - prod, 4)

    # Gut microbiome targets (`masi_interactions` -> `gutmgene_l2_l3` -> `gutmgene_l3_l4` + `gutmgene_l2_l4`)
    masi_df = con.execute("SELECT compound_name, microbe_name, confidence FROM masi_interactions").fetchdf()
    l23_df = con.execute("SELECT microbe_name, metabolite_name, confidence FROM gutmgene_l2_l3").fetchdf()
    l34_df = con.execute("SELECT metabolite_name, gene_symbol, confidence FROM gutmgene_l3_l4").fetchdf()
    l24_df = con.execute("SELECT microbe_name, gene_symbol, confidence FROM gutmgene_l2_l4").fetchdf()

    taxon_load: Dict[str, float] = defaultdict(float)
    for _, r in masi_df.iterrows():
        cn = str(r["compound_name"])
        load = comp_gut_load.get(cn, 0.0) + 0.25 * comp_sys_load.get(cn, 0.0)
        if load > 0:
            taxon_load[str(r["microbe_name"])] += load * float(r["confidence"])

    metab_load: Dict[str, float] = defaultdict(float)
    for _, r in l23_df.iterrows():
        tx = str(r["microbe_name"])
        if tx in taxon_load:
            metab_load[str(r["metabolite_name"])] += min(1.3, taxon_load[tx]) * float(r["confidence"])

    gut_evid: Dict[str, List[float]] = defaultdict(list)
    for _, r in l34_df.iterrows():
        mt = str(r["metabolite_name"])
        if mt in metab_load:
            m_act = min(1.3, metab_load[mt])
            gut_evid[str(r["gene_symbol"])].append(min(0.92, m_act * float(r["confidence"]) * 0.52))
    for _, r in l24_df.iterrows():
        tx = str(r["microbe_name"])
        if tx in taxon_load:
            t_act = min(1.25, taxon_load[tx])
            gut_evid[str(r["gene_symbol"])].append(min(0.90, t_act * float(r["confidence"]) * 0.48))

    p_gut: Dict[str, float] = {}
    for g, probs in gut_evid.items():
        prod = 1.0
        for p in probs:
            prod *= (1.0 - p)
        p_gut[g] = round(1.0 - prod, 4)

    all_genes = set(p_sys.keys()) | set(p_gut.keys())
    p_dual: Dict[str, float] = {}
    for g in all_genes:
        ps, pg = p_sys.get(g, 0.0), p_gut.get(g, 0.0)
        p_dual[g] = round(1.0 - (1.0 - ps) * (1.0 - pg), 4)

    organs: Dict[str, float] = {}
    for org_key, (_, gset) in ORGAN_GENE_WEIGHTS.items():
        vals = sorted([p_dual.get(g, 0.0) for g in gset], reverse=True)[:5]
        organs[org_key] = round(sum(vals) / max(1, len(gset) if len(gset) < 5 else 5), 4)

    kegg_df = con.execute("SELECT pathway_id, pathway_name, genes_csv FROM kegg_pathways").fetchdf()
    kegg_scores: Dict[str, Dict[str, Any]] = {}
    for _, r in kegg_df.iterrows():
        pid = str(r["pathway_id"])
        pname = str(r["pathway_name"])
        gset = [x.strip() for x in str(r["genes_csv"]).split(",") if x.strip()]
        if not gset:
            continue
        score = sum(p_dual.get(g, 0.0) for g in gset) / len(gset)
        kegg_scores[pid] = {"pathway_id": pid, "pathway_name": pname, "score": round(score, 4)}

    return {
        "p_sys": p_sys,
        "p_gut": p_gut,
        "p_dual": p_dual,
        "sys_total": round(sum(p_sys.values()), 3),
        "gut_total": round(sum(p_gut.values()), 3),
        "organs": organs,
        "kegg": kegg_scores,
    }


def compare_formula_pair(db_path: Path, base_slug: str, target_slug: str) -> Dict[str, Any]:
    """
    Computes a full traditional (*Yakjing* + Fangyi) and 4-Axis molecular differential comparison
    between `base_slug` (기준 처방 A) and `target_slug` (비교 가감·증량 처방 B).
    """
    formulas, _ = _load_all_formulas_from_duckdb(db_path)
    if base_slug not in formulas:
        raise KeyError(f"Unknown base formula slug: {base_slug}")
    if target_slug not in formulas:
        raise KeyError(f"Unknown target formula slug: {target_slug}")

    fa, fb = formulas[base_slug], formulas[target_slug]
    ma, mb = fa["herb_map"], fb["herb_map"]
    sa, sb = set(ma.keys()), set(mb.keys())

    added_herbs = []
    for h in sorted(sb - sa, key=lambda k: -mb[k][1]):
        hname, gb, proc = mb[h]
        yj = get_yakjing_for_herb(hname)
        added_herbs.append({
            "herb_id": h,
            "herb_name": hname,
            "base_grams": 0.0,
            "target_grams": gb,
            "delta_grams": gb,
            "processing": proc,
            "yakjing_original": yj["original"] if yj else "",
            "yakjing_juchi": yj["juchi_ko"] if yj else "",
            "yakjing_link": yj["pharmacology_link"] if yj else "",
        })

    removed_herbs = []
    for h in sorted(sa - sb, key=lambda k: -ma[k][1]):
        hname, ga, proc = ma[h]
        yj = get_yakjing_for_herb(hname)
        removed_herbs.append({
            "herb_id": h,
            "herb_name": hname,
            "base_grams": ga,
            "target_grams": 0.0,
            "delta_grams": -ga,
            "processing": proc,
            "yakjing_original": yj["original"] if yj else "",
            "yakjing_juchi": yj["juchi_ko"] if yj else "",
            "yakjing_link": yj["pharmacology_link"] if yj else "",
        })

    dose_changed_herbs = []
    unchanged_herbs = []
    for h in sorted(sa & sb, key=lambda k: -max(ma[k][1], mb[k][1])):
        hname, ga, proca = ma[h]
        _, gb, procb = mb[h]
        yj = get_yakjing_for_herb(hname)
        rec = {
            "herb_id": h,
            "herb_name": hname,
            "base_grams": ga,
            "target_grams": gb,
            "delta_grams": round(gb - ga, 2),
            "fold_ratio": round(gb / max(0.1, ga), 2),
            "processing": procb,
            "yakjing_original": yj["original"] if yj else "",
            "yakjing_juchi": yj["juchi_ko"] if yj else "",
            "yakjing_link": yj["pharmacology_link"] if yj else "",
        }
        if abs(gb - ga) >= 0.1 or proca != procb:
            dose_changed_herbs.append(rec)
        else:
            unchanged_herbs.append(rec)

    con = duckdb.connect(str(db_path), read_only=True)
    try:
        prof_a = _simulate_formula_4axis_profile(con, ma)
        prof_b = _simulate_formula_4axis_profile(con, mb)
    finally:
        con.close()

    # Gene deltas
    all_genes = set(prof_a["p_dual"].keys()) | set(prof_b["p_dual"].keys())
    gene_deltas = []
    for g in all_genes:
        pa, pb = prof_a["p_dual"].get(g, 0.0), prof_b["p_dual"].get(g, 0.0)
        d = round(pb - pa, 4)
        if abs(d) >= 0.015:
            gene_deltas.append({
                "gene": g,
                "base_prob": pa,
                "target_prob": pb,
                "delta": d,
                "sys_delta": round(prof_b["p_sys"].get(g, 0.0) - prof_a["p_sys"].get(g, 0.0), 4),
                "gut_delta": round(prof_b["p_gut"].get(g, 0.0) - prof_a["p_gut"].get(g, 0.0), 4),
            })
    gene_deltas.sort(key=lambda x: -abs(x["delta"]))

    # Organ tropism deltas
    organ_comparison = []
    for org_key, (org_ko, _) in ORGAN_GENE_WEIGHTS.items():
        oa, ob = prof_a["organs"].get(org_key, 0.0), prof_b["organs"].get(org_key, 0.0)
        organ_comparison.append({
            "organ_key": org_key,
            "organ_ko": org_ko,
            "base_score": oa,
            "target_score": ob,
            "delta": round(ob - oa, 4),
        })

    # KEGG pathway deltas
    kegg_deltas = []
    for pid in set(prof_a["kegg"].keys()) | set(prof_b["kegg"].keys()):
        ka = prof_a["kegg"].get(pid, {"pathway_name": pid, "score": 0.0})
        kb = prof_b["kegg"].get(pid, {"pathway_name": pid, "score": 0.0})
        d = round(kb["score"] - ka["score"], 4)
        if abs(d) >= 0.005:
            kegg_deltas.append({
                "pathway_id": pid,
                "pathway_name": kb.get("pathway_name") or ka.get("pathway_name"),
                "base_score": ka["score"],
                "target_score": kb["score"],
                "delta": d,
            })
    kegg_deltas.sort(key=lambda x: -abs(x["delta"]))

    # Synthesize KMD & Bioscience narrative (curated exact match, reverse match, or dynamic Yakjing synthesis)
    commentary = _synthesize_pair_commentary(
        fa, fb, added_herbs, removed_herbs, dose_changed_herbs, unchanged_herbs, prof_a, prof_b, gene_deltas, organ_comparison
    )

    return {
        "base": {
            "slug": fa["slug"],
            "short_name": fa["short_name"],
            "title_ko": fa["title_ko"],
            "book_dosage_raw": fa["book_dosage_raw"],
            "indication": fa["indication"],
            "family": fa["family"],
            "herbs": fa["herbs"],
            "sys_total": prof_a["sys_total"],
            "gut_total": prof_a["gut_total"],
        },
        "target": {
            "slug": fb["slug"],
            "short_name": fb["short_name"],
            "title_ko": fb["title_ko"],
            "book_dosage_raw": fb["book_dosage_raw"],
            "indication": fb["indication"],
            "family": fb["family"],
            "herbs": fb["herbs"],
            "sys_total": prof_b["sys_total"],
            "gut_total": prof_b["gut_total"],
        },
        "diff": {
            "added_herbs": added_herbs,
            "removed_herbs": removed_herbs,
            "dose_changed_herbs": dose_changed_herbs,
            "unchanged_herbs": unchanged_herbs,
        },
        "wing_shift": {
            "sys_delta": round(prof_b["sys_total"] - prof_a["sys_total"], 3),
            "gut_delta": round(prof_b["gut_total"] - prof_a["gut_total"], 3),
            "base_sys_ratio_pct": round(100.0 * prof_a["sys_total"] / max(0.01, prof_a["sys_total"] + prof_a["gut_total"]), 1),
            "target_sys_ratio_pct": round(100.0 * prof_b["sys_total"] / max(0.01, prof_b["sys_total"] + prof_b["gut_total"]), 1),
        },
        "gene_deltas": gene_deltas[:14],
        "organ_comparison": organ_comparison,
        "kegg_deltas": kegg_deltas[:8],
        "commentary": commentary,
    }


def _synthesize_pair_commentary(
    fa: Dict[str, Any],
    fb: Dict[str, Any],
    added: List[Dict[str, Any]],
    removed: List[Dict[str, Any]],
    dose_changed: List[Dict[str, Any]],
    unchanged: List[Dict[str, Any]],
    prof_a: Dict[str, Any],
    prof_b: Dict[str, Any],
    gene_deltas: List[Dict[str, Any]],
    organ_comp: List[Dict[str, Any]],
) -> Dict[str, str]:
    pair_key = (fa["slug"], fb["slug"])
    rev_key = (fb["slug"], fa["slug"])
    if pair_key in CURATED_PAIR_COMMENTARIES:
        return CURATED_PAIR_COMMENTARIES[pair_key]
    if rev_key in CURATED_PAIR_COMMENTARIES:
        c = CURATED_PAIR_COMMENTARIES[rev_key]
        return {
            "headline": f"[역방향 가감 대비] {fb['short_name']} ⇄ {fa['short_name']} ({c['headline']})",
            "kmd_fangyi": c["kmd_fangyi"],
            "bio_mech": c["bio_mech"],
        }

    # Dynamic high-precision Yakjing + 4-Axis synthesis for all 128,000+ arbitrary formula pairs
    na, nb = fa["short_name"], fb["short_name"]
    head_bits = []
    if added:
        head_bits.append("+" + "·".join(f"{x['herb_name']}({x['target_grams']:g}g)" for x in added[:3]))
    if removed:
        head_bits.append("-" + "·".join(f"{x['herb_name']}({x['base_grams']:g}g)" for x in removed[:3]))
    if dose_changed:
        head_bits.append("용량조절 " + "·".join(f"{x['herb_name']} {x['base_grams']:g}→{x['target_grams']:g}g" for x in dose_changed[:3]))
    headline = f"{na} → {nb}: {' / '.join(head_bits) if head_bits else '동일 구성 배합'}"

    kmd_lines = []
    if unchanged:
        core_str = ", ".join(x["herb_name"] for x in unchanged[:5])
        kmd_lines.append(f"두 처방은 공통 기본 골격({core_str})을 공유하면서 병위(病位)와 주치증을 이동시킵니다.")
    if added:
        yj_adds = [
            f"{x['herb_name']}({x['target_grams']:g}g" + (f", 《약징》 주치: {x['yakjing_juchi']}" if x["yakjing_juchi"] else "") + ")"
            for x in added[:3]
        ]
        kmd_lines.append(f"새로 가미(加味)된 {', '.join(yj_adds)}이(가) 투입되어『{fb['indication'].split('[')[0].strip()}』방향으로 효력을 확장합니다.")
    if removed:
        yj_rems = [
            f"{x['herb_name']}({x['base_grams']:g}g" + (f", 《약징》 주치: {x['yakjing_juchi']}" if x["yakjing_juchi"] else "") + ")"
            for x in removed[:3]
        ]
        kmd_lines.append(f"기존 {na}에서 {', '.join(yj_rems)}을(를) 거(去)함으로써 해당 약재의 수렴·조습·완급 견제를 덜어내고 남은 주약의 방향성을 선명하게 집중시킵니다.")
    if dose_changed:
        dc_strs = [
            f"{x['herb_name']} {x['base_grams']:g}g → {x['target_grams']:g}g ({x['fold_ratio']}배)"
            for x in dose_changed[:3]
        ]
        kmd_lines.append(f"특히 공통 약재 중 {', '.join(dc_strs)} 용량 변화가 군신좌사(君臣佐使)의 무게중심을 재편합니다.")

    up_genes = [f"{g['gene']}({g['delta']:+.2f})" for g in gene_deltas if g["delta"] > 0][:3]
    dn_genes = [f"{g['gene']}({g['delta']:+.2f})" for g in gene_deltas if g["delta"] < 0][:3]
    top_org_shift = sorted(organ_comp, key=lambda x: -abs(x["delta"]))[0] if organ_comp else None

    bio_lines = [
        f"Hill 몰 용량-점유율 시뮬레이션 결과, 전신 혈중 흡수 축 총량은 {prof_a['sys_total']:.2f} → {prof_b['sys_total']:.2f} ({prof_b['sys_total'] - prof_a['sys_total']:+.2f}), "
        f"장내 미생물 대사 축 총량은 {prof_a['gut_total']:.2f} → {prof_b['gut_total']:.2f} ({prof_b['gut_total'] - prof_a['gut_total']:+.2f})로 변동합니다."
    ]
    if up_genes:
        bio_lines.append(f"가감·증량에 의해 상향 강화된 핵심 L4 숙주 표적은 {', '.join(up_genes)}이며" + (f", 반대로 감약된 표적은 {', '.join(dn_genes)}입니다." if dn_genes else "입니다."))
    elif dn_genes:
        bio_lines.append(f"약재 거제·감량에 의해 선택적으로 감약된 L4 숙주 표적은 {', '.join(dn_genes)}입니다.")
    if top_org_shift and abs(top_org_shift["delta"]) > 0.005:
        dir_ko = "강화" if top_org_shift["delta"] > 0 else "완화"
        bio_lines.append(
            f"6대 장기 귀경에서는 '{top_org_shift['organ_ko']}' 축이 {top_org_shift['base_score']:.3f} → {top_org_shift['target_score']:.3f} ({top_org_shift['delta']:+.3f})로 가장 뚜렷하게 {dir_ko}됩니다."
        )

    return {
        "headline": headline,
        "kmd_fangyi": " ".join(kmd_lines),
        "bio_mech": " ".join(bio_lines),
    }


# ==============================================================================
# 5. Neighborhood Lineage & Tutorial Embedded Interactive Zoom/Pan Mini-Atlas HTML
# ==============================================================================
def get_formula_neighborhood_comparisons(db_path: Path, focus_slug: str, max_neighbors: int = 4) -> Dict[str, Any]:
    """
    Finds the immediate lineage neighborhood (parent, children, and closest compositional siblings)
    around `focus_slug` for embedding directly inside Track I & Track II tutorials!
    Gracefully handles custom/single-herb runs by matching against the closest classical formula if needed.
    """
    formulas, _ = _load_all_formulas_from_duckdb(db_path)
    if focus_slug not in formulas:
        # Map classic alias slugs like `Oryeong_San` -> `SH068_Oryeong_San_SH`, `Banha_Sasim_Tang` -> `SH057_Banha_Sasim_Tang_SH`
        alias_map = {
            "Oryeong_San": "SH068_Oryeong_San_SH",
            "Banha_Sasim_Tang": "SH057_Banha_Sasim_Tang_SH",
            "Galgeun_Hwanggeum_Hwangnyeon_Tang": "SH028_Galgeun_Hwanggeum_Hwangnyeon_Tang_SH",
            "Sosiho_Tang": "SH029_Sosiho_Tang_SH",
            "Rhubarb_Licorice_Barrier": "SJ_P2_Daehwang_Gamcho_Tang",
            "Samhwang_Sasim_Tang": "SJ_P4_Samhwang_Sasim_Tang",
            "Pyeongwi_San": "SJ_P7_Pyeongwi_San_Book",
            "Jakyak_Gamcho_Tang": "SH094_Jakyak_Gamcho_Tang_SH",
            "Yukmi_Jihwang_Tang": "F13",
            "Bojung_Ikgi_Tang": "F06",
        }
        focus_slug = alias_map.get(focus_slug, "")
        if focus_slug not in formulas:
            return {"available": False}
    else:
        # Upgrade classic benchmark slug to its canonical Shanghan-Jingui lineage node when appropriate
        upgrade_map = {
            "F12": "SH068_Oryeong_San_SH",
            "Oryeong_San": "SH068_Oryeong_San_SH",
            "Banha_Sasim_Tang": "SH057_Banha_Sasim_Tang_SH",
            "Galgeun_Hwanggeum_Hwangnyeon_Tang": "SH028_Galgeun_Hwanggeum_Hwangnyeon_Tang_SH",
            "Sosiho_Tang": "SH029_Sosiho_Tang_SH",
            "Rhubarb_Licorice_Barrier": "SJ_P2_Daehwang_Gamcho_Tang",
            "Samhwang_Sasim_Tang": "SJ_P4_Samhwang_Sasim_Tang",
            "Pyeongwi_San": "SJ_P7_Pyeongwi_San_Book",
            "Jakyak_Gamcho_Tang": "SH094_Jakyak_Gamcho_Tang_SH",
        }
        if focus_slug in upgrade_map and upgrade_map[focus_slug] in formulas:
            focus_slug = upgrade_map[focus_slug]

    f_focus = formulas[focus_slug]
    if f_focus["tradition"] in ("shanghan", "sasang", "wenbing", "modern_clinical"):
        tradition = f_focus["tradition"]
    elif focus_slug in ("Yukmi_Jihwang_Tang", "Bojung_Ikgi_Tang"):
        tradition = "sasang"
    else:
        tradition = "shanghan"
    atlas = build_formula_atlas_graph(db_path, tradition=tradition)

    neighbor_edges = []
    neighbor_slugs: List[str] = []
    for e in atlas["edges"]:
        if e["source"] == focus_slug and e["target"] not in neighbor_slugs:
            neighbor_slugs.append(e["target"])
            neighbor_edges.append({"peer": e["target"], "direction": "child", "label": e["label"]})
        elif e["target"] == focus_slug and e["source"] not in neighbor_slugs:
            neighbor_slugs.insert(0, e["source"])
            neighbor_edges.insert(0, {"peer": e["source"], "direction": "parent", "label": e["label"]})

    # Add 2-hop iconic siblings (e.g. for 계지가황기탕 <-> 황기계지오물탕 or 계지거작약탕 <-> 계지감초탕)
    if len(neighbor_slugs) < max_neighbors:
        parents = [x["peer"] for x in neighbor_edges if x["direction"] == "parent"]
        for p in parents:
            for e in atlas["edges"]:
                if e["source"] == p and e["target"] != focus_slug and e["target"] not in neighbor_slugs:
                    neighbor_slugs.append(e["target"])
                    auto_b, _ = _summarize_edge_badge(f_focus, formulas[e["target"]])
                    neighbor_edges.append({"peer": e["target"], "direction": "sibling", "label": auto_b})
                    if len(neighbor_slugs) >= max_neighbors:
                        break

    # Fallback for post-classical benchmark pairs (e.g. Scutellaria_Coptis_Colitis, Hwangnyeon_Haedok_Tang): find top overlapping prescriptions
    if not neighbor_edges:
        set_f = set(f_focus["herb_map"].keys())
        scored = []
        for cand_slug, f_cand in formulas.items():
            if cand_slug == focus_slug:
                continue
            set_c = set(f_cand["herb_map"].keys())
            inter = len(set_f & set_c)
            if inter > 0:
                scored.append((inter / len(set_f | set_c), cand_slug))
        scored.sort(reverse=True)
        for _, cand_slug in scored[:max_neighbors]:
            auto_b, _ = _summarize_edge_badge(f_focus, formulas[cand_slug])
            neighbor_edges.append({"peer": cand_slug, "direction": "child", "label": auto_b})

    selected_peers = neighbor_edges[:max_neighbors]
    comparisons = []
    for item in selected_peers:
        peer_slug = item["peer"]
        if item["direction"] == "parent":
            comp = compare_formula_pair(db_path, peer_slug, focus_slug)
        else:
            comp = compare_formula_pair(db_path, focus_slug, peer_slug)
        comp["relation_to_focus"] = item["direction"]
        comp["edge_badge"] = item["label"]
        comparisons.append(comp)

    return {
        "available": True,
        "focus": f_focus,
        "tradition": tradition,
        "comparisons": comparisons,
    }


def render_tutorial_lineage_section_html(db_path: Path, focus_slug: str, track: str = "kmd") -> str:
    """
    Renders a self-contained, responsive touch/wheel Zoomable & Pannable SVG Formula Lineage Mini-Atlas
    + Side-by-Side Gram & 4-Axis Diverging Delta Comparison section for Track I (`kmd`) or Track II (`bio`).
    """
    nb = get_formula_neighborhood_comparisons(db_path, focus_slug, max_neighbors=4)
    if not nb.get("available") or not nb.get("comparisons"):
        return ""

    focus = nb["focus"]
    comps: List[Dict[str, Any]] = nb["comparisons"]
    uid = f"mini_atlas_{track}_{abs(hash(focus['slug'])) % 99991}"

    # Build clean radial SVG mini-map (center = focus formula, ring = up to 4 neighbor formulas)
    cx, cy = 430.0, 215.0
    angles = [-2.55, -0.58, 0.62, 2.52]
    svg_edges = []
    svg_nodes = []

    for idx, c in enumerate(comps):
        is_parent = c["relation_to_focus"] == "parent"
        peer = c["base"] if is_parent else c["target"]
        ang = angles[idx % len(angles)]
        px = round(cx + 275.0 * math.cos(ang), 1)
        py = round(cy + 132.0 * math.sin(ang), 1)
        mx, my = round((cx + px) / 2.0, 1), round((cy + py) / 2.0, 1)
        rel_tag = "원방(母方)" if is_parent else ("가감 분화방" if c["relation_to_focus"] == "child" else "형제 변방")
        stroke_col = "#3C5488" if is_parent else ("#C84B31" if c["relation_to_focus"] == "child" else "#1F7A6E")

        x1, y1, x2, y2 = (px, py, cx, cy) if is_parent else (cx, cy, px, py)
        badge_txt = html.escape(c["edge_badge"][:24])
        bw = max(88, min(195, len(badge_txt) * 10 + 22))

        svg_edges.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke_col}" stroke-width="2.2" stroke-dasharray="{"" if c["relation_to_focus"] != "sibling" else "5,4"}" marker-end="url(#arr_{uid})"/>'
            f'<rect x="{mx - bw/2:.1f}" y="{my - 12:.1f}" width="{bw}" height="23" rx="11.5" fill="#FFFFFF" stroke="{stroke_col}" stroke-width="1.3"/>'
            f'<text x="{mx}" y="{my + 3.5:.1f}" text-anchor="middle" font-size="11" font-weight="700" fill="{stroke_col}">{badge_txt}</text>'
        )
        peer_name = html.escape(peer["short_name"])
        peer_dose = html.escape((peer["book_dosage_raw"] or " · ".join(f"{h['herb_name']}{h['grams']:g}" for h in peer["herbs"]))[:30])
        svg_nodes.append(
            f'<g transform="translate({px},{py})">'
            f'<rect x="-102" y="-32" width="204" height="64" rx="12" fill="#FFFFFF" stroke="{stroke_col}" stroke-width="2"/>'
            f'<text x="0" y="-12" text-anchor="middle" font-size="10" font-weight="700" fill="{stroke_col}">{rel_tag}</text>'
            f'<text x="0" y="6" text-anchor="middle" font-size="13.5" font-weight="800" fill="#1F242D">{peer_name}</text>'
            f'<text x="0" y="22" text-anchor="middle" font-size="10" fill="#525B6B">{peer_dose}</text>'
            f'</g>'
        )

    focus_name = html.escape(focus["short_name"])
    focus_dose = html.escape((focus["book_dosage_raw"] or " · ".join(f"{h['herb_name']}{h['grams']:g}g" for h in focus["herbs"]))[:34])
    svg_center = (
        f'<g transform="translate({cx},{cy})">'
        f'<rect x="-118" y="-38" width="236" height="76" rx="15" fill="#1F242D" stroke="#C84B31" stroke-width="2.8"/>'
        f'<text x="0" y="-15" text-anchor="middle" font-size="10.5" font-weight="700" fill="#F6AD55">현재 분석 기준 처방 · {html.escape(focus["family"])}</text>'
        f'<text x="0" y="6" text-anchor="middle" font-size="15" font-weight="800" fill="#FFFFFF">{focus_name}</text>'
        f'<text x="0" y="24" text-anchor="middle" font-size="10.5" fill="#E2E8F0">{focus_dose}</text>'
        f'</g>'
    )

    # Render differential cards
    cards_html = []
    for c in comps:
        cm = c["commentary"]
        diff = c["diff"]
        pills = []
        for x in diff["added_herbs"]:
            pills.append(f'<span style="display:inline-block;padding:2px 9px;border-radius:999px;background:#E6F4F1;color:#145A50;font-size:12px;font-weight:700;margin:2px;">+가미 {html.escape(x["herb_name"])} {x["target_grams"]:g}g</span>')
        for x in diff["removed_herbs"]:
            pills.append(f'<span style="display:inline-block;padding:2px 9px;border-radius:999px;background:#FDECEC;color:#9B2C2C;font-size:12px;font-weight:700;margin:2px;">−거제 {html.escape(x["herb_name"])} {x["base_grams"]:g}g</span>')
        for x in diff["dose_changed_herbs"]:
            pills.append(f'<span style="display:inline-block;padding:2px 9px;border-radius:999px;background:#EEF2F9;color:#2D4373;font-size:12px;font-weight:700;margin:2px;">⇅용량 {html.escape(x["herb_name"])} {x["base_grams"]:g}→{x["target_grams"]:g}g ({x["fold_ratio"]}×)</span>')

        # Mini diverging SVG bar for top 5 shifted L4 genes
        g_bars = []
        for g in c["gene_deltas"][:5]:
            pct = min(46.0, abs(g["delta"]) * 95.0)
            is_pos = g["delta"] >= 0
            b_col = "#1F7A6E" if is_pos else "#C84B31"
            left_css = f"left:50%;width:{pct:.1f}%;" if is_pos else f"left:{50.0 - pct:.1f}%;width:{pct:.1f}%;"
            g_bars.append(
                f'<div style="display:grid;grid-template-columns:76px 1fr 68px;align-items:center;gap:8px;font-size:11.5px;margin:3px 0;">'
                f'<code style="font-weight:700;color:#1F242D;">{html.escape(g["gene"])}</code>'
                f'<div style="position:relative;height:9px;background:#EDF0F5;border-radius:4px;overflow:hidden;">'
                f'<div style="position:absolute;left:50%;top:0;bottom:0;width:1px;background:#94A3B8;"></div>'
                f'<div style="position:absolute;top:1px;bottom:1px;{left_css}background:{b_col};border-radius:3px;"></div>'
                f'</div>'
                f'<span style="text-align:right;font-family:monospace;font-weight:700;color:{b_col};">{g["delta"]:+.3f}</span>'
                f'</div>'
            )

        body_text = cm["kmd_fangyi"] if track == "kmd" else cm["bio_mech"]
        sub_text = cm["bio_mech"] if track == "kmd" else cm["kmd_fangyi"]
        sub_label = "4축 분자약리 이동 요약" if track == "kmd" else "고방 약징(藥徵)·사상 방의 맥락"

        cards_html.append(
            f'<div style="border:1px solid #DCE2EC;border-radius:12px;padding:16px 18px;background:#FFFFFF;">'
            f'<div style="font-size:14.5px;font-weight:800;color:#1F242D;margin-bottom:6px;">{html.escape(cm["headline"])}</div>'
            f'<div style="margin-bottom:8px;">{"".join(pills)}</div>'
            f'<p style="font-size:13.2px;line-height:1.68;color:#252B36;margin:6px 0;">{html.escape(body_text)}</p>'
            f'<div style="font-size:12.2px;line-height:1.6;color:#4A5568;background:#F7F9FC;border-left:3px solid #3C5488;padding:8px 11px;border-radius:6px;margin-top:8px;">'
            f'<strong>[{sub_label}]</strong> {html.escape(sub_text)}</div>'
            + (
                f'<div style="margin-top:10px;padding-top:8px;border-top:1px dashed #E2E8F0;">'
                f'<div style="font-size:11.5px;font-weight:700;color:#525B6B;margin-bottom:4px;">L4 숙주 표적 확률 변화 (ΔP_dual: {html.escape(c["target"]["short_name"])} − {html.escape(c["base"]["short_name"])})</div>'
                f'{"".join(g_bars)}</div>'
                if g_bars else ""
            )
            + '</div>'
        )

    section_title = (
        f"처방 계보 지도 & 인접 가감·용량 증감 방의(方意) 대비 — {focus_name} 중심"
        if track == "kmd"
        else f"Counterfactual Formulation Perturbation & Lineage Differential Atlas — {focus_name}"
    )
    section_desc = (
        "상한금궤 및 동의수세보원 처방은 기본 골격에서 특정 약재를 넣고(加) 빼거나(去) 그램 용량을 증감하여 주치증을 정밀 전환합니다. 아래 반응형 지도는 마우스 휠·드래그 및 모바일 두 손가락 핀치 줌인/줌아웃을 지원합니다."
        if track == "kmd"
        else "인접 계보 처방과의 약재 가감(+加/−去) 및 그램 용량 변화(Δg)가 Hill 몰 수용체 점유율 φ_dose와 전신 흡수 축·장내 미생물 축 L4 표적 확률(ΔP_dual)을 어떻게 이동시키는지 정량 대조합니다. (핀치 줌·드래그 지원)"
    )

    return f"""
    <section style="margin:28px 0;padding:22px;border:1px solid #D5DCE6;border-radius:16px;background:#FAFBFD;">
      <div style="display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:10px;margin-bottom:10px;">
        <div>
          <div style="font-size:11.5px;font-weight:800;letter-spacing:0.06em;text-transform:uppercase;color:#3C5488;">Interactive Formula Lineage &amp; Dosage Differential Map</div>
          <h3 style="font-size:18px;font-weight:800;color:#1F242D;margin:3px 0 0 0;">{section_title}</h3>
        </div>
        <div style="display:flex;gap:6px;flex-wrap:wrap;">
          <button type="button" onclick="window['{uid}_zoom'](1.22)" aria-label="처방 지도 확대" style="min-height:36px;min-width:36px;padding:4px 11px;border-radius:8px;border:1px solid #CBD5E1;background:#FFF;font-weight:800;cursor:pointer;">＋ 확대</button>
          <button type="button" onclick="window['{uid}_zoom'](0.82)" aria-label="처방 지도 축소" style="min-height:36px;min-width:36px;padding:4px 11px;border-radius:8px;border:1px solid #CBD5E1;background:#FFF;font-weight:800;cursor:pointer;">－ 축소</button>
          <button type="button" onclick="window['{uid}_reset']()" aria-label="처방 지도 초기화" style="min-height:36px;padding:4px 11px;border-radius:8px;border:1px solid #CBD5E1;background:#FFF;font-size:12px;font-weight:700;cursor:pointer;">초기화</button>
        </div>
      </div>
      <p style="font-size:13px;color:#4A5568;line-height:1.6;margin:0 0 12px 0;">{section_desc}</p>
      <div id="{uid}_vp" role="region" tabindex="0" aria-label="{focus_name} 가감 계보 지도" style="position:relative;width:100%;height:390px;border:1px solid #DCE2EC;border-radius:12px;background:radial-gradient(circle at 1px 1px, #CBD5E1 1px, transparent 0) 0 0/20px 20px, #FFFFFF;overflow:hidden;touch-action:none;cursor:grab;margin-bottom:16px;">
        <svg id="{uid}_svg" viewBox="0 0 860 430" style="width:100%;height:100%;user-select:none;">
          <defs>
            <marker id="arr_{uid}" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
              <path d="M 0 1 L 10 5 L 0 9 z" fill="#3C5488"/>
            </marker>
          </defs>
          <g id="{uid}_g">
            {''.join(svg_edges)}
            {''.join(svg_nodes)}
            {svg_center}
          </g>
        </svg>
      </div>
      <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,340px),1fr));gap:14px;">
        {''.join(cards_html)}
      </div>
      <script>
      (function(){{
        const vp = document.getElementById('{uid}_vp');
        const g = document.getElementById('{uid}_g');
        if(!vp || !g) return;
        let sc = 1, tx = 0, ty = 0;
        const pts = new Map();
        let lastDist = 0;
        function apply(){{ g.setAttribute('transform', 'translate(' + tx + ',' + ty + ') scale(' + sc + ')'); }}
        window['{uid}_zoom'] = function(f){{ sc = Math.min(3.2, Math.max(0.55, sc * f)); apply(); }};
        window['{uid}_reset'] = function(){{ sc = 1; tx = 0; ty = 0; apply(); }};
        vp.addEventListener('wheel', function(e){{
          e.preventDefault();
          const f = e.deltaY < 0 ? 1.12 : 0.89;
          sc = Math.min(3.2, Math.max(0.55, sc * f));
          apply();
        }}, {{passive:false}});
        vp.addEventListener('pointerdown', function(e){{
          vp.setPointerCapture(e.pointerId);
          pts.set(e.pointerId, {{x:e.clientX, y:e.clientY}});
          vp.style.cursor = 'grabbing';
        }});
        vp.addEventListener('pointermove', function(e){{
          if(!pts.has(e.pointerId)) return;
          const prev = pts.get(e.pointerId);
          const cur = {{x:e.clientX, y:e.clientY}};
          pts.set(e.pointerId, cur);
          if(pts.size === 1){{
            tx += (cur.x - prev.x) * 1.15;
            ty += (cur.y - prev.y) * 1.15;
            apply();
          }} else if(pts.size === 2){{
            const arr = Array.from(pts.values());
            const d = Math.hypot(arr[0].x - arr[1].x, arr[0].y - arr[1].y);
            if(lastDist > 0){{ sc = Math.min(3.2, Math.max(0.55, sc * (d / lastDist))); apply(); }}
            lastDist = d;
          }}
        }});
        function up(e){{ pts.delete(e.pointerId); if(pts.size < 2) lastDist = 0; vp.style.cursor = 'grab'; }}
        vp.addEventListener('pointerup', up);
        vp.addEventListener('pointercancel', up);
      }})();
      </script>
    </section>
    """
