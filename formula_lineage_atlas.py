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
    # --- 온병 방제 전수 (317방) 핵심 골격 계보 & 현대 전문임상 10인 전집 (214방) 계보 ---
    ("WB_TB002", "WB_TB003", "-은화·우방자 +상엽·국화·행인 (풍온폐해)"),
    ("WB_TB003", "WB_TB042", "+북사삼·패모·치자 (온조상폐)"),
    ("WB_TB042", "WB_TB045", "+석고·맥동·아교·인삼·비파엽 (중증온조)"),
    ("WB_TB003", "WB_TB046", "소엽·반하·전호·진피 전환 (양조외감)"),
    ("WB_TB004", "WB_TB005", "+인삼9 (기진대갈)"),
    ("WB_TB004", "WB_TB062", "+대황·행인·과루피 (담열폐위통부)"),
    ("WB_TB004", "WB_TB011", "+수우각·현삼 (기혈양번발반)"),
    ("WB_TB011", "WB_JW005", "+황련·황금·치자·연교·적작약·단피 (온역기혈양번)"),
    ("WB_TB056", "WB_TB065", "+대황·망초 (증수행주 통변)"),
    ("WB_TB065", "WB_TB061", "+인삼·당귀·아교·감초 (기음양허열결)"),
    ("WB_TB065", "WB_TB063", "+황련·황백·적작약 (심소장열결)"),
    ("WB_TB056", "WB_TB057", "-현삼 +북사삼·옥죽 (위음복구)"),
    ("WB_TB056", "WB_TB138", "+백작약·아교·마인·자감초 (하초복맥)"),
    ("WB_TB138", "WB_TB147", "+귀판·별갑·모려·계자황·오미자 (허풍내동)"),
    ("WB_TB138", "WB_TB121", "청호·별갑·생지황·지모·목단피 (야열조량)"),
    ("WB_TB026", "WB_TB013", "-생지황·단삼·황련 (청심포액열)"),
    ("WB_TB026", "WB_TB148", "수우각·생지황·작약·목단피 (열입혈분)"),
    ("WB_TB013", "WB_TB014", "+우황·사향·울금·황련·황금·치자 (량개심포)"),
    ("WB_TB032", "WB_JW003", "+곽향·복령·택사·저령·향시 (습중열경)"),
    ("WB_TB032", "WB_TB101", "+황금·복령·저령·대복피 (중초습열)"),
    ("WB_TB101", "WB_JW084", "+인진호·석창포·사간·연교·박하 (습열시독)"),
    ("WB_TB101", "WB_JW002", "황련·후박·석창포·향시·치자·노근 (습열곽란)"),
    ("WB_TB032", "WB_YL01", "빈랑·후박·초과·황금·지모·작약 (온역막원)"),
    ("WB_YL01", "WB_YL02", "+대황·갈근·강활·시호 (표리삼소)"),
    ("WB_YL01", "WB_YLS01", "백강잠·선퇴·강황·대황 (승청강탁총방)"),
    ("WB_YLS01", "WB_YLS02", "+은화·연교·황금·황련·지모·생지황 (경즉청지)"),
    ("WB_YLS01", "WB_YLS13", "+지실·후박·망초·삼황·치자 (중자사지)"),
    ("WB_TB057", "WB_JW001", "+서양삼·석곡·황련·죽엽·하엽·서과취의 (왕씨청서익기)"),
    # --- 현대 전문임상 10인 전집 내부 진화 계보 ---
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_09_Tuomin_Tang", "+목단피·생지황·적작약 (혈열풍조 탈민)"),
    ("GD01_WangQi_08_Tebing_Guominkang", "GD01_WangQi_10_Tuomin_Zhiti", "+백지·세신 (알레르기 비염 통규)"),
    ("GD04_XiaGuicheng_02_Jinghou_Ziyin", "GD04_XiaGuicheng_03_Jinghou_Culuan", "+토사자·파극천 (음중구양 촉난포)"),
    ("GD04_XiaGuicheng_03_Jinghou_Culuan", "GD04_XiaGuicheng_04_Jingjian_Pailuan", "+단삼·적작약·익모초·홍화 (보신활혈 촉배란)"),
    ("GD04_XiaGuicheng_04_Jingjian_Pailuan", "GD04_XiaGuicheng_05_Jingqian_Zhuyang", "+당삼·백출·음양곽 (경전 황체조양)"),
    ("GD04_XiaGuicheng_05_Jingqian_Zhuyang", "GD04_XiaGuicheng_06_Jingqian_Qingxin", "시호·단피·치자·황련·조구등 (심간울열 조율)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_02_Nizhuan_Changhua", "+삼릉·현호색·지룡·인삼 (장상피화생 역전)"),
    ("GD02_LiDiangui_01_Huazhuo_Jiedu", "GD02_LiDiangui_03_Huazhuo_Baowei", "+북사삼·석곡·백합·백작약 (위음휴손 보위)"),
    ("GD07_ZhouZhongying_01_Xiaoai_Jiedu", "GD07_ZhouZhongying_07_Sanqi_Kangliu", "+백출·북사삼·삼칠 (부정화담소류)"),
    ("GD03_LvRenhe_02_Zhixiao_Baoshen", "GD03_LvRenhe_01_Zhixiao_Tongmai", "+수질·지룡·익모초·현삼 (신락미형징가 파어)"),
    ("GD03_LvRenhe_01_Zhixiao_Tongmai", "GD03_LvRenhe_07_Zhixiao_Xiezhuo", "+대황·토복령·반하 (신부전 설탁배독)"),
    ("GD06_ZhangDaning_01_Bushen_Huoxue", "GD06_ZhangDaning_02_Shenshuai_Paidu", "+대황·토복령·동충하초 (만성신부전 배독)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_02_Ziyin_Shengjin", "+백합·석곡·생지황·상엽 (방사선 폐음복구)"),
    ("GD05_LiuJiaxiang_01_Yifei_Jinfukang", "GD05_LiuJiaxiang_03_Wenyang_Kangai", "+토사자·파극천·당삼·영지 (비신양허 항암)"),
    ("GD08_DengTietao_04_Wuzhi_Jianpi", "GD08_DengTietao_01_Qiangji_Jianli", "오지모도30·황기30 +승마·시호 (중증근무력증)"),
    ("GD08_DengTietao_04_Wuzhi_Jianpi", "GD08_DengTietao_03_Jianpi_Yangxin", "+인삼·계지·단삼·맥동·오미자 (심비양허 심부전)"),
    ("GD09_ZhuLiangchun_01_Yishen_Juanbi", "GD09_ZhuLiangchun_02_Tongfeng_Xiezhuo", "토복령30·의이인20·차전자·황백 (통풍설탁)"),
    ("GD10_ZhangXuewen_01_Naoqiaotong", "GD10_ZhangXuewen_02_Qingnao_Tongluo", "+천마·조구등·하고초·차전자 (간열풍양 로뇌수어)"),
    ("GD10_ZhangXuewen_01_Naoqiaotong", "GD10_ZhangXuewen_03_Xiaozhongfeng", "+황기20·삼칠·천마·반하 (TIA 익기활혈)"),

]


# ==============================================================================
# 3. Family Sector Layout Definitions (2400 x 1720 Canvas)
# ==============================================================================
SHANGHAN_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "계지탕 계보": (430.0, 380.0, "#C84B31", "SH001_Gyeji_Tang"),
    "건중·황기 계보": (950.0, 290.0, "#B85D19", "SH008_Sogeonjung_Tang"),
    "갈근탕 계보": (240.0, 770.0, "#3C5488", "SH026_Galgeun_Tang"),
    "마황·청룡·월비 계보": (580.0, 860.0, "#2B6CB0", "SH020_Mahwang_Tang"),
    "시호탕 계보": (1470.0, 350.0, "#1F7A6E", "SH029_Sosiho_Tang_SH"),
    "사심·황련·황금 계보": (1980.0, 360.0, "#2A7B88", "SH057_Banha_Sasim_Tang_SH"),
    "승기·함흉·대황 계보": (1980.0, 840.0, "#9B2C2C", "SH043_Soseunggi_Tang"),
    "오령·저령·영계 이수 계보": (1440.0, 860.0, "#2F6F9F", "SH068_Oryeong_San_SH"),
    "이중탕 계보": (1020.0, 820.0, "#8C6D46", "SH084_Ijung_Hwan"),
    "사역·부자·진무 계보": (560.0, 1360.0, "#7B341E", "SH072_Sayeok_Tang"),
    "백호·석고·맥문동 계보": (1110.0, 1360.0, "#4A5568", "SH065_Baekho_Tang"),
    "치자시탕 계보": (1480.0, 1360.0, "#B7791F", "SH035_Chija_Si_Tang"),
    "반하·귤피·후박 기역 계보": (1840.0, 1360.0, "#5B7FA6", "SJ_P4_Sobanha_Tang"),
    "활혈·어혈·부인·잡병 계보": (2190.0, 1360.0, "#6B46C1", "SJ_P1_Gyeji_Bokryeong_Hwan"),
}

SASANG_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "동의수세보원·태양인": (340.0, 340.0, "#B85D19", "SS_TY01_Ogapi_Jangcheok_Tang"),
    "동의수세보원·소양인": (1080.0, 420.0, "#2B6CB0", "SS_SY04_Hyeongbang_Jihwang_Tang"),
    "동의수세보원·태음인": (620.0, 1180.0, "#1F7A6E", "SS_TE01_Taeeum_Jowi_Tang"),
    "동의수세보원·소음인": (1760.0, 1080.0, "#C84B31", "SS_SE03_Seungyang_Ikgi_Tang"),
    "고전 원류 모방(상한·후세방)": (1780.0, 340.0, "#4A5568", "SH001_Gyeji_Tang"),
}

WENBING_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "온병전수·상초위분·신량추조": (420.0, 420.0, "#1F7A6E", "WB_TB002"),
    "온병전수·기분양명·통부사열": (1180.0, 400.0, "#C84B31", "WB_TB004"),
    "온병전수·습온서습·삼초분소": (1920.0, 520.0, "#2A7B88", "WB_TB032"),
    "온병전수·영혈분·개규청심": (420.0, 1220.0, "#9B2C2C", "WB_TB026"),
    "온병전수·하초자음·복맥식풍": (1180.0, 1240.0, "#6B46C1", "WB_TB138"),
    "온병전수·온역막원·승강해독": (1960.0, 1280.0, "#B85D19", "WB_YL01"),
}

GUOYI_FAMILY_SECTORS: Dict[str, Tuple[float, float, str, str]] = {
    "현대전문임상·왕기(체질의학)·하계성(생식조주)": (460.0, 440.0, "#1F7A6E", "GD01_WangQi_08_Tebing_Guominkang"),
    "현대전문임상·이전규(탁독병기)·주중영(어열암독)": (1320.0, 420.0, "#C84B31", "GD02_LiDiangui_01_Huazhuo_Jiedu"),
    "현대전문임상·여인화(미형징가)·장대녕(신장혈어)": (2020.0, 520.0, "#2B6CB0", "GD06_ZhangDaning_01_Bushen_Huoxue"),
    "현대전문임상·유가상(종양면역)·등철도(오장신경근)": (680.0, 1220.0, "#8C6D46", "GD05_LiuJiaxiang_01_Yifei_Jinfukang"),
    "현대전문임상·주양춘(통락설탁)·장학문(뇌혈관수어)": (1660.0, 1220.0, "#6B46C1", "GD09_ZhuLiangchun_01_Yishen_Juanbi"),
}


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
        family = (
            cat.replace("상한금궤·", "")
            if cat.startswith("상한금궤·")
            else (cat if cat.startswith(("동의수세보원", "온병", "현대전문임상")) else "고전 원류 모방(상한·후세방)")
        )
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


def build_formula_atlas_graph(
    db_path: Path,
    tradition: str = "shanghan",
    completed_slugs: Optional[Set[str]] = None,
) -> Dict[str, Any]:
    """
    Builds a complete, 100%-connected, collision-avoiding 2D Formula Lineage Atlas JSON payload
    for `tradition` in `{"shanghan", "sasang"}`.
    """
    formulas, _ = _load_all_formulas_from_duckdb(db_path)
    completed = completed_slugs or set()

    if tradition == "sasang":
        Sasang_Anchors = {"SH001_Gyeji_Tang", "SH084_Ijung_Hwan", "SH072_Sayeok_Tang", "SH065_Baekho_Tang", "Yukmi_Jihwang_Tang", "Bojung_Ikgi_Tang"}
        active_slugs = {
            s for s, f in formulas.items()
            if f["tradition"] == "sasang" or s in Sasang_Anchors
        }
        sectors = SASANG_FAMILY_SECTORS
    elif tradition == "wenbing":
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "wenbing"}
        sectors = WENBING_FAMILY_SECTORS
    elif tradition in ("modern_clinical", "guoyi"):
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "modern_clinical"}
        sectors = GUOYI_FAMILY_SECTORS
    else:
        active_slugs = {s for s, f in formulas.items() if f["tradition"] == "shanghan"}
        sectors = SHANGHAN_FAMILY_SECTORS

    edges: List[Dict[str, Any]] = []
    connected_in: Set[str] = set()
    edge_pairs: Set[Tuple[str, str]] = set()

    for src, dst, custom_label in CURATED_LINEAGE_EDGES:
        if src in active_slugs and dst in active_slugs and (src, dst) not in edge_pairs:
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
            connected_in.add(dst)

    # Identify roots of each family sector
    sector_roots = {root_slug for _, _, _, root_slug in sectors.values() if root_slug in active_slugs}

    # Auto-connect any remaining prescription in active_slugs to its closest compositional parent in the same family (or tradition)
    for slug in sorted(active_slugs):
        if slug in connected_in or slug in sector_roots:
            continue
        # Check if slug already has outgoing curated edges (it may be a sub-root like 방기황기탕, 백두옹탕, 인진호탕)
        f_cur = formulas[slug]
        set_cur = set(f_cur["herb_map"].keys())
        if not set_cur:
            continue

        best_parent = None
        best_score = -1.0
        # Prefer candidates in same family with fewer or similar herbs
        for cand in active_slugs:
            if cand == slug or (slug, cand) in edge_pairs:
                continue
            f_cand = formulas[cand]
            set_cand = set(f_cand["herb_map"].keys())
            if not set_cand:
                continue
            inter = len(set_cur & set_cand)
            if inter == 0:
                continue
            union = len(set_cur | set_cand)
            jacc = inter / union
            same_fam_bonus = 0.28 if f_cand["family"] == f_cur["family"] else 0.0
            root_bonus = 0.12 if cand in sector_roots or cand in connected_in else 0.0
            size_pref = 0.08 if len(set_cand) <= len(set_cur) else 0.0
            score = jacc + same_fam_bonus + root_bonus + size_pref
            if score > best_score:
                best_score = score
                best_parent = cand

        if best_parent and best_score >= 0.32:
            auto_badge, etype = _summarize_edge_badge(formulas[best_parent], f_cur)
            edges.append({
                "source": best_parent,
                "target": slug,
                "label": auto_badge,
                "auto_diff": auto_badge,
                "edge_type": etype,
                "curated": False,
            })
            edge_pairs.add((best_parent, slug))
            connected_in.add(slug)

    # Deterministic non-overlapping 2D layout grouped by family sector
    adj: Dict[str, List[str]] = defaultdict(list)
    indeg: Dict[str, int] = {s: 0 for s in active_slugs}
    for e in edges:
        if formulas[e["source"]]["family"] == formulas[e["target"]]["family"]:
            adj[e["source"]].append(e["target"])
            indeg[e["target"]] = indeg.get(e["target"], 0) + 1

    by_family: Dict[str, List[str]] = defaultdict(list)
    for s in sorted(active_slugs):
        fam = formulas[s]["family"]
        if fam not in sectors:
            fam = next(iter(sectors.keys()))
        by_family[fam].append(s)

    nodes_out: List[Dict[str, Any]] = []
    sector_halos: List[Dict[str, Any]] = []

    for fam, (cx, cy, color, root_slug) in sectors.items():
        members = by_family.get(fam, [])
        if not members:
            continue
        # BFS depth from family root
        depths: Dict[str, int] = {}
        q: deque[str] = deque()
        if root_slug in members:
            depths[root_slug] = 0
            q.append(root_slug)
        for m in sorted(members, key=lambda x: (indeg.get(x, 0), len(formulas[x]["herbs"]))):
            if m not in depths:
                depths[m] = 1 if root_slug in members else 0
                q.append(m)
                while q:
                    u = q.popleft()
                    for v in adj.get(u, []):
                        if v in members and v not in depths:
                            depths[v] = min(3, depths[u] + 1)
                            q.append(v)
        while q:
            u = q.popleft()
            for v in adj.get(u, []):
                if v in members and v not in depths:
                    depths[v] = min(3, depths[u] + 1)
                    q.append(v)

        rings: Dict[int, List[str]] = defaultdict(list)
        for m in members:
            rings[depths.get(m, 1)].append(m)

        base_r = 78.0 if tradition == "shanghan" else 96.0
        max_r_used = 95.0
        for ring_idx in sorted(rings.keys()):
            ring_nodes = sorted(rings[ring_idx], key=lambda s: formulas[s]["short_name"])
            if ring_idx == 0 and len(ring_nodes) == 1:
                s0 = ring_nodes[0]
                f0 = formulas[s0]
                nodes_out.append(_format_atlas_node(f0, cx, cy, color, True, s0 in completed))
                continue

            # Split dense rings (>14 nodes) into two concentric sub-rings so labels never collide
            chunk_size = 13 if ring_idx == 1 else 18
            sub_chunks = [ring_nodes[i : i + chunk_size] for i in range(0, len(ring_nodes), chunk_size)]
            for sub_i, chunk in enumerate(sub_chunks):
                r = base_r * max(1, ring_idx) + sub_i * 54.0
                max_r_used = max(max_r_used, r + 42.0)
                n_c = len(chunk)
                angle_offset = (ring_idx * 0.37) + (sub_i * 0.24)
                for k, s_node in enumerate(chunk):
                    theta = angle_offset + (2.0 * math.pi * k / max(1, n_c))
                    nx = round(cx + r * math.cos(theta) * 1.14, 1)
                    ny = round(cy + r * math.sin(theta) * 0.92, 1)
                    fn = formulas[s_node]
                    nodes_out.append(_format_atlas_node(fn, nx, ny, color, s_node == root_slug, s_node in completed))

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

    if tradition == "sasang":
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
    elif tradition == "wenbing":
        featured_pairs = [
            {"base": "WB_TB002", "target": "WB_TB003", "title": "은교산 vs 상국음 (풍온투표 vs 청폐지해)"},
            {"base": "WB_TB056", "target": "WB_TB065", "title": "증액탕 vs 증액승기탕 (+대황·망초 증수행주)"},
            {"base": "WB_TB065", "target": "WB_TB061", "title": "증액승기탕 vs 신가황룡탕 (+인삼·당귀 정허사실)"},
            {"base": "WB_TB026", "target": "WB_TB148", "title": "청영탕 vs 서각지황탕 (투열전기 vs 량혈산어)"},
            {"base": "WB_TB032", "target": "WB_JW003", "title": "삼인탕 vs 곽박하령탕 (습온삼초 vs 표습해표)"},
            {"base": "WB_TB138", "target": "WB_TB147", "title": "가감복맥탕 vs 대정풍주 (+삼갑·계자황 허풍식풍)"},
            {"base": "WB_YL01", "target": "WB_YLS01", "title": "달원음 vs 승강산 (막원개달 vs 승청강탁)"},
            {"base": "WB_TB011", "target": "WB_JW005", "title": "화반탕 vs 청온패독음 (기혈양번 12경 설화)"},
        ]
    elif tradition == "guoyi":
        featured_pairs = [
            {"base": "GD01_WangQi_08_Tebing_Guominkang", "target": "GD01_WangQi_09_Tuomin_Tang", "title": "[왕기] 특품질 과민강방 vs 탈민탕"},
            {"base": "GD02_LiDiangui_01_Huazhuo_Jiedu", "target": "GD02_LiDiangui_02_Nizhuan_Changhua", "title": "[이전규] 화탁해독기본방 vs 역전장화방(IM역전)"},
            {"base": "GD03_LvRenhe_02_Zhixiao_Baoshen", "target": "GD03_LvRenhe_01_Zhixiao_Tongmai", "title": "[여인화] 지소보신녕 vs 지소통맥녕(미형징가)"},
            {"base": "GD04_XiaGuicheng_03_Jinghou_Culuan", "target": "GD04_XiaGuicheng_04_Jingjian_Pailuan", "title": "[하계성] 경후말기 촉난포탕 vs 경간기 촉배란탕"},
            {"base": "GD05_LiuJiaxiang_01_Yifei_Jinfukang", "target": "GD05_LiuJiaxiang_03_Wenyang_Kangai", "title": "[유가상] 익폐소적탕(금복강) vs 온양보신항암방"},
            {"base": "GD06_ZhangDaning_01_Bushen_Huoxue", "target": "GD06_ZhangDaning_02_Shenshuai_Paidu", "title": "[장대녕] 보신활혈기본방 vs 신쇠배독탕(CKD)"},
            {"base": "GD08_DengTietao_04_Wuzhi_Jianpi", "target": "GD08_DengTietao_01_Qiangji_Jianli", "title": "[등철도] 오지모도건비방 vs 강기건력음(MG)"},
            {"base": "GD10_ZhangXuewen_01_Naoqiaotong", "target": "GD10_ZhangXuewen_02_Qingnao_Tongluo", "title": "[장학문] 뇌규통활혈이수탕 vs 청뇌통락평간방"},
        ]
    else:
        featured_pairs = [
            {"base": "SH001_Gyeji_Tang", "target": "SH004_Gyeji_Geo_Jakyak_Tang", "title": "계지탕 vs 계지거작약탕 (-작약)"},
            {"base": "SJ_P1_Gyeji_Ga_Hwanggi_Tang", "target": "SJ_P7_Hwanggi_Gyeji_Omul_Tang", "title": "계지가황기탕 vs 황기계지오물탕 (-감초·생강배량)"},
            {"base": "SH001_Gyeji_Tang", "target": "SH007_Gyeji_Gamcho_Tang", "title": "계지탕 vs 계지감초탕 (2미 압축)"},
            {"base": "SH001_Gyeji_Tang", "target": "SH003_Gyeji_Ga_Gye_Tang", "title": "계지탕 vs 계지가계탕 (계지 6→10g)"},
            {"base": "SH018_Gyeji_Ga_Jakyak_Tang", "target": "SH008_Sogeonjung_Tang", "title": "계지가작약탕 vs 소건중탕 (+교이36)"},
            {"base": "SH043_Soseunggi_Tang", "target": "SJ_P7_Hubak_Sammul_Tang", "title": "소승기탕 vs 후박삼물탕 (동일3미 용량역전)"},
            {"base": "SH072_Sayeok_Tang", "target": "SH074_Tongmaek_Sayeok_Tang", "title": "사역탕 vs 통맥사역탕 (건강 3→6g)"},
            {"base": "SH068_Oryeong_San_SH", "target": "SH069_Jeoryeong_Tang", "title": "오령산 vs 저령탕 (온양기화 vs 자음청열)"},
        ]

    return {
        "tradition": tradition,
        "canvas": {"width": 2440, "height": 1720},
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
    tradition = "sasang" if f_focus["tradition"] == "sasang" or focus_slug in ("Yukmi_Jihwang_Tang", "Bojung_Ikgi_Tang") else "shanghan"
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
