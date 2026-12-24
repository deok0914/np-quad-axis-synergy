# NP Quad-Axis v5.3 — Dual-Border Natural Product, 16-Section Clinical Patient Intake Questionnaire, 4-Lineage Overlapping Formula Atlas & Translational Systems Pharmacology Workstation

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-1F7A6E.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3C5488.svg)](pyproject.toml)
[![Formulas: 890](https://img.shields.io/badge/Pharmacopoeia-890_Formulas_%7C_234_Materia_Medica_%7C_151_Compounds-C84B31.svg)](wenbing_master_formulas_catalog.py)
[![Clinical Intake](https://img.shields.io/badge/Clinical_Intake_16--Sec-Live_Bayesian_890_Oral_%26_Animal_Parenteral-1D4ED8.svg)](clinical_intake_questionnaire.py)
[![3D Structural Studio](https://img.shields.io/badge/Quad--Axis_3D_Pocket-Hybrid_Docking_%7C_Stage_11_Derivative-0F766E.svg)](bionemo_structural_engine.py)

**`NP Quad-Axis v5.3`**는 복합 천연물·동아시아 의학 통합 약전(`상한금궤 273방` + `동의수세보원 사상 69방` + `온병 4대경전 전수 317방` + `현대 전문임상 10인 전집 214방` + `대표 연구처방 17방` + `길익동동 약징 64항목` = **총 890처방 · 234종 식물/동물성/정제동물독/세포재생 치료소재 · 151개 RDKit 검증 분자 · 14대 국제 DB**)과 비경구 약침·생물의약 분획을 **① 전신 혈중 흡수 축(Systemic Blood Wing)** 및 **② 비흡수 배당체·다당류의 장내 미생물 생태 대사 축(Gut Microbiome Wing: $L_1 \to L_2 \to L_3 \to L_4$)**의 이중 국경(Dual-Border)으로 분기하고, **인터랙톰 위상 분리도(`STRING v12.0` $s_{AB}$)**, **단일세포 `Pseudobulk` $2\times 2$ Bliss 시너지(`EoB`)**, **완전 비순환 `10x Visium` 공간 역합성($\theta_{\text{syn}}$)**, **$k$-본초 영가설 보정 6대 장기 귀경($Z_{\text{spec}}$) 및 `Quad-Axis 질환 전사체 역전 엔진(Q-TRS)`**, **16섹션 실전 임상 환자 문진표(`✓` 해당 / `?` 애매함 0.42 가중 + 심리·수면·정서·성격 통합) 기반 `QTMIG` (`136 CPV → 53 LPF [20 ACF + 33 PPF]`) 실시간 확률 추론**, **인간 환자/건강인 유래 오르가노이드·점막 생검 전사체 생데이터(`GEO / SRA / GSA`, `HOTCS`) 정기 수집·근거 매칭**, 그리고 **`Quad-Axis 3D 결합 포켓 스튜디오 & Stage 11 반합성 유도화 엔진`**까지 통합 검증하는 오픈소스 연구·설계 워크스테이션입니다.

> **일반 8 GB RAM · 내장 그래픽 노트북(Windows PC)부터 현행 Apple Silicon Mac(MacBook Pro M5/M6 · Mac Studio Ultra 포함 macOS)까지 100% 네이티브 구동 가능**하며, 클라우드 구조 예측/생성 API 키(`NVIDIA_API_KEY`) 입력 시 원격 공접힘·잠재공간 생성으로, `Mac + DGX Spark (GB10)` 클러스터 및 `H100 × 8` 서버에서는 로컬 컨테이너로 코드 변경 없이 확장됩니다.

---

## 주요 기능 (v5.3 Highlights)

1. **실전 임상 환자 문진표 (`16섹션 · 215+ 선택문항 · 심리/수면/정서/성격 통합`) & 실시간 확률 처방·약침 추론 (`clinical_intake_questionnaire.py` + `#tab-zhengsu`)**
   * 방의(方意) 전문용어가 아니라 실제 진료실에서 환자가 직접 답하는 **추위·더위·한열패턴, 땀과 사우나 후 기력, 음수량·물 온도·갈증, 기호·주량·간질환력, 식욕·상하부 위장·체기, 대변 간격 및 대변 못 봤을 때의 심리 반응, 주·야간 소변·거품뇨·부종, 심흉·호흡·목조임, 수면 구조·꿈·이갈이·커피 민감도, 심리·정서·성격·기질·스트레스 신체화, 여성 생리주기·산후·경부점막, 두면·안구·인후·비염, 피부·알레르기·신경근, 14부위 관절통, 연간 감기 패턴, 진찰(복진·설맥·검사)** 16개 영역으로 상한·사상(`KS-15 / QSCC II` 소증)·온병·현대 10대 전문분과 설문을 통합했습니다.
   * 각 문항의 **해당(`✓`, 가중치 `1.0×`)**, **헷갈림·애매함(`?`, 가중치 `0.42×`)**, 수치 입력(음수 L, 야간뇨 횟수, 대변 간격, 수면 시간, 생리 주기, 연간 감기 횟수) 및 복용 양약(항응고제·수면안정제·갑상선약 병용 주의 자동 점검)에 따라 사상/9종 체질 사전확률과 `136 CPV → 53 LPF`가 즉시 변환되어 **890 경구 처방 사후확률 순위, 반사실적 가감·용량 조정, 5미 맞춤 신방, 비경구 약침 구성**이 실시간 자동 연산됩니다.
2. **원전 실측 용량 기반 890처방 · 234소재 · 151분자 통합 DuckDB 약전 & 4대 임상 계열 다중군집 중첩 관계지도 (`Stage 0` + `#tab-atlas`)**
   * 상한·금궤 상용 용량 273방(`1兩 = 2g`), 동의수세보원 사상처방 69방, **온병 4대 경전 전수 317방**, **현대 전문임상 10인 출간 전집 214방**(왕기 · 이전규 · 여인화 · 하계성 · 유가상 · 장대녕 · 주중영 · 등철도 · 주양춘 · 장학문), 《약징》 본편·속편 원문 수록.
   * **4대 계열 다중군집 중첩 관계지도 (`shanghan 14계보 · sasang 5계보 · wenbing 12계보 · modern_clinical 10계보`, `2440 × 1720`)**: 친화도가 높은 계보 군집들을 인접·중첩 배치하고 복수 계보에 걸친 합방·교차 처방(`시호계지탕`, `계마각반탕`, `시령탕`, `후박칠물탕`, `우황승기탕`, `화반탕` 등)을 군집 중첩 경계에 배치해 모든 부모 계보와 연결하며(사상 4체질 간 교차선은 0개 유지), 두 처방 간 약재 가감 및 그램(`g`) 배량 변화에 따른 `Hill` 몰 용량-수용체 점유율($\phi_{\text{dose}}$) 이동을 실시간 비교합니다.
3. **비경구 전용 동물성 약침 제제 (`동물 조직·세포 재생 분획 & 정제 동물독[베놈] 펩타이드`) 분류 체계화 및 14대 국제 DB 경로 분리 (`animal_venom_cell_db.py`)**
   * 비경구 전용 동물성 제제를 **① 동물 조직·세포/ECM 재생 분획**(`녹용 <10 kDa 매트리킨/성장인자 펩타이드`, `자하거 <5 kDa 태반 가수분해 분획`, `PDRN 연어 생식세포 DNA 분획`, `아텔로콜라겐 텔로펩타이드 제거 스캐폴드`)과 **② 정제 동물독(베놈) 펩타이드 분획**(`PLA2 제거 스위트비베놈`, `아파민`, `출혈독 SVMP 제거 정제사독[살모신·코브로톡신]`, `오공 Nav1.7 진통 펩타이드`, `히루딘 유사체`)의 9종으로 엄격히 구분하고 `UniProtKB Tox-Prot & VenomZone`, `VenomKB v2.0`, `DBAASP v3`, `THPdb2`, `MatrisomeDB 2.0 & ExoCarta`와 연동했습니다.
   * 경구 소화효소에 분해($F_{\text{oral}} < 2\%$)되는 비경구 전용 동물성 분획은 경구 탕제 추론에서 원천 배제하고(봉독·사독·아텔로콜라겐은 정맥 `IV` 투여까지 자동 차단), 미정제 동물 원약재(전갈·오공·수질·아교·별갑 등)는 주사 경로 진입을 차단하며, `웅담·우황·사향` 저분자 정제 지표물질(`TUDCA`, `L-Muscone` 등)은 `dual_route` 열역학 필터를 따릅니다.
4. **인간 오르가노이드 & 점막 생검 전사체 생데이터(`GEO / SRA / GSA`) 정기 수집 레이더 (`human_organoid_transcriptome_registry.py`)**
   * 실제 인간 환자/건강인 유래 3D 오르가노이드 및 환자 점막 생검 전사체 생데이터(`GSE300090`, `GSE312490`, `GSE223822`, `GSE189228`, `GSE311189`, `GSE289594`, `GSE280050`, `HRA002993`, `CRA049819` 등 28+ 검증 코퍼스 + NCBI GEO/EuropePMC 정기 자동 스캔)와 도출 처방·본초의 유전자 역전 방향 정합도(`HOTCS`)를 실시간 교차 제시합니다.
5. **4대 축 · 10단계 정량 검증 (`Stage 1–10`, `Quad-Axis 질환 전사체 역전 Q-TRS`), `Quad-Axis 3D 결합 포켓 & Stage 11 반합성 유도화 스튜디오` (`#tab-bionemo`), Nature Radar 2026 517편 보정 감사 (`#tab-nature-radar`)**
   * `RDKit SMIRKS` 장내 대사, `MASI + gutMGene` 부호 전파(`SCI`), `KEGG PCSI`, `STRING v12.0` 분리도($s_{AB}$), 완전 비순환 `Visium NNLS` 공간 부트스트랩($\theta_{\text{syn}}$), `Standard vs --strict` 감사 및 한의학/생명과학 분리형 2-트랙 튜토리얼 자동 생성.

---

## 빠른 시작 (Quick Start — 원클릭 다운로드 & 실행)

### Windows / macOS / CLI 실행
```bash
git clone https://github.com/deok0914/np-quad-axis-synergy.git
cd np-quad-axis-synergy
uv sync --python 3.12
uv run pytest -q
uv run python webapp_main.py --host 127.0.0.1 --port 8000 --reload
```
* Windows에서는 `1_Install_Windows.bat` → `2_Start_WebApp_Windows.bat`, macOS에서는 `./1_Install_Mac.command` → `./2_Start_WebApp_Mac.command`로 터미널 명령 없이 즉시 구동할 수 있습니다.
* 브라우저에서 **http://127.0.0.1:8000**을 열어 바로 사용하세요.

---

## 라이선스 및 과학적 유의사항
* 코드 라이선스: **Apache-2.0** ([LICENSE](LICENSE)). 내장된 구조 예측·분자 생성 에이전트 스킬 문서는 `Apache-2.0 AND CC-BY-4.0`을 따릅니다.
* 본 플랫폼은 다성분 천연물·한의학 처방 및 정제 생물의약 분획의 분자 기전 가설을 정량 압축하고 Wet-Lab 실험 및 임상 의사결정을 보조하기 위한 연구·교육용 시스템 약리학 도구이며, 단독으로 임상 효능이나 의학적 진단을 확정하지 않습니다.
