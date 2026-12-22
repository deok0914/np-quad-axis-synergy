# NP Quad-Axis v5.0 — Dual-Border Natural Product, QTMIG 53-LPF Probabilistic Diagnostic Engine, Route-Separated Venom/Animal-Cell Biologics & Systems Multi-Omics Workstation

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-1F7A6E.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3C5488.svg)](pyproject.toml)
[![Formulas: 890](https://img.shields.io/badge/Pharmacopoeia-890_Formulas_%7C_232_Materia_Medica_%7C_151_Compounds-C84B31.svg)](wenbing_master_formulas_catalog.py)
[![QTMIG Inference](https://img.shields.io/badge/QTMIG_53--LPF-4--Lineage_Oral_%26_Route--Separated_Parenteral-1D4ED8.svg)](zhengsu_quad_axis_engine.py)
[![BioNeMo Hybrid](https://img.shields.io/badge/NVIDIA_BioNeMo-Boltz--2_%7C_MolMIM_%7C_RDKit_3D_CPU-0F766E.svg)](bionemo_structural_engine.py)

**`NP Quad-Axis v5.0`**는 복합 천연물·동아시아 의학 통합 약전(`상한금궤 273방` + `동의수세보원 사상 69방` + `온병 4대경전 전수 317방` + `현대 전문임상 10인 전집 214방` + `대표 연구처방 17방` + `길익동동 약징 64항목` = **총 890처방 · 232종 식물/동물/정제베놈/세포재생 치료소재 · 151개 RDKit 검증 분자 · 14대 국제 DB**)과 비경구 약침·생물의약 분획을 **① 전신 혈중 흡수 축(Systemic Blood Wing)** 및 **② 비흡수 배당체·다당류의 장내 미생물 생태 대사 축(Gut Microbiome Wing: $L_1 \to L_2 \to L_3 \to L_4$)**의 이중 국경(Dual-Border)으로 분기하고, **인터랙톰 위상 분리도(`STRING v12.0` $s_{AB}$)**, **단일세포 `Pseudobulk` $2\times 2$ Bliss 시너지(`EoB`)**, **완전 비순환 `10x Visium` 공간 역합성($\theta_{\text{syn}}$)**, **$k$-본초 영가설 보정 6대 장기 귀경($Z_{\text{spec}}$) 및 `KORE-Map` 질환 역전(`TRS`)**, **`QTMIG` (`CPV → 53 LPF [20 ACF + 33 PPF] → CPE & v_patient`) 정밀 병태 추론**, 그리고 **`NVIDIA BioNeMo` 하이브리드 3D 결합 포켓 & 반합성 유도화(`Stage 11`)**까지 통합 검증하는 오픈소스 연구·설계 워크스테이션입니다.

> **일반 8 GB RAM · 내장 그래픽 노트북(Windows PC)부터 현행 Apple Silicon Mac(MacBook Pro M5/M6 · Mac Studio Ultra 포함 macOS)까지 100% 네이티브 구동 가능**하며, `NVIDIA_API_KEY` 입력 시 클라우드 `Boltz-2` / `MolMIM` NIM으로, `Mac + DGX Spark (GB10)` 클러스터 및 `H100 × 8` 서버에서는 로컬 Docker NIM으로 코드 변경 없이 확장됩니다.

---

## 주요 기능 (v5.0 Highlights)

1. **원전 실측 용량 기반 890처방 · 232소재 · 151분자 통합 DuckDB 약전 & 4대 임상 계열 계보 지도 (`Stage 0` + `#tab-atlas`)**
   * 상한·금궤 상용 용량 273방(`1兩 = 2g`), 동의수세보원 사상처방 69방, **온병 4대 경전 전수 317방**(`《온병조변》` 193방 · `《온역론》` 15방 · `《상한온역조변·치온십오방》` 15방 · `《온열경위·습열병편·역진일득》` 94방), **현대 전문임상 10인 출간 전집 214방**(왕기 24 · 이전규 22 · 여인화 22 · 하계성 22 · 유가상 20 · 장대녕 20 · 주중영 22 · 등철도 20 · 주양춘 22 · 장학문 20: 독자 병기 처방 및 상한·온병 융합 임상처방 전집), 《약징》 본편·속편 원문 수록.
   * 마우스 휠·모바일 핀치 줌/팬 4대 계열(`shanghan · sasang · wenbing · modern_clinical`) 계보 지도에서 두 처방 간 약재 가감 및 그램(`g`) 배량 변화에 따른 `Hill` 몰 용량-수용체 점유율($\phi_{\text{dose}}$) 이동 실시간 비교.
2. **4대 계열 통합 정밀 표현형 문진보드 (`79 CPV`) & `QTMIG` 53-LPF 베이지안 확률 추론 스튜디오 (`#tab-zhengsu` + `zhengsu_quad_axis_engine.py`)**
   * 수리·생명과학 표준 명칭 체계: `Observable Clinical Phenotype Vector (CPV, 79항목 · 양성 중증도 + 음성 배제 −0.8)` → `Tri-Layer Bipartite Bayesian Network (TBBN)` / `Signed Log-Likelihood & Specificity Cross-Calibration (SLL-SCC)` → `53 Latent Pathophysiological Factors (LPF = 20 Anatomical Compartment Factors [ACF] + 33 Pathophysiological Perturbation Factors [PPF])` (`Adaptive Sparsity Thresholding [AST, L0 ≤ 8]`) → `Composite Pathophysiological Endotype (CPE)` 및 숙주 유전자 교란 벡터($\mathbf{v}_{\text{patient}}$) 도출.
   * **[경구 트랙]** ① 890방 전체 Softmax 사후확률 순위 및 **4-Lineage Consensus Matrix**(4대 계열별 #1 최상위 정합 처방 교차비교), ② 1위 처방 내 반사실적 `+가미 / -거제 / Hill 용량비율 조정`, ③ 경구 유효 225소재 기반 `QTMIG 5-Herb De Novo Oral Synthesis` 및 `MODE 03` 원클릭 연동.
   * **[비경구 · 약침 경로분리 독립 추론 트랙]** ① 식물성 본초(`172종 × 8추출법`) 단방(`1미`) 및 소수 복합(`2~3미`, 동일용매 Hansen HSP 공추출 & 증류+수침 이원 무균배합) 추론(`Step 3A·3B`), ② 위장 단백분해효소 실활($F_{\text{oral}} < 2\%$)로 비경구로만 유효한 **정제 동물 베놈 펩타이드 & 동물세포/ECM 재생 분획** 추론(`Step 3C`).
3. **국제 검증 5대 동물성 · 베놈 펩타이드 · 동물세포/ECM 치료물질 DB 추가 및 경구·비경구 엄격 분리 (`animal_venom_cell_db.py`)**
   * `UniProtKB Tox-Prot & VenomZone`, `VenomKB v2.0`, `DBAASP v3`, `THPdb2`, `MatrisomeDB 2.0 & ExoCarta` 연동으로 외부 페더레이션 아키텍처를 **14대 DB**로 확장(`/api/federation/toxprot` 실시간 조회 지원).
   * **엄격한 생물약제학 경로 거버넌스**: 크로마토그래피·한외여과 정제 베놈(`PLA2` 제거 스위트비베놈, 아파민, `Nav1.7` 진통 펩타이드, 히루딘 유사체) 및 세포재생 분획(`PDRN`, `<5 kDa` 태반 가수분해액, `<10 kDa` 녹용 매트리킨)은 `parenteral_only`로 지정해 경구 탕제 추론에서 배제하고(봉독은 `DBAASP` 적혈구 막공 용혈 기준 정맥 `IV` 투여까지 자동 원천 차단), 미정제 동물성 원약재(수질·오공·전갈·아교·별갑 등)는 이종 거대단백 아나필락시스 방지를 위해 `oral_only`로 지정해 주사 경로 진입을 차단.
4. **4대 축 · 10단계 정량 검증 (`Stage 1–10`), NVIDIA BioNeMo 3D 포켓/Stage 11 유도화 (`#tab-bionemo`), Nature Radar 2026 517편 보정 감사 (`#tab-nature-radar`)**
   * `RDKit SMIRKS` 장내 대사, `MASI + gutMGene` 부호 전파(`SCI`), `KEGG PCSI`, `STRING v12.0` 분리도($s_{AB}$), 완전 비순환 `Visium NNLS` 공간 부트스트랩($\theta_{\text{syn}}$), `Standard vs --strict` 감사 및 한의학/생명과학 분리형 2-트랙 튜토리얼 자동 생성.
   * 임상 적용을 위한 한의원 표준 5단계 진단-치료 프로토콜 및 웹 홈페이지 프로토타입(`/seoldeokin-preview`, `clinic_homepage_preview.html`) 내장.

---

## 빠른 시작 (Quick Start — 원클릭 다운로드 & 실행)

### Windows / macOS / CLI 실행
```bash
git clone https://github.com/deok0914/np-quad-axis-synergy.git
cd np-quad-axis-synergy
uv sync --python 3.12
uv run pytest -q
uv run python webapp_main.py --host 127.0.0.1 --port 8000
```
* Windows에서는 `1_Install_Windows.bat` → `2_Start_WebApp_Windows.bat`, macOS에서는 `./1_Install_Mac.command` → `./2_Start_WebApp_Mac.command`로 터미널 명령 없이 즉시 구동할 수 있습니다.
* 브라우저에서 **http://127.0.0.1:8000** (연구 워크스테이션) 및 **http://127.0.0.1:8000/seoldeokin-preview** (임상 프로토콜·홈페이지 시안)을 열어 바로 확인하세요.

---

## 라이선스 및 과학적 유의사항
* 코드 라이선스: **Apache-2.0** ([LICENSE](LICENSE)). 내장된 NVIDIA BioNeMo 에이전트 스킬 문서는 `Apache-2.0 AND CC-BY-4.0`을 따릅니다.
* 본 플랫폼은 다성분 천연물·한의학 처방 및 정제 생물의약 분획의 분자 기전 가설을 정량 압축하고 Wet-Lab 실험 및 임상 의사결정을 보조하기 위한 연구·교육용 시스템 약리학 도구이며, 단독으로 임상 효능이나 의학적 진단을 확정하지 않습니다.
