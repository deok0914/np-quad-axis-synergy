# NP Quad-Axis v4.8 — Dual-Border Natural Product, Parenteral Pharmacopuncture & Korean Medicine Systems Multi-Omics Workstation

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-1F7A6E.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3C5488.svg)](pyproject.toml)
[![Formulas: 359](https://img.shields.io/badge/Classical_Formulas-359_(Shanghan_273_%2B_Sasang_68)-C84B31.svg)](shanghan_jingui_yakjing_catalog.py)
[![BioNeMo Hybrid](https://img.shields.io/badge/NVIDIA_BioNeMo-Boltz--2_%7C_MolMIM_%7C_RDKit_3D_CPU-0F766E.svg)](bionemo_structural_engine.py)

**`NP Quad-Axis`**는 복합 천연물·한의학 처방(`상한금궤 273방` + `동의수세보원 사상 68방` + `길익동동 약징 64항목` + `개인 맞춤형 가감방`)을 **① 전신 혈중 흡수 축(Systemic Blood Wing)**과 **② 비흡수 배당체·다당류의 장내 미생물 생태 대사 축(Gut Microbiome Wing: $L_1 \to L_2 \to L_3 \to L_4$)**의 이중 국경(Dual-Border)으로 분기하고, **인터랙톰 위상 분리도(`STRING v12.0` $s_{AB}$)**, **단일세포 `Pseudobulk` $2\times 2$ Bliss 시너지(`EoB`)**, **완전 비순환 `10x Visium` 공간 역합성($\theta_{\text{syn}}$)**, **$k$-본초 영가설 보정 6대 장기 귀경($Z_{\text{spec}}$) 및 `KORE-Map` 질환 역전(`TRS`)**, 그리고 **`NVIDIA BioNeMo` 하이브리드 3D 결합 포켓 & 반합성 유도화(`Stage 11`)**까지 통합 검증하는 오픈소스 연구·설계 워크스테이션입니다.

> **일반 8 GB RAM · 내장 그래픽 노트북(Windows PC)부터 현행 Apple Silicon Mac(MacBook Pro M5/M6 · Mac Studio Ultra 포함 macOS)까지 100% 네이티브 구동 가능**하며, `NVIDIA_API_KEY` 입력 시 클라우드 `Boltz-2` / `MolMIM` NIM으로, `Mac + DGX Spark (GB10)` 클러스터 및 `H100 × 8` 서버에서는 로컬 Docker NIM으로 코드 변경 없이 확장됩니다.

---

## 주요 기능 (v4.8 Highlights)

1. **원전 실측 용량 기반 359처방 · 150본초 통합 DuckDB 약전 & 반응형 처방 계보 지도 (`Stage 0`)**
   * 상한·금궤 상용 용량 273방(`1兩 = 2g`)과 동의수세보원 사상처방 전체, 《약징》 본편·속편 주치·방치 원문 수록.
   * 마우스 휠·모바일 핀치 줌/팬 처방 가감 계보 지도에서 두 처방 간 약재 가감 및 그램(`g`) 배량 변화에 따른 `Hill` 몰 용량-수용체 점유율($\phi_{\text{dose}}$) 이동 실시간 비교.
2. **한의사·연구자 개인 맞춤형 처방 빌더 & 프리셋 영구 저장 (`MODE 03` + `kmd_custom_presets.py`)**
   * 약재별 자유 그램(`g`) 배합 및 포제(`생용 raw` / `주자 wine_fried` / `초탄 charred` / **`사전발효 fermented` — 대장 프리바이오틱 기질 감소·`LogS`/`UGT` 재포합·균주 `CAZyme` 및 아미노산 대사부산물 하류정제 조건 비교**) 지원.
   * 원내 경험방·맞춤 가감방을 로컬 JSON 프리셋으로 영구 저장·불러오기·동료 공유 가능하며, `configs/custom_presets/custom_herb_compounds.csv` 드롭인으로 코딩 없이 신규 본초·성분 확장 가능. 자세한 방법은 **[한의사 맞춤 설계 매뉴얼 (`CUSTOMIZATION_GUIDE_FOR_KMD.md`)](CUSTOMIZATION_GUIDE_FOR_KMD.md)** 및 **[macOS 설치·운용 및 하드웨어 경계선 가이드 (`MAC_INSTALL_AND_OPERATION_TUTORIAL.md`)](MAC_INSTALL_AND_OPERATION_TUTORIAL.md)** 참조.
3. **4대 축 · 10단계 정량 검증 및 반증 가능성(Falsifiability) 내장 (`Stage 1–10`)**
   * 내장 `RDKit SMIRKS` 장내 효소 탈당화·환원 분기, `MASI v2.0 + gutMGene v2.0` 부호 일관성(`SCI`), `KEGG PCSI`, `Full vs Disjoint` `STRING` 위상 분리도, 4분할 완전 비순환 `Visium NNLS` 공간 블록 부트스트랩($\theta_{\text{syn}}$), `k`-본초 무작위 처방 영가설 특이도($Z_{\text{spec}}$ — 40% 다당류 공유에 의한 대장염 쏠림 편향 완전 교정), `Standard vs --strict` 이중 감사 및 한의학/생명과학 분리형 2-트랙 튜토리얼 자동 생성.
4. **NVIDIA BioNeMo 3D 결합 포켓 뷰어 & Stage 11 반합성 유도화 스튜디오 (`#tab-bionemo`)**
   * 공식 `NVIDIA-BioNeMo/bionemo-agent-toolkit` 핵심 NIM 스킬 8종 + 하이브리드 브리지 스킬(`.agents/skills/`) 내장.
   * 로컬 6-Thread `RDKit ETKDGv3 + MMFF94` 3D 활성 포켓 비공유 접촉(수소결합·$\pi$-스태킹 `Å`, `MRGPRX2` `PDB: 7S8N` 포함) 회전 뷰어 + `NVIDIA_API_KEY` 입력 시 실시간 `Boltz-2` 공접힘(`mmCIF` + $\widehat{\text{pIC}}_{50}$) 및 `MolMIM` 유도화 자동 전환.
5. **비경구 주사제 · 약침 10종 다중용매 추출 열역학 및 안전성 스튜디오 (`MODE 05` + `parenteral_extraction_engine.py`)**
   * 경구 탕제와 100% 독립된 단수·복수 본초 주사제·약침 설계: 수증기 증류($100^\circ\text{C}$), 수침법(`80% EtOH`), `10 kDa` 한외여과, 에탄올 `5–99%` 연속 구배, 초임계 $\text{CO}_2$, `n-부탄올`, 천연 공융용매(`NaDES`), 포접 공용매(`HP-β-CD`) 등 10종 추출계 3D Hansen 용해도 구(`FastSolv/BigSolDB 2.0` 보정) 및 4종 비경구 경로(경혈·근막 약침, IM/SC, 정맥 IV, 관절강) 전 단계(Stage 0–11) 연산.
   * 혈중 원형 배당체 직투여 + 혈장 `CES1/2` 가수분해(`Wing A`), 국소 신경면역 데포·담즙 장간순환(`Wing B`), 인간 비만세포 `MRGPRX2` 가성 알레르기 및 `e-Hemolytic-Saponin` 적혈구 용혈 예측 안전 등급(`Grade A–C`) 자동 판정.
6. **Nature Radar 2026 (517편) 4-층위 비합산 보정 감사 & 멀티티어 확장 엔진 (`#tab-nature-radar` + `nature_radar_2026_engine.py`)**
   * 2026년 Nature 포트폴리오 38종 선별 517편 DOI 색인 연동 및 코호트별 자동 매칭: `NaFM` 골격·곁사슬 이중 분해, 화학공간 SVD 복원오차(`OOD`), `Runs N' Poses` 공접힘 암기 구간 분리, `PML-DTI` 역불확실성 가중치, `DrEval` 주변평균 기준선 검증, `CytoSignal/Celcomen` 접촉·확산 공간 분해, `pAGE` 6대 홀마크 근접도, Stage 11 효력-PK 탈동조화 감사 및 `DrugPlayGround` 4-층위 비합산 성적표 제공.

---

## 빠른 시작 (Quick Start — 한의사·비전공자 원클릭 다운로드 & 실행)

### 0단계. 프로그램 다운로드 (Git 없이 ZIP으로 받기 또는 `git clone`)
* **방법 A (가장 쉬움 — ZIP 다운로드)**: 본 GitHub 페이지 우측 상단의 초록색 **`<> Code`** 버튼 클릭 → **`Download ZIP`** 클릭 후 원하는 폴더(예: `문서/NP_Quad_Axis`)에 압축을 해제합니다.
* **방법 B (터미널 `git clone`)**:
```bash
git clone https://github.com/deok0914/np-quad-axis-synergy.git
cd np-quad-axis-synergy
```

### Windows (더블클릭 원클릭 설치 · 실행)
압축 해제한 폴더 안에서 아래 두 파일을 순서대로 더블클릭합니다 (`Python 3.12` 및 과학 연산 패키지가 자동 설치됩니다).
```bat
1_Install_Windows.bat
2_Start_WebApp_Windows.bat
```

### macOS (Apple Silicon & Intel 원클릭 설치 · 실행)
```bash
chmod +x *.command
./1_Install_Mac.command
./2_Start_WebApp_Mac.command
```

### 터미널 / 개발자 CLI 실행
```bash
uv sync --python 3.12
uv run python np_duckdb_resolver.py --demo
uv run python generate_synergy_report.py --demo
uv run pytest -q
uv run python webapp_main.py --host 127.0.0.1 --port 8000
```
브라우저에서 **http://127.0.0.1:8000**을 열어 바로 사용하세요.

---

## 라이선스 및 과학적 유의사항
* 코드 라이선스: **Apache-2.0** ([LICENSE](LICENSE)). 내장된 NVIDIA BioNeMo 에이전트 스킬 문서는 `Apache-2.0 AND CC-BY-4.0`을 따릅니다.
* 본 플랫폼은 다성분 천연물·한의학 처방의 분자 기전 가설을 정량 압축하고 Wet-Lab 실험 및 임상 설계를 돕기 위한 연구·교육용 시스템 약리학 도구이며, 단독으로 임상 효능이나 의학적 진단을 확정하지 않습니다.
