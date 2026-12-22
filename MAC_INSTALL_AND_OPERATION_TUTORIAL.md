# macOS (현행 MacBook Pro M5/M6 · Mac Studio Ultra 포함 Apple Silicon & Intel) 설치 및 운용 튜토리얼 (`v4.8`)

이 문서는 **`NP Quad-Axis v4.8`** 워크스테이션을 macOS 환경(현행 **MacBook Pro M5 / M5 Pro·M5 Max / M6**, **Mac Studio M4 Max / M3 Ultra 및 차기 M5 Ultra · M6 계열**을 포함한 Apple Silicon `arm64` 전 세대 및 Intel Mac)에서 설치하고, 경구 고전·맞춤 처방부터 비경구 약침 다중용매 스튜디오, `BioNeMo 3D`, `Nature Radar 2026` 보정 감사까지 운용하는 방법을 안내합니다.

---

## 1. 패키지 확보 방법 (GitHub 또는 Google 드라이브 번들)

* **방법 A (GitHub 직접 다운로드 — 권장)**:
  저장소 페이지에서 **`Code` $\to$ `Download ZIP`**으로 내려받아 압축을 풀거나, 터미널에서 `git clone https://github.com/deok0914/np-quad-axis-synergy.git`을 실행합니다.
* **방법 B (Google 드라이브 `macOS_App_Bundle` 폴더)**:
  `np_dual_axis_synergy_mac_complete.zip` 압축을 해제하여 원하는 폴더(예: `~/Documents/NP_Quad_Axis`)에 배치합니다.

---

## 2. macOS 최초 설치 (3분 완료 — Conda/Docker 불필요)

### Step 1. macOS 보안(Gatekeeper) 최초 1회 허용
인터넷에서 내려받은 `.command` 런처는 최초 실행 시 Gatekeeper 확인 창이 뜰 수 있습니다. 아래 중 편한 방법을 1회 수행하십시오.

* **마우스로 실행**: `1_Install_Mac.command` 아이콘을 **우클릭(`Control` + 클릭)** $\to$ **열기(Open)** 클릭
* **터미널 한 줄 해제 (모든 런처 일괄 적용)**:
  ```bash
  cd /path/to/np-quad-axis-synergy
  xattr -cr . && chmod +x *.command
  ```

### Step 2. `1_Install_Mac.command` 실행 (자동 가상환경 구성 + 스모크 검증)
1. **`1_Install_Mac.command`**를 실행하면 다음 과정이 자동으로 진행됩니다:
   * 패키지 매니저 `uv` 미설치 시 자동 설치
   * Apple Silicon(`arm64`) 네이티브 **Python 3.12 가상환경(`.venv`)** 생성 (Rosetta 에뮬레이션 없이 네이티브 구동)
   * `RDKit`, `DuckDB`, `SciPy`, `NetworkX`, `AnnData`, `FastAPI`, `Streamlit` 등 과학 연산 패키지 일괄 설치
   * 기본 코호트 스모크 테스트 및 무결성 검증(`pytest`) 자동 확인

---

## 3. `NP Quad-Axis v4.8` 웹 워크스테이션 실행 및 주요 기능

설치 완료 후 언제든 **`2_Start_WebApp_Mac.command`**를 더블클릭하면 브라우저에서 **`http://127.0.0.1:8000`** 워크스테이션이 열립니다.

1. **처방 · 단일약재 · 맞춤 가감방 · 비경구 약침 설계실 (`Stage 0`)**
   * **`MODE 01` 원전 359처방**: 상한·금궤 실측 용량 273방(`1兩 = 2g`) + 동의수세보원 사상 68방 + 《약징》 64항목 및 반응형 처방 가감 계보 지도(`Hill` 몰 용량-점유율 비교)
   * **`MODE 02` 단일 본초(150종)** 및 **`MODE 03` 자율 배합·가감방(`g`) 빌더**: 개별 약재 포제(`생용` / `주자` / `초탄` / `사전발효` 양면성 비교) 및 원내 맞춤 프리셋 로컬 JSON 저장·공유
   * **`MODE 04` 외부 9대 천연물 DB 실시간 연동**: `LOTUS`, `KNApSAcK`, `PubChem`, `ChEMBL` 등 `InChIKey-14` 통합 조회
   * **`MODE 05` 비경구 주사제 · 약침 다중용매 스튜디오**: 단수·복수 원료 본초에 대한 10종 용매 추출 열역학(`FastSolv/BigSolDB 3D Hansen` 구, 수증기 증류, 수침법 `80% EtOH`, `10 kDa UF`, `5~99% EtOH` 연속 구배, 초임계 $\text{CO}_2$, `n-부탄올`, `NaDES`, `HP-β-CD`), 혈장 `CES1/2` 및 국소 신경면역·담즙 `MRP2` 양익 분기, 인간 비만세포 `MRGPRX2` 가성 알레르기 및 사포닌 적혈구 용혈 안전 등급(`Grade A–C`) 시뮬레이션
2. **종합 요약 · Standard vs `--strict` 이중 민감도 감사 (`Stage 1–9`)**
3. **White-Paper Cytoscape.js 스튜디오 & Cytoscape Desktop(`v3.10+`) 직결** (`/Applications/Cytoscape_v3*/` 실행 시 `CyREST 1234` 포트로 활성 화살표·억제 T-bar 스타일 자동 동기화)
4. **순수 벡터 5-계층 Alluvial 기전 흐름도 · `enrichplot` KEGG 도표 · 동심 초승달 `STRING v12.0` PPI · `ComplexHeatmap` · 4분할 완전 비순환 `10x Visium` 공간 디컨볼루션**
5. **`k`-본초 영가설 보정 6대 장기 귀경(`Z_spec`) & `KORE-Map` 질환 전사체 역전(`TRS`)**
6. **NVIDIA BioNeMo 3D 결합 포켓 뷰어(`#tab-bionemo`) & Stage 11 반합성 유도화 스튜디오** (로컬 `RDKit ETKDGv3 + MMFF94` 3D CPU 즉시 구동 + `NVIDIA_API_KEY` 입력 시 클라우드 `Boltz-2` / `MolMIM` 전환)
7. **`Nature Radar 2026` (517편 DOI 색인) 4-층위 비합산 보정 성적표 (`#tab-nature-radar`)** (`NaFM` 골격-곁사슬 분해, `SVD OOD`, `Runs N' Poses` 암기 구간 분리, `DrEval` 주변평균 기준선, `CytoSignal/Celcomen` 공간 분해, `Potency-PK` 탈동조화 감사)
8. **한의학(트랙 I) · 생명과학(트랙 II) 완전 분리형 케이스 추론 튜토리얼 & `PubMed` 무결성 검증 영문 초안**

*(열려 있는 터미널 창에서 `Control + C`를 누르면 서버가 안전하게 종료됩니다. 6-탭 비교 대시보드는 `3_Start_Streamlit_Dashboard_Mac.command`로 `http://127.0.0.1:8501`에서 실행할 수 있습니다.)*

---

## 4. Mac 단독 운용의 강점과 명확한 기술적 경계선 (`Mac + DGX Spark` 확장 구조)

`NP Quad-Axis v4.8`은 하드웨어 티어별로 가능한 연산과 물리적 한계선을 투명하게 구분합니다.

* **Apple Silicon Mac 단독 운용의 강점 (`Tier 1`)**:
  현행 **MacBook Pro (`M5 / M5 Pro·M5 Max / M6`, 최대 `128 GB` 통합 메모리, `~614 GB/s` 대역폭)** 및 **Mac Studio (`현행 M4 Max / M3 Ultra` 최대 `512 GB` 및 차기 `M5 Ultra · M6 계열`, 최대 `~819 GB/s`급 통합 메모리)**는 CPU와 GPU(`MPS` / `Apple MLX`)가 대용량 메모리를 복사 병목 없이 공유합니다. 따라서 `NP Quad-Axis` 전 파이프라인(`DuckDB`, `RDKit 3D`, 순열·부트스트랩 검정), `Cytoscape Desktop` 대규모 인터랙톰 렌더링, `LC-MS/MS` 미지 대사체 스펙트럼 추론(`DeepMet`, `MS2DeepScore 2.0`, `ICEBERG`), 중소형 단일세포 섭동 모델(`100M~3B`: `XPert`, `TxPert`, `CMonge`), 그리고 `MLX` 양자화 기반 로컬 문헌 감사 LLM(`14B~70B`) 구동에서 매우 쾌적한 워크스테이션 역할을 수행합니다.
* **Mac 단독 운용의 명확한 기술적 한계선**:
  현세대 최첨단 3D 생체분자 공접힘(`Boltz-2`, `OpenFold3`, `AlphaFold3`, `PhysDock`)과 초거대 유전체·단백질 파운데이션 모델(`Evo 2 40B`, `AlphaGenome`), 그리고 명시적 물 분자 포함 전원자 분자동역학(`MD / FEP`)은 **`NVIDIA CUDA`, `Triton`, `FlashAttention-3`, `cuEquivariance` 동변량 텐서 커널 및 `FP8/FP4 Tensor Core`**에 의존합니다. 따라서 Mac 단독으로는 공식 `BioNeMo` 로컬 Docker NIM 컨테이너를 네이티브로 구동할 수 없습니다.
* **권장 하이브리드 확장 (`Tier 2: Mac 컨트롤 플레인 + NVIDIA DGX Spark 클러스터`)**:
  Mac에서는 `NP Quad-Axis` 웹 콕핏·`DuckDB`·`Cytoscape`·시각화 제어를 담당하고, 로컬 `Boltz-2` / `OpenFold3` / `Evo 2` / `PhysDock` 컨테이너 연산은 클라우드 `NVIDIA NIM API` 또는 로컬 네트워크(`SSH / RoCEv2`)로 연결된 **`NVIDIA DGX Spark (GB10 Grace Blackwell, 노드당 128 GB · 4대 클러스터 시 512 GB 통합 메모리)`** 리눅스 노드로 위임하면 코드 변경 없이 확장할 수 있습니다.

---

## 5. PC ↔ Mac Google 드라이브 작업 브리지 & 선택적 BioTransformer JAR 연동

* **Google 드라이브 자동 브리지**: Google Drive for Desktop이 로그인된 상태에서 `4_Start_Drive_Bridge_Mac.command`를 실행하면 `np_dual_axis_synergy/inbox_jobs/*.json` 작업 명세를 자동 감지해 실행 후 `outbox_results/`로 리포트를 반환합니다.
* **외부 BioTransformer 3.0 JAR (선택)**: 기본 내장된 `RDKit SMIRKS` 장내 효소 엔진만으로도 모든 기능이 작동하며, `brew install openjdk@17` 후 `external/biotransformer/biotransformer-3.0.0.jar`를 배치하면 Stage 1이 자동으로 JAR 엔진을 함께 활용합니다.

---

## 6. 자주 묻는 질문 (FAQ)

* **Q1. 포트 `8000`이 이미 사용 중이라고 표시됩니다 (`Address already in use`).**
  * 이미 백그라운드에서 웹앱이 실행 중이므로 브라우저에서 바로 `http://127.0.0.1:8000`에 접속하거나, `.venv/bin/python webapp_main.py --port 8080`으로 포트를 지정해 실행할 수 있습니다.
* **Q2. 현행 Apple Silicon(`M5 / M5 Max / M6` 및 `Mac Studio Ultra`)에서도 모든 패키지가 네이티브로 동작하나요?**
  * 네, `1_Install_Mac.command`는 Rosetta 에뮬레이션 없이 `arm64` 네이티브 휠(`rdkit`, `duckdb`, `scipy`, `numpy`, `anndata`)을 구성하여 빠르게 동작합니다.
