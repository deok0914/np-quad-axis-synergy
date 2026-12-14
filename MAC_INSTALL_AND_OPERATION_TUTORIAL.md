# 맥북(macOS Apple Silicon M1~M4 & Intel) 설치 및 운용 완벽 튜토리얼

이 문서는 Google 드라이브에 저장된 **`np_dual_axis_synergy` macOS 전용 패키지**를 맥북에서 내려받아 **초기 설치부터 웹앱 실행, 새 처방·오믹스 분석, Google 드라이브 자동 연동 브리지까지** 손쉽게 운영하는 방법을 단계별로 안내합니다.

---

## 1. 패키지 구성 안내 (Google 드라이브 `macOS_App_Bundle` 폴더)

Google 드라이브의 `np_dual_axis_synergy/macOS_App_Bundle` 폴더에는 다음 파일들이 준비되어 있습니다.

1. **`np_dual_axis_synergy_mac_complete.zip`** — 맥북용 전체 실행 패키지 (파이썬 모듈 전체 + 데모 데이터 + 사전 검증된 리포트 + 더블클릭 `.command` 실행기 4종 포함, 실행 권한 `chmod +x` 및 Unix `LF` 줄바꿈 사전 적용 완료)
2. **`MAC_INSTALL_AND_OPERATION_TUTORIAL.md`** — 본 설치·운용 튜토리얼 문서
3. **`1_Install_Mac.command` ~ `4_Start_Drive_Bridge_Mac.command`** — 개별 확인용 맥 런처 스크립트 원본

---

## 2. 맥북 최초 설치 (3분 완료 — Conda/Docker 불필요)

### Step 1. 압축 파일 다운로드 및 압축 해제
1. 맥북 브라우저(Safari/Chrome) 또는 Finder의 Google Drive에서 **`np_dual_axis_synergy_mac_complete.zip`** 파일을 다운로드합니다.
2. 다운로드한 `.zip` 파일을 더블클릭하여 압축을 풀고, 생성된 **`np_dual_axis_synergy_mac`** 폴더를 원하는 위치(예: `문서(Documents)` 또는 `바탕화면(Desktop)`)로 옮깁니다.

### Step 2. macOS 보안(Gatekeeper) 최초 1회 허용
인터넷(Google 드라이브)에서 내려받은 `.command` 자동 실행 파일은 macOS 보안 정책상 최초 더블클릭 시 *"확인되지 않은 개발자"* 안내가 뜰 수 있습니다. 아래 **두 가지 방법 중 편한 방법 하나만** 수행하세요.

* **방법 A (터미널 없이 마우스로 해결)**:
  1. `1_Install_Mac.command` 아이콘을 **우클릭(`Control` 키 누른 채 클릭)** → **열기(Open)** 선택
  2. 보안 확인 창에서 **열기(Open)** 클릭 (또는 `시스템 설정` → `개인정보 보호 및 보안` 하단의 **확인 없이 열기(Open Anyway)** 클릭)
* **방법 B (터미널 한 줄 복사·붙여넣기 — 가장 깔끔함, 모든 런처 일괄 해제)**:
  `터미널(Terminal.app)`을 열고 아래 명령 한 줄을 붙여넣고 `Enter`를 누릅니다(폴더 경로는 Finder에서 폴더를 터미널 창으로 드래그해도 자동 입력됩니다).
  ```bash
  xattr -cr ~/Downloads/np_dual_axis_synergy_mac && chmod +x ~/Downloads/np_dual_axis_synergy_mac/*.command
  ```
  *(폴더를 `~/Documents/np_dual_axis_synergy_mac`으로 옮겼다면 해당 경로로 지정하세요.)*

### Step 3. `1_Install_Mac.command` 실행 (자동 설치 + 데모 검증)
1. **`1_Install_Mac.command`** 파일을 실행합니다.
2. 스크립트가 자동으로 다음 작업을 수행합니다:
   * 초고속 패키지 매니저 `uv` 미설치 시 자동 설치 (Homebrew나 무거운 Anaconda 불필요)
   * Apple Silicon(`arm64`) 또는 Intel(`x86_64`) 맥북 아키텍처에 맞는 독립 **Python 3.12 가상환경(`.venv`)** 자동 구성
   * `RDKit`, `DuckDB`, `SciPy`, `NetworkX`, `AnnData`, `Plotly`, `PyVis`, `FastAPI`, `Streamlit` 등 과학 계산 패키지 일괄 설치
   * 데모 처방(**황금-황련 대장염 양익 시너지**) 스모크 테스트 및 무결성 검증(`pytest`) 자동 완료!

---

## 3. 맥북에서 웹앱 & 대시보드 실행하기

설치가 끝난 뒤에는 언제든 아래 아이콘만 더블클릭하면 됩니다.

### A. 통합 웹 포털 실행 (권장 — `2_Start_WebApp_Mac.command`)
* **`2_Start_WebApp_Mac.command`** 를 더블클릭합니다.
* 2초 뒤 맥북 기본 브라우저가 자동으로 열리며 **`http://127.0.0.1:8000`** 통합 웹앱이 나타납니다.
* **웹앱 v2.0 8대 탭 주요 기능**:
  1. **처방 · 단일약재 · 자유 배합(g) 설계실**:
     * **A. 표준 처방 16종**: 반하사심탕, 갈근황금황련탕, 황련해독탕, 사군자탕, 보중익기탕, 소시호탕, 삼황사심탕, 평위산, 오령산, 육미지황탕, 사물탕, 작약감초탕 등 즉시 실행 및 **원클릭 가감방(加減方) 불러오기**
     * **B. 단일 약재(42종) 단독 분석**: 시호, 황기, 갈근, 단삼, 치자, 마황, 당귀, 복령 등 42종 중 원하는 1종 약재와 용량(g)·포제법(생용/주자/초탄) 단독 기전 분석
     * **C. 자유 조합·가감방(g) 빌더**: 원하는 약재들을 장바구니에 담아 개별 용량(`1~60g`)과 포제법을 자유 설계
     * **D. PubChem · ChEMBL 실시간 성분/SMILES 추가**: 영문 성분명(예: `Resveratrol`, `Quercetin`) 또는 `SMILES`를 실시간 검색해 분석에 포함
  2. **종합 요약 & Standard/Strict 감사**: 양익 수렴 유전자, Menche $s_{AB}$, 2×2 Bliss 시너지, Visium 공간 $\theta_{\text{syn}}$ 비교 감사
  3. **Cytoscape 스튜디오 (Web & Desktop 직결)**: 활성 화살표(`→`)·억제 T-bar(`┤`)가 적용된 Cytoscape.js 300 DPI 스튜디오 및 `/Applications/Cytoscape_v3*/` 데스크톱 앱 자동 스타일 전송 (`brew install --cask cytoscape` 설치 시 원클릭 연동)
  4. **Sankey 다층 기전 흐름도**: `약재 → 흡수/비흡수 성분 → 장내균주·대사체 → 수렴 유전자 → KEGG 경로` 5단계 리본 다이어그램
  5. **KEGG 논문용 버블플롯 & 공식 경로도**: $-\log_{10}(\text{FDR})$ Gene-Ratio Bubble Plot 및 공식 KEGG 서버 컬러 하이라이트 경로도
  6. **STRING v12.0 PPI · 다중근거 히트맵 · 다중오믹스**: 실제 인간 STRING v12.0 API 클러스터 서브네트워크, 중심성 차트, 2×2 전사체 및 Visium 공간 디컨볼루션
  7. **장내 대사체(ADME) & 미생물(SCI)**: RDKit 효소 탈당화 계보 및 MASI/gutMGene 부호일관성 테이블
  8. **통합 리포트 & PubMed 논문 초안**: 자립형 HTML 리포트 및 PMID 환각 0건 검증 영문 논문 초안
* **종료 방법**: 열려 있는 터미널 창에서 `Control + C`를 누르거나 창을 닫으면 서버가 안전하게 종료됩니다.

### B. Streamlit 6-탭 연구자 대시보드 실행 (`3_Start_Streamlit_Dashboard_Mac.command`)
* Streamlit 인터페이스를 선호할 경우 **`3_Start_Streamlit_Dashboard_Mac.command`** 를 더블클릭하면 **`http://127.0.0.1:8501`** 에서 6-탭 비교 대시보드가 열립니다.

### C. 서버 실행 없이 결과 리포트만 바로 보기
* `reports/Scutellaria_Coptis_Colitis/synergy_report.html` (또는 다른 처방 폴더 내 `synergy_report.html`) 파일을 Safari/Chrome에서 그냥 더블클릭하면 모든 그래프가 내장된 리포트를 오프라인에서도 즉시 열람할 수 있습니다.

---

## 4. PC ↔ 맥북 Google 드라이브 자동 작업 브리지 (`4_Start_Drive_Bridge_Mac.command`)

Google Drive for Desktop이 맥북에 설치되어 있으면, 드라이브 폴더에 작업 명세(`.json`)만 넣어도 맥북이 자동으로 분석해 결과를 드라이브로 돌려놓도록 운영할 수 있습니다.

1. 맥북에 **Google Drive for Desktop**이 로그인되어 있는지 확인합니다 (`~/Library/CloudStorage/GoogleDrive-.../내 드라이브/np_dual_axis_synergy` 또는 `My Drive/np_dual_axis_synergy` 자동 인식).
2. **`4_Start_Drive_Bridge_Mac.command`** 를 더블클릭합니다.
3. 드라이브의 `np_dual_axis_synergy/inbox_jobs/` 폴더에 아래와 같은 `my_job.json` 파일을 넣으면 자동 감지·실행 후 `outbox_results/my_job/`에 HTML 리포트와 논문 초안이 업로드됩니다:
   ```json
   {
     "job_id": "mac_ginseng_wine_01",
     "formula_slug": "Ginseng_Atractylodes_GutImmune",
     "processing": "wine_fried",
     "n_ppi_perms": 1000
   }
   ```

---

## 5. (선택) 외부 BioTransformer 3.0 Java JAR 연동 방법

본 패키지는 Java가 없어도 **내장 RDKit SMIRKS 장내 미생물 효소 대사 엔진**($\beta$-glucosidase, $\beta$-glucuronidase, $\alpha$-rhamnosidase, phenolic esterase, bacterial nitroreductase)이 자동 작동합니다. 만약 원본 BioTransformer 3.0 JAR를 추가로 연동하고 싶다면 맥북에서 아래 순서만 진행하면 자동 전환됩니다:

1. OpenJDK 17 설치 (`brew install openjdk@17`)
2. `biotransformer-3.0.0.jar` 파일을 프로젝트 내 `external/biotransformer/biotransformer-3.0.0.jar` 위치에 복사 → 다음 실행부터 Stage 1이 자동으로 JAR 엔진을 감지하여 우선 사용합니다.

---

## 6. 자주 묻는 질문 (문제 해결 FAQ)

* **Q1. 포트 `8000`이 이미 사용 중이라고 나옵니다 (`Address already in use`).**
  * 이미 웹앱이 켜져 있는 상태입니다! 브라우저에서 바로 `http://127.0.0.1:8000` 에 접속하거나, 터미널에서 `.venv/bin/python webapp_main.py --port 8080` 으로 포트를 바꾸어 실행할 수 있습니다.
* **Q2. Apple Silicon(M1/M2/M3/M4)에서 `rdkit`이나 `duckdb`가 네이티브로 돌아가나요?**
  * 네! `1_Install_Mac.command`는 Rosetta 에뮬레이션 없이 `arm64` 네이티브 휠(Wheel)을 설치하므로 매우 빠르게 동작합니다.
* **Q3. Antigravity IDE를 맥북에서도 이어서 쓰고 싶습니다.**
  * 맥북 Antigravity에서 압축 해제한 `np_dual_axis_synergy_mac` 폴더를 열기만 하면 루트의 `AGENTS.md`를 자동 인식하여 프로젝트 구조와 모든 파이프라인 규칙을 즉시 이어받습니다.
