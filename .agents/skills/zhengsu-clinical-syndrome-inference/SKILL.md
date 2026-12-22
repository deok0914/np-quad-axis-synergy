---
name: zhengsu-clinical-syndrome-inference
description: Executes Prof. Zhu Wenfeng's 53-Zhengsu (병위 20 · 병성 33) quantitative syndrome differentiation (《證素辨證學》) harmonized with NP Quad-Axis Stages 1-9 systems pharmacology, transcriptomic reversal (TRS_patient), and constitutional priors (Sasang 4 + Wang Qi 9) to probabilistically rank 750 oral prescriptions, optimize within-formula herb additions/removals/gram ratios, synthesize de novo multi-herb compositions, and evaluate 3-Tier (Tier A/B/C) parenteral pharmacopuncture feasibility under Hansen HSP and MRGPRX2/hemolysis safety gates.
---

# Zhengsu Clinical Syndrome Inference & 4-Axis Probabilistic Prescription / Pharmacopuncture Engine (`v4.9`)

Harmonizes Prof. Zhu Wenfeng's **《證素辨證學》** (`331` pages; People's Medical Publishing House, 2008) with the **NP Quad-Axis Systems Pharmacology & Transcriptomic Reversal Workstation** (`zhengsu_quad_axis_engine.py`, WebApp `#tab-zhengsu`, `/api/zhengsu/schema`, `/api/zhengsu/infer`).

## Core Architecture (`사계삼망 四階三網`)

1. **Layer 1 — Four-Examination, *Yakjing* Abdominal Diagnosis & Constitutional Intake**:
   - **71 Structured High-Discrimination Clinical Signs** across 10 domains (`한열·발열`, `동통·신체`, `흉복·약징복진`, `음식·소화·구갈`, `대소변`, `정신·수면·두면`, `호흡·해수·담음`, `부인·생식·내분비`, `설진`, `맥진`) with severity multipliers (`경도 ×0.7`, `중등도 ×1.0`, `중증 ×1.5`).
   - **Korean & Hanja Free-Text Interrogation Parser**: Deterministically maps patient complaints (e.g., `"무릎 관절 시리고 찌르는 통증 어혈"`, `"명치 그득 심하비경 장상피화생"`) to structured symptom tokens.
   - **13 Constitutional Priors**: *Donguisusebowon* Sasang 4 types (`태양인`, `소양인`, `태음인`, `소음인`), Wang Qi's 9 TCM Constitutions (`평화질`, `기허질`, `양허질`, `음허질`, `담습질`, `습열질`, `혈어질`, `기울질`, `특름질`), plus neutral baseline (`NONE`), encoding both baseline Zhengsu susceptibility and adverse-direction herb penalties (`태양인 열약/보약 금기`, `소음인 고한사하 감점`, `특름질 약침 과민 감점`).

2. **Layer 2 — 53-Zhengsu Signed Dual-Weight & Floating-Threshold Differentiation**:
   - **20 Location Zhengsu (`병위증소 ZS01..ZS20`)**: `심(01), 폐(02), 비(04), 간(05), 신(06), 위(07), 담(08), 소장(09), 대장(10), 방광(11), 심신[포락](03), 삼초(15), 표(16), 반표반리(17), 피부(18), 경락(19), 근골[관절](20), 흉격(12), 포궁[정실](13), 뇌수(14)`.
   - **33 Nature Zhengsu (`병성증소 ZS21..ZS53`)**: `외풍(21), 한(22), 서(23), 화[열](24), 조(25), 습(28), 담(26), 음[수기](27), 식적(29), 충적(30), 농독·탁독(31), 기체(32), 기역(33), 혈어(34), 혈열(35), 혈한(36), 기허(39), 기함(40), 기탈(41), 불고(42), 혈허(43), 양허(44), 망양[양부](45), 진액휴손(46), 음허(47), 망음(48), 정[수]휴(50), 신지불녕(37), 동풍[내풍](38), 동혈[출혈](49), 폐조·청숙실조(51), 습열울증(52), 암독어열(53)`.
   - **Signed Dual Weights & Floating Threshold (`부동역치`)**: Integrates positive diagnostic weights, negative exclusion weights (`부정증 < 0`), and Scissors-Cross specificity scaling (`쌍층빈권전차`). Dynamically escalates thresholds (`70 → 100 → 150`) so active core Zhengsu never exceed `≤ 8`.

3. **Layer 3 — Projection into Quad-Axis Stages 1–9 (`v_patient`, `o_patient`, `γ_gut`)**:
   - Projects active `병위증소` onto Stage 8 6-organ tropism demand $\mathbf{o}_{\text{patient}} \in \mathbb{R}^6$ and luminal gut-axis dependency $\gamma_{\text{gut}} \in [0, 1]$.
   - Projects active `병성증소` onto a signed host-gene transcriptomic perturbation vector $\mathbf{v}_{\text{patient}} \in [-1, +1]^{|G|}$ (`Stage 9` disease signature generalization).
   - Evaluates any candidate prescription or herb set via SHA-256-cached vectorized Stage 1–4 + Stage 8–9 profiles (`data/resolved/zhengsu_quad_axis_index_v49.json`), computing cosine transcriptomic reversal `TRS_patient`, empirical $k$-herb null specificity `Z_spec` (`seed = 42`), `OrganMatch`, `PCSI`, and constitutional safety penalties.

4. **Layer 4A — Oral (`경구`) Probabilistic Prescription, Modification & De Novo Synthesis**:
   - **750-Prescription Softmax Posterior Ranking**: Ranks all *Shanghan-Jingui* (`273`), *Sasang* (`69`), *Wenbing* (`317`), *Top-10 Guoyi Dashi* (`74`), and core (`17`) prescriptions.
   - **Counterfactual Within-Formula Modification & Gram-Ratio Optimization**: Evaluates marginal $\Delta U_{\text{oral}}$ under single/double herb addition (`+가미`), removal (`-거제`), and Hill molar dose-occupancy scaling (`×0.5, ×1.5, ×2.0`) on the top candidate prescriptions.
   - **De Novo Multi-Herb Synthesis (`군·신·좌·사` 자율 배오)**: Beam-searches complementary herbs from the 220-herb pharmacopoeia maximizing orthogonal Systemic + Gut-Microbiome reversal (`TRS_patient`) while minimizing target redundancy and ADMET alerts.

5. **Layer 4B — Independent Parenteral / Pharmacopuncture (`주사제 · 약침 독립 추론 트랙`: 단방 1미 & 소수 2~3미 다중용매 추출 구성 추론)**:
   - **Prescription-Independent Formulation Space**: Never relies on classical oral prescriptions. Dynamically screens `~180` injectable-eligible botanical Materia Medica (excluding toxic aconites/cathartics, raw minerals/shells, and crude foreign-protein animal/insect matrices) across **8 `MODE 05` extraction regimes** (`수증기 증류`, `수침법 [열수→80% EtOH 침전]`, `열수+10 kDa 한외여과`, `30% EtOH`, `70% EtOH`, `초임계 CO₂+10% EtOH`, `아세트산에틸 분획`, `천연 공융용매 NaDES`).
   - **Track D-1 (`single_herb_ranked` — 단방 1미 추출 약침 확률 순위)**: Identifies each herb's optimal extraction process (plus runner-up processes), computes `TRS_parenteral` (`Wing A` intact blood/CES1-2 targets + `Wing B` local acupoint/segmental neuro-immune depot), null specificity `z_spec_inj`, and Softmax posterior probability `posterior_prob_pct`.
   - **Track D-2 (`few_herb_compositions` — 소수 2~3미 복합 추출 구성 추론)**: Synthesizes de novo **2-herb (`2:1`, `1:1`)** and **3-herb (`3:2:1`)** extraction compositions via either **Same-Solvent Co-Extraction** (enforcing Hansen HSP solvent compatibility $C_{\text{HSP}}$ to suppress `USP <788>` co-precipitation) or **Dual-Fraction Sterile Blending (`수증기 증류 정유분획 + 수침법 수용성분획 이원 무균배합`)**, optimizing marginal `ΔTRS` on unreversed genes in $\mathbf{v}_{\text{patient}}$.
   - **Route-Aware Safety Gate & Segmental Acupoint Mapping**: Maps active `병위증소` (`ZS01..ZS20`) to somato-autonomic segmental Back-Shu/Front-Mu acupoints or local synovial/perilesional targets (`SEGMENTAL_ACUPOINT_GUIDE`), enforces strict `MRGPRX2`, saponin hemolysis (`pHC50`), and WFI precipitation ceilings (`< 0.50~0.52` for acupoint/IA/IM; `< 0.36` for IV), and quantifies `parenteral_coverage_pct` vs. oral luminal prebiotic share (`Tier A / B / C`).

## Verification & CLI Usage
```powershell
$env:PYTHONUTF8 = "1"
.\.venv\Scripts\python.exe -m pytest tests/test_zhengsu_wenbing_v49.py -q
```
