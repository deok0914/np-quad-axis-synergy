---
name: zhengsu-clinical-syndrome-inference
description: Executes the 16-Section True Clinical Patient Intake Questionnaire (215+ patient-askable items including Psychology, Emotion, Sleep Architecture, Personality/Temperament, ✓ confirmed 1.0x vs ? uncertain 0.42x, and Western medication safety alerts) -> Quad-Layer Tripartite Mechanistic Inference Graph (QTMIG) and Tri-Layer Bipartite Bayesian Network (TBBN: 136 CPV -> 53 LPF [20 ACF + 33 PPF] -> CPE) harmonized with NP Quad-Axis Stages 1-9, auto-inferred constitutional priors, and Human Organoid Raw-Transcriptome Evidence (HOTCS) to probabilistically rank 890 oral prescriptions and route-separated parenteral botanical & animal pharmacopuncture formulations.
---

# 16-Section Clinical Patient Intake × QTMIG 136-CPV × 53-LPF Probabilistic Inference & Human Organoid Grounding (`v5.3`)

Executes the **16-Section Structured Clinical Patient Intake Questionnaire** (`clinical_intake_questionnaire.py`) and **Quad-Layer Tripartite Mechanistic Inference Graph (`QTMIG`)** coupling **215+ patient-askable questions (`✓` / `?` / numeric) → 136 `CPV` → 53 `LPF`** with **NP Quad-Axis Stages 1–9**, **9 parenteral-only Animal Pharmacopuncture fractions (`동물 조직·세포 재생 분획` & `정제 동물독 펩타이드`)**, and **Human Organoid Raw-Transcriptome Concordance (`HOTCS`)** (`zhengsu_quad_axis_engine.py`, `human_organoid_transcriptome_registry.py`, `animal_venom_cell_db.py`, WebApp `#tab-zhengsu`, `/api/zhengsu/schema`, `/api/zhengsu/infer`).

## Standardized Mathematical & Systems-Biology Nomenclature (Zero TCM Coinage Jargon)
- **Observable Clinical Phenotype Vector (`CPV`, 136 features across 6 templates)**:
  - `core_triage` (36 anchor phenotypes), `sasang_ks15_sojeung` (KS-15 / SSCQ-P / QSCC II somatotype, BMI, perspiration response, water-temperature preference, digestion, stool/urine rhythm, sleep), `shanghan_fukushin` (Six-Meridian & *Fukushin*/*Yakjing* abdominal palpation: `심하비경`, `흉협고만`, `소복급결`, `소복불인`, `심하진수음`, `복부동계`, `수역`, `소변자리 축혈`), `wenbing_mucosal` (Wei-Qi-Ying-Xue, sticky sweat, mouth-rinsing without swallowing, tongue/pulse), and `modern_specialty_ccmq` (9-Type `CCMQ`, GI turbid-toxin, glomerular foamy urine, diabetic microvascular/neuropathy, 4-phase reproductive cycle & cervical mucosal HPV, arthritic morning stiffness, cerebral hypoperfusion).
  - Supports positive severity (`0.7 / 1.0 / 1.5`), explicit negative ruling-out (`-0.8`), BMI/body-frame anthropometrics, and `constitution_id="auto"` data-driven constitutional estimation (`estimate_constitution_from_cpv`).
- **Latent Pathophysiological Factors (`LPF`, 53 total = 20 `ACF` + 33 `PPF`)** with `SLL-SCC` & `AST` ($L_0 \le 8$) -> **Composite Pathophysiological Endotype (`CPE`)**.
- **Cross-Country Korean 1-Cheop Dosage Harmonization & Unbiased 4-Lineage Step 2A Calibration (`classify_formula_dosage_regime`, `rank_oral_prescriptions`)**:
  - Preserves raw historical/monograph weights in `DuckDB` (`formula_herbs.weight_ratio`) while standardizing pharmacological evaluation and cart loading onto the **Korean Clinical 1-Cheop Equivalent (`한국 1첩 = 0.5일분`, `2첩/일` 기준)**: `kr_1cheop_standard` (`κ = 1.00`, Shanghan `1兩=2g` & Sasang `1錢≈3.75~4g`), `cn_modern_1ji_daily` (`κ = 0.50`, Mainland China `一日一劑` full-day decoction), `cn_wenbing_1ji_classical` (`κ = 0.72` when `>42g` or `>7.8g/herb`), and `batch_bolus_pill_or_powder` (`κ = min(0.85, 32g / raw_tot_g)`).
  - Deconfounds `TRS` and `Dual-Wing Organ` scores via 2D OLS orthogonal residual standardization against `[1, ln(1 + n_herbs), ln(1 + n_active_compounds)]`, bilingual 4-lineage `LPF_MULTILINEAGE_LEXICON`, and Sasang constitutional exclusivity.
- **Human Organoid & Mucosal Raw-Transcriptome Evidence (`human_organoid_evidence`, `HOTCS`)**: Automatically cross-references inferred `CPE`, `v_patient`, and top oral/parenteral herbs against 28+ verified `GEO GSE / SRA PRJNA / GSA` human organoid & mucosal biopsy RNA-seq datasets.

## Verification
```powershell
$env:PYTHONUTF8 = "1"
.\.venv\Scripts\python.exe -m pytest tests/test_zhengsu_wenbing_v49.py tests/test_organoid_and_precision_anamnesis_v51.py -q
```
