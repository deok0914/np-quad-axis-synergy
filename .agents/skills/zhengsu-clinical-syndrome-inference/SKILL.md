---
name: zhengsu-clinical-syndrome-inference
description: Executes the Quad-Layer Tripartite Mechanistic Inference Graph (QTMIG) and Tri-Layer Bipartite Bayesian Network (TBBN: 79 Observable Clinical Phenotype Vector [CPV] -> 53 Latent Pathophysiological Factors [LPF: 20 ACF + 33 PPF] -> Composite Pathophysiological Endotype [CPE]) harmonized with NP Quad-Axis Stages 1-9 systems pharmacology, transcriptomic reversal (TRS_patient), and constitutional priors to probabilistically rank 890 oral prescriptions (with 4-Lineage Consensus Matrix, counterfactual modifications, and de novo synthesis) and route-separated parenteral formulations (botanical 1-3 herb multi-solvent extracts + purified venom peptides & animal-cell/ECM biologics).
---

# QTMIG 53-LPF Probabilistic Endotype Inference & Route-Separated Oral / Parenteral Formulation Engine (`v5.0`)

Executes the mathematical & systems-biology **Quad-Layer Tripartite Mechanistic Inference Graph (`QTMIG`)** coupling `Observable Clinical Phenotype Vector (CPV)` intake across all 4 clinical lineages with **NP Quad-Axis Stages 1–9** (`zhengsu_quad_axis_engine.py`, `animal_venom_cell_db.py`, WebApp `#tab-zhengsu`, `/api/zhengsu/schema`, `/api/zhengsu/infer`).

## Standardized Mathematical & Systems-Biology Nomenclature (Zero TCM Coinage Jargon)
- **Observable Clinical Phenotype Vector (`CPV`)**: 79 quantitative clinical, abdominal (*Yakjing*), tongue/pulse, neurovascular, and specialized organ-pathology features with positive severity (`0.7 / 1.0 / 1.5`) and explicit negative ruling-out evidence (`-0.8`), plus Bayesian information-gain active differential prompts (`active_differential_questions`).
- **Latent Pathophysiological Factors (`LPF`, 53 total)**:
  - **20 Anatomical Compartment Factors (`ACF`, `ZS01..ZS20`)**: Project onto Stage 8 6-organ tropism demand and luminal gut-wing gating $\gamma_{\text{gut}} \in [0, 1]$.
  - **33 Pathophysiological Perturbation Factors (`PPF`, `ZS21..ZS53`)**: Project onto Stage 9 signed host-gene perturbation vector $\mathbf{v}_{\text{patient}}$ (+ overexpressed pathological drivers, − depleted protective hubs).
- **Tri-Layer Bipartite Bayesian Network (`TBBN`) & Signed Log-Likelihood & Specificity Cross-Calibration (`SLL-SCC`)**: Evaluates positive and negative likelihood weights with inverse-degree specificity calibration.
- **Adaptive Sparsity Thresholding (`AST`, $L_0 \le 8$)**: Dynamically gates active LPFs (`68 -> 95/100 -> top-8`) to synthesize the **Composite Pathophysiological Endotype (`CPE`)**.
- **Quad-Layer Tripartite Mechanistic Inference Graph (`QTMIG`)**: Full 4-layer probabilistic pipeline `CPV + Constitutional Prior -> 53 LPF -> Organ & Transcriptomic Demand (v_patient) -> Route-Separated Oral & Parenteral Formulations`.

## Core Capabilities

1. **4-Lineage Clinical Diagnostic Intake (`79 CPV` across 4 Axes)**:
   - `axis_shanghan_yakjing` (상한·금궤 체성·복진 축), `axis_sasang_constitution` (동의수세보원 사상·체질·수액·내분비 축), `axis_wenbing_mucosal` (온병 위기영혈·점막염증·설맥 축), `axis_modern_organ_neuro` (현대 전문임상 장기병기·신경혈관·대사면역 축).
2. **Oral Probabilistic Formulation Track (`890` Prescriptions & `225` Oral-Valid Materia Medica)**:
   - **4-Lineage Consensus Matrix (`oral_best_per_lineage`)**: Independently identifies the #1 top-matched prescription from each lineage (`shanghan`, `sasang`, `wenbing`, `modern_clinical`).
   - **Global 890-Prescription Posterior Ranking**, **Counterfactual `+Add / -Remove / Hill Dose-Occupancy` Optimization**, and **QTMIG 5-Herb De Novo Oral Synthesis** (strictly excluding `PARENTERAL_ONLY_BIOLOGIC_HERB_IDS`).
3. **Route-Separated Parenteral / Pharmacopuncture Track**:
   - **Track D-1 & D-2**: Botanical Single-Herb (`1미`) and Few-Herb (`2~3미`, same-solvent Hansen HSP co-extraction & steam+water-EtOH dual-fraction sterile blends) across `172` eligible botanical herbs × `8` extraction regimes (strictly excluding `ORAL_ONLY_ANIMAL_HERB_IDS`).
   - **Track D-3 (`parenteral_venom_cell_biologics`)**: Purified animal venom peptides (`Sweet Bee Venom`, `Apamin`, `Ssm6a Nav1.7`, `Hirudin-Mimetic`) and mammalian cell/ECM regenerative fractions (`Salmon PDRN`, `<5 kDa` Placental Hydrolysate, `<10 kDa` Velvet Antler Matrikine) backed by `UniProt Tox-Prot`, `VenomKB v2.0`, `DBAASP v3` (enforcing IV blockade on pore-forming `Melittin`), `THPdb2`, and `MatrisomeDB 2.0`.

## Verification
```powershell
$env:PYTHONUTF8 = "1"
.\.venv\Scripts\python.exe -m pytest tests/test_zhengsu_wenbing_v49.py -q
```
