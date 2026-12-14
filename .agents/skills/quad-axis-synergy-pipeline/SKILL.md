---
name: quad-axis-synergy-pipeline
description: Executes, extends, and audits the 4-Axis 10-Stage Natural Product Systems Pharmacology pipeline (RDKit SMIRKS gut metabolism, calibrated systemic targets, MASI/gutMGene SCI propagation, KEGG PCSI, STRING v12.0 Menche separation, Pseudobulk 2x2 Bliss, 4-way non-circular Visium deconvolution, 6-organ tropism/PK/ADMET, and KORE-Map disease transcriptome reversal). Use when running formula analyses, validating strict-mode sensitivity, or checking Stage 1-9 scientific invariants.
---

# Quad-Axis 10-Stage Systems Pharmacology Pipeline Skill

Orchestrates end-to-end quantitative mechanism inference across 4 pharmacological axes and 10 computational stages while preserving strict statistical non-circularity and reproducibility (`random_seed = 42`).

## The 4 Axes & 10 Stages

1. **Stage 0 (`np_duckdb_resolver.py`, `external_db_federation.py`)**: Resolves prescription/herb gram ratios, processing multipliers, and 9-DB `InChIKey-14` structures.
2. **Axis I — Systemic Blood Wing (Stages 1–2)**:
   - `herbal_gut_metabolism_pipeline.py`: RDKit standardization, BioTransformer JAR or built-in RDKit Reaction SMARTS gut deglycosylation/esterase/nitroreductase cleavage, lineage-preserving InChIKey deduplication, Veber/Egan/QED ADME filtering (`Tier 1–3`).
   - `target_mapping_tiered_pipeline.py`: Calibrated `Tier1A` (ChEMBL pChEMBL), `Tier1B` (HERB 2.0 / TM-MC 2.0), and hub-penalized `Tier2` ECFP4 Tanimoto similarity (excluded in `--strict` mode), scaled by Hill molar occupancy.
3. **Axis II — Gut Microbiome-Metabolite-Mucosal Wing (Stage 3)**:
   - `masi_gutmgene_network.py`: NCBI Taxonomy normalization (`0.60` genus fallback decay; disabled in `--strict`), signed propagation `L1 -> L2 (-> L2) -> L3 -> L4`, and Sign Coherence Index `SCI(g)`.
4. **Cross-Axis Convergence & Omics Validation (Stages 4–7)**:
   - `unified_synergy_network.py` (Stage 4): Gene Noisy-OR & Harmonic Convergence + BH-FDR KEGG enrichment & `PCSI`.
   - `ppi_network_separation_test.py` (Stage 5): Human STRING v12.0 LCC Menche `s_AB` with adaptive degree-matched permutations (`Full_A_vs_B` & `Disjoint_A_minus_B`; single-node `|A|=1 -> d_AA=0.0` guard).
   - `validate_synergy_transcriptomics.py` & `transcriptomic_synergy_factorial_test.py` (Stage 6): Vectorized AUCell, control-matched `score_genes`, and replicate-level Pseudobulk 2x2 ANOVA (`beta_int`) + Excess over Bliss (`EoB`).
   - `spatial_visium_synergy_analysis.py` & `spatial_deconv_covariate_synergy.py` (Stage 7): Signed boundary hop gradient, Bivariate Moran's `I`, **4-way pairwise disjoint non-circular NNLS deconvolution**, and 2D spatial block bootstrap (`theta_syn`).
5. **Axis III — 6-Organ Tropism, PK Bioenhancement & ADMET (`stage8_pk_admet_organ_axis.py`)**:
   - Decomposes 6-organ tropism (`Colon`, `Kidney/Renal`, `Liver`, `Immune`, `Vascular`, `Brain`) into Systemic share, Gut share, and Joint total; evaluates amphiphilic solubilization, P-gp/CYP efflux shielding, supramolecular pairing, and RDKit `Brenk`/`PAINS`/`hERG`/`BBB` safety.
6. **Axis IV — KORE-Map Disease Transcriptome Reversal (`stage9_koremap_disease_reversal.py`)**:
   - Signed cosine opposition `TRS` against 7 pathological `Log2FC` cohorts with 1,000-permutation BH-FDR.
7. **Stage 10 & Reporting (`generate_synergy_report.py`, `academic_tutorial_generator.py`, `pubmed_rag_manuscript_agent.py`)**:
   - Compares `standard` vs `--strict` runs, builds vector SVG/PNG figures, dual-track tutorials, and PMID-audited manuscript drafts.

## Non-Negotiable Scientific Invariants

- **4-Way Non-Circularity (Stage 7)**: `Systemic_Only` predictors `S`, `Gut_Axis_Only` predictors `G`, `Dual_Convergent_Hub` response `Y`, and NNLS cell-type markers `M` MUST remain pairwise disjoint so main effects never algebraically cancel `theta_syn` and drug targets never contaminate cell proportion estimates.
- **Cross-Platform UTF-8**: Always use `pathlib.Path` and `encoding="utf-8"`.

## Standard Execution Commands

```powershell
# Run full 10-stage report for any formula slug (e.g. Shanghan Lun Oryeong-san)
.venv/Scripts/python.exe generate_synergy_report.py --formula SH068_Oryeong_San_SH --n-ppi-perms 800

# Run PMID-audited manuscript generator (offline deterministic mode)
.venv/Scripts/python.exe pubmed_rag_manuscript_agent.py --herb-slug SH068_Oryeong_San_SH --no-llm

# Run automated test suite
.venv/Scripts/python.exe -m pytest -q
```
