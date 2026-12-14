# AGENTS.md — `np_dual_axis_synergy` Project Instructions for Antigravity & Autonomous Agents

## 1. Project Overview
`np_dual_axis_synergy` models and validates **Dual-Axis Natural Product Synergy**:
- **Systemic Wing (`Track A–C`)**: Empirically blood-absorbed constituents (`Tier1_Empirical_Blood`), bioavailable pharmacopoeial markers (`Tier1_Marker_Bioavailable`), ADME-passing gut-cleaved aglycones (`Tier2_Gut_Metabolite_Active`), and bioavailable parent compounds (`Tier2_Parent_Bioavailable`).
- **Gut Microbiome Wing (`Track D`)**: Unabsorbed glycosides, polysaccharides, and high-TPSA constituents (`Tier3_Unabsorbed_Gut_Axis`) acting via gut microbiota modulation (`L1 -> L2`, cross-feeding `L2 -> L2`) and microbial metabolite signaling (`L2 -> L3 -> L4`, direct `L2 -> L4`).

## 2. Canonical 7-Stage Pipeline & Auxiliary Modules
1. `np_duckdb_resolver.py`: Unified DuckDB knowledgebase (HERB 2.0, TM-MC 2.0, ETCM, MASI v2.0, gutMGene v2.0 schema) resolving single herbs, multi-herb formulas, and processing (`raw`, `wine_fried`, `charred`) into Stage 1–3 input CSVs.
2. `herbal_gut_metabolism_pipeline.py` (Stage 1): RDKit standardization, glycoside/sugar classification, BioTransformer 3.0 JAR or built-in RDKit SMIRKS gut enzymatic deglycosylation/reduction fallback, lineage-preserving InChIKey deduplication, modern ADME (Lipinski/Egan/Veber/QED/PAINS), and Tier 1–3 assignment.
3. `target_mapping_tiered_pipeline.py` (Stage 2): Calibrated multi-evidence systemic target resolver combining ChEMBL quantitative bioactivity (`Tier1A`), curated NP literature DBs (`Tier1B`), and promiscuity-penalized ECFP4 Tanimoto similarity (`Tier2`; excluded in `--strict` mode).
4. `masi_gutmgene_network.py` (Stage 3): NCBI Taxonomy normalization with configurable Genus-level fallback decay (`0.60`, disabled in `--strict` mode), signed multilayer propagation (`L1 -> L2 -> L3 -> L4`), Sign Coherence Index (`SCI`), and `gut_axis_multilayer.graphml` export.
5. `unified_synergy_network.py` & `visualize_dual_wing_cytoscape.py` (Stage 4): Gene-level Noisy-OR & Harmonic Convergence Synergy + KEGG pathway BH-FDR enrichment & Pathway Cross-Axis Synergy Index (`PCSI`), exporting Dual-Wing GraphML, interactive Vis.js/Plotly HTML, PNG/SVG, and optional `py4cytoscape` live session sync.
6. `ppi_network_separation_test.py` (Stage 5): Human STRING v12.0 LCC Menche network separation (`s_AB`) with adaptive degree-preserving permutation test (`Z-score`, `p-value`) and `Disjoint_A_minus_B` sensitivity test.
7. `validate_synergy_transcriptomics.py` & `transcriptomic_synergy_factorial_test.py` (Stage 6): Vectorized AUCell, control-matched `score_genes`, signed gut network activity, replicate-level Pseudobulk inference, and 2x2 factorial Two-way ANOVA interaction + normalized Excess over Bliss (`EoB`) + `HSA` bootstrap CIs.
8. `spatial_visium_synergy_analysis.py` & `spatial_deconv_covariate_synergy.py` (Stage 7): Signed epithelial-lamina propria boundary hop gradient, bivariate Moran's `I`, strict non-circular weighted NNLS cell-type deconvolution, covariate residualization, and 2D spatial block bootstrap (`theta_syn`).
9. `generate_synergy_report.py`: Executes/aggregates `standard` vs `--strict` runs into self-contained Base64 HTML and Markdown reports.
10. `pubmed_rag_manuscript_agent.py`: Combines Stage 4–7 quantitative outputs with NCBI E-utilities / curated PubMed abstracts into Results/Discussion/Limitations drafts and executes automated PMID & numerical integrity audits.
11. `job_worker.py`, `webapp_main.py`, `synergy_dashboard.py`, `subnetwork_viewer.py`, `drive_antigravity_bridge.py`: Async job runner, unified FastAPI interactive web portal (`port 8000`), 6-tab Streamlit comparison dashboard (`port 8501`), interactive KEGG subnetwork viewer, and Google Drive inbox/outbox automation bridge.
12. **v4.5 Quad-Axis, Photo-Standard Shanghan-Jingui & Yakjing, Formula Lineage Atlas & Dual-Track Skills**:
    - `shanghan_jingui_yakjing_catalog.py`, `classical_formulas_catalog.py` & `external_db_federation.py`: All 273 photo-standardized *Shanghan-Jingui* clinical prescriptions (`1兩 = 2g` trailing-number notation) + *Yakjing* (`약징 요약` 본편 52종·속편 12종) + all *Donguisusebowon* Sasang formulas (359 formulas, 150 herbs, 97 RDKit-valid phytochemicals) + 9-DB `InChIKey-14` federation.
    - `formula_lineage_atlas.py`: Interactive zoom/pan Formula Lineage & Differential Atlas for both *Shanghan-Jingui* and *Donguisusebowon* Sasang formulas + Hill dose-occupancy pairwise modification/dosage comparator.
    - `nature_figure_theme.py` & `publication_figures.py`: Nature NPG & Clinical Editorial Vector `.svg` + 300-DPI `.png` figures, pure SVG 5-stratum alluvial studio, White-Paper Cytoscape.js studio, `ComplexHeatmap`, `enrichplot`, and concentric-crescent STRING PPI.
    - `stage8_pk_admet_organ_axis.py`, `stage9_koremap_disease_reversal.py`, `academic_tutorial_generator.py`: 6-organ tropism/PK/ADMET, KORE-Map cosine reversal (`TRS`), and separated KMD vs Bioscience case tutorials (zero MD framing, with *Yakjing* & embedded interactive lineage comparison).
    - `bionemo_structural_engine.py` & `stage11_bionemo_derivative_studio.py`: Hybrid NVIDIA BioNeMo NIM (`Boltz-2`, `DiffDock`, `MSA-Search`, `OpenFold3`, `Evo 2`, `MolMIM`, `GenMol`) + 6-thread RDKit CPU `ETKDGv3 + MMFF94` 3D pocket alignment, concurrent-safe WAL SQLite cache (`data/resolved/bionemo_nim_cache.sqlite`), interactive WebApp 3D Binding Pocket Viewer (`#tab-bionemo`), and Stage 11 Natural Product semi-synthetic derivative optimization studio.
    - `.agents/skills/`: `nature-bioinformatics-viz`, `classical-formulas-pharmacopoeia`, `quad-axis-synergy-pipeline`, `dual-track-pharmacology-tutorial`, `cytoscape-network-bridge`, `bionemo-quad-axis-bridge`, plus official BioNeMo NIM skills (`boltz2-nim`, `diffdock-nim`, `msa-search-nim`, `evo2-nim`, `openfold3-nim`, `genmol-nim`, `molmim-nim`, `drug-discovery-pipeline`).

## 3. Coding & Scientific Invariants
- **Strict Non-Circularity**: Never include Systemic or Gut target genes inside Stage 7 deconvolution marker signatures.
- **Reproducibility**: Default `random_seed = 42` across all permutation and bootstrap tests.
- **Cross-Platform Compatibility**: Always use `pathlib.Path` and UTF-8 encoding (`encoding="utf-8"`) so Windows PC and macOS (Apple Silicon / Intel) behave identically.
- **Standard Smoke Tests**:
  - `python np_duckdb_resolver.py --demo`
  - `python generate_synergy_report.py --demo`
  - `python pubmed_rag_manuscript_agent.py --demo --no-llm`
  - `pytest -q`
