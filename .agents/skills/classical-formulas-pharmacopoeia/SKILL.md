---
name: classical-formulas-pharmacopoeia
description: Resolves classical East Asian prescriptions (all 273 photo-standardized Shanghan-Jingui clinical dosage formulas and all Donguisusebowon Sasang constitutional formulas), Yoshimasu Todo's Yakjing (약징 본편·속편) herb indications, Interactive Formula Lineage & Differential Atlas, 150 medicinal herbs, custom gram weights and processing methods (raw, wine_fried, charred), Hill molar dose-occupancy scaling, and 9-database InChIKey-14 natural product federation (LOTUS, KNApSAcK, TM-MC 2.0, ETCM 2.0, COCONUT 2.0, NPASS 2.0, SuperNatural 3.0, Theobroma/FooDB, KORE-Map). Use when adding, querying, filtering, comparing, or computing classical prescriptions, modification lineages, custom herb combinations, or external natural product databases.
---

# Classical Formulas Pharmacopoeia, Yakjing & Lineage Atlas Skill

Manages the unified DuckDB pharmacopoeia covering 359 classical and research prescriptions, 150 medicinal herbs, 97 RDKit-validated canonical SMILES constituents, *Yakjing* (`약징 요약`) herb indications, responsive zoomable Formula Lineage Atlases, and 9 external natural product databases.

## Core Architecture

1. **Photo-Standardized *Shanghan-Jingui* & *Donguisusebowon* Catalog (`shanghan_jingui_yakjing_catalog.py`, `classical_formulas_catalog.py`, `np_knowledgebase_catalog.py`)**:
   - **Shanghan-Jingui (《상한금궤처방 상용 용량》 273방 전수)**: Parsed deterministically via Korean Gofang trailing-number group notation (`1兩 = 2g`; e.g., `계지탕 : 大棗8 桂枝 芍藥 生薑6 甘草4` -> 대조 8g, 계지 6g, 백작약 6g, 생강 6g, 감초 4g; `오령산 : 澤瀉10 猪苓 朮 茯苓6 桂枝4` -> 택사 10g, 저령 6g, 백출 6g, 복령 6g, 계지 4g) across 14 lineage families.
   - **Yakjing Summary (`YAKJING_SUMMARY_DB`, 《약징 요약》 본편 52종 + 속편 12종)**: Verbatim Hanja `主治` / `旁治`, Korean clinical translation, and 4-Axis molecular target correlation via `get_yakjing_for_herb(herb_name)`.
   - **Donguisusebowon (《東醫壽世保元》 사상체질 전 처방)**: `SS_TY*` (태양인), `SS_SY*` (소양인 18방), `SS_TE*` (태음인 25방), `SS_SE*` (소음인 24방).
   - **150 Materia Medica (`H01`..`H150`) & 97 Canonical Phytochemicals (`C01`..`C97`)**: 100% RDKit-validated SMILES and 100% encyclopedia coverage.
2. **Formula Lineage Graph & Pairwise Modification / Dosage Differential Engine (`formula_lineage_atlas.py`)**:
   - `build_formula_atlas_graph(db_path, tradition="shanghan"|"sasang")`: Builds 100%-connected 2D radial-sector directed lineage maps showing `+가미`, `−거제`, `↑증량`, `⇄약량역전` badges.
   - `compare_formula_pair(db_path, base_slug, target_slug)`: Computes exact gram diffs, *Yakjing* & Sasang Fangyi shift explanations, and Hill molar dose-occupancy 4-Axis target/organ shifts (`ΔP_dual`).
3. **Quantitative Dose (`g`) & Processing (`포제`) Hill Kinetics & 9-DB Federation (`external_db_federation.py`)**:
   - Sub-linear Hill receptor/ecological occupancy reflects gram increases/decreases (`6g -> 12g` doubling, etc.) across Systemic (`Stage 2`) and Gut-Microbiome (`Stage 3`) wings.
   - Live REST resolvers (`LOTUS`, `KNApSAcK`, `PubChem/ChEMBL`) + bulk drop-in `InChIKey-14` ETL (`data/external_imports/`).
4. **Concurrency-Safe DuckDB Seeding (`np_duckdb_resolver.py`)**:
   - `init_and_seed_duckdb(project_root, force_reseed=False)` checks row counts in `read_only=True` mode first to prevent Windows file-lock collisions. Stop live web server daemons before running `force_reseed=True`.
