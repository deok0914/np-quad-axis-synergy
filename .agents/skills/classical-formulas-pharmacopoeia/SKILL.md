---
name: classical-formulas-pharmacopoeia
description: Resolves 750 classical and modern master East Asian prescriptions (all 273 photo-standardized Shanghan-Jingui clinical dosage formulas, all 69 Donguisusebowon Sasang constitutional formulas, all 317 unabridged Warm-Disease [Wenbing] formulas across Wenbing Tiaobian/Wenyi Lun/Zhiwen Shiwufang/Wenre Jingwei, and all 74 signature formulas of the Top-10 independent modern Guoyi Dashi), Yoshimasu Todo's Yakjing (약징 본편·속편) herb indications, 4-Tradition Interactive Formula Lineage & Differential Atlas, 220 medicinal herbs, 141 RDKit-validated phytochemicals, custom gram weights and processing methods (raw, wine_fried, charred), Hill molar dose-occupancy scaling, and 9-database InChIKey-14 natural product federation.
---

# Classical & Master Formulas Pharmacopoeia, Yakjing & 4-Tradition Lineage Atlas Skill (`v4.9`)

Manages the unified DuckDB pharmacopoeia covering **750** classical, Warm-Disease, and modern Guoyi Dashi prescriptions, **220** medicinal herbs (`H01..H220`), **141** RDKit-validated canonical SMILES constituents (`C01..C141`), *Yakjing* (`약징 요약`) herb indications, 4-tradition responsive zoomable Formula Lineage Atlases, and 9 external natural product databases.

## Core Architecture

1. **Unified 750-Prescription Pharmacopoeia (`shanghan_jingui_yakjing_catalog.py`, `classical_formulas_catalog.py`, `wenbing_master_formulas_catalog.py`, `np_knowledgebase_catalog.py`)**:
   - **Shanghan-Jingui (`《상한금궤처방 상용 용량》` 273방 전수)**: Parsed deterministically via Korean Gofang trailing-number group notation (`1兩 = 2g`; e.g., `계지탕 : 大棗8 桂枝 芍藥 生薑6 甘草4` → 대조 8g, 계지 6g, 백작약 6g, 생강 6g, 감초 4g) across 14 lineage families.
   - **Yakjing Summary (`YAKJING_SUMMARY_DB`, `《약징 요약》` 본편 52종 + 속편 12종)**: Verbatim Hanja `主治` / `旁治`, Korean clinical translation, and 4-Axis molecular target correlation via `get_yakjing_for_herb(herb_name)`.
   - **Donguisusebowon (`《東醫壽世保元》` 사상체질 전 처방, 69방 + 연구확장)**: `SS_TY*` (태양인), `SS_SY*` (소양인), `SS_TE*` (태음인), `SS_SE*` (소음인).
   - **Unabridged Warm-Disease (*Wenbing*) Corpus (`317방 전수`, `WB_*`)**:
     - `《溫病條辨》` (Wu Jutong, Vol.1–3 unabridged unique herbal prescriptions: `WB_TB001..WB_TB193`, preserving exact Qing stoichiometric `1斤=16兩=480g, 1兩=10錢=30g, 1錢=10分=3g` proportions scaled to clinical daily decoction doses),
     - `《溫疫論》` (Wu Youke: `WB_YL01..WB_YL15` 고유 전방),
     - `《傷寒溫疫條辨·治溫十五方》` (Yang Lishan: `WB_YLS01..WB_YLS15` 승강산 계통 15방 전수),
     - `《溫熱經緯 · 濕熱病篇 · 疫疹一得》` (Ye Tianshi, Xue Shengbai, Wang Mengying, Yu Shiyu: `WB_JW001..WB_JW094` 비중복 전방).
   - **Top-10 Independent Modern Guoyi Dashi (`현대 국의대사 독자 체계 10인 전방, 74방`, `GD01..GD10`)**:
     - Selected strictly for independent theoretical systems non-overlapping with Shanghan/Wenbing: **왕기(`王琦`, 구종체질학 12방)**, **이전규(`李佃貴`, 화탁해독·위암전병변 7방)**, **여인화(`呂仁和`, 당뇨신병 미형징가 7방)**, **하계성(`夏桂成`, 부인과 심-신-자궁 조주법 7방)**, **유가상(`劉嘉湘`, 종양 부정치암법 7방)**, **장대녕(`張大寧`, 신허혈어론·보신활혈법 7방)**, **주중영(`周仲瑛`, 어열상박·암독병기론 7방)**, **등철도(`鄧鐵濤`, 비위오장상관·중증근무력 7방)**, **주양춘(`朱良春`, 충류약 통락치비법 7방)**, **장학문(`張學文`, 뇌수어혈·중풍로병론 6방)**.
   - **220 Materia Medica (`H01..H220`) & 141 Canonical Phytochemicals (`C01..C141`)**: 100% RDKit-validated Canonical SMILES (including insect/animal/mineral bioactive peptides, bile acids, selenite, and buffering electrolytes mapped to RDKit-valid molecular representatives) and quantitative target/MASI gut edges.
2. **4-Tradition Formula Lineage Graph & Pairwise Differential Engine (`formula_lineage_atlas.py`)**:
   - `build_formula_atlas_graph(db_path, tradition="shanghan"|"sasang"|"wenbing"|"guoyi")`: Builds 100%-connected 2D radial-sector directed lineage maps showing `+가미`, `−거제`, `↑증량`, `⇄약량역전` badges across all 4 traditions.
   - `compare_formula_pair(db_path, base_slug, target_slug)`: Computes exact gram diffs, *Yakjing* / Wenbing Wei-Qi-Ying-Xue / Sasang / Guoyi Fangyi shift explanations, and Hill molar dose-occupancy 4-Axis target/organ shifts (`ΔP_dual`).
3. **Quantitative Dose (`g`) & Processing (`포제`) Hill Kinetics & 9-DB Federation (`external_db_federation.py`)**:
   - Sub-linear Hill receptor/ecological occupancy reflects gram increases/decreases across Systemic (`Stage 2`) and Gut-Microbiome (`Stage 3`) wings.
   - Live REST resolvers (`LOTUS`, `KNApSAcK`, `PubChem/ChEMBL`) + bulk drop-in `InChIKey-14` ETL (`data/external_imports/`).
4. **Concurrency-Safe DuckDB Seeding (`np_duckdb_resolver.py`)**:
   - `init_and_seed_duckdb(project_root, force_reseed=False)` checks row counts (`formulas >= 750`, `herbs >= 220`, `compounds >= 141`) in `read_only=True` mode first to prevent Windows file-lock collisions. Stop live web server daemons before running `force_reseed=True`.
