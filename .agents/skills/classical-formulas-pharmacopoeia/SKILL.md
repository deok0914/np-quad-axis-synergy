---
name: classical-formulas-pharmacopoeia
description: Resolves 890 classical and modern specialized East Asian prescriptions (all 273 photo-standardized Shanghan-Jingui clinical dosage formulas, all 69 Donguisusebowon Sasang constitutional formulas, all 317 unabridged Warm-Disease [Wenbing] formulas, all 214 complete published monograph prescriptions across 10 modern specialized clinicians, and 17 core formulas), Yoshimasu Todo's Yakjing (약징 본편·속편), 4-Lineage Overlapping Multi-Cluster Formula Lineage & Differential Atlas (shanghan, sasang, wenbing, modern_clinical), 234 route-separated Materia Medica & parenteral animal pharmacopunctures (tissue/cell regenerative & purified animal venoms), 151 RDKit-validated compounds, Hill molar dose-occupancy scaling, and 14-database natural product & animal biologics federation.
---

# Classical & Modern Specialized Formulas Pharmacopoeia, Route-Separated Animal Pharmacopunctures & 4-Lineage Atlas Skill (`v5.3`)

Manages the unified DuckDB pharmacopoeia covering **890** classical, Warm-Disease, and modern specialized clinical prescriptions (with zero `'국의대사'` labels), **234** route-separated Materia Medica and parenteral animal pharmacopuncture fractions (`H01..H234`: `H221..H227`, `H233` 정제사독, `H234` 아텔로콜라겐), **151** RDKit-validated canonical SMILES constituents (`C01..C151`), *Yakjing* (`약징 요약`) herb indications, 4-lineage overlapping multi-cluster Formula Lineage Atlases, and **14** federated external natural product & animal biologics databases.

## Core Architecture

1. **Unified 890-Prescription Pharmacopoeia (`shanghan_jingui_yakjing_catalog.py`, `classical_formulas_catalog.py`, `wenbing_master_formulas_catalog.py`, `animal_venom_cell_db.py`, `np_knowledgebase_catalog.py`)**:
   - **Shanghan-Jingui (`《상한금궤처방 상용 용량》` 273방 전수)**: Parsed deterministically via Korean Gofang trailing-number group notation (`1兩 = 2g`) across 14 lineage families.
   - **Yakjing Summary (`YAKJING_SUMMARY_DB`, `《약징 요약》` 본편 52종 + 속편 12종)**: Verbatim Hanja `主治` / `旁治`, Korean clinical translation, and 4-Axis molecular target correlation via `get_yakjing_for_herb(herb_name)`.
   - **Donguisusebowon (`《東醫壽世保元》` 사상체질 전 처방, 69방)**: `SS_TY*`, `SS_SY*`, `SS_TE*`, `SS_SE*`.
   - **Unabridged Warm-Disease (*Wenbing*) Corpus (`317방 전수`, `WB_*`)**: `《溫病條辨》` (`193방`), `《溫疫論》` (`15방`), `《傷寒溫疫條辨·治溫十五方》` (`15방`), `《溫熱經緯 · 濕熱病篇 · 疫疹一得》` (`94방`).
   - **Complete Published Formularies of 10 Modern Specialized Clinicians (`현대 전문임상 10인 전집, 214방`, `GD01..GD10`)**:
     - Covers both original specialized pathological prescriptions and Shanghan/Wenbing-derived clinical formulas (strictly without `'국의대사'` labels): **왕기(`24방`)**, **이전규(`22방`)**, **여인화(`22방`)**, **하계성(`22방`)**, **유가상(`20방`)**, **장대녕(`20방`)**, **주중영(`22방`)**, **등철도(`20방`)**, **주양춘(`22방`)**, **장학문(`20방`)**.
   - **232 Route-Separated Materia Medica / Biologics (`H01..H232`) & 151 Canonical Compounds (`C01..C151`)**:
     - Integrates 5 international peer-reviewed animal/venom/cell databases (`UniProtKB Tox-Prot & VenomZone`, `VenomKB v2.0`, `DBAASP v3`, `THPdb2`, `MatrisomeDB 2.0 & ExoCarta`).
     - Enforces hard route separation in `np_duckdb_resolver.py`: `PARENTERAL_ONLY_BIOLOGIC_HERB_IDS` (`H221..H227`: PLA2-depleted Sweet Bee Venom, Apamin, `<5 kDa` Placental Hydrolysate, Salmon `PDRN`, `<10 kDa` Velvet Antler Matrikine, Purified Hirudin-Mimetic, `Ssm6a Nav1.7` Analgesic Peptide) are blocked in `oral` mode; `ORAL_ONLY_ANIMAL_HERB_IDS` (`H228..H231` + crude animal/insect matrices) are blocked in `injectable` mode.
2. **4-Lineage Overlapping Multi-Cluster Relationship Graph & Pairwise Differential Engine (`formula_lineage_atlas.py`, `v5.2`)**:
   - `build_formula_atlas_graph(db_path, tradition="shanghan"|"sasang"|"wenbing"|"modern_clinical")`: Builds 0-orphan, cycle-free overlapping relationship networks on a unified `2440 x 1720` canvas where pharmacologically coupled clusters overlap directly and multi-cluster hybrid prescriptions (`시호계지탕`, `계마각반탕`, `계2마1탕`, `계2월1탕`, `시령탕`, `대시호탕`, `후박칠물탕`, `도인승기탕`, `진무탕`, `복령사역탕`, `화반탕`, `우황승기탕`, `승기합소함흉탕`, `위령탕`, `사령합금작탕`, etc.) connect to all of their parent clusters and sit in the overlapping border zone:
     - `shanghan`: 273 prescriptions across 14 overlapping Gofang lineage sectors (`185+` cross-cluster edges).
     - `sasang`: 69 Donguisusebowon prescriptions + 6 classical anchors across 5 constitutional sectors (`0` cross-constitutional edges among 태양인/소양인/태음인/소음인).
     - `wenbing`: 317 Warm-Disease prescriptions across 12 overlapping Warm-Disease sectors (`50+` cross-cluster edges).
     - `modern_clinical`: 214 complete monograph prescriptions across 10 overlapping clinician sectors (`GD01..GD10`; accepts `"guoyi"` only as a backward-compatible API alias).
3. **14-DB Live & Drop-In Federation (`external_db_federation.py` + `animal_venom_cell_db.py`)**:
   - Live REST resolvers (`LOTUS`, `KNApSAcK`, `PubChem/ChEMBL`, `UniProt Tox-Prot` via `query_uniprot_toxprot_live()`) + bulk drop-in `InChIKey-14` ETL (`data/external_imports/`).
4. **Concurrency-Safe DuckDB Seeding & Cross-Country Korean 1-Cheop Dosage Harmonization (`np_duckdb_resolver.py`)**:
   - `init_and_seed_duckdb(project_root, force_reseed=False)` verifies `formulas >= 890`, `herbs >= 234`, `compounds >= 151` in `read_only=True` mode first.
   - `classify_formula_dosage_regime(...)` harmonizes China `一日一劑` (`κ_dose = 0.50` for `modern_clinical`, `κ_dose = 0.72` for heavy `wenbing`) and multi-dose bolus batches (`κ_dose = min(0.85, 32g / raw_tot_g)`) onto Korean `1첩` (`κ_dose = 1.00`, `0.5-day`) equivalence while preserving verbatim book weights in `formula_herbs.weight_ratio`.
