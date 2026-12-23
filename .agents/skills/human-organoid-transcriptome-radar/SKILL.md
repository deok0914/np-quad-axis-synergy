---
name: human-organoid-transcriptome-radar
description: Routinely harvests, validates, and matches peer-reviewed human patient-derived or healthy-donor 3D organoid and human mucosal biopsy raw-transcriptome studies (NCBI GEO GSE, SRA PRJNA, GSA-Human HRA/CRA, Europe PMC) involving herbal medicines, East Asian formulas, essential oils, phytochemicals, and gut-microbial natural product metabolites, grounding Stage 6-9 omics and QTMIG diagnostic recommendations with empirical human organoid DEG concordance (HOTCS).
---

# Human Organoid & Mucosal Raw-Transcriptome Natural Product Radar (`v5.1`)

Maintains, periodically refreshes, and matches the platform's **Human Patient/Donor Organoid & Mucosal Raw-Transcriptome Reference Corpus** (`human_organoid_transcriptome_registry.py`, `configs/human_organoid_np_transcriptome_corpus.json`, `data/resolved/human_organoid_live_updates.json`).

## When to Use
- Routinely refreshing (`--refresh` or `POST /api/organoid-transcriptomes/refresh`) newly published human organoid or human mucosal biopsy raw RNA-seq/scRNA-seq datasets (`GSE*`, `PRJNA*`, `CRA*`, `HRA*`, `E-MTAB-*`) treated with herbal formulas, single herbs, essential oils, phytochemicals, or gut-microbial metabolites (`Urolithin A`, `Butyrate`, `Crotonate`, etc.).
- Grounding QTMIG clinical questionnaire recommendations (`#tab-zhengsu`) or Stage 8–9 pipeline reports (`#tab-quad`) with real human organoid raw-data accessions and directional DEG concordance (`HOTCS`).
- Auditing translational differences between 2D immortalized cell lines, 3D patient/healthy-donor organoids (`PDO` / `hIO` / `hLO` / `hCardioids`), and paired human endoscopic mucosal biopsies.

## Routine Refresh & Verification Commands
```powershell
$env:PYTHONUTF8 = "1"
.\.venv\Scripts\python.exe human_organoid_transcriptome_registry.py --refresh
.\.venv\Scripts\python.exe human_organoid_transcriptome_registry.py --match-herbs "황련,황금,갈근,계지" --match-compounds "Berberine,Baicalein,Puerarin,Cinnamaldehyde"
```

## Scientific Guardrails
1. **Strict Model Tier Stratification**: Always distinguish `human_3d_organoid` (patient-derived PDO, healthy donor adult stem-cell organoid, or human iPSC/hESC 3D organoid), `human_patient_mucosal_biopsy` (paired pre/post patient biopsy), and `human_mucosal_epithelial_model` (matched tumor vs normal human keratinocyte/epithelial selectivity cohort such as `GSE311189`).
2. **Disambiguated NCBI GEO Queries**: Never use bare `"extract"` in `db=gds` queries (which matches `"RNA extract"`); always anchor on verified herbal formulas, botanical taxa, phytochemical names, or microbial metabolites.
3. **Concentration & Route Boundary**: Even in human 3D organoids, direct medium exposure bypasses hepatic first-pass metabolism (`CYP/UGT`) unless coupled with Stage 1 ADME tiering or luminal gut exposure (`Wing B`). Always display `translational_guardrail_ko` alongside `HOTCS`.
