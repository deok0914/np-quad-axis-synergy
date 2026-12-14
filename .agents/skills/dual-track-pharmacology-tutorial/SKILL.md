---
name: dual-track-pharmacology-tutorial
description: Generates separated, exhaustive, case-specific dual-track tutorials — Track I (Traditional Korean Medicine, Materia Medica, Yakjing 약징 주치·방치, Formula Lineage & Modification Differential Map, Shanghan/Sasang syndrome pathology) and Track II (Life Sciences, Molecular Pathophysiology, Counterfactual Formulation Perturbation, Chemoinformatics, and Computational Systems Bioinformatics) — strictly without Physician/MD framing. Use when writing or updating educational tutorials, case-specific formula interpretations, modification/dosage comparisons, or 1:1 chart-by-chart biological walkthroughs.
---

# Separated Dual-Track Case-Specific Pharmacology Tutorial Skill

Produces two standalone, full-depth, dynamically data-bound monograph tutorials for any analyzed prescription, single herb, or custom formulation (`academic_tutorial_generator.py`).

## Mandatory Structural Rules

1. **Strict Two-Track Separation (Zero Physician / MD Perspective)**:
   - **Never include a Physician ("의사 / MD") track, badge, or label** anywhere in tutorial documents or UI controls. Integrate all physiological/disease pathophysiology directly into Track II.
   - Emit two separate standalone HTML monographs plus one switchable master reader:
     - `tutorial_kmd_traditional.html`: **트랙 I — 한의학 · 본초 · 약징(藥徵) · 방제 가감 계보 · 상한/사상 병리 심층 해설서**
     - `tutorial_bioscience_omics.html`: **트랙 II — 생명과학 · 분자생물학 · 생명정보학 전공자 심층 해설서**
     - `academic_tutorial_report.html`: Sticky two-tab master reader (`?track=kmd` or `?track=bio`).
2. **Yakjing (`《약징》 주치·방치`) & Interactive Formula Lineage Differential Map**:
   - Every constituent herb card in Track I must display its verbatim `《약징 본편/속편》` Hanja (`主治` / `旁治`), Korean explanation, and 4-Axis molecular target correlation via `get_yakjing_for_herb()`, plus exact `《상한금궤처방 상용 용량》` notation where applicable.
   - Both Track I and Track II must embed `render_tutorial_lineage_section_html(db_path, slug, track)` (`formula_lineage_atlas.py`) — a responsive touch pinch-zoom / wheel-zoom SVG mini-atlas centered on the active prescription comparing its parent, modified children, and sibling formulas (`+가미`, `−거제`, `⇅용량증감`, *Yakjing* Fangyi shift, and diverging `ΔP_dual` L4 target gene shifts).
3. **Truthful Case-Specific Walkthrough of All 9 Figures**:
   Both Track I and Track II must dynamically branch on the active cohort's true numerical outputs across all 9 figures (Alluvial 5-stratum flow, Cytoscape signed network, KEGG PCSI dot-stem, STRING `Full` vs `Disjoint s_AB` & `--strict` Tier-1 retention, ComplexHeatmap, Stage 6 Pseudobulk 2x2 EoB, Stage 7A Visium hop gradient, Stage 7B truthful significance check on `theta_syn` 95% CI vs 0, and Stage 8–9 `k`-herb null-calibrated 6-organ tropism & KORE-Map `TRS_cal`).
