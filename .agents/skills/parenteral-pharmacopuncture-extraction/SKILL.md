---
name: parenteral-pharmacopuncture-extraction
description: Executes and audits non-oral Parenteral / Injectable & Pharmacopuncture (약침·한약 주사제) formulations across 10 multi-solvent extraction methods (steam distillation, water+80% EtOH precipitation 수침법, 10 kDa ultrafiltration, continuous 5-99% ethanol gradient, supercritical CO2, SC-CO2+EtOH, ethyl acetate, n-butanol, NaDES, cosolvent/HP-beta-CD) and 4 parenteral routes (acupoint pharmacopuncture, IM/SC, IV, intra-articular) using FastSolv/BigSolDB 3D Hansen solubility thermodynamics, MRGPRX2 mast-cell anaphylactoid QSAR, and e-Hemolytic-Saponin RBC lysis safety screening.
---

# Parenteral / Pharmacopuncture Multi-Solvent Extraction, Animal Tissue/Cell Regenerative & Purified Animal Venom Safety Skill (`v5.3`)

Extends the `NP Quad-Axis` platform to non-oral **Injectable / Pharmacopuncture (`administration_route="injectable"`)** formulations across both **botanical multi-solvent extractions (`10` solvent regimes)** and **parenteral-only animal pharmacopunctures (`동물 조직·세포 재생 분획`: 녹용 `10 kDa`, 자하거 `<5 kDa`, `PDRN`, 아텔로콜라겐; `정제 동물독 펩타이드`: 스위트비베놈, 아파민, 정제사독[`Salmosin/Cobrotoxin`], 오공 `Nav1.7`, 히루딘; strict `IV` blockade for 봉독·사독·아텔로콜라겐)** while keeping the existing **Oral (`administration_route="oral"`)** model 100% intact.

## Core Design Principles

1. **Single / Multi-Herb Direct Input (No Classical Oral Decoctions)**:
   - Classical oral prescriptions (*Shanghan-Jingui* / *Donguisusebowon* Sasang formulas) are rejected in `injectable` mode; users select one or multiple raw medicinal herbs (`grams`) or custom compounds and pair them with a specific extraction solvent/process and parenteral route.
2. **Chemoinformatics Multi-Solvent Thermodynamics ([parenteral_extraction_engine.py](file:///c:/Users/설덕인/Documents/DrugTarget2/parenteral_extraction_engine.py))**:
   - **3D Hansen Solubility Sphere (`FastSolv / BigSolDB 2.0`-calibrated)**: Computes $(\delta_D, \delta_P, \delta_H)$ distance $R_a$ across 10 solvent systems including continuous `5%–99% v/v` Ethanol-Water interpolation, Chrastil Supercritical $\text{CO}_2$ (`SC-CO2`, `SC-CO2 + 10% EtOH`), `NaDES` (Choline Chloride–Lactic Acid), `n-Butanol`, `Ethyl Acetate`, `Water + 80% EtOH Precipitation` (`수침법`), and `100°C Steam Distillation` Clausius-Clapeyron azeotropic volatility.
   - **Sterile Reconstitution Gate (`0.22 μm` Filtration)**: Evaluates final vehicle solubility (`0.9% NaCl WFI` vs `HP-β-CD / Poloxamer` cosolvent) and removes insoluble macromolecules/polysaccharides.
3. **Parenteral Dual-Microenvironment Architecture (Stages 1–11)**:
   - **Stage 1–2 (`Wing A` Intravascular Systemic Circulation)**: Bypasses intestinal `TPSA` permeability barriers and gut-microbial `gusA/GH1` deglycosylation; intact water-soluble glycosides circulate directly (`F_sys = 0.62–1.00`, partial human plasma `CES1/CES2` esterase hydrolysis only) and map to curated intact-glycoside/alkaloid targets (`PARENTERAL_INTACT_CURATED_TARGETS`).
   - **Stage 3 (`Wing B` Local Interstitial Neuro-Immune Depot & Hepatic `MRP2` Biliary Axis)**: Models high-concentration local acupoint/interstitial nociceptor (`TRPV1/TRPA1`), purinergic (`ADORA2A`), microvascular (`NOS3`), and resident macrophage (`IL10/NLRP3`) signaling (`f_depot`) alongside hepatic `OATP1B1/MRP2` biliary enterohepatic feedback (`f_biliary` for `MW >= 330 Da`).
   - **Stage 8 & BioNeMo 3D Safety**: Screens human mast-cell `MRGPRX2` (`PDB: 7S8N` 3D pocket in `#tab-bionemo`) non-IgE anaphylactoid risk, `e-Hemolytic-Saponin` RBC lysis (`pHC50`), and `USP <788>` WFI precipitation stability, plus Stage 11 `"parenteral_solubility_safety"` optimization.
4. **Isomer Resolution & Equipment Tier Epistemic Guardrails**:
   - Explicitly distinguishes crude solvent fractionation / dispensary sterile filtration from `>99%` pharmaceutical single-API isolation (which requires `UHPLC-QTOF-MS/MS`, `400–600 MHz NMR`, and large-bore `DAC Prep-HPLC / Prep-SFC` to resolve co-eluting structural isomers/epimers such as `Ginsenoside Rb2 vs Rc`, `20(S) vs 20(R)-Rg3`, `Paeoniflorin vs Albiflorin`, `Wogonin vs Oroxylin A`, or `Paclitaxel vs Cephalomannine`, as well as cGMP microfluidics/high-pressure homogenization with `DLS PDI < 0.20` and `Cryo-TEM` for precision nano-liposomal parenterals).

## Standard CLI & WebApp Usage

```powershell
# Run full 10-stage + 2-track tutorial report for a Steam-Distillation Acupoint Pharmacopuncture
.venv/Scripts/python.exe generate_synergy_report.py --route injectable --herbs cinnamomi_ramulus,paeoniae_radix --extraction-method steam_distillation --parenteral-route acupoint_pharmacopuncture --n-ppi-perms 800

# Run 70% Ethanol Extraction vs n-Butanol IV Safety Audit
.venv/Scripts/python.exe generate_synergy_report.py --route injectable --herbs ginseng_radix,astragali_radix --extraction-method n_butanol --parenteral-route intravenous --n-ppi-perms 800
```
