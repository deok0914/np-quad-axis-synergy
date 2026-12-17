"""
Stage 8 (Axis III): Hepatic ADMET, Herb-Herb Pharmacokinetic Bioenhancer Synergy, Safety & 6-Organ Tropism Engine.
Expands the platform beyond Dual-Axis (Systemic PD + Gut Microbiome) to Axis III:
  1. Supramolecular & PK Bioenhancement Index (배오·좌사약 약동학 상수작용):
     - Saponin/Triterpene Micellar Solubilization (boosting lipophilic aglycone dissolution)
     - P-gp (`ABCB1`) / `CYP3A4` / `UGT1A1` Efflux & First-Pass Metabolic Shielding
     - Alkaloid-Glucuronide Co-Assembly Index (e.g., Berberine-Baicalin self-assembled nanoparticles)
  2. Structural ADMET & Toxicology Screening (RDKit Brenk Toxicophores, PAINS, Lipophilic hERG Liability,
     CNS MPO BBB Penetrance Screening)
  3. Compartment-Gated & k-Herb Random-Formula Null-Calibrated 6-Organ Tissue Tropism Profile (귀경[歸經] 특이도 정량 매핑:
     Colon Mucosal Barrier, Kidney/Renal Fluid, Liver/Hepatobiliary, Mucosal/Innate Immune,
     Vascular Endothelium, Brain/Neuro-Vagal).
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any, Dict, List, Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Malgun Gothic", "Apple SD Gothic Neo", "AppleGothic", "NanumGothic", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import FilterCatalog

from stage89_specificity_calibrator import (
    _normal_upper_tail_p,
    compute_pk_organ_factors,
    get_or_build_k_matched_null_table,
    infer_active_herb_count_k,
    score_stage8_compartments,
)

logger = logging.getLogger("stage8_pk_admet_organ")

_BRENK_PARAMS = FilterCatalog.FilterCatalogParams()
_BRENK_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
_BRENK_CAT = FilterCatalog.FilterCatalog(_BRENK_PARAMS)

# Curated physiological 6-organ-system expression & functional enrichment map (현대화 6대 장기 귀경 매핑)
ORGAN_GENE_ATLAS: Dict[str, List[str]] = {
    "Colon_Mucosal_Barrier (대장·점막장벽)": [
        "TJP1", "OCLN", "CLDN1", "MUC2", "FFAR2", "FFAR3", "IL22", "AHR", "NR1I2", "NOD2", "PTGS2", "TLR4",
    ],
    "Kidney_Renal_Fluid (신장·수분전해질)": [
        "AQP2", "NR1H4", "PPARG", "NOS3", "PLA2G4A", "PRKAA1", "TJP1", "OCLN", "CLDN1", "TRPA1", "HMOX1",
    ],
    "Liver_Hepatobiliary (간·담즙대사)": [
        "NR1H4", "GPBAR1", "PPARG", "PRKAA1", "LDLR", "SIRT1", "SIRT3", "NFE2L2", "HMOX1", "UCP2", "TGFB1", "AKT1",
    ],
    "Immune_Macrophage_Treg (면역·항염)": [
        "RELA", "NFKB1", "NLRP3", "TNF", "IL6", "IL1B", "IL10", "FOXP3", "HDAC1", "STAT3", "JAK2", "MYD88", "IDO1", "MAPK14",
    ],
    "Vascular_Endothelium (심혈관·내피)": [
        "NOS3", "NOS2", "ICAM1", "HIF1A", "PIK3CG", "ALOX15", "ALOX5", "PLA2G4A", "MMP9", "ESR2", "ADORA2A",
    ],
    "Brain_Neuro_Vagal (뇌신경·자율신경)": [
        "TRPV1", "TRPA1", "ADRB2", "P2RX7", "PDE4B", "ADORA2A", "CSNK2A1", "GSK3B", "CDK9", "BCL2",
    ],
}


def run_stage8_pk_admet_organ(
    stage1_csv: Path,
    stage4_dir: Path,
    out_dir: Path,
    project_root: Optional[Path] = None,
    strict_mode: Optional[bool] = None,
    administration_route: str = "oral",
    parenteral_config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    root_dir = (project_root or Path(__file__).resolve().parent).resolve()
    is_strict = (stage4_dir.resolve().parent.name == "strict") if strict_mode is None else bool(strict_mode)
    is_injectable = str(administration_route or "oral").strip().lower() in ("injectable", "parenteral")
    pcfg: Optional[Dict[str, Any]] = None
    if is_injectable:
        from parenteral_extraction_engine import evaluate_parenteral_compound_safety, normalize_parenteral_config
        pcfg = normalize_parenteral_config(parenteral_config)

    s1_df = pd.read_csv(stage1_csv)
    l4_df = pd.read_csv(stage4_dir / "l4_gene_synergy_table.csv")

    admet_rows: List[Dict[str, Any]] = []
    n_saponin_enhancers = 0
    n_alkaloid_cations = 0
    n_flavone_glucuronides = 0
    n_pgp_cyp_modulators = 0

    for _, r in s1_df.iterrows():
        cname = str(r["compound_name"])
        smi = str(r["std_smiles"])
        mw = float(r["MW"])
        wlogp = float(r["WLOGP"])
        tpsa = float(r["TPSA"])
        pains = bool(r["PAINS_Alert"])
        mol = Chem.MolFromSmiles(smi)

        brenk_matches = 0
        has_basic_n = False
        if mol is not None:
            brenk_matches = len(_BRENK_CAT.GetMatches(mol))
            has_basic_n = any(a.GetAtomicNum() == 7 and a.GetFormalCharge() >= 0 and not a.GetIsAromatic() for a in mol.GetAtoms())

        herg_flag = bool(wlogp > 4.3 and has_basic_n and mw > 280)
        cns_mpo_like = bool(mw <= 380 and tpsa <= 76.0 and 1.0 <= wlogp <= 4.2)

        g_cls = str(r.get("glycoside_class", ""))
        if (mw >= 410 and (tpsa >= 72 or wlogp >= 3.2)) or (tpsa >= 105):
            n_saponin_enhancers += 1
        if has_basic_n or any(k in cname.lower() for k in ("berberine", "coptisine", "palmatine", "matrine", "ephedrine", "higenamine", "evodiamine")):
            n_alkaloid_cations += 1
        if tpsa >= 105 or "Glycoside" in g_cls or "Glucuronide" in g_cls or "Saccharide" in g_cls:
            n_flavone_glucuronides += 1
        if 130 <= mw <= 540 and 1.3 <= wlogp <= 5.6 and 16 <= tpsa <= 115:
            n_pgp_cyp_modulators += 1

        safety_tier = (
            "Caution_Monitor (구조경고/지용성)"
            if (pains or brenk_matches >= 2 or herg_flag)
            else ("Clean_Optimal" if brenk_matches == 0 else "Acceptable_Natural_Motif")
        )
        rec_item: Dict[str, Any] = {
            "compound_name": cname,
            "compound_tier": r["compound_tier"],
            "MW": mw,
            "WLOGP": wlogp,
            "TPSA": tpsa,
            "QED": r["QED"],
            "PAINS_Alert": pains,
            "Brenk_Alerts": brenk_matches,
            "hERG_Risk_Flag": herg_flag,
            "BBB_Penetrant_Likely": cns_mpo_like,
            "Safety_Classification": safety_tier,
        }
        if is_injectable and pcfg is not None:
            is_retained = not str(r["compound_tier"]).startswith("Excluded")
            psafe = evaluate_parenteral_compound_safety(
                smiles=smi,
                compound_name=cname,
                compound_class=str(r.get("glycoside_class", "")),
                effective_mg=float(r.get("effective_mg_g", 1.0)) if is_retained else 0.0,
                pcfg=pcfg,
            )
            rec_item["Extraction_Yield_Pct"] = float(r.get("total_parenteral_yield_pct", 100.0 if is_retained else 0.0))
            rec_item["MRGPRX2_Anaphylactoid_Risk"] = psafe["mrgprx2_anaphylactoid_risk"] if is_retained else 0.0
            rec_item["Saponin_Hemolysis_Risk"] = psafe["saponin_hemolysis_risk"] if is_retained else 0.0
            rec_item["Predicted_pHC50"] = psafe["predicted_phc50"]
            rec_item["WFI_Precipitation_Risk"] = psafe["wfi_precipitation_risk"] if is_retained else 0.0
            rec_item["Safety_Classification"] = (
                psafe["parenteral_safety_class"] if is_retained else "Filtered_Out_by_Extraction (추출·여과 배제)"
            )
        admet_rows.append(rec_item)

    admet_df = pd.DataFrame(admet_rows)
    admet_csv = out_dir / "stage8_admet_safety_table.csv"
    admet_df.to_csv(admet_csv, index=False)

    # Herb-Herb PK Bioenhancement Indices [0..1]
    n_lipophilic = int((admet_df["WLOGP"] >= 2.0).sum()) if not admet_df.empty else 0
    co_dispersion = 0.20 * min(n_lipophilic, n_flavone_glucuronides)
    solubilization_idx = round(min(0.96, 0.16 * n_saponin_enhancers + co_dispersion), 3)
    efflux_shield_idx = round(min(0.95, 0.16 * n_pgp_cyp_modulators), 3)
    supramolecular_idx = round(
        min(0.95, 0.36 * min(n_alkaloid_cations, n_flavone_glucuronides) + 0.11 * min(n_pgp_cyp_modulators, n_flavone_glucuronides)),
        3,
    )
    pk_synergy_composite = round(0.40 * solubilization_idx + 0.35 * efflux_shield_idx + 0.25 * supramolecular_idx, 4)

    # Compartment-Gated & k-Herb Random-Formula Null-Calibrated 6-Organ Tropism
    from stage9_koremap_disease_reversal import DISEASE_KOREMAP_SIGNATURES

    k_herbs = infer_active_herb_count_k(s1_df)
    null_bundle = get_or_build_k_matched_null_table(root_dir, ORGAN_GENE_ATLAS, DISEASE_KOREMAP_SIGNATURES)
    mode_key = "strict" if is_strict else "standard"
    null_s8 = null_bundle["modes"][mode_key][str(k_herbs)]["stage8"]

    gene_sys = {str(r["gene_symbol"]): float(r["p_sys"]) for _, r in l4_df.iterrows()}
    gene_gut = {str(r["gene_symbol"]): float(r["p_gut"]) for _, r in l4_df.iterrows()}
    pk_factors = compute_pk_organ_factors(s1_df, admet_df, pk_synergy_composite, efflux_shield_idx, supramolecular_idx)
    if is_injectable and pcfg is not None:
        # Parenteral delivery bypasses GI lumen and directly perfuses vascular, immune, neuromuscular/CNS (if BBB+), renal & hepatic beds
        active_admet = admet_df[~admet_df["compound_tier"].astype(str).str.startswith("Excluded")]
        f_bbb_inj = float(active_admet["BBB_Penetrant_Likely"].astype(bool).mean()) if not active_admet.empty else 0.0
        f_sys_val = float(pcfg["f_sys"])
        pk_factors = {
            "Colon_Mucosal_Barrier (대장·점막장벽)": round(0.74 + 0.35 * float(pcfg["f_biliary"]), 4),
            "Immune_Macrophage_Treg (면역·항염)": round(0.96 + 0.16 * f_sys_val + 0.08 * float(pcfg["f_depot"]), 4),
            "Liver_Hepatobiliary (간·담즙대사)": round(0.92 + 0.16 * f_sys_val + 0.12 * float(pcfg["f_biliary"]), 4),
            "Kidney_Renal_Fluid (신장·수분전해질)": round(0.92 + 0.18 * f_sys_val, 4),
            "Vascular_Endothelium (심혈관·내피)": round(0.96 + 0.22 * f_sys_val, 4),
            "Brain_Neuro_Vagal (뇌신경·자율신경)": round(0.76 + 0.56 * f_bbb_inj + 0.10 * float(pcfg["f_depot"]), 4),
        }
    comp_eval = score_stage8_compartments(gene_sys, gene_gut, ORGAN_GENE_ATLAS, pk_factors)

    tropism_rows: List[Dict[str, Any]] = []
    for organ_name, ogenes in ORGAN_GENE_ATLAS.items():
        ev = comp_eval[organ_name]
        comp_score = float(ev["compartment_score"])
        mu = float(null_s8[organ_name]["mean"])
        sd = math.sqrt(float(null_s8[organ_name]["sd"]) ** 2 + 0.032 ** 2)
        z_spec = (comp_score - mu) / sd
        p_null = _normal_upper_tail_p(z_spec) if comp_score > 1e-6 else 1.0

        # Equalized-baseline specificity-calibrated tropism index in [0, 0.99]:
        #   - Exact 0 when comp_score == 0 (zero matched targets)
        #   - Identical neutral expectation (0.4174) across all 6 organs when comp_score == mu (Z_spec == 0)
        #   - Strictly monotonic in both Z_specificity and organ relative activity ratio
        if comp_score <= 1e-6:
            calibrated_tropism = 0.0
        else:
            sig_z = 1.0 / (1.0 + math.exp(-0.90 * z_spec))
            rel_act = 1.0 - math.exp(-1.80 * (comp_score / max(mu, 0.08)))
            calibrated_tropism = round(min(0.99, max(0.01, sig_z * rel_act)), 4)

        tropism_rows.append({
            "organ_system": organ_name,
            "n_matched_targets": len(ev["matched"]),
            "organ_panel_size": len(ogenes),
            "tropism_score": calibrated_tropism,
            "z_specificity": round(z_spec, 3),
            "p_formula_null": round(p_null, 5),
            "compartment_raw_score": round(comp_score, 4),
            "null_mean_k": round(mu, 4),
            "null_sd_k": round(sd, 4),
            "legacy_uncalibrated_score": ev["legacy_raw_tropism"],
            "compartment_gut_weight": ev["gamma_gut"],
            "pk_organ_factor": ev["phi_pk"],
            "systemic_share": ev["systemic_share"],
            "gut_share": ev["gut_share"],
            "convergent_density": ev["convergent_density"],
            "key_genes": ";".join(ev["matched"][:8]),
        })

    trop_df = pd.DataFrame(tropism_rows).sort_values(
        ["tropism_score", "z_specificity"], ascending=[False, False]
    ).reset_index(drop=True)
    trop_csv = out_dir / "stage8_organ_tropism.csv"
    trop_df.to_csv(trop_csv, index=False)

    # Render Editorial Decomposed Figure
    from nature_figure_theme import NPG, add_panel_header, apply_nature_rcparams, save_nature_figure, style_axis

    apply_nature_rcparams()
    fig = plt.figure(figsize=(14.4, 4.8), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.22, 0.94], wspace=0.30)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    style_axis(ax0, grid_axis="x")
    t_plot = trop_df.iloc[::-1]
    y_idx = np.arange(len(t_plot))
    ax0.axvline(0.4174, color=NPG["neutral"], linestyle="--", linewidth=0.8, zorder=1, label=f"k={k_herbs} random-formula baseline")
    ax0.barh(y_idx + 0.21, t_plot["systemic_share"], color=NPG["sys_mid"], height=0.18, label="PK/BBB-coupled systemic share")
    ax0.barh(y_idx + 0.01, t_plot["gut_share"], color=NPG["gut"], height=0.18, label="Compartment-gated gut share")
    ax0.barh(y_idx - 0.20, t_plot["tropism_score"], color=NPG["charcoal"], height=0.20, label="Specificity-calibrated tropism")
    for idx, (_, r) in enumerate(t_plot.iterrows()):
        v = float(r["tropism_score"])
        z_v = float(r["z_specificity"])
        ax0.text(
            v + 0.022, idx - 0.20,
            f"{v:.3f} (Z={z_v:+.2f})",
            va="center", ha="left", fontsize=7.3, fontweight="semibold", color=NPG["charcoal"],
        )
    ax0.set_yticks(y_idx)
    ax0.set_yticklabels(t_plot["organ_system"], fontsize=8.1, fontweight="medium")
    ax0.set_xlim(0, 1.28)
    ax0.set_xlabel(f"Compartment-gated & k={k_herbs} random-formula null-calibrated tropism [0 – 1]")
    ax0.legend(loc="lower right", fontsize=7.0)
    add_panel_header(
        ax0, "a", "6-organ physiological tropism decomposition (구획 분리 · 영가설 보정 현대화 귀경)",
        f"Couples PK/BBB bioavailability, gut compartment attenuation, and k={k_herbs}-herb random-formula specificity Z",
        y_offset=1.09,
    )

    style_axis(ax1, grid_axis="x")
    parenteral_safety_summary: Optional[Dict[str, Any]] = None
    if is_injectable and pcfg is not None:
        act_admet = admet_df[~admet_df["compound_tier"].astype(str).str.startswith("Excluded")].copy()
        if act_admet.empty:
            act_admet = admet_df.copy()
        max_mrg = float(act_admet["MRGPRX2_Anaphylactoid_Risk"].max()) if "MRGPRX2_Anaphylactoid_Risk" in act_admet else 0.0
        max_mrg_comp = (
            str(act_admet.loc[act_admet["MRGPRX2_Anaphylactoid_Risk"].idxmax(), "compound_name"])
            if (not act_admet.empty and "MRGPRX2_Anaphylactoid_Risk" in act_admet and max_mrg > 0)
            else "-"
        )
        max_hem = float(act_admet["Saponin_Hemolysis_Risk"].max()) if "Saponin_Hemolysis_Risk" in act_admet else 0.0
        max_hem_comp = (
            str(act_admet.loc[act_admet["Saponin_Hemolysis_Risk"].idxmax(), "compound_name"])
            if (not act_admet.empty and "Saponin_Hemolysis_Risk" in act_admet and max_hem > 0)
            else "-"
        )
        mean_precip = float(act_admet["WFI_Precipitation_Risk"].mean()) if "WFI_Precipitation_Risk" in act_admet else 0.0
        clean_frac = float(
            (~act_admet["Safety_Classification"].astype(str).str.startswith("Parenteral_High_Caution")).mean()
        ) if not act_admet.empty else 1.0
        mrg_safety_idx = round(max(0.02, 1.0 - max_mrg), 3)
        hemo_safety_idx = round(max(0.02, 1.0 - max_hem), 3)
        wfi_stability_idx = round(max(0.02, 1.0 - mean_precip), 3)
        parenteral_verdict = (
            "Grade A · 주사·약침 적격 (Clean Parenteral Profile)"
            if min(mrg_safety_idx, hemo_safety_idx, wfi_stability_idx) >= 0.72
            else (
                "Grade B · 경혈·근육 약침 적격 / 정맥(IV) 완속 주의"
                if min(mrg_safety_idx, hemo_safety_idx) >= 0.48
                else "Grade C · 고위험 (사포닌 용혈/MRGPRX2 탈과립 정제·Stage 11 유도화 권고)"
            )
        )
        parenteral_safety_summary = {
            "extraction_label_ko": pcfg["extraction_label_ko"],
            "route_label_ko": pcfg["route_label_ko"],
            "vehicle_label_ko": pcfg["vehicle_label_ko"],
            "max_mrgprx2_anaphylactoid_risk": round(max_mrg, 3),
            "max_mrgprx2_compound": max_mrg_comp,
            "max_saponin_hemolysis_risk": round(max_hem, 3),
            "max_hemolysis_compound": max_hem_comp,
            "wfi_reconstitution_stability": wfi_stability_idx,
            "mrgprx2_safety_index": mrg_safety_idx,
            "non_hemolytic_safety_index": hemo_safety_idx,
            "parenteral_verdict": parenteral_verdict,
        }
        pk_items = [
            ("MRGPRX2 non-allergy\n(비만세포 비탈과립 안전도)", mrg_safety_idx, NPG["gut"]),
            ("Non-hemolytic RBC safety\n(무용혈 적혈구 막 안전도)", hemo_safety_idx, NPG["sys_mid"]),
            ("0.22μm WFI stability\n(주사용수 재용해 무침전)", wfi_stability_idx, NPG["hub"]),
            ("Parenteral clean ratio\n(추출분획 안전 성분비)", round(clean_frac, 3), NPG["charcoal"]),
        ]
    else:
        clean_frac = float((admet_df["Safety_Classification"] != "Caution_Monitor (구조경고/지용성)").mean()) if not admet_df.empty else 1.0
        pk_items = [
            ("Clean ADMET safety\n(무경고 안전 성분비)", round(clean_frac, 3), NPG["gut"]),
            ("Supramolecular pairing\n(초분자·수소결합 공조립)", supramolecular_idx, NPG["hub"]),
            ("P-gp / CYP efflux shield\n(초회통과·수송체 보조)", efflux_shield_idx, NPG["sys_mid"]),
            ("Amphiphilic solubilization\n(양친매성 미셀·다당 가용화)", solubilization_idx, NPG["charcoal"]),
        ]
    y_pk = np.arange(len(pk_items))
    pk_vals = [x[1] for x in pk_items]
    pk_cols = [x[2] for x in pk_items]
    ax1.barh(y_pk, pk_vals, height=0.34, color=pk_cols, edgecolor="none", zorder=3)
    for idx, v in enumerate(pk_vals):
        ax1.text(v + 0.025, idx, f"{v:.3f}", va="center", ha="left", fontsize=7.8, fontweight="semibold", color=NPG["charcoal"])
    ax1.set_yticks(y_pk)
    ax1.set_yticklabels([x[0] for x in pk_items], fontsize=8.0, fontweight="medium")
    ax1.set_xlim(0, 1.16)
    ax1.set_xlabel("Normalized pharmacokinetic & safety index [0 – 1]")
    if is_injectable and parenteral_safety_summary is not None:
        add_panel_header(
            ax1, "b", "Parenteral AI safety & reconstitution audit (주사·약침 안전성)",
            f"MRGPRX2 max={parenteral_safety_summary['max_mrgprx2_anaphylactoid_risk']:.2f} · Hemolysis max={parenteral_safety_summary['max_saponin_hemolysis_risk']:.2f}",
            y_offset=1.09,
        )
    else:
        add_panel_header(
            ax1, "b", "Herb-herb PK bioenhancement & ADMET safety",
            f"Composite PK synergy index = {pk_synergy_composite:.3f} · BBB-penetrant candidates = {int(admet_df['BBB_Penetrant_Likely'].sum()) if not admet_df.empty else 0}",
            y_offset=1.09,
        )

    plot_png = out_dir / "stage8_pk_admet_tropism.png"
    _, plot_svg = save_nature_figure(fig, plot_png)
    plt.close(fig)

    summary = {
        "calibration_mode": f"compartment_gated_pk_coupled_k{k_herbs}_random_formula_null_v1",
        "administration_route": "injectable" if is_injectable else "oral",
        "n_active_herbs_k": k_herbs,
        "pk_synergy_composite": pk_synergy_composite,
        "micellar_solubilization_index": solubilization_idx,
        "pgp_cyp_shielding_index": efflux_shield_idx,
        "supramolecular_coassembly_index": supramolecular_idx,
        "clean_admet_fraction": round(clean_frac, 4),
        "parenteral_safety_summary": parenteral_safety_summary,
        "n_bbb_penetrant_candidates": int(admet_df["BBB_Penetrant_Likely"].sum()) if not admet_df.empty else 0,
        "top_organ_tropism": str(trop_df.iloc[0]["organ_system"]) if not trop_df.empty else "",
        "top_organ_score": float(trop_df.iloc[0]["tropism_score"]) if not trop_df.empty else 0.0,
        "top_organ_z_specificity": float(trop_df.iloc[0]["z_specificity"]) if not trop_df.empty else 0.0,
        "organ_tropism_records": trop_df.to_dict(orient="records"),
        "plot_png": str(plot_png),
        "plot_svg": str(plot_svg),
        "admet_csv": str(admet_csv),
    }
    (out_dir / "stage8_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary
