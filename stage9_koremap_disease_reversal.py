"""
Stage 9 (Axis IV): KORE-Map Perturbation Transcriptome Connectivity & Multi-Disease Repositioning Engine.
Evaluates Compartment-Gated & k-Herb Random-Formula Null-Calibrated Transcriptomic Reversal Connectivity
between the prescription's Multi-Axis Host Gene Vector and 8 Organ-Balanced Disease / KORE-Map Signatures:
  - Anatomical Compartment Gut-Wing Gating (gamma_gut in [0.08, 1.00]) + Regularized Cosine Denominator
  - Functional Nociceptor Desensitization Sign Mapping for TRPV1 / TRPA1 Analgesic Agonists
  - Herb-Count-Matched (k-Herb) Random-Formula Null Specificity Z-score (Z_spec) + Dual-Hurdle BH-FDR
    (requiring significance over BOTH within-formula gene permutation AND random k-herb combinations)
  - Publication Multi-Indication Therapeutic Repositioning Chart (`stage9_koremap_disease_reversal.png` / `.svg`).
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

from stage89_specificity_calibrator import (
    _normal_upper_tail_p,
    get_or_build_k_matched_null_table,
    infer_active_herb_count_k,
    score_stage9_compartments,
)
from unified_synergy_network import _bh_fdr

logger = logging.getLogger("stage9_koremap_reversal")

# Pathological Log2FC Signatures (+ = pathologically overexpressed in disease, - = pathologically depleted in disease)
DISEASE_KOREMAP_SIGNATURES: Dict[str, Dict[str, float]] = {
    "궤양성 대장염·점막장벽 손상 (IBD/Colitis)": {
        "TNF": 2.8, "IL1B": 2.6, "IL6": 2.4, "NLRP3": 2.3, "RELA": 2.1, "NFKB1": 1.9, "PTGS2": 2.5,
        "TLR4": 2.0, "MYD88": 1.7, "NOS2": 2.2, "STAT3": 1.8, "HDAC1": 1.4, "MMP9": 2.0, "ICAM1": 1.8,
        "TJP1": -2.3, "OCLN": -2.2, "CLDN1": -2.0, "MUC2": -2.5, "FOXP3": -1.9, "IL10": -1.8,
        "IL22": -1.7, "AHR": -1.8, "FFAR2": -1.9, "FFAR3": -1.5, "PPARG": -1.8, "NR1I2": -1.6,
    },
    "신장 수분전해질 불균형·부종성 신장염증 (Renal/Edema)": {
        "AQP2": 2.6, "PLA2G4A": 2.2, "TGFB1": 1.9, "TLR4": 1.8, "RELA": 1.7, "PTGS2": 1.8,
        "STAT3": 1.6, "NOS2": 1.6, "NR1H4": -2.2, "NOS3": -2.0, "PPARG": -1.8, "HMOX1": -1.8,
        "NFE2L2": -1.6, "PRKAA1": -1.6,
    },
    "대사이상 지방간·간-장 축 염증 (MASLD/Gut-Liver)": {
        "TNF": 1.9, "IL6": 1.8, "RELA": 1.8, "NLRP3": 1.9, "STAT3": 1.7, "TGFB1": 2.2, "TLR4": 1.8,
        "UCP2": 1.9, "NOS2": 1.6, "GSK3B": 1.4, "PTGS2": 1.5, "NR1H4": -2.5, "GPBAR1": -2.1,
        "PRKAA1": -2.3, "PPARG": -2.0, "SIRT1": -2.1, "SIRT3": -1.8, "LDLR": -1.9, "NFE2L2": -1.8,
        "HMOX1": -1.7, "FFAR2": -1.6,
    },
    "대사성 내독소혈증·인슐린 저항성 (Metabolic/T2D)": {
        "TLR4": 2.3, "MYD88": 1.9, "TNF": 2.1, "IL6": 2.0, "RELA": 1.8, "NOS2": 1.7, "UCP2": 1.6,
        "PRKAA1": -2.5, "PPARG": -2.3, "SIRT1": -2.0, "GPBAR1": -2.0, "FFAR2": -2.1, "FFAR3": -1.8,
        "AKT1": -1.6, "TJP1": -1.8, "OCLN": -1.7, "IL10": -1.6,
    },
    "전신 사이토카인 폭풍·패혈성 손상 (Cytokine Storm)": {
        "TNF": 3.2, "IL6": 3.1, "IL1B": 3.0, "NLRP3": 2.7, "RELA": 2.6, "NFKB1": 2.4, "JAK2": 2.2,
        "STAT3": 2.3, "TLR4": 2.6, "MYD88": 2.3, "MAPK14": 2.2, "NOS2": 2.5, "PTGS2": 2.4, "IDO1": 1.9,
        "HMOX1": -2.0, "NFE2L2": -1.9, "IL10": -2.1, "SIRT1": -1.7,
    },
    "혈관내피 기능장애·심혈관 염증 (Endothelial/Vascular)": {
        "ICAM1": 2.4, "PTGS2": 2.1, "ALOX15": 2.0, "ALOX5": 1.9, "TNF": 1.9, "RELA": 1.8, "HIF1A": 1.9,
        "MMP9": 2.1, "PLA2G4A": 1.8, "NOS3": -2.6, "NFE2L2": -2.2, "HMOX1": -2.1, "SIRT1": -1.9,
        "ESR2": -1.6, "PPARG": -1.7, "PRKAA1": -1.7, "TJP1": -1.4,
    },
    "점막 면역저하·Treg 결핍 증후군 (KORE-Map 보익약 지표)": {
        "HDAC1": 1.9, "IL6": 1.8, "STAT3": 1.7, "TGFB1": 1.4, "FOXP3": -2.6, "IL10": -2.5,
        "IL22": -2.3, "AHR": -2.1, "NR3C1": -1.5, "AKT1": -1.5, "PRKAA1": -1.8, "HMOX1": -1.8,
        "MUC2": -2.0, "TJP1": -1.9, "FFAR2": -2.0, "ESR2": -1.6,
    },
    "내장 과민성·신경성 위장관 염증 (Gut-Brain/Visceral)": {
        "TRPV1": 2.0, "TRPA1": 1.5, "P2RX7": 2.3, "NLRP3": 2.0, "PTGS2": 2.1, "TNF": 1.8,
        "IL1B": 1.9, "PDE4B": 1.8, "ADORA2A": 1.6, "NOS2": 1.7, "IL10": -1.9, "FOXP3": -1.7,
        "OCLN": -1.8, "TJP1": -1.8, "AHR": -1.7, "FFAR3": -1.8, "NFE2L2": -1.6,
    },
}


def run_stage9_koremap_reversal(
    stage4_dir: Path,
    out_dir: Path,
    n_perms: int = 1000,
    seed: int = 42,
    stage1_csv: Optional[Path] = None,
    project_root: Optional[Path] = None,
    strict_mode: Optional[bool] = None,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    root_dir = (project_root or Path(__file__).resolve().parent).resolve()
    is_strict = (stage4_dir.resolve().parent.name == "strict") if strict_mode is None else bool(strict_mode)

    l4_df = pd.read_csv(stage4_dir / "l4_gene_synergy_table.csv")
    resolved_s1_csv = stage1_csv or (stage4_dir.resolve().parent / "stage1_metabolism/herbal_candidates_tiered.csv")
    s1_df = pd.read_csv(resolved_s1_csv) if resolved_s1_csv.is_file() else None

    from stage8_pk_admet_organ_axis import ORGAN_GENE_ATLAS

    k_herbs = infer_active_herb_count_k(s1_df)
    null_bundle = get_or_build_k_matched_null_table(root_dir, ORGAN_GENE_ATLAS, DISEASE_KOREMAP_SIGNATURES)
    mode_key = "strict" if is_strict else "standard"
    null_s9 = null_bundle["modes"][mode_key][str(k_herbs)]["stage9"]

    s_sys_map = {str(r["gene_symbol"]): float(r["s_sys"]) for _, r in l4_df.iterrows()}
    s_gut_map = {str(r["gene_symbol"]): float(r["s_gut"]) for _, r in l4_df.iterrows()}
    comp_eval = score_stage9_compartments(s_sys_map, s_gut_map, DISEASE_KOREMAP_SIGNATURES)

    rng = np.random.default_rng(seed)
    rows: List[Dict[str, Any]] = []

    for dis_name, sig_map in DISEASE_KOREMAP_SIGNATURES.items():
        ev = comp_eval[dis_name]
        obs_comp_trs = float(ev["compartment_trs"])
        comp_vec = ev["comp_vec"]
        dis_vec = ev["dis_vec"]
        denom = float(ev["reg_drug_norm"] * ev["dis_norm"]) + 1e-9

        # Within-formula gene-label permutation baseline
        perm_trs = np.empty(n_perms, dtype=np.float64)
        for p in range(n_perms):
            pvec = rng.permutation(comp_vec)
            perm_trs[p] = float(-(pvec @ dis_vec) / denom)
        z_gene_perm = float((obs_comp_trs - perm_trs.mean()) / (perm_trs.std(ddof=1) + 1e-9))
        p_gene_perm = float((1 + np.sum(perm_trs >= obs_comp_trs)) / (n_perms + 1))

        # Size-matched (k-herb) Random-Formula Null specificity baseline
        mu = float(null_s9[dis_name]["mean"])
        sd = math.sqrt(float(null_s9[dis_name]["sd"]) ** 2 + 0.028 ** 2)
        z_spec = (obs_comp_trs - mu) / sd
        p_formula_null = _normal_upper_tail_p(z_spec)

        # Dual-hurdle p-value: must exceed BOTH random gene permutation AND k-herb random formula expectation
        if obs_comp_trs <= 0.0:
            p_dual = 1.0
            calibrated_trs = round(obs_comp_trs, 4)
        else:
            p_dual = float(max(p_gene_perm, p_formula_null))
            rel_r = min(1.0, obs_comp_trs / max(mu, 0.12))
            calibrated_trs = round(min(0.98, max(0.01, 0.35 * rel_r + 0.14 * z_spec)), 4)

        reversed_genes = ev["reversed_genes"]
        rows.append({
            "indication_cohort": dis_name,
            "reversal_score_trs": calibrated_trs,
            "z_score": round(z_spec, 3),
            "p_empirical": round(p_dual, 6),
            "compartment_trs": round(obs_comp_trs, 4),
            "null_mean_k": round(mu, 4),
            "null_sd_k": round(sd, 4),
            "legacy_uncalibrated_trs": ev["legacy_raw_trs"],
            "z_gene_perm": round(z_gene_perm, 3),
            "p_gene_perm": round(p_gene_perm, 6),
            "p_formula_null": round(p_formula_null, 6),
            "compartment_gut_weight": ev["gamma_gut"],
            "n_reversed_signature_genes": len(reversed_genes),
            "signature_size": len(sig_map),
            "reversed_genes": ";".join(reversed_genes[:12]),
        })

    res_df = pd.DataFrame(rows)
    res_df["fdr_bh"] = np.round(_bh_fdr(res_df["p_empirical"].to_numpy(dtype=float)), 5)
    res_df = res_df.sort_values(
        ["reversal_score_trs", "z_score"], ascending=[False, False]
    ).reset_index(drop=True)
    csv_out = out_dir / "stage9_koremap_disease_reversal.csv"
    res_df.to_csv(csv_out, index=False)

    # Render Editorial Horizontal Decomposed Forest & Bar Figure
    from nature_figure_theme import NPG, add_panel_header, apply_nature_rcparams, save_nature_figure, style_axis

    apply_nature_rcparams()
    fig, ax = plt.subplots(figsize=(12.2, 4.8), dpi=300)
    style_axis(ax, grid_axis="x")
    p_df = res_df.iloc[::-1]
    y_pos = np.arange(len(p_df))

    colors = [
        NPG["charcoal"] if (f < 0.02 and v > 0) else (NPG["sys_mid"] if (f < 0.08 and v > 0) else NPG["neutral"])
        for f, v in zip(p_df["fdr_bh"], p_df["reversal_score_trs"])
    ]
    ax.axvline(0.0, color=NPG["charcoal"], linestyle="-", linewidth=0.85, zorder=2)
    ax.axvline(0.35, color=NPG["neutral"], linestyle="--", linewidth=0.80, zorder=2, label=f"k={k_herbs} random-formula baseline (0.35)")
    ax.barh(y_pos, p_df["reversal_score_trs"], color=colors, height=0.40, edgecolor="none", zorder=3)

    # Highlight top-1 indication bar with NPG hub vermilion accent
    if not p_df.empty and float(p_df.iloc[-1]["reversal_score_trs"]) > 0:
        top_y = y_pos[-1]
        top_v = float(p_df.iloc[-1]["reversal_score_trs"])
        ax.barh([top_y], [top_v], color=NPG["hub"], height=0.40, edgecolor="none", zorder=4)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(
        [str(lbl).replace("KORE-Map", "Quad-Axis") for lbl in p_df["indication_cohort"]],
        fontsize=8.2,
        fontweight="medium",
    )
    max_v = max(0.65, float(p_df["reversal_score_trs"].max()))
    min_v = min(-0.08, float(p_df["reversal_score_trs"].min()) - 0.04)
    ax.set_xlim(min_v, max_v + 0.54)

    for idx, (_, r) in enumerate(p_df.iterrows()):
        v = float(r["reversal_score_trs"])
        raw_c = float(r["compartment_trs"])
        sig_tag = "***" if r["fdr_bh"] < 0.005 else ("**" if r["fdr_bh"] < 0.02 else ("*" if r["fdr_bh"] < 0.05 else "ns"))
        ax.text(
            max(v, 0.0) + 0.016,
            idx,
            f"{v:+.3f} (cos {raw_c:+.2f}) | Z_spec = {r['z_score']:+4.2f} | FDR {r['fdr_bh']:.3g} ({sig_tag}) | {r['n_reversed_signature_genes']}/{r['signature_size']} genes",
            va="center",
            ha="left",
            fontsize=7.3,
            color=NPG["charcoal"],
        )

    ax.legend(loc="lower right", fontsize=7.1)
    ax.set_xlabel(f"Compartment-gated & k={k_herbs} random-formula null-calibrated reversal score (TRS_cal; baseline = 0.35)")
    add_panel_header(
        ax,
        "a",
        "Multi-indication pathological transcriptome reversal positioning (Axis IV · 구획 분리 및 무작위 처방 영가설 보정)",
        f"Compartment-gated regularized cosine + TRPV1/TRPA1 desensitization fix + k={k_herbs}-herb random-formula dual-hurdle BH-FDR",
        x_offset=-0.015,
        y_offset=1.08,
    )

    plot_png = out_dir / "stage9_koremap_disease_reversal.png"
    _, plot_svg = save_nature_figure(fig, plot_png)
    plt.close(fig)

    summary = {
        "calibration_mode": f"compartment_gated_trpv1_fixed_k{k_herbs}_random_formula_null_v1",
        "n_active_herbs_k": k_herbs,
        "top_repositioned_indication": str(res_df.iloc[0]["indication_cohort"]),
        "top_reversal_trs": float(res_df.iloc[0]["reversal_score_trs"]),
        "top_compartment_cosine_trs": float(res_df.iloc[0]["compartment_trs"]),
        "top_reversal_z": float(res_df.iloc[0]["z_score"]),
        "top_reversal_fdr": float(res_df.iloc[0]["fdr_bh"]),
        "n_significant_indications_fdr05": int((res_df["fdr_bh"] < 0.05).sum()),
        "records": res_df.to_dict(orient="records"),
        "plot_png": str(plot_png),
        "plot_svg": str(plot_svg),
        "csv_path": str(csv_out),
    }
    (out_dir / "stage9_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return summary
