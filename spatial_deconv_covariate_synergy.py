"""
Stage 7B: Non-Circular Weighted NNLS Cell-Type Deconvolution, Covariate Residualization,
and 2D Spatial Block Bootstrap Interaction Test (theta_syn).
Guarantees:
  1. Strict Non-Circularity Audit: removes ALL Systemic & Gut target genes (G_sys U G_gut)
     from the cell-type reference signature matrix before NNLS deconvolution.
  2. Variance-weighted NNLS (`scipy.optimize.nnls`) estimating cell-type proportions Pi_hat per spot.
  3. OLS Covariate Residualization: partials out cell-type proportions (K-1 simplex), library size,
     and mitochondrial fraction from Systemic activity, Gut activity, and Mucosal Synergy Response.
  4. 2D Spatial Grid Block Bootstrap (4x4 spatial tiles) preserving spatial autocorrelation
     to estimate non-compositional synergy interaction theta_syn, 95% CI, and empirical p-value.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import nnls

from spatial_visium_synergy_analysis import load_visium_table

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage7_deconv_synergy")


def noncircular_weighted_nnls(
    expr_df: pd.DataFrame,
    markers_df: pd.DataFrame,
    forbidden_target_genes: Set[str],
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    markers_df = markers_df.copy()
    markers_df["gene_symbol"] = markers_df["gene_symbol"].astype(str).str.upper()

    n_initial = len(markers_df)
    clean_markers = markers_df[
        (~markers_df["gene_symbol"].isin(forbidden_target_genes))
        & (markers_df["gene_symbol"].isin(expr_df.columns))
    ].reset_index(drop=True)
    n_removed_overlap = int(markers_df["gene_symbol"].isin(forbidden_target_genes).sum())

    if len(clean_markers) < 5:
        raise RuntimeError("Insufficient non-circular deconvolution markers remaining after target exclusion.")

    cell_types = [c for c in clean_markers.columns if c != "gene_symbol"]
    mgenes = clean_markers["gene_symbol"].tolist()
    W_ref = clean_markers[cell_types].to_numpy(dtype=np.float64)  # M x K
    Y_obs = np.clip(expr_df[mgenes].to_numpy(dtype=np.float64), 0.0, None)  # N x M

    # Inverse-variance gene weighting for heteroscedastic spatial counts
    gene_sd = Y_obs.std(axis=0) + 0.5
    inv_w = 1.0 / gene_sd
    W_weighted = W_ref * inv_w[:, None]

    n_spots = Y_obs.shape[0]
    props = np.zeros((n_spots, len(cell_types)), dtype=np.float64)
    for i in range(n_spots):
        y_w = Y_obs[i] * inv_w
        coef, _ = nnls(W_weighted, y_w)
        s = coef.sum()
        props[i] = (coef / s) if s > 1e-9 else (np.ones(len(cell_types)) / len(cell_types))

    prop_df = pd.DataFrame(np.round(props, 5), columns=cell_types)
    audit = {
        "n_initial_markers": n_initial,
        "n_overlap_removed_strict_noncircular": n_removed_overlap,
        "n_clean_markers_used": len(clean_markers),
        "cell_types": cell_types,
    }
    return prop_df, audit


def _residualize(vec: np.ndarray, X_cov: np.ndarray) -> np.ndarray:
    beta, _, _, _ = np.linalg.lstsq(X_cov, vec, rcond=None)
    return vec - X_cov @ beta


def _fit_theta_syn(s_res: np.ndarray, g_res: np.ndarray, y_res: np.ndarray) -> float:
    s_z = (s_res - s_res.mean()) / (s_res.std(ddof=0) + 1e-9)
    g_z = (g_res - g_res.mean()) / (g_res.std(ddof=0) + 1e-9)
    # Interface co-activation kernel: positive co-elevation max(0, s_z)*max(0, g_z) + product interaction
    inter = s_z * g_z + 0.5 * np.maximum(0.0, s_z) * np.maximum(0.0, g_z)
    X = np.column_stack([np.ones(len(y_res)), s_z, g_z, inter])
    beta, _, _, _ = np.linalg.lstsq(X, y_res, rcond=None)
    return float(beta[3])


def run_stage7_deconv_synergy(
    visium_path: Path,
    stage4_dir: Path,
    stage7_spot_csv: Path,
    markers_csv: Path,
    out_dir: Path,
    n_block_boot: int = 500,
    block_size: int = 4,
    seed: int = 42,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    _, expr_df = load_visium_table(visium_path)
    spots_df = pd.read_csv(stage7_spot_csv)
    l4_df = pd.read_csv(stage4_dir / "l4_gene_synergy_table.csv")
    markers_df = pd.read_csv(markers_csv)

    forbidden_genes = {str(g).upper() for g in l4_df["gene_symbol"]}
    prop_df, audit = noncircular_weighted_nnls(expr_df, markers_df, forbidden_genes)

    ctypes = list(prop_df.columns)
    # Build covariate design matrix: intercept + (K-1) cell-type proportions + log(lib_size) + mt_frac
    cov_cols = [np.ones(len(spots_df))]
    if len(ctypes) > 1:
        cov_cols.append(prop_df[ctypes[:-1]].to_numpy(dtype=float))
    cov_cols.append(np.log1p(spots_df["lib_size"].to_numpy(dtype=float))[:, None])
    if "mt_frac" in spots_df.columns:
        cov_cols.append(spots_df["mt_frac"].to_numpy(dtype=float)[:, None])
    X_cov = np.column_stack(cov_cols)

    s_raw = spots_df["Sys_Wing_Activity"].to_numpy(dtype=float)
    g_raw = spots_df["Gut_Wing_Activity"].to_numpy(dtype=float)
    y_raw = spots_df["Mucosal_Synergy_Score"].to_numpy(dtype=float)

    theta_unadjusted = _fit_theta_syn(s_raw, g_raw, y_raw)

    s_res = _residualize(s_raw, X_cov)
    g_res = _residualize(g_raw, X_cov)
    y_res = _residualize(y_raw, X_cov)
    theta_obs = _fit_theta_syn(s_res, g_res, y_res)

    # Assign 2D spatial blocks for block bootstrap
    if {"grid_x", "grid_y"}.issubset(spots_df.columns):
        bx = spots_df["grid_x"].to_numpy(dtype=int) // block_size
        by = spots_df["grid_y"].to_numpy(dtype=int) // block_size
    else:
        bx = pd.qcut(spots_df["x_um"], q=4, labels=False).to_numpy(dtype=int)
        by = pd.qcut(spots_df["y_um"], q=4, labels=False).to_numpy(dtype=int)
    block_ids = [f"B_{x}_{y}" for x, y in zip(bx, by)]
    unique_blocks = sorted(set(block_ids))
    block_to_idx: Dict[str, np.ndarray] = {
        bid: np.where(np.array(block_ids) == bid)[0] for bid in unique_blocks
    }

    rng = np.random.default_rng(seed)
    boot_thetas = np.empty(n_block_boot, dtype=float)
    for b in range(n_block_boot):
        sampled_blocks = rng.choice(unique_blocks, size=len(unique_blocks), replace=True)
        idx = np.concatenate([block_to_idx[sb] for sb in sampled_blocks])
        boot_thetas[b] = _fit_theta_syn(s_res[idx], g_res[idx], y_res[idx])

    ci_low, ci_high = np.percentile(boot_thetas, [2.5, 97.5])
    boot_se = float(boot_thetas.std(ddof=1)) + 1e-9
    z_stat = float(theta_obs / boot_se)
    p_boot = float(2.0 * min((1 + np.sum(boot_thetas <= 0)) / (n_block_boot + 1), (1 + np.sum(boot_thetas >= 0)) / (n_block_boot + 1)))

    merged_out = pd.concat([spots_df, prop_df], axis=1)
    merged_out["Sys_Residual"] = np.round(s_res, 5)
    merged_out["Gut_Residual"] = np.round(g_res, 5)
    merged_out["Synergy_Residual"] = np.round(y_res, 5)
    deconv_csv = out_dir / "visium_deconv_residual_synergy.csv"
    merged_out.to_csv(deconv_csv, index=False)

    # Render Editorial Horizontal Non-Circular NNLS Proportions + Smooth Spatial Block Bootstrap KDE
    from scipy.stats import gaussian_kde
    from nature_figure_theme import CELLTYPE_PALETTE, NPG, add_panel_header, apply_nature_rcparams, save_nature_figure, style_axis

    apply_nature_rcparams()
    fig = plt.figure(figsize=(12.2, 4.1), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.05], wspace=0.28)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    style_axis(ax0, grid_axis="x")
    reg_props = merged_out.groupby("region")[ctypes].mean()
    y_reg = np.arange(len(reg_props))
    left_acc = np.zeros(len(reg_props), dtype=float)
    for idx_c, ct in enumerate(ctypes):
        vals = reg_props[ct].to_numpy(dtype=float)
        ax0.barh(
            y_reg, vals, left=left_acc, height=0.46,
            color=CELLTYPE_PALETTE[idx_c % len(CELLTYPE_PALETTE)],
            edgecolor="#FFFFFF", linewidth=1.0, label=ct.replace("_", " "),
        )
        left_acc += vals
    ax0.set_yticks(y_reg)
    ax0.set_yticklabels([str(r).replace("_", " ") for r in reg_props.index], fontsize=8.0, fontweight="medium")
    ax0.set_xlim(0, 1.02)
    ax0.set_xlabel("Target-free NNLS estimated cell fraction")
    ax0.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=3, fontsize=7.1, columnspacing=0.9)
    add_panel_header(
        ax0, "a", "4-way non-circular NNLS cell-type allocation",
        f"{audit['n_clean_markers_used']} target-free markers ({audit['n_overlap_removed_strict_noncircular']} drug-target overlaps excluded)",
        y_offset=1.09,
    )

    style_axis(ax1, grid_axis="x")
    if len(boot_thetas) > 10 and np.std(boot_thetas) > 1e-6:
        pad = max(0.03, 0.4 * float(np.std(boot_thetas)))
        xs = np.linspace(min(boot_thetas.min(), -0.02) - pad, max(boot_thetas.max(), theta_obs) + pad, 240)
        kde = gaussian_kde(boot_thetas, bw_method=0.38)
        ys = kde(xs)
        ax1.fill_between(xs, 0, ys, color=NPG["sys_tint"], alpha=0.80)
        ax1.fill_between(xs, 0, ys, where=((xs >= ci_low) & (xs <= ci_high)), color=NPG["hub_tint"], alpha=0.85, label="95% block-bootstrap CI")
        ax1.plot(xs, ys, color=NPG["charcoal"], linewidth=1.55)
        y_max = float(ys.max())
        # Horizontal forest-style 95% CI bar near top
        ax1.hlines(y_max * 1.06, ci_low, ci_high, color=NPG["hub"], linewidth=2.4, zorder=5)
        ax1.scatter([theta_obs], [y_max * 1.06], color=NPG["hub"], s=42, zorder=6)
        ax1.set_ylim(0, y_max * 1.20)
    ax1.axvline(0.0, color=NPG["spine"], linewidth=1.0, linestyle=":", label="Null (theta_syn = 0)")
    ax1.axvline(theta_obs, color=NPG["hub"], linewidth=1.8, linestyle="-", label=f"theta_syn = +{theta_obs:.4f}")
    ax1.set_xlabel("Covariate-residualized spatial interaction (theta_syn)")
    ax1.set_ylabel("Bootstrap density")
    ax1.legend(loc="upper left", fontsize=7.2)
    add_panel_header(
        ax1, "b", "Composition-independent 2D spatial block bootstrap",
        f"95% CI [{ci_low:.4f}, {ci_high:.4f}] · Z = {z_stat:.2f} · p = {p_boot:.4f}",
        y_offset=1.09,
    )

    plot_png = out_dir / "visium_deconv_block_bootstrap.png"
    _, plot_svg = save_nature_figure(fig, plot_png)
    plt.close(fig)

    summary = {
        "noncircular_marker_audit": audit,
        "n_spatial_blocks": len(unique_blocks),
        "n_block_bootstraps": n_block_boot,
        "theta_syn_unadjusted": round(theta_unadjusted, 4),
        "theta_syn_covariate_adjusted": round(theta_obs, 4),
        "theta_syn_ci95_low": round(float(ci_low), 4),
        "theta_syn_ci95_high": round(float(ci_high), 4),
        "theta_syn_z": round(z_stat, 3),
        "theta_syn_p_boot": round(p_boot, 5),
        "verdict": (
            "Significant_Composition_Independent_Spatial_Synergy"
            if (theta_obs > 0 and ci_low > 0)
            else "Composition_Attenuated_or_Neutral"
        ),
        "deconv_csv": str(deconv_csv),
        "plot_png": str(plot_png),
        "plot_svg": str(plot_svg),
    }
    (out_dir / "stage7_deconv_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info(
        "Stage 7B 완료: theta_syn_adj=%.4f (95%% CI [%.4f, %.4f], p=%.4f)",
        theta_obs, ci_low, ci_high, p_boot,
    )
    return merged_out, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 7B: Non-Circular NNLS Deconvolution & Spatial Block Bootstrap")
    parser.add_argument("--visium", type=Path, required=True)
    parser.add_argument("--stage4-dir", type=Path, required=True)
    parser.add_argument("--stage7-spot-csv", type=Path, required=True)
    parser.add_argument("--markers-csv", type=Path, default=Path("./data/raw/omics/celltype_markers_noncircular.csv"))
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--n-boot", type=int, default=500)
    args = parser.parse_args()
    run_stage7_deconv_synergy(
        args.visium, args.stage4_dir, args.stage7_spot_csv, args.markers_csv, args.out_dir, args.n_boot
    )


if __name__ == "__main__":
    main()
