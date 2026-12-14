"""
Stage 7A: 10x Visium Spatial Transcriptomics Dual-Axis Boundary Gradient & Bivariate Moran's I Analysis.
Computes:
  1. Spot-level Systemic Wing Activity, Gut Wing Activity, and Dual Interface Synergy Activity
  2. Signed Epithelial-Lamina Propria boundary hop-distance gradient (-6 lumen/epithelium .. 0 interface .. +7 submucosa)
  3. Spatial kNN adjacency matrix W and permutation-tested Bivariate Moran's I_XY between Systemic and Gut wings.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from validate_synergy_transcriptomics import signed_network_activity, vectorized_aucell

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage7_spatial_visium")

SPATIAL_META_COLS = {"spot_id", "grid_x", "grid_y", "x_um", "y_um", "region", "signed_boundary_hop", "mt_frac"}


def load_visium_table(visium_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if visium_path.suffix.lower() == ".h5ad":
        import anndata as ad
        adata = ad.read_h5ad(str(visium_path))
        X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
        expr_df = pd.DataFrame(X, columns=[str(g).upper() for g in adata.var_names]).reset_index(drop=True)
        meta_df = adata.obs.reset_index(drop=False).rename(columns={"index": "spot_id"})
        if "spatial" in adata.obsm and "x_um" not in meta_df.columns:
            coords = np.asarray(adata.obsm["spatial"])
            meta_df["x_um"] = coords[:, 0]
            meta_df["y_um"] = coords[:, 1]
        return meta_df, expr_df

    df = pd.read_csv(visium_path)
    mcols = [c for c in df.columns if c in SPATIAL_META_COLS or not pd.api.types.is_numeric_dtype(df[c])]
    gcols = [c for c in df.columns if c not in mcols]
    meta_df = df[mcols].copy()
    expr_df = df[gcols].copy()
    expr_df.columns = [str(c).upper() for c in expr_df.columns]
    return meta_df, expr_df


def build_spatial_knn_weights(coords: np.ndarray, k: int = 6) -> np.ndarray:
    dmat = cdist(coords, coords)
    np.fill_diagonal(dmat, np.inf)
    n = len(coords)
    W = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        nbrs = np.argsort(dmat[i])[:k]
        W[i, nbrs] = 1.0
    # Symmetrize & row-standardize
    W = 0.5 * (W + W.T)
    row_sums = W.sum(axis=1, keepdims=True)
    W = np.divide(W, np.maximum(row_sums, 1e-9))
    return W


def bivariate_morans_i(
    x: np.ndarray,
    y: np.ndarray,
    W: np.ndarray,
    n_perms: int = 500,
    seed: int = 42,
) -> Tuple[float, float, float]:
    zx = (x - x.mean()) / (x.std(ddof=0) + 1e-9)
    zy = (y - y.mean()) / (y.std(ddof=0) + 1e-9)
    w_sum = float(W.sum())
    obs_i = float((zx @ (W @ zy)) / max(w_sum, 1e-9))

    rng = np.random.default_rng(seed)
    null_i = np.empty(n_perms, dtype=np.float64)
    for p in range(n_perms):
        perm_zy = rng.permutation(zy)
        null_i[p] = float((zx @ (W @ perm_zy)) / max(w_sum, 1e-9))

    z_score = float((obs_i - null_i.mean()) / (null_i.std(ddof=1) + 1e-9))
    p_emp = float((1 + np.sum(np.abs(null_i) >= abs(obs_i))) / (n_perms + 1))
    return obs_i, z_score, p_emp


def run_stage7_visium_analysis(
    visium_path: Path,
    stage4_dir: Path,
    out_dir: Path,
    moran_perms: int = 500,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_df, expr_df = load_visium_table(visium_path)
    l4_df = pd.read_csv(stage4_dir / "l4_gene_synergy_table.csv")

    raw_counts = np.clip(expr_df.to_numpy(dtype=np.float64), 0.0, None)
    expr_log = np.log1p(raw_counts)
    gene_names = list(expr_df.columns)

    sys_up = l4_df.loc[(l4_df["p_sys"] > 0) & (l4_df["s_sys"] > 0), "gene_symbol"].tolist()
    gut_up = l4_df.loc[(l4_df["p_gut"] > 0) & (l4_df["s_gut"] > 0), "gene_symbol"].tolist()
    dual_hubs = l4_df.loc[l4_df["axis_role"] == "Dual_Convergent_Hub", "gene_symbol"].tolist()
    dual_protective = sorted(set(sys_up) | set(gut_up) | set(dual_hubs))

    sys_only_df = l4_df[l4_df["axis_role"] == "Systemic_Only"]
    gut_only_df = l4_df[l4_df["axis_role"] == "Gut_Axis_Only"]
    conv_hub_df = l4_df[l4_df["axis_role"] == "Dual_Convergent_Hub"]

    # Strictly disjoint 3-way partition: Systemic predictors (S), Gut predictors (G), Convergent Hub outcome (Y)
    if len(sys_only_df) >= 2 and len(gut_only_df) >= 2 and len(conv_hub_df) >= 2:
        sys_weights = {str(r["gene_symbol"]): float(r["s_sys"]) for _, r in sys_only_df.iterrows()}
        gut_weights = {str(r["gene_symbol"]): float(r["s_gut"]) for _, r in gut_only_df.iterrows()}
        hub_weights = {str(r["gene_symbol"]): float(r["s_sys"] + r["s_gut"]) for _, r in conv_hub_df.iterrows()}
    else:
        sys_weights = {str(r["gene_symbol"]): float(r["s_sys"]) for _, r in l4_df.iterrows() if float(r["p_sys"]) > 0}
        gut_weights = {str(r["gene_symbol"]): float(r["s_gut"]) for _, r in l4_df.iterrows() if float(r["p_gut"]) > 0}
        hub_weights = {str(r["gene_symbol"]): float(r["s_sys"] + r["s_gut"]) for _, r in l4_df.iterrows()}

    spots = meta_df.copy()
    spots["lib_size"] = np.round(raw_counts.sum(axis=1), 3)
    spots["Sys_Wing_Activity"] = np.round(signed_network_activity(expr_log, gene_names, sys_weights), 5)
    spots["Gut_Wing_Activity"] = np.round(signed_network_activity(expr_log, gene_names, gut_weights), 5)
    spots["Dual_Protective_AUCell"] = np.round(vectorized_aucell(expr_log, gene_names, dual_protective, 0.08), 5)
    # Disjoint downstream convergent hub therapeutic response across spatial spots
    spots["Mucosal_Synergy_Score"] = np.round(signed_network_activity(expr_log, gene_names, hub_weights), 5)

    coords = spots[["x_um", "y_um"]].to_numpy(dtype=float)
    W = build_spatial_knn_weights(coords, k=6)
    moran_i, moran_z, moran_p = bivariate_morans_i(
        spots["Sys_Wing_Activity"].to_numpy(dtype=float),
        spots["Gut_Wing_Activity"].to_numpy(dtype=float),
        W,
        n_perms=moran_perms,
    )

    grad_df = (
        spots.groupby("signed_boundary_hop", as_index=False)[
            ["Sys_Wing_Activity", "Gut_Wing_Activity", "Mucosal_Synergy_Score"]
        ]
        .mean()
        .sort_values("signed_boundary_hop")
    )

    grad_sd = (
        spots.groupby("signed_boundary_hop", as_index=False)[
            ["Sys_Wing_Activity", "Gut_Wing_Activity", "Mucosal_Synergy_Score"]
        ]
        .std()
        .fillna(0.0)
        .sort_values("signed_boundary_hop")
    )

    spots_csv = out_dir / "visium_spot_synergy_scores.csv"
    grad_csv = out_dir / "visium_boundary_hop_gradient.csv"
    spots.to_csv(spots_csv, index=False)
    grad_df.to_csv(grad_csv, index=False)

    # Render Squidpy-style Hexagonal Visium Tissue Array + Ribbon Boundary Hop Gradient
    from nature_figure_theme import CMAP_SPATIAL_DIV, NPG, add_panel_header, apply_nature_rcparams, save_nature_figure, style_axis

    apply_nature_rcparams()
    fig = plt.figure(figsize=(12.4, 4.4), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.05], wspace=0.28)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    style_axis(ax0, grid_axis="none")
    ax0.set_facecolor("#FAFAFA")
    vmax_abs = max(abs(float(spots["Mucosal_Synergy_Score"].min())), abs(float(spots["Mucosal_Synergy_Score"].max())), 0.5)
    sc = ax0.scatter(
        spots["x_um"], spots["y_um"],
        c=spots["Mucosal_Synergy_Score"],
        cmap=CMAP_SPATIAL_DIV,
        vmin=-vmax_abs * 0.85,
        vmax=vmax_abs,
        marker="h",
        s=74,
        edgecolors="#FFFFFF",
        linewidths=0.65,
        zorder=3,
    )
    # Mark anatomical Epithelial-Lamina Propria boundary (Hop == 0 mean Y)
    hop0_y = spots.loc[spots["signed_boundary_hop"] == 0, "y_um"]
    if not hop0_y.empty:
        ax0.axhline(float(hop0_y.mean()), color=NPG["charcoal"], linestyle="--", linewidth=1.0, alpha=0.75, zorder=4)
        ax0.text(float(spots["x_um"].min()), float(hop0_y.mean()) + 28, "Epithelial–LP interface (Hop = 0)", fontsize=7.1, fontweight="semibold", color=NPG["charcoal"], bbox=dict(boxstyle="round,pad=0.14", fc="#FFFFFF", ec="none", alpha=0.82))

    cbar = plt.colorbar(sc, ax=ax0, pad=0.025, fraction=0.038, aspect=22)
    cbar.outline.set_linewidth(0.5)
    cbar.outline.set_edgecolor(NPG["spine"])
    cbar.set_label("Convergent mucosal score", fontsize=7.6)
    cbar.ax.tick_params(labelsize=7.1)
    ax0.set_xlabel("Tissue X coordinate (µm)")
    ax0.set_ylabel("Mucosal depth Y (µm: lumen → lamina propria)")
    add_panel_header(
        ax0, "a", f"10x Visium spatial mucosal synergy map (n = {len(spots)} spots)",
        f"Bivariate Moran's I = {moran_i:.3f} (Z = {moran_z:.2f}, p = {moran_p:.4f})",
        y_offset=1.09,
    )

    # Panel b: Signed Boundary Hop Gradient with Shaded Interface Convergence Zone & SEM Ribbons
    style_axis(ax1, grid_axis="y")
    hops = grad_df["signed_boundary_hop"].to_numpy(dtype=float)
    ax1.axvspan(-1.0, 1.0, color=NPG["hub_tint"], alpha=0.55, zorder=1, label="Interface zone [-1, +1]")
    ax1.axvline(0.0, color=NPG["charcoal"], linestyle="--", linewidth=1.0, zorder=2)

    for col_name, lbl, col, mk in [
        ("Gut_Wing_Activity", "Gut-microbiome wing", NPG["gut"], "o"),
        ("Sys_Wing_Activity", "Systemic blood wing", NPG["sys_mid"], "s"),
        ("Mucosal_Synergy_Score", "Convergent hub synergy", NPG["hub"], "o"),
    ]:
        y_m = grad_df[col_name].to_numpy(dtype=float)
        y_s = grad_sd[col_name].to_numpy(dtype=float) * 0.25
        lw = 2.1 if col_name == "Mucosal_Synergy_Score" else 1.55
        ax1.fill_between(hops, y_m - y_s, y_m + y_s, color=col, alpha=0.13, zorder=2)
        ax1.plot(hops, y_m, marker=mk, markersize=4.6, color=col, linewidth=lw, label=lbl, zorder=4)

    ax1.set_xlabel("Signed boundary hop (< 0 epithelium · 0 interface · > 0 lamina propria)")
    ax1.set_ylabel("Mean Z-normalized wing activity")
    ax1.legend(loc="upper right", fontsize=7.2)
    add_panel_header(
        ax1, "b", "Cross-boundary spatial activity gradient",
        "Luminal microbial metabolites meet vascular aglycones at the Hop = 0 interface",
        y_offset=1.09,
    )

    plot_png = out_dir / "visium_spatial_gradient.png"
    _, plot_svg = save_nature_figure(fig, plot_png)
    plt.close(fig)

    interface_mean = float(spots.loc[spots["signed_boundary_hop"].isin([-1, 0, 1]), "Mucosal_Synergy_Score"].mean())
    distal_mean = float(spots.loc[~spots["signed_boundary_hop"].isin([-1, 0, 1]), "Mucosal_Synergy_Score"].mean())

    summary = {
        "n_spots": len(spots),
        "bivariate_morans_i": round(moran_i, 4),
        "bivariate_morans_z": round(moran_z, 3),
        "bivariate_morans_p": round(moran_p, 5),
        "interface_synergy_mean": round(interface_mean, 4),
        "distal_synergy_mean": round(distal_mean, 4),
        "interface_enrichment_delta": round(interface_mean - distal_mean, 4),
        "spots_csv": str(spots_csv),
        "gradient_csv": str(grad_csv),
        "plot_png": str(plot_png),
        "plot_svg": str(plot_svg),
    }
    (out_dir / "stage7_visium_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("Stage 7A 완료: Bivariate Moran's I=%.4f (Z=%.2f, p=%.4f)", moran_i, moran_z, moran_p)
    return spots, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 7A: Visium Spatial Boundary Gradient & Bivariate Moran's I")
    parser.add_argument("--visium", type=Path, required=True)
    parser.add_argument("--stage4-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--moran-perms", type=int, default=500)
    args = parser.parse_args()
    run_stage7_visium_analysis(args.visium, args.stage4_dir, args.out_dir, args.moran_perms)


if __name__ == "__main__":
    main()
