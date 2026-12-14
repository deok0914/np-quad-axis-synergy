"""
Stage 6A: Single-Cell / Bulk Transcriptomics Dual-Axis Signature Scoring & Pseudobulk Aggregation.
Implements:
  1. Fast vectorized rank-based AUCell (top 5% recovery curve AUC)
  2. Expression-binned control-matched gene module score (Scanpy `score_genes` equivalent)
  3. Signed Network Activity Score (`SYS_Signed_Net_Activity`, `GUT_Signed_Net_Activity`, `DUAL_ therapeutic_index`)
  4. Replicate-level Pseudobulk aggregation to prevent single-cell pseudoreplication.
Supports both `.csv` and `.h5ad` (AnnData) inputs.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage6_transcriptomics")

META_COLS = {"cell_id", "sample_id", "condition", "sys_treated", "gut_treated", "replicate_id", "cell_type"}


def load_omics_table(omics_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if omics_path.suffix.lower() == ".h5ad":
        import anndata as ad
        adata = ad.read_h5ad(str(omics_path))
        X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
        expr_df = pd.DataFrame(X, columns=[str(g).upper() for g in adata.var_names], index=adata.obs_names)
        meta_df = adata.obs.reset_index(drop=False).rename(columns={"index": "cell_id"})
        expr_df = expr_df.reset_index(drop=True)
        return meta_df, expr_df

    df = pd.read_csv(omics_path)
    mcols = [c for c in df.columns if c in META_COLS or not pd.api.types.is_numeric_dtype(df[c])]
    # Keep sys_treated / gut_treated in meta_df even though numeric
    for flag in ("sys_treated", "gut_treated"):
        if flag in df.columns and flag not in mcols:
            mcols.append(flag)
    gcols = [c for c in df.columns if c not in mcols]
    meta_df = df[mcols].copy()
    expr_df = df[gcols].copy()
    expr_df.columns = [str(c).upper() for c in expr_df.columns]
    return meta_df, expr_df


def vectorized_aucell(expr_mat: np.ndarray, gene_names: List[str], signature_genes: List[str], top_frac: float = 0.05) -> np.ndarray:
    gene_to_col = {g: i for i, g in enumerate(gene_names)}
    sig_idx = [gene_to_col[g] for g in signature_genes if g in gene_to_col]
    n_cells, n_genes = expr_mat.shape
    if not sig_idx or n_genes == 0:
        return np.zeros(n_cells, dtype=float)

    k_top = max(5, int(round(n_genes * top_frac)))
    # Rank descending per cell: argsort(-expr_mat)
    order = np.argsort(-expr_mat, axis=1)[:, :k_top]
    in_sig = np.isin(order, np.array(sig_idx, dtype=np.int32)).astype(np.float64)
    recovery = np.cumsum(in_sig, axis=1)
    max_possible = float(min(len(sig_idx), k_top) * k_top)
    # Subtract triangle baseline / normalize to [0, 1]
    auc = recovery.sum(axis=1) / max(max_possible, 1.0)
    return np.clip(auc, 0.0, 1.0)


def control_matched_score_genes(
    expr_mat: np.ndarray,
    gene_names: List[str],
    signature_genes: List[str],
    n_bins: int = 12,
    ctrl_per_gene: int = 10,
    seed: int = 42,
) -> np.ndarray:
    gene_to_col = {g: i for i, g in enumerate(gene_names)}
    sig_idx = [gene_to_col[g] for g in signature_genes if g in gene_to_col]
    if not sig_idx:
        return np.zeros(expr_mat.shape[0], dtype=float)

    mean_expr = expr_mat.mean(axis=0)
    quantiles = np.quantile(mean_expr, np.linspace(0.0, 1.0, n_bins + 1))
    bins = np.digitize(mean_expr, quantiles[1:-1], right=True)

    rng = np.random.default_rng(seed)
    sig_set = set(sig_idx)
    ctrl_pool: List[int] = []
    for idx in sig_idx:
        b = bins[idx]
        cands = [j for j in range(len(gene_names)) if bins[j] == b and j not in sig_set]
        if not cands:
            cands = [j for j in range(len(gene_names)) if j not in sig_set]
        if cands:
            picked = rng.choice(cands, size=min(ctrl_per_gene, len(cands)), replace=False)
            ctrl_pool.extend(int(x) for x in picked)

    sig_mean = expr_mat[:, sig_idx].mean(axis=1)
    ctrl_mean = expr_mat[:, sorted(set(ctrl_pool))].mean(axis=1) if ctrl_pool else 0.0
    return sig_mean - ctrl_mean


def signed_network_activity(
    expr_mat: np.ndarray,
    gene_names: List[str],
    gene_weights: Dict[str, float],
) -> np.ndarray:
    gene_to_col = {g: i for i, g in enumerate(gene_names)}
    valid = [(gene_to_col[g], float(w)) for g, w in gene_weights.items() if g in gene_to_col and abs(w) > 1e-6]
    if not valid:
        return np.zeros(expr_mat.shape[0], dtype=float)

    cols = np.array([v[0] for v in valid], dtype=np.int32)
    weights = np.array([v[1] for v in valid], dtype=np.float64)
    sub = expr_mat[:, cols]
    mu = sub.mean(axis=0, keepdims=True)
    sd = sub.std(axis=0, keepdims=True) + 1e-6
    z = (sub - mu) / sd
    # Positive weight = therapeutic activation (+), Negative weight = therapeutic inhibition of pathological gene (-)
    # Thus higher therapeutic concordance = +z when weight>0 and -z when weight<0 -> dot(z, weights) / sum(|weights|)
    score = (z @ weights) / (np.abs(weights).sum() + 1e-9)
    return score


def run_stage6_scoring(
    omics_path: Path,
    stage4_dir: Path,
    out_dir: Path,
    aucell_top_frac: float = 0.05,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_df, expr_df = load_omics_table(omics_path)
    l4_df = pd.read_csv(stage4_dir / "l4_gene_synergy_table.csv")

    expr_mat = np.log1p(np.clip(expr_df.to_numpy(dtype=np.float64), 0.0, None))
    gene_names = list(expr_df.columns)

    sys_up = l4_df.loc[(l4_df["p_sys"] > 0) & (l4_df["s_sys"] > 0), "gene_symbol"].tolist()
    gut_up = l4_df.loc[(l4_df["p_gut"] > 0) & (l4_df["s_gut"] > 0), "gene_symbol"].tolist()
    dual_up = sorted(set(sys_up) | set(gut_up))
    patho_down = l4_df.loc[(l4_df["s_sys"] < 0) | (l4_df["s_gut"] < 0), "gene_symbol"].tolist()

    sys_weights = {str(r["gene_symbol"]): float(r["s_sys"]) for _, r in l4_df.iterrows() if float(r["p_sys"]) > 0}
    gut_weights = {str(r["gene_symbol"]): float(r["s_gut"]) for _, r in l4_df.iterrows() if float(r["p_gut"]) > 0}
    dual_weights = {
        str(r["gene_symbol"]): float(r["s_sys"] + r["s_gut"])
        for _, r in l4_df.iterrows()
    }

    scored = meta_df.copy()
    scored["AUCell_Sys_Up"] = np.round(vectorized_aucell(expr_mat, gene_names, sys_up, aucell_top_frac), 5)
    scored["AUCell_Gut_Up"] = np.round(vectorized_aucell(expr_mat, gene_names, gut_up, aucell_top_frac), 5)
    scored["AUCell_Dual_Protective"] = np.round(vectorized_aucell(expr_mat, gene_names, dual_up, aucell_top_frac), 5)
    scored["ScoreGenes_Dual_Protective"] = np.round(control_matched_score_genes(expr_mat, gene_names, dual_up), 5)
    scored["ScoreGenes_Inflammatory_Target"] = np.round(control_matched_score_genes(expr_mat, gene_names, patho_down), 5)
    scored["SYS_Signed_Net_Activity"] = np.round(signed_network_activity(expr_mat, gene_names, sys_weights), 5)
    scored["GUT_Signed_Net_Activity"] = np.round(signed_network_activity(expr_mat, gene_names, gut_weights), 5)
    scored["DUAL_Synergy_Response"] = np.round(signed_network_activity(expr_mat, gene_names, dual_weights), 5)

    # Replicate-level Pseudobulk aggregation
    group_cols = [c for c in ["replicate_id", "condition", "sys_treated", "gut_treated"] if c in scored.columns]
    score_cols = [
        "AUCell_Sys_Up", "AUCell_Gut_Up", "AUCell_Dual_Protective",
        "ScoreGenes_Dual_Protective", "ScoreGenes_Inflammatory_Target",
        "SYS_Signed_Net_Activity", "GUT_Signed_Net_Activity", "DUAL_Synergy_Response",
    ]
    if group_cols:
        pseudobulk_df = scored.groupby(group_cols, as_index=False)[score_cols].mean()
    else:
        pseudobulk_df = scored[score_cols].copy()

    cell_csv = out_dir / "transcriptomic_cell_scores.csv"
    pb_csv = out_dir / "transcriptomic_pseudobulk_scores.csv"
    scored.to_csv(cell_csv, index=False)
    pseudobulk_df.to_csv(pb_csv, index=False)

    summary = {
        "n_cells_or_samples": len(scored),
        "n_pseudobulk_replicates": len(pseudobulk_df),
        "n_genes_measured": len(gene_names),
        "n_sys_up_matched": sum(g in expr_df.columns for g in sys_up),
        "n_gut_up_matched": sum(g in expr_df.columns for g in gut_up),
        "cell_scores_csv": str(cell_csv),
        "pseudobulk_csv": str(pb_csv),
    }
    (out_dir / "stage6_scoring_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("Stage 6A 완료: 세포 %d개 -> Pseudobulk 반복 %d개 스코어링 완료", len(scored), len(pseudobulk_df))
    return scored, pseudobulk_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 6A: Transcriptomics AUCell & Signed Network Activity Scoring")
    parser.add_argument("--omics", type=Path, required=True)
    parser.add_argument("--stage4-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--top-frac", type=float, default=0.05)
    args = parser.parse_args()
    run_stage6_scoring(args.omics, args.stage4_dir, args.out_dir, args.top_frac)


if __name__ == "__main__":
    main()
