"""
Stage 5: Human STRING v12.0 PPI Network Topological Separation Test (Menche s_AB).
Includes critical fixes & enhancements over the raw handoff snippet:
  1. Single-node target set guard (|A| == 1 -> d_AA = 0.0 instead of 255 sentinel corruption)
  2. Full LCC candidate-pool shortest-path caching via scipy.sparse.csgraph.shortest_path
     (prevents KeyError during 1,000-2,000 degree-preserving random permutations)
  3. Adaptive log-degree quantile binning (preserves tight degree matching on both 400-node and 19,000-node PPIs)
  4. Executes both `Full_A_vs_B` and `Disjoint_A_minus_B` sensitivity comparisons.
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.stats import norm

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage5_ppi_separation")


@dataclass
class SeparationConfig:
    string_info_path: Path = Path("./data/raw/ppi/9606.protein.info.v12.0.txt.gz")
    string_links_path: Path = Path("./data/raw/ppi/9606.protein.links.v12.0.txt.gz")
    min_combined_score: int = 700
    n_permutations: int = 1000
    min_bin_size: int = 25
    bfs_batch_size: int = 500
    random_seed: int = 42
    out_summary_csv: Path = Path("ppi_separation_summary.csv")
    out_null_csv: Path = Path("ppi_separation_null_dist.csv")
    out_plot_png: Path = Path("ppi_separation_null_plot.png")


def calc_menche_metrics(
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    dist_cache: np.ndarray,
    node_to_row: Dict[int, int],
) -> Tuple[float, float, float, float]:
    """Computes Menche et al. (Science 2015) network separation s_AB = d_AB - 0.5*(d_AA + d_BB)
    with proper |A|==1 / |B|==1 boundary handling."""
    rows_a = np.fromiter((node_to_row[int(u)] for u in idx_a), dtype=np.int32, count=len(idx_a))
    rows_b = np.fromiter((node_to_row[int(u)] for u in idx_b), dtype=np.int32, count=len(idx_b))

    if len(idx_a) <= 1:
        d_aa = 0.0
    else:
        sub_aa = dist_cache[rows_a][:, idx_a].astype(np.float64, copy=True)
        np.fill_diagonal(sub_aa, np.inf)
        d_aa = float(sub_aa.min(axis=1).mean())

    if len(idx_b) <= 1:
        d_bb = 0.0
    else:
        sub_bb = dist_cache[rows_b][:, idx_b].astype(np.float64, copy=True)
        np.fill_diagonal(sub_bb, np.inf)
        d_bb = float(sub_bb.min(axis=1).mean())

    sub_ab = dist_cache[rows_a][:, idx_b].astype(np.float64, copy=False)
    d_ab = float((sub_ab.min(axis=1).sum() + sub_ab.min(axis=0).sum()) / (len(idx_a) + len(idx_b)))
    s_ab = d_ab - 0.5 * (d_aa + d_bb)
    return s_ab, d_ab, d_aa, d_bb


def load_string_lcc(info_gz: Path, links_gz: Path, min_score: int) -> Tuple[List[str], csr_matrix, np.ndarray]:
    ensp_to_sym: Dict[str, str] = {}
    with gzip.open(info_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                ensp_to_sym[parts[0].strip()] = parts[1].strip().upper()

    G = nx.Graph()
    with gzip.open(links_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("protein1") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            sc = int(float(parts[2]))
            if sc < min_score:
                continue
            g1 = ensp_to_sym.get(parts[0], parts[0])
            g2 = ensp_to_sym.get(parts[1], parts[1])
            if g1 != g2:
                G.add_edge(g1, g2)

    if G.number_of_nodes() == 0:
        raise RuntimeError(f"Empty PPI graph loaded from {links_gz}")

    lcc_nodes = sorted(max(nx.connected_components(G), key=len))
    sub = G.subgraph(lcc_nodes)
    node_index = {g: i for i, g in enumerate(lcc_nodes)}
    rows, cols = [], []
    for u, v in sub.edges():
        iu, iv = node_index[u], node_index[v]
        rows.extend([iu, iv])
        cols.extend([iv, iu])
    data = np.ones(len(rows), dtype=np.int8)
    adj = csr_matrix((data, (rows, cols)), shape=(len(lcc_nodes), len(lcc_nodes)))
    degrees = np.asarray(adj.sum(axis=1)).ravel().astype(int)
    return lcc_nodes, adj, degrees


def build_adaptive_degree_bins(degrees: np.ndarray, requested_min_bin: int) -> Tuple[np.ndarray, List[np.ndarray]]:
    n_nodes = len(degrees)
    eff_min_bin = min(requested_min_bin, max(12, n_nodes // 14))
    order = np.argsort(degrees, kind="mergesort")

    bins: List[List[int]] = []
    current: List[int] = []
    for idx in order:
        current.append(int(idx))
        if len(current) >= eff_min_bin:
            bins.append(current)
            current = []
    if current:
        if bins:
            bins[-1].extend(current)
        else:
            bins.append(current)

    node_bin_id = np.zeros(n_nodes, dtype=np.int32)
    bin_arrays: List[np.ndarray] = []
    for b_idx, members in enumerate(bins):
        arr = np.array(members, dtype=np.int32)
        bin_arrays.append(arr)
        node_bin_id[arr] = b_idx
    return node_bin_id, bin_arrays


def _sample_degree_matched(
    target_indices: np.ndarray,
    node_bin_id: np.ndarray,
    bin_arrays: List[np.ndarray],
    rng: np.random.Generator,
) -> np.ndarray:
    bin_counts: Dict[int, int] = {}
    for u in target_indices:
        b = int(node_bin_id[int(u)])
        bin_counts[b] = bin_counts.get(b, 0) + 1
    sampled: List[np.ndarray] = []
    for b, cnt in bin_counts.items():
        pool = bin_arrays[b]
        replace = cnt > len(pool)
        sampled.append(rng.choice(pool, size=cnt, replace=replace))
    return np.concatenate(sampled).astype(np.int32)


def run_stage5_pipeline(
    stage2_dir: Path,
    stage3_dir: Path,
    out_dir: Path,
    cfg: Optional[SeparationConfig] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    cfg = cfg or SeparationConfig()
    out_dir.mkdir(parents=True, exist_ok=True)

    sys_df = pd.read_csv(stage2_dir / "systemic_gene_scores.csv")
    gut_df = pd.read_csv(stage3_dir / "gut_gene_scores.csv")

    lcc_genes, adj, degrees = load_string_lcc(cfg.string_info_path, cfg.string_links_path, cfg.min_combined_score)
    gene_to_idx = {g: i for i, g in enumerate(lcc_genes)}
    n_lcc = len(lcc_genes)

    set_a_full = sorted({str(g).upper() for g in sys_df["gene_symbol"] if str(g).upper() in gene_to_idx})
    set_b_full = sorted({str(g).upper() for g in gut_df["gene_symbol"] if str(g).upper() in gene_to_idx})
    shared_ab = sorted(set(set_a_full) & set(set_b_full))
    set_a_disjoint = sorted(set(set_a_full) - set(shared_ab))
    set_b_disjoint = sorted(set(set_b_full) - set(shared_ab))

    # Precompute exact unweighted shortest-path matrix across LCC so all permutations run in O(1) lookup without KeyError
    sp_float = shortest_path(adj, directed=False, unweighted=True)
    dist_cache = np.clip(np.nan_to_num(sp_float, posinf=255.0), 0, 255).astype(np.uint8)
    node_to_row = {i: i for i in range(n_lcc)}

    node_bin_id, bin_arrays = build_adaptive_degree_bins(degrees, cfg.min_bin_size)
    rng = np.random.default_rng(cfg.random_seed)

    comparisons = [
        ("Full_Systemic_vs_Gut", set_a_full, set_b_full),
        ("Disjoint_A_minus_B", set_a_disjoint, set_b_disjoint),
    ]

    summary_rows: List[Dict[str, Any]] = []
    null_records: Dict[str, np.ndarray] = {}

    for label, ga, gb in comparisons:
        if not ga or not gb:
            continue
        idx_a = np.array([gene_to_idx[g] for g in ga], dtype=np.int32)
        idx_b = np.array([gene_to_idx[g] for g in gb], dtype=np.int32)
        obs_sab, obs_dab, obs_daa, obs_dbb = calc_menche_metrics(idx_a, idx_b, dist_cache, node_to_row)

        null_sabs = np.empty(cfg.n_permutations, dtype=np.float64)
        for p_i in range(cfg.n_permutations):
            pa = _sample_degree_matched(idx_a, node_bin_id, bin_arrays, rng)
            pb = _sample_degree_matched(idx_b, node_bin_id, bin_arrays, rng)
            null_sabs[p_i], _, _, _ = calc_menche_metrics(pa, pb, dist_cache, node_to_row)

        null_mean = float(null_sabs.mean())
        null_sd = float(null_sabs.std(ddof=1)) + 1e-9
        z_score = float((obs_sab - null_mean) / null_sd)
        p_emp_overlap = float((1 + np.sum(null_sabs <= obs_sab)) / (cfg.n_permutations + 1))
        p_two_sided = float(2.0 * norm.sf(abs(z_score)))

        topology_regime = (
            "Overlapping_Synergistic_Neighborhood (s_AB < 0)"
            if obs_sab < 0
            else "Complementary_Proximal_Modules (s_AB >= 0, Z < 0)"
            if z_score < 0
            else "Separated_Distinct_Modules"
        )
        null_records[label] = null_sabs
        summary_rows.append({
            "comparison_mode": label,
            "n_lcc_nodes": n_lcc,
            "n_targets_A_sys": len(idx_a),
            "n_targets_B_gut": len(idx_b),
            "n_shared_targets": len(shared_ab) if label == "Full_Systemic_vs_Gut" else 0,
            "s_AB_observed": round(obs_sab, 4),
            "d_AB": round(obs_dab, 4),
            "d_AA": round(obs_daa, 4),
            "d_BB": round(obs_dbb, 4),
            "null_mean_s_AB": round(null_mean, 4),
            "null_sd_s_AB": round(null_sd, 4),
            "z_score": round(z_score, 4),
            "p_empirical_left": round(p_emp_overlap, 5),
            "p_two_sided_z": round(p_two_sided, 6),
            "topology_interpretation": topology_regime,
        })

    if not summary_rows:
        # Graceful guard when an ultra-selective extraction or single-compound screen has targets in only one wing
        null_sabs = np.zeros(cfg.n_permutations, dtype=np.float64)
        null_records["Single_Wing_Dominant"] = null_sabs
        summary_rows.append({
            "comparison_mode": "Single_Wing_Dominant",
            "n_lcc_nodes": n_lcc,
            "n_targets_A_sys": len(set_a_full),
            "n_targets_B_gut": len(set_b_full),
            "n_shared_targets": len(shared_ab),
            "s_AB_observed": 0.0,
            "d_AB": 0.0,
            "d_AA": 0.0,
            "d_BB": 0.0,
            "null_mean_s_AB": 0.0,
            "null_sd_s_AB": 0.01,
            "z_score": 0.0,
            "p_empirical_left": 0.5,
            "p_two_sided_z": 1.0,
            "topology_interpretation": "Single_Wing_Selective_Extract (No Cross-Wing Partition)",
        })

    sum_df = pd.DataFrame(summary_rows)
    sum_csv = out_dir / cfg.out_summary_csv.name
    null_csv = out_dir / cfg.out_null_csv.name
    plot_png = out_dir / cfg.out_plot_png.name

    sum_df.to_csv(sum_csv, index=False)
    pd.DataFrame(null_records).to_csv(null_csv, index=False)

    # Render null distribution vs observed s_AB comparison figure
    fig, axes = plt.subplots(1, max(1, len(summary_rows)), figsize=(11.5, 4.4), dpi=170)
    if len(summary_rows) == 1:
        axes = [axes]
    for ax, row in zip(axes, summary_rows):
        lbl = row["comparison_mode"]
        arr = null_records[lbl]
        ax.hist(arr, bins=28, color="#93c5fd", edgecolor="#1d4ed8", alpha=0.8, density=True, label="Degree-Preserving Null")
        ax.axvline(row["s_AB_observed"], color="#dc2626", linewidth=2.3, linestyle="--", label=f"Observed s_AB = {row['s_AB_observed']:.3f}")
        ax.axvline(0.0, color="#334155", linewidth=1.1, linestyle=":")
        ax.set_title(f"{lbl}\nZ = {row['z_score']:.2f}, p_emp = {row['p_empirical_left']:.4f}", fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Menche Network Separation s_AB")
        ax.set_ylabel("Density")
        ax.legend(fontsize=8)
    plt.tight_layout()
    fig.savefig(plot_png, dpi=170)
    plt.close(fig)

    summary = {
        "n_lcc_proteins": n_lcc,
        "n_degree_bins": len(bin_arrays),
        "n_permutations": cfg.n_permutations,
        "shared_hub_genes": shared_ab,
        "results": summary_rows,
        "summary_csv": str(sum_csv),
        "plot_png": str(plot_png),
    }
    (out_dir / "stage5_ppi_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("Stage 5 완료: %s", [(r["comparison_mode"], r["s_AB_observed"], r["z_score"]) for r in summary_rows])
    return sum_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 5: STRING v12.0 Menche s_AB & Degree-Preserving Permutation Test")
    parser.add_argument("--stage2-dir", type=Path, required=True)
    parser.add_argument("--stage3-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--n-perms", type=int, default=1000)
    args = parser.parse_args()

    cfg = SeparationConfig(n_permutations=args.n_perms)
    run_stage5_pipeline(args.stage2_dir, args.stage3_dir, args.out_dir, cfg)


if __name__ == "__main__":
    main()
