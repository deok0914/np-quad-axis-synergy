"""
Stage 4A: Unified Dual-Axis Synergy Network (L4 Host Gene Convergence + L5 KEGG Pathway Co-Targeting).
Combines Systemic Wing (Stage 2) and Gut Microbiome Wing (Stage 3) into a unified multilayer network,
computing:
  - L4 Gene Level: Noisy-OR union probability, Regularized Harmonic Synergy Score, Sign Concordance
  - L5 KEGG Pathway Level: Hypergeometric p-values + Benjamini-Hochberg FDR for Systemic, Gut, and Union,
    plus Pathway Cross-Axis Synergy Index (PCSI).
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from masi_gutmgene_network import _sanitize_graphml

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage4_unified_synergy")


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = np.empty(n, dtype=float)
    running_min = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / float(i + 1)
        running_min = min(running_min, val)
        adj[i] = min(1.0, running_min)
    out = np.empty(n, dtype=float)
    out[order] = adj
    return out


def parse_gmt(gmt_path: Path) -> List[Dict[str, Any]]:
    pathways: List[Dict[str, Any]] = []
    if not gmt_path.is_file():
        return pathways
    for line in gmt_path.read_text(encoding="utf-8").splitlines():
        parts = [p.strip() for p in line.split("\t") if p.strip()]
        if len(parts) < 3:
            continue
        raw_head = parts[0]
        if ":" in raw_head:
            pid, pname = [x.strip() for x in raw_head.split(":", 1)]
        else:
            pid, pname = raw_head, raw_head
        cat = parts[1]
        genes = sorted({g.strip().upper() for g in parts[2:] if g.strip()})
        pathways.append({
            "pathway_id": pid,
            "pathway_name": pname,
            "category": cat,
            "genes": genes,
        })
    return pathways


def run_stage4_pipeline(
    stage2_dir: Path,
    stage3_dir: Path,
    out_dir: Path,
    kegg_gmt: Path = Path("./data/raw/pathways/KEGG_2021_Human.gmt"),
    universe_size: int = 8000,
) -> Tuple[pd.DataFrame, pd.DataFrame, nx.DiGraph, Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)

    sys_genes_df = pd.read_csv(stage2_dir / "systemic_gene_scores.csv")
    sys_pairs_df = pd.read_csv(stage2_dir / "systemic_compound_targets.csv")
    gut_genes_df = pd.read_csv(stage3_dir / "gut_gene_scores.csv")
    gut_graphml = stage3_dir / "gut_axis_multilayer.graphml"

    sys_map = {str(r["gene_symbol"]): r for _, r in sys_genes_df.iterrows()}
    gut_map = {str(r["gene_symbol"]): r for _, r in gut_genes_df.iterrows()}
    all_genes = sorted(set(sys_map.keys()) | set(gut_map.keys()))

    l4_rows: List[Dict[str, Any]] = []
    for g in all_genes:
        srow = sys_map.get(g)
        grow = gut_map.get(g)
        p_sys = float(srow["systemic_prob"]) if srow is not None else 0.0
        p_gut = float(grow["gut_prob"]) if grow is not None else 0.0
        s_sys = float(srow["systemic_signed_score"]) if srow is not None else 0.0
        s_gut = float(grow["gut_signed_score"]) if grow is not None else 0.0

        noisy_or = 1.0 - (1.0 - p_sys) * (1.0 - p_gut)
        harmonic = (2.0 * p_sys * p_gut / (p_sys + p_gut + 1e-9)) if (p_sys > 0 and p_gut > 0) else 0.0

        if p_sys > 0 and p_gut > 0:
            axis_role = "Dual_Convergent_Hub"
            if np.sign(s_sys) == np.sign(s_gut):
                concordance = "Cooperative_Concordant"
                eff_synergy = harmonic * 1.15
            else:
                concordance = "Antagonistic_or_Homeostatic"
                eff_synergy = harmonic * 0.65
        elif p_sys > 0:
            axis_role = "Systemic_Only"
            concordance = "Single_Axis_Systemic"
            eff_synergy = 0.0
        else:
            axis_role = "Gut_Axis_Only"
            concordance = "Single_Axis_Gut"
            eff_synergy = 0.0

        l4_rows.append({
            "gene_symbol": g,
            "axis_role": axis_role,
            "p_sys": round(p_sys, 4),
            "p_gut": round(p_gut, 4),
            "s_sys": round(s_sys, 4),
            "s_gut": round(s_gut, 4),
            "noisy_or_score": round(noisy_or, 4),
            "harmonic_synergy_score": round(harmonic, 4),
            "effective_convergence_score": round(min(1.0, eff_synergy), 4),
            "sign_concordance": concordance,
            "sign_coherence_gut": float(grow["sign_coherence_index"]) if grow is not None else 1.0,
            "sys_compounds": str(srow["supporting_compounds"]) if srow is not None else "",
            "gut_microbes": str(grow["top_microbes"]) if grow is not None else "",
            "gut_metabolites": str(grow["top_metabolites"]) if grow is not None else "",
        })

    l4_df = pd.DataFrame(l4_rows).sort_values(
        ["harmonic_synergy_score", "noisy_or_score"], ascending=[False, False]
    ).reset_index(drop=True)

    # L5 KEGG Pathway Co-Targeting & Enrichment
    sys_set: Set[str] = set(sys_map.keys())
    gut_set: Set[str] = set(gut_map.keys())
    union_set: Set[str] = sys_set | gut_set

    pathways = parse_gmt(kegg_gmt)
    l5_rows: List[Dict[str, Any]] = []
    for pw in pathways:
        pgenes = set(pw["genes"])
        M = max(len(pgenes), 1)
        hit_sys = sorted(pgenes & sys_set)
        hit_gut = sorted(pgenes & gut_set)
        hit_union = sorted(pgenes & union_set)
        hit_shared = sorted(pgenes & sys_set & gut_set)
        if not hit_union:
            continue

        pv_sys = float(hypergeom.sf(len(hit_sys) - 1, universe_size, M, max(len(sys_set), 1))) if hit_sys else 1.0
        pv_gut = float(hypergeom.sf(len(hit_gut) - 1, universe_size, M, max(len(gut_set), 1))) if hit_gut else 1.0
        pv_uni = float(hypergeom.sf(len(hit_union) - 1, universe_size, M, max(len(union_set), 1)))

        cov_sys = float(sum(sys_map[g]["systemic_prob"] for g in hit_sys) / M)
        cov_gut = float(sum(gut_map[g]["gut_prob"] for g in hit_gut) / M)
        harmonic_cov = (2.0 * cov_sys * cov_gut / (cov_sys + cov_gut + 1e-9)) if (cov_sys > 0 and cov_gut > 0) else 0.0
        # Pathway Cross-Axis Synergy Index (PCSI): rewards pathways co-targeted by BOTH wings
        # (via both shared convergent genes AND complementary upstream/downstream genes!)
        complementarity_bonus = len(set(hit_sys) ^ set(hit_gut)) / float(M) if (hit_sys and hit_gut) else 0.0
        pcsi = round(harmonic_cov * (1.0 + 0.5 * complementarity_bonus + 0.5 * (len(hit_shared) / float(M))), 4)

        l5_rows.append({
            "pathway_id": pw["pathway_id"],
            "pathway_name": pw["pathway_name"],
            "category": pw["category"],
            "pathway_size": M,
            "n_sys_hits": len(hit_sys),
            "n_gut_hits": len(hit_gut),
            "n_shared_convergent_hits": len(hit_shared),
            "n_union_hits": len(hit_union),
            "pval_sys": pv_sys,
            "pval_gut": pv_gut,
            "pval_union": pv_uni,
            "pcsi_score": pcsi,
            "sys_genes": ";".join(hit_sys),
            "gut_genes": ";".join(hit_gut),
            "shared_genes": ";".join(hit_shared),
        })

    l5_df = pd.DataFrame(l5_rows)
    if not l5_df.empty:
        l5_df["fdr_sys"] = _bh_fdr(l5_df["pval_sys"].to_numpy(dtype=float))
        l5_df["fdr_gut"] = _bh_fdr(l5_df["pval_gut"].to_numpy(dtype=float))
        l5_df["fdr_union"] = _bh_fdr(l5_df["pval_union"].to_numpy(dtype=float))
        l5_df["is_dual_enriched"] = (l5_df["n_sys_hits"] > 0) & (l5_df["n_gut_hits"] > 0) & (l5_df["fdr_union"] < 0.05)
        l5_df = l5_df.sort_values(["pcsi_score", "n_union_hits"], ascending=[False, False]).reset_index(drop=True)

    # Assemble Unified Multilayer Graph (Systemic Wing + L4 Genes + L5 Pathways + Gut Wing)
    U = nx.read_graphml(str(gut_graphml)) if gut_graphml.is_file() else nx.DiGraph()
    if not isinstance(U, nx.DiGraph):
        U = nx.DiGraph(U)

    for _, pr in sys_pairs_df.iterrows():
        c_node = f"SYS_COMP:{pr['compound_name']}"
        g_node = f"L4:{pr['gene_symbol']}"
        if c_node not in U:
            U.add_node(
                c_node,
                layer="L1_Systemic_Bioavailable",
                label=str(pr["compound_name"]),
                compound_tier=str(pr["compound_tier"]),
            )
        if g_node not in U:
            U.add_node(g_node, layer="L4_Host_Gene", label=str(pr["gene_symbol"]))
        U.add_edge(
            c_node,
            g_node,
            edge_type=str(pr["best_evidence_tier"]),
            sign=int(pr["regulation_sign"]),
            weight=float(pr["pair_prob"]),
        )

    # Annotate L4 gene nodes with dual-axis synergy metrics
    for _, gr in l4_df.iterrows():
        g_node = f"L4:{gr['gene_symbol']}"
        if g_node in U:
            U.nodes[g_node].update(
                axis_role=str(gr["axis_role"]),
                p_sys=float(gr["p_sys"]),
                p_gut=float(gr["p_gut"]),
                noisy_or_score=float(gr["noisy_or_score"]),
                harmonic_synergy_score=float(gr["harmonic_synergy_score"]),
                sign_concordance=str(gr["sign_concordance"]),
            )

    # Attach top L5 KEGG pathways
    if not l5_df.empty:
        for _, pwr in l5_df.head(10).iterrows():
            p_node = f"L5:{pwr['pathway_id']}"
            U.add_node(
                p_node,
                layer="L5_KEGG_Pathway",
                label=f"{pwr['pathway_name']} ({pwr['pathway_id']})",
                pcsi_score=float(pwr["pcsi_score"]),
                fdr_union=float(pwr["fdr_union"]),
            )
            genes_u = [g for g in (str(pwr["sys_genes"]).split(";") + str(pwr["gut_genes"]).split(";")) if g]
            for g in sorted(set(genes_u)):
                g_node = f"L4:{g}"
                if g_node in U:
                    U.add_edge(g_node, p_node, edge_type="L4_to_L5_KEGG", sign=1, weight=float(pwr["pcsi_score"]))

    graphml_out = out_dir / "unified_dual_axis_network.graphml"
    nx.write_graphml(_sanitize_graphml(U), str(graphml_out))

    l4_csv = out_dir / "l4_gene_synergy_table.csv"
    l5_csv = out_dir / "l5_kegg_pathway_synergy.csv"
    l4_df.to_csv(l4_csv, index=False)
    l5_df.to_csv(l5_csv, index=False)

    n_convergent = int((l4_df["axis_role"] == "Dual_Convergent_Hub").sum()) if not l4_df.empty else 0
    n_dual_pw = int(l5_df["is_dual_enriched"].sum()) if not l5_df.empty else 0
    top_pw = str(l5_df.iloc[0]["pathway_name"]) if not l5_df.empty else "None"
    top_pcsi = float(l5_df.iloc[0]["pcsi_score"]) if not l5_df.empty else 0.0

    summary = {
        "n_total_l4_genes": len(l4_df),
        "n_systemic_genes": len(sys_set),
        "n_gut_genes": len(gut_set),
        "n_convergent_dual_genes": n_convergent,
        "convergent_genes": l4_df.loc[l4_df["axis_role"] == "Dual_Convergent_Hub", "gene_symbol"].tolist() if not l4_df.empty else [],
        "mean_noisy_or": round(float(l4_df["noisy_or_score"].mean()), 4) if not l4_df.empty else 0.0,
        "max_harmonic_synergy": round(float(l4_df["harmonic_synergy_score"].max()), 4) if not l4_df.empty else 0.0,
        "n_enriched_dual_pathways": n_dual_pw,
        "top_synergy_pathway": top_pw,
        "top_pcsi_score": top_pcsi,
        "graphml_path": str(graphml_out),
    }
    (out_dir / "stage4_synergy_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info(
        "Stage 4 완료: 통합 L4 유전자 %d개 (양익 수렴 허브 %d개) | 양익 공표적 KEGG 경로 %d개 (최상위: %s, PCSI=%.4f)",
        len(l4_df), n_convergent, n_dual_pw, top_pw, top_pcsi,
    )
    return l4_df, l5_df, U, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 4: Unified Dual-Axis Synergy Graph & Pathway Co-Targeting")
    parser.add_argument("--stage2-dir", type=Path, required=True)
    parser.add_argument("--stage3-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--kegg-gmt", type=Path, default=Path("./data/raw/pathways/KEGG_2021_Human.gmt"))
    args = parser.parse_args()
    run_stage4_pipeline(args.stage2_dir, args.stage3_dir, args.out_dir, args.kegg_gmt)


if __name__ == "__main__":
    main()
