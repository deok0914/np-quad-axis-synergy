"""
Stage 3: Gut Microbiome Multilayer Signed Propagation Pipeline (MASI v2.0 + gutMGene v2.0).
Features:
  - NCBI Taxonomy ID normalization (names.dmp / nodes.dmp) + synonym resolution
  - Configurable Genus-level fallback decay (disabled in --strict mode)
  - Multilayer signed path enumeration:
      L1 (Unabsorbed NP / Glycoside / Glycan)
        -> L2 (Gut Microbe) [optional L2 -> L2 cross-feeding hop]
        -> L3 (Microbial Metabolite: SCFA / Bile Acid / Indole / LPS)
        -> L4 (Host Gene)  + direct L2 -> L4 regulation
  - Sign Coherence Index (SCI) audit & GraphML export (`gut_axis_multilayer.graphml`)
"""

from __future__ import annotations

import argparse
import json
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import networkx as nx
import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage3_gut_network")


@dataclass
class GutAxisConfig:
    masi_interactions_csv: Path = Path("./data/raw/curated_db/masi_v2_interactions.csv")
    masi_mmi_csv: Path = Path("./data/raw/curated_db/masi_v2_mmi.csv")
    gutmgene_l2_l3_csv: Path = Path("./data/raw/curated_db/gutmgene_v2_microbe_metabolite.csv")
    gutmgene_l3_l4_csv: Path = Path("./data/raw/curated_db/gutmgene_v2_metabolite_gene.csv")
    gutmgene_l2_l4_csv: Path = Path("./data/raw/curated_db/gutmgene_v2_microbe_gene.csv")
    ncbi_names_dmp: Path = Path("./data/raw/taxonomy/names.dmp")
    ncbi_nodes_dmp: Path = Path("./data/raw/taxonomy/nodes.dmp")
    allow_genus_fallback: bool = True
    genus_decay_factor: float = 0.60
    cross_feeding_damping: float = 0.72
    hop_damping: float = 0.88
    min_path_weight: float = 0.12
    include_parent_glycosides_in_gut: bool = True
    strict_mode: bool = False


class NCBITaxonomyResolver:
    def __init__(self, names_dmp: Path, nodes_dmp: Path) -> None:
        self.parent_of: Dict[int, int] = {}
        self.rank_of: Dict[int, str] = {}
        self.sci_name: Dict[int, str] = {}
        self.name_to_taxid: Dict[str, int] = {}
        self.genus_to_species: Dict[int, List[int]] = {}
        self._load(names_dmp, nodes_dmp)

    def _load(self, names_dmp: Path, nodes_dmp: Path) -> None:
        if nodes_dmp.is_file():
            for line in nodes_dmp.read_text(encoding="utf-8").splitlines():
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 3 and parts[0].isdigit() and parts[1].isdigit():
                    tid, pid, rank = int(parts[0]), int(parts[1]), parts[2]
                    self.parent_of[tid] = pid
                    self.rank_of[tid] = rank
        if names_dmp.is_file():
            for line in names_dmp.read_text(encoding="utf-8").splitlines():
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 4 and parts[0].isdigit():
                    tid, nm, ncls = int(parts[0]), parts[1], parts[3]
                    self.name_to_taxid[nm.lower()] = tid
                    if ncls == "scientific name":
                        self.sci_name[tid] = nm
        for tid, rk in self.rank_of.items():
            if rk == "species":
                gid = self.get_genus_taxid(tid)
                if gid is not None:
                    self.genus_to_species.setdefault(gid, []).append(tid)

    def get_genus_taxid(self, taxid: int) -> Optional[int]:
        curr = taxid
        visited: set[int] = set()
        while curr in self.parent_of and curr not in visited:
            visited.add(curr)
            if self.rank_of.get(curr) == "genus":
                return curr
            nxt = self.parent_of[curr]
            if nxt == curr:
                break
            curr = nxt
        return None

    def normalize(self, raw_name: str, raw_taxid: Optional[Any] = None) -> Tuple[int, str, str, Optional[int]]:
        tid: Optional[int] = None
        if raw_taxid is not None and str(raw_taxid).strip().isdigit():
            cand = int(str(raw_taxid).strip())
            if cand in self.rank_of or cand in self.sci_name:
                tid = cand
        if tid is None and raw_name:
            tid = self.name_to_taxid.get(str(raw_name).strip().lower())
            if tid is None:
                # Try first two tokens (binomial species) or first token (genus)
                toks = str(raw_name).strip().split()
                if len(toks) >= 2:
                    tid = self.name_to_taxid.get(" ".join(toks[:2]).lower())
                if tid is None and toks:
                    tid = self.name_to_taxid.get(toks[0].lower())
        if tid is None:
            # Deterministic synthetic negative ID if unlisted
            tid = abs(hash(str(raw_name).lower())) % 900000 + 1000000
            return tid, str(raw_name).strip(), "unknown", None
        cname = self.sci_name.get(tid, str(raw_name).strip())
        rank = self.rank_of.get(tid, "species")
        gid = self.get_genus_taxid(tid)
        return tid, cname, rank, gid


def _sanitize_graphml(G: nx.DiGraph) -> nx.DiGraph:
    H = nx.DiGraph()
    for n, attrs in G.nodes(data=True):
        clean: Dict[str, Any] = {}
        for k, v in attrs.items():
            if v is None:
                clean[k] = ""
            elif isinstance(v, (bool, np.bool_)):
                clean[k] = bool(v)
            elif isinstance(v, (int, np.integer)):
                clean[k] = int(v)
            elif isinstance(v, (float, np.floating)):
                clean[k] = float(v)
            else:
                clean[k] = str(v)
        H.add_node(str(n), **clean)
    for u, v, attrs in G.edges(data=True):
        clean_e: Dict[str, Any] = {}
        for k, val in attrs.items():
            if val is None:
                clean_e[k] = ""
            elif isinstance(val, (bool, np.bool_)):
                clean_e[k] = bool(val)
            elif isinstance(val, (int, np.integer)):
                clean_e[k] = int(val)
            elif isinstance(val, (float, np.floating)):
                clean_e[k] = float(val)
            else:
                clean_e[k] = str(val)
        H.add_edge(str(u), str(v), **clean_e)
    return H


def run_stage3_pipeline(
    stage1_csv: Path,
    out_dir: Path,
    cfg: Optional[GutAxisConfig] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, nx.DiGraph, Dict[str, Any]]:
    cfg = cfg or GutAxisConfig()
    if cfg.strict_mode:
        cfg.allow_genus_fallback = False
    out_dir.mkdir(parents=True, exist_ok=True)

    cand_df = pd.read_csv(stage1_csv)
    # Gut-axis L1 compounds: Tier3 unabsorbed constituents + optionally parent glycosides/low-bioavailability markers
    gut_mask = cand_df["compound_tier"] == "Tier3_Unabsorbed_Gut_Axis"
    if cfg.include_parent_glycosides_in_gut:
        gut_mask = gut_mask | (
            cand_df["source_type"].astype(str).str.contains("parent")
            & (cand_df["glycoside_class"] != "Non_Glycoside")
        )
    l1_df = cand_df[gut_mask].copy()
    l1_names = {str(x).strip().lower(): str(x).strip() for x in l1_df["compound_name"]}
    l1_dose_factor: Dict[str, float] = {}
    for _, lr in l1_df.iterrows():
        cn = str(lr["compound_name"]).strip()
        eff_mg = float(lr.get("effective_mg_g", 20.0))
        mw_val = max(float(lr.get("MW", 400.0)), 120.0)
        molar_idx = (eff_mg / mw_val) * 100.0
        l1_dose_factor[cn] = 0.70 + 0.42 * ((molar_idx ** 0.75) / ((molar_idx ** 0.75) + (5.5 ** 0.75)))

    tax = NCBITaxonomyResolver(cfg.ncbi_names_dmp, cfg.ncbi_nodes_dmp)

    masi_df = pd.read_csv(cfg.masi_interactions_csv) if cfg.masi_interactions_csv.is_file() else pd.DataFrame()
    mmi_df = pd.read_csv(cfg.masi_mmi_csv) if cfg.masi_mmi_csv.is_file() else pd.DataFrame()
    l2_l3_df = pd.read_csv(cfg.gutmgene_l2_l3_csv) if cfg.gutmgene_l2_l3_csv.is_file() else pd.DataFrame()
    l3_l4_df = pd.read_csv(cfg.gutmgene_l3_l4_csv) if cfg.gutmgene_l3_l4_csv.is_file() else pd.DataFrame()
    l2_l4_df = pd.read_csv(cfg.gutmgene_l2_l4_csv) if cfg.gutmgene_l2_l4_csv.is_file() else pd.DataFrame()

    # Build L2 downstream lookup tables indexed by normalized species TaxID
    l2_to_l3: Dict[int, List[Dict[str, Any]]] = {}
    all_gutmgene_species: Set[int] = set()
    taxid_to_name: Dict[int, str] = {}

    for _, r in l2_l3_df.iterrows():
        tid, cname, _, _ = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        taxid_to_name[tid] = cname
        all_gutmgene_species.add(tid)
        l2_to_l3.setdefault(tid, []).append({
            "metabolite": str(r["metabolite_name"]),
            "met_class": str(r.get("metabolite_class", "Gut_Metabolite")),
            "sign": int(r["effect_sign"]),
            "conf": float(r["confidence"]),
            "pmid": str(r.get("pmid", "")),
        })

    l2_to_l4: Dict[int, List[Dict[str, Any]]] = {}
    for _, r in l2_l4_df.iterrows():
        tid, cname, _, _ = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        taxid_to_name[tid] = cname
        all_gutmgene_species.add(tid)
        l2_to_l4.setdefault(tid, []).append({
            "gene": str(r["gene_symbol"]).strip().upper(),
            "sign": int(r["effect_sign"]),
            "conf": float(r["confidence"]),
            "pmid": str(r.get("pmid", "")),
        })

    l3_to_l4: Dict[str, List[Dict[str, Any]]] = {}
    for _, r in l3_l4_df.iterrows():
        l3_to_l4.setdefault(str(r["metabolite_name"]), []).append({
            "gene": str(r["gene_symbol"]).strip().upper(),
            "sign": int(r["effect_sign"]),
            "tissue": str(r.get("tissue", "Colon")),
            "conf": float(r["confidence"]),
            "pmid": str(r.get("pmid", "")),
        })

    l2_to_l2: Dict[int, List[Dict[str, Any]]] = {}
    for _, r in mmi_df.iterrows():
        s_tid, s_name, _, _ = tax.normalize(str(r["source_microbe"]), r.get("source_taxid"))
        t_tid, t_name, _, _ = tax.normalize(str(r["target_microbe"]), r.get("target_taxid"))
        taxid_to_name[s_tid] = s_name
        taxid_to_name[t_tid] = t_name
        l2_to_l2.setdefault(s_tid, []).append({
            "target_tid": t_tid,
            "target_name": t_name,
            "sign": int(r["effect_sign"]),
            "conf": float(r["confidence"]),
            "mechanism": str(r.get("mechanism", "cross_feeding")),
        })

    G = nx.DiGraph()
    path_records: List[Dict[str, Any]] = []

    # Resolve L1 -> L2 interactions (with Genus fallback expansion when needed)
    l1_l2_edges: List[Dict[str, Any]] = []
    for _, r in masi_df.iterrows():
        raw_comp = str(r["compound_name"]).strip()
        if raw_comp.lower() not in l1_names:
            continue
        comp_name = l1_names[raw_comp.lower()]
        tid, mname, rank, gid = tax.normalize(str(r["microbe_name"]), r.get("ncbi_taxid"))
        sign1 = int(r["effect_sign"])
        conf1 = min(0.99, float(r["confidence"]) * l1_dose_factor.get(comp_name, 1.0))
        pmid1 = str(r.get("pmid", ""))

        if tid in all_gutmgene_species or tid in l2_to_l2:
            taxid_to_name[tid] = mname
            l1_l2_edges.append({
                "compound": comp_name,
                "microbe_tid": tid,
                "microbe_name": mname,
                "sign": sign1,
                "weight": conf1,
                "is_genus_fallback": False,
                "pmid": pmid1,
            })
        elif cfg.allow_genus_fallback:
            target_gid = tid if rank == "genus" else gid
            if target_gid is not None:
                candidate_species = [
                    sp for sp in tax.genus_to_species.get(target_gid, [])
                    if sp in all_gutmgene_species
                ]
                for sp_tid in candidate_species:
                    sp_name = taxid_to_name.get(sp_tid, tax.sci_name.get(sp_tid, f"TaxID_{sp_tid}"))
                    l1_l2_edges.append({
                        "compound": comp_name,
                        "microbe_tid": sp_tid,
                        "microbe_name": sp_name,
                        "sign": sign1,
                        "weight": round(conf1 * cfg.genus_decay_factor, 4),
                        "is_genus_fallback": True,
                        "pmid": pmid1,
                    })

    def _add_node_once(nid: str, layer: str, label: str, **extra: Any) -> None:
        if nid not in G:
            G.add_node(nid, layer=layer, label=label, **extra)

    def _add_or_max_edge(u: str, v: str, edge_type: str, sign: int, weight: float, **extra: Any) -> None:
        if G.has_edge(u, v):
            if weight > float(G[u][v].get("weight", 0.0)):
                G[u][v].update(edge_type=edge_type, sign=sign, weight=round(weight, 4), **extra)
        else:
            G.add_edge(u, v, edge_type=edge_type, sign=sign, weight=round(weight, 4), **extra)

    # Enumerate paths from L1 -> L2 (and 1-hop L2 -> L2 cross-feeding) -> L3 -> L4 & L2 -> L4
    active_l2_states: List[Dict[str, Any]] = []
    for e12 in l1_l2_edges:
        n_l1 = f"L1:{e12['compound']}"
        n_l2 = f"L2:{e12['microbe_name']}"
        _add_node_once(n_l1, "L1_Unabsorbed_Compound", e12["compound"])
        _add_node_once(n_l2, "L2_Gut_Microbe", e12["microbe_name"], taxid=e12["microbe_tid"])
        _add_or_max_edge(
            n_l1, n_l2, "L1_to_L2_MASI", e12["sign"], e12["weight"],
            genus_fallback=e12["is_genus_fallback"], pmid=e12["pmid"],
        )
        active_l2_states.append({
            "compound": e12["compound"],
            "l2_chain": e12["microbe_name"],
            "microbe_tid": e12["microbe_tid"],
            "microbe_name": e12["microbe_name"],
            "cum_sign": e12["sign"],
            "cum_weight": e12["weight"],
            "genus_fallback": e12["is_genus_fallback"],
            "cross_fed": False,
            "pmids": {e12["pmid"]} if e12["pmid"] else set(),
        })
        # Cross-feeding L2 -> L2 (1 hop bounded)
        for cf in l2_to_l2.get(e12["microbe_tid"], []):
            cf_w = e12["weight"] * cf["conf"] * cfg.cross_feeding_damping
            if cf_w < cfg.min_path_weight:
                continue
            n_l2_t = f"L2:{cf['target_name']}"
            _add_node_once(n_l2_t, "L2_Gut_Microbe", cf["target_name"], taxid=cf["target_tid"])
            _add_or_max_edge(n_l2, n_l2_t, "L2_to_L2_CrossFeeding", cf["sign"], cf["conf"], mechanism=cf["mechanism"])
            active_l2_states.append({
                "compound": e12["compound"],
                "l2_chain": f"{e12['microbe_name']}->{cf['target_name']}",
                "microbe_tid": cf["target_tid"],
                "microbe_name": cf["target_name"],
                "cum_sign": e12["sign"] * cf["sign"],
                "cum_weight": cf_w,
                "genus_fallback": e12["is_genus_fallback"],
                "cross_fed": True,
                "pmids": {e12["pmid"]} if e12["pmid"] else set(),
            })

    for st in active_l2_states:
        tid = st["microbe_tid"]
        n_l2 = f"L2:{st['microbe_name']}"

        # L2 -> L3 -> L4
        for e23 in l2_to_l3.get(tid, []):
            met = e23["metabolite"]
            w23 = st["cum_weight"] * e23["conf"] * cfg.hop_damping
            s23 = st["cum_sign"] * e23["sign"]
            if w23 < cfg.min_path_weight:
                continue
            n_l3 = f"L3:{met}"
            _add_node_once(n_l3, "L3_Microbial_Metabolite", met, metabolite_class=e23["met_class"])
            _add_or_max_edge(n_l2, n_l3, "L2_to_L3_gutMGene", e23["sign"], e23["conf"], pmid=e23["pmid"])

            for e34 in l3_to_l4.get(met, []):
                w34 = w23 * e34["conf"] * cfg.hop_damping
                if w34 < cfg.min_path_weight:
                    continue
                s34 = s23 * e34["sign"]
                gene = e34["gene"]
                n_l4 = f"L4:{gene}"
                _add_node_once(n_l4, "L4_Host_Gene", gene, tissue=e34["tissue"])
                _add_or_max_edge(n_l3, n_l4, "L3_to_L4_gutMGene", e34["sign"], e34["conf"], pmid=e34["pmid"])
                pmids = sorted(st["pmids"] | ({e23["pmid"]} if e23["pmid"] else set()) | ({e34["pmid"]} if e34["pmid"] else set()))
                path_records.append({
                    "l1_compound": st["compound"],
                    "l2_microbe_chain": st["l2_chain"],
                    "l3_metabolite": met,
                    "l4_gene": gene,
                    "path_type": "CrossFed_L1_L2_L2_L3_L4" if st["cross_fed"] else "Canonical_L1_L2_L3_L4",
                    "net_sign": int(s34),
                    "path_weight": round(float(w34), 4),
                    "is_genus_fallback": bool(st["genus_fallback"]),
                    "pmids": ";".join(pmids),
                })

        # Direct L2 -> L4
        for e24 in l2_to_l4.get(tid, []):
            w24 = st["cum_weight"] * e24["conf"] * cfg.hop_damping
            if w24 < cfg.min_path_weight:
                continue
            s24 = st["cum_sign"] * e24["sign"]
            gene = e24["gene"]
            n_l4 = f"L4:{gene}"
            _add_node_once(n_l4, "L4_Host_Gene", gene)
            _add_or_max_edge(n_l2, n_l4, "L2_to_L4_Direct", e24["sign"], e24["conf"], pmid=e24["pmid"])
            pmids = sorted(st["pmids"] | ({e24["pmid"]} if e24["pmid"] else set()))
            path_records.append({
                "l1_compound": st["compound"],
                "l2_microbe_chain": st["l2_chain"],
                "l3_metabolite": "Direct_Microbial_Contact",
                "l4_gene": gene,
                "path_type": "Direct_L1_L2_L4",
                "net_sign": int(s24),
                "path_weight": round(float(w24), 4),
                "is_genus_fallback": bool(st["genus_fallback"]),
                "pmids": ";".join(pmids),
            })

    paths_df = pd.DataFrame(path_records)
    if paths_df.empty:
        gut_genes_df = pd.DataFrame(columns=[
            "gene_symbol", "gut_prob", "gut_signed_score", "dominant_sign",
            "sign_coherence_index", "n_paths", "top_microbes", "top_metabolites",
            "has_genus_fallback", "pmids",
        ])
    else:
        paths_df = paths_df.sort_values("path_weight", ascending=False).reset_index(drop=True)
        gene_rows: List[Dict[str, Any]] = []
        for gsym, grp in paths_df.groupby("l4_gene", sort=False):
            weights = np.clip(grp["path_weight"].to_numpy(dtype=float), 0.0, 0.98)
            # Damped Noisy-OR so multi-path convergence saturates smoothly in (0, 1)
            gut_prob = float(1.0 - np.prod(1.0 - 0.55 * weights))
            w_pos = float(grp.loc[grp["net_sign"] > 0, "path_weight"].sum())
            w_neg = float(grp.loc[grp["net_sign"] < 0, "path_weight"].sum())
            w_tot = w_pos + w_neg + 1e-9
            sci = float(abs(w_pos - w_neg) / w_tot)
            net_dir = (w_pos - w_neg) / w_tot
            gut_signed = round(gut_prob * net_dir, 4)
            pmids = ";".join(sorted({p for s in grp["pmids"].astype(str) for p in s.split(";") if p}))
            gene_rows.append({
                "gene_symbol": gsym,
                "gut_prob": round(gut_prob, 4),
                "gut_signed_score": gut_signed,
                "dominant_sign": 1 if gut_signed >= 0 else -1,
                "sign_coherence_index": round(sci, 4),
                "n_paths": len(grp),
                "top_microbes": ";".join(list(dict.fromkeys(grp["l2_microbe_chain"].tolist()))[:4]),
                "top_metabolites": ";".join(list(dict.fromkeys(grp["l3_metabolite"].tolist()))[:4]),
                "has_genus_fallback": bool(grp["is_genus_fallback"].any()),
                "pmids": pmids,
            })
        gut_genes_df = pd.DataFrame(gene_rows).sort_values("gut_prob", ascending=False).reset_index(drop=True)

    graphml_path = out_dir / "gut_axis_multilayer.graphml"
    nx.write_graphml(_sanitize_graphml(G), str(graphml_path))

    paths_csv = out_dir / "gut_axis_paths.csv"
    genes_csv = out_dir / "gut_gene_scores.csv"
    paths_df.to_csv(paths_csv, index=False)
    gut_genes_df.to_csv(genes_csv, index=False)

    summary = {
        "strict_mode": cfg.strict_mode,
        "allow_genus_fallback": cfg.allow_genus_fallback,
        "n_l1_gut_compounds": len(l1_df),
        "n_graph_nodes": G.number_of_nodes(),
        "n_graph_edges": G.number_of_edges(),
        "n_propagated_paths": len(paths_df),
        "n_genus_fallback_paths": int(paths_df["is_genus_fallback"].sum()) if not paths_df.empty else 0,
        "n_gut_regulated_genes": len(gut_genes_df),
        "mean_sign_coherence_index": round(float(gut_genes_df["sign_coherence_index"].mean()), 4) if not gut_genes_df.empty else 0.0,
        "graphml_path": str(graphml_path),
        "gut_genes_csv": str(genes_csv),
    }
    (out_dir / "stage3_gut_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info(
        "Stage 3 완료 (strict=%s): 경로 %d개 -> 장내 축 조절 유전자 %d개 (평균 SCI=%.3f)",
        cfg.strict_mode, len(paths_df), len(gut_genes_df), summary["mean_sign_coherence_index"],
    )
    return gut_genes_df, paths_df, G, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 3: MASI v2.0 + gutMGene v2.0 Signed Multilayer Network")
    parser.add_argument("--stage1-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--strict", action="store_true", help="Disable Genus-level taxonomic fallback")
    args = parser.parse_args()

    cfg = GutAxisConfig(strict_mode=args.strict)
    run_stage3_pipeline(args.stage1_csv, args.out_dir, cfg)


if __name__ == "__main__":
    main()
