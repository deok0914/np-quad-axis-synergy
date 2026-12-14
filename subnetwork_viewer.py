"""
Interactive KEGG Pathway Subnetwork Viewer (Plotly & PyVis).
Extracts upstream Systemic compounds + downstream Gut Microbe-Metabolite chains
converging on any selected L5 KEGG pathway or top dual-axis pathways.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Dict, List, Optional, Set

import networkx as nx
import pandas as pd

from visualize_dual_wing_cytoscape import LAYER_COLOR_MAP, render_dual_wing_outputs


def extract_pathway_subnetwork(
    G: nx.DiGraph,
    pathway_id: Optional[str] = None,
) -> nx.DiGraph:
    if pathway_id is None:
        pnodes = [n for n, d in G.nodes(data=True) if str(d.get("layer")) == "L5_KEGG_Pathway"]
        if not pnodes:
            return G.copy()
        pathway_id = pnodes[0].replace("L5:", "")

    target_pnode = f"L5:{pathway_id}" if not pathway_id.startswith("L5:") else pathway_id
    if target_pnode not in G:
        return G.copy()

    keep: Set[str] = {target_pnode}
    # L4 genes attached to this pathway
    l4_genes = {u for u, _ in G.in_edges(target_pnode)}
    keep.update(l4_genes)

    # Walk upstream up to 3 hops to capture Systemic compounds & L3->L2->L1 gut chains
    frontier = set(l4_genes)
    for _ in range(3):
        prev_hop: Set[str] = set()
        for node in frontier:
            for pred, _ in G.in_edges(node):
                if str(G.nodes[pred].get("layer")) != "L5_KEGG_Pathway":
                    prev_hop.add(pred)
        keep.update(prev_hop)
        frontier = prev_hop

    return G.subgraph(keep).copy()


def build_pyvis_subnetwork_html(
    graphml_path: Path,
    out_html: Path,
    pathway_id: Optional[str] = None,
) -> Path:
    out_html.parent.mkdir(parents=True, exist_ok=True)
    G = nx.read_graphml(str(graphml_path))
    if not isinstance(G, nx.DiGraph):
        G = nx.DiGraph(G)
    subG = extract_pathway_subnetwork(G, pathway_id)

    try:
        from pyvis.network import Network
        net = Network(height="680px", width="100%", directed=True, bgcolor="#ffffff", font_color="#0f172a")
        net.barnes_hut(gravity=-3800, central_gravity=0.25, spring_length=135)
        for n, attrs in subG.nodes(data=True):
            layer = str(attrs.get("layer", "L4_Host_Gene"))
            role = str(attrs.get("axis_role", ""))
            if layer == "L4_Host_Gene":
                ckey = (
                    "L4_Dual_Convergent" if role == "Dual_Convergent_Hub"
                    else ("L4_Systemic_Only" if role == "Systemic_Only" else "L4_Gut_Only")
                )
            else:
                ckey = layer if layer in LAYER_COLOR_MAP else "L4_Gut_Only"
            label = str(attrs.get("label", n))
            size = 28 if ckey in ("L4_Dual_Convergent", "L5_KEGG_Pathway") else 18
            title = f"{label} | Layer: {ckey}"
            net.add_node(str(n), label=label[:22], title=title, color=LAYER_COLOR_MAP[ckey], size=size)

        for u, v, eattrs in subG.edges(data=True):
            sign = int(float(eattrs.get("sign", 1)))
            color = "#2563eb" if sign >= 0 else "#ef4444"
            net.add_edge(str(u), str(v), color=color, width=1.6, title=str(eattrs.get("edge_type", "")))

        net.write_html(str(out_html))
    except Exception:
        # Clean Plotly fallback if PyVis template fails
        tmp_dir = out_html.parent / "_sub_tmp"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        sub_gml = tmp_dir / "sub.graphml"
        nx.write_graphml(subG, str(sub_gml))
        res = render_dual_wing_outputs(sub_gml, tmp_dir)
        out_html.write_text(Path(res["html_path"]).read_text(encoding="utf-8"), encoding="utf-8")
    return out_html


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate Interactive KEGG Pathway Subnetwork HTML")
    parser.add_argument("--graphml", type=Path, required=True)
    parser.add_argument("--out-html", type=Path, required=True)
    parser.add_argument("--pathway-id", type=str, default=None)
    args = parser.parse_args()
    build_pyvis_subnetwork_html(args.graphml, args.out_html, args.pathway_id)


if __name__ == "__main__":
    main()
