"""
Stage 4B: Dual-Wing Layout Visualization (Cytoscape Desktop + Standalone Interactive Plotly/HTML + High-DPI PNG).
Arranges nodes across canonical dual-axis layers from Left (Systemic Wing) to Center (Convergent Host Genes & KEGG)
to Right (Microbial Metabolites, Gut Microbes, and Unabsorbed Glycosides/Polysaccharides).
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import plotly.graph_objects as go

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage4_visualize")


LAYER_X_MAP = {
    "L1_Systemic_Bioavailable": -3.2,
    "L4_Systemic_Only": -1.6,
    "L4_Dual_Convergent": 0.0,
    "L5_KEGG_Pathway": 0.0,
    "L4_Gut_Only": 1.5,
    "L3_Microbial_Metabolite": 2.7,
    "L2_Gut_Microbe": 3.9,
    "L1_Unabsorbed_Compound": 5.1,
}

LAYER_COLOR_MAP = {
    "L1_Systemic_Bioavailable": "#5B7FA6",
    "L4_Systemic_Only": "#3C5488",
    "L4_Dual_Convergent": "#C84B31",
    "L5_KEGG_Pathway": "#5E6B8C",
    "L4_Gut_Only": "#1F7A6E",
    "L3_Microbial_Metabolite": "#359688",
    "L2_Gut_Microbe": "#2F855A",
    "L1_Unabsorbed_Compound": "#8C6D46",
}


def compute_dual_wing_positions(G: nx.DiGraph) -> Tuple[Dict[str, Tuple[float, float]], Dict[str, str]]:
    buckets: Dict[str, List[str]] = {k: [] for k in LAYER_X_MAP}
    node_bucket: Dict[str, str] = {}

    for n, attrs in G.nodes(data=True):
        layer = str(attrs.get("layer", ""))
        role = str(attrs.get("axis_role", ""))
        if layer == "L4_Host_Gene":
            if role == "Dual_Convergent_Hub":
                b = "L4_Dual_Convergent"
            elif role == "Systemic_Only":
                b = "L4_Systemic_Only"
            else:
                b = "L4_Gut_Only"
        elif layer in buckets:
            b = layer
        else:
            b = "L4_Gut_Only"
        buckets[b].append(n)
        node_bucket[n] = b

    pos: Dict[str, Tuple[float, float]] = {}
    for b, nlist in buckets.items():
        if not nlist:
            continue
        nlist_sorted = sorted(nlist)
        x = LAYER_X_MAP[b]
        if b == "L5_KEGG_Pathway":
            # Place KEGG pathways below/above center convergent hubs
            ys = np.linspace(-5.8, -3.3, len(nlist_sorted)) if len(nlist_sorted) > 1 else np.array([-4.5])
        elif b == "L4_Dual_Convergent":
            ys = np.linspace(0.2, 4.8, len(nlist_sorted)) if len(nlist_sorted) > 1 else np.array([2.5])
        else:
            ys = np.linspace(-4.5, 4.8, len(nlist_sorted)) if len(nlist_sorted) > 1 else np.array([0.0])
        for nid, y in zip(nlist_sorted, ys):
            pos[nid] = (float(x), float(y))
    return pos, node_bucket


def render_dual_wing_outputs(
    graphml_path: Path,
    out_dir: Path,
    try_cytoscape_desktop: bool = False,
) -> Dict[str, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    G = nx.read_graphml(str(graphml_path))
    if not isinstance(G, nx.DiGraph):
        G = nx.DiGraph(G)

    pos, node_bucket = compute_dual_wing_positions(G)

    # 1. High-DPI Static PNG for Self-Contained Base64 HTML Report & Manuscript
    fig, ax = plt.subplots(figsize=(14, 8.2), dpi=180)
    ax.set_facecolor("#f8fafc")

    for u, v, eattrs in G.edges(data=True):
        if u not in pos or v not in pos:
            continue
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        sign = int(float(eattrs.get("sign", 1)))
        ecolor = "#94a3b8" if str(eattrs.get("edge_type", "")) == "L4_to_L5_KEGG" else ("#2563eb" if sign >= 0 else "#ef4444")
        ls = ":" if str(eattrs.get("edge_type", "")) == "L4_to_L5_KEGG" else ("-" if sign >= 0 else "--")
        ax.plot([x0, x1], [y0, y1], color=ecolor, linestyle=ls, alpha=0.33, linewidth=0.9, zorder=1)

    legend_labels = {
        "L1_Systemic_Bioavailable": "Systemic Bioavailable / Cleaved Aglycones",
        "L4_Systemic_Only": "Systemic-Only Host Targets",
        "L4_Dual_Convergent": "Dual-Axis Convergent Host Hubs (L4)",
        "L5_KEGG_Pathway": "Co-Targeted KEGG Pathways (L5)",
        "L4_Gut_Only": "Gut-Axis Host Targets",
        "L3_Microbial_Metabolite": "Gut Signaling Metabolites (L3)",
        "L2_Gut_Microbe": "Gut Microbiota Species (L2)",
        "L1_Unabsorbed_Compound": "Unabsorbed Glycosides / Glycans (L1)",
    }

    for b, label_txt in legend_labels.items():
        bnodes = [n for n, nb in node_bucket.items() if nb == b and n in pos]
        if not bnodes:
            continue
        xs = [pos[n][0] for n in bnodes]
        ys = [pos[n][1] for n in bnodes]
        sz = 230 if b in ("L4_Dual_Convergent", "L5_KEGG_Pathway") else 125
        ax.scatter(xs, ys, s=sz, c=LAYER_COLOR_MAP[b], label=label_txt, edgecolors="white", linewidths=1.1, zorder=3)
        for n in bnodes:
            lbl = str(G.nodes[n].get("label", n)).split(" (")[0]
            if len(lbl) > 22:
                lbl = lbl[:20] + ".."
            ax.text(pos[n][0], pos[n][1] + 0.17, lbl, fontsize=7.2, ha="center", va="bottom", color="#0f172a", zorder=4)

    ax.set_title("Dual-Wing Multilayer Synergy Architecture (Systemic Wing <-> Host L4/L5 <-> Gut Microbiome Wing)", fontsize=12.5, fontweight="bold", pad=12)
    ax.set_xlim(-4.1, 6.0)
    ax.set_ylim(-6.5, 5.7)
    ax.axis("off")
    ax.legend(loc="lower left", ncol=2, fontsize=8, frameon=True, facecolor="white", framealpha=0.92)
    plt.tight_layout()
    png_path = out_dir / "dual_wing_network.png"
    fig.savefig(png_path, dpi=180)
    plt.close(fig)

    # 2. Interactive Plotly Dual-Wing Explorer HTML
    edge_pos_x, edge_pos_y = [], []
    edge_neg_x, edge_neg_y = [], []
    for u, v, eattrs in G.edges(data=True):
        if u not in pos or v not in pos:
            continue
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        sign = int(float(eattrs.get("sign", 1)))
        if sign >= 0:
            edge_pos_x.extend([x0, x1, None])
            edge_pos_y.extend([y0, y1, None])
        else:
            edge_neg_x.extend([x0, x1, None])
            edge_neg_y.extend([y0, y1, None])

    traces: List[Any] = []
    if edge_pos_x:
        traces.append(go.Scatter(
            x=edge_pos_x, y=edge_pos_y, mode="lines",
            line=dict(width=1.1, color="rgba(37, 99, 235, 0.32)"),
            hoverinfo="none", name="Activation / Pathway Link (+)",
        ))
    if edge_neg_x:
        traces.append(go.Scatter(
            x=edge_neg_x, y=edge_neg_y, mode="lines",
            line=dict(width=1.1, color="rgba(239, 68, 68, 0.35)", dash="dot"),
            hoverinfo="none", name="Inhibition / Suppression (-)",
        ))

    for b, label_txt in legend_labels.items():
        bnodes = [n for n, nb in node_bucket.items() if nb == b and n in pos]
        if not bnodes:
            continue
        xs = [pos[n][0] for n in bnodes]
        ys = [pos[n][1] for n in bnodes]
        texts = [str(G.nodes[n].get("label", n)) for n in bnodes]
        hovers = []
        for n in bnodes:
            at = G.nodes[n]
            extra = []
            if "p_sys" in at:
                extra.append(f"P_sys={float(at['p_sys']):.3f}, P_gut={float(at.get('p_gut', 0)):.3f}")
            if "harmonic_synergy_score" in at:
                extra.append(f"Harmonic Synergy={float(at['harmonic_synergy_score']):.3f}")
            if "pcsi_score" in at:
                extra.append(f"PCSI={float(at['pcsi_score']):.4f}")
            hovers.append(f"<b>{at.get('label', n)}</b><br>Layer: {label_txt}" + ("<br>" + "<br>".join(extra) if extra else ""))
        traces.append(go.Scatter(
            x=xs, y=ys, mode="markers+text",
            text=[t.split(" (")[0][:18] for t in texts],
            textposition="top center",
            textfont=dict(size=10),
            hovertext=hovers,
            hoverinfo="text",
            marker=dict(
                size=18 if b in ("L4_Dual_Convergent", "L5_KEGG_Pathway") else 13,
                color=LAYER_COLOR_MAP[b],
                line=dict(width=1.5, color="white"),
            ),
            name=label_txt,
        ))

    pfig = go.Figure(data=traces)
    pfig.update_layout(
        title="Interactive Dual-Wing Synergy Network (Systemic Absorption Wing vs Gut Microbiome Wing)",
        template="plotly_white",
        height=740,
        xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
        legend=dict(orientation="h", yanchor="bottom", y=-0.12, xanchor="center", x=0.5),
        margin=dict(l=20, r=20, t=55, b=70),
    )
    html_path = out_dir / "dual_wing_interactive.html"
    pfig.write_html(str(html_path), include_plotlyjs="cdn")

    cyto_status = "skipped"
    if try_cytoscape_desktop:
        try:
            import py4cytoscape as p4c  # type: ignore
            p4c.cytoscape_ping()
            p4c.create_network_from_networkx(G, title="NP_Dual_Axis_Synergy")
            cyto_status = "synced_to_cytoscape_desktop"
        except Exception as exc:
            cyto_status = f"cytoscape_desktop_not_running ({exc})"

    logger.info("Stage 4 시각화 완료: PNG=%s | HTML=%s | Cytoscape=%s", png_path, html_path, cyto_status)
    return {
        "png_path": str(png_path),
        "html_path": str(html_path),
        "cytoscape_status": cyto_status,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 4B: Visualize Dual-Wing Synergy Network")
    parser.add_argument("--graphml", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--cytoscape", action="store_true")
    args = parser.parse_args()
    render_dual_wing_outputs(args.graphml, args.out_dir, args.cytoscape)


if __name__ == "__main__":
    main()
