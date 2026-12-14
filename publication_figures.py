"""
Nature Portfolio & Clinical Editorial Bioinformatics Visualization Engine (`publication_figures.py` — v4.0).
Complete ground-up rebuild eliminating legacy matplotlib/Plotly defaults in favor of:
  1. `cytoscape_web_studio.html`: Editorial White-Paper Cytoscape.js 3.29 Network Studio with NPG palette,
     collision-free stratified coordinates, `->` activation / `-|` T-bar inhibition glyphs, live right-hand
     Mechanism Inspector Drawer, `<dialog closedby="any">` feedback, and 300-DPI publication PNG export.
  2. `sankey_mechanism_flow.html`: Custom Pure Vector SVG + Interactive JS 5-Stratum Alluvial Ribbon Engine
     (`ggalluvial` / Nature Microbiology style) with smooth cubic Bezier gradients, full untruncated labels,
     end-to-end multi-hop causal chain highlighting, and Vector SVG + 300-DPI PNG export.
  3. `kegg_enrichment_publication.svg` (+ `.png`) & `kegg_official_map_viewer.html`:
     `clusterProfiler::enrichplot` Dot-Stem Plot + Editorial Decomposed Wing Co-Targeting Strip & tabular PCSI,
     paired with `nan`-safe Official KEGG Pathway Color-Overlay Studio.
  4. `string_ppi_publication.svg` (+ `.png`):
     `ggraph`/`circlize`-inspired Concentric-Crescent Collision-Free Interactome + Cleveland Centrality Lollipop
     + Smooth Gaussian KDE Menche s_AB Separation Curve.
  5. `dual_axis_heatmap_matrix.svg` (+ `.png`):
     Bioconductor `ComplexHeatmap`-style Multi-Track Matrix (Role Annotation Strip + White-Grid Slate Matrix
     + Marginal Joint-Activity Barplot).
"""

from __future__ import annotations

import gzip
import hashlib
import html
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple
from urllib.parse import quote

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.path import Path as MplPath
import matplotlib.patches as mpatches
import networkx as nx
import numpy as np
import pandas as pd
import requests
from scipy.stats import gaussian_kde

from nature_figure_theme import (
    CMAP_FDR,
    CMAP_HEATMAP,
    NPG,
    add_panel_header,
    apply_nature_rcparams,
    save_nature_figure,
    style_axis,
)

logger = logging.getLogger("publication_figures")


def _clean_gene_tokens(raw_val: Any) -> List[str]:
    """Splits semicolon-separated gene strings safely, stripping pandas NaN / 'nan' artifacts."""
    if raw_val is None or (isinstance(raw_val, float) and np.isnan(raw_val)):
        return []
    tokens = []
    for tok in str(raw_val).split(";"):
        g = tok.strip()
        if g and g.lower() not in {"nan", "none", "null", "-"}:
            tokens.append(g)
    return tokens


def fetch_string_ppi_subnetwork(
    genes: List[str],
    project_root: Path,
    online_string: bool = True,
    min_score: int = 450,
) -> Tuple[nx.Graph, str]:
    """Fetches human protein-protein interactions for `genes` from STRING v12.0 REST API
    (cached on disk), falling back cleanly to local `9606.protein.*.v12.0.txt.gz` when offline."""
    clean_genes = sorted({str(g).strip().upper() for g in genes if str(g).strip() and str(g).strip().lower() != "nan"})
    G = nx.Graph()
    for g in clean_genes:
        G.add_node(g)
    if len(clean_genes) < 2:
        return G, "minimal_set"

    cache_dir = project_root / "data/cache/string_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    key = hashlib.md5(("|".join(clean_genes) + f":{min_score}").encode("utf-8")).hexdigest()[:16]
    cache_file = cache_dir / f"string_net_{key}.json"

    records: List[Dict[str, Any]] = []
    source_tag = "STRING v12.0 Local"

    if cache_file.is_file():
        try:
            records = json.loads(cache_file.read_text(encoding="utf-8"))
            source_tag = "STRING v12.0 (Cached)"
        except Exception:
            records = []
    elif online_string:
        try:
            resp = requests.post(
                "https://string-db.org/api/json/network",
                data={
                    "identifiers": "%0d".join(clean_genes[:120]),
                    "species": 9606,
                    "required_score": min_score,
                    "caller_identity": "np_quad_axis_synergy_v4",
                },
                timeout=9,
            )
            if resp.status_code == 200:
                data = resp.json()
                if isinstance(data, list) and len(data) > 0:
                    records = data
                    cache_file.write_text(json.dumps(records, ensure_ascii=False), encoding="utf-8")
                    source_tag = "STRING v12.0 Live"
        except Exception as exc:
            logger.info("STRING API 오프라인 폴백: %s", exc)

    if records:
        gene_set = set(clean_genes)
        for rec in records:
            ga = str(rec.get("preferredName_A", "")).upper()
            gb = str(rec.get("preferredName_B", "")).upper()
            sc = float(rec.get("score", 0.5))
            if sc > 1.5:
                sc = sc / 1000.0
            if ga in gene_set and gb in gene_set and ga != gb:
                G.add_edge(ga, gb, weight=round(sc, 3))

    if G.number_of_edges() < 3:
        info_gz = project_root / "data/raw/ppi/9606.protein.info.v12.0.txt.gz"
        links_gz = project_root / "data/raw/ppi/9606.protein.links.v12.0.txt.gz"
        if info_gz.is_file() and links_gz.is_file():
            ensp_to_sym: Dict[str, str] = {}
            with gzip.open(info_gz, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if not line.startswith("#") and "\t" in line:
                        p = line.rstrip("\n").split("\t")
                        ensp_to_sym[p[0]] = p[1].upper()
            gene_set = set(clean_genes)
            with gzip.open(links_gz, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("protein1"):
                        continue
                    p = line.split()
                    if len(p) >= 3 and int(float(p[2])) >= min_score:
                        u = ensp_to_sym.get(p[0], "")
                        v = ensp_to_sym.get(p[1], "")
                        if u in gene_set and v in gene_set and u != v:
                            G.add_edge(u, v, weight=round(float(p[2]) / 1000.0, 3))
    return G, source_tag


def render_string_ppi_publication_figure(
    l4_df: pd.DataFrame,
    ppi_net: nx.Graph,
    ppi_source: str,
    stage5_dir: Path,
    out_png: Path,
) -> Dict[str, Any]:
    """Renders a 3-Panel Nature Systems Biology Figure:
    (a) Concentric-Crescent Collision-Free Interactome (`ggraph`/`circlize` style),
    (b) Cleveland Dual-Centrality Lollipop,
    (c) Smooth Gaussian KDE Menche s_AB Topological Separation."""
    apply_nature_rcparams()
    role_map = {str(r["gene_symbol"]): str(r["axis_role"]) for _, r in l4_df.iterrows()}
    harm_map = {str(r["gene_symbol"]): float(r["harmonic_synergy_score"]) for _, r in l4_df.iterrows()}

    deg_cent = nx.degree_centrality(ppi_net) if len(ppi_net) > 1 else {n: 0.0 for n in ppi_net}
    btw_cent = nx.betweenness_centrality(ppi_net, weight="weight") if len(ppi_net) > 2 else {n: 0.0 for n in ppi_net}

    cluster_id: Dict[str, int] = {}
    if ppi_net.number_of_edges() > 0:
        comms = list(nx.community.greedy_modularity_communities(ppi_net, weight="weight"))
        for cid, cset in enumerate(comms):
            for n in cset:
                cluster_id[str(n)] = cid
    for n in ppi_net.nodes():
        cluster_id.setdefault(str(n), 0)

    role_colors = {
        "Dual_Convergent_Hub": NPG["hub"],
        "Systemic_Only": NPG["sys_mid"],
        "Gut_Axis_Only": NPG["gut"],
    }

    fig = plt.figure(figsize=(15.4, 5.1), dpi=300)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 0.92, 0.92], wspace=0.28)

    # --- Panel a: Stratified Concentric-Crescent Interactome (Zero Label Overlap) ---
    ax0 = fig.add_subplot(gs[0, 0])
    active_G = ppi_net.copy()
    isolates = [n for n, d in active_G.degree() if d == 0 and role_map.get(n) != "Dual_Convergent_Hub"]
    if len(active_G) - len(isolates) >= 6:
        active_G.remove_nodes_from(isolates)

    # Cap visual display to top 28 connected genes so every label is 100% legible
    if len(active_G) > 28:
        keep_nodes = sorted(
            active_G.nodes(),
            key=lambda n: (role_map.get(n) == "Dual_Convergent_Hub", deg_cent.get(n, 0.0)),
            reverse=True,
        )[:28]
        active_G = active_G.subgraph(keep_nodes).copy()

    hubs = sorted([n for n in active_G.nodes() if role_map.get(n) == "Dual_Convergent_Hub"], key=lambda x: -deg_cent.get(x, 0))
    sys_nodes = sorted([n for n in active_G.nodes() if role_map.get(n) == "Systemic_Only"], key=lambda x: -deg_cent.get(x, 0))
    gut_nodes = sorted([n for n in active_G.nodes() if role_map.get(n) == "Gut_Axis_Only"], key=lambda x: -deg_cent.get(x, 0))

    pos: Dict[str, Tuple[float, float]] = {}
    label_pos: Dict[str, Tuple[float, float, str]] = {}

    # Inner Synergy Core Ring (r = 0.30)
    if len(hubs) == 1:
        pos[hubs[0]] = (0.0, 0.0)
        label_pos[hubs[0]] = (0.0, 0.13, "center")
    elif len(hubs) > 1:
        angles = np.linspace(np.pi / 2, np.pi / 2 + 2 * np.pi, len(hubs), endpoint=False)
        r_core = 0.30 if len(hubs) <= 6 else 0.36
        for n, ang in zip(hubs, angles):
            pos[n] = (float(r_core * np.cos(ang)), float(r_core * np.sin(ang)))
            label_pos[n] = (float((r_core + 0.13) * np.cos(ang)), float((r_core + 0.13) * np.sin(ang)), "center")

    # Left Crescent: Systemic Blood Wing (angles 104° .. 256°, r = 0.92)
    if sys_nodes:
        angs = np.linspace(np.deg2rad(104), np.deg2rad(256), len(sys_nodes)) if len(sys_nodes) > 1 else [np.pi]
        for n, ang in zip(sys_nodes, angs):
            pos[n] = (float(0.92 * np.cos(ang)), float(0.92 * np.sin(ang)))
            label_pos[n] = (float(1.03 * np.cos(ang)), float(1.03 * np.sin(ang)), "right")

    # Right Crescent: Gut Microbiome Wing (angles 76° .. -76°, r = 0.92)
    if gut_nodes:
        angs = np.linspace(np.deg2rad(76), np.deg2rad(-76), len(gut_nodes)) if len(gut_nodes) > 1 else [0.0]
        for n, ang in zip(gut_nodes, angs):
            pos[n] = (float(0.92 * np.cos(ang)), float(0.92 * np.sin(ang)))
            label_pos[n] = (float(1.03 * np.cos(ang)), float(1.03 * np.sin(ang)), "left")

    # Subtle architectural guide rings
    guide_outer = mpatches.Circle((0, 0), 0.92, fill=False, edgecolor="#E5E9F0", linewidth=0.75, linestyle="--", zorder=1)
    guide_inner = mpatches.Circle((0, 0), 0.32, facecolor="#FCEEEB", edgecolor="#F2D4CE", linewidth=0.7, alpha=0.45, zorder=1)
    ax0.add_patch(guide_outer)
    if hubs:
        ax0.add_patch(guide_inner)

    # Curved Quadratic Bezier Chords
    for u, v, ed in active_G.edges(data=True):
        if u not in pos or v not in pos:
            continue
        w = float(ed.get("weight", 0.55))
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        is_hub_edge = "Dual_Convergent_Hub" in (role_map.get(u), role_map.get(v))
        is_cross = role_map.get(u) != role_map.get(v)
        ec = NPG["hub"] if is_hub_edge else (NPG["sys"] if is_cross else "#CBD5E1")
        alpha = 0.44 if is_hub_edge else (0.28 if is_cross else 0.24)
        lw = 0.65 + 1.45 * max(0.0, w - 0.4)
        ctrl = (0.18 * (x0 + x1), 0.18 * (y0 + y1))
        curve = MplPath([(x0, y0), ctrl, (x1, y1)], [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3])
        patch = mpatches.PathPatch(curve, facecolor="none", edgecolor=ec, lw=lw, alpha=alpha, zorder=2)
        ax0.add_patch(patch)

    # Nodes & Radial Collision-Free Gene Symbols
    for n in active_G.nodes():
        if n not in pos:
            continue
        role = role_map.get(n, "Systemic_Only")
        x, y = pos[n]
        c = role_colors.get(role, NPG["sys_mid"])
        sz = 85 + 280 * deg_cent.get(n, 0.0) + (75 if role == "Dual_Convergent_Hub" else 0)
        ax0.scatter([x], [y], s=sz, color=c, edgecolors="#FFFFFF", linewidths=1.3, zorder=4)
        if role == "Dual_Convergent_Hub":
            ax0.scatter([x], [y], s=sz + 65, facecolors="none", edgecolors=NPG["hub"], linewidths=0.85, alpha=0.55, zorder=3)

        lx, ly, ha = label_pos[n]
        ax0.text(
            lx, ly, n,
            fontsize=7.6 if role == "Dual_Convergent_Hub" else 7.1,
            fontweight="bold" if role == "Dual_Convergent_Hub" else "medium",
            color=NPG["ink"] if role != "Dual_Convergent_Hub" else NPG["hub"],
            ha=ha, va="center", zorder=5,
            bbox=dict(boxstyle="round,pad=0.10", fc="#FFFFFF", ec="none", alpha=0.78) if ha == "center" else None,
        )

    ax0.text(-0.95, 1.15, "Systemic Wing", fontsize=7.6, fontweight="bold", color=NPG["sys"], ha="left")
    ax0.text(0.0, 1.15, "Synergy Core", fontsize=7.6, fontweight="bold", color=NPG["hub"], ha="center")
    ax0.text(0.95, 1.15, "Gut-Microbiome Wing", fontsize=7.6, fontweight="bold", color=NPG["gut"], ha="right")

    legend_els = [
        Line2D([0], [0], marker="o", color="none", label="Dual-Convergent Hub", markerfacecolor=NPG["hub"], markeredgecolor="#FFFFFF", markersize=7.5),
        Line2D([0], [0], marker="o", color="none", label="Systemic Target", markerfacecolor=NPG["sys_mid"], markeredgecolor="#FFFFFF", markersize=6.8),
        Line2D([0], [0], marker="o", color="none", label="Gut-Axis Target", markerfacecolor=NPG["gut"], markeredgecolor="#FFFFFF", markersize=6.8),
    ]
    ax0.legend(handles=legend_els, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=3, fontsize=7.3, columnspacing=1.0, handletextpad=0.3)
    ax0.set_xlim(-1.46, 1.46)
    ax0.set_ylim(-1.20, 1.24)
    ax0.axis("off")
    add_panel_header(
        ax0, "a", "Human STRING v12.0 interactome topology",
        f"{ppi_source} · |V|={ppi_net.number_of_nodes()}, |E|={ppi_net.number_of_edges()} (size = degree centrality)",
        x_offset=-0.01, y_offset=1.06,
    )

    # --- Panel b: Cleveland Centrality Lollipop ---
    ax1 = fig.add_subplot(gs[0, 1])
    hub_rows = [
        {
            "gene": n,
            "degree_c": deg_cent.get(n, 0.0),
            "betweenness_c": btw_cent.get(n, 0.0),
            "role": role_map.get(n, "Systemic_Only"),
            "harm": harm_map.get(n, 0.0),
        }
        for n in ppi_net.nodes()
    ]
    hdf = pd.DataFrame(hub_rows).sort_values(["degree_c", "betweenness_c"], ascending=[True, True]).tail(13)
    y_idx = np.arange(len(hdf))
    bcolors = [role_colors.get(r, NPG["sys_mid"]) for r in hdf["role"]]

    style_axis(ax1, grid_axis="x")
    ax1.hlines(y=y_idx, xmin=0, xmax=hdf["degree_c"], color="#CBD5E1", linewidth=1.25, zorder=2)
    ax1.scatter(
        hdf["degree_c"], y_idx, color=bcolors,
        s=48 + 185 * hdf["betweenness_c"], zorder=4, edgecolors="#FFFFFF", linewidths=0.9,
    )
    max_dc = max(float(hdf["degree_c"].max()) if not hdf.empty else 0.5, 0.25)
    for idx, (_, r) in enumerate(hdf.iterrows()):
        ax1.text(
            float(r["degree_c"]) + max_dc * 0.035, idx,
            f"{r['degree_c']:.2f}", va="center", ha="left", fontsize=7.3, color=NPG["slate_text"],
        )
    ax1.set_yticks(y_idx)
    ax1.set_yticklabels(hdf["gene"], fontsize=7.9, fontweight="semibold")
    ax1.set_xlim(0, max_dc * 1.22)
    ax1.set_xlabel("Degree centrality (circle area = betweenness)")
    add_panel_header(
        ax1, "b", "Top interactome bottleneck & hub ranking",
        "Color denotes wing membership; area reflects bridging betweenness",
        y_offset=1.09,
    )

    # --- Panel c: Smooth Gaussian KDE Menche Topological Separation ---
    ax2 = fig.add_subplot(gs[0, 2])
    style_axis(ax2, grid_axis="x")
    null_csv = stage5_dir / "ppi_separation_null_dist.csv"
    sum_csv = stage5_dir / "ppi_separation_summary.csv"
    if null_csv.is_file() and sum_csv.is_file():
        ndf = pd.read_csv(null_csv)
        sdf = pd.read_csv(sum_csv)
        arr = ndf[ndf.columns[0]].dropna().to_numpy(dtype=float)
        r0 = sdf.iloc[0]
        obs = float(r0["s_AB_observed"])
        if len(arr) > 10 and np.std(arr) > 1e-6:
            pad = max(0.14, 0.35 * float(np.std(arr)))
            xs = np.linspace(min(arr.min(), obs, -0.05) - pad, max(arr.max(), obs, 0.12) + pad, 260)
            kde = gaussian_kde(arr, bw_method=0.36)
            ys = kde(xs)
            ax2.fill_between(xs, 0, ys, color=NPG["sys_tint"], alpha=0.85, label="Degree-matched null")
            ax2.fill_between(xs, 0, ys, where=(xs <= obs), color=NPG["hub_tint"], alpha=0.95, label="Empirical left tail")
            ax2.plot(xs, ys, color=NPG["sys"], linewidth=1.6, zorder=3)
            y_top = float(ys.max()) * 1.18
            ax2.set_ylim(0, y_top)
        else:
            y_top = 1.0
        ax2.axvline(0.0, color=NPG["spine"], linestyle=":", linewidth=1.0, zorder=2)
        ax2.axvline(obs, color=NPG["hub"], linestyle="-", linewidth=1.9, zorder=4, label=f"Observed s_AB = {obs:.3f}")
        ax2.set_xlabel("Menche separation s_AB (< 0: shared neighborhood)")
        ax2.set_ylabel("Null density")
        ax2.legend(loc="upper right", fontsize=7.2)
        add_panel_header(
            ax2, "c", "Degree-preserving interactome separation",
            f"s_AB = {obs:.3f} · Z = {r0['z_score']:.2f} · p = {r0['p_empirical_left']:.4f}",
            y_offset=1.09,
        )

    png_out, svg_out = save_nature_figure(fig, out_png)
    plt.close(fig)
    return {
        "degree_centrality": deg_cent,
        "betweenness_centrality": btw_cent,
        "clusters": cluster_id,
        "ppi_edges": ppi_net.number_of_edges(),
        "svg_path": str(svg_out),
    }


def render_kegg_publication_figures(
    l4_df: pd.DataFrame,
    l5_df: pd.DataFrame,
    out_dir: Path,
) -> Dict[str, str]:
    """Generates Nature `clusterProfiler::enrichplot` + Editorial Decomposed Wing Bar SVG/PNG
    and `nan`-safe Editorial Official KEGG Color-Overlay Map Studio HTML."""
    apply_nature_rcparams()
    out_dir.mkdir(parents=True, exist_ok=True)
    png_path = out_dir / "kegg_enrichment_publication.png"
    map_html = out_dir / "kegg_official_map_viewer.html"

    if l5_df.empty:
        return {"png_path": "", "svg_path": "", "official_map_html": ""}

    top_df = l5_df.head(11).iloc[::-1].copy()
    top_df["gene_ratio"] = top_df["n_union_hits"] / top_df["pathway_size"].clip(lower=1)
    top_df["neg_log10_fdr"] = -np.log10(top_df["fdr_union"].clip(lower=1e-16))
    top_df["sys_only_hits"] = (top_df["n_sys_hits"] - top_df["n_shared_convergent_hits"]).clip(lower=0)
    top_df["gut_only_hits"] = (top_df["n_gut_hits"] - top_df["n_shared_convergent_hits"]).clip(lower=0)

    fig = plt.figure(figsize=(14.6, 5.4), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.26)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    y_pos = np.arange(len(top_df))

    # --- Panel a: clusterProfiler / enrichplot Dot-Stem Plot ---
    style_axis(ax0, grid_axis="x")
    ax0.hlines(y=y_pos, xmin=0, xmax=top_df["gene_ratio"], color="#DCE2EA", linewidth=1.05, zorder=2)
    sc = ax0.scatter(
        top_df["gene_ratio"],
        y_pos,
        s=top_df["n_union_hits"] * 26 + 38,
        c=top_df["neg_log10_fdr"],
        cmap=CMAP_FDR,
        edgecolors=NPG["charcoal"],
        linewidths=0.75,
        zorder=4,
    )
    cbar = plt.colorbar(sc, ax=ax0, pad=0.025, fraction=0.032, aspect=24)
    cbar.outline.set_linewidth(0.5)
    cbar.outline.set_edgecolor(NPG["spine"])
    cbar.set_label("-log10(BH-FDR)", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.2)

    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(
        [f"{r['pathway_name']} ({r['pathway_id']})" for _, r in top_df.iterrows()],
        fontsize=8.0,
        fontweight="medium",
    )
    max_gr = float(top_df["gene_ratio"].max())
    ax0.set_xlim(0, max_gr * 1.15)
    ax0.set_xlabel("Gene ratio (targeted pathway members / pathway size)")

    # Hit-count size legend
    size_handles = [
        Line2D([0], [0], marker="o", color="none", label=f"{cnt} genes",
               markerfacecolor="#D8DADF", markeredgecolor=NPG["charcoal"],
               markersize=np.sqrt(cnt * 26 + 38) * 0.46)
        for cnt in (3, 6, 9)
    ]
    ax0.legend(handles=size_handles, loc="lower right", title="Hit count", title_fontsize=7.3, fontsize=7.2)
    add_panel_header(
        ax0, "a", "KEGG pathway over-representation & gene ratio",
        "Benjamini-Hochberg FDR hypergeometric test across unified L4 targets",
        y_offset=1.08,
    )

    # --- Panel b: Editorial Decomposed Wing Co-Targeting Bar + Right-Aligned Tabular PCSI ---
    style_axis(ax1, grid_axis="x")
    bar_h = 0.44
    ax1.barh(y_pos, top_df["sys_only_hits"], height=bar_h, color=NPG["sys_mid"], edgecolor="#FFFFFF", linewidth=0.9, label="Systemic only")
    ax1.barh(
        y_pos, top_df["n_shared_convergent_hits"], left=top_df["sys_only_hits"],
        height=bar_h, color=NPG["hub"], edgecolor="#FFFFFF", linewidth=0.9, label="Convergent hub",
    )
    ax1.barh(
        y_pos, top_df["gut_only_hits"],
        left=top_df["sys_only_hits"] + top_df["n_shared_convergent_hits"],
        height=bar_h, color=NPG["gut"], edgecolor="#FFFFFF", linewidth=0.9, label="Gut-axis only",
    )
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([r["pathway_id"] for _, r in top_df.iterrows()], fontsize=7.9, color=NPG["slate_text"])

    max_hits = float(top_df["n_union_hits"].max())
    ax1.set_xlim(0, max_hits * 1.36 + 1.2)
    for idx, (_, r) in enumerate(top_df.iterrows()):
        tot = int(r["n_union_hits"])
        ax1.text(
            tot + max_hits * 0.03, idx,
            f"PCSI {r['pcsi_score']:.3f}",
            va="center", ha="left", fontsize=7.6, fontweight="semibold", color=NPG["charcoal"],
        )
    ax1.set_xlabel("Decomposed host gene count by pharmacological wing")
    ax1.legend(loc="lower right", fontsize=7.3, ncol=1)
    add_panel_header(
        ax1, "b", "Decomposed wing allocation & cross-axis synergy (PCSI)",
        "Separates systemic-only, convergent hub, and gut-microbiome pathway hits",
        y_offset=1.08,
    )

    _, svg_path = save_nature_figure(fig, png_path)
    plt.close(fig)

    # --- Official KEGG Pathway Color-Overlay Studio (Editorial Hairline Design, 100% NaN-Free) ---
    cards_html = []
    for i_idx, (_, r) in enumerate(l5_df.head(12).iterrows()):
        pid = str(r["pathway_id"])
        shared_g = set(_clean_gene_tokens(r.get("shared_genes", "")))
        sys_g = set(_clean_gene_tokens(r.get("sys_genes", ""))) - shared_g
        gut_g = set(_clean_gene_tokens(r.get("gut_genes", ""))) - shared_g

        color_tokens = (
            [f"{quote(g)}%09%23C84B31,white" for g in sorted(shared_g)]
            + [f"{quote(g)}%09%233C5488,white" for g in sorted(sys_g)]
            + [f"{quote(g)}%09%231F7A6E,white" for g in sorted(gut_g)]
        )
        kegg_color_url = f"https://www.kegg.jp/kegg-bin/show_pathway?{pid}/" + "/".join(color_tokens)
        kegg_img_url = f"https://rest.kegg.jp/get/{pid}/image"

        chips = (
            "".join(f"<span class='chip hub'><b>{html.escape(g)}</b> · 수렴</span>" for g in sorted(shared_g))
            + "".join(f"<span class='chip sys'><b>{html.escape(g)}</b> · 전신</span>" for g in sorted(sys_g))
            + "".join(f"<span class='chip gut'><b>{html.escape(g)}</b> · 장내</span>" for g in sorted(gut_g))
        )
        active_cls = " active" if i_idx == 0 else ""
        p_escaped = html.escape(str(r["pathway_name"]), quote=True)
        cards_html.append(f"""
        <article class="pw-card{active_cls}" onclick="selectPathway(this, '{pid}', '{p_escaped}', '{kegg_img_url}', '{kegg_color_url}')">
          <div class="pw-head">
            <div class="pw-title">{html.escape(str(r['pathway_name']))} <span class="mono-id">{pid}</span></div>
            <span class="pcsi-pill">PCSI {r['pcsi_score']:.4f}</span>
          </div>
          <div class="pw-meta">BH-FDR {r['fdr_union']:.2e} &middot; 전신 {int(r['n_sys_hits'])} &middot; 장내 {int(r['n_gut_hits'])} &middot; 수렴허브 {int(r['n_shared_convergent_hits'])}</div>
          <div class="chips">{chips}</div>
          <div class="pw-foot">
            <a href="{kegg_color_url}" target="_blank" rel="noopener" class="ext-link" onclick="event.stopPropagation();">공식 KEGG 서버 컬러 오버레이 열기 &nearr;</a>
          </div>
        </article>
        """)

    first_row = l5_df.iloc[0]
    first_pid = str(first_row["pathway_id"])
    studio_doc = f"""<!DOCTYPE html><html lang="ko"><head><meta charset="utf-8"/>
<title>Official KEGG Pathway Color-Overlay Studio</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@500;600&family=Noto+Sans+KR:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
  * {{ box-sizing: border-box; scrollbar-width: thin; }}
  body {{ font-family: 'Inter', 'Noto Sans KR', -apple-system, sans-serif; margin: 0; padding: 16px; background: #FAFAF8; color: #111315; font-size: 13px; }}
  .layout {{ display: grid; grid-template-columns: 390px 1fr; gap: 16px; height: calc(100vh - 32px); min-height: 640px; }}
  @media (max-width: 900px) {{ .layout {{ grid-template-columns: 1fr; height: auto; }} }}
  .left {{ overflow-y: auto; padding-right: 4px; display: flex; flex-direction: column; gap: 8px; }}
  .pw-card {{ background: #FFFFFF; border: 1px solid #E2E4E8; border-radius: 8px; padding: 12px 14px; cursor: pointer; transition: border-color 0.14s, background 0.14s; }}
  .pw-card:hover {{ border-color: #94A3B8; }}
  .pw-card.active {{ border-color: #1F242D; border-left: 3px solid #C84B31; background: #FFFFFF; }}
  .pw-head {{ display: flex; justify-content: space-between; align-items: flex-start; gap: 8px; }}
  .pw-title {{ font-weight: 600; font-size: 13px; color: #111315; line-height: 1.35; }}
  .mono-id {{ font-family: 'JetBrains Mono', monospace; font-size: 11px; color: #6B7280; font-weight: 500; }}
  .pcsi-pill {{ font-family: 'JetBrains Mono', monospace; background: #F3F4F6; color: #1F242D; border: 1px solid #D5D9E0; font-weight: 600; font-size: 11px; padding: 2px 7px; border-radius: 4px; white-space: nowrap; }}
  .pw-meta {{ font-family: 'JetBrains Mono', monospace; font-size: 11px; color: #6B7280; margin: 5px 0 7px; }}
  .chips {{ display: flex; flex-wrap: wrap; gap: 4px; }}
  .chip {{ font-size: 11px; padding: 2px 7px; border-radius: 4px; border: 1px solid transparent; line-height: 1.35; }}
  .chip b {{ font-family: 'JetBrains Mono', monospace; font-weight: 600; }}
  .chip.hub {{ background: #FCEEEB; color: #8E2B17; border-color: #F3C7BD; }}
  .chip.sys {{ background: #EBF0F6; color: #283B63; border-color: #C7D4E6; }}
  .chip.gut {{ background: #E7F3F0; color: #14594F; border-color: #BCE0D8; }}
  .pw-foot {{ margin-top: 8px; padding-top: 7px; border-top: 1px solid #F1F2F4; }}
  .ext-link {{ font-size: 11.5px; font-weight: 600; color: #3C5488; text-decoration: none; }}
  .ext-link:hover {{ text-decoration: underline; }}
  .right {{ background: #FFFFFF; border: 1px solid #E2E4E8; border-radius: 8px; padding: 16px 18px; overflow: auto; display: flex; flex-direction: column; }}
  .right-top {{ display: flex; justify-content: space-between; align-items: center; gap: 12px; padding-bottom: 10px; border-bottom: 1px solid #ECEEF2; margin-bottom: 10px; }}
  .btn-open {{ font-size: 12px; font-weight: 600; color: #FFFFFF; background: #1F242D; padding: 6px 12px; border-radius: 6px; text-decoration: none; white-space: nowrap; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 16px; font-size: 12px; color: #4B5563; margin-bottom: 12px; }}
  .swatch {{ display: inline-block; width: 9px; height: 9px; border-radius: 2px; margin-right: 5px; vertical-align: middle; }}
  .img-wrap {{ flex: 1; display: flex; align-items: flex-start; justify-content: center; overflow: auto; background: #FCFCFB; border: 1px solid #ECEEF2; border-radius: 6px; padding: 10px; }}
</style></head><body>
<div class="layout">
  <div class="left">{''.join(cards_html)}</div>
  <div class="right">
    <div class="right-top">
      <div>
        <div style="font-family:'JetBrains Mono',monospace;font-size:10.5px;color:#6B7280;text-transform:uppercase;letter-spacing:0.06em;">KEGG Reference Signaling Map</div>
        <h3 id="mapTitle" style="margin:2px 0 0;font-size:15px;font-weight:700;">{html.escape(str(first_row['pathway_name']))} ({first_pid})</h3>
      </div>
      <a id="extColorLink" class="btn-open" target="_blank" rel="noopener" href="https://www.kegg.jp/kegg-bin/show_pathway?{first_pid}">공식 KEGG 다중색상 맵 새창 &nearr;</a>
    </div>
    <div class="legend">
      <span><i class="swatch" style="background:#C84B31;"></i>양익 수렴 허브 (전신+장내 동시 조절)</span>
      <span><i class="swatch" style="background:#3C5488;"></i>전신 혈중 흡수 성분 단독 표적</span>
      <span><i class="swatch" style="background:#1F7A6E;"></i>장내 미생물 대사체 단독 표적</span>
    </div>
    <div class="img-wrap">
      <img id="keggMapImg" src="https://rest.kegg.jp/get/{first_pid}/image" alt="Official KEGG Pathway Diagram" style="max-width:100%;height:auto;"/>
    </div>
  </div>
</div>
<script>
function selectPathway(el, pid, name, imgUrl, colorUrl) {{
  document.querySelectorAll('.pw-card').forEach(c => c.classList.remove('active'));
  el.classList.add('active');
  document.getElementById('mapTitle').textContent = name + ' (' + pid + ')';
  document.getElementById('keggMapImg').src = imgUrl;
  document.getElementById('extColorLink').href = colorUrl;
}}
</script></body></html>"""
    map_html.write_text(studio_doc, encoding="utf-8")

    return {
        "png_path": str(png_path),
        "svg_path": str(svg_path),
        "official_map_html": str(map_html),
    }


def render_sankey_mechanism_flow(
    s1_df: pd.DataFrame,
    s2_pairs_df: pd.DataFrame,
    s3_paths_df: pd.DataFrame,
    l4_df: pd.DataFrame,
    l5_df: pd.DataFrame,
    out_html: Path,
) -> Path:
    """Builds a Pure Vector SVG + Interactive JS 5-Stratum Alluvial Ribbon Studio
    (modeled after Nature Microbiology / `ggalluvial` multi-omics causal flow diagrams).
    Zero Plotly dependencies, zero label truncation, smooth cubic Bezier gradients,
    and full upstream+downstream causal path spotlighting on hover/click."""
    out_html.parent.mkdir(parents=True, exist_ok=True)

    # Columns: 0=Herb, 1=Constituent, 2=Track/Microbe-Metabolite, 3=Host Gene (L4), 4=KEGG Pathway (L5)
    top_genes_df = l4_df.head(13)
    top_genes = set(top_genes_df["gene_symbol"].astype(str).tolist())
    conv_genes = set(l4_df.loc[l4_df["axis_role"] == "Dual_Convergent_Hub", "gene_symbol"].astype(str).tolist())

    comp_to_herbs: Dict[str, List[str]] = {}
    for _, r in s1_df.iterrows():
        raw_h = str(r.get("herb_source", "처방본초"))
        h_list = [seg.split("(")[0].strip() for seg in raw_h.split(";") if seg.strip()]
        comp_to_herbs[str(r["compound_name"])] = h_list[:2] or ["처방본초"]

    # Collect edges across the 5 strata: (col_u, label_u, color_u, col_v, label_v, color_v, weight, wing_tag)
    raw_edges: Dict[Tuple[int, str, int, str], Dict[str, Any]] = {}
    node_meta: Dict[Tuple[int, str], Dict[str, Any]] = {}

    def reg_node(col: int, lbl: str, color: str, subtitle: str = "") -> None:
        key = (col, lbl)
        if key not in node_meta:
            node_meta[key] = {"col": col, "label": lbl, "color": color, "subtitle": subtitle}

    def add_link(cu: int, lu: str, col_u: str, cv: int, lv: str, col_v: str, w: float, tag: str) -> None:
        if w <= 0:
            return
        reg_node(cu, lu, col_u)
        reg_node(cv, lv, col_v)
        ek = (cu, lu, cv, lv)
        if ek not in raw_edges:
            raw_edges[ek] = {"w": 0.0, "tag": tag, "cu": cu, "lu": lu, "cv": cv, "lv": lv, "col_u": col_u, "col_v": col_v}
        raw_edges[ek]["w"] += float(w)

    # 1) Systemic absorption flows
    for _, pr in s2_pairs_df.head(28).iterrows():
        gsym = str(pr["gene_symbol"])
        if gsym not in top_genes:
            continue
        cname = str(pr["compound_name"])
        w = float(pr["pair_prob"])
        herbs = comp_to_herbs.get(cname, ["처방본초"])
        g_col = NPG["hub"] if gsym in conv_genes else NPG["sys_mid"]
        for h in herbs:
            add_link(0, h, NPG["charcoal"], 1, cname, NPG["sys_mid"], w / len(herbs), "sys")
        add_link(1, cname, NPG["sys_mid"], 2, "전신 혈중 흡수 (Track A–C)", NPG["sys"], w, "sys")
        add_link(2, "전신 혈중 흡수 (Track A–C)", NPG["sys"], 3, gsym, g_col, w, "hub" if gsym in conv_genes else "sys")

    # 2) Gut microbiome flows
    if not s3_paths_df.empty:
        for _, gr in s3_paths_df.head(34).iterrows():
            gsym = str(gr["l4_gene"])
            if gsym not in top_genes:
                continue
            cname = str(gr["l1_compound"])
            mic = str(gr["l2_microbe_chain"]).split("->")[-1].strip()
            mic_short = mic.split()[0] + (" " + mic.split()[1][:1] + "." if len(mic.split()) > 1 else "")
            met = str(gr["l3_metabolite"]).replace("Secondary_Bile_Acid_", "").replace("Deoxycholic_acid_", "")
            guild_lbl = f"{mic_short} → {met}"
            w = float(gr["path_weight"])
            herbs = comp_to_herbs.get(cname, ["처방본초"])
            g_col = NPG["hub"] if gsym in conv_genes else NPG["gut"]
            for h in herbs:
                add_link(0, h, NPG["charcoal"], 1, cname, NPG["glycan"], w / len(herbs), "gut")
            add_link(1, cname, NPG["glycan"], 2, guild_lbl, NPG["gut"], w, "gut")
            add_link(2, guild_lbl, NPG["gut"], 3, gsym, g_col, w, "hub" if gsym in conv_genes else "gut")

    # 3) Host Gene -> Top 7 KEGG Pathways
    for _, pwr in l5_df.head(7).iterrows():
        pname = f"{pwr['pathway_name']}"
        pw_genes = set(_clean_gene_tokens(pwr.get("sys_genes", "")) + _clean_gene_tokens(pwr.get("gut_genes", "")))
        for gsym in sorted(pw_genes & top_genes):
            if (3, gsym) in node_meta:
                g_col = NPG["hub"] if gsym in conv_genes else node_meta[(3, gsym)]["color"]
                w = max(0.32, float(pwr["pcsi_score"]) * 1.8)
                add_link(3, gsym, g_col, 4, pname, NPG["kegg"], w, "hub" if gsym in conv_genes else "kegg")

    # Deterministic vertical alluvial layout across 5 columns
    col_x = {0: 135, 1: 375, 2: 650, 3: 925, 4: 1095}
    svg_w = 1360
    svg_h = 650
    top_pad = 66
    bot_pad = 32
    avail_h = svg_h - top_pad - bot_pad
    bar_w = 8

    # Compute node throughput weight = max(in_w, out_w)
    in_w: Dict[Tuple[int, str], float] = {k: 0.0 for k in node_meta}
    out_w: Dict[Tuple[int, str], float] = {k: 0.0 for k in node_meta}
    for e in raw_edges.values():
        out_w[(e["cu"], e["lu"])] += e["w"]
        in_w[(e["cv"], e["lv"])] += e["w"]

    node_val: Dict[Tuple[int, str], float] = {
        k: max(in_w[k], out_w[k], 0.15) for k in node_meta
    }

    node_box: Dict[Tuple[int, str], Dict[str, float]] = {}
    for c in range(5):
        cnodes = [k for k in node_meta if k[0] == c]
        # Sort hubs/high-flux items cleanly
        cnodes.sort(key=lambda k: (-(1 if (c == 3 and k[1] in conv_genes) else 0), -node_val[k], k[1]))
        if not cnodes:
            continue
        gap = min(14.0, max(6.0, (avail_h * 0.22) / max(len(cnodes) - 1, 1)))
        total_gap = gap * max(len(cnodes) - 1, 0)
        scale = (avail_h - total_gap) / sum(node_val[k] for k in cnodes)
        cur_y = float(top_pad)
        for k in cnodes:
            h_px = max(8.0, node_val[k] * scale)
            node_box[k] = {
                "x": float(col_x[c]),
                "y": cur_y,
                "h": h_px,
                "in_offset": 0.0,
                "out_offset": 0.0,
                "val": round(node_val[k], 3),
            }
            cur_y += h_px + gap

    # Assign exact vertical ribbon ports without crossing where possible
    sorted_edges = sorted(
        raw_edges.values(),
        key=lambda e: (e["cu"], node_box[(e["cu"], e["lu"])]["y"], node_box[(e["cv"], e["lv"])]["y"]),
    )

    js_nodes = []
    nid_map: Dict[Tuple[int, str], str] = {}
    for idx, (k, meta) in enumerate(node_meta.items()):
        if k not in node_box:
            continue
        nid = f"n{idx}"
        nid_map[k] = nid
        b = node_box[k]
        js_nodes.append({
            "id": nid,
            "col": k[0],
            "label": meta["label"],
            "color": meta["color"],
            "x": round(b["x"], 1),
            "y": round(b["y"], 1),
            "h": round(b["h"], 1),
            "val": b["val"],
            "is_hub": bool(k[0] == 3 and meta["label"] in conv_genes),
        })

    js_links = []
    for idx, e in enumerate(sorted_edges):
        uk = (e["cu"], e["lu"])
        vk = (e["cv"], e["lv"])
        if uk not in node_box or vk not in node_box:
            continue
        ub = node_box[uk]
        vb = node_box[vk]
        uh = (e["w"] / max(out_w[uk], 1e-6)) * ub["h"]
        vh = (e["w"] / max(in_w[vk], 1e-6)) * vb["h"]
        y0 = ub["y"] + ub["out_offset"] + uh / 2.0
        y1 = vb["y"] + vb["in_offset"] + vh / 2.0
        ub["out_offset"] += uh
        vb["in_offset"] += vh
        js_links.append({
            "id": f"L{idx}",
            "src": nid_map[uk],
            "tgt": nid_map[vk],
            "src_lbl": e["lu"],
            "tgt_lbl": e["lv"],
            "x0": round(ub["x"] + bar_w, 1),
            "x1": round(vb["x"], 1),
            "y0": round(y0, 1),
            "y1": round(y1, 1),
            "thickness": round(max(1.6, 0.5 * (uh + vh)), 1),
            "col_u": e["col_u"],
            "col_v": e["col_v"],
            "w": round(e["w"], 3),
            "tag": e["tag"],
        })

    doc = f"""<!DOCTYPE html><html lang="ko"><head><meta charset="utf-8"/>
<title>5-Stratum Alluvial Mechanism Diagram</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@500;600&family=Noto+Sans+KR:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; background: #FFFFFF; color: #111315; font-family: 'Inter', 'Noto Sans KR', -apple-system, sans-serif; display: flex; flex-direction: column; height: 100vh; }}
  .bar {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; padding: 10px 18px; border-bottom: 1px solid #ECEEF2; background: #FAFAF8; font-size: 12px; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 14px; color: #4B5563; align-items: center; }}
  .sw {{ display: inline-block; width: 9px; height: 9px; border-radius: 2px; margin-right: 5px; vertical-align: middle; }}
  .btns {{ display: flex; gap: 6px; }}
  button {{ background: #FFFFFF; color: #1F242D; border: 1px solid #D1D5DB; border-radius: 5px; padding: 5px 10px; font-size: 11.5px; font-weight: 600; cursor: pointer; font-family: inherit; }}
  button:hover {{ background: #F3F4F6; }}
  button.primary {{ background: #1F242D; color: #FFFFFF; border-color: #1F242D; }}
  .canvas-wrap {{ flex: 1; overflow: auto; padding: 6px 14px 10px; display: flex; align-items: center; justify-content: center; }}
  svg {{ width: 100%; max-width: 1380px; height: auto; max-height: 100%; display: block; }}
  .ribbon {{ fill: none; stroke-linecap: butt; opacity: 0.34; transition: opacity 0.16s; cursor: pointer; }}
  .ribbon.active {{ opacity: 0.86; }}
  .ribbon.dim {{ opacity: 0.06; }}
  .node-g {{ cursor: pointer; transition: opacity 0.16s; }}
  .node-g.dim {{ opacity: 0.22; }}
  .readout {{ padding: 7px 18px; border-top: 1px solid #ECEEF2; background: #FAFAF8; font-size: 12px; color: #4B5563; display: flex; justify-content: space-between; }}
  .mono {{ font-family: 'JetBrains Mono', monospace; }}
</style></head><body>
<div class="bar">
  <div class="legend">
    <span><i class="sw" style="background:#1F242D;"></i>본초</span>
    <span><i class="sw" style="background:#5B7FA6;"></i>전신 흡수 성분·표적</span>
    <span><i class="sw" style="background:#8C6D46;"></i>비흡수 배당체·다당류</span>
    <span><i class="sw" style="background:#1F7A6E;"></i>장내 균주·신호대사체</span>
    <span><i class="sw" style="background:#C84B31;"></i>양익 수렴 허브(L4)</span>
    <span><i class="sw" style="background:#5E6B8C;"></i>공표적 KEGG 경로(L5)</span>
  </div>
  <div class="btns">
    <button onclick="highlightHubChains()">양익 수렴 허브 경로만 강조</button>
    <button onclick="resetAll()">전체 초기화</button>
    <button onclick="downloadSVG()">Vector SVG 저장</button>
    <button class="primary" onclick="downloadPNG()">300 DPI PNG 저장</button>
  </div>
</div>
<div class="canvas-wrap">
  <svg id="alluvialSvg" viewBox="0 0 {svg_w} {svg_h}" xmlns="http://www.w3.org/2000/svg"></svg>
</div>
<div class="readout">
  <span id="statusMsg">본초·성분·균주·표적 유전자·KEGG 경로 위에 마우스를 올리거나 클릭하면 전 구간 인과 사슬(Upstream &rarr; Downstream)이 추적됩니다.</span>
  <span class="mono" style="color:#6B7280;">5-Stratum Causal Alluvial Architecture</span>
</div>
<script>
const NODES = {json.dumps(js_nodes, ensure_ascii=False)};
const LINKS = {json.dumps(js_links, ensure_ascii=False)};
const COL_HEADERS = [
  {{ x: 139, code: '01 · MATERIA MEDICA', ko: '구성 본초' }},
  {{ x: 379, code: '02 · PHYTOCHEMICALS', ko: '흡수 · 비흡수 성분' }},
  {{ x: 654, code: '03 · DUAL ROUTE', ko: '혈중축 · 미생물 대사체' }},
  {{ x: 929, code: '04 · HOST TARGETS', ko: '숙주 표적 · 수렴허브' }},
  {{ x: 1099, code: '05 · KEGG PATHWAYS', ko: '공표적 신호전달 경로' }}
];

const svg = document.getElementById('alluvialSvg');
const NS = 'http://www.w3.org/2000/svg';
let pinnedNode = null;

function el(tag, attrs = {{}}) {{
  const node = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  return node;
}}

function renderDiagram() {{
  svg.innerHTML = '';
  const defs = el('defs');
  LINKS.forEach(L => {{
    const grad = el('linearGradient', {{ id: 'g_' + L.id, gradientUnits: 'userSpaceOnUse', x1: L.x0, y1: L.y0, x2: L.x1, y2: L.y1 }});
    grad.appendChild(el('stop', {{ offset: '0%', 'stop-color': L.col_u }}));
    grad.appendChild(el('stop', {{ offset: '100%', 'stop-color': L.col_v }}));
    defs.appendChild(grad);
  }});
  svg.appendChild(defs);

  // Column Headers & subtle vertical guide lines
  COL_HEADERS.forEach(h => {{
    svg.appendChild(el('line', {{ x1: h.x, y1: 48, x2: h.x, y2: {svg_h - 18}, stroke: '#F1F3F6', 'stroke-width': '1' }}));
    const t1 = el('text', {{ x: h.x, y: 20, fill: '#6B7280', 'font-size': '9.5', 'font-family': 'JetBrains Mono, monospace', 'font-weight': '600', 'text-anchor': h.x > 1000 ? 'start' : (h.x < 200 ? 'end' : 'middle') }});
    t1.textContent = h.code;
    const t2 = el('text', {{ x: h.x, y: 36, fill: '#111315', 'font-size': '12', 'font-weight': '700', 'text-anchor': h.x > 1000 ? 'start' : (h.x < 200 ? 'end' : 'middle') }});
    t2.textContent = h.ko;
    svg.appendChild(t1);
    svg.appendChild(t2);
  }});

  // Cubic Bezier Ribbons
  const linkGroup = el('g');
  LINKS.forEach(L => {{
    const xm = (L.x0 + L.x1) * 0.5;
    const d = `M ${{L.x0}},${{L.y0}} C ${{xm}},${{L.y0}} ${{xm}},${{L.y1}} ${{L.x1}},${{L.y1}}`;
    const p = el('path', {{
      id: L.id,
      class: 'ribbon',
      d: d,
      stroke: `url(#g_${{L.id}})`,
      'stroke-width': L.thickness
    }});
    p.addEventListener('mouseenter', () => {{ if (!pinnedNode) spotlightLink(L); }});
    p.addEventListener('mouseleave', () => {{ if (!pinnedNode) resetAll(); }});
    linkGroup.appendChild(p);
  }});
  svg.appendChild(linkGroup);

  // Stratum Nodes & Clean Unclipped Labels
  const nodeGroup = el('g');
  NODES.forEach(N => {{
    const g = el('g', {{ class: 'node-g', id: N.id }});
    const rect = el('rect', {{
      x: N.x, y: N.y, width: 8, height: N.h, rx: 2.5,
      fill: N.color
    }});
    g.appendChild(rect);
    if (N.is_hub) {{
      g.appendChild(el('rect', {{
        x: N.x - 2, y: N.y - 1.5, width: 12, height: N.h + 3, rx: 3.5,
        fill: 'none', stroke: '#C84B31', 'stroke-width': '1.1', 'stroke-opacity': '0.6'
      }}));
    }}

    const isLeftLabel = (N.col === 0);
    const isRightLabel = (N.col === 4);
    const tx = isLeftLabel ? (N.x - 8) : (N.x + 15);
    const anchor = isLeftLabel ? 'end' : 'start';
    const ty = N.y + N.h / 2 + 4;

    const lbl = el('text', {{
      x: tx, y: ty,
      fill: N.is_hub ? '#C84B31' : '#111315',
      'font-size': (N.col === 3) ? '11.5' : '11',
      'font-family': (N.col === 3) ? 'JetBrains Mono, Inter, sans-serif' : 'Inter, Noto Sans KR, sans-serif',
      'font-weight': (N.is_hub || N.col === 0) ? '700' : '500',
      'text-anchor': anchor
    }});
    lbl.textContent = N.label;
    if (!isLeftLabel && !isRightLabel) {{
      lbl.setAttribute('paint-order', 'stroke');
      lbl.setAttribute('stroke', '#FFFFFF');
      lbl.setAttribute('stroke-width', '3.2');
      lbl.setAttribute('stroke-linejoin', 'round');
    }}
    g.appendChild(lbl);

    g.addEventListener('mouseenter', () => {{ if (!pinnedNode) spotlightNode(N.id); }});
    g.addEventListener('mouseleave', () => {{ if (!pinnedNode) resetAll(); }});
    g.addEventListener('click', (ev) => {{
      ev.stopPropagation();
      if (pinnedNode === N.id) {{ pinnedNode = null; resetAll(); }}
      else {{ pinnedNode = N.id; spotlightNode(N.id); }}
    }});
    nodeGroup.appendChild(g);
  }});
  svg.appendChild(nodeGroup);
}}

function traceCausalChain(seedIds) {{
  const activeNodes = new Set(seedIds);
  const activeLinks = new Set();
  // Upstream BFS
  let frontier = [...seedIds];
  while (frontier.length) {{
    const cur = frontier.pop();
    LINKS.forEach(L => {{
      if (L.tgt === cur && !activeLinks.has(L.id)) {{
        activeLinks.add(L.id);
        if (!activeNodes.has(L.src)) {{ activeNodes.add(L.src); frontier.push(L.src); }}
      }}
    }});
  }}
  // Downstream BFS
  frontier = [...seedIds];
  while (frontier.length) {{
    const cur = frontier.pop();
    LINKS.forEach(L => {{
      if (L.src === cur && !activeLinks.has(L.id)) {{
        activeLinks.add(L.id);
        if (!activeNodes.has(L.tgt)) {{ activeNodes.add(L.tgt); frontier.push(L.tgt); }}
      }}
    }});
  }}
  return {{ activeNodes, activeLinks }};
}}

function applySpotlight(activeNodes, activeLinks, msg) {{
  NODES.forEach(N => {{
    const dom = document.getElementById(N.id);
    dom.classList.toggle('dim', !activeNodes.has(N.id));
  }});
  LINKS.forEach(L => {{
    const dom = document.getElementById(L.id);
    const on = activeLinks.has(L.id);
    dom.classList.toggle('active', on);
    dom.classList.toggle('dim', !on);
  }});
  document.getElementById('statusMsg').textContent = msg;
}}

function spotlightNode(nid) {{
  const node = NODES.find(x => x.id === nid);
  const {{ activeNodes, activeLinks }} = traceCausalChain([nid]);
  applySpotlight(activeNodes, activeLinks, `[인과 사슬 추적] ${{node.label}} — 연결된 다층 노드 ${{activeNodes.size}}개 · 기전 리본 ${{activeLinks.size}}개 (클릭 시 고정/해제)`);
}}

function spotlightLink(L) {{
  const u = traceCausalChain([L.src]);
  const v = traceCausalChain([L.tgt]);
  const nodes = new Set([L.src, L.tgt]);
  const links = new Set([L.id]);
  LINKS.forEach(x => {{
    if ((u.activeLinks.has(x.id) && x.tgt === L.src) || (v.activeLinks.has(x.id) && x.src === L.tgt)) {{
      links.add(x.id); nodes.add(x.src); nodes.add(x.tgt);
    }}
  }});
  applySpotlight(nodes, links, `[리본 흐름] ${{L.src_lbl}} → ${{L.tgt_lbl}} (정량 가중치 = ${{L.w}})`);
}}

function highlightHubChains() {{
  pinnedNode = '__HUBS__';
  const hubIds = NODES.filter(n => n.is_hub).map(n => n.id);
  if (!hubIds.length) return;
  const {{ activeNodes, activeLinks }} = traceCausalChain(hubIds);
  applySpotlight(activeNodes, activeLinks, `[양익 수렴 허브 전 구간 강조] 수렴 허브 유전자 ${{hubIds.length}}종으로 모이는 전신+장내 양익 인과 경로`);
}}

function resetAll() {{
  pinnedNode = null;
  document.querySelectorAll('.node-g').forEach(x => x.classList.remove('dim'));
  document.querySelectorAll('.ribbon').forEach(x => x.classList.remove('dim', 'active'));
  document.getElementById('statusMsg').textContent = '본초·성분·균주·표적 유전자·KEGG 경로 위에 마우스를 올리거나 클릭하면 전 구간 인과 사슬(Upstream → Downstream)이 추적됩니다.';
}}

document.body.addEventListener('click', () => {{ if (pinnedNode) resetAll(); }});

function downloadSVG() {{
  const serializer = new XMLSerializer();
  const src = serializer.serializeToString(svg);
  const blob = new Blob([src], {{ type: 'image/svg+xml;charset=utf-8' }});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'quad_axis_alluvial_mechanism.svg';
  a.click();
}}

function downloadPNG() {{
  const serializer = new XMLSerializer();
  const src = serializer.serializeToString(svg);
  const img = new Image();
  const svgBlob = new Blob([src], {{ type: 'image/svg+xml;charset=utf-8' }});
  const url = URL.createObjectURL(svgBlob);
  img.onload = function() {{
    const canvas = document.createElement('canvas');
    canvas.width = {svg_w} * 2.5;
    canvas.height = {svg_h} * 2.5;
    const ctx = canvas.getContext('2d');
    ctx.fillStyle = '#FFFFFF';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
    URL.revokeObjectURL(url);
    const a = document.createElement('a');
    a.href = canvas.toDataURL('image/png');
    a.download = 'quad_axis_alluvial_300dpi.png';
    a.click();
  }};
  img.src = url;
}}

renderDiagram();
</script></body></html>"""
    out_html.write_text(doc, encoding="utf-8")
    return out_html


def render_dual_axis_heatmap(
    l4_df: pd.DataFrame,
    deg_centrality: Dict[str, float],
    out_png: Path,
) -> Path:
    """Renders an authentic Bioconductor `ComplexHeatmap`-style Multi-Track Evidence Matrix:
    Left Track: Categorical Wing Role Strip | Center: White-Grid Slate Evidence Matrix | Right: Marginal Joint-Activity Barplot."""
    apply_nature_rcparams()
    out_png.parent.mkdir(parents=True, exist_ok=True)

    # Order rows cleanly by Role Group (Convergent Hubs first, then Systemic, then Gut) and Joint Activity
    role_rank = {"Dual_Convergent_Hub": 0, "Systemic_Only": 1, "Gut_Axis_Only": 2}
    sub = l4_df.copy()
    sub["_rk"] = [role_rank.get(str(r), 3) for r in sub["axis_role"]]
    sub = sub.sort_values(["_rk", "noisy_or_score", "harmonic_synergy_score"], ascending=[True, False, False]).head(18).reset_index(drop=True)
    sub["ppi_centrality"] = [round(deg_centrality.get(str(g), 0.0), 4) for g in sub["gene_symbol"]]

    cols = ["p_sys", "p_gut", "sign_coherence_gut", "harmonic_synergy_score", "noisy_or_score", "ppi_centrality"]
    col_labels = ["P_sys\n(Systemic)", "P_gut\n(Gut-Axis)", "SCI\n(Coherence)", "H_conv\n(Harmonic)", "P_joint\n(Noisy-OR)", "C_deg\n(STRING)"]
    mat = sub[cols].to_numpy(dtype=float)
    n_rows, n_cols = mat.shape

    fig = plt.figure(figsize=(8.8, 6.2), dpi=300)
    gs = fig.add_gridspec(1, 3, width_ratios=[0.14, 1.85, 0.78], wspace=0.06)

    ax_role = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[0, 1])
    ax_bar = fig.add_subplot(gs[0, 2])

    role_colors = {
        "Dual_Convergent_Hub": NPG["hub"],
        "Systemic_Only": NPG["sys_mid"],
        "Gut_Axis_Only": NPG["gut"],
    }
    role_short = {
        "Dual_Convergent_Hub": "HUB",
        "Systemic_Only": "SYS",
        "Gut_Axis_Only": "GUT",
    }

    # Left categorical annotation strip
    for i, (_, r) in enumerate(sub.iterrows()):
        rc = role_colors.get(str(r["axis_role"]), NPG["sys_mid"])
        rect = mpatches.Rectangle((0, i - 0.44), 1.0, 0.88, facecolor=rc, edgecolor="#FFFFFF", linewidth=1.2)
        ax_role.add_patch(rect)
        ax_role.text(0.5, i, role_short.get(str(r["axis_role"]), ""), ha="center", va="center", fontsize=6.4, fontweight="bold", color="#FFFFFF")
    ax_role.set_xlim(0, 1)
    ax_role.set_ylim(n_rows - 0.5, -0.5)
    ax_role.set_yticks(np.arange(n_rows))
    ax_role.set_yticklabels(sub["gene_symbol"], fontsize=8.0, fontweight="bold")
    ax_role.set_xticks([0.5])
    ax_role.set_xticklabels(["Wing"], fontsize=7.5, fontweight="semibold")
    for sp in ax_role.spines.values():
        sp.set_visible(False)
    ax_role.tick_params(length=0)

    # Center ComplexHeatmap matrix with crisp white grid borders
    im = ax_mat.imshow(mat, aspect="auto", cmap=CMAP_HEATMAP, vmin=0.0, vmax=1.0)
    ax_mat.set_xticks(np.arange(n_cols))
    ax_mat.set_xticklabels(col_labels, fontsize=7.5, fontweight="semibold")
    ax_mat.set_yticks(np.arange(n_rows))
    ax_mat.set_yticklabels([])
    ax_mat.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax_mat.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax_mat.grid(which="minor", color="#FFFFFF", linestyle="-", linewidth=1.6)
    ax_mat.tick_params(which="both", length=0)
    for sp in ax_mat.spines.values():
        sp.set_visible(False)

    for i in range(n_rows):
        for j in range(n_cols):
            val = mat[i, j]
            tcol = "#FFFFFF" if val >= 0.64 else ("#94A3B8" if val < 0.01 else NPG["ink"])
            ax_mat.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.2, fontweight="semibold" if val >= 0.2 else "normal", color=tcol)

    add_panel_header(
        ax_mat, "a", "Multi-evidence target & interactome profile",
        "ComplexHeatmap decomposition across systemic, gut-microbiome, and PPI axes",
        x_offset=-0.12, y_offset=1.08,
    )

    # Right marginal ComplexHeatmap anno_barplot
    y_idx = np.arange(n_rows)
    bar_cols = [role_colors.get(str(r), NPG["sys_mid"]) for r in sub["axis_role"]]
    ax_bar.barh(y_idx, sub["noisy_or_score"], height=0.52, color=bar_cols, alpha=0.88, edgecolor="none")
    for i, v in enumerate(sub["noisy_or_score"]):
        ax_bar.text(float(v) + 0.03, i, f"{float(v):.2f}", va="center", ha="left", fontsize=7.1, color=NPG["slate_text"])
    ax_bar.set_ylim(n_rows - 0.5, -0.5)
    ax_bar.set_xlim(0, 1.24)
    ax_bar.set_yticks([])
    style_axis(ax_bar, grid_axis="x", despine_left=True)
    ax_bar.set_xlabel("Joint activity", fontsize=7.6)

    cbar = fig.colorbar(im, ax=[ax_role, ax_mat, ax_bar], orientation="horizontal", fraction=0.032, pad=0.11, aspect=38)
    cbar.outline.set_linewidth(0.5)
    cbar.outline.set_edgecolor(NPG["spine"])
    cbar.set_label("Normalized evidence / centrality score [0 – 1]", fontsize=7.6)
    cbar.ax.tick_params(labelsize=7.2)

    save_nature_figure(fig, out_png)
    plt.close(fig)
    return out_png


def render_cytoscape_js_web_studio(
    dual_wing_graphml: Path,
    ppi_net: nx.Graph,
    l4_df: pd.DataFrame,
    deg_centrality: Dict[str, float],
    slug: str,
    out_html: Path,
) -> Path:
    """Builds an Editorial White-Paper Cytoscape.js 3.29 Studio matching `webapp_main.py` & Nature Systems Biology:
      - Light architectural micro-dot canvas (`#FAFAF8`) with dark haloed typography (`#111315`)
      - NPG color coding (`#C84B31` Dual-Convergent Hub, `#3C5488`/`#5B7FA6` Systemic, `#1F7A6E` Gut Microbe/Metabolite,
        `#8C6D46` Unabsorbed Glycoside/Glycan, `#EEF0F6` KEGG Pathway pill)
      - Wide collision-free stratified coordinates + Right-Side Live Node Mechanism Inspector Drawer
      - Native `<dialog closedby="any">` feedback modal (zero `alert()`), and 300-DPI White-Paper PNG export."""
    from visualize_dual_wing_cytoscape import compute_dual_wing_positions

    G = nx.read_graphml(str(dual_wing_graphml))
    if not isinstance(G, nx.DiGraph):
        G = nx.DiGraph(G)
    pos, node_bucket = compute_dual_wing_positions(G)

    npg_layer_colors = {
        "L1_Systemic_Bioavailable": NPG["sys_mid"],
        "L4_Systemic_Only": NPG["sys"],
        "L4_Dual_Convergent": NPG["hub"],
        "L5_KEGG_Pathway": "#EEF0F6",
        "L4_Gut_Only": NPG["gut"],
        "L3_Microbial_Metabolite": NPG["gut_mid"],
        "L2_Gut_Microbe": "#2F855A",
        "L1_Unabsorbed_Compound": NPG["glycan"],
    }
    bucket_ko = {
        "L1_Systemic_Bioavailable": "L1 · 전신 혈중 흡수 성분",
        "L4_Systemic_Only": "L4 · 전신 단독 표적 유전자",
        "L4_Dual_Convergent": "L4 · 양익 수렴 허브 유전자",
        "L5_KEGG_Pathway": "L5 · 공표적 KEGG 경로",
        "L4_Gut_Only": "L4 · 장내축 단독 표적 유전자",
        "L3_Microbial_Metabolite": "L3 · 장내 미생물 신호대사체",
        "L2_Gut_Microbe": "L2 · 장내 미생물 균주",
        "L1_Unabsorbed_Compound": "L1 · 비흡수 배당체·다당류",
    }
    shape_map = {
        "L1_Systemic_Bioavailable": "diamond",
        "L4_Systemic_Only": "ellipse",
        "L4_Dual_Convergent": "ellipse",
        "L5_KEGG_Pathway": "round-rectangle",
        "L4_Gut_Only": "ellipse",
        "L3_Microbial_Metabolite": "hexagon",
        "L2_Gut_Microbe": "octagon",
        "L1_Unabsorbed_Compound": "round-rectangle",
    }

    dual_elements: List[Dict[str, Any]] = []
    for n, attrs in G.nodes(data=True):
        b = node_bucket.get(n, "L4_Gut_Only")
        lbl = str(attrs.get("label", n)).split(" (")[0]
        cent = deg_centrality.get(lbl, 0.08)
        harm = float(attrs.get("harmonic_synergy_score", 0.0))
        is_kegg = (b == "L5_KEGG_Pathway")
        is_hub = (b == "L4_Dual_Convergent")

        w_px = 138 if is_kegg else (38 + int(24 * cent + 16 * harm) if is_hub else 26 + int(18 * cent))
        h_px = 26 if is_kegg else w_px
        # Spread stratified X and Y generously so labels never crowd
        x_px = float(pos.get(n, (0.0, 0.0))[0]) * 245.0 + 560.0
        y_px = -float(pos.get(n, (0.0, 0.0))[1]) * 94.0 + 390.0

        dual_elements.append({
            "data": {
                "id": str(n),
                "label": lbl[:24] if is_kegg else lbl,
                "full_label": lbl,
                "bucket": b,
                "bucket_ko": bucket_ko.get(b, b),
                "color": npg_layer_colors.get(b, NPG["sys_mid"]),
                "shape": shape_map.get(b, "ellipse"),
                "w": w_px,
                "h": h_px,
                "border_w": 3.0 if is_hub else (1.2 if is_kegg else 1.5),
                "border_c": "#1F242D" if is_hub else ("#94A3B8" if is_kegg else "#FFFFFF"),
                "text_valign": "center" if is_kegg else "bottom",
                "text_margin_y": 0 if is_kegg else 4,
                "font_size": 9.5 if is_kegg else (11.0 if is_hub else 10.0),
                "p_sys": str(attrs.get("p_sys", "—")),
                "p_gut": str(attrs.get("p_gut", "—")),
                "harm": f"{harm:.3f}",
                "cent": f"{cent:.3f}",
            },
            "position": {"x": round(x_px, 1), "y": round(y_px, 1)},
        })

    for idx, (u, v, eattrs) in enumerate(G.edges(data=True)):
        sign = int(float(eattrs.get("sign", 1)))
        etype = str(eattrs.get("edge_type", ""))
        w = float(eattrs.get("weight", 0.6))
        is_kegg = (etype == "L4_to_L5_KEGG")
        dual_elements.append({
            "data": {
                "id": f"e{idx}",
                "source": str(u),
                "target": str(v),
                "weight": round(w, 3),
                "width": round(0.9 + 1.9 * w, 2),
                "ecolor": "#CBD5E1" if is_kegg else (NPG["sys"] if sign >= 0 else NPG["hub"]),
                "arrow": "vee" if is_kegg else ("triangle" if sign >= 0 else "tee"),
                "line_style": "dotted" if is_kegg else ("solid" if sign >= 0 else "dashed"),
                "sign_ko": "경로소속" if is_kegg else ("활성(+)" if sign >= 0 else "억제(−)"),
                "interaction": etype,
            }
        })

    # Mode 2: STRING PPI elements
    role_map = {str(r["gene_symbol"]): str(r["axis_role"]) for _, r in l4_df.iterrows()}
    role_colors = {"Dual_Convergent_Hub": NPG["hub"], "Systemic_Only": NPG["sys_mid"], "Gut_Axis_Only": NPG["gut"]}
    role_ko = {
        "Dual_Convergent_Hub": "L4 · 양익 수렴 허브 유전자",
        "Systemic_Only": "L4 · 전신 혈중 단독 표적",
        "Gut_Axis_Only": "L4 · 장내 미생물축 단독 표적",
    }
    p_sys_map = {str(r["gene_symbol"]): f"{float(r['p_sys']):.3f}" for _, r in l4_df.iterrows()}
    p_gut_map = {str(r["gene_symbol"]): f"{float(r['p_gut']):.3f}" for _, r in l4_df.iterrows()}
    harm_map = {str(r["gene_symbol"]): f"{float(r['harmonic_synergy_score']):.3f}" for _, r in l4_df.iterrows()}

    ppi_elements: List[Dict[str, Any]] = []
    for n in ppi_net.nodes():
        r = role_map.get(n, "Systemic_Only")
        cent = deg_centrality.get(n, 0.05)
        is_hub = (r == "Dual_Convergent_Hub")
        sz = 26 + int(46 * cent) + (10 if is_hub else 0)
        ppi_elements.append({
            "data": {
                "id": n,
                "label": n,
                "full_label": n,
                "bucket": r,
                "bucket_ko": role_ko.get(r, r),
                "color": role_colors.get(r, NPG["sys_mid"]),
                "shape": "ellipse",
                "w": sz,
                "h": sz,
                "border_w": 3.0 if is_hub else 1.5,
                "border_c": "#1F242D" if is_hub else "#FFFFFF",
                "text_valign": "bottom",
                "text_margin_y": 4,
                "font_size": 11.0 if is_hub else 10.0,
                "p_sys": p_sys_map.get(n, "—"),
                "p_gut": p_gut_map.get(n, "—"),
                "harm": harm_map.get(n, "0.000"),
                "cent": f"{cent:.3f}",
            }
        })
    for idx, (u, v, ed) in enumerate(ppi_net.edges(data=True)):
        w = float(ed.get("weight", 0.6))
        is_hub_e = "Dual_Convergent_Hub" in (role_map.get(u), role_map.get(v))
        ppi_elements.append({
            "data": {
                "id": f"pe{idx}",
                "source": u,
                "target": v,
                "weight": w,
                "width": round(0.8 + 2.2 * max(0.0, w - 0.35), 2),
                "ecolor": NPG["hub"] if is_hub_e else "#CBD5E1",
                "arrow": "none",
                "line_style": "solid",
                "sign_ko": f"STRING score {w:.2f}",
                "interaction": "STRING_v12_PPI",
            }
        })

    doc = f"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<title>Cytoscape.js Editorial Network Studio — {html.escape(slug)}</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/cytoscape/3.29.2/cytoscape.min.js"></script>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@500;600&family=Noto+Sans+KR:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; font-family: 'Inter', 'Noto Sans KR', -apple-system, sans-serif; background: #FFFFFF; color: #111315; display: flex; flex-direction: column; height: 100vh; font-size: 12.5px; }}
  .toolbar {{ display: flex; flex-wrap: wrap; gap: 7px; align-items: center; padding: 9px 14px; background: #FAFAF8; border-bottom: 1px solid #E2E4E8; }}
  .toolbar label {{ font-size: 11.5px; font-weight: 600; color: #525866; }}
  .toolbar select, .toolbar input {{ padding: 5px 9px; border-radius: 5px; border: 1px solid #C8CDD5; background: #FFFFFF; color: #111315; font-size: 12px; font-family: inherit; }}
  .toolbar button {{ padding: 5px 10px; border-radius: 5px; border: 1px solid #C8CDD5; background: #FFFFFF; color: #1F242D; font-weight: 600; font-size: 12px; cursor: pointer; font-family: inherit; }}
  .toolbar button:hover {{ background: #F3F4F6; }}
  .toolbar button.primary {{ background: #1F242D; color: #FFFFFF; border-color: #1F242D; }}
  .toolbar button.accent {{ background: #FCEEEB; color: #8E2B17; border-color: #F0C2B7; }}
  .studio-body {{ flex: 1; display: flex; min-height: 0; }}
  #cy {{
    flex: 1;
    background-color: #FCFCFA;
    background-image: radial-gradient(#E2E5EC 1px, transparent 1px);
    background-size: 22px 22px;
  }}
  .inspector {{
    width: 278px;
    border-left: 1px solid #E2E4E8;
    background: #FFFFFF;
    padding: 14px 16px;
    overflow-y: auto;
    display: flex;
    flex-direction: column;
    gap: 10px;
  }}
  @media (max-width: 860px) {{ .inspector {{ display: none; }} }}
  .eyebrow {{ font-family: 'JetBrains Mono', monospace; font-size: 10px; text-transform: uppercase; letter-spacing: 0.06em; color: #6B7280; }}
  .kv-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 6px; }}
  .kv {{ background: #F8F9FB; border: 1px solid #ECEEF2; border-radius: 5px; padding: 6px 8px; }}
  .kv .k {{ font-size: 10.5px; color: #6B7280; }}
  .kv .v {{ font-family: 'JetBrains Mono', monospace; font-size: 12.5px; font-weight: 600; color: #111315; margin-top: 1px; }}
  .edge-item {{ font-size: 11.5px; padding: 5px 7px; border-bottom: 1px solid #F1F2F5; display: flex; justify-content: space-between; gap: 6px; }}
  .statusbar {{ padding: 7px 14px; background: #FAFAF8; border-top: 1px solid #E2E4E8; font-size: 11.5px; display: flex; justify-content: space-between; align-items: center; color: #4B5563; flex-wrap: wrap; gap: 8px; }}
  .legend {{ display: flex; gap: 13px; flex-wrap: wrap; align-items: center; }}
  .dot {{ display: inline-block; width: 9px; height: 9px; border-radius: 50%; margin-right: 4px; vertical-align: middle; }}
  dialog {{ border: 1px solid #C8CDD5; border-radius: 8px; padding: 16px 20px; max-width: 420px; box-shadow: 0 16px 36px rgba(0,0,0,0.18); }}
  dialog::backdrop {{ background: rgba(15, 23, 42, 0.42); }}
</style>
</head>
<body>
<div class="toolbar">
  <label for="netMode">모드</label>
  <select id="netMode" onchange="switchNetwork()">
    <option value="dual">양익 다층 기전 네트워크 (L1–L5)</option>
    <option value="ppi">인간 STRING v12.0 PPI 서브네트워크</option>
  </select>
  <label for="layoutSel">배치</label>
  <select id="layoutSel" onchange="applyLayout()">
    <option value="preset">양익 계층 표준 (Stratified)</option>
    <option value="concentric">중심성 동심원 (Concentric)</option>
    <option value="cose">모듈 역학 배치 (CoSE)</option>
    <option value="circle">원형 배치 (Circular)</option>
    <option value="breadthfirst">계층 트리 (Hierarchy)</option>
  </select>
  <input type="text" id="searchBox" aria-label="노드 검색" placeholder="유전자·성분·균주 검색..." oninput="searchNode()"/>
  <button type="button" class="accent" onclick="highlightConvergent()">수렴 허브 강조</button>
  <button type="button" onclick="resetHighlight()">초기화</button>
  <button type="button" onclick="exportHighResPNG()">300 DPI PNG</button>
  <button type="button" class="primary" onclick="pushToDesktopCytoscape()">Cytoscape v3.10.3 앱 전송 &nearr;</button>
</div>
<div class="studio-body">
  <div id="cy"></div>
  <aside class="inspector" id="inspectorPane">
    <div class="eyebrow">Mechanism Node Inspector</div>
    <div id="inspTitle" style="font-size:15px;font-weight:700;color:#111315;">노드를 클릭해 기전 상세 보기</div>
    <div id="inspRole" style="font-size:11.5px;color:#525866;">좌측 캔버스에서 성분·미생물·유전자·KEGG 노드를 클릭하면 1-홉 활성(&rarr;) 및 억제(&#9508;) 경로와 정량 지표가 표시됩니다.</div>
    <div class="kv-grid" id="inspMetrics" style="display:none;">
      <div class="kv"><div class="k">Systemic P_sys</div><div class="v" id="mPsys">—</div></div>
      <div class="kv"><div class="k">Gut-Axis P_gut</div><div class="v" id="mPgut">—</div></div>
      <div class="kv"><div class="k">Harmonic H_conv</div><div class="v" id="mHarm">—</div></div>
      <div class="kv"><div class="k">PPI Centrality</div><div class="v" id="mCent">—</div></div>
    </div>
    <div id="inspEdgesTitle" class="eyebrow" style="margin-top:4px;display:none;">Connected 1-Hop Interactions</div>
    <div id="inspEdges"></div>
  </aside>
</div>
<div class="statusbar">
  <div class="legend">
    <span><i class="dot" style="background:#C84B31;border:1.5px solid #1F242D;"></i>양익 수렴 허브(L4)</span>
    <span><i class="dot" style="background:#3C5488;"></i>전신 흡수 성분(&#9670;)·표적</span>
    <span><i class="dot" style="background:#1F7A6E;"></i>장내 균주·신호대사체(&#11042;)</span>
    <span><i class="dot" style="background:#8C6D46;"></i>비흡수 배당체·다당류(&#9632;)</span>
    <span><i class="dot" style="background:#DCE1EB;border:1px solid #64748B;"></i>공표적 KEGG(L5)</span>
    <span style="font-family:'JetBrains Mono',monospace;">| 실선(&rarr;) 활성(+) &middot; 점선 T-bar(&#9508;) 억제(&minus;)</span>
  </div>
  <div id="infoText">마우스 휠 줌 · 드래그 이동 · 노드 클릭 시 1-홉 인과 스포트라이트</div>
</div>
<dialog id="cyDialog" closedby="any">
  <form method="dialog">
    <div style="font-weight:700;font-size:14px;margin-bottom:8px;">Cytoscape Desktop 연동</div>
    <p id="cyDialogMsg" style="font-size:12.5px;color:#374151;margin:0 0 14px;white-space:pre-line;"></p>
    <div style="text-align:right;"><button type="submit" style="padding:5px 12px;border-radius:5px;background:#1F242D;color:#fff;border:none;cursor:pointer;font-weight:600;">확인</button></div>
  </form>
</dialog>
<script>
const DUAL_ELEMENTS = {json.dumps(dual_elements, ensure_ascii=False)};
const PPI_ELEMENTS = {json.dumps(ppi_elements, ensure_ascii=False)};
const SLUG = {json.dumps(slug)};

const STYLE = [
  {{
    selector: 'node',
    style: {{
      'label': 'data(label)',
      'background-color': 'data(color)',
      'shape': 'data(shape)',
      'width': 'data(w)',
      'height': 'data(h)',
      'border-width': 'data(border_w)',
      'border-color': 'data(border_c)',
      'color': '#111315',
      'font-family': 'Inter, Noto Sans KR, sans-serif',
      'font-size': 'data(font_size)',
      'font-weight': 600,
      'text-valign': 'data(text_valign)',
      'text-halign': 'center',
      'text-margin-y': 'data(text_margin_y)',
      'text-outline-width': 2.4,
      'text-outline-color': '#FCFCFA',
      'text-outline-opacity': 0.92
    }}
  }},
  {{
    selector: 'edge',
    style: {{
      'width': 'data(width)',
      'line-color': 'data(ecolor)',
      'line-style': 'data(line_style)',
      'target-arrow-color': 'data(ecolor)',
      'target-arrow-shape': 'data(arrow)',
      'curve-style': 'bezier',
      'opacity': 0.68,
      'arrow-scale': 0.95
    }}
  }},
  {{ selector: '.dimmed', style: {{ 'opacity': 0.10 }} }},
  {{ selector: '.focused', style: {{ 'opacity': 1.0, 'border-width': 3.5, 'border-color': '#111315' }} }}
];

let cy = cytoscape({{
  container: document.getElementById('cy'),
  elements: DUAL_ELEMENTS,
  style: STYLE,
  layout: {{ name: 'preset', fit: true, padding: 44 }},
  wheelSensitivity: 0.20
}});

cy.on('tap', 'node', function(evt) {{
  const n = evt.target;
  const nhood = n.closedNeighborhood();
  cy.elements().addClass('dimmed').removeClass('focused');
  nhood.removeClass('dimmed');
  n.addClass('focused');

  document.getElementById('inspTitle').textContent = n.data('full_label');
  document.getElementById('inspRole').textContent = n.data('bucket_ko');
  document.getElementById('inspMetrics').style.display = 'grid';
  document.getElementById('mPsys').textContent = n.data('p_sys');
  document.getElementById('mPgut').textContent = n.data('p_gut');
  document.getElementById('mHarm').textContent = n.data('harm');
  document.getElementById('mCent').textContent = n.data('cent');

  const edges = n.connectedEdges();
  document.getElementById('inspEdgesTitle').style.display = 'block';
  const rows = [];
  edges.forEach(e => {{
    const other = (e.source().id() === n.id()) ? ('→ ' + e.target().data('full_label')) : (e.source().data('full_label') + ' →');
    const sBadge = e.data('sign_ko');
    const col = sBadge.includes('억제') ? '#C84B31' : (sBadge.includes('활성') ? '#3C5488' : '#6B7280');
    rows.push(`<div class="edge-item"><span style="font-weight:500;">${{other}}</span><span style="font-family:'JetBrains Mono',monospace;color:${{col}};font-weight:600;">${{sBadge}}</span></div>`);
  }});
  document.getElementById('inspEdges').innerHTML = rows.slice(0, 22).join('');
  document.getElementById('infoText').textContent = `${{n.data('full_label')}} (${{n.data('bucket_ko')}}) — 연결 엣지 ${{edges.length}}개`;
}});

cy.on('tap', function(evt) {{
  if (evt.target === cy) resetHighlight();
}});

function switchNetwork() {{
  const mode = document.getElementById('netMode').value;
  cy.elements().remove();
  if (mode === 'dual') {{
    cy.add(DUAL_ELEMENTS);
    document.getElementById('layoutSel').value = 'preset';
    cy.layout({{ name: 'preset', fit: true, padding: 44 }}).run();
  }} else {{
    cy.add(PPI_ELEMENTS);
    document.getElementById('layoutSel').value = 'concentric';
    cy.layout({{ name: 'concentric', concentric: n => (n.data('bucket') === 'Dual_Convergent_Hub' ? 100 : 0) + n.degree(), levelWidth: () => 3, padding: 48, animate: true }}).run();
  }}
  resetHighlight();
}}

function applyLayout() {{
  const lname = document.getElementById('layoutSel').value;
  if (lname === 'concentric') {{
    cy.layout({{ name: 'concentric', concentric: n => (n.data('bucket') === 'L4_Dual_Convergent' || n.data('bucket') === 'Dual_Convergent_Hub' ? 50 : 0) + n.degree(), levelWidth: () => 3, padding: 46, animate: true }}).run();
  }} else if (lname === 'cose') {{
    cy.layout({{ name: 'cose', animate: true, idealEdgeLength: 120, nodeRepulsion: 8500, padding: 46 }}).run();
  }} else {{
    cy.layout({{ name: lname, fit: true, padding: 46, animate: true }}).run();
  }}
}}

function searchNode() {{
  const q = document.getElementById('searchBox').value.trim().toLowerCase();
  if (!q) {{ resetHighlight(); return; }}
  const matched = cy.nodes().filter(n => n.data('full_label').toLowerCase().includes(q));
  if (matched.length > 0) {{
    cy.elements().addClass('dimmed').removeClass('focused');
    matched.closedNeighborhood().removeClass('dimmed');
    matched.addClass('focused');
  }}
}}

function highlightConvergent() {{
  const hubs = cy.nodes().filter(n => n.data('bucket') === 'L4_Dual_Convergent' || n.data('bucket') === 'Dual_Convergent_Hub');
  if (hubs.length > 0) {{
    cy.elements().addClass('dimmed').removeClass('focused');
    hubs.closedNeighborhood().removeClass('dimmed');
    hubs.addClass('focused');
  }}
}}

function resetHighlight() {{
  cy.elements().removeClass('dimmed').removeClass('focused');
  document.getElementById('infoText').textContent = '마우스 휠 줌 · 드래그 이동 · 노드 클릭 시 1-홉 인과 스포트라이트';
}}

function exportHighResPNG() {{
  const png64 = cy.png({{ full: true, scale: 3, bg: '#FFFFFF' }});
  const a = document.createElement('a');
  a.href = png64;
  a.download = SLUG + '_nature_cytoscape_300dpi.png';
  a.click();
}}

function notifyModal(msg) {{
  const d = document.getElementById('cyDialog');
  document.getElementById('cyDialogMsg').textContent = msg;
  if (!d.open) d.showModal();
}}

async function pushToDesktopCytoscape() {{
  document.getElementById('infoText').textContent = 'Cytoscape Desktop (v3.10.3) 실행 확인 및 NPG 스타일 전송 중...';
  try {{
    const res = await fetch('/api/cytoscape/push/' + encodeURIComponent(SLUG), {{ method: 'POST' }});
    const js = await res.json();
    notifyModal(js.message || JSON.stringify(js));
    document.getElementById('infoText').textContent = js.message || 'Cytoscape Desktop 전송 완료';
  }} catch (e) {{
    notifyModal('웹 워크스테이션 서버(http://127.0.0.1:8000)에서 실행 시 로컬 Cytoscape v3.10.3 자동 전송이 작동합니다.');
  }}
}}
</script>
</body>
</html>"""
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(doc, encoding="utf-8")
    return out_html


def generate_all_publication_figures(
    project_root: Path,
    slug: str,
    std_run_dir: Path,
    rep_dir: Path,
    online_string: bool = True,
) -> Dict[str, Any]:
    s1_df = pd.read_csv(std_run_dir / "stage1_metabolism/herbal_candidates_tiered.csv")
    s2_pairs_df = pd.read_csv(std_run_dir / "stage2_targets/systemic_compound_targets.csv")
    s3_paths_df = pd.read_csv(std_run_dir / "stage3_gut_axis/gut_axis_paths.csv")
    l4_df = pd.read_csv(std_run_dir / "stage4_synergy/l4_gene_synergy_table.csv")
    l5_df = pd.read_csv(std_run_dir / "stage4_synergy/l5_kegg_pathway_synergy.csv")
    gml_path = std_run_dir / "stage4_synergy/unified_dual_axis_network.graphml"

    ppi_net, ppi_source = fetch_string_ppi_subnetwork(
        l4_df["gene_symbol"].tolist(), project_root, online_string=online_string
    )
    ppi_png = rep_dir / "string_ppi_publication.png"
    ppi_stats = render_string_ppi_publication_figure(
        l4_df, ppi_net, ppi_source, std_run_dir / "stage5_ppi", ppi_png
    )

    kegg_outs = render_kegg_publication_figures(l4_df, l5_df, rep_dir)
    sankey_html = render_sankey_mechanism_flow(
        s1_df, s2_pairs_df, s3_paths_df, l4_df, l5_df, rep_dir / "sankey_mechanism_flow.html"
    )
    heatmap_png = render_dual_axis_heatmap(
        l4_df, ppi_stats["degree_centrality"], rep_dir / "dual_axis_heatmap_matrix.png"
    )
    cyto_html = render_cytoscape_js_web_studio(
        gml_path, ppi_net, l4_df, ppi_stats["degree_centrality"], slug, rep_dir / "cytoscape_web_studio.html"
    )

    return {
        "ppi_source": ppi_source,
        "ppi_edges": ppi_stats["ppi_edges"],
        "string_ppi_png": str(ppi_png),
        "string_ppi_svg": ppi_stats["svg_path"],
        "kegg_publication_png": kegg_outs["png_path"],
        "kegg_publication_svg": kegg_outs["svg_path"],
        "kegg_official_map_html": kegg_outs["official_map_html"],
        "sankey_html": str(sankey_html),
        "heatmap_png": str(heatmap_png),
        "heatmap_svg": str(heatmap_png.with_suffix(".svg")),
        "cytoscape_studio_html": str(cyto_html),
    }
