"""
Nature Portfolio & Clinical Editorial Bioinformatics Figure Theme (`nature_figure_theme.py`).
Standardizes all scientific plots across Stages 4–9 onto a unified, zero-slop visual system inspired by:
  - Nature Biotechnology / Nature Microbiology / Nature Medicine / Bioinformatics figure specifications
  - R `ggsci::pal_npg("nrc")`, `ComplexHeatmap`, `clusterProfiler::enrichplot`, `ggraph`, and `Squidpy`
  - Editorial Clinical Reverse Mechanism Lab horizontal decomposition & tabular-metric typography.

Outputs BOTH crisp vector `.svg` (with live web font stack `'Inter', 'Plus Jakarta Sans', 'Noto Sans KR'`
and `'JetBrains Mono'` tabular numerals so charts match the web UI 1:1) AND 300-DPI `.png` for offline/Word export.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# Unified Restrained Nature NPG + Clinical Editorial Palette
NPG: Dict[str, str] = {
    "ink": "#111315",
    "charcoal": "#1F242D",
    "slate_text": "#4B5563",
    "muted": "#6B7280",
    "grid": "#ECEEF2",
    "spine": "#94A3B8",
    "bg": "#FFFFFF",
    "panel_tint": "#F8F9FB",
    # Pharmacological Wings (NPG + Image 9 Slate-Blue / Botanical Teal / Terracotta-Vermilion)
    "sys": "#3C5488",          # NPG Dark Slate-Navy (Systemic Wing primary)
    "sys_mid": "#5B7FA6",      # Clinical Editorial Steel-Blue (Systemic bars)
    "sys_tint": "#EBF0F6",
    "gut": "#1F7A6E",          # Refined NPG Botanical Teal (Gut Microbiome Wing)
    "gut_mid": "#359688",
    "gut_tint": "#E7F3F0",
    "hub": "#C84B31",          # NPG Terracotta-Vermilion (Dual-Axis Convergent Hub)
    "hub_mid": "#DC654B",
    "hub_tint": "#FCEEEB",
    "glycan": "#8C6D46",       # Warm Ochre-Umber (Unabsorbed Glycoside / Polysaccharide)
    "glycan_tint": "#F5EFE6",
    "kegg": "#5E6B8C",         # Muted Indigo-Slate (Pathway / Module)
    "kegg_tint": "#EEF0F6",
    "neutral": "#94A3B8",      # Control / Null baseline
    "neutral_tint": "#E2E6EC",
}

# Muted Perceptual Cell-Type Palette for Stage 7B Deconvolution (Okabe-Ito / NPG harmonized)
CELLTYPE_PALETTE = ["#3C5488", "#1F7A6E", "#C84B31", "#8C6D46", "#7A869A", "#5B7FA6", "#A3B18A"]

# Custom Perceptual Sequential & Diverging Colormaps (Zero Neon Rainbow / Plasma)
CMAP_FDR = LinearSegmentedColormap.from_list(
    "npg_fdr_terracotta",
    ["#F2E7E1", "#E5B29E", "#D6775B", "#C84B31", "#7D2414"],
    N=256,
)

CMAP_HEATMAP = LinearSegmentedColormap.from_list(
    "npg_complex_slate",
    ["#F6F7F9", "#DCE4EE", "#9EB4CE", "#5B7FA6", "#2B406B"],
    N=256,
)

CMAP_SPATIAL_DIV = LinearSegmentedColormap.from_list(
    "npg_spatial_div",
    ["#3C5488", "#7E96B8", "#F4F4F1", "#DE8A73", "#C84B31"],
    N=256,
)

_SVG_FONT_STYLE = (
    "<style type=\"text/css\">"
    "@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700"
    "&amp;family=JetBrains+Mono:wght@400;500;600;700&amp;family=Noto+Sans+KR:wght@400;500;600;700&amp;display=swap');"
    "text { font-family: 'Inter', 'Noto Sans KR', -apple-system, BlinkMacSystemFont, 'Malgun Gothic', sans-serif !important; }"
    "</style>"
)


def apply_nature_rcparams() -> None:
    """Configures Matplotlib for Nature-grade vector SVG and 300-DPI PNG rendering."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [
            "Malgun Gothic", "Apple SD Gothic Neo", "AppleGothic", "NanumGothic", "Arial", "DejaVu Sans",
        ],
        "axes.unicode_minus": False,
        "svg.fonttype": "none",  # Keep real crisp <text> nodes in SVG instead of thick converted paths!
        "figure.facecolor": NPG["bg"],
        "axes.facecolor": NPG["bg"],
        "axes.edgecolor": NPG["spine"],
        "axes.linewidth": 0.75,
        "axes.labelsize": 8.6,
        "axes.labelcolor": NPG["charcoal"],
        "axes.labelweight": "medium",
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.2,
        "xtick.color": NPG["slate_text"],
        "ytick.color": NPG["ink"],
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 3.2,
        "ytick.major.size": 3.2,
        "legend.frameon": False,
        "legend.fontsize": 7.8,
        "grid.color": NPG["grid"],
        "grid.linewidth": 0.6,
        "grid.linestyle": "-",
    })


def style_axis(
    ax: plt.Axes,
    grid_axis: str = "x",
    despine_left: bool = False,
    despine_bottom: bool = False,
) -> None:
    """Applies Nature / `cowplot` open-spine editorial geometry."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if despine_left:
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    else:
        ax.spines["left"].set_color(NPG["spine"])
        ax.spines["left"].set_linewidth(0.75)
    if despine_bottom:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
    else:
        ax.spines["bottom"].set_color(NPG["spine"])
        ax.spines["bottom"].set_linewidth(0.75)

    ax.grid(False)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=NPG["grid"], linewidth=0.65, linestyle="-", zorder=0)
    ax.set_axisbelow(True)


def add_panel_header(
    ax: plt.Axes,
    letter: str,
    title: str,
    subtitle: str = "",
    x_offset: float = -0.02,
    y_offset: float = 1.11,
) -> None:
    """Adds a Nature-style lowercase bold panel tag (`a`, `b`, `c`) + left-aligned editorial claim & metric subtitle."""
    ax.text(
        x_offset,
        y_offset,
        letter.lower(),
        transform=ax.transAxes,
        fontsize=11.5,
        fontweight="bold",
        color=NPG["ink"],
        va="bottom",
        ha="right",
    )
    ax.text(
        0.0,
        y_offset,
        title,
        transform=ax.transAxes,
        fontsize=9.6,
        fontweight="bold",
        color=NPG["ink"],
        va="bottom",
        ha="left",
    )
    if subtitle:
        ax.text(
            0.0,
            y_offset - 0.055,
            subtitle,
            transform=ax.transAxes,
            fontsize=7.9,
            color=NPG["muted"],
            va="bottom",
            ha="left",
        )


def save_nature_figure(fig: plt.Figure, out_png: Path, dpi: int = 300) -> Tuple[Path, Path]:
    """Saves BOTH a razor-sharp web-font-styled `.svg` (responsive `width=100%` viewBox)
    AND a 300-DPI publication `.png`."""
    out_png.parent.mkdir(parents=True, exist_ok=True)
    out_svg = out_png.with_suffix(".svg")

    fig.savefig(out_png, dpi=dpi, bbox_inches="tight", facecolor=NPG["bg"], pad_inches=0.14)
    fig.savefig(out_svg, format="svg", bbox_inches="tight", facecolor=NPG["bg"], pad_inches=0.14)

    # Inject Google Fonts stylesheet & make SVG fluidly responsive via viewBox
    raw_svg = out_svg.read_text(encoding="utf-8")
    raw_svg = re.sub(
        r'(<svg\b[^>]*?)\s+width="[^"]+"\s+height="[^"]+"',
        r'\1 style="width:100%;height:auto;display:block;"',
        raw_svg,
        count=1,
    )
    if "<defs>" in raw_svg:
        raw_svg = raw_svg.replace("<defs>", "<defs>" + _SVG_FONT_STYLE, 1)
    out_svg.write_text(raw_svg, encoding="utf-8")
    return out_png, out_svg
