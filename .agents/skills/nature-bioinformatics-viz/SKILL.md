---
name: nature-bioinformatics-viz
description: Designs and generates Nature Portfolio and Bioconductor reference-grade bioinformatics visualizations (Vector SVG + 300-DPI PNG), including clusterProfiler enrichplot dot-stem charts, ComplexHeatmap multi-track matrices, ggraph concentric-crescent PPI networks, pure SVG alluvial flows, Squidpy spatial Visium maps, and White-Paper Cytoscape.js studios. Use whenever creating, fixing, or auditing scientific charts, KEGG/STRING/Cytoscape networks, omics plots, or eliminating default matplotlib/Plotly slop graphics.
---

# Nature Bioinformatics & Clinical Editorial Visualization Engine

Eliminates default matplotlib/Plotly "AI-slop" aesthetics (4-sided black boxes, rainbow `plasma`/`YlGnBu` colormaps, neon primary RGB, hairball spring layouts, fat opaque bars, and raster font mismatch) by enforcing Nature Portfolio (`ggsci` NPG) and Clinical Reverse Mechanism Lab design standards.

## Mandatory Design Invariants

1. **Vector-First Dual Output (`.svg` + 300-DPI `.png`)**:
   - Keep real `<text>` elements in SVG (`plt.rcParams["svg.fonttype"] = "none"`), inject Google Fonts (`Inter`, `Plus Jakarta Sans`, `Noto Sans KR`, `JetBrains Mono`), and strip fixed width/height attributes in favor of responsive `viewBox` (`style="width:100%;height:auto;display:block;"`).
   - Serve `.svg` in web interfaces so chart typography matches UI typography 1:1; retain 300-DPI `.png` for Base64/Word manuscript exports.
2. **Restrained Nature NPG + Clinical Editorial Palette (`nature_figure_theme.py`)**:
   - **Systemic Blood Wing**: Slate-Navy `#3C5488` / Steel-Blue `#5B7FA6` (tint `#EBF0F6`)
   - **Gut Microbiome Wing**: Botanical Teal `#1F7A6E` / `#359688` (tint `#E7F3F0`)
   - **Dual-Axis Convergent Hub**: Terracotta-Vermilion `#C84B31` (tint `#FCEEEB`) — never neon `#FF0000` or `#FACC15`
   - **Unabsorbed Glycoside / Glycan**: Warm Ochre `#8C6D46`
   - **Total / Primary Delta Bar**: Charcoal `#1F242D`; **Baseline / Null**: Cool Slate `#94A3B8`
3. **Open Despined Geometry & Lowercase Panel Headers**:
   - Always hide `top` and `right` spines (`style_axis(ax)`), use `0.65pt` `#ECEEF2` gridlines only along the quantitative axis, and place bold lowercase panel letters (`a`, `b`, `c`) + left-aligned editorial claim headers (`add_panel_header(...)`) above the plot.
4. **Data-Honest Chart Archetypes**:
   - **KEGG Enrichment**: `clusterProfiler::enrichplot` horizontal stem + dot (`size = hit count`, `color = CMAP_FDR`) paired with thin (`height <= 0.44`) decomposed horizontal wing bars + right-aligned tabular `PCSI`. Always sanitize semicolon gene strings against `"nan"`.
   - **STRING PPI**: Collision-free concentric-crescent radial layout (`Dual_Convergent_Hub` inner ring `r = 0.30`, `Systemic` left arc `104°..256°`, `Gut` right arc `76°..-76°`) with quadratic Bezier chords (`Path.CURVE3`) and outward radial labels (`0%` label collision).
   - **Null & Bootstrap Distributions**: Smooth Gaussian KDE density curves with shaded empirical tail/95% CI and horizontal forest whisker bar — avoid coarse stair-step histograms.
   - **Multi-Evidence Matrices**: Bioconductor `ComplexHeatmap` 3-track layout (left categorical role strip + `1.6pt` white-grid slate matrix + right marginal `Joint Activity` barplot).
   - **2x2 Factorial Omics**: Show individual biological replicate strip-jitter points + mean crossbar + 95% CI whiskers (`n = replicates`, never bare opaque bars).
   - **Alluvial Flows & Cytoscape Studios**: Use pure Vector SVG cubic Bezier alluvial strata (untruncated outer labels, upstream+downstream BFS causal spotlighting) and White-Paper `#FCFCFA` micro-dot Cytoscape.js canvas with right-hand Node Inspector Drawer.

## Reference Modules & Execution

- Core theme & SVG injector: `nature_figure_theme.py`
- Network, KEGG, STRING, ComplexHeatmap, Alluvial & Cytoscape Studio: `publication_figures.py`
- Omics & Quad-Axis plots: `transcriptomic_synergy_factorial_test.py`, `spatial_visium_synergy_analysis.py`, `spatial_deconv_covariate_synergy.py`, `stage8_pk_admet_organ_axis.py`, `stage9_koremap_disease_reversal.py`

## Validation Checklist

- [ ] Both `.svg` and `.png` exist for every static figure.
- [ ] Zero `"nan"` gene badges in `kegg_official_map_viewer.html`.
- [ ] Zero overlapping gene symbols in `string_ppi_publication.svg` and `sankey_mechanism_flow.html`.
- [ ] No blocking `alert()` calls in embedded HTML studios (use `<dialog closedby="any">`).
