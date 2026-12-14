---
name: cytoscape-network-bridge
description: Synchronizes multilayer Dual-Wing pharmacological networks and human STRING v12.0 PPI subnetworks to Cytoscape.js Web Studio and installed Cytoscape Desktop (v3.10.3 via CyREST port 1234), applying pharmacological edge glyphs (activation arrows and inhibition T-bars), Nature NPG palettes, and 300-DPI exports. Use when launching or pushing networks to Cytoscape Desktop, styling CyREST visual properties, or customizing Cytoscape.js studios.
---

# Cytoscape Desktop (`CyREST`) & Cytoscape.js Network Bridge Skill

Bridges Stage 4 (`unified_dual_axis_network.graphml`) and Stage 5 (STRING v12.0 PPI) directly to both the embedded browser Cytoscape.js 3.29 Studio and the local Cytoscape Desktop application (`cytoscape_desktop_bridge.py`).

## Key Capabilities & Rules

1. **Installed Cytoscape Desktop Discovery (`get_cytoscape_status`)**:
   - On Windows, prefer complete installations containing bundled `jre/bin/java.exe` (e.g., `C:/Program Files/Cytoscape_v3.10.3/Cytoscape.exe`) over partial user-profile directories; on macOS, inspect `/Applications/Cytoscape_v3*/Cytoscape.app`.
   - Probe `http://127.0.0.1:1234/v1` with a fast timeout (`<= 1.5s`). When auto-launching (`ensure_cytoscape_running`), keep `wait_timeout_sec <= 4` so web API endpoints never block while OS JVM startup completes.
2. **Pharmacological Visual Style (`NP_QuadAxis_Nature_NPG_v4`)**:
   - Always map signed edges using discrete `EDGE_TARGET_ARROW_SHAPE`:
     - Positive / Activation (`sign >= 0`): `DELTA` (Desktop) / `triangle` + `solid` line (`#3C5488`)
     - Negative / Inhibition (`sign < 0`): `T` (Desktop) / `tee` + `dashed` line (`#C84B31`)
     - Pathway Membership (`L4_to_L5_KEGG`): `ARROW` / `vee` + `dotted` line (`#94A3B8`)
     - Undirected PPI (`STRING_v12`): `NONE` / `none` (`#CBD5E1`, `#C84B31` on hub-incident edges)
   - Apply Nature NPG white-paper palette (`NETWORK_BACKGROUND_PAINT: #FFFFFF`, `#C84B31` Dual-Convergent Hubs, `#5B7FA6`/`#3C5488` Systemic, `#1F7A6E`/`#359688` Gut Microbe/Metabolite, `#8C6D46` Unabsorbed Glycosides, `#5E6B8C` KEGG Pathways).
3. **Web Studio Parity (`publication_figures.py -> render_cytoscape_js_web_studio`)**:
   - Use white-paper micro-dot canvas (`#FCFCFA`), dark `#111315` haloed node labels, right-hand live Node Mechanism Inspector Drawer, and `<dialog closedby="any">` feedback modals (never `alert()`).

## Usage

```powershell
# Check local Cytoscape Desktop & CyREST port 1234 status
.venv/Scripts/python.exe -c "from cytoscape_desktop_bridge import get_cytoscape_status; print(get_cytoscape_status())"

# Push any completed report slug to Cytoscape Desktop (Dual-Wing + STRING PPI)
.venv/Scripts/python.exe -c "from pathlib import Path; from cytoscape_desktop_bridge import push_report_to_cytoscape_desktop; print(push_report_to_cytoscape_desktop(Path('.').resolve(), 'SH068_Oryeong_San_SH'))"
```
