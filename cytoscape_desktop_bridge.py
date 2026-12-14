"""
Direct CyREST Automation Bridge to Installed Cytoscape Desktop (Windows & macOS).
Detected PC Installation: `C:\\Program Files\\Cytoscape_v3.10.3\\Cytoscape.exe` (with bundled OpenJDK 17.0.5 & cy-rest 3.13.2).
Features:
  - Auto-detects Cytoscape Desktop binary across Windows (`C:\\Program Files\\Cytoscape*`) and macOS (`/Applications/Cytoscape*`)
  - Auto-launches Cytoscape Desktop if CyREST (`http://127.0.0.1:1234/v1`) is not yet listening
  - Pushes both the Dual-Wing Multilayer Synergy Network (with publication shapes, colors, coordinates,
    activation arrows `DELTA` and inhibition T-bars `T`) and the Human STRING PPI Subnetwork into Cytoscape Desktop!
"""

from __future__ import annotations

import glob
import json
import logging
import platform
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import networkx as nx
import pandas as pd
import requests

from publication_figures import fetch_string_ppi_subnetwork
from visualize_dual_wing_cytoscape import LAYER_COLOR_MAP, compute_dual_wing_positions

logger = logging.getLogger("cytoscape_bridge")

CYREST_BASE = "http://127.0.0.1:1234/v1"


def find_cytoscape_executable() -> Optional[Path]:
    sys_name = platform.system().lower()
    if "windows" in sys_name:
        # Prefer complete Program Files installation with bundled JRE first
        candidates = [
            Path(r"C:\Program Files\Cytoscape_v3.10.3\Cytoscape.exe"),
            *[Path(p) for p in sorted(glob.glob(r"C:\Program Files\Cytoscape*\Cytoscape.exe"), reverse=True)],
            *[Path(p) for p in sorted(glob.glob(str(Path.home() / r"AppData\Local\Programs\Cytoscape*\Cytoscape.exe")), reverse=True)],
        ]
        for c in candidates:
            if c.is_file() and (c.parent / "jre").is_dir():
                return c
        for c in candidates:
            if c.is_file():
                return c
    elif "darwin" in sys_name:
        mac_cands = [
            *[Path(p) for p in sorted(glob.glob("/Applications/Cytoscape*/Cytoscape.app/Contents/MacOS/JavaApplicationStub"), reverse=True)],
            *[Path(p) for p in sorted(glob.glob("/Applications/Cytoscape*/cytoscape.sh"), reverse=True)],
        ]
        for c in mac_cands:
            if c.exists():
                return c
    return None


def get_cytoscape_status() -> Dict[str, Any]:
    exe = find_cytoscape_executable()
    running = False
    api_version = None
    try:
        r = requests.get(f"{CYREST_BASE}/version", timeout=1.5)
        if r.status_code == 200:
            running = True
            api_version = r.json()
    except Exception:
        pass
    return {
        "installed": exe is not None,
        "executable_path": str(exe) if exe else None,
        "bundled_java_17": str(exe.parent / "jre/bin/java.exe") if (exe and (exe.parent / "jre").is_dir()) else None,
        "cyrest_running": running,
        "cyrest_version": api_version,
    }


def ensure_cytoscape_running(auto_launch: bool = True, wait_timeout_sec: int = 4) -> Dict[str, Any]:
    st = get_cytoscape_status()
    if st["cyrest_running"]:
        return st
    if not auto_launch or not st["installed"]:
        return st

    exe = Path(st["executable_path"])
    logger.info("Cytoscape Desktop 자동 실행 중: %s", exe)
    subprocess.Popen([str(exe)], cwd=str(exe.parent))

    deadline = time.time() + wait_timeout_sec
    while time.time() < deadline:
        time.sleep(2.0)
        st_now = get_cytoscape_status()
        if st_now["cyrest_running"]:
            return st_now
    return get_cytoscape_status()


def _apply_dual_axis_visual_style(style_name: str = "NP_DualAxis_Publication_v2") -> None:
    # Delete existing style of same name if present to refresh cleanly
    try:
        requests.delete(f"{CYREST_BASE}/styles/{style_name}", timeout=3)
    except Exception:
        pass

    style_payload = {
        "title": style_name,
        "defaults": [
            {"visualProperty": "NETWORK_BACKGROUND_PAINT", "value": "#FFFFFF"},
            {"visualProperty": "NODE_LABEL_FONT_SIZE", "value": 12},
            {"visualProperty": "NODE_LABEL_COLOR", "value": "#0F172A"},
            {"visualProperty": "NODE_BORDER_WIDTH", "value": 2.0},
            {"visualProperty": "NODE_BORDER_PAINT", "value": "#1E293B"},
            {"visualProperty": "EDGE_OPACITY", "value": 195},
            {"visualProperty": "EDGE_WIDTH", "value": 2.0},
        ],
        "mappings": [
            {
                "mappingType": "passthrough",
                "mappingColumn": "label",
                "mappingColumnType": "String",
                "visualProperty": "NODE_LABEL",
            },
            {
                "mappingType": "passthrough",
                "mappingColumn": "color",
                "mappingColumnType": "String",
                "visualProperty": "NODE_FILL_COLOR",
            },
            {
                "mappingType": "passthrough",
                "mappingColumn": "cy_shape",
                "mappingColumnType": "String",
                "visualProperty": "NODE_SHAPE",
            },
            {
                "mappingType": "passthrough",
                "mappingColumn": "size",
                "mappingColumnType": "Double",
                "visualProperty": "NODE_SIZE",
            },
            {
                "mappingType": "passthrough",
                "mappingColumn": "ecolor",
                "mappingColumnType": "String",
                "visualProperty": "EDGE_STROKE_UNSELECTED_PAINT",
            },
            {
                "mappingType": "passthrough",
                "mappingColumn": "ecolor",
                "mappingColumnType": "String",
                "visualProperty": "EDGE_TARGET_ARROW_UNSELECTED_PAINT",
            },
            {
                "mappingType": "discrete",
                "mappingColumn": "sign_str",
                "mappingColumnType": "String",
                "visualProperty": "EDGE_TARGET_ARROW_SHAPE",
                "map": [
                    {"key": "pos", "value": "DELTA"},
                    {"key": "neg", "value": "T"},
                    {"key": "kegg", "value": "ARROW"},
                    {"key": "ppi", "value": "NONE"},
                ],
            },
        ],
    }
    requests.post(f"{CYREST_BASE}/styles", json=style_payload, timeout=6)


def push_report_to_cytoscape_desktop(project_root: Path, slug: str, auto_launch: bool = True) -> Dict[str, Any]:
    st = ensure_cytoscape_running(auto_launch=auto_launch)
    if not st["cyrest_running"]:
        if st["installed"]:
            return {
                "ok": False,
                "launched": True,
                "message": "Cytoscape Desktop (v3.10.3) 앱을 방금 실행했습니다! 초기 로딩(약 15~20초)이 끝난 뒤 전송 버튼을 한 번 더 눌러주세요.",
            }
        return {
            "ok": False,
            "launched": False,
            "message": "Cytoscape Desktop 설치 경로를 찾지 못했습니다.",
        }

    std_run = project_root / "runs" / slug / "standard"
    gml_path = std_run / "stage4_synergy/unified_dual_axis_network.graphml"
    l4_csv = std_run / "stage4_synergy/l4_gene_synergy_table.csv"
    if not gml_path.is_file() or not l4_csv.is_file():
        raise FileNotFoundError(f"Run files not found for {slug}")

    G = nx.read_graphml(str(gml_path))
    if not isinstance(G, nx.DiGraph):
        G = nx.DiGraph(G)
    l4_df = pd.read_csv(l4_csv)
    pos, node_bucket = compute_dual_wing_positions(G)

    cy_shape_map = {
        "L1_Systemic_Bioavailable": "DIAMOND",
        "L4_Systemic_Only": "ELLIPSE",
        "L4_Dual_Convergent": "ELLIPSE",
        "L5_KEGG_Pathway": "HEXAGON",
        "L4_Gut_Only": "ELLIPSE",
        "L3_Microbial_Metabolite": "OCTAGON",
        "L2_Gut_Microbe": "ROUND_RECTANGLE",
        "L1_Unabsorbed_Compound": "PARALLELOGRAM",
    }

    npg_cy_colors = {
        "L1_Systemic_Bioavailable": "#5B7FA6",
        "L4_Systemic_Only": "#3C5488",
        "L4_Dual_Convergent": "#C84B31",
        "L5_KEGG_Pathway": "#5E6B8C",
        "L4_Gut_Only": "#1F7A6E",
        "L3_Microbial_Metabolite": "#359688",
        "L2_Gut_Microbe": "#2F855A",
        "L1_Unabsorbed_Compound": "#8C6D46",
    }

    nodes_cy = []
    for n, attrs in G.nodes(data=True):
        b = node_bucket.get(n, "L4_Gut_Only")
        lbl = str(attrs.get("label", n)).split(" (")[0]
        x_px = float(pos.get(n, (0.0, 0.0))[0]) * 235.0
        y_px = -float(pos.get(n, (0.0, 0.0))[1]) * 94.0
        sz = 58.0 if b == "L4_Dual_Convergent" else (48.0 if b == "L5_KEGG_Pathway" else 38.0)
        nodes_cy.append({
            "data": {
                "id": str(n),
                "name": str(n),
                "label": lbl,
                "bucket": b,
                "color": npg_cy_colors.get(b, "#3C5488"),
                "cy_shape": cy_shape_map.get(b, "ELLIPSE"),
                "size": sz,
            },
            "position": {"x": x_px, "y": y_px},
        })

    edges_cy = []
    for idx, (u, v, eattrs) in enumerate(G.edges(data=True)):
        sign = int(float(eattrs.get("sign", 1)))
        etype = str(eattrs.get("edge_type", ""))
        is_kegg = etype == "L4_to_L5_KEGG"
        edges_cy.append({
            "data": {
                "id": f"e_{idx}",
                "source": str(u),
                "target": str(v),
                "interaction": etype,
                "sign_str": "kegg" if is_kegg else ("pos" if sign >= 0 else "neg"),
                "ecolor": "#94A3B8" if is_kegg else ("#3C5488" if sign >= 0 else "#C84B31"),
            }
        })

    style_name = "NP_QuadAxis_Nature_NPG_v4"
    _apply_dual_axis_visual_style(style_name)

    net_payload = {
        "data": {"name": f"[Dual-Wing] {slug}"},
        "elements": {"nodes": nodes_cy, "edges": edges_cy},
    }
    r1 = requests.post(
        f"{CYREST_BASE}/networks?collection=NP_Dual_Axis_Synergy&title={slug}_DualWing",
        json=net_payload,
        timeout=10,
    )
    suid_dual = r1.json().get("networkSUID")
    if suid_dual:
        requests.get(f"{CYREST_BASE}/apply/styles/{style_name}/{suid_dual}", timeout=5)
        requests.get(f"{CYREST_BASE}/apply/fit/{suid_dual}", timeout=5)

    # Push 2nd Network: Human STRING PPI Subnetwork
    ppi_net, ppi_src = fetch_string_ppi_subnetwork(l4_df["gene_symbol"].tolist(), project_root)
    deg_c = nx.degree_centrality(ppi_net) if len(ppi_net) > 1 else {}
    role_map = {str(r["gene_symbol"]): str(r["axis_role"]) for _, r in l4_df.iterrows()}
    role_colors = {"Dual_Convergent_Hub": "#C84B31", "Systemic_Only": "#5B7FA6", "Gut_Axis_Only": "#1F7A6E"}

    ppi_nodes = [
        {
            "data": {
                "id": g,
                "name": g,
                "label": g,
                "bucket": role_map.get(g, "Systemic_Only"),
                "color": role_colors.get(role_map.get(g, "Systemic_Only"), "#2563EB"),
                "cy_shape": "ELLIPSE",
                "size": 36.0 + 55.0 * deg_c.get(g, 0.05),
            }
        }
        for g in ppi_net.nodes()
    ]
    ppi_edges = [
        {
            "data": {
                "id": f"pe_{i}",
                "source": u,
                "target": v,
                "interaction": "pp",
                "sign_str": "ppi",
                "ecolor": "#64748B",
            }
        }
        for i, (u, v) in enumerate(ppi_net.edges())
    ]
    r2 = requests.post(
        f"{CYREST_BASE}/networks?collection=NP_Dual_Axis_Synergy&title={slug}_STRING_PPI",
        json={"data": {"name": f"[STRING-PPI] {slug} ({ppi_src})"}, "elements": {"nodes": ppi_nodes, "edges": ppi_edges}},
        timeout=10,
    )
    suid_ppi = r2.json().get("networkSUID")
    if suid_ppi:
        requests.get(f"{CYREST_BASE}/apply/layouts/force-directed/{suid_ppi}", timeout=8)
        requests.get(f"{CYREST_BASE}/apply/styles/{style_name}/{suid_ppi}", timeout=5)
        requests.get(f"{CYREST_BASE}/apply/fit/{suid_ppi}", timeout=5)

    return {
        "ok": True,
        "dual_wing_suid": suid_dual,
        "string_ppi_suid": suid_ppi,
        "executable": st["executable_path"],
        "message": f"Cytoscape Desktop (v3.10.3)으로 [{slug}] 양익 다층 네트워크와 STRING PPI 네트워크 2종을 논문용 스타일과 함께 전송 완료했습니다!",
    }
