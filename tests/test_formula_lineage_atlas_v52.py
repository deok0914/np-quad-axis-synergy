from __future__ import annotations

import asyncio
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from formula_lineage_atlas import (
    build_formula_atlas_graph,
    compare_formula_pair,
    get_formula_neighborhood_comparisons,
)
from np_duckdb_resolver import init_and_seed_duckdb
import webapp_main

PROJECT_ROOT = Path(__file__).resolve().parent.parent


async def _asgi_get(path: str, query_string: str = "") -> Tuple[int, bytes]:
    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": "GET",
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("utf-8"),
        "query_string": query_string.encode("utf-8"),
        "headers": [(b"host", b"testserver")],
        "client": ("127.0.0.1", 50000),
        "server": ("testserver", 80),
    }
    sent = False
    status_code = 500
    chunks = []

    async def receive() -> Dict[str, Any]:
        nonlocal sent
        if not sent:
            sent = True
            return {"type": "http.request", "body": b"", "more_body": False}
        return {"type": "http.disconnect"}

    async def send(message: Dict[str, Any]) -> None:
        nonlocal status_code
        if message["type"] == "http.response.start":
            status_code = int(message["status"])
        elif message["type"] == "http.response.body":
            chunks.append(message.get("body", b""))

    await webapp_main.app(scope, receive, send)
    return status_code, b"".join(chunks)


def test_4lineage_formula_atlas_dag_zero_overlap_and_wenbing_12sectors() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    expected = {
        "shanghan": (273, 14),
        "sasang": (75, 5),
        "wenbing": (317, 12),
        "modern_clinical": (214, 10),
    }
    for trad, (exp_nodes, exp_sectors) in expected.items():
        g = build_formula_atlas_graph(db_path, tradition=trad)
        nodes = g["nodes"]
        edges = g["edges"]
        sectors = g["sectors"]
        w, h = g["canvas"]["width"], g["canvas"]["height"]
        assert len(nodes) == exp_nodes
        assert len(sectors) == exp_sectors

        nmap = {n["slug"]: n for n in nodes}
        # Every featured pair must belong to this tradition's active nodes
        assert len(g["featured_pairs"]) >= 8
        for fp in g["featured_pairs"]:
            assert fp["base"] in nmap and fp["target"] in nmap

        # Zero out-of-bounds nodes
        for n in nodes:
            assert 40.0 <= n["x"] <= w - 40.0, f"OOB x for {trad} {n['slug']}: {n['x']}"
            assert 30.0 <= n["y"] <= h - 30.0, f"OOB y for {trad} {n['slug']}: {n['y']}"

        # Zero severe node overlaps & zero label-box collisions
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                a, b = nodes[i], nodes[j]
                dx = abs(a["x"] - b["x"])
                dy = abs(a["y"] - b["y"])
                assert math.hypot(dx, dy) >= 28.0, f"Node overlap in {trad}: {a['short_name']} vs {b['short_name']}"
                assert not (dx < 62.0 and dy < 22.0), f"Label collision in {trad}: {a['short_name']} vs {b['short_name']}"

        # Zero sector halo overlaps
        for i in range(len(sectors)):
            for j in range(i + 1, len(sectors)):
                s1, s2 = sectors[i], sectors[j]
                d_norm = math.hypot(
                    abs(s1["cx"] - s2["cx"]) / (s1["rx"] + s2["rx"]),
                    abs(s1["cy"] - s2["cy"]) / (s1["ry"] + s2["ry"]),
                )
                assert d_norm >= 0.95, f"Sector overlap in {trad}: {s1['family']} vs {s2['family']}"

        # Zero isolated nodes & zero directed cycles (strict DAG)
        deg = Counter()
        adj = defaultdict(list)
        for e in edges:
            u, v = e["source"], e["target"]
            assert u in nmap and v in nmap and u != v
            deg[u] += 1
            deg[v] += 1
            adj[u].append(v)
            if trad == "modern_clinical":
                assert nmap[u]["family"] == nmap[v]["family"]

        assert all(deg[n["slug"]] >= 1 for n in nodes), f"Isolated node in {trad}"

        state: Dict[str, int] = {n["slug"]: 0 for n in nodes}

        def _visit(u: str) -> None:
            state[u] = 1
            for v in adj[u]:
                assert state[v] != 1, f"Directed cycle detected in {trad} at {u} -> {v}"
                if state[v] == 0:
                    _visit(v)
            state[u] = 2

        for n in nodes:
            if state[n["slug"]] == 0:
                _visit(n["slug"])


def test_wenbing_fumai_sanjia_and_neighborhood_4lineage() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    cmp_fumai = compare_formula_pair(db_path, "WB_TB138", "WB_TB145")
    added_names = {x["herb_name"] for x in cmp_fumai["diff"]["added_herbs"]}
    assert {"모려", "별갑", "귀판"}.issubset(added_names)

    cmp_oryeong = compare_formula_pair(db_path, "WB_TB079", "WB_TB088")
    added_or = {x["herb_name"] for x in cmp_oryeong["diff"]["added_herbs"]}
    assert {"방기", "의이인"}.issubset(added_or)

    for focus in ("WB_TB138", "GD02_LiDiangui_01_Huazhuo_Jiedu", "SS_TE04_Yeolda_Hanso_Tang", "SH001_Gyeji_Tang"):
        nb = get_formula_neighborhood_comparisons(db_path, focus, max_neighbors=3)
        assert nb["available"] is True
        assert len(nb["comparisons"]) >= 1

    code_home, raw_home = asyncio.run(_asgi_get("/"))
    assert code_home == 200
    html_home = raw_home.decode("utf-8")
    assert "v5.2" in html_home
    assert 'id="atlasTraditionTablist"' in html_home

    code_wb, raw_wb = asyncio.run(_asgi_get("/api/formulas/atlas", "tradition=wenbing"))
    assert code_wb == 200
    js_wb = json.loads(raw_wb.decode("utf-8"))
    assert js_wb["ok"] is True
    assert js_wb["node_count"] == 317
    assert len(js_wb["sectors"]) == 12
