from __future__ import annotations

import asyncio
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
from typing import Any, Dict, Set, Tuple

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


def test_4lineage_overlapping_relationship_atlas_and_multicluster_hybrids() -> None:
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
        assert (w, h) == (2440, 1720)
        assert len(nodes) == exp_nodes
        assert len(sectors) == exp_sectors

        nmap = {n["slug"]: n for n in nodes}
        assert len(g["featured_pairs"]) >= 8
        for fp in g["featured_pairs"]:
            assert fp["base"] in nmap and fp["target"] in nmap

        # Zero out-of-bounds nodes on compact 2440x1720 relationship canvas
        for n in nodes:
            assert 40.0 <= n["x"] <= w - 40.0, f"OOB x for {trad} {n['slug']}: {n['x']}"
            assert 30.0 <= n["y"] <= h - 30.0, f"OOB y for {trad} {n['slug']}: {n['y']}"

        # Zero exact duplicate circle stack-ups (<18px) while preserving overlapping cluster web
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                a, b = nodes[i], nodes[j]
                assert math.hypot(a["x"] - b["x"], a["y"] - b["y"]) >= 17.5

        # Zero isolated nodes & zero directed cycles
        deg = Counter()
        adj = defaultdict(list)
        cross_edges = []
        for e in edges:
            u, v = e["source"], e["target"]
            assert u in nmap and v in nmap and u != v
            deg[u] += 1
            deg[v] += 1
            adj[u].append(v)
            if nmap[u]["family"] != nmap[v]["family"]:
                cross_edges.append(e)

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

        # Count overlapping sector halo pairs
        ov_pairs = 0
        for i in range(len(sectors)):
            for j in range(i + 1, len(sectors)):
                s1, s2 = sectors[i], sectors[j]
                d_norm = math.hypot(
                    abs(s1["cx"] - s2["cx"]) / (s1["rx"] + s2["rx"]),
                    abs(s1["cy"] - s2["cy"]) / (s1["ry"] + s2["ry"]),
                )
                if d_norm < 1.0:
                    ov_pairs += 1

        if trad == "shanghan":
            assert len(cross_edges) >= 150
            assert ov_pairs >= 18
        elif trad == "wenbing":
            assert len(cross_edges) >= 40
            assert ov_pairs >= 16
        elif trad == "sasang":
            # Strictly 0 cross-constitutional edges among 태양인 / 소양인 / 태음인 / 소음인
            const_cross = [
                e for e in cross_edges
                if nmap[e["source"]]["family"].startswith("동의수세보원·")
                and nmap[e["target"]]["family"].startswith("동의수세보원·")
            ]
            assert len(const_cross) == 0

    # Verify iconic multi-cluster hybrid prescriptions in Shanghan connect to ALL their parent lineages
    # and sit spatially in the overlapping zone between their parent cluster centers!
    g_sh = build_formula_atlas_graph(db_path, tradition="shanghan")
    sh_nodes = {n["slug"]: n for n in g_sh["nodes"]}
    sh_secs = {s["family"]: s for s in g_sh["sectors"]}

    def _connected_families(slug: str) -> Set[str]:
        fams = {sh_nodes[slug]["family"]}
        for e in g_sh["edges"]:
            if e["target"] == slug:
                fams.add(sh_nodes[e["source"]]["family"])
            elif e["source"] == slug:
                fams.add(sh_nodes[e["target"]]["family"])
        return fams

    # 1) 시호계지탕: 시호탕 계보 + 계지탕 계보
    assert {"시호탕 계보", "계지탕 계보"}.issubset(_connected_families("SH031_Siho_Gyeji_Tang"))
    n_sg = sh_nodes["SH031_Siho_Gyeji_Tang"]
    assert sh_secs["계지탕 계보"]["cx"] < n_sg["x"] < sh_secs["시호탕 계보"]["cx"]

    # 2) 계마각반탕, 계2마1탕, 계2월1탕: 계지탕 계보 + 마황·청룡·월비 계보
    for gm_slug in ("SH011_Gyeji_Mahwang_Gakban_Tang", "SH012_Gyeji_I_Mahwang_Il_Tang", "SH013_Gyeji_I_Wolbi_Il_Tang"):
        assert {"계지탕 계보", "마황·청룡·월비 계보"}.issubset(_connected_families(gm_slug))
        n_gm = sh_nodes[gm_slug]
        assert sh_secs["마황·청룡·월비 계보"]["cx"] < n_gm["x"] < sh_secs["계지탕 계보"]["cx"]

    # 3) 시령탕 (시호+오령), 대시호탕 (시호+승기), 후박칠물탕 (승기+계지+기역), 도인승기탕 (승기+계지+활혈), 진무탕 & 복령사역탕
    assert {"시호탕 계보", "오령·저령·영계 이수 계보"}.issubset(_connected_families("SJ_P5_Siryeong_Tang"))
    assert {"시호탕 계보", "승기·함흉·대황 계보"}.issubset(_connected_families("SH030_Daesiho_Tang"))
    assert {"승기·함흉·대황 계보", "계지탕 계보", "반하·귤피·후박 기역 계보"}.issubset(_connected_families("SJ_P7_Hubak_Chilmul_Tang"))
    assert {"승기·함흉·대황 계보", "계지탕 계보", "활혈·어혈·부인·잡병 계보"}.issubset(_connected_families("SH045_Dohaek_Seunggi_Tang"))
    assert {"사역·부자·진무 계보", "오령·저령·영계 이수 계보"}.issubset(_connected_families("SH085_Jinmu_Tang"))
    assert {"사역·부자·진무 계보", "이중탕 계보", "오령·저령·영계 이수 계보"}.issubset(_connected_families("SH079_Bokryeong_Sayeok_Tang"))


def test_wenbing_fumai_sanjia_and_neighborhood_4lineage() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    cmp_fumai = compare_formula_pair(db_path, "WB_TB138", "WB_TB145")
    added_names = {x["herb_name"] for x in cmp_fumai["diff"]["added_herbs"]}
    assert {"모려", "별갑", "귀판"}.issubset(added_names)

    cmp_oryeong = compare_formula_pair(db_path, "WB_TB079", "WB_TB088")
    added_or = {x["herb_name"] for x in cmp_oryeong["diff"]["added_herbs"]}
    assert {"방기", "의이인"}.issubset(added_or)

    for focus in ("WB_TB138", "GD02_LiDiangui_01_Huazhuo_Jiedu", "SS_TE04_Yeolda_Hanso_Tang", "SH031_Siho_Gyeji_Tang"):
        nb = get_formula_neighborhood_comparisons(db_path, focus, max_neighbors=3)
        assert nb["available"] is True
        assert len(nb["comparisons"]) >= 1

    code_home, raw_home = asyncio.run(_asgi_get("/"))
    assert code_home == 200
    html_home = raw_home.decode("utf-8")
    assert "v5.2" in html_home
    assert 'id="atlasTraditionTablist"' in html_home
    assert 'viewBox="0 0 2440 1720"' in html_home

    code_wb, raw_wb = asyncio.run(_asgi_get("/api/formulas/atlas", "tradition=wenbing"))
    assert code_wb == 200
    js_wb = json.loads(raw_wb.decode("utf-8"))
    assert js_wb["ok"] is True
    assert js_wb["node_count"] == 317
    assert len(js_wb["sectors"]) == 12
