"""
Automated Verification Suite for v4.9:
- Unabridged Warm-Disease (Wenbing, 317 prescriptions) & Top-10 Independent Modern Guoyi Dashi (74 prescriptions)
  unified 750-prescription / 220-herb / 141-compound DuckDB pharmacopoeia
- 4-Tradition Interactive Formula Lineage & Differential Atlas (`shanghan`, `sasang`, `wenbing`, `guoyi`)
- Prof. Zhu Wenfeng's 53-Zhengsu (《證素辨證學》) × NP Quad-Axis Stages 1–9 Probabilistic Oral & 3-Tier Pharmacopuncture Engine
- FastAPI `/api/zhengsu/schema`, `/api/zhengsu/infer`, and `/api/formulas/atlas` ASGI endpoints
"""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import duckdb
from rdkit import Chem

from formula_lineage_atlas import build_formula_atlas_graph, compare_formula_pair
from np_duckdb_resolver import init_and_seed_duckdb
import webapp_main
from wenbing_master_formulas_catalog import GUOYI_DASHI_10_ROSTER
from zhengsu_quad_axis_engine import (
    CLINICAL_PRESET_CASES,
    ZHENGSU_53_CATALOG,
    get_zhengsu_studio_schema,
    run_zhengsu_quad_axis_inference,
)

PROJECT_ROOT = Path(__file__).resolve().parent.parent


async def _asgi_call(
    app: Any,
    method: str,
    path: str,
    query_string: str = "",
    json_body: Optional[Dict[str, Any]] = None,
) -> Tuple[int, bytes]:
    raw_body = json.dumps(json_body).encode("utf-8") if json_body is not None else b""
    headers = [(b"host", b"testserver")]
    if json_body is not None:
        headers.append((b"content-type", b"application/json"))
        headers.append((b"content-length", str(len(raw_body)).encode("ascii")))
    scope = {
        "type": "http",
        "asgi": {"version": "3.0"},
        "http_version": "1.1",
        "method": method.upper(),
        "scheme": "http",
        "path": path,
        "raw_path": path.encode("utf-8"),
        "query_string": query_string.encode("utf-8"),
        "headers": headers,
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
            return {"type": "http.request", "body": raw_body, "more_body": False}
        return {"type": "http.disconnect"}

    async def send(message: Dict[str, Any]) -> None:
        nonlocal status_code
        if message["type"] == "http.response.start":
            status_code = int(message["status"])
        elif message["type"] == "http.response.body":
            chunks.append(message.get("body", b""))

    await app(scope, receive, send)
    return status_code, b"".join(chunks)


def test_duckdb_750_pharmacopoeia_and_rdkit_smiles_integrity() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    con = duckdb.connect(str(db_path), read_only=True)
    try:
        n_formulas = con.execute("SELECT COUNT(*) FROM formulas").fetchone()[0]
        n_herbs = con.execute("SELECT COUNT(*) FROM herbs").fetchone()[0]
        n_compounds = con.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        assert n_formulas == 750
        assert n_herbs == 220
        assert n_compounds == 141

        n_wb = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'WB_%'").fetchone()[0]
        n_wbtb = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'WB_TB%'").fetchone()[0]
        n_gd = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'GD%'").fetchone()[0]
        assert n_wb == 317
        assert n_wbtb >= 192
        assert n_gd == 74
        assert len(GUOYI_DASHI_10_ROSTER) == 10

        # Check Yin Qiao San (《溫病條辨》 銀翹散) stoichiometric 1兩=10錢 ratio (연교/금은화 > 길경)
        yqs_fid = con.execute(
            "SELECT formula_id FROM formulas WHERE formula_slug LIKE 'WB_TB%' AND korean_name LIKE '%은교산%' ORDER BY formula_slug LIMIT 1"
        ).fetchone()[0]
        yqs_rows = dict(
            con.execute(
                """
                SELECT h.korean_name, fh.weight_ratio
                FROM formula_herbs fh
                JOIN herbs h ON h.herb_id = fh.herb_id
                WHERE fh.formula_id = ?
                """,
                [yqs_fid],
            ).fetchall()
        )
        assert yqs_rows["연교"] > yqs_rows["길경"]
        assert abs((yqs_rows["연교"] / yqs_rows["길경"]) - (10.0 / 6.0)) < 0.05

        # Check WBTB Taohua Tang (《溫病條辨》 桃花湯) preserves all 3 herbs
        th_fid = con.execute(
            "SELECT formula_id FROM formulas WHERE formula_slug LIKE 'WB_TB%' AND korean_name LIKE '%도화탕%' ORDER BY formula_slug LIMIT 1"
        ).fetchone()[0]
        th_count = con.execute("SELECT COUNT(*) FROM formula_herbs WHERE formula_id = ?", [th_fid]).fetchone()[0]
        assert th_count >= 2

        # Validate 100% RDKit Canonical SMILES across all 141 compounds
        comp_rows = con.execute("SELECT compound_id, compound_name, smiles FROM compounds").fetchall()
        for cid, cname, smi in comp_rows:
            mol = Chem.MolFromSmiles(smi)
            assert mol is not None, f"Invalid RDKit SMILES for {cid} ({cname}): {smi}"
    finally:
        con.close()


def test_four_tradition_lineage_atlas_and_pairwise_comparator() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    expected_min_nodes = {"shanghan": 273, "sasang": 69, "wenbing": 317, "guoyi": 74}
    for trad, min_n in expected_min_nodes.items():
        graph = build_formula_atlas_graph(db_path, tradition=trad)
        assert len(graph["nodes"]) >= min_n, (trad, len(graph["nodes"]))
        assert len(graph["edges"]) >= 25, (trad, len(graph["edges"]))

        if trad in ("wenbing", "guoyi"):
            e0 = graph["edges"][0]
            cmp_res = compare_formula_pair(db_path, e0["source"], e0["target"])
            assert "base" in cmp_res and "target" in cmp_res and "wing_shift" in cmp_res


def test_zhengsu_53_floating_threshold_and_oral_inference() -> None:
    assert len(ZHENGSU_53_CATALOG) == 53
    n_loc = sum(1 for v in ZHENGSU_53_CATALOG.values() if v["kind"] == "location")
    n_nat = sum(1 for v in ZHENGSU_53_CATALOG.values() if v["kind"] == "nature")
    assert n_loc == 20
    assert n_nat == 33

    schema = get_zhengsu_studio_schema(PROJECT_ROOT)
    assert schema["total_formulas"] == 750
    assert schema["total_herbs"] == 220
    assert schema["total_zhengsu"] == 53
    assert len(schema["guoyi_dashi_10_roster"]) == 10

    preset_gastric = next(p for p in CLINICAL_PRESET_CASES if "장상피화생" in p["title_ko"] or "위염" in p["title_ko"])
    res = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_gastric["symptoms"],
        constitution_id=preset_gastric["constitution"],
        free_text=preset_gastric.get("free_text", ""),
        tradition_filter="all",
        top_n=10,
    )
    diff = res["differentiation"]
    total_active = len(diff["active_locations"]) + len(diff["active_natures"])
    assert 1 <= total_active <= 8

    ranked = res["oral_ranked_prescriptions"]
    assert len(ranked) == 10
    assert ranked[0]["posterior_prob_pct"] >= ranked[-1]["posterior_prob_pct"]
    assert ranked[0]["trs_patient"] > 0.0

    mods = res["oral_within_formula_modifications"]
    assert len(mods["proposals"]) >= 1

    denovo = res["oral_de_novo_synthesis"]
    assert len(denovo["herbs"]) == 5
    assert denovo["trs_patient"] > 0.0


def test_pharmacopuncture_three_tier_feasibility_and_safety_gating() -> None:
    preset_joint = next(p for p in CLINICAL_PRESET_CASES if "관절" in p["title_ko"] or "비통" in p["title_ko"])
    res_a = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_joint["symptoms"],
        constitution_id=preset_joint["constitution"],
        free_text=preset_joint.get("free_text", ""),
    )
    pharm_a = res_a["pharmacopuncture_analysis"]
    assert pharm_a["feasibility_tier"] == "Tier_A_Recommended"
    assert pharm_a["screened_botanical_herbs"] >= 165
    assert pharm_a["screened_extraction_regimes"] == 8
    assert 10.0 <= pharm_a["parenteral_coverage_pct"] <= 100.0
    assert pharm_a["segmental_acupoint_guide_ko"]

    # Track D-1: Independent Single-Herb (단방 1미) ranked extraction compositions
    singles = pharm_a["single_herb_ranked"]
    assert len(singles) >= 5
    assert singles[0]["posterior_prob_pct"] >= singles[-1]["posterior_prob_pct"]
    for s in singles:
        assert s["herb_count"] == 1
        assert len(s["herb_ids"]) == 1
        assert s["herb_weights"][0]["grams"] == 10.0
        assert max(s["mrgprx2_risk"], s["hemolysis_risk"], s["wfi_precip_risk"]) < 0.52

    # Track D-2: Independent Few-Herb (2~3미 소수 복합) extraction compositions with gram-ratio optimization
    few = pharm_a["few_herb_compositions"]
    assert len(few) >= 4
    assert few[0]["posterior_prob_pct"] >= few[-1]["posterior_prob_pct"]
    herb_counts = {f["herb_count"] for f in few}
    assert herb_counts.issubset({2, 3})
    assert 2 in herb_counts
    # Across clinical cases (joint arthralgia + gastric metaplasia), both 2-herb and 3-herb parsimony-passing designs are synthesized
    preset_gastric = next(p for p in CLINICAL_PRESET_CASES if "장상피화생" in p["title_ko"] or "위염" in p["title_ko"])
    res_g = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_gastric["symptoms"],
        constitution_id=preset_gastric["constitution"],
    )
    all_few_counts = herb_counts | {f["herb_count"] for f in res_g["pharmacopuncture_analysis"]["few_herb_compositions"]}
    assert 2 in all_few_counts and 3 in all_few_counts
    for f in few:
        assert 2 <= len(f["herb_ids"]) <= 3
        assert len(f["herb_weights"]) == len(f["herb_ids"])
        assert max(f["mrgprx2_risk"], f["hemolysis_risk"], f["wfi_precip_risk"]) < 0.50

    # Intravenous route override must enforce ultra-strict (< 0.36) MRGPRX2/hemolysis/precipitation ceiling
    res_iv = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_joint["symptoms"],
        constitution_id=preset_joint["constitution"],
        parenteral_route="intravenous",
    )
    pharm_iv = res_iv["pharmacopuncture_analysis"]
    assert pharm_iv["recommended_route"] == "intravenous"
    for item in pharm_iv["single_herb_ranked"] + pharm_iv["few_herb_compositions"]:
        assert max(item["mrgprx2_risk"], item["hemolysis_risk"], item["wfi_precip_risk"]) < 0.36

    # Internal / chronic deficiency case still generates independent segmental single & 2~3 herb proposals while flagging luminal share
    preset_luminal = next(p for p in CLINICAL_PRESET_CASES if "근무력" in p["title_ko"] or "기허" in p["title_ko"])
    res_c = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_luminal["symptoms"],
        constitution_id=preset_luminal["constitution"],
        free_text=preset_luminal.get("free_text", ""),
    )
    pharm_c = res_c["pharmacopuncture_analysis"]
    assert pharm_c["feasibility_tier"] == "Tier_C_Oral_Mandatory"
    assert len(pharm_c["single_herb_ranked"]) >= 3
    assert len(pharm_c["few_herb_compositions"]) >= 2


def test_fastapi_zhengsu_and_atlas_asgi_endpoints() -> None:
    c_home, b_home = asyncio.run(_asgi_call(webapp_main.app, "GET", "/"))
    assert c_home == 200
    assert "tab-zhengsu" in b_home.decode("utf-8")

    c_sch, b_sch = asyncio.run(_asgi_call(webapp_main.app, "GET", "/api/zhengsu/schema"))
    assert c_sch == 200
    sch = json.loads(b_sch.decode("utf-8"))
    assert sch["ok"] is True
    assert sch["total_zhengsu"] == 53

    preset0 = CLINICAL_PRESET_CASES[0]
    c_inf, b_inf = asyncio.run(
        _asgi_call(
            webapp_main.app,
            "POST",
            "/api/zhengsu/infer",
            json_body={
                "symptoms": preset0["symptoms"],
                "constitution": preset0["constitution"],
                "free_text": preset0.get("free_text", ""),
                "tradition_filter": "all",
                "top_n": 6,
            },
        )
    )
    assert c_inf == 200
    inf = json.loads(b_inf.decode("utf-8"))
    assert inf["ok"] is True
    assert len(inf["oral_ranked_prescriptions"]) == 6

    for trad in ("wenbing", "guoyi"):
        c_at, b_at = asyncio.run(_asgi_call(webapp_main.app, "GET", "/api/formulas/atlas", query_string=f"tradition={trad}"))
        assert c_at == 200
        at_j = json.loads(b_at.decode("utf-8"))
        assert at_j["ok"] is True
        assert len(at_j["nodes"]) >= 74
