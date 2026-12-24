"""
Automated Verification Suite for v5.0:
- Complete 890-prescription / 232-materia-medica / 151-compound / 14-DB unified DuckDB pharmacopoeia
  (273 Shanghan-Jingui + 69 Sasang + 317 Wenbing + 214 Modern Specialized Clinicians + 17 Core)
- Zero '국의대사' / '國醫大師' strings across DuckDB, UI, and inference outputs
- Standardized mathematical & systems-biology English nomenclature (`QTMIG`, `TBBN`, `CPV`, `LPF [ACF+PPF]`, `CPE`, `AST`)
  with zero legacy TCM coinage strings (`증소`, `삼계쌍망`, `사계삼망`, `증명`, `병위증소`, `병성증소`, `부동역치`)
- Strict biopharmaceutical route separation (`oral` vs `injectable`) for verified Animal, Venom Peptide, and Mammalian Cell/ECM DBs
  (`UniProt Tox-Prot`, `VenomKB v2.0`, `DBAASP v3`, `THPdb2`, `MatrisomeDB 2.0`)
- 4-Lineage Precision Diagnostic Board, Bayesian active differential questions, 4-Lineage Consensus Matrix, negative ruling-out CPV evidence, and `/api/federation/toxprot` (strictly decoupled from any standalone clinic homepage files)
"""

from __future__ import annotations

import asyncio
import json
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import duckdb
import pytest
from rdkit import Chem

from animal_venom_cell_db import (
    ANIMAL_VENOM_CELL_DB_REGISTRY,
    ORAL_ONLY_ANIMAL_HERB_IDS,
    PARENTERAL_ONLY_BIOLOGIC_HERB_IDS,
    query_uniprot_toxprot_live,
)
from external_db_federation import DB_REGISTRY_SPEC
from formula_lineage_atlas import build_formula_atlas_graph, compare_formula_pair
from np_duckdb_resolver import init_and_seed_duckdb, resolve_prescription
import webapp_main
from wenbing_master_formulas_catalog import MODERN_CLINICAL_10_ROSTER
from zhengsu_quad_axis_engine import (
    CLINICAL_PRESET_CASES,
    CLINICAL_SYMPTOM_SCALE,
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


def test_duckdb_890_pharmacopoeia_zero_guoyi_and_rdkit_smiles_integrity() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    con = duckdb.connect(str(db_path), read_only=True)
    try:
        n_formulas = con.execute("SELECT COUNT(*) FROM formulas").fetchone()[0]
        n_herbs = con.execute("SELECT COUNT(*) FROM herbs").fetchone()[0]
        n_compounds = con.execute("SELECT COUNT(*) FROM compounds").fetchone()[0]
        assert n_formulas == 890
        assert n_herbs == 234
        assert n_compounds == 151
        assert len(DB_REGISTRY_SPEC) == 14
        assert len(ANIMAL_VENOM_CELL_DB_REGISTRY) == 5

        n_wb = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'WB_%'").fetchone()[0]
        n_wbtb = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'WB_TB%'").fetchone()[0]
        n_gd = con.execute("SELECT COUNT(*) FROM formulas WHERE formula_slug LIKE 'GD%'").fetchone()[0]
        assert n_wb == 317
        assert n_wbtb >= 192
        assert n_gd == 214
        assert len(MODERN_CLINICAL_10_ROSTER) == 10

        # Strictly zero '국의대사' / '國醫大師' / 'Guoyi' occurrences across formulas
        bad_guoyi = con.execute(
            """
            SELECT COUNT(*) FROM formulas
            WHERE korean_name LIKE '%국의대사%'
               OR disease_context LIKE '%국의대사%'
               OR indication LIKE '%국의대사%'
               OR english_name LIKE '%Guoyi%'
               OR disease_context LIKE '%國醫大師%'
            """
        ).fetchone()[0]
        assert bad_guoyi == 0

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

        # Validate 100% RDKit Canonical SMILES across all 151 compounds (including venom peptide pharmacophores & PDRN)
        comp_rows = con.execute("SELECT compound_id, compound_name, smiles FROM compounds").fetchall()
        for cid, cname, smi in comp_rows:
            mol = Chem.MolFromSmiles(smi)
            assert mol is not None, f"Invalid RDKit SMILES for {cid} ({cname}): {smi}"
    finally:
        con.close()


def test_strict_oral_vs_parenteral_animal_venom_cell_route_separation() -> None:
    init_and_seed_duckdb(PROJECT_ROOT)

    # 1. Parenteral-only purified venom / cell biologics (H221..H227) MUST fail in oral mode
    with pytest.raises(ValueError):
        resolve_prescription(
            project_root=PROJECT_ROOT,
            formula_slug=None,
            herb_queries=["apis_venom_sweet_purified"],
            out_slug="_pytest_bad_oral_venom",
            administration_route="oral",
        )

    # 2. Parenteral-only purified venom / cell biologics MUST succeed in injectable mode
    ok_inj = resolve_prescription(
        project_root=PROJECT_ROOT,
        formula_slug=None,
        herb_queries=["apis_venom_sweet_purified", "pdrn_salmon_polynucleotide_inj"],
        out_slug="_pytest_ok_inj_biologic",
        administration_route="injectable",
        parenteral_config={"extraction_method": "water_ultrafiltered", "parenteral_subtype": "acupoint_pharmacopuncture"},
    )
    assert ok_inj["administration_route"] == "injectable"

    # 3. Oral-only unfractionated animal matrix (e.g., hirudo_oral_powder / scolopendra) MUST fail in injectable mode
    with pytest.raises(ValueError):
        resolve_prescription(
            project_root=PROJECT_ROOT,
            formula_slug=None,
            herb_queries=["hirudo_oral_powder"],
            out_slug="_pytest_bad_inj_crude_animal",
            administration_route="injectable",
        )

    # 4. Oral-only animal matrix MUST succeed in oral mode
    ok_oral = resolve_prescription(
        project_root=PROJECT_ROOT,
        formula_slug=None,
        herb_queries=["hirudo_oral_powder", "astragali_radix"],
        out_slug="_pytest_ok_oral_animal",
        administration_route="oral",
    )
    assert ok_oral["administration_route"] == "oral"

    import shutil
    for tmp_slug in ("_pytest_bad_oral_venom", "_pytest_ok_inj_biologic", "_pytest_bad_inj_crude_animal", "_pytest_ok_oral_animal"):
        shutil.rmtree(PROJECT_ROOT / "data/resolved" / tmp_slug, ignore_errors=True)


def test_four_lineage_atlas_and_pairwise_comparator() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    expected_min_nodes = {"shanghan": 273, "sasang": 69, "wenbing": 317, "modern_clinical": 214}
    for trad, min_n in expected_min_nodes.items():
        graph = build_formula_atlas_graph(db_path, tradition=trad)
        assert len(graph["nodes"]) >= min_n, (trad, len(graph["nodes"]))
        assert len(graph["edges"]) >= 25, (trad, len(graph["edges"]))
        assert "국의대사" not in json.dumps(graph, ensure_ascii=False)

        if trad in ("wenbing", "modern_clinical"):
            e0 = graph["edges"][0]
            cmp_res = compare_formula_pair(db_path, e0["source"], e0["target"])
            assert "base" in cmp_res and "target" in cmp_res and "wing_shift" in cmp_res


def test_qtmig_53_lpf_nomenclature_4lineage_consensus_and_negative_cpv() -> None:
    assert len(ZHENGSU_53_CATALOG) == 53
    assert len(CLINICAL_SYMPTOM_SCALE) >= 136
    n_loc = sum(1 for v in ZHENGSU_53_CATALOG.values() if v["kind"] == "location")
    n_nat = sum(1 for v in ZHENGSU_53_CATALOG.values() if v["kind"] == "nature")
    assert n_loc == 20
    assert n_nat == 33

    schema = get_zhengsu_studio_schema(PROJECT_ROOT)
    assert schema["total_formulas"] == 890
    assert schema["total_herbs"] == 234
    assert schema["total_lpf_factors"] == 53
    assert len(schema["modern_clinical_10_roster"]) == 10
    assert len(schema["lineage_axes"]) == 5

    # Ensure zero legacy TCM coinage strings or '국의대사' in schema & inference payloads
    forbidden_re = re.compile(r"증소|삼계쌍망|사계삼망|증후(?!군)|증명|국의대사|國醫大師|병위증소|병성증소|부동역치")
    assert not forbidden_re.search(json.dumps(schema, ensure_ascii=False))

    preset_neuro = next(p for p in CLINICAL_PRESET_CASES if "Neuropathic" in p["title_ko"] or "두중" in p["title_ko"])
    sym_with_negative = list(preset_neuro["symptoms"]) + [{"code": "S004", "severity": -0.8}]
    res = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=sym_with_negative,
        constitution_id=preset_neuro["constitution"],
        free_text=preset_neuro.get("free_text", ""),
        tradition_filter="all",
        top_n=10,
    )
    assert not forbidden_re.search(json.dumps(res, ensure_ascii=False))

    diff = res["differentiation"]
    assert "QTMIG" in diff["nomenclature_framework"]
    assert len(diff["active_differential_questions"]) >= 3
    total_active = len(diff["active_locations"]) + len(diff["active_natures"])
    assert 1 <= total_active <= 8

    # 4-Lineage Consensus Matrix returns top #1 prescription for all 4 lineages
    consensus = res["oral_best_per_lineage"]
    assert {x["lineage_key"] for x in consensus} == {"shanghan", "sasang", "wenbing", "modern_clinical"}

    ranked = res["oral_ranked_prescriptions"]
    assert len(ranked) == 10
    assert ranked[0]["posterior_prob_pct"] >= ranked[-1]["posterior_prob_pct"]
    assert ranked[0]["trs_patient"] > 0.0

    # Oral De Novo Synthesis must NEVER include parenteral-only GI-degraded biologics
    denovo = res["oral_de_novo_synthesis"]
    assert len(denovo["herbs"]) == 5
    for h in denovo["herbs"]:
        assert h["herb_id"] not in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS


def test_parenteral_botanical_and_venom_cell_biologics_with_iv_blockade() -> None:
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

    # Botanical tracks must strictly exclude oral-only crude animal matrices AND parenteral biologics
    for s in pharm_a["single_herb_ranked"]:
        assert s["herb_count"] == 1
        assert s["herb_ids"][0] not in ORAL_ONLY_ANIMAL_HERB_IDS
        assert s["herb_ids"][0] not in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS
        assert max(s["mrgprx2_risk"], s["hemolysis_risk"], s["wfi_precip_risk"]) < 0.52

    for f in pharm_a["few_herb_compositions"]:
        assert 2 <= f["herb_count"] <= 3
        for hid in f["herb_ids"]:
            assert hid not in ORAL_ONLY_ANIMAL_HERB_IDS
        assert max(f["mrgprx2_risk"], f["hemolysis_risk"], f["wfi_precip_risk"]) < 0.50

    # Track D-3: Purified Venom Peptides & Mammalian Cell/ECM Biologics are ranked in non-IV route
    biologics = pharm_a["parenteral_venom_cell_biologics"]
    assert len(biologics) >= 3
    bio_ids = {b["herb_id"] for b in biologics}
    assert bio_ids.issubset(PARENTERAL_ONLY_BIOLOGIC_HERB_IDS)
    assert "H221" in bio_ids or "H227" in bio_ids

    # Intravenous route override MUST block pore-forming Sweet Bee Venom (H221) & all non-IV venom peptides via DBAASP gate!
    res_iv = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_joint["symptoms"],
        constitution_id=preset_joint["constitution"],
        parenteral_route="intravenous",
    )
    pharm_iv = res_iv["pharmacopuncture_analysis"]
    assert pharm_iv["recommended_route"] == "intravenous"
    iv_bio_ids = {b["herb_id"] for b in pharm_iv["parenteral_venom_cell_biologics"]}
    assert "H221" not in iv_bio_ids
    assert "H222" not in iv_bio_ids
    assert "H227" not in iv_bio_ids
    for item in pharm_iv["single_herb_ranked"] + pharm_iv["few_herb_compositions"]:
        assert max(item["mrgprx2_risk"], item["hemolysis_risk"], item["wfi_precip_risk"]) < 0.36


def test_fastapi_qtmig_toxprot_and_non_invasive_workstation_harmony() -> None:
    forbidden_re = re.compile(r"증소|삼계쌍망|사계삼망|증후(?!군)|증명|국의대사|國醫大師|병위증소|병성증소|부동역치")

    c_home, b_home = asyncio.run(_asgi_call(webapp_main.app, "GET", "/"))
    assert c_home == 200
    home_html = b_home.decode("utf-8")
    assert "QTMIG" in home_html
    assert not forbidden_re.search(home_html)
    # Existing workstation buttons & presets remain 100% preserved
    assert "pushCurrentToCytoscapeDesktop()" in home_html
    assert "single_paeonia_etoh70" in home_html
    route_paths = {getattr(r, "path", "") for r in webapp_main.app.routes}
    assert "/" in route_paths and "/api/zhengsu/infer" in route_paths and "/api/federation/toxprot" in route_paths

    c_tox, b_tox = asyncio.run(_asgi_call(webapp_main.app, "GET", "/api/federation/toxprot", query_string="q=Apis"))
    assert c_tox == 200
    tox_j = json.loads(b_tox.decode("utf-8"))
    assert tox_j["ok"] is True
    assert len(tox_j["entries"]) >= 1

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
    assert len(inf["oral_best_per_lineage"]) == 4

    c_at, b_at = asyncio.run(_asgi_call(webapp_main.app, "GET", "/api/formulas/atlas", query_string="tradition=modern_clinical"))
    assert c_at == 200
    at_j = json.loads(b_at.decode("utf-8"))
    assert at_j["ok"] is True
    assert len(at_j["nodes"]) == 214
