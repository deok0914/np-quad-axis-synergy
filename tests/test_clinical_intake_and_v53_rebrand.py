# -*- coding: utf-8 -*-
"""Regression & scientific verification suite for NP Quad-Axis v5.3:
1. 16-Section True Clinical Patient Intake Questionnaire (`✓` / `?` / numeric + Psychology/Sleep/Temperament)
2. Platform-native rebranding (`Quad-Axis Q-TRS` & `Quad-Axis 3D 결합 포켓 스튜디오`)
3. Parenteral-only Animal Pharmacopuncture (`동물 조직·세포 재생 분획` & `정제 동물독[베놈] 펩타이드`, `H221..H227`, `H233`, `H234`)
"""

from __future__ import annotations

import asyncio
import json
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from animal_venom_cell_db import (
    HERBS_ANIMAL_VENOM_CELL_EXTRA,
    PARENTERAL_BIOLOGIC_SPECS,
    PARENTERAL_ONLY_BIOLOGIC_HERB_IDS,
)
from clinical_intake_questionnaire import (
    CLINICAL_INTAKE_PRESETS,
    compile_intake_questionnaire,
    get_clinical_intake_schema,
)
from webapp_main import app

PROJECT_ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN_RE = re.compile(r"증소|삼계쌍망|사계삼망|증후(?!군)|증명|국의대사|國醫大師|병위증소|병성증소|부동역치")


async def _asgi_call(
    asgi_app: Any,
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

    await asgi_app(scope, receive, send)
    return status_code, b"".join(chunks)


def test_clinical_intake_schema_completeness_and_clean_terminology() -> None:
    schema = get_clinical_intake_schema()
    assert schema["total_sections"] == 16
    assert schema["total_questions"] >= 55
    assert schema["total_selectable_items"] >= 200

    sec_ids = {s["section_id"] for s in schema["sections"]}
    assert "sec01_thermal" in sec_ids
    assert "sec06_bowel" in sec_ids
    assert "sec09_sleep_caffeine" in sec_ids
    assert "sec10_psycho_temperament" in sec_ids
    assert "sec11_women_cycle" in sec_ids
    assert "sec14_joints_pain" in sec_ids

    dumped = json.dumps(schema, ensure_ascii=False)
    assert FORBIDDEN_RE.search(dumped) is None


def test_uncertain_question_mark_weighting_and_medication_alerts() -> None:
    confirmed = compile_intake_questionnaire({
        "header": {
            "current_medications": "아스피린 100mg, 졸피뎀, 씬지로이드",
            "past_history": "위축성위염 및 지방간",
        },
        "answers": {
            "Q01_cold_grade": {"value": "extreme", "uncertain": False},
            "Q10_stress_somatization": {"sigh_rib_stuffy": "yes", "throat_lump_mood": "yes"},
        },
    })
    uncertain = compile_intake_questionnaire({
        "header": {},
        "answers": {
            "Q01_cold_grade": {"value": "extreme", "uncertain": True},
            "Q10_stress_somatization": {"sigh_rib_stuffy": "uncertain", "throat_lump_mood": "uncertain"},
        },
    })

    assert len(confirmed["medication_safety_notes"]) == 3
    conf_map = {x["code"]: x["severity"] for x in confirmed["symptom_inputs"]}
    unc_map = {x["code"]: x["severity"] for x in uncertain["symptom_inputs"]}
    assert "S009" in conf_map and "S009" in unc_map
    assert 0.0 < unc_map["S009"] < conf_map["S009"]
    assert confirmed["answered_summary"]["confirmed_count"] >= 3
    assert uncertain["answered_summary"]["uncertain_count"] >= 3


def test_parenteral_animal_pharmacopuncture_catalog_and_iv_safety_gate() -> None:
    assert "H233" in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS  # 정제사독
    assert "H234" in PARENTERAL_ONLY_BIOLOGIC_HERB_IDS  # 아텔로콜라겐
    assert len(PARENTERAL_ONLY_BIOLOGIC_HERB_IDS) == 9
    assert len(PARENTERAL_BIOLOGIC_SPECS) == 10  # 9 parenteral_only + H232 dual_route TUDCA

    by_id = {r[0]: r for r in HERBS_ANIMAL_VENOM_CELL_EXTRA}
    assert "동물성정제베놈" in by_id["H233"][5]
    assert "동물성조직세포재생" in by_id["H234"][5]
    assert "intravenous" not in PARENTERAL_BIOLOGIC_SPECS["H221"]["allowed_routes"]
    assert "intravenous" not in PARENTERAL_BIOLOGIC_SPECS["H233"]["allowed_routes"]
    assert "intravenous" not in PARENTERAL_BIOLOGIC_SPECS["H234"]["allowed_routes"]


def test_webapp_intake_inference_presets_and_v53_native_rebranding() -> None:
    st_home, body_home = asyncio.run(_asgi_call(app, "GET", "/"))
    assert st_home == 200
    html = body_home.decode("utf-8")
    assert FORBIDDEN_RE.search(html) is None
    assert "clinicalIntakeSectionsBox" in html
    assert "Quad-Axis 8대 질환 전사체 역전 연결성(Q-TRS)" in html
    assert "Quad-Axis 3D 포켓" in html
    assert "비경구 전용 동물성 약침" in html
    assert "KORE-Map 8대" not in html

    st_schema, body_schema = asyncio.run(_asgi_call(app, "GET", "/api/zhengsu/schema"))
    assert st_schema == 200
    js_schema = json.loads(body_schema.decode("utf-8"))
    assert js_schema["ok"] is True
    assert FORBIDDEN_RE.search(json.dumps(js_schema, ensure_ascii=False)) is None
    assert js_schema["clinical_intake_questionnaire"]["total_sections"] == 16

    presets_by_id = {p["preset_id"]: p for p in CLINICAL_INTAKE_PRESETS}

    # 1) Soeum patient intake -> auto-infers sasang_soeum #1
    p_soeum = presets_by_id["intake_soeum_fluid_dyspepsia_vertigo"]
    st_soeum, body_soeum = asyncio.run(_asgi_call(app, "POST", "/api/zhengsu/infer", json_body={"intake": p_soeum, "constitution": "auto"}))
    assert st_soeum == 200
    js_soeum = json.loads(body_soeum.decode("utf-8"))
    assert js_soeum["ok"] is True
    assert FORBIDDEN_RE.search(json.dumps(js_soeum, ensure_ascii=False)) is None
    assert js_soeum["differentiation"]["constitutional_assessment"]["sasang_probabilities"][0]["constitution_id"] == "sasang_soeum"
    assert len(js_soeum["oral_ranked_prescriptions"]) >= 10
    assert js_soeum["oral_ranked_prescriptions"][0]["posterior_prob_pct"] > 0

    # 2) Soyang patient intake -> auto-infers sasang_soyang #1
    p_soyang = presets_by_id["intake_soyang_heat_insomnia_constipation"]
    _, body_soyang = asyncio.run(_asgi_call(app, "POST", "/api/zhengsu/infer", json_body={"intake": p_soyang, "constitution": "auto"}))
    js_soyang = json.loads(body_soyang.decode("utf-8"))
    assert js_soyang["differentiation"]["constitutional_assessment"]["sasang_probabilities"][0]["constitution_id"] == "sasang_soyang"

    # 3) Taeeum patient intake -> auto-infers sasang_taeeum #1
    p_taeeum = presets_by_id["intake_taeeum_metabolic_liver_apnea"]
    _, body_taeeum = asyncio.run(_asgi_call(app, "POST", "/api/zhengsu/infer", json_body={"intake": p_taeeum, "constitution": "auto"}))
    js_taeeum = json.loads(body_taeeum.decode("utf-8"))
    assert js_taeeum["differentiation"]["constitutional_assessment"]["sasang_probabilities"][0]["constitution_id"] == "sasang_taeeum"

    # 4) Joint/radicular pain patient intake -> Tier_A parenteral + animal biologics + IV blockade
    p_joint = presets_by_id["intake_joint_radicular_pharmacopuncture"]
    _, body_joint = asyncio.run(_asgi_call(
        app,
        "POST",
        "/api/zhengsu/infer",
        json_body={"intake": p_joint, "constitution": "auto", "parenteral_route": "acupoint_pharmacopuncture"},
    ))
    js_joint = json.loads(body_joint.decode("utf-8"))
    ph_acup = js_joint["pharmacopuncture_analysis"]
    assert ph_acup["feasibility_tier"] == "Tier_A_Recommended"
    bio_ids_acup = {b["herb_id"] for b in ph_acup["parenteral_venom_cell_biologics"]}
    assert {"H221", "H225", "H233", "H234"}.issubset(bio_ids_acup)
    oral_herb_ids = {h["herb_id"] for r in js_joint["oral_ranked_prescriptions"] for h in r["herbs"]}
    denovo_ids = {h["herb_id"] for h in js_joint["oral_de_novo_synthesis"]["herbs"]}
    assert not (oral_herb_ids & PARENTERAL_ONLY_BIOLOGIC_HERB_IDS)
    assert not (denovo_ids & PARENTERAL_ONLY_BIOLOGIC_HERB_IDS)

    # Switch route to IV -> Bee venom (H221), Snake venom (H233), Atelocollagen (H234) MUST be blocked
    _, body_joint_iv = asyncio.run(_asgi_call(
        app,
        "POST",
        "/api/zhengsu/infer",
        json_body={"intake": p_joint, "constitution": "auto", "parenteral_route": "intravenous"},
    ))
    bio_ids_iv = {b["herb_id"] for b in json.loads(body_joint_iv.decode("utf-8"))["pharmacopuncture_analysis"]["parenteral_venom_cell_biologics"]}
    assert "H221" not in bio_ids_iv
    assert "H233" not in bio_ids_iv
    assert "H234" not in bio_ids_iv


def test_china_1ji_vs_korea_1cheop_dosage_harmonization_and_4lineage_step2a_balance(tmp_path: Path) -> None:
    from np_duckdb_resolver import classify_formula_dosage_regime, resolve_prescription
    from zhengsu_quad_axis_engine import _build_or_load_mechanistic_index, run_zhengsu_quad_axis_inference

    # 1) Unit classification invariants across Korea 1-cheop, China modern 1-ji, Wenbing 1-ji, and batch bolus pills
    kr_sh = classify_formula_dosage_regime("SH001_Gyeji_Tang", "[상한금궤] 계지탕 (桂枝湯)", "상한론·태양병", [8, 6, 6, 6, 4])
    assert kr_sh["regime_id"] == "kr_1cheop_standard"
    assert kr_sh["kappa_dose"] == 1.0
    assert kr_sh["korean_1cheop_total_grams"] == 30.0

    kr_ss = classify_formula_dosage_regime("SS_TE04_Yeolda_Hanso_Tang", "[동의수세보원·태음인] 열다한소탕", "동의수세보원·태음인", [16, 8, 4, 4, 4, 4, 4])
    assert kr_ss["regime_id"] == "kr_1cheop_standard"
    assert kr_ss["kappa_dose"] == 1.0
    assert kr_ss["korean_1cheop_total_grams"] == 44.0

    cn_mod = classify_formula_dosage_regime(
        "GD01_WangQi_11_Qianlie_An",
        "[현대임상·왕기·남과학] 전렬안방 (前列安方)",
        "현대전문임상·왕기(체질의학)",
        [15, 15, 12, 10, 10, 10, 8, 5],
    )
    assert cn_mod["regime_id"] == "cn_modern_1ji_daily"
    assert cn_mod["kappa_dose"] == 0.50
    assert cn_mod["raw_total_grams"] == 85.0
    assert cn_mod["korean_1cheop_total_grams"] == 42.5

    cn_wb = classify_formula_dosage_regime(
        "WB_TB026",
        "[온병조변·상초편] 청영탕 (清營湯)",
        "온병학·온병조변·상초편",
        [15, 9, 9, 9, 6, 6, 6, 6, 4.5],
    )
    assert cn_wb["regime_id"] == "cn_wenbing_1ji_classical"
    assert cn_wb["kappa_dose"] == 0.72

    wb_bolus = classify_formula_dosage_regime(
        "WB_TB099_Huazheng_Huisheng_Dan",
        "[온병조변·중초편] 화징회생단 (化癥回生丹)",
        "온병학·온병조변·중초편",
        [6.0] * 31,
    )
    assert wb_bolus["regime_id"] == "batch_bolus_pill_or_powder"
    assert wb_bolus["is_batch_bolus"] is True
    assert wb_bolus["korean_1cheop_total_grams"] <= 32.0

    # 2) Verify resolve_prescription applies kappa_dose=0.50 to modern_clinical oral prescriptions while keeping DuckDB intact
    idx = _build_or_load_mechanistic_index(PROJECT_ROOT)
    mod_sample = next(f for f in idx["formulas"] if f["tradition"] == "modern_clinical")
    assert mod_sample["dosage_kappa"] == 0.50
    assert abs(mod_sample["korean_1cheop_total_grams"] - round(mod_sample["raw_total_grams"] * 0.50, 1)) <= 0.2

    manifest = resolve_prescription(
        PROJECT_ROOT,
        formula_slug=mod_sample["slug"],
        out_slug=f"Test_{mod_sample['slug']}_{tmp_path.name}",
    )
    try:
        assert manifest["dosage_regime"]["regime_id"] == "cn_modern_1ji_daily"
        assert manifest["dosage_regime"]["kappa_dose"] == 0.50
    finally:
        import shutil
        if manifest.get("compounds_csv"):
            shutil.rmtree(Path(manifest["compounds_csv"]).parent, ignore_errors=True)

    # 3) Verify 4-lineage Step 2A fairness & Sasang constitutional exclusivity across all 8 intake presets
    lineage_counts: Dict[str, int] = {}
    for p in CLINICAL_INTAKE_PRESETS:
        res = run_zhengsu_quad_axis_inference(
            PROJECT_ROOT,
            [],
            constitution_id="auto",
            intake_payload={"answers": p["answers"], "header": p.get("header", {})},
            top_n=15,
        )
        top15 = res["oral_ranked_prescriptions"]
        assert len(top15) == 15
        for row in top15:
            tr = row["tradition"]
            lineage_counts[tr] = lineage_counts.get(tr, 0) + 1
            assert "dosage_regime" in row and "korean_1cheop_total_grams" in row
            assert FORBIDDEN_RE.search(json.dumps(row, ensure_ascii=False)) is None

        if p["preset_id"] == "intake_soeum_fluid_dyspepsia_vertigo":
            # 100% Soeumin must never receive Taeeumin or Soyangin exclusive Sasang formulas in Top-15
            assert not any("동의수세보원·태음인" in r["category"] or "동의수세보원·소양인" in r["category"] for r in top15)
        elif p["preset_id"] == "intake_taeeum_metabolic_liver_apnea":
            # 100% Taeeumin must surface matched Taeeumin Sasang formulas and zero Soeumin/Soyangin Sasang formulas
            assert any("동의수세보원·태음인" in r["category"] for r in top15)
            assert not any("동의수세보원·소음인" in r["category"] or "동의수세보원·소양인" in r["category"] for r in top15)

    total_slots = sum(lineage_counts.values())
    assert total_slots == 120
    # Ensure modern_clinical no longer monopolizes Step 2A (<45% pooled share, vs 64.2% prior to harmonization)
    assert lineage_counts.get("modern_clinical", 0) <= 52
    assert lineage_counts.get("shanghan", 0) >= 20
    assert lineage_counts.get("wenbing", 0) >= 18
    assert lineage_counts.get("sasang", 0) >= 5
