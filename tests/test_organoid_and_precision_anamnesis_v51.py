"""
Verification Suite for v5.1:
  1. Human Patient/Donor Organoid & Mucosal Raw-Transcriptome Corpus (28+ real verified GEO/SRA/GSA studies,
     including GSE311189 Cinnamon Essential Oil HPV+ cervical selectivity, GSE300090 Qingdai PDOs,
     GSE312490 Urolithin A human enterocolitis organoids, GSE223822 Butyrate enteroids, GSE189228 human liver organoids,
     GSE289594 paired patient gastric mucosa biopsies, etc.), directional HOTCS matching, and routine harvester API.
  2. Expanded 136-feature Multi-Lineage Precision Questionnaire (`S001..S136`) spanning Sasang KS-15/QSCC `소증`,
     Shanghan-Jingui *Fukushin* abdominal palpation, Wenbing mucosal diagnostics, and Modern 9-Type CCMQ / 10-Specialty
     clinical scales, plus anthropometric/CPV-driven `constitution="auto"` estimation and FastAPI integration.
"""

from __future__ import annotations

import asyncio
import json
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from human_organoid_transcriptome_registry import (
    ACCESSION_RE,
    load_organoid_transcriptome_corpus,
    match_organoid_transcriptome_evidence,
)
import webapp_main
from zhengsu_quad_axis_engine import (
    CLINICAL_PRESET_CASES,
    CLINICAL_SYMPTOM_SCALE,
    QUESTIONNAIRE_TEMPLATES_CATALOG,
    get_zhengsu_studio_schema,
    run_zhengsu_quad_axis_inference,
)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN_RE = re.compile(r"증소|삼계쌍망|사계삼망|증후(?!군)|증명|국의대사|國醫大師|병위증소|병성증소|부동역치")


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


def test_human_organoid_raw_transcriptome_corpus_integrity_and_matching() -> None:
    corpus = load_organoid_transcriptome_corpus(PROJECT_ROOT)
    assert corpus["curated_core_count"] >= 28
    assert corpus["total_studies"] >= 28
    assert not FORBIDDEN_RE.search(json.dumps(corpus, ensure_ascii=False))

    primary_accs = {s["primary_accession"] for s in corpus["studies"]}
    for must_acc in ("GSE300090", "GSE312490", "GSE223822", "GSE189228", "GSE311189", "GSE289594", "GSE280050"):
        assert must_acc in primary_accs, f"Missing expected raw transcriptome accession {must_acc}"

    for st in corpus["studies"]:
        assert ACCESSION_RE.match(st["primary_accession"]), st["primary_accession"]
        assert st["raw_data_url"].startswith("https://")
        assert st["model_tier"] in (
            "human_3d_organoid",
            "human_patient_mucosal_biopsy",
            "human_mucosal_epithelial_model",
        )

    # Matching Gegen Qinlian / Scutellaria-Coptis herbs should surface human organoid mucosal evidence
    hits_gi = match_organoid_transcriptome_evidence(
        PROJECT_ROOT,
        herb_names_ko=["황련", "황금", "갈근"],
        compound_names=["Berberine", "Baicalin", "Baicalein", "Puerarin"],
        active_lpf_ids=["ZS10", "ZS07", "ZS24", "ZS28"],
        drug_gene_vector={"TNF": -0.8, "IL6": -0.7, "TJP1": 0.65, "MUC2": 0.72, "RELA": -0.6},
        top_k=5,
    )
    assert len(hits_gi) >= 3
    assert hits_gi[0]["hotcs_direction_concordance"] >= 0.75


def test_expanded_136_cpv_templates_auto_constitution_and_organoid_grounding() -> None:
    assert len(CLINICAL_SYMPTOM_SCALE) == 136
    assert len(QUESTIONNAIRE_TEMPLATES_CATALOG) == 6
    assert len(CLINICAL_PRESET_CASES) >= 8

    schema = get_zhengsu_studio_schema(PROJECT_ROOT)
    assert schema["total_symptoms_scale"] == 136
    assert schema["organoid_corpus_summary"]["total_studies"] >= 28
    assert not FORBIDDEN_RE.search(json.dumps(schema, ensure_ascii=False))

    # Case 7: Sasang Soeum + Shanghan Fukushin water-regurgitation with constitution="auto" & low BMI
    res_auto = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=[
            {"code": "S082", "severity": 1.0},
            {"code": "S085", "severity": 1.5},
            {"code": "S087", "severity": 1.5},
            {"code": "S071", "severity": 1.5},
            {"code": "S096", "severity": 1.5},
            {"code": "S102", "severity": 1.0},
        ],
        constitution_id="auto",
        anthropometrics={"bmi": 18.4, "body_frame": "slender_lower"},
    )
    assert not FORBIDDEN_RE.search(json.dumps(res_auto, ensure_ascii=False))
    diff_auto = res_auto["differentiation"]
    assess = diff_auto["constitutional_assessment"]
    assert assess["sasang_probabilities"][0]["constitution_id"] == "sasang_soeum"
    assert diff_auto["constitution"]["id"] in ("sasang_soeum", "wangqi_yangxu", "wangqi_qixu")

    # Case 8: Cervical mucosal HPV / reproductive cycle stasis -> must surface GSE311189 Cinnamon Essential Oil or related evidence
    preset_cerv = next(p for p in CLINICAL_PRESET_CASES if p["preset_id"] == "case_cervical_mucosal_reproductive_cycle")
    res_cerv = run_zhengsu_quad_axis_inference(
        PROJECT_ROOT,
        symptom_inputs=preset_cerv["symptoms"],
        constitution_id=preset_cerv["constitution"],
        free_text=preset_cerv["free_text"],
    )
    org_ev = res_cerv["human_organoid_evidence"]
    assert len(org_ev) >= 2
    assert any(ev["primary_accession"] == "GSE311189" for ev in org_ev)


def test_webapp_organoid_and_v51_zhengsu_endpoints() -> None:
    st1, body1 = asyncio.run(
        _asgi_call(webapp_main.app, "GET", "/api/organoid-transcriptomes", query_string="q=GSE311189")
    )
    assert st1 == 200
    js1 = json.loads(body1.decode("utf-8"))
    assert js1["ok"] is True
    assert js1["count"] == 1
    assert js1["studies"][0]["primary_accession"] == "GSE311189"

    st2, body2 = asyncio.run(
        _asgi_call(
            webapp_main.app,
            "POST",
            "/api/zhengsu/infer",
            json_body={
                "symptoms": [{"code": "S118", "severity": 1.5}, {"code": "S079", "severity": 1.5}, {"code": "S067", "severity": 1.0}],
                "constitution": "auto",
                "anthropometrics": {"bmi": 26.8, "body_frame": "abdominal_robust"},
                "top_n": 8,
            },
        )
    )
    assert st2 == 200
    js2 = json.loads(body2.decode("utf-8"))
    assert js2["ok"] is True
    assert js2["catalog_scope"]["total_cpv_features"] == 136
    assert len(js2["human_organoid_evidence"]) >= 2
