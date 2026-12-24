"""
NP Quad-Axis Systems Pharmacology Workstation v3.1 (`webapp_main.py`).
Editorial Scientific Design System built with:
  - Google Antigravity Tailwind Engine (`gstatic.com/antigravity/web/dev/tailwindcss.min.js`)
  - Google Fonts Scientific Typography (`Plus Jakarta Sans`, `Inter`, `Noto Sans KR`, `JetBrains Mono` tabular numerals)
  - Google Material Symbols Outlined vector iconography
  - Modern Web Guidance Standards: native `color-scheme` + `light-dark()` adaptive tokens with FOUC prevention,
    View Transitions API (`document.startViewTransition`) with programmatic accessibility focus routing,
    container-queried accessible sticky data tables (`role="region"`, `tabindex="0"`, `@container`),
    and light-dismiss `<dialog closedby="any">` modals with Safari backdrop fallback.
  - Full 4-Axis / 10-Stage Integration + 9-Database Live Federation + MD/KMD/Biology Masterclass Tutorial.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import uuid
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd
import uvicorn
from fastapi import Body, FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse

from cytoscape_desktop_bridge import get_cytoscape_status, push_report_to_cytoscape_desktop
from bionemo_structural_engine import (
    GUT_ENZYME_CATALOG,
    HUMAN_HUB_TARGET_CATALOG,
    get_bionemo_runtime_status,
    predict_target_ligand_3d_complex,
    run_stage3_gut_enzyme_check,
    set_session_bionemo_key,
)
from stage11_bionemo_derivative_studio import run_stage11_derivative_optimization
from kmd_custom_presets import (
    delete_personal_preset,
    ensure_preset_storage,
    import_personal_presets_bundle,
    list_personal_presets,
    save_personal_preset,
)
from external_db_federation import (
    DB_REGISTRY_SPEC,
    ingest_external_dropin_tables,
    query_knapsack_live,
    query_lotus_taxon_or_compound,
)
from formula_lineage_atlas import build_formula_atlas_graph, compare_formula_pair
from np_duckdb_resolver import init_and_seed_duckdb, list_catalog
from np_knowledgebase_catalog import lookup_compound_live
from parenteral_extraction_engine import (
    EXTRACTION_METHODS_CATALOG,
    INJECTION_VEHICLES_CATALOG,
    PARENTERAL_ROUTES_CATALOG,
    _solvent_hsp_for_config,
    compute_compound_extraction_profile,
    evaluate_parenteral_compound_safety,
    normalize_parenteral_config,
)
from nature_radar_2026_engine import (
    get_hardware_tier_roadmap_spec,
    parse_monthly_nature_radar_pdfs,
    run_nature_radar_2026_audit,
)
from shanghan_jingui_yakjing_catalog import YAKJING_NAME_ALIASES, YAKJING_SUMMARY_DB, get_book_formula_metadata_map
from zhengsu_quad_axis_engine import get_zhengsu_studio_schema, run_zhengsu_quad_axis_inference
from human_organoid_transcriptome_registry import (
    load_organoid_transcriptome_corpus,
    match_organoid_transcriptome_evidence,
    refresh_human_organoid_transcriptome_registry,
)
from animal_venom_cell_db import (
    ANIMAL_VENOM_CELL_DB_REGISTRY,
    DUAL_ROUTE_ANIMAL_HERB_IDS,
    ORAL_ONLY_ANIMAL_HERB_IDS,
    PARENTERAL_BIOLOGIC_SPECS,
    PARENTERAL_ONLY_BIOLOGIC_HERB_IDS,
    query_uniprot_toxprot_live,
)

PROJECT_ROOT = Path(__file__).resolve().parent
DB_PATH = init_and_seed_duckdb(PROJECT_ROOT)

app = FastAPI(
    title="NP Quad-Axis Systems Pharmacology Workstation v5.3",
    version="5.3.0",
    description="4-Axis 10-Stage Translational Natural Product & Traditional Medicine Systems Pharmacology Platform",
)


def _list_completed_reports() -> List[Dict[str, Any]]:
    rep_root = PROJECT_ROOT / "reports"
    if not rep_root.is_dir():
        return []
    items: List[Dict[str, Any]] = []
    for sub in sorted(rep_root.iterdir()):
        mfile = sub / "synergy_comparison_metrics.json"
        if sub.is_dir() and mfile.is_file():
            try:
                data = json.loads(mfile.read_text(encoding="utf-8"))
                mf = data.get("manifest", {})
                std = data.get("standard", {})
                raw_title = str(mf.get("title_ko", sub.name)).replace("국의대사", "현대임상").replace("國醫大師", "現代臨床")
                raw_ind = str(mf.get("indication", "")).replace("국의대사", "현대임상").replace("國醫大師", "現代臨床")
                items.append({
                    "slug": sub.name,
                    "title_ko": raw_title,
                    "indication": raw_ind,
                    "administration_route": mf.get("administration_route", "oral"),
                    "has_manuscript": (sub / "manuscript_draft.md").is_file(),
                    "has_pub_figs": (sub / "cytoscape_web_studio.html").is_file(),
                    "has_svg": (sub / "kegg_enrichment_publication.svg").is_file(),
                    "has_tutorial": (sub / "academic_tutorial_report.html").is_file(),
                    "has_dual_tutorials": (sub / "tutorial_kmd_traditional.html").is_file(),
                    "has_stage89": "stage8_pk_admet" in std,
                })
            except Exception:
                continue
    priority = {
        "SH068_Oryeong_San_SH": 0,
        "Oryeong_San": 1,
        "Scutellaria_Coptis_Colitis": 2,
        "Banha_Sasim_Tang": 3,
        "SS_TE04_Yeolda_Hanso_Tang": 4,
        "SS_SY04_Hyeongbang_Jihwang_Tang": 5,
        "Theobroma_Astragalus_PolyphenolGut": 6,
    }
    items.sort(key=lambda x: (priority.get(x["slug"], 9), x["slug"]))
    return items


@app.get("/api/catalog")
def api_catalog() -> JSONResponse:
    cat = list_catalog(DB_PATH)
    cat["completed_reports"] = _list_completed_reports()
    cat["cytoscape_desktop"] = get_cytoscape_status()
    cat["external_db_registry"] = DB_REGISTRY_SPEC
    cat["dropin_ingested"] = ingest_external_dropin_tables(PROJECT_ROOT)
    cat["yakjing_summary"] = YAKJING_SUMMARY_DB
    cat["yakjing_aliases"] = YAKJING_NAME_ALIASES
    cat["parenteral_extraction_methods"] = list(EXTRACTION_METHODS_CATALOG.values())
    cat["parenteral_routes"] = list(PARENTERAL_ROUTES_CATALOG.values())
    cat["injection_vehicles"] = list(INJECTION_VEHICLES_CATALOG.values())
    cat["animal_venom_cell_db_registry"] = ANIMAL_VENOM_CELL_DB_REGISTRY
    cat["route_governance"] = {
        "parenteral_only_herb_ids": sorted(PARENTERAL_ONLY_BIOLOGIC_HERB_IDS),
        "oral_only_herb_ids": sorted(ORAL_ONLY_ANIMAL_HERB_IDS),
        "dual_route_herb_ids": sorted(DUAL_ROUTE_ANIMAL_HERB_IDS),
    }
    book_map = get_book_formula_metadata_map()
    cat["book_dosages"] = {
        k: {"book_dosage_raw": v["book_dosage_raw"], "family_group": v["family_group"], "hanja_name": v["hanja_name"]}
        for k, v in book_map.items()
        if k == v["slug"]
    }
    return JSONResponse(cat)


@app.get("/api/formulas/atlas")
def api_formulas_atlas(tradition: str = Query("shanghan")) -> JSONResponse:
    t_low = tradition.strip().lower()
    trad = t_low if t_low in ("shanghan", "sasang", "wenbing", "modern_clinical", "guoyi") else "shanghan"
    done_slugs = {r["slug"] for r in _list_completed_reports()}
    graph = build_formula_atlas_graph(DB_PATH, tradition=trad, completed_slugs=done_slugs)
    return JSONResponse({"ok": True, **graph})


@app.get("/api/zhengsu/schema")
def api_zhengsu_schema() -> JSONResponse:
    try:
        data = get_zhengsu_studio_schema(PROJECT_ROOT)
        return JSONResponse({"ok": True, **data})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.post("/api/zhengsu/infer")
def api_zhengsu_infer(payload: Dict[str, Any] = Body(...)) -> JSONResponse:
    try:
        symptoms = payload.get("symptoms") or []
        intake_payload = payload.get("intake") or payload.get("intake_payload")
        if not isinstance(intake_payload, dict):
            intake_payload = None
        default_const = "auto" if intake_payload else "neutral"
        constitution = str(payload.get("constitution") or default_const)
        free_text = str(payload.get("free_text") or "")
        tradition_filter = str(payload.get("tradition_filter") or "all")
        parenteral_route = str(payload.get("parenteral_route") or "auto")
        anthropometrics = payload.get("anthropometrics") if isinstance(payload.get("anthropometrics"), dict) else None
        top_n = int(payload.get("top_n") or 12)
        res = run_zhengsu_quad_axis_inference(
            PROJECT_ROOT,
            symptom_inputs=symptoms,
            constitution_id=constitution,
            free_text=free_text,
            tradition_filter=tradition_filter,
            parenteral_route=parenteral_route,
            top_n=max(3, min(30, top_n)),
            anthropometrics=anthropometrics,
            intake_payload=intake_payload,
        )
        return JSONResponse({"ok": True, **res})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/organoid-transcriptomes")
def api_organoid_transcriptomes(
    q: str = Query(""),
    tier: str = Query("ALL"),
    organ: str = Query("ALL"),
) -> JSONResponse:
    corpus = load_organoid_transcriptome_corpus(PROJECT_ROOT)
    ql = q.strip().lower()
    filtered: List[Dict[str, Any]] = []
    for st in corpus["studies"]:
        if tier != "ALL" and st.get("model_tier") != tier:
            continue
        if organ != "ALL" and organ not in str(st.get("stage8_organ", "")):
            continue
        if ql:
            hay = " ".join([
                str(st.get("title", "")),
                str(st.get("primary_accession", "")),
                " ".join(st.get("raw_accessions", [])),
                str(st.get("formula_or_agent_ko", "")),
                " ".join(st.get("matched_herbs_ko", [])),
                " ".join(st.get("matched_compounds", [])),
                str(st.get("organ_system_ko", "")),
                str(st.get("key_finding_ko", "")),
            ]).lower()
            if ql not in hay:
                continue
        filtered.append(st)
    return JSONResponse({
        "ok": True,
        "total_corpus_studies": corpus["total_studies"],
        "curated_core_count": corpus["curated_core_count"],
        "live_discovered_count": corpus["live_discovered_count"],
        "last_routine_sync_utc": corpus["last_routine_sync_utc"],
        "tier_counts": corpus["tier_counts"],
        "count": len(filtered),
        "studies": filtered,
    })


@app.post("/api/organoid-transcriptomes/refresh")
def api_organoid_transcriptomes_refresh() -> JSONResponse:
    try:
        res = refresh_human_organoid_transcriptome_registry(PROJECT_ROOT)
        return JSONResponse(res)
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=500)


@app.get("/api/formulas/compare")
def api_formulas_compare(
    base: str = Query(..., min_length=2),
    target: str = Query(..., min_length=2),
) -> JSONResponse:
    try:
        res = compare_formula_pair(DB_PATH, base.strip(), target.strip())
        return JSONResponse({"ok": True, **res})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/search/compound")
def api_search_compound(q: str = Query(..., min_length=2)) -> JSONResponse:
    try:
        res = lookup_compound_live(q, cache_dir=PROJECT_ROOT / "data/cache/pubchem_cache")
        return JSONResponse({"ok": True, "compound": res})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/federation/lotus")
def api_federation_lotus(q: str = Query(..., min_length=3), limit: int = Query(15, ge=3, le=35)) -> JSONResponse:
    try:
        lotus_res = query_lotus_taxon_or_compound(q, max_compounds=limit, cache_dir=PROJECT_ROOT / "data/cache/lotus_cache")
        knap_res = query_knapsack_live(q, max_items=8)
        lotus_res["knapsack_xrefs"] = knap_res
        return JSONResponse({"ok": True, **lotus_res})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/federation/toxprot")
def api_federation_toxprot(q: str = Query("Apis mellifera", min_length=2), limit: int = Query(10, ge=1, le=25)) -> JSONResponse:
    try:
        res = query_uniprot_toxprot_live(q, max_items=limit, cache_dir=PROJECT_ROOT / "data/cache/toxprot_cache")
        return JSONResponse({"ok": True, **res})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/cytoscape/status")
def api_cytoscape_status() -> JSONResponse:
    return JSONResponse(get_cytoscape_status())


@app.get("/api/nature-radar/overview")
def api_nature_radar_overview() -> JSONResponse:
    corpus = parse_monthly_nature_radar_pdfs(PROJECT_ROOT)
    roadmap = get_hardware_tier_roadmap_spec(PROJECT_ROOT)
    return JSONResponse({
        "ok": True,
        "source_mode": corpus["source_mode"],
        "total_screened_2026": corpus["total_screened_2026"],
        "total_studies": corpus["total_studies"],
        "core_studies": corpus["core_studies"],
        "extended_index_studies": corpus["extended_index_studies"],
        "tier_counts": corpus["tier_counts"],
        "top_journals": corpus["top_journals"],
        "months_summary": corpus["months_summary"],
        "hardware_roadmap": roadmap["tiers"],
    })


@app.get("/api/nature-radar/search")
def api_nature_radar_search(
    q: str = Query(""),
    month: str = Query("ALL"),
    tier: str = Query("ALL"),
    section: str = Query("ALL"),
    limit: int = Query(60, ge=5, le=520),
) -> JSONResponse:
    corpus = parse_monthly_nature_radar_pdfs(PROJECT_ROOT)
    ql = q.strip().lower()
    items = []
    for e in corpus["entries"]:
        if month != "ALL" and e["month"] != month:
            continue
        if tier != "ALL" and e["compute_tier"] != tier:
            continue
        if section != "ALL" and e["section"] != section:
            continue
        if ql:
            hay = f"{e['title_ko']} {e['title_en']} {e['journal']} {e['doi']} {e['summary_ko']} {e['drugtarget_note_ko']}".lower()
            if ql not in hay:
                continue
        items.append(e)
        if len(items) >= limit:
            break
    return JSONResponse({"ok": True, "count": len(items), "items": items})


@app.get("/api/nature-radar/audit/{slug}")
def api_nature_radar_audit(slug: str) -> JSONResponse:
    try:
        res = run_nature_radar_2026_audit(PROJECT_ROOT, slug=slug)
        return JSONResponse(res)
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/bionemo/status")
def api_bionemo_status() -> JSONResponse:
    st = get_bionemo_runtime_status()
    st["hub_targets"] = [
        {
            "symbol": k,
            "protein_name": v["protein_name"],
            "pocket_name": v["pocket_name"],
            "pdb_ref": v["pdb_ref"],
        }
        for k, v in HUMAN_HUB_TARGET_CATALOG.items()
    ]
    st["gut_enzymes"] = [
        {
            "symbol": k,
            "protein_name": v["protein_name"],
            "substrate_examples": v["substrate_examples"],
        }
        for k, v in GUT_ENZYME_CATALOG.items()
    ]
    return JSONResponse({"ok": True, **st})


@app.post("/api/bionemo/config")
async def api_bionemo_config(
    api_key: str = Form(""),
    nim_mode: str = Form("hosted"),
) -> JSONResponse:
    st = set_session_bionemo_key(api_key=api_key, mode=nim_mode.strip().lower())
    return JSONResponse({"ok": True, **st})


@app.post("/api/bionemo/predict-3d")
async def api_bionemo_predict_3d(
    stage_context: str = Form("stage2_systemic"),
    target_symbol: str = Form("NR1H4"),
    ligand_smiles: str = Form(...),
    compound_name: str = Form(""),
) -> JSONResponse:
    try:
        if stage_context == "stage3_gut_enzyme":
            res = run_stage3_gut_enzyme_check(
                enzyme_id=target_symbol,
                glycoside_smiles=ligand_smiles.strip(),
                glycoside_name=compound_name.strip(),
            )
        else:
            res = predict_target_ligand_3d_complex(
                target_symbol=target_symbol,
                ligand_smiles=ligand_smiles.strip(),
                compound_name=compound_name.strip(),
                stage_context="stage2_systemic",
            )
        return JSONResponse(res)
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.post("/api/bionemo/stage11-optimize")
async def api_bionemo_stage11_optimize(
    seed_smiles: str = Form(...),
    seed_name: str = Form("Herbal_Lead"),
    objective: str = Form("oral_bioavailability_qed"),
    target_symbol: str = Form("RELA"),
    num_candidates: int = Form(6),
) -> JSONResponse:
    try:
        res = run_stage11_derivative_optimization(
            seed_smiles=seed_smiles.strip(),
            seed_name=seed_name.strip(),
            objective=objective.strip(),
            target_symbol=target_symbol.strip() or None,
            num_candidates=max(2, min(12, int(num_candidates))),
        )
        return JSONResponse(res)
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.get("/api/download/macos_bundle")
def api_download_macos_bundle() -> FileResponse:
    zp = PROJECT_ROOT / "dist_macos/np_dual_axis_synergy_mac_complete.zip"
    if not zp.is_file():
        raise HTTPException(status_code=404, detail="macOS bundle zip not found")
    return FileResponse(str(zp), filename="np_quad_axis_synergy_mac_v4_6_complete.zip")


@app.get("/api/kmd-presets")
def api_list_kmd_presets() -> JSONResponse:
    return JSONResponse({"ok": True, "presets": list_personal_presets(PROJECT_ROOT)})


@app.post("/api/kmd-presets/save")
async def api_save_kmd_preset(
    title_ko: str = Form(...),
    indication: str = Form(""),
    author: str = Form("개인 맞춤 설계"),
    herbs_json: str = Form(...),
) -> JSONResponse:
    try:
        herbs = json.loads(herbs_json)
        entry = save_personal_preset(
            title_ko=title_ko,
            herbs=herbs,
            indication=indication,
            author=author,
            root=PROJECT_ROOT,
        )
        return JSONResponse({"ok": True, "saved": entry, "presets": list_personal_presets(PROJECT_ROOT)})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.delete("/api/kmd-presets/{preset_id}")
def api_delete_kmd_preset(preset_id: str) -> JSONResponse:
    removed = delete_personal_preset(preset_id, root=PROJECT_ROOT)
    return JSONResponse({"ok": removed, "presets": list_personal_presets(PROJECT_ROOT)})


@app.get("/api/kmd-presets/export")
def api_export_kmd_presets() -> FileResponse:
    pjson = ensure_preset_storage(PROJECT_ROOT)
    return FileResponse(
        str(pjson),
        media_type="application/json; charset=utf-8",
        filename="kmd_personal_formulas_backup.json",
    )


@app.post("/api/kmd-presets/import")
async def api_import_kmd_presets(preset_file: UploadFile = File(...)) -> JSONResponse:
    try:
        raw = (await preset_file.read()).decode("utf-8")
        cnt = import_personal_presets_bundle(raw, root=PROJECT_ROOT)
        return JSONResponse({"ok": True, "imported_count": cnt, "presets": list_personal_presets(PROJECT_ROOT)})
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.post("/api/cytoscape/push/{slug}")
def api_cytoscape_push(slug: str) -> JSONResponse:
    try:
        res = push_report_to_cytoscape_desktop(PROJECT_ROOT, slug, auto_launch=True)
        return JSONResponse(res)
    except Exception as exc:
        return JSONResponse({"ok": False, "message": f"Cytoscape 전송 오류: {exc}"}, status_code=500)


@app.get("/api/reports/{slug}/summary")
def api_report_summary(slug: str) -> JSONResponse:
    rep_dir = PROJECT_ROOT / "reports" / slug
    mfile = rep_dir / "synergy_comparison_metrics.json"
    if not mfile.is_file():
        raise HTTPException(status_code=404, detail=f"Report not found for {slug}")

    bundle = json.loads(mfile.read_text(encoding="utf-8"))
    std_run = Path(bundle["standard"]["run_dir"])

    def _top_records(csv_p: Path, n: int = 45) -> List[Dict[str, Any]]:
        if not csv_p.is_file():
            return []
        return pd.read_csv(csv_p).fillna("").head(n).to_dict(orient="records")

    bundle["tables"] = {
        "stage1_compounds": _top_records(std_run / "stage1_metabolism/herbal_candidates_tiered.csv", 50),
        "stage3_gut_genes": _top_records(std_run / "stage3_gut_axis/gut_gene_scores.csv", 40),
        "stage4_l4_genes": _top_records(std_run / "stage4_synergy/l4_gene_synergy_table.csv", 40),
        "stage4_l5_kegg": _top_records(std_run / "stage4_synergy/l5_kegg_pathway_synergy.csv", 25),
        "stage8_admet": _top_records(std_run / "stage8_pk_admet_organ/stage8_admet_safety_table.csv", 40),
        "stage9_koremap": _top_records(std_run / "stage9_koremap_reversal/stage9_koremap_disease_reversal.csv", 12),
    }

    ms_md = rep_dir / "manuscript_draft.md"
    audit_js = rep_dir / "pmid_integrity_audit.json"
    bundle["manuscript_md_text"] = ms_md.read_text(encoding="utf-8") if ms_md.is_file() else ""
    bundle["pmid_audit"] = json.loads(audit_js.read_text(encoding="utf-8")) if audit_js.is_file() else {}

    # Match active cohort against Human Organoid & Mucosal Raw-Transcriptome Reference Corpus
    s1_rows = bundle["tables"]["stage1_compounds"]
    l4_rows = bundle["tables"]["stage4_l4_genes"]
    herb_sources = [str(r.get("herb_source", "")).split("(")[0].strip() for r in s1_rows if r.get("herb_source")]
    comp_names = [str(r.get("compound_name", "")).strip() for r in s1_rows if r.get("compound_name")]
    drug_gene_vec = {}
    for r in l4_rows:
        gs = str(r.get("gene_symbol", "")).strip().upper()
        if gs:
            val = float(r.get("s_sys", 0.0) or 0.0) + float(r.get("s_gut", 0.0) or 0.0)
            drug_gene_vec[gs] = val
    s8_org = (bundle.get("standard", {}).get("stage8_pk_admet") or {}).get("organ_scores", {})
    bundle["human_organoid_evidence"] = match_organoid_transcriptome_evidence(
        project_root=PROJECT_ROOT,
        herb_names_ko=herb_sources,
        compound_names=comp_names,
        organ_demand=s8_org if isinstance(s8_org, dict) else {},
        drug_gene_vector=drug_gene_vec,
        top_k=6,
    )
    return JSONResponse(bundle)


@app.get("/reports/{slug}/file/{filename}")
def serve_report_file(slug: str, filename: str) -> FileResponse:
    safe_name = Path(filename).name
    rep_file = PROJECT_ROOT / "reports" / slug / safe_name
    if rep_file.is_file():
        return FileResponse(str(rep_file))
    for sub in (
        "stage4_synergy", "stage5_ppi", "stage6_transcriptomics",
        "stage7_spatial", "stage8_pk_admet_organ", "stage9_koremap_reversal",
    ):
        cand = PROJECT_ROOT / "runs" / slug / "standard" / sub / safe_name
        if cand.is_file():
            return FileResponse(str(cand))
    raise HTTPException(status_code=404, detail=f"File {safe_name} not found for {slug}")


@app.post("/api/parenteral/preview")
async def api_parenteral_preview(
    cart_json: str = Form("[]"),
    custom_compounds_json: str = Form("[]"),
    extraction_method: str = Form("water_alcohol_precip"),
    ethanol_pct: float = Form(70.0),
    parenteral_subtype: str = Form("acupoint_pharmacopuncture"),
    vehicle: str = Form("saline_wfi"),
    injection_volume_ml: float = Form(1.0),
) -> JSONResponse:
    """Computes real-time FastSolv/3D-Hansen multi-solvent extraction yield & parenteral safety preview."""
    import duckdb

    try:
        pcfg = normalize_parenteral_config({
            "extraction_method": extraction_method,
            "ethanol_pct": ethanol_pct,
            "parenteral_subtype": parenteral_subtype,
            "vehicle": vehicle,
            "injection_volume_ml": injection_volume_ml,
        })
        cart_items = json.loads(cart_json) if cart_json.strip() else []
        custom_comps = json.loads(custom_compounds_json) if custom_compounds_json.strip() else []

        records: List[Dict[str, Any]] = []
        con = duckdb.connect(str(DB_PATH), read_only=True)
        try:
            for item in cart_items:
                hs = str(item.get("herb_slug", "")).strip()
                grams = max(0.5, float(item.get("grams", 6.0)))
                g_fac = grams / 6.0
                if not hs:
                    continue
                df = con.execute(
                    """
                    SELECT h.korean_name, c.compound_name, c.smiles, c.compound_class,
                           hc.base_content_mg_g * hc.raw_multiplier * ? AS raw_mg
                    FROM herbs h
                    JOIN herb_compounds hc ON h.herb_id = hc.herb_id
                    JOIN compounds c ON hc.compound_id = c.compound_id
                    WHERE h.herb_slug = ? OR h.korean_name = ?
                    """,
                    [g_fac, hs, hs],
                ).df()
                for _, r in df.iterrows():
                    records.append({
                        "herb_ko": f"{r['korean_name']}({grams:.0f}g)",
                        "compound_name": str(r["compound_name"]),
                        "smiles": str(r["smiles"]),
                        "compound_class": str(r["compound_class"]),
                        "raw_mg": float(r["raw_mg"]),
                    })
        finally:
            con.close()

        for cc in custom_comps:
            if str(cc.get("smiles", "")).strip():
                records.append({
                    "herb_ko": str(cc.get("herb_source") or "Custom/LOTUS"),
                    "compound_name": str(cc.get("compound_name") or "Custom_NP"),
                    "smiles": str(cc["smiles"]).strip(),
                    "compound_class": "Custom_or_PubChem_Compound",
                    "raw_mg": float(cc.get("effective_mg_g", 12.0)),
                })

        preview_rows: List[Dict[str, Any]] = []
        n_retained = 0
        max_mrg = 0.0
        max_mrg_c = "-"
        max_hem = 0.0
        max_hem_c = "-"
        raw_sum = 0.0
        ext_sum = 0.0
        for rec in records:
            prof = compute_compound_extraction_profile(
                smiles=rec["smiles"],
                compound_name=rec["compound_name"],
                compound_class=rec["compound_class"],
                raw_mg_in_herb=rec["raw_mg"],
                pcfg=pcfg,
            )
            retained = prof["filter_status"] == "Retained_Sterile_Injectable" and not prof["is_glycan"]
            eff_mg = float(prof["extracted_mg"]) * float(pcfg["f_sys"])
            psafe = evaluate_parenteral_compound_safety(
                smiles=rec["smiles"],
                compound_name=rec["compound_name"],
                compound_class=rec["compound_class"],
                effective_mg=eff_mg if retained else 0.0,
                pcfg=pcfg,
            )
            raw_sum += rec["raw_mg"]
            ext_sum += float(prof["extracted_mg"])
            if retained:
                n_retained += 1
                if psafe["mrgprx2_anaphylactoid_risk"] > max_mrg:
                    max_mrg = psafe["mrgprx2_anaphylactoid_risk"]
                    max_mrg_c = rec["compound_name"]
                if psafe["saponin_hemolysis_risk"] > max_hem:
                    max_hem = psafe["saponin_hemolysis_risk"]
                    max_hem_c = rec["compound_name"]
            preview_rows.append({
                "herb_ko": rec["herb_ko"],
                "compound_name": rec["compound_name"],
                "compound_class": rec["compound_class"],
                "extract_pct": round(float(prof["eta_extract"]) * 100.0, 1),
                "vehicle_pct": round(float(prof["eta_vehicle"]) * 100.0, 1),
                "total_pct": round(float(prof["eta_total"]) * 100.0, 1),
                "hsp_ra": prof["hsp_ra_distance"],
                "retained": retained,
                "filter_status": prof["filter_status"],
                "mrgprx2_risk": psafe["mrgprx2_anaphylactoid_risk"] if retained else 0.0,
                "hemolysis_risk": psafe["saponin_hemolysis_risk"] if retained else 0.0,
                "safety_class": psafe["parenteral_safety_class"] if retained else "추출·여과 배제",
            })

        preview_rows.sort(key=lambda x: (not x["retained"], -x["total_pct"]))
        return JSONResponse({
            "ok": True,
            "parenteral_config": pcfg,
            "hsp_solvent": list(_solvent_hsp_for_config(pcfg)),
            "n_total_records": len(preview_rows),
            "n_retained": n_retained,
            "n_excluded": len(preview_rows) - n_retained,
            "mass_recovery_pct": round((ext_sum / max(raw_sum, 1e-6)) * 100.0, 1) if raw_sum > 0 else 0.0,
            "max_mrgprx2_risk": round(max_mrg, 3),
            "max_mrgprx2_compound": max_mrg_c,
            "max_hemolysis_risk": round(max_hem, 3),
            "max_hemolysis_compound": max_hem_c,
            "rows": preview_rows[:24],
        })
    except Exception as exc:
        return JSONResponse({"ok": False, "error": str(exc)}, status_code=400)


@app.post("/api/jobs/submit")
async def api_submit_job(
    mode: str = Form("formula"),
    formula_slug: str = Form("Scutellaria_Coptis_Colitis"),
    single_herb_slug: str = Form("bupleuri_radix"),
    single_herb_grams: float = Form(12.0),
    single_herb_proc: str = Form("raw"),
    cart_json: str = Form("[]"),
    custom_compounds_json: str = Form("[]"),
    processing: str = Form("default"),
    custom_slug: str = Form(""),
    n_ppi_perms: int = Form(800),
    extraction_method: str = Form("water_alcohol_precip"),
    ethanol_pct: float = Form(70.0),
    parenteral_subtype: str = Form("acupoint_pharmacopuncture"),
    vehicle: str = Form("saline_wfi"),
    injection_volume_ml: float = Form(1.0),
    scrna_file: Optional[UploadFile] = File(None),
    visium_file: Optional[UploadFile] = File(None),
) -> JSONResponse:
    job_id = "job_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6]
    job_dir = PROJECT_ROOT / "jobs" / job_id
    job_dir.mkdir(parents=True, exist_ok=True)

    uploads: Dict[str, str] = {}
    up_dir = PROJECT_ROOT / "data/uploads" / job_id
    if scrna_file and scrna_file.filename:
        up_dir.mkdir(parents=True, exist_ok=True)
        dest = up_dir / Path(scrna_file.filename).name
        dest.write_bytes(await scrna_file.read())
        uploads["scrna_csv"] = str(dest.resolve())
    if visium_file and visium_file.filename:
        up_dir.mkdir(parents=True, exist_ok=True)
        dest = up_dir / Path(visium_file.filename).name
        dest.write_bytes(await visium_file.read())
        uploads["visium_csv"] = str(dest.resolve())

    herb_queries: List[str] = []
    herb_weights: Dict[str, float] = {}
    herb_processings: Dict[str, str] = {}
    custom_compounds = json.loads(custom_compounds_json) if custom_compounds_json.strip() else []

    resolved_formula: Optional[str] = None
    proc_override: Optional[str] = processing if processing != "default" else None
    administration_route = "oral"
    parenteral_config: Optional[Dict[str, Any]] = None

    if mode == "single_herb":
        herb_queries = [single_herb_slug]
        herb_weights = {single_herb_slug: float(single_herb_grams)}
        herb_processings = {single_herb_slug: single_herb_proc}
        proc_override = single_herb_proc
    elif mode == "custom_cart":
        cart_items = json.loads(cart_json) if cart_json.strip() else []
        for item in cart_items:
            hs = str(item["herb_slug"])
            herb_queries.append(hs)
            herb_weights[hs] = float(item.get("grams", 6.0))
            herb_processings[hs] = str(item.get("processing", "raw"))
    elif mode == "injectable":
        administration_route = "injectable"
        resolved_formula = None
        cart_items = json.loads(cart_json) if cart_json.strip() else []
        for item in cart_items:
            hs = str(item["herb_slug"])
            herb_queries.append(hs)
            herb_weights[hs] = float(item.get("grams", 6.0))
            herb_processings[hs] = "raw"
        parenteral_config = normalize_parenteral_config({
            "extraction_method": extraction_method,
            "ethanol_pct": ethanol_pct,
            "parenteral_subtype": parenteral_subtype,
            "vehicle": vehicle,
            "injection_volume_ml": injection_volume_ml,
        })
    elif mode == "federation_only":
        resolved_formula = None
    else:
        resolved_formula = formula_slug

    spec = {
        "job_id": job_id,
        "administration_route": administration_route,
        "parenteral_config": parenteral_config,
        "formula_slug": resolved_formula,
        "herbs": herb_queries,
        "herb_weights": herb_weights,
        "herb_processings": herb_processings,
        "custom_compounds": custom_compounds,
        "processing": proc_override,
        "out_slug": custom_slug.strip() or None,
        "n_ppi_perms": max(200, min(int(n_ppi_perms), 3000)),
        "online_string": True,
        "uploaded_files": uploads,
    }
    (job_dir / "job_spec.json").write_text(json.dumps(spec, ensure_ascii=False, indent=2), encoding="utf-8")
    (job_dir / "job_status.json").write_text(
        json.dumps({"job_id": job_id, "state": "queued", "progress_pct": 5, "message": "10단계 파이프라인 작업 큐 등록"}, ensure_ascii=False),
        encoding="utf-8",
    )

    subprocess.Popen(
        [sys.executable, str(PROJECT_ROOT / "job_worker.py"), "--job-dir", str(job_dir), "--project-root", str(PROJECT_ROOT)],
        cwd=str(PROJECT_ROOT),
    )
    return JSONResponse({"job_id": job_id, "status": "queued"})


@app.get("/api/jobs/{job_id}")
def api_job_status(job_id: str) -> JSONResponse:
    st = PROJECT_ROOT / "jobs" / Path(job_id).name / "job_status.json"
    if not st.is_file():
        raise HTTPException(status_code=404, detail="Job not found")
    data = json.loads(st.read_text(encoding="utf-8"))
    lg = st.parent / "worker.log"
    if lg.is_file():
        lines = lg.read_text(encoding="utf-8", errors="replace").splitlines()[-30:]
        data["recent_log"] = "\n".join(lines)
    return JSONResponse(data)


INDEX_HTML = """<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<meta name="color-scheme" content="light dark"/>
<script>
try {
  document.querySelector('meta[name="color-scheme"]').content = localStorage.getItem("color-scheme") ?? "light dark";
} catch (_) {}
</script>
<title>NP Quad-Axis v5.3 — Clinical Patient Intake · 4-Lineage Formula Atlas &amp; Translational Systems Pharmacology Workstation</title>
<script src="https://www.gstatic.com/antigravity/web/dev/tailwindcss.min.js"></script>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500;600;700&family=Noto+Sans+KR:wght@400;500;600;700&family=Plus+Jakarta+Sans:wght@600;700;800&family=Material+Symbols+Outlined:opsz,wght,FILL,GRAD@20,300,0,0&display=swap" rel="stylesheet">
<style>
  :root {
    color-scheme: light dark;
    --canvas: #F7F7F5;
    --surface: #FFFFFF;
    --surface-subtle: #FAFAF8;
    --surface-hover: #F3F4F1;
    --rail: #0D0F12;
    --rail-border: #1E2229;
    --border: #E2E4E8;
    --border-strong: #C5CAD3;
    --ink: #111315;
    --muted: #525866;
    --accent-primary: #1D4ED8;
    --accent-sys: #1D4ED8;
    --accent-gut: #0F766E;
    --accent-hub: #BE123C;
    --audit-bg: #F0FDFA;
    --audit-border: #99F6E4;
    --audit-fg: #115E59;
    --btn-primary-bg: #111315;
    --btn-primary-hover: #272B33;
    --btn-primary-fg: #FFFFFF;
    --scroll-thumb: #9CA3AF;
  }

  @media (prefers-color-scheme: dark) {
    :root {
      --canvas: #0B0D11;
      --surface: #13171E;
      --surface-subtle: #181D26;
      --surface-hover: #1E2430;
      --border: #262C37;
      --border-strong: #394252;
      --ink: #F3F4F6;
      --muted: #9CA3AF;
      --accent-primary: #60A5FA;
      --accent-sys: #60A5FA;
      --accent-gut: #2DD4BF;
      --accent-hub: #FB7185;
      --audit-bg: #0D2926;
      --audit-border: #115E59;
      --audit-fg: #5EEAD4;
      --btn-primary-bg: #F3F4F6;
      --btn-primary-hover: #FFFFFF;
      --btn-primary-fg: #0B0D11;
      --scroll-thumb: #4B5563;
    }
  }

  :root:has(> head > meta[name="color-scheme"][content="dark"]) {
    color-scheme: dark;
  }
  :root:has(> head > meta[name="color-scheme"][content="light"]) {
    color-scheme: light;
  }

  @supports (color: light-dark(white, black)) {
    :root {
      --canvas: light-dark(#F7F7F5, #0B0D11);
      --surface: light-dark(#FFFFFF, #13171E);
      --surface-subtle: light-dark(#FAFAF8, #181D26);
      --surface-hover: light-dark(#F3F4F1, #1E2430);
      --border: light-dark(#E2E4E8, #262C37);
      --border-strong: light-dark(#C5CAD3, #394252);
      --ink: light-dark(#111315, #F3F4F6);
      --muted: light-dark(#525866, #9CA3AF);
      --accent-primary: light-dark(#1D4ED8, #60A5FA);
      --accent-sys: light-dark(#1D4ED8, #60A5FA);
      --accent-gut: light-dark(#0F766E, #2DD4BF);
      --accent-hub: light-dark(#BE123C, #FB7185);
      --audit-bg: light-dark(#F0FDFA, #0D2926);
      --audit-border: light-dark(#99F6E4, #115E59);
      --audit-fg: light-dark(#115E59, #5EEAD4);
      --btn-primary-bg: light-dark(#111315, #F3F4F6);
      --btn-primary-hover: light-dark(#272B33, #FFFFFF);
      --btn-primary-fg: light-dark(#FFFFFF, #0B0D11);
      --scroll-thumb: light-dark(#9CA3AF, #4B5563);
    }
  }

  * {
    box-sizing: border-box;
    scrollbar-width: thin;
    scrollbar-color: var(--scroll-thumb) transparent;
  }
  @supports not (scrollbar-color: auto) {
    ::-webkit-scrollbar { width: 8px; height: 8px; }
    ::-webkit-scrollbar-thumb { background: var(--scroll-thumb); border-radius: 4px; }
    ::-webkit-scrollbar-track { background: transparent; }
  }

  body {
    margin: 0;
    background: var(--canvas);
    color: var(--ink);
    font-family: 'Inter', 'Noto Sans KR', -apple-system, sans-serif;
    font-size: 13.5px;
    line-height: 1.55;
    -webkit-font-smoothing: antialiased;
  }
  .font-display { font-family: 'Plus Jakarta Sans', 'Noto Sans KR', sans-serif; letter-spacing: -0.02em; }
  .font-mono-num { font-family: 'JetBrains Mono', monospace; font-variant-numeric: tabular-nums; }
  .ms-icon { font-family: 'Material Symbols Outlined'; font-size: 18px; line-height: 1; vertical-align: middle; font-weight: normal; font-style: normal; }
  .text-ink { color: var(--ink); }
  .text-muted { color: var(--muted); }
  .text-gut { color: var(--accent-gut); }
  .text-hub { color: var(--accent-hub); }
  .border-hairline { border-color: var(--border); }
  .subtle-box { background: var(--surface-subtle); border: 1px solid var(--border); border-radius: 6px; }
  .ui-input {
    background: var(--surface);
    color: var(--ink);
    border: 1px solid var(--border-strong);
    border-radius: 6px;
  }
  .ui-input:focus-visible {
    outline: 2px solid var(--accent-primary);
    outline-offset: 1px;
  }
  .panel-focus-heading:focus { outline: none; }
  .panel-focus-heading:focus-visible { outline: 2px solid var(--accent-primary); outline-offset: 3px; border-radius: 4px; }

  /* Architectural App Shell */
  .app-shell { display: flex; min-height: 100vh; }
  .sidebar {
    width: 268px;
    background: var(--rail);
    color: #D1D5DB;
    border-inline-end: 1px solid var(--rail-border);
    display: flex;
    flex-direction: column;
    position: fixed;
    inset-block: 0;
    inset-inline-start: 0;
    z-index: 40;
    overflow-y: auto;
  }
  .workspace { margin-inline-start: 268px; flex: 1; min-width: 0; display: flex; flex-direction: column; }
  @media (max-width: 1024px) {
    .sidebar { position: static; width: 100%; height: auto; }
    .workspace { margin-inline-start: 0; }
    .app-shell { flex-direction: column; }
  }

  .nav-group-label {
    font-family: 'JetBrains Mono', monospace;
    font-size: 10.5px;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    color: #8A92A0;
    padding: 16px 18px 6px;
  }
  .nav-item {
    display: flex;
    align-items: center;
    gap: 10px;
    width: calc(100% - 16px);
    margin: 1px 8px;
    padding: 8px 11px;
    border-radius: 6px;
    border: none;
    border-inline-start: 3px solid transparent;
    background: transparent;
    color: #A3ABB8;
    font-size: 13px;
    font-weight: 500;
    text-align: left;
    cursor: pointer;
    transition: background 0.12s, color 0.12s;
  }
  .nav-item:hover { background: #181B20; color: #F3F4F6; }
  .nav-item:focus-visible { outline: 2px solid #2DD4BF; outline-offset: -2px; }
  .nav-item[aria-current="page"] {
    background: #1E242E;
    color: #FFFFFF;
    font-weight: 600;
    border-inline-start-color: #2DD4BF;
  }
  .nav-item[aria-current="page"] .ms-icon { color: #2DD4BF; }

  /* Sticky Top Command Bar */
  .topbar {
    min-height: 54px;
    background: color-mix(in oklab, var(--surface) 90%, transparent);
    backdrop-filter: blur(8px);
    border-block-end: 1px solid var(--border);
    padding: 8px 28px;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
    position: sticky;
    inset-block-start: 0;
    z-index: 30;
  }

  /* Clean Hairline Cards */
  .surface-card {
    background: var(--surface);
    border: 1px solid var(--border);
    border-radius: 8px;
  }
  .card-header {
    padding: 14px 20px;
    border-block-end: 1px solid var(--border);
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
  }
  .card-title { font-family: 'Plus Jakarta Sans', 'Noto Sans KR', sans-serif; font-size: 14.5px; font-weight: 700; color: var(--ink); margin: 0; }
  .card-body { padding: 18px 20px; }

  /* Responsive Sticky Data Tables (Modern Web Guidance `responsive-table`) */
  .table-wrapper {
    overflow: auto;
    max-inline-size: 100%;
    container-type: inline-size;
  }
  .table-wrapper:focus-visible {
    outline: 2px solid var(--accent-primary);
    outline-offset: -2px;
  }
  .data-table {
    width: 100%;
    border-collapse: separate;
    border-spacing: 0;
    font-size: 12.5px;
  }
  .data-table thead {
    position: sticky;
    inset-block-start: 0;
    z-index: 2;
  }
  .data-table thead th {
    background: var(--surface-subtle);
    color: var(--muted);
    font-weight: 600;
    text-align: left;
    padding: 9px 12px;
    border-block-end: 1px solid var(--border);
    font-size: 11.5px;
    text-transform: uppercase;
    letter-spacing: 0.03em;
    white-space: nowrap;
  }
  .data-table tbody th[scope="row"],
  .data-table tbody td {
    padding: 9px 12px;
    border-block-end: 1px solid var(--border);
    color: var(--ink);
    text-align: left;
    vertical-align: top;
  }
  .data-table tbody th[scope="row"] {
    position: sticky;
    inset-inline-start: 0;
    z-index: 1;
    background: var(--surface);
  }
  .data-table tbody tr:hover td,
  .data-table tbody tr:hover th[scope="row"] {
    background: var(--surface-hover);
  }

  @container (width < 560px) {
    .data-table, .data-table thead, .data-table tbody, .data-table tr, .data-table th, .data-table td {
      display: block;
    }
    .data-table thead {
      display: none;
    }
    .data-table tbody tr {
      margin: 10px 12px;
      border: 1px solid var(--border);
      border-radius: 6px;
      overflow: hidden;
    }
    .data-table tbody th[scope="row"] {
      position: sticky;
      inset-block-start: 0;
      background: var(--surface-subtle);
      font-weight: 700;
    }
    .data-table tbody td::before {
      content: attr(data-label) ": ";
      font-weight: 600;
      color: var(--muted);
    }
  }

  /* Buttons */
  .btn-obsidian {
    background: var(--btn-primary-bg);
    color: var(--btn-primary-fg);
    border: 1px solid var(--btn-primary-bg);
    padding: 7px 14px;
    border-radius: 6px;
    font-size: 12.5px;
    font-weight: 600;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    text-decoration: none;
    transition: background 0.12s;
  }
  .btn-obsidian:hover { background: var(--btn-primary-hover); }
  .btn-obsidian:focus-visible, .btn-ghost:focus-visible { outline: 2px solid var(--accent-primary); outline-offset: 2px; }
  .btn-ghost {
    background: var(--surface);
    color: var(--ink);
    border: 1px solid var(--border-strong);
    padding: 7px 13px;
    border-radius: 6px;
    font-size: 12.5px;
    font-weight: 600;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    gap: 6px;
    text-decoration: none;
  }
  .btn-ghost:hover { background: var(--surface-hover); }

  /* Accessible Tablist (`tabs` guide: single-row horizontal scroll, non-color underline via ::after border, no dimension shift) */
  .mode-tablist {
    display: flex;
    gap: 8px;
    overflow-x: auto;
    scroll-snap-type: inline proximity;
    padding-block-end: 2px;
  }
  .mode-tab {
    position: relative;
    flex: 1 0 148px;
    scroll-snap-align: start;
    padding: 10px 14px;
    border: 1px solid var(--border);
    background: var(--surface-subtle);
    color: var(--muted);
    font-size: 12.5px;
    font-weight: 600;
    cursor: pointer;
    border-radius: 6px;
    text-align: left;
    transition: background 0.12s, color 0.12s;
  }
  .mode-tab:hover { background: var(--surface-hover); color: var(--ink); }
  .mode-tab:focus-visible { outline: 2px solid var(--accent-primary); outline-offset: -2px; }
  .mode-tab[aria-selected="true"] {
    background: var(--surface);
    color: var(--ink);
    border-color: var(--border-strong);
  }
  .mode-tab[aria-selected="true"]::after {
    content: "";
    position: absolute;
    inset: auto 0 0;
    border-block-end: 3px solid var(--accent-primary);
    border-radius: 0 0 5px 5px;
  }

  /* Light-Dismiss Modal Dialogs (`light-dismiss-a-dialog` guide) */
  dialog.app-dialog {
    background: var(--surface);
    color: var(--ink);
    border: 1px solid var(--border-strong);
    border-radius: 10px;
    padding: 0;
    max-width: 480px;
    width: calc(100% - 32px);
    box-shadow: 0 20px 45px rgb(0 0 0 / 0.28);
  }
  dialog.app-dialog::backdrop {
    background-color: rgb(0 0 0 / 0.52);
    backdrop-filter: blur(2px);
  }

  /* Same-Document View Transitions (`same-document-transitions` guide) */
  .workspace-main { view-transition-name: active-stage-panel; }
  @media (prefers-reduced-motion: reduce) {
    ::view-transition-group(*),
    ::view-transition-old(*),
    ::view-transition-new(*) {
      animation: none !important;
    }
  }

  /* Forced Colors Mode (`dark-mode` / `color` accessibility guide) */
  @media (forced-colors: active) {
    .surface-card, .btn-obsidian, .btn-ghost, .mode-tab, dialog.app-dialog {
      border: 1px solid CanvasText;
    }
    .nav-item[aria-current="page"] {
      border-inline-start: 4px solid Highlight;
    }
  }

  .status-dot { width: 8px; height: 8px; border-radius: 50%; display: inline-block; flex: none; }
  .panel { display: none; }
  .panel.active { display: block; }
  iframe.studio-frame { width: 100%; height: 740px; border: none; border-radius: 0 0 8px 8px; background: #FFFFFF; }
  .audit-banner {
    background: var(--audit-bg);
    border: 1px solid var(--audit-border);
    color: var(--audit-fg);
  }

  /* Modern Web Guidance (`form-factor-adaptation`): adaptive touch target sizing, balanced headings, container-queried responsive Formula Atlas */
  :root { --target-size: 24px; }
  @media (pointer: coarse) {
    :root { --target-size: 44px; }
  }
  :where(button, select, input:not([type="checkbox"], [type="radio"]), [role="button"]) {
    min-block-size: var(--target-size);
  }
  h1, h2, h3 { text-wrap: balance; }
  p, li { text-wrap: pretty; }

  .atlas-studio-container {
    container: atlas-studio / inline-size;
  }
  .atlas-split-grid {
    display: grid;
    grid-template-columns: minmax(0, 1fr);
    gap: 16px;
  }
  @container atlas-studio (inline-size > 62rem) {
    .atlas-split-grid {
      grid-template-columns: minmax(0, 7fr) minmax(0, 5fr);
      align-items: start;
    }
  }
  .atlas-viewport {
    position: relative;
    inline-size: 100%;
    block-size: clamp(390px, 64dvh, 720px);
    background-color: #FAFBFD;
    background-image: radial-gradient(circle at 1px 1px, #D4DBE6 1px, transparent 0);
    background-size: 22px 22px;
    border: 1px solid var(--border-strong);
    border-radius: 10px;
    overflow: hidden;
    touch-action: none;
    cursor: grab;
    user-select: none;
  }
  .atlas-viewport:active { cursor: grabbing; }
  .atlas-viewport:focus-visible { outline: 2px solid var(--accent-primary); outline-offset: 2px; }
  .atlas-ctrl-bar {
    position: absolute;
    inset-block-end: max(12px, env(safe-area-inset-bottom, 0px));
    inset-inline-end: max(12px, env(safe-area-inset-right, 0px));
    display: flex;
    flex-wrap: wrap;
    gap: 6px;
    background: color-mix(in oklab, var(--surface) 92%, transparent);
    backdrop-filter: blur(6px);
    padding: 6px;
    border-radius: 10px;
    border: 1px solid var(--border-strong);
    box-shadow: 0 6px 20px rgb(0 0 0 / 0.12);
    z-index: 5;
  }
  .atlas-icon-btn {
    min-inline-size: max(36px, var(--target-size));
    min-block-size: max(36px, var(--target-size));
    padding: 4px 10px;
    border-radius: 7px;
    border: 1px solid var(--border-strong);
    background: var(--surface);
    color: var(--ink);
    font-weight: 700;
    font-size: 12.5px;
    cursor: pointer;
    display: inline-flex;
    align-items: center;
    justify-content: center;
    gap: 4px;
  }
  .atlas-icon-btn:hover { background: var(--surface-hover); }
  .preset-chip {
    padding: 5px 11px;
    border-radius: 999px;
    border: 1px solid var(--border-strong);
    background: var(--surface);
    color: var(--ink);
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
    white-space: nowrap;
    transition: background 0.12s, border-color 0.12s;
  }
  .preset-chip:hover { background: var(--surface-hover); border-color: var(--accent-primary); }
  .preset-chip.active { background: #1F242D; color: #FFFFFF; border-color: #1F242D; }
  .atlas-trad-tablist {
    display: flex;
    flex-wrap: nowrap;
    overflow-x: auto;
    gap: 6px;
    padding-block-end: 2px;
    scrollbar-width: thin;
  }
  .atlas-trad-tab {
    position: relative;
    flex: none;
    min-block-size: max(36px, var(--target-size));
    padding: 6px 13px;
    border-radius: 8px;
    border: 1px solid var(--border-strong);
    background: var(--surface);
    color: var(--ink);
    font-size: 12.5px;
    font-weight: 700;
    cursor: pointer;
    white-space: nowrap;
  }
  .atlas-trad-tab:hover { background: var(--surface-hover); }
  .atlas-trad-tab[aria-selected="true"] {
    background: #1F242D;
    color: #FFFFFF;
    border-color: #1F242D;
  }
  .atlas-trad-tab[aria-selected="true"]::after {
    content: "";
    position: absolute;
    inset: auto 8px -3px 8px;
    border-block-end: 3px solid #2DD4BF;
  }
</style>
</head>
<body>
<div class="app-shell">
  <!-- LEFT ARCHITECTURAL NAVIGATION RAIL -->
  <aside class="sidebar" aria-label="사이드바">
    <div class="px-5 py-4 border-b border-[#1E2229]">
      <div class="flex items-center gap-2">
        <span class="ms-icon text-[#2DD4BF]" aria-hidden="true">biotech</span>
        <span class="font-display font-bold text-white text-[15px] tracking-tight">NP QUAD-AXIS</span>
        <span class="font-mono-num text-[10.5px] px-1.5 py-0.5 rounded bg-[#1E2229] text-[#9CA3AF]">v5.3</span>
      </div>
      <div class="text-[11.5px] text-[#8A92A0] mt-1">10-Stage Translational Systems Pharmacology</div>
    </div>

    <nav aria-label="워크스테이션 섹션 내비게이션">
      <div class="nav-group-label">01 / QTMIG · Formulation · Atlas</div>
      <button type="button" class="nav-item" id="btn-tab-zhengsu" onclick="switchTab('tab-zhengsu'); ensureZhengsuStudioReady();">
        <span class="ms-icon" aria-hidden="true">clinical_notes</span><span>임상 정밀 문진표 · 자동 처방 추론</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-atlas" onclick="switchTab('tab-atlas'); ensureAtlasLoaded();">
        <span class="ms-icon" aria-hidden="true">explore</span><span>상한·사상·온병·전문임상 계보도</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-builder" onclick="switchTab('tab-builder')">
        <span class="ms-icon" aria-hidden="true">science</span><span>처방(890) · 소재(234) · 약침 설계</span>
      </button>

      <div class="nav-group-label">02 / Multi-Axis Networks</div>
      <button type="button" class="nav-item" id="btn-tab-overview" aria-current="page" onclick="switchTab('tab-overview')">
        <span class="ms-icon" aria-hidden="true">space_dashboard</span><span>4대 축 요약 &amp; 강건성 감사</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-cytoscape" onclick="switchTab('tab-cytoscape')">
        <span class="ms-icon" aria-hidden="true">hub</span><span>Cytoscape Studio (Web/App)</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-sankey" onclick="switchTab('tab-sankey')">
        <span class="ms-icon" aria-hidden="true">account_tree</span><span>5단계 Alluvial 기전 흐름도</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-kegg" onclick="switchTab('tab-kegg')">
        <span class="ms-icon" aria-hidden="true">scatter_plot</span><span>KEGG 버블플롯 &amp; 공식 경로도</span>
      </button>

      <div class="nav-group-label">03 / Omics &amp; Quad-Axis</div>
      <button type="button" class="nav-item" id="btn-tab-string" onclick="switchTab('tab-string')">
        <span class="ms-icon" aria-hidden="true">grain</span><span>STRING PPI · 전사체 · Visium</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-quad" onclick="switchTab('tab-quad')">
        <span class="ms-icon" aria-hidden="true">vital_signs</span><span>Stage 8–9 귀경 · PK · 질환 전사체 역전</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-bionemo" onclick="switchTab('tab-bionemo'); ensureBionemoStudioReady();">
        <span class="ms-icon" aria-hidden="true">deployed_code</span><span>Quad-Axis 3D 포켓 &amp; Stage 11 유도화</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-nature-radar" onclick="switchTab('tab-nature-radar'); ensureNatureRadarLoaded();">
        <span class="ms-icon" aria-hidden="true">fact_check</span><span>Nature Radar 2026 보정 · 근거 감사</span>
      </button>

      <div class="nav-group-label">04 / Tutorial &amp; Manuscript</div>
      <button type="button" class="nav-item" id="btn-tab-tutorial" onclick="switchTab('tab-tutorial')">
        <span class="ms-icon" aria-hidden="true">school</span><span>한의학·생명과학 2-트랙 튜토리얼</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-stages13" onclick="switchTab('tab-stages13')">
        <span class="ms-icon" aria-hidden="true">table_chart</span><span>ADME 대사체 &amp; 미생물 테이블</span>
      </button>
      <button type="button" class="nav-item" id="btn-tab-report" onclick="switchTab('tab-report')">
        <span class="ms-icon" aria-hidden="true">article</span><span>자립형 리포트 &amp; PubMed 초안</span>
      </button>
    </nav>

    <div class="mt-auto p-4 border-t border-[#1E2229] text-[11.5px] text-[#9CA3AF] space-y-2.5">
      <div id="sidebarCytoBadge" class="flex items-center gap-2">
        <span class="status-dot bg-[#10B981]" aria-hidden="true"></span><span>Cytoscape v3.10.3 Ready</span>
      </div>
      <div class="flex items-center justify-between gap-2 pt-1">
        <a href="/api/download/macos_bundle" download class="flex items-center gap-1.5 text-[#A3ABB8] hover:text-white no-underline">
          <span class="ms-icon" style="font-size:15px;" aria-hidden="true">download</span><span>macOS Bundle (.zip)</span>
        </a>
        <button type="button" onclick="openDisplayPrefs()" class="flex items-center gap-1 px-2 py-1 rounded bg-[#181B20] hover:bg-[#222730] text-[#D1D5DB] border border-[#2A303C] cursor-pointer text-[11px]" aria-haspopup="dialog">
          <span class="ms-icon" style="font-size:14px;" aria-hidden="true">contrast</span><span>화면 테마</span>
        </button>
      </div>
    </div>
  </aside>

  <!-- MAIN WORKSPACE -->
  <div class="workspace">
    <!-- STICKY TOP COMMAND HEADER -->
    <header class="topbar">
      <div class="flex items-center gap-3 min-w-0">
        <label for="reportSelect" class="font-mono-num text-[11px] uppercase tracking-wider text-muted">Active Cohort</label>
        <select id="reportSelect" onchange="loadSelectedReport()" class="ui-input px-3 py-1.5 text-[13px] font-semibold max-w-[380px]"></select>
      </div>
      <div class="flex flex-wrap items-center gap-2">
        <button type="button" class="btn-ghost" onclick="switchTab('tab-zhengsu'); ensureZhengsuStudioReady();">
          <span class="ms-icon" aria-hidden="true">clinical_notes</span><span>임상 정밀 문진표 · 자동 추론</span>
        </button>
        <button type="button" class="btn-ghost" onclick="switchTab('tab-atlas'); ensureAtlasLoaded();">
          <span class="ms-icon" aria-hidden="true">explore</span><span>4대 처방 계보 지도 (890방)</span>
        </button>
        <button type="button" class="btn-ghost" onclick="switchTab('tab-bionemo'); ensureBionemoStudioReady();">
          <span class="ms-icon" aria-hidden="true">deployed_code</span><span>3D 결합 포켓 · Stage 11</span>
        </button>
        <button type="button" class="btn-ghost" onclick="switchTab('tab-tutorial')">
          <span class="ms-icon" aria-hidden="true">menu_book</span><span>도표·기전 해독 튜토리얼</span>
        </button>
        <button type="button" class="btn-ghost" onclick="pushCurrentToCytoscapeDesktop()">
          <span class="ms-icon" aria-hidden="true">open_in_new</span><span>Cytoscape v3.10.3 전송</span>
        </button>
        <button type="button" class="btn-ghost" onclick="switchTab('tab-builder'); setBuilderMode('injectable', true);">
          <span class="ms-icon" aria-hidden="true">vaccines</span><span>주사제 · 약침 추출 설계</span>
        </button>
        <button type="button" class="btn-obsidian" onclick="switchTab('tab-builder')">
          <span class="ms-icon" aria-hidden="true">add</span><span>새 처방 · 소재 · 14대 DB 실행</span>
        </button>
      </div>
    </header>

    <main class="workspace-main p-4 sm:p-7 max-w-[1440px] w-full mx-auto space-y-6">

      <!-- PANEL 0: INTERACTIVE ZOOM/PAN FORMULA LINEAGE & DIFFERENTIAL ATLAS -->
      <section class="panel" id="tab-atlas" aria-labelledby="heading-atlas">
        <div class="surface-card atlas-studio-container">
          <div class="card-header">
            <div>
              <h1 id="heading-atlas" tabindex="-1" class="card-title panel-focus-heading">상한금궤(273방) · 동의수세보원 사상(69방) · 온병 4대경전 전수(317방) · 현대 전문임상 10인 전집(214방) 처방 계보 지도</h1>
              <div class="text-[12px] text-muted mt-0.5">특정 약재의 가미(+加)·거제(−去) 및 그램 용량 증감(Δg)에 따라 《약징(藥徵)》 주치·방치와 4대 축(전신 흡수·장내 미생물·L4 수렴 유전자·6대 장기 귀경)이 어떻게 달라지는지 시각적·수리적으로 대비합니다. (모바일 핀치 줌·드래그 팬 지원)</div>
            </div>
            <div id="atlasTraditionTablist" class="atlas-trad-tablist" role="tablist" aria-label="4대 학술 계열 처방 계보 지도 선택">
              <button type="button" role="tab" aria-selected="true" tabindex="0" data-trad="shanghan" id="btnTradShanghan" class="atlas-trad-tab" onclick="loadFormulaAtlas('shanghan')">상한금궤 (273방 · 14계보)</button>
              <button type="button" role="tab" aria-selected="false" tabindex="-1" data-trad="sasang" id="btnTradSasang" class="atlas-trad-tab" onclick="loadFormulaAtlas('sasang')">사상의학 (69+6방 · 5계보)</button>
              <button type="button" role="tab" aria-selected="false" tabindex="-1" data-trad="wenbing" id="btnTradWenbing" class="atlas-trad-tab" onclick="loadFormulaAtlas('wenbing')">온병 전수 (317방 · 12계보)</button>
              <button type="button" role="tab" aria-selected="false" tabindex="-1" data-trad="modern_clinical" id="btnTradModern" class="atlas-trad-tab" onclick="loadFormulaAtlas('modern_clinical')">현대 전문임상 (214방 · 10인전집)</button>
            </div>
          </div>

          <div class="card-body space-y-4">
            <!-- Quick Iconic Comparison Presets + Search & Family Filter -->
            <div class="space-y-2.5">
              <div class="flex items-center gap-2 overflow-x-auto pb-1" id="atlasPresetStrip" aria-label="대표 가감·용량 비교 예시"></div>
              <div class="grid grid-cols-1 sm:grid-cols-12 gap-2">
                <div class="sm:col-span-4">
                  <select id="atlasFamilyFilter" aria-label="처방 계보 군집 필터" onchange="focusAtlasFamily(this.value)" class="ui-input w-full px-2.5 py-1.5 text-[12.5px]">
                    <option value="ALL">전체 계보 군집 보기</option>
                  </select>
                </div>
                <div class="sm:col-span-5">
                  <input type="text" id="atlasSearchInput" aria-label="처방 지도 내 검색" oninput="searchAtlasNode(this.value)" placeholder="지도 내 처방 검색 및 자동 줌 이동 (예: 은교산, 삼갑복맥탕, 일가감정기산, 승강산, 계지거작약탕, 청폐사간탕...)" class="ui-input w-full px-3 py-1.5 text-[12.5px]"/>
                </div>
                <div class="sm:col-span-3 flex items-center justify-end gap-1.5 text-[11.5px] text-muted">
                  <span class="inline-block w-3 h-3 rounded-full bg-[#3C5488]"></span><span>기준(A)</span>
                  <span class="inline-block w-3 h-3 rounded-full bg-[#C84B31] ml-1.5"></span><span>비교(B)</span>
                  <span class="inline-block w-3 h-3 rounded-full bg-[#1F7A6E] ml-1.5"></span><span>분석완료</span>
                </div>
              </div>
            </div>

            <!-- Responsive Container-Queried Split Layout: 2D Zoom/Pan Map + Differential Pharmacology Drawer -->
            <div class="atlas-split-grid">
              <!-- LEFT: 2D ZOOM & PAN VECTOR SVG VIEWPORT -->
              <div class="space-y-2">
                <div id="atlasMapViewport" class="atlas-viewport" role="region" tabindex="0" aria-label="상한·사상·온병·현대전문임상 4대 처방 계보 인터랙티브 줌 팬 지도 (화살표 키로 이동, +/- 키로 확대·축소)">
                  <svg id="atlasSvg" role="img" aria-labelledby="atlasSvgTitle" viewBox="0 0 2440 1720" style="width:100%;height:100%;display:block;">
                    <title id="atlasSvgTitle">4대 학술 계열 처방 가감·용량 계보 지도</title>
                    <defs>
                      <marker id="atlasArrow" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="5.5" markerHeight="5.5" orient="auto-start-reverse">
                        <path d="M 0 1.2 L 10 5 L 0 8.8 z" fill="#64748B"/>
                      </marker>
                      <marker id="atlasArrowActive" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
                        <path d="M 0 1 L 10 5 L 0 9 z" fill="#C84B31"/>
                      </marker>
                    </defs>
                    <g id="atlasWorldGroup">
                      <g id="atlasSectorLayer"></g>
                      <g id="atlasEdgeLayer"></g>
                      <g id="atlasNodeLayer"></g>
                    </g>
                  </svg>
                  <!-- Floating Touch-Friendly Zoom/Pan Controls -->
                  <div class="atlas-ctrl-bar">
                    <button type="button" class="atlas-icon-btn" onclick="zoomAtlasBy(1.25)" aria-label="지도 확대">＋</button>
                    <button type="button" class="atlas-icon-btn" onclick="zoomAtlasBy(0.80)" aria-label="지도 축소">－</button>
                    <button type="button" class="atlas-icon-btn" onclick="focusSelectedPairOnAtlas()" aria-label="비교 중인 두 처방으로 포커스">A⇄B 포커스</button>
                    <button type="button" class="atlas-icon-btn" onclick="resetAtlasView()" aria-label="전체 지도 맞춤">전체 보기</button>
                    <span id="atlasZoomBadge" class="font-mono-num text-[11.5px] px-2 py-1 text-muted self-center">100%</span>
                  </div>
                </div>
                <div class="text-[11.5px] text-muted flex flex-wrap justify-between gap-2">
                  <span>팁: 지도 위의 <b>처방 노드</b>를 클릭하면 기준(A)/비교(B)로 선택되며, <b>화살표 가감선</b>을 클릭하면 해당 두 처방의 가감·용량 차이가 즉시 분석됩니다.</span>
                  <span id="atlasStatsBadge" class="font-mono-num"></span>
                </div>
              </div>

              <!-- RIGHT: PAIRWISE MODIFICATION, DOSAGE, YAKJING & 4-AXIS DIFFERENTIAL INSPECTOR -->
              <div class="surface-card p-4 space-y-3.5" id="atlasCompareDrawer">
                <div class="flex flex-wrap items-center justify-between gap-2 border-b border-hairline pb-2.5">
                  <div class="font-display font-bold text-[14px] text-ink">가감(加減) · 용량 증감 · 약징 · 4축 비교 해석</div>
                  <button type="button" class="btn-ghost px-2.5 py-1 text-[11.5px]" onclick="swapComparePair()">⇄ A·B 기준 맞바꾸기</button>
                </div>

                <div class="grid grid-cols-1 sm:grid-cols-2 gap-2.5">
                  <div>
                    <label for="cmpBaseSelect" class="block text-[11px] font-bold text-[#3C5488] mb-1">기준 처방 (Formula A)</label>
                    <select id="cmpBaseSelect" onchange="runPairComparison()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px] font-semibold"></select>
                  </div>
                  <div>
                    <label for="cmpTargetSelect" class="block text-[11px] font-bold text-[#C84B31] mb-1">가감 · 증량 비교 처방 (Formula B)</label>
                    <select id="cmpTargetSelect" onchange="runPairComparison()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px] font-semibold"></select>
                  </div>
                </div>

                <div id="atlasCompareBody" class="space-y-3.5 text-[12.5px]" aria-live="polite">
                  <div class="text-muted">처방 지도를 불러오는 중입니다...</div>
                </div>
              </div>
            </div>
          </div>
        </div>
      </section>

      <!-- PANEL 0B: TRUE CLINICAL PATIENT INTAKE QUESTIONNAIRE (16 SECTIONS) x QTMIG 53-LPF x QUAD-AXIS FORMULATION WORKSTATION -->
      <section class="panel" id="tab-zhengsu" aria-labelledby="heading-zhengsu">
        <div class="surface-card mb-6">
          <div class="card-header">
            <div>
              <div class="font-mono-num text-[11px] uppercase tracking-wider text-gut">QTMIG · Structured Clinical Patient Intake Questionnaire (16 Sections &rarr; 136 CPV &rarr; 53 LPF [20 ACF + 33 PPF] &rarr; 890 Oral &amp; Route-Separated Parenteral + Human Organoid Evidence)</div>
              <h1 id="heading-zhengsu" tabindex="-1" class="card-title panel-focus-heading mt-0.5">실전 임상 환자 정밀 문진표 (추위·더위·땀·음수·소화·대소변·심흉·수면·심리/성격·생리·관절·감기 16섹션) &times; 실시간 확률 처방·약침 추론</h1>
              <div class="text-[12px] text-muted mt-0.5">방의(方意) 전문용어가 아닌 <b>실제 진료실에서 환자가 직접 답하는 구체적 생활·신체·심리·수면·성격 문진 질문</b>(상한·사상 소증·온병 점막·현대 10대 전문분과 설문 통합)에 <b>해당(<code>✓</code>)</b> 또는 <b>헷갈림·애매함(<code>?</code>)</b>을 표시하면, 응답에 따라 사상/9종 체질 사전확률과 53개 병태생리 인자(<code>LPF</code>)가 실시간 계산되어 <b>[경구] 890처방 확률 순위·가감·5미 신방</b>과 <b>[비경구] 식물 추출 및 동물성(조직·세포 재생 &amp; 정제 동물독) 약침</b>이 자동 연산됩니다.</div>
            </div>
            <div class="flex flex-wrap items-center gap-2">
              <button type="button" class="btn-ghost text-[11.5px]" onclick="openOrganoidCorpusModal()">
                <span class="ms-icon" aria-hidden="true">biotech</span><span>인간 오르가노이드 생데이터 레퍼런스</span>
              </button>
              <button type="button" id="btnRefreshOrganoidRadarTop" class="btn-ghost text-[11.5px]" onclick="triggerOrganoidRadarRefresh()">
                <span class="ms-icon" aria-hidden="true">sync</span><span>정기 생데이터 수집</span>
              </button>
              <div id="zhengsuDbStatsBadge" class="font-mono-num text-[11.5px] px-3 py-1.5 rounded subtle-box font-semibold">16섹션 실전문진 · 890방 · 234소재 활성</div>
            </div>
          </div>

          <div class="card-body space-y-4">
            <!-- Realistic Patient Intake Presets -->
            <div>
              <div class="text-[11.5px] font-semibold text-muted mb-1.5">원클릭 실전 환자 문진 응답 시나리오 (클릭 시 주소증·양약·수면·성격·소증 문진표가 실제 환자 응답으로 채워지며 후보 처방 확률이 즉시 연산됩니다)</div>
              <div id="zhengsuPresetStrip" class="flex flex-wrap gap-1.5"></div>
            </div>

            <form id="zhengsuInferForm" aria-labelledby="heading-zhengsu" onsubmit="event.preventDefault(); submitZhengsuInference();" class="space-y-4">
              <!-- CLINIC INTAKE HEADER: Chief Complaints 1-3, Current Meds, Past History, Anthropometrics & Inference Controls -->
              <fieldset class="subtle-box p-4 space-y-3 border border-hairline rounded-lg m-0">
                <legend class="px-2 text-[12.5px] font-bold text-ink">◎ 기본 진료 정보 · 가장 치료받고 싶은 증상(주소증) · 복용 중인 약 · 과거 병력/수술력</legend>
                <div class="grid grid-cols-1 md:grid-cols-3 gap-2.5">
                  <div class="flex flex-col gap-1">
                    <label for="intakeCc1" class="text-[11.5px] font-semibold text-ink">① 가장 치료받고 싶은 주증상 1순위 &amp; 앓은 기간</label>
                    <input id="intakeCc1" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 두통·어지럼증, 3년 / 산후풍 시림, 1년 6개월" class="ui-input px-2.5 py-1.5 text-[12.5px]" />
                  </div>
                  <div class="flex flex-col gap-1">
                    <label for="intakeCc2" class="text-[11.5px] font-semibold text-ink">② 치료받고 싶은 증상 2순위 &amp; 기간</label>
                    <input id="intakeCc2" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 식후 더부룩함·역류, 2년" class="ui-input px-2.5 py-1.5 text-[12.5px]" />
                  </div>
                  <div class="flex flex-col gap-1">
                    <label for="intakeCc3" class="text-[11.5px] font-semibold text-ink">③ 기타 불편 증상 3순위 &amp; 기간</label>
                    <input id="intakeCc3" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 수면 중 자주 깨고 만성 피로, 1년" class="ui-input px-2.5 py-1.5 text-[12.5px]" />
                  </div>
                </div>
                <div class="grid grid-cols-1 md:grid-cols-12 gap-2.5">
                  <div class="md:col-span-6 flex flex-col gap-1">
                    <label for="intakeMeds" class="text-[11.5px] font-semibold text-ink">◎ 현재 복용 중인 양약이나 건강기능식품</label>
                    <input id="intakeMeds" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 혈압약, 갑상선약(씬지로이드), 수면제, 아스피린, 유산균 등" class="ui-input px-2.5 py-1.5 text-[12.5px]" />
                  </div>
                  <div class="md:col-span-6 flex flex-col gap-1">
                    <label for="intakeHistory" class="text-[11.5px] font-semibold text-ink">◎ 과거 혹은 현재 진단 병명이나 수술과 시기</label>
                    <input id="intakeHistory" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 갑상선 기능저하증(2021년) / 위축성위염·장상피화생 / 지방간 / 라식" class="ui-input px-2.5 py-1.5 text-[12.5px]" />
                  </div>
                </div>
                <div class="grid grid-cols-2 md:grid-cols-12 gap-2.5 items-end pt-1 border-t border-hairline">
                  <div class="col-span-1 md:col-span-2 flex flex-col gap-1">
                    <label for="intakeSexSelect" class="text-[11.5px] font-semibold text-ink">성별 구분</label>
                    <select id="intakeSexSelect" onchange="onIntakeSexOrHeaderChange()" class="ui-input px-2 py-1.5 text-[12px]">
                      <option value="">미지정 (전체 표시)</option>
                      <option value="female">여성 (부녀·생리 활성)</option>
                      <option value="male">남성 (부녀 섹션 접기)</option>
                    </select>
                  </div>
                  <div class="col-span-1 md:col-span-2 flex flex-col gap-1">
                    <label for="zsBmiInput" class="text-[11.5px] font-semibold text-ink">BMI (kg/m², 선택)</label>
                    <input id="zsBmiInput" name="bmi" type="number" min="13" max="48" step="0.1" oninput="onIntakeHeaderInput()" placeholder="예: 21.5" class="ui-input px-2.5 py-1.5 text-[12px] font-mono-num" />
                  </div>
                  <div class="col-span-2 md:col-span-2 flex flex-col gap-1">
                    <label for="zsBodyFrameSelect" class="text-[11.5px] font-semibold text-ink">체형 인상 (KS-15)</label>
                    <select id="zsBodyFrameSelect" name="body_frame" onchange="onIntakeSexOrHeaderChange()" class="ui-input px-2 py-1.5 text-[12px]">
                      <option value="">보통 / 균형 체형</option>
                      <option value="upper_thoracic">상체·어깨·흉곽 발달</option>
                      <option value="abdominal_robust">복부·허리 장대·골격 큼</option>
                      <option value="slender_lower">마르고 호리호리한 체형</option>
                    </select>
                  </div>
                  <div class="col-span-2 md:col-span-2 flex flex-col gap-1">
                    <label for="zsConstitutionSelect" class="text-[11.5px] font-semibold text-ink">체질 판별 모드</label>
                    <select id="zsConstitutionSelect" name="constitution" onchange="onIntakeSexOrHeaderChange()" class="ui-input px-2 py-1.5 text-[12px] font-semibold"></select>
                  </div>
                  <div class="col-span-1 md:col-span-2 flex flex-col gap-1">
                    <label for="zsTraditionFilter" class="text-[11.5px] font-semibold text-ink">경구 처방 계열</label>
                    <select id="zsTraditionFilter" name="tradition_filter" onchange="onIntakeSexOrHeaderChange()" class="ui-input px-2 py-1.5 text-[12px]">
                      <option value="all" selected>4계열 통합 (890방)</option>
                      <option value="shanghan">상한금궤 (273방)</option>
                      <option value="sasang">사상의학 (69방)</option>
                      <option value="wenbing">온병전수 (317방)</option>
                      <option value="modern_clinical">현대임상 (214방)</option>
                    </select>
                  </div>
                  <div class="col-span-1 md:col-span-2 flex flex-col gap-1">
                    <label for="zsParenteralRoute" class="text-[11.5px] font-semibold text-ink">비경구·약침 경로</label>
                    <select id="zsParenteralRoute" name="parenteral_route" onchange="onIntakeSexOrHeaderChange()" class="ui-input px-2 py-1.5 text-[12px]">
                      <option value="auto" selected>자동 최적 경로</option>
                      <option value="acupoint_pharmacopuncture">경혈·분절 약침</option>
                      <option value="intra_articular_local">관절·병소 국소</option>
                      <option value="intramuscular_sc">근육·피하 IM/SC</option>
                      <option value="intravenous">정맥 IV (봉독·사독 차단)</option>
                    </select>
                  </div>
                </div>
              </fieldset>

              <!-- INSTRUCTION BANNER + LIVE AUTO-COMPUTE STATUS + SECTION FILTER NAV -->
              <div class="audit-banner px-3.5 py-2.5 rounded-lg flex flex-wrap items-center justify-between gap-2 text-[12px]">
                <div>
                  <b>◎ 문진표가 정확해야 치료가 잘 됩니다!</b> 해당하는 항목을 클릭해 <b>✓(해당)</b> 표시해 주시고, 애매하거나 헷갈리는 부분은 우측 <b>?(헷갈림 · 0.42 가중 반영)</b> 버튼을 눌러 주세요.
                </div>
                <div class="flex flex-wrap items-center gap-2">
                  <span id="intakeLiveSummaryBadge" class="font-mono-num text-[11.5px] font-bold">응답 대기 중</span>
                  <button type="button" class="btn-ghost text-[11.5px] px-2.5 py-1" onclick="clearZhengsuSymptoms()">문진표 전체 초기화</button>
                  <button type="submit" id="btnRunZhengsuInfer" class="btn-obsidian text-[11.5px] px-3 py-1">
                    <span class="ms-icon" aria-hidden="true">calculate</span><span>즉시 재연산</span>
                  </button>
                </div>
              </div>

              <!-- 16-SECTION QUICK FILTER BAR + QUESTION SEARCH -->
              <div class="subtle-box p-3 space-y-2.5">
                <div class="flex flex-wrap items-center justify-between gap-2">
                  <div id="intakeSectionTabBar" role="tablist" aria-label="문진표 16개 영역 빠른 이동 및 필터" class="flex gap-1.5 overflow-x-auto pb-1"></div>
                </div>
                <div class="flex flex-wrap items-center justify-between gap-2">
                  <search class="flex-1 min-w-[230px]">
                    <label for="intakeQuestionSearch" class="sr-only">문진표 내 질문 검색</label>
                    <input id="intakeQuestionSearch" type="search" oninput="renderClinicalIntakeQuestionnaire()" placeholder="문진 질문 빠른 검색 (예: 양말, 전기장판, 사우나, 찬물, 식도, 잔변감, 야간뇨, 커피, 꿈, 한숨, 생리통, 멍, 감기...)" class="ui-input w-full px-3 py-1.5 text-[12.5px]" />
                  </search>
                  <div id="zsAxisBalanceSummary" class="font-mono-num text-[11.5px] text-gut font-semibold">4계열 진단 신호 대기</div>
                </div>
              </div>

              <!-- MAIN 16-SECTION STRUCTURED PATIENT INTAKE QUESTIONNAIRE CONTAINER -->
              <div id="clinicalIntakeSectionsBox" class="space-y-4"></div>

              <!-- EXTRA PATIENT FREE-FORM NOTE (Matches bottom line of user's clinic form!) -->
              <div class="subtle-box p-3.5 flex flex-col gap-1">
                <label for="zsFreeTextInput" class="text-[12px] font-bold text-ink">◎ 기타 본인의 몸 상태 중에 특이하거나 알아주었으면 하는 증상이 있다면 추가로 적어주세요.</label>
                <input id="zsFreeTextInput" name="free_text" type="text" oninput="onIntakeHeaderInput()" placeholder="예: 잠을 설친 다음 날이면 꼭 명치가 막히고 왼쪽 편두통이 옵니다 / 특정 약재 알레르기 등..." class="ui-input px-3 py-1.5 text-[12.5px]" />
              </div>

              <!-- COLLAPSIBLE ADVANCED CLINICIAN CPV VECTOR INSPECTOR (Preserves 100% direct 136-CPV manual fine-tuning) -->
              <details class="subtle-box p-3 border border-hairline rounded-lg">
                <summary class="cursor-pointer text-[12px] font-bold text-sys flex flex-wrap items-center justify-between gap-2">
                  <span>[임상가 고급 세부 보정] 문진 응답에서 자동 변환된 136-CPV 표현형 벡터 직접 검수 · 수동 가감 (+0.7~+1.5 / 음성 배제 &minus;0.8)</span>
                  <span id="zsSelectedCountBadge" class="font-mono-num text-[11.5px] text-gut">파생·수동 CPV: 0개</span>
                </summary>
                <div class="space-y-2.5 pt-3">
                  <div id="zsSelectedTray" class="flex flex-wrap items-center gap-1.5 text-[11.5px]"></div>
                  <div class="flex flex-wrap items-center justify-between gap-2">
                    <input id="zsSymptomSearch" type="search" oninput="filterZhengsuSymptomGrid(this.value)" placeholder="136-CPV 임상 표현형 코드·용어 필터 (예: 심하비경, 흉협고만, 소복불인, 치흔설, 장상피화생...)" class="ui-input flex-1 px-3 py-1 text-[12px]" />
                  </div>
                  <div id="zsSymptomDomainsBox" class="grid grid-cols-1 md:grid-cols-2 gap-3 max-h-[320px] overflow-y-auto pr-1"></div>
                </div>
              </details>
            </form>
          </div>
        </div>

        <!-- LIVE INFERENCE OUTPUTS -->
        <div id="zhengsuResultContainer" aria-live="polite" class="space-y-6"></div>

        <!-- TOP 10 MODERN SPECIALIZED CLINICIANS COMPLETE FORMULARY ROSTER -->
        <div class="surface-card mt-6">
          <div class="card-header">
            <div>
              <h2 id="caption-guoyi-roster" class="card-title">수록 현대 전문임상 10인 학술 체계 &amp; 전집 214방 일람 (독자 병기론 + 상한·온병 융합 임상처방 전집)</h2>
              <div class="text-[12px] text-muted">10인의 전문 병기 이론(9종체질·탁독론·당뇨 미형징가·심신자궁 생식조주·부정치암·신병 보신활혈·암독어열·오장상관·류마티스 통락·뇌신경 수어) 전집 214방이 정량 본초·RDKit 분자 구조와 함께 수록되어 있습니다.</div>
            </div>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-guoyi-roster" class="table-wrapper">
            <table class="data-table" id="guoyiRosterTable">
              <thead>
                <tr>
                  <th scope="col">임상가</th>
                  <th scope="col">전문 분과</th>
                  <th scope="col">핵심 병기·학술 체계</th>
                  <th scope="col">주요 적응 질환군</th>
                  <th scope="col">전집 조회</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </section>

      <!-- PANEL 1: UNIVERSAL FORMULATION & 9-DB FEDERATION STUDIO -->
      <section class="panel" id="tab-builder" aria-labelledby="heading-builder">
        <div class="grid grid-cols-1 lg:grid-cols-12 gap-6">
          <div class="lg:col-span-7 space-y-5">
            <div class="surface-card">
              <div class="card-header">
                <div>
                  <h1 id="heading-builder" tabindex="-1" class="card-title panel-focus-heading">경구 처방(890방) · 단일/자율 소재 · 비경구 약침(다중용매 추출 &amp; 비경구 전용 동물성[조직·세포 재생·정제독]) · 14대 DB 통합 설계</h1>
                  <div class="text-[12px] text-muted mt-0.5">경구 복용(상한·사상·온병·전문임상 890방 및 경구 유효 식물·동물성 소재 225종)과 비경구 주사제·약침(식물성 다중용매 추출 + 비경구 전용 동물성 약침[녹용·자하거·PDRN·아텔로콜라겐 조직·세포 재생 분획 &amp; 봉독·사독·오공·히루딘 정제 동물독 펩타이드], 미정제 동물 원약재 주입 원천차단)을 엄격히 경로 분리하여 연산합니다.</div>
                </div>
              </div>
              <div class="card-body space-y-4">
                <!-- Accessible Single-Row Tablist (`tabs` guide) -->
                <div class="mode-tablist" role="tablist" aria-label="처방 및 천연물 입력 모드" id="builderModeTablist">
                  <button type="button" role="tab" class="mode-tab" id="pill-formula" aria-selected="true" tabindex="0" onclick="setBuilderMode('formula')">
                    <div class="font-mono-num text-[10.5px] opacity-75">MODE 01 · 경구</div><div>상한·사상·온병·전문임상 (890종)</div>
                  </button>
                  <button type="button" role="tab" class="mode-tab" id="pill-single_herb" aria-selected="false" tabindex="-1" onclick="setBuilderMode('single_herb')">
                    <div class="font-mono-num text-[10.5px] opacity-75">MODE 02 · 경구</div><div>단일 본초·동물성 (경구 225종)</div>
                  </button>
                  <button type="button" role="tab" class="mode-tab" id="pill-custom_cart" aria-selected="false" tabindex="-1" onclick="setBuilderMode('custom_cart')">
                    <div class="font-mono-num text-[10.5px] opacity-75">MODE 03 · 경구</div><div>자율 배합 · 가감방(g)</div>
                  </button>
                  <button type="button" role="tab" class="mode-tab" id="pill-federation_only" aria-selected="false" tabindex="-1" onclick="setBuilderMode('federation_only')">
                    <div class="font-mono-num text-[10.5px] opacity-75">MODE 04 · 페더레이션</div><div>LOTUS · Tox-Prot · 14대 DB</div>
                  </button>
                  <button type="button" role="tab" class="mode-tab" id="pill-injectable" aria-selected="false" tabindex="-1" onclick="setBuilderMode('injectable')">
                    <div class="font-mono-num text-[10.5px] text-gut font-bold">MODE 05 · 비경구</div><div>약침·주사 (추출 &amp; 동물성·정제독)</div>
                  </button>
                </div>

                <!-- MODE 01: CLASSIC & MODERN FORMULAS (890 Total) -->
                <div id="box-formula" role="tabpanel" aria-labelledby="pill-formula">
                  <div class="space-y-3 pt-1">
                    <div class="grid grid-cols-1 sm:grid-cols-12 gap-2">
                      <div class="sm:col-span-5">
                        <label for="formulaSourceFilter" class="block text-[11.5px] font-semibold text-muted mb-1">원전 · 상한금궤 · 사상 · 온병 · 현대전문임상 분류</label>
                        <select id="formulaSourceFilter" onchange="filterFormulaSelect()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px]">
                          <option value="ALL">전체 수록 처방 (890방)</option>
                          <option value="상한금궤">상한금궤처방 상용 용량 — 273방 전체</option>
                          <option value="계지탕 계보">└ 상한금궤 · 계지탕 계보</option>
                          <option value="건중·황기 계보">└ 상한금궤 · 건중·황기 계보</option>
                          <option value="갈근탕 계보">└ 상한금궤 · 갈근탕 계보</option>
                          <option value="마황·청룡·월비 계보">└ 상한금궤 · 마황·청룡·월비 계보</option>
                          <option value="시호탕 계보">└ 상한금궤 · 시호탕·사역산 계보</option>
                          <option value="사심·황련·황금 계보">└ 상한금궤 · 사심·황련·황금 계보</option>
                          <option value="승기·함흉·대황 계보">└ 상한금궤 · 승기·함흉·대황 계보</option>
                          <option value="오령·저령·영계 이수 계보">└ 상한금궤 · 오령·저령·영계 이수 계보</option>
                          <option value="이중탕 계보">└ 상한금궤 · 이중탕 계보</option>
                          <option value="사역·부자·진무 계보">└ 상한금궤 · 사역·부자·진무 계보</option>
                          <option value="백호·석고·맥문동 계보">└ 상한금궤 · 백호·석고·맥문동 계보</option>
                          <option value="치자시탕 계보">└ 상한금궤 · 치자시탕 계보</option>
                          <option value="반하·귤피·후박 기역 계보">└ 상한금궤 · 반하·귤피·후박 기역 계보</option>
                          <option value="활혈·어혈·부인·잡병 계보">└ 상한금궤 · 활혈·어혈·부인·잡병 계보</option>
                          <option value="동의수세보원">동의수세보원 (東醫壽世保元) — 사상체질 전체 (69방)</option>
                          <option value="동의수세보원·태양인">└ 동의수세보원 · 태양인</option>
                          <option value="동의수세보원·소양인">└ 동의수세보원 · 소양인</option>
                          <option value="동의수세보원·태음인">└ 동의수세보원 · 태음인</option>
                          <option value="동의수세보원·소음인">└ 동의수세보원 · 소음인</option>
                          <option value="온병전수">온병 4대 경전 방제 전수 — 317방 전체</option>
                          <option value="[온병조변">└ 《온병조변》 (오국통 상·중·하초편 전수)</option>
                          <option value="[온역론">└ 《온역론》 (오유성 막원·해후양영 전방)</option>
                          <option value="[상한온역조변">└ 《상한온역조변》 (양율산 치온십오방 전수)</option>
                          <option value="[온열경위">└ 《온열경위·습열병편·역진일득》 전방</option>
                          <option value="현대임상">현대 전문임상 10인 전집 — 214방 전체 (전문병기+상한·온병 융합)</option>
                          <option value="왕기">└ 현대임상 · 왕기 (9종체질·알레르기·남과 전집 24방)</option>
                          <option value="이전규">└ 현대임상 · 이전규 (화탁해독·장상피화생 역전 전집 22방)</option>
                          <option value="여인화">└ 현대임상 · 여인화 (당뇨병·신병 미형징가 전집 22방)</option>
                          <option value="하계성">└ 현대임상 · 하계성 (심-신-자궁 생식내분비 전집 22방)</option>
                          <option value="유가상">└ 현대임상 · 유가상 (부정치암 종양면역 전집 20방)</option>
                          <option value="장대녕">└ 현대임상 · 장대녕 (신장병 보신활혈·설탁 전집 20방)</option>
                          <option value="주중영">└ 현대임상 · 주중영 (암독·어열·자가면역 전집 22방)</option>
                          <option value="등철도">└ 현대임상 · 등철도 (오장상관·심혈관·신경근 전집 20방)</option>
                          <option value="주양춘">└ 현대임상 · 주양춘 (난치 류마티스·동물성 통락 전집 22방)</option>
                          <option value="장학문">└ 현대임상 · 장학문 (뇌혈관·두개신경 수어 전집 20방)</option>
                          <option value="CLASSIC_OTHER">후세방 · 대표 연구약대 (17방)</option>
                        </select>
                      </div>
                      <div class="sm:col-span-7">
                        <label for="formulaSearchInput" class="block text-[11.5px] font-semibold text-muted mb-1">처방명 · 원전용량 · 병증 빠른 검색 <span id="formulaCountBadge" class="font-mono-num text-gut"></span></label>
                        <input type="text" id="formulaSearchInput" oninput="filterFormulaSelect()" placeholder="예: 계지거작약탕, 황기계지오물탕, 오령산, 후박삼물탕, 통맥사역탕, 형방지황탕, 열다한소탕..." class="ui-input w-full px-3 py-1.5 text-[12.5px]"/>
                      </div>
                    </div>
                    <label for="formulaSelect" class="block text-[12.5px] font-semibold text-ink">분석 처방 선택</label>
                    <select id="formulaSelect" size="6" onchange="previewFormulaComposition()" class="ui-input w-full p-2 text-[13px]"></select>
                    <div id="formulaCompPreview" class="subtle-box p-3.5 text-[12.5px]"></div>
                    <div class="flex flex-wrap items-center justify-between gap-2">
                      <button type="button" class="btn-ghost" onclick="loadFormulaIntoCart()">
                        <span class="ms-icon" aria-hidden="true">tune</span><span>이 처방의 약재·g수를 MODE 03 가감방 빌더로 복사해 수정</span>
                      </button>
                      <select id="formulaProc" aria-label="처방 일괄 포제법" class="ui-input px-3 py-1.5 text-[12.5px]">
                        <option value="default">원전 기본 포제 유지</option>
                        <option value="raw">일괄 생용 (Raw — 배당체·장내축 강화)</option>
                        <option value="wine_fried">일괄 주자 (Wine-fried — 혈중 아글리콘 강화)</option>
                        <option value="charred">일괄 초탄 (Charred — 저분자 아글리콘 중심)</option>
                        <option value="fermented">일괄 사전발효 (Fermented — 아글리콘↑ · 대장 프리바이오틱스↓ · LogS/UGT 재포합·균주 정제 조건 비교)</option>
                      </select>
                    </div>
                  </div>
                </div>

                <!-- MODE 02: SINGLE HERB (ORAL ONLY — GI-DEGRADED BIOLOGICS AUTOMATICALLY EXCLUDED) -->
                <div id="box-single_herb" role="tabpanel" aria-labelledby="pill-single_herb" hidden="until-found">
                  <div class="space-y-3 pt-1">
                    <input type="text" id="singleHerbFilter" aria-label="단일 본초 검색" placeholder="경구 유효 본초·동물성 천연물 225종 검색 (주사전용 펩타이드·PDRN 제외 · 예: 택사, 복령, 시호, 수질분말, 자하거, TUDCA...)" oninput="filterSingleHerbSelect()" class="ui-input w-full px-3 py-2 text-[13px]"/>
                    <select id="singleHerbSelect" aria-label="단일 본초 목록" size="7" class="ui-input w-full p-2 text-[13px]"></select>
                    <div class="grid grid-cols-2 gap-3">
                      <div>
                        <label for="singleHerbGrams" class="block text-[12px] font-semibold mb-1">투여 용량 (g)</label>
                        <input type="number" id="singleHerbGrams" value="12" min="1" max="60" class="ui-input w-full px-3 py-1.5 font-mono-num"/>
                      </div>
                      <div>
                        <label for="singleHerbProc" class="block text-[12px] font-semibold mb-1">포제법 (Processing)</label>
                        <select id="singleHerbProc" class="ui-input w-full px-3 py-1.5">
                          <option value="raw">생용 (Raw)</option>
                          <option value="wine_fried">주자 (Wine-fried)</option>
                          <option value="charred">초탄 (Charred)</option>
                          <option value="fermented">사전발효 (Fermented)</option>
                        </select>
                      </div>
                    </div>
                  </div>
                </div>

                <!-- MODE 03: CUSTOM GRAM CART -->
                <div id="box-custom_cart" role="tabpanel" aria-labelledby="pill-custom_cart" hidden="until-found">
                  <div class="space-y-3 pt-1">
                    <div class="flex gap-2">
                      <select id="catFilter" aria-label="본초군 분류 필터" onchange="renderHerbCatalogGrid()" class="ui-input px-3 py-1.5 text-[12.5px]">
                        <option value="ALL">전체 경구 유효 소재군 (225종 · 주사전용 생물의약 제외)</option>
                        <option value="청열약(항염)">청열약(항염)</option>
                        <option value="보익약(면역·대사)">보익약(면역·대사)</option>
                        <option value="해표·화해약">해표·화해약</option>
                        <option value="위장·이습·사하약">위장·이습·사하약</option>
                        <option value="활혈·대사·신경">활혈·대사·신경</option>
                        <option value="경구전용·동물성">경구전용 · 동물성 천연물 (수질·오공·전갈·자하거 등)</option>
                        <option value="경구·주사겸용">경구·주사 겸용 · 정제 담즙산 (TUDCA)</option>
                      </select>
                      <input type="text" id="cartSearchInput" aria-label="배합 본초 검색" placeholder="본초명·학명 검색..." oninput="renderHerbCatalogGrid()" class="ui-input flex-1 px-3 py-1.5 text-[12.5px]"/>
                    </div>
                    <div id="herbCatalogGrid" class="subtle-box grid grid-cols-2 sm:grid-cols-3 gap-2 max-h-[250px] overflow-y-auto p-2"></div>
                    <div class="text-[12.5px] font-semibold pt-1">처방 배합 구성표 (개별 g수 및 포제 지정)</div>
                    <div id="cartContainer" class="space-y-1.5"></div>

                    <!-- PERSONAL KMD CLINIC PRESET SAVE / LOAD / SHARE PANEL -->
                    <div class="subtle-box p-3.5 space-y-2.5 mt-3">
                      <div class="flex flex-wrap items-center justify-between gap-2">
                        <div class="text-[12.5px] font-bold text-ink">개인 맞춤 처방 프리셋 라이브러리 (원내 저장 · JSON 공유)</div>
                        <div class="flex flex-wrap gap-1.5">
                          <a href="/api/kmd-presets/export" download class="btn-ghost px-2.5 py-1 text-[11.5px]">JSON 백업 저장</a>
                          <label class="btn-ghost px-2.5 py-1 text-[11.5px] cursor-pointer">
                            <span>JSON 가져오기</span>
                            <input type="file" id="kmdPresetImportInput" accept=".json" class="hidden" onchange="importKmdPresetFile(this)" />
                          </label>
                        </div>
                      </div>
                      <div class="grid grid-cols-1 sm:grid-cols-12 gap-2">
                        <div class="sm:col-span-5">
                          <label for="kmdPresetTitle" class="block text-[11px] font-semibold text-muted mb-0.5">맞춤 처방명</label>
                          <input id="kmdPresetTitle" type="text" placeholder="예: 원내 부종 가감방 (오령산+황기12)" class="ui-input w-full px-2.5 py-1 text-[12px]" />
                        </div>
                        <div class="sm:col-span-5">
                          <label for="kmdPresetNote" class="block text-[11px] font-semibold text-muted mb-0.5">적응증 · 임상 메모</label>
                          <input id="kmdPresetNote" type="text" placeholder="예: 소변불리 · 하지부종 맞춤 설계" class="ui-input w-full px-2.5 py-1 text-[12px]" />
                        </div>
                        <div class="sm:col-span-2 flex items-end">
                          <button type="button" onclick="saveCurrentCartAsPreset()" class="btn-obsidian w-full justify-center py-1 text-[12px]">프리셋 저장</button>
                        </div>
                      </div>
                      <div id="kmdPresetListBox" class="space-y-1.5 max-h-[165px] overflow-y-auto"></div>
                    </div>
                  </div>
                </div>

                <!-- MODE 04: LIVE 14-DB FEDERATION -->
                <div id="box-federation_only" role="tabpanel" aria-labelledby="pill-federation_only" hidden="until-found">
                  <div class="subtle-box p-3 text-[12.5px] text-muted">
                    아래 실시간 페더레이션 검색창에서 식물 학명(<code>LOTUS / KNApSAcK</code>), 단일 천연물(<code>PubChem / ChEMBL</code>), 또는 동물 베놈 펩타이드(<code>UniProt Tox-Prot / VenomKB / DBAASP</code>)를 조회하여 4대 축 · 10단계 파이프라인으로 분석합니다.
                  </div>
                </div>

                <!-- MODE 05: PARENTERAL / INJECTABLE & PHARMACOPUNCTURE EXTRACTION & BIOLOGICS STUDIO -->
                <div id="box-injectable" role="tabpanel" aria-labelledby="pill-injectable" hidden="until-found">
                  <div class="space-y-3.5 pt-1">
                    <div class="audit-banner p-3 rounded-md text-[12px] leading-relaxed">
                      <b>비경구(주사제 · 약침) 전용 다중용매 추출 열역학 &amp; 동물성(조직·세포 재생 분획 &amp; 정제 동물독[베놈]) 안전성 엔진</b>: 주사제에서는 경구 탕제 처방 및 미정제 동물성 원약재(조수질·오공·전갈·아교 등 이종 거대단백 아나필락시스 위험군)를 원천 차단하고, <b>식물성 본초 다중용매 추출액</b>과 <b>비경구 전용 동물성 제제(동물 조직·세포 재생 분획[<code>녹용&lt;10kDa · 자하거&lt;5kDa · PDRN · 아텔로콜라겐</code>] 및 정제 동물독 펩타이드[<code>봉독 · 사독 · 오공Nav1.7 · 히루딘</code>])</b>만 경로 분리하여 연산합니다.
                    </div>

                    <!-- Quick Representative Single/Multi-Herb & Animal/Venom Pharmacopuncture Presets -->
                    <div class="space-y-1.5">
                      <div class="text-[11.5px] font-semibold text-muted">빠른 예시 적재 (식물 다중용매 추출 &amp; 비경구 전용 동물성 약침 비교용)</div>
                      <div class="flex flex-wrap gap-1.5">
                        <button type="button" class="preset-chip" onclick="applyInjPreset('distill_neuro')">계지+백작약 (수증기 증류 약침)</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('water_etoh_antiinf')">황금+황련+황백+치자 (수침법 80% EtOH 정제)</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('scco2_vascular')">단삼+천궁+강황 (초임계 CO₂+EtOH)</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('single_paeonia_etoh70')">백작약 단독 (70% 에탄올 추출 · Paeoniflorin/Albiflorin)</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('velvet_antler_10kda')">녹용 10kDa 한외여과 매트리킨 약침 [MatrisomeDB]</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('sweet_bee_venom')">정제봉독(스위트비베놈·PLA2제거) 경혈약침 [Tox-Prot/DBAASP]</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('purified_snake_venom')">정제사독(살모사·코브라 무출혈 분획) 약침 [Tox-Prot]</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('pdrn_placenta_regen')">PDRN + 자하거(&lt;5kDa) + 아텔로콜라겐 조직재생 약침</button>
                        <button type="button" class="preset-chip" onclick="applyInjPreset('saponin_buoh_iv')">인삼+황기 (n-부탄올 사포닌 · IV 용혈 감사)</button>
                      </div>
                    </div>

                    <!-- Step 1: Single or Multi-Herb / Purified Animal Biologic Selection for Injectable -->
                    <fieldset class="subtle-box p-3.5 m-0 space-y-2.5">
                      <legend class="text-[12.5px] font-bold text-ink px-1">1. 비경구 원료 선택 (식물성 추출 본초 &amp; 비경구 전용 동물성[조직·세포 재생 &amp; 정제 동물독] 분획 · 경구전용 미정제 동물약재 자동 배제)</legend>
                      <search class="flex gap-2">
                        <label for="injCatFilter" class="sr-only">주사 원료 분류 필터</label>
                        <select id="injCatFilter" onchange="renderInjHerbGrid()" class="ui-input px-2.5 py-1.5 text-[12.5px]">
                          <option value="ALL">비경구 적격 전체 소재 (비경구 전용 동물성 제제 + 식물본초)</option>
                          <option value="주사전용·동물성">주사전용 · 동물성 약침 전체 (조직·세포 재생 + 정제 동물독)</option>
                          <option value="주사전용·동물성조직세포">└ 동물성 조직·세포·ECM 재생 (녹용10kDa·자하거&lt;5kDa·PDRN·아텔로콜라겐)</option>
                          <option value="주사전용·동물성정제베놈">└ 동물성 정제 동물독[베놈] 펩타이드 (정제봉독·아파민·정제사독·오공Nav1.7·히루딘)</option>
                          <option value="경구·주사겸용">경구·주사 겸용 · 정제 동물성 담즙산 (웅담·우황 TUDCA)</option>
                          <option value="청열약(항염)">식물성 · 청열약(항염)</option>
                          <option value="보익약(면역·대사)">식물성 · 보익약(면역·대사)</option>
                          <option value="해표·화해약">식물성 · 해표·화해약</option>
                          <option value="위장·이습·사하약">식물성 · 위장·이습·사하약</option>
                          <option value="활혈·대사·신경">식물성 · 활혈·대사·신경</option>
                        </select>
                        <label for="injHerbSearch" class="sr-only">주사 원료 검색</label>
                        <input type="search" id="injHerbSearch" autocorrect="off" autocapitalize="none" spellcheck="false" placeholder="비경구 원료 검색 (예: 녹용10kDa, 정제봉독, 정제사독, 아텔로콜라겐, PDRN, 자하거, 백작약, 단삼...)" oninput="renderInjHerbGrid()" class="ui-input flex-1 px-3 py-1.5 text-[12.5px]"/>
                      </search>
                      <div id="injHerbCatalogGrid" class="surface-card grid grid-cols-2 sm:grid-cols-3 gap-2 max-h-[205px] overflow-y-auto p-2"></div>
                      <div class="flex items-center justify-between pt-1">
                        <span class="text-[12px] font-semibold text-ink">투입 원료 본초 목록 (<span id="injHerbCountBadge" class="font-mono-num text-gut">0</span>종 선택됨)</span>
                        <button type="button" class="btn-ghost px-2 py-0.5 text-[11px]" onclick="INJ_CART=[]; renderInjCart(); refreshParenteralPreview();">목록 비우기</button>
                      </div>
                      <div id="injCartContainer" class="space-y-1.5"></div>
                    </fieldset>

                    <!-- Step 2: Multi-Solvent Extraction Method, Ethanol %, Parenteral Sub-Route & Sterile Vehicle -->
                    <fieldset class="subtle-box p-3.5 m-0 space-y-3">
                      <legend class="text-[12.5px] font-bold text-ink px-1">2. 추출 방식(증류 · 에탄올 농도별 · 특수용매) 및 비경구 투여 경로 설정</legend>
                      <div class="grid grid-cols-1 sm:grid-cols-12 gap-3">
                        <div class="sm:col-span-7">
                          <label for="injExtractMethod" class="block text-[12px] font-semibold text-ink mb-1">추출 공정 및 용매 시스템</label>
                          <select id="injExtractMethod" name="extraction_method" onchange="onInjExtractMethodChange()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px] font-semibold">
                            <option value="water_alcohol_precip" selected>수추출 알코올 침전법 (수침법: 열수 → 80% EtOH 다당류 침전 정제)</option>
                            <option value="steam_distillation">수증기 증류 추출 (증류 약침 · 100°C 휘발성 정유·테르펜 전용)</option>
                            <option value="water_ultrafiltered">열수 추출 + 10 kDa 한외여과 (수용성 배당체·유기산 제균여과)</option>
                            <option value="ethanol_gradient">에탄올 농도별 맞춤 추출 (5% ~ 99% EtOH 연속 열역학 조절)</option>
                            <option value="supercritical_co2">초임계 CO₂ 추출 (SC-CO₂ · 40°C 무잔류용매 지용성 정유·락톤)</option>
                            <option value="supercritical_co2_etoh">초임계 CO₂ + 10% 에탄올 공용매 (그린 저온 정유+플라본 동시추출)</option>
                            <option value="ethyl_acetate">아세트산에틸 선택 분획 (중극성 아글리콘·페놀산 선택 농축)</option>
                            <option value="n_butanol">n-부탄올 분획 (진세노사이드·작약·이리도이드 양친매성 배당체 농축)</option>
                            <option value="nades_choline_lactic">천연 공융용매 추출 (NaDES: 염화콜린-젖산 1:2 그린 수소결합 용매)</option>
                            <option value="pg_peg_micellar">주사용 공용매·포접 가용화 추출 (HP-β-CD / Poloxamer 난용성 가용화)</option>
                          </select>
                        </div>
                        <div class="sm:col-span-5">
                          <label for="injSubRoute" class="block text-[12px] font-semibold text-ink mb-1">주사 · 약침 투여 부위 (경로)</label>
                          <select id="injSubRoute" name="parenteral_subtype" onchange="refreshParenteralPreview()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px] font-semibold">
                            <option value="acupoint_pharmacopuncture" selected>경혈·근막 약침 (F_sys=84% · 국소 신경면역 데포 최대)</option>
                            <option value="intramuscular_sc">근육·피하 주사 IM/SC (F_sys=88% · 서방 혈중 흡수)</option>
                            <option value="intravenous">정맥 주사 IV (F_sys=100% · 용혈·MRGPRX2 최고 엄격 기준)</option>
                            <option value="intra_articular_local">관절강·국소 병소 주사 (F_sys=62% · 활막·병소 집중)</option>
                          </select>
                        </div>
                      </div>

                      <!-- Conditional Continuous Ethanol Concentration Control (5..99%) -->
                      <div id="injEthanolSliderBox" class="surface-card p-3 space-y-2" hidden>
                        <div class="flex flex-wrap items-center justify-between gap-2">
                          <label for="injEthanolPct" class="text-[12px] font-semibold text-ink">
                            에탄올 추출 부피 농도 (<span id="injEthanolPctLabel" class="font-mono-num text-gut font-bold">70%</span> v/v EtOH)
                          </label>
                          <div class="flex gap-1">
                            <button type="button" class="btn-ghost px-2 py-0.5 text-[11px]" onclick="setInjEthanolPct(30)">30% (배당체·알칼로이드)</button>
                            <button type="button" class="btn-ghost px-2 py-0.5 text-[11px]" onclick="setInjEthanolPct(50)">50% (균형)</button>
                            <button type="button" class="btn-ghost px-2 py-0.5 text-[11px]" onclick="setInjEthanolPct(70)">70% (사포닌·플라본 표준)</button>
                            <button type="button" class="btn-ghost px-2 py-0.5 text-[11px]" onclick="setInjEthanolPct(95)">95% (고지용성·무다당)</button>
                          </div>
                        </div>
                        <input type="range" id="injEthanolPct" min="5" max="99" step="5" value="70" oninput="document.getElementById('injEthanolPctLabel').textContent=this.value+'%'; refreshParenteralPreview();" class="w-full accent-[#0F766E]"/>
                      </div>

                      <div class="grid grid-cols-1 sm:grid-cols-12 gap-3">
                        <div class="sm:col-span-8">
                          <label for="injVehicle" class="block text-[12px] font-semibold text-ink mb-1">최종 주사 재용해 부형액 &amp; 0.22 &mu;m 제균여과 매질</label>
                          <select id="injVehicle" name="vehicle" onchange="refreshParenteralPreview()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px]">
                            <option value="saline_wfi" selected>멸균 등장 생리식염수 / 주사용수 (0.9% NaCl WFI · 무계면활성제)</option>
                            <option value="cosolvent_micellar">주사용 포접·공용매 가용화액 (HP-β-CD / Poloxamer-188 등삼투 가용화)</option>
                          </select>
                        </div>
                        <div class="sm:col-span-4">
                          <label for="injVolumeMl" class="block text-[12px] font-semibold text-ink mb-1">1회 주사 투여량 (mL)</label>
                          <input type="number" id="injVolumeMl" value="1.0" min="0.1" max="50" step="0.5" onchange="refreshParenteralPreview()" class="ui-input w-full px-2.5 py-1.5 text-[12.5px] font-mono-num"/>
                        </div>
                      </div>
                    </fieldset>

                    <!-- Live FastSolv/HSP Extraction Yield & MRGPRX2/Hemolysis Safety Preview -->
                    <div id="injLivePreviewBox" class="surface-card p-3.5 text-[12px] space-y-2" aria-live="polite">
                      <div class="text-muted">원료 본초와 추출 방식을 선택하면 실시간 추출 분획 수율 및 비경구 안전성 예측이 표시됩니다.</div>
                    </div>
                  </div>
                </div>

                <!-- UNIVERSAL ADDON: LIVE 14-DB FEDERATION (LOTUS + KNAPSACK + PUBCHEM/CHEMBL + UNIPROT TOX-PROT) -->
                <div class="subtle-box p-3.5 space-y-2.5">
                  <div class="flex items-center justify-between gap-2">
                    <span class="text-[12.5px] font-semibold text-ink">외부 14대 DB 실시간 페더레이션 조회 (LOTUS · KNApSAcK · PubChem · UniProt Tox-Prot 베놈)</span>
                    <span class="font-mono-num text-[11px] text-gut">InChIKey-14 &amp; UniProt Unified</span>
                  </div>
                  <div class="grid grid-cols-1 sm:grid-cols-3 gap-2">
                    <div class="flex gap-1.5">
                      <input type="text" id="lotusTaxonQuery" aria-label="LOTUS 식물 학명 검색" placeholder="식물 학명 (예: Theobroma cacao)" class="ui-input flex-1 px-2.5 py-1.5 text-[12px]"/>
                      <button type="button" class="btn-ghost text-[11.5px]" onclick="queryLotusSpecies()">LOTUS 조회</button>
                    </div>
                    <div class="flex gap-1.5">
                      <input type="text" id="pubchemQuery" aria-label="PubChem 단일 성분 검색" placeholder="성분명/SMILES (예: Resveratrol)" class="ui-input flex-1 px-2.5 py-1.5 text-[12px]"/>
                      <button type="button" class="btn-ghost text-[11.5px]" onclick="searchAndAddPubChem()">성분 추가</button>
                    </div>
                    <div class="flex gap-1.5">
                      <input type="text" id="toxprotQuery" aria-label="UniProt Tox-Prot 동물 베놈 펩타이드 검색" placeholder="베놈/펩타이드 (예: Apis mellifera, Scolopendra)" class="ui-input flex-1 px-2.5 py-1.5 text-[12px]"/>
                      <button type="button" class="btn-ghost text-[11.5px]" onclick="queryToxProtLive()">Tox-Prot</button>
                    </div>
                  </div>
                  <div id="lotusPreviewBox" class="text-[12px] text-muted" aria-live="polite"></div>
                  <div id="customCompList" class="space-y-1 text-[12px]"></div>
                </div>

                <div class="grid grid-cols-2 gap-3 pt-1">
                  <div>
                    <label for="customSlugInput" class="block text-[11.5px] text-muted font-semibold mb-1">분석 식별자 (Slug, 선택)</label>
                    <input type="text" id="customSlugInput" placeholder="자동 생성" class="ui-input w-full px-3 py-1.5 text-[12.5px] font-mono-num"/>
                  </div>
                  <div>
                    <label for="nPermsInput" class="block text-[11.5px] text-muted font-semibold mb-1">STRING 차수보존 순열 수</label>
                    <input type="number" id="nPermsInput" value="800" min="200" max="3000" class="ui-input w-full px-3 py-1.5 text-[12.5px] font-mono-num"/>
                  </div>
                </div>

                <details class="text-[12.5px] text-muted">
                  <summary class="cursor-pointer font-semibold text-ink">실험 오믹스 데이터셋 직접 업로드 (.csv / .h5ad — 선택)</summary>
                  <div class="grid grid-cols-1 sm:grid-cols-2 gap-2 pt-2">
                    <div><label for="scrnaUpload">scRNA/Bulk (Stage 6):</label> <input type="file" id="scrnaUpload" accept=".csv,.h5ad" class="text-[11.5px]"/></div>
                    <div><label for="visiumUpload">10x Visium (Stage 7):</label> <input type="file" id="visiumUpload" accept=".csv,.h5ad" class="text-[11.5px]"/></div>
                  </div>
                </details>

                <button type="button" class="btn-obsidian w-full justify-center py-2.5 text-[13.5px]" onclick="submitBuilderJob()">
                  <span class="ms-icon" aria-hidden="true">play_arrow</span><span>4대 축 · 10단계 통합 분석 및 학술 튜토리얼 생성 실행</span>
                </button>
              </div>
            </div>
          </div>

          <!-- RIGHT COLUMN: LIVE WORKER MONITOR & 9-DB REGISTRY ARCHITECTURE -->
          <div class="lg:col-span-5 space-y-5">
            <div class="surface-card">
              <div class="card-header">
                <h2 class="card-title">비동기 파이프라인 모니터 (Stage 0 &rarr; Stage 10)</h2>
                <span id="jobBadge" class="font-mono-num text-[11px] text-muted">IDLE</span>
              </div>
              <div class="card-body space-y-3">
                <div id="jobStatusCard" class="text-[12.5px] text-muted" aria-live="polite">처방 또는 식물 학명을 선택하고 실행하면 실시간 로그가 출력됩니다.</div>
                <div class="w-full h-1.5 subtle-box rounded-full overflow-hidden">
                  <div id="jobProgressBar" class="h-full transition-all duration-300" style="width:0%; background: var(--accent-primary);"></div>
                </div>
                <pre id="jobLogBox" class="font-mono-num text-[11.5px] bg-[#0D0F12] text-[#D1D5DB] p-3.5 rounded-md h-[210px] overflow-y-auto m-0">Ready.</pre>
              </div>
            </div>

            <div class="surface-card">
              <div class="card-header">
                <h2 id="caption-db-registry" class="card-title">14대 천연물 · 비경구 전용 동물성(조직·세포 재생 &amp; 정제 동물독) DB 연동 아키텍처</h2>
                <span class="font-mono-num text-[11px] text-gut">Oral / Parenteral Route-Separated</span>
              </div>
              <div tabindex="0" role="region" aria-labelledby="caption-db-registry" class="table-wrapper" style="max-block-size: 310px;">
                <table class="data-table" id="dbRegistryTable">
                  <thead><tr><th scope="col">DB</th><th scope="col">연동 방식</th><th scope="col">결합 키 &amp; 역할</th></tr></thead>
                  <tbody></tbody>
                </table>
              </div>
            </div>
          </div>
        </div>
      </section>

      <!-- PANEL 2: QUAD-AXIS EXECUTIVE OVERVIEW -->
      <section class="panel active" id="tab-overview" aria-labelledby="activeReportTitle">
        <div class="surface-card mb-6">
          <div class="px-6 py-4 border-b border-hairline flex flex-wrap items-baseline justify-between gap-2">
            <div>
              <div class="font-mono-num text-[11px] uppercase tracking-wider text-muted">Quad-Axis Translational Summary</div>
              <h1 id="activeReportTitle" tabindex="-1" class="panel-focus-heading font-display text-[20px] font-bold text-ink m-0 mt-0.5">—</h1>
            </div>
            <div id="activeReportIndication" class="text-[12.5px] text-muted"></div>
          </div>
          <div id="kpiStrip" class="grid grid-cols-2 sm:grid-cols-5 divide-y sm:divide-y-0 sm:divide-x border-hairline"></div>
          <div id="parenteralOverviewBanner" class="px-6 py-3.5 border-t border-hairline audit-banner text-[12.5px] leading-relaxed" hidden></div>
        </div>

        <div class="surface-card mb-6">
          <div class="card-header">
            <h2 id="caption-audit-cmp" class="card-title">Standard vs. Strict (--strict 실험근거 전용) 10단계 강건성 비교 감사</h2>
            <span class="font-mono-num text-[11.5px] text-muted">Sensitivity &amp; Non-Circularity Audit</span>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-audit-cmp" class="table-wrapper">
            <table class="data-table" id="auditCompareTbl">
              <thead><tr><th scope="col">검증 단계 및 지표</th><th scope="col">Standard 모드</th><th scope="col">Strict 모드 (실험근거 전용)</th><th scope="col">과학적 판정 및 의미</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>

        <div class="grid grid-cols-1 lg:grid-cols-2 gap-6">
          <div class="surface-card">
            <div class="card-header"><h2 id="caption-l4-hubs" class="card-title">L4 숙주 표적 유전자 양익 수렴도 (Top Host Hubs)</h2></div>
            <div tabindex="0" role="region" aria-labelledby="caption-l4-hubs" class="table-wrapper" style="max-block-size: 390px;">
              <table class="data-table" id="l4Table">
                <thead><tr><th scope="col">Gene</th><th scope="col">Role</th><th scope="col">P_sys</th><th scope="col">P_gut</th><th scope="col">Harmonic</th><th scope="col">Concordance</th></tr></thead>
                <tbody></tbody>
              </table>
            </div>
          </div>
          <div class="surface-card">
            <div class="card-header"><h2 id="caption-l5-kegg" class="card-title">L5 공표적 KEGG 신호전달 경로 (BH-FDR &amp; PCSI)</h2></div>
            <div tabindex="0" role="region" aria-labelledby="caption-l5-kegg" class="table-wrapper" style="max-block-size: 390px;">
              <table class="data-table" id="l5Table">
                <thead><tr><th scope="col">KEGG ID</th><th scope="col">Pathway</th><th scope="col">Sys</th><th scope="col">Gut</th><th scope="col">Hub</th><th scope="col">PCSI</th><th scope="col">FDR</th></tr></thead>
                <tbody></tbody>
              </table>
            </div>
          </div>
        </div>
      </section>

      <!-- PANEL 3: CYTOSCAPE STUDIO -->
      <section class="panel" id="tab-cytoscape" aria-labelledby="heading-cytoscape">
        <div class="surface-card">
          <div class="card-header">
            <div>
              <h1 id="heading-cytoscape" tabindex="-1" class="card-title panel-focus-heading">Cytoscape.js 인터랙티브 스튜디오 &amp; 로컬 Cytoscape Desktop (v3.10.3) 직결</h1>
              <div class="text-[12px] text-muted">실선 화살표(&rarr;) 활성 · 점선 T-bar(&#9508;) 억제 · 중심성 크기 스케일링 · 300 DPI PNG 추출</div>
            </div>
            <button type="button" class="btn-obsidian" onclick="pushCurrentToCytoscapeDesktop()">
              <span class="ms-icon" aria-hidden="true">open_in_new</span><span>데스크톱 Cytoscape v3.10.3 앱으로 스타일 전송</span>
            </button>
          </div>
          <iframe id="cytoStudioIframe" title="Cytoscape.js 인터랙티브 네트워크 스튜디오" class="studio-frame" style="height:760px;"></iframe>
        </div>
      </section>

      <!-- PANEL 4: SANKEY -->
      <section class="panel" id="tab-sankey" aria-labelledby="heading-sankey">
        <div class="surface-card">
          <div class="card-header">
            <h1 id="heading-sankey" tabindex="-1" class="card-title panel-focus-heading">5단계 Alluvial / Sankey 기전 리본 다이어그램 (본초 &rarr; 흡수/비흡수 성분 &rarr; 미생물·대사체 &rarr; 수렴 표적 &rarr; KEGG)</h1>
          </div>
          <iframe id="sankeyIframe" title="5단계 Alluvial 기전 흐름도" class="studio-frame"></iframe>
        </div>
      </section>

      <!-- PANEL 5: KEGG BUBBLE & OFFICIAL MAP -->
      <section class="panel" id="tab-kegg" aria-labelledby="heading-kegg">
        <div class="surface-card mb-6">
          <div class="card-header"><h1 id="heading-kegg" tabindex="-1" class="card-title panel-focus-heading">논문용 KEGG Gene-Ratio Enrichment Bubble Plot &amp; 양익 기여도 분할 차트</h1></div>
          <div class="card-body"><img id="imgKeggPub" class="w-full rounded border border-hairline bg-white" alt="KEGG Publication Plot"/></div>
        </div>
        <div class="surface-card">
          <div class="card-header"><h2 class="card-title">공식 KEGG 신호전달 경로도(Official KEGG Map) 양익 컬러 오버레이</h2></div>
          <iframe id="keggMapIframe" title="공식 KEGG 신호전달 경로도 컬러 오버레이" class="studio-frame"></iframe>
        </div>
      </section>

      <!-- PANEL 6: STRING PPI & STAGE 6-7 OMICS -->
      <section class="panel" id="tab-string" aria-labelledby="heading-string">
        <div class="surface-card mb-6">
          <div class="card-header"><h1 id="heading-string" tabindex="-1" class="card-title panel-focus-heading">Stage 5 — 실시간 인간 STRING v12.0 모듈 클러스터 PPI · 중심성 롤리팝 · Menche s_AB 밀도</h1></div>
          <div class="card-body"><img id="imgStringPub" class="w-full rounded border border-hairline bg-white" alt="STRING PPI"/></div>
        </div>
        <div class="grid grid-cols-1 lg:grid-cols-12 gap-6">
          <div class="lg:col-span-5 surface-card">
            <div class="card-header"><h2 class="card-title">다중 근거 &amp; PPI 중심성 히트맵</h2></div>
            <div class="card-body"><img id="imgHeatmapPub" class="w-full rounded border border-hairline bg-white" alt="Heatmap"/></div>
          </div>
          <div class="lg:col-span-7 space-y-6">
            <div class="surface-card">
              <div class="card-header"><h2 class="card-title">Stage 6 — Pseudobulk 2&times;2 요인 설계 (ANOVA &amp; Excess over Bliss)</h2></div>
              <div class="card-body"><img id="imgStage6" class="w-full rounded border border-hairline bg-white" alt="Stage 6"/></div>
            </div>
            <div class="surface-card">
              <div class="card-header"><h2 class="card-title">Stage 7 — 10x Visium 경계면 홉 구배 &amp; 4-분할 비순환 NNLS 블록 부트스트랩</h2></div>
              <div class="card-body space-y-3">
                <img id="imgStage7a" class="w-full rounded border border-hairline bg-white" alt="Stage 7A"/>
                <img id="imgStage7b" class="w-full rounded border border-hairline bg-white" alt="Stage 7B"/>
              </div>
            </div>
          </div>
        </div>
      </section>

      <!-- PANEL 7: QUAD-AXIS STAGE 8 & STAGE 9 -->
      <section class="panel" id="tab-quad" aria-labelledby="heading-quad">
        <div class="surface-card mb-6">
          <div class="card-header">
            <h1 id="heading-quad" tabindex="-1" class="card-title panel-focus-heading">Axis III (Stage 8) — 6대 장기 귀경 트로피즘(구획 분리 · 무작위 처방 영가설 보정) · 방제 약동학 상수작용(PK) · ADMET 안전성</h1>
          </div>
          <div class="card-body"><img id="imgStage8" class="w-full rounded border border-hairline bg-white" alt="Stage 8 Organ Tropism and PK"/></div>
        </div>
        <div class="surface-card mb-6">
          <div class="card-header">
            <h2 class="card-title">Axis IV (Stage 9) — Quad-Axis 8대 질환 전사체 역전 연결성(Q-TRS) 및 무작위 처방 영가설 특이도(Z_spec) 포지셔닝</h2>
          </div>
          <div class="card-body"><img id="imgStage9" class="w-full rounded border border-hairline bg-white" alt="Stage 9 Quad-Axis Disease Transcriptome Reversal"/></div>
        </div>
        <div class="grid grid-cols-1 lg:grid-cols-2 gap-6">
          <div class="surface-card">
            <div class="card-header"><h2 id="caption-s9-trs" class="card-title">Stage 9 질환별 전사체 역전 · 영가설 특이도 통계표</h2></div>
            <div tabindex="0" role="region" aria-labelledby="caption-s9-trs" class="table-wrapper" style="max-block-size: 340px;">
              <table class="data-table" id="s9Table"><thead><tr><th scope="col">질환 코호트</th><th scope="col">보정 역전점수(TRS)</th><th scope="col">Z_spec</th><th scope="col">Dual FDR</th><th scope="col">역전 유전자</th></tr></thead><tbody></tbody></table>
            </div>
          </div>
          <div class="surface-card">
            <div class="card-header"><h2 id="caption-s8-admet" class="card-title">Stage 8 성분별 ADMET · Brenk · hERG · BBB 안전성 감사</h2></div>
            <div tabindex="0" role="region" aria-labelledby="caption-s8-admet" class="table-wrapper" style="max-block-size: 340px;">
              <table class="data-table" id="s8Table"><thead><tr><th scope="col">성분명</th><th scope="col">MW</th><th scope="col">WLOGP</th><th scope="col">Brenk</th><th scope="col">hERG</th><th scope="col">BBB</th><th scope="col">판정</th></tr></thead><tbody></tbody></table>
            </div>
          </div>
        </div>

        <div class="surface-card mt-6">
          <div class="card-header flex-wrap gap-2">
            <div>
              <h2 id="caption-s9-organoid" class="card-title">Stage 9B — 인간 환자/건강인 유래 오르가노이드 &amp; 점막 생검 전사체 생데이터(GEO / SRA / GSA) 실증 근거 매칭</h2>
              <div class="text-[12px] text-muted">현재 분석 처방·소재의 본초·활성 성분·대사체 및 숙주 표적 유전자 방향이 공개된 인간 오르가노이드·점막 전사체 생데이터(<code>HOTCS</code>)와 정합되는 실증 연구 목록입니다.</div>
            </div>
            <div class="flex gap-2">
              <button type="button" class="btn-ghost text-[12px]" onclick="openOrganoidCorpusModal()">전체 생데이터 탐색</button>
              <button type="button" class="btn-obsidian text-[12px]" onclick="triggerOrganoidRadarRefresh()">정기 생데이터 갱신</button>
            </div>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-s9-organoid" class="table-wrapper" style="max-block-size: 360px;">
            <table class="data-table" id="s9OrganoidTable">
              <thead>
                <tr>
                  <th scope="col">생데이터 번호</th>
                  <th scope="col">인간 모델 · 기증자 유래</th>
                  <th scope="col">검증 한약 · 천연물 · 대사체</th>
                  <th scope="col">정합 본초/유전자 (HOTCS)</th>
                  <th scope="col">핵심 전사체 실증 결과 &amp; 해석 경계</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </section>

      <!-- PANEL 7B: QUAD-AXIS 3D POCKET VIEWER (STAGE 2/3) & STAGE 11 DERIVATIVE STUDIO -->
      <section class="panel" id="tab-bionemo" aria-labelledby="heading-bionemo-main">
        <!-- 1. Runtime & API Key Configuration Card -->
        <div class="surface-card mb-6">
          <div class="card-header">
            <div>
              <h1 id="heading-bionemo-main" tabindex="-1" class="card-title panel-focus-heading">Quad-Axis 3D 결합 포켓 스튜디오 (Stage 2·3) &amp; Stage 11 반합성 신약 유도화 엔진</h1>
              <div class="text-[12px] text-muted">8 GB RAM · 내장 그래픽 PC에서도 로컬 6-Thread RDKit 3D 물리화학 엔진을 기본 가동하며, 클라우드 공접힘 API(<code>Boltz-2</code> · <code>OpenFold3</code> · <code>Evo 2</code> · <code>MolMIM</code>) 하이브리드 연동을 지원합니다.</div>
            </div>
            <div id="bionemoRuntimeBadge" role="status" class="font-mono-num text-[11.5px] px-3 py-1.5 rounded-md subtle-box font-semibold">
              런타임 상태 확인 중...
            </div>
          </div>
          <div class="card-body">
            <form id="bionemoAuthForm" action="/api/bionemo/config" method="POST" aria-labelledby="heading-bionemo-auth" class="grid grid-cols-1 lg:grid-cols-12 gap-4 items-end">
              <div class="lg:col-span-6 flex flex-col gap-1">
                <label for="bionemoApiKeyInput" id="heading-bionemo-auth" class="text-[12px] font-semibold text-ink">
                  NVIDIA Build / NGC API Key (선택 · 미입력 시 로컬 RDKit 3D CPU 엔진 자동 가동)
                </label>
                <div class="flex gap-2">
                  <input
                    id="bionemoApiKeyInput"
                    name="api_key"
                    type="password"
                    autocomplete="off"
                    autocorrect="off"
                    autocapitalize="none"
                    spellcheck="false"
                    placeholder="nvapi-... (https://build.nvidia.com 발급 키)"
                    aria-describedby="bionemoKeyHint"
                    class="ui-input px-3 py-1.5 text-[12.5px] font-mono-num flex-1"
                  />
                  <button type="button" id="toggleBionemoKeyBtn" aria-pressed="false" class="btn-ghost text-[12px]">표시</button>
                </div>
                <span id="bionemoKeyHint" class="text-[11px] text-muted">보안 원칙: 입력된 키는 디스크나 로그에 절대 기록되지 않고 서버 프로세스 RAM에만 유지되며, 결과는 로컬 WAL 캐시에 저장되어 중복 크레딧 소모를 방지합니다.</span>
              </div>
              <div class="lg:col-span-3 flex flex-col gap-1">
                <label for="bionemoModeSelect" class="text-[12px] font-semibold text-ink">실행 엔드포인트 모드</label>
                <select id="bionemoModeSelect" name="nim_mode" class="ui-input px-3 py-1.5 text-[12.5px]">
                  <option value="hosted" selected>Hosted NVIDIA Cloud NIM (현재 PC 권장)</option>
                  <option value="local">Local Docker NIM (DGX Spark / H100 × 8)</option>
                </select>
              </div>
              <div class="lg:col-span-3 flex flex-wrap gap-2">
                <button type="submit" id="saveBionemoKeyBtn" class="btn-obsidian">세션 적용</button>
                <button type="button" id="clearBionemoKeyBtn" class="btn-ghost">키 초기화</button>
              </div>
            </form>
          </div>
        </div>

        <!-- 2. Stage 2 & Stage 3 Interactive 3D Binding Pocket Viewer -->
        <div class="surface-card mb-6">
          <div class="card-header">
            <div>
              <h2 id="heading-bionemo-3d" class="card-title">Stage 2 · Stage 3 — 3D 단백질-천연물 공접힘 &amp; 활성 포켓 비공유 결합 뷰어 (Boltz-2 / OpenFold3 / RDKit ETKDGv3)</h2>
              <div class="text-[12px] text-muted">마우스 드래그(또는 화살표 키)로 3D 포켓을 회전하고 휠로 확대하여 수소결합·π-스태킹 접촉 거리(Å)를 검수합니다.</div>
            </div>
            <div class="flex gap-2">
              <button type="button" id="btnReset3dCamera" class="btn-ghost text-[12px]">시점 초기화</button>
              <button type="button" id="btnToggle3dSpin" aria-pressed="true" class="btn-ghost text-[12px]">자동 회전: 켜짐</button>
              <button type="button" id="btnDownload3dStruct" class="btn-obsidian text-[12px]">3D 구조(.cif/.sdf) 저장</button>
            </div>
          </div>
          <div class="card-body space-y-4">
            <form id="bionemo3dForm" action="/api/bionemo/predict-3d" method="POST" aria-labelledby="heading-bionemo-3d" class="grid grid-cols-1 md:grid-cols-12 gap-3 items-end">
              <div class="md:col-span-3 flex flex-col gap-1">
                <label for="b3dContextSelect" class="text-[12px] font-semibold text-ink">검증 축 (Stage 2 vs Stage 3)</label>
                <select id="b3dContextSelect" name="stage_context" class="ui-input px-2.5 py-1.5 text-[12.5px]">
                  <option value="stage2_systemic" selected>Stage 2 · 인체 전신·수렴 허브 포켓</option>
                  <option value="stage3_gut_enzyme">Stage 3 · 장내 미생물 배당체 분해효소(gusA/GH1)</option>
                </select>
              </div>
              <div class="md:col-span-3 flex flex-col gap-1">
                <label for="b3dTargetSelect" class="text-[12px] font-semibold text-ink">표적 단백질 / 미생물 효소</label>
                <select id="b3dTargetSelect" name="target_symbol" class="ui-input px-2.5 py-1.5 text-[12.5px] font-semibold"></select>
              </div>
              <div class="md:col-span-4 flex flex-col gap-1">
                <label for="b3dCompoundSelect" class="text-[12px] font-semibold text-ink">현재 처방 성분 선택 (또는 아래 SMILES 직접 편집)</label>
                <select id="b3dCompoundSelect" name="compound_preset" class="ui-input px-2.5 py-1.5 text-[12.5px]"></select>
              </div>
              <div class="md:col-span-2">
                <button type="submit" id="btnRun3dComplex" class="btn-obsidian w-full justify-center">3D 결합 실행</button>
              </div>
              <div class="md:col-span-8 flex flex-col gap-1">
                <label for="b3dSmilesInput" class="text-[11.5px] font-semibold text-muted">리간드 표준 SMILES</label>
                <input id="b3dSmilesInput" name="ligand_smiles" type="text" required autocorrect="off" autocapitalize="none" spellcheck="false" class="ui-input px-3 py-1.5 text-[12px] font-mono-num" />
              </div>
              <div class="md:col-span-4 flex flex-col gap-1">
                <label for="b3dNameInput" class="text-[11.5px] font-semibold text-muted">표시 성분명</label>
                <input id="b3dNameInput" name="compound_name" type="text" class="ui-input px-3 py-1.5 text-[12px]" />
              </div>
            </form>

            <div class="grid grid-cols-1 lg:grid-cols-12 gap-5 items-start">
              <div class="lg:col-span-7 space-y-2">
                <div class="relative rounded-lg border border-hairline overflow-hidden" style="background: #0F141C;">
                  <canvas
                    id="bionemo3dCanvas"
                    width="760"
                    height="460"
                    tabindex="0"
                    aria-label="3D 단백질 결합 포켓 및 천연물 리간드 구조 뷰어. 방향키로 회전할 수 있으며 우측 표에서 모든 접촉 잔기와 거리를 텍스트로 확인할 수 있습니다."
                    style="width:100%;height:430px;display:block;cursor:grab;touch-action:none;"
                  ></canvas>
                  <div id="b3dOverlayMeta" class="absolute top-3 left-3 right-3 flex flex-wrap items-center justify-between gap-2 pointer-events-none text-[11.5px]"></div>
                  <div class="absolute bottom-2.5 left-3 right-3 flex flex-wrap items-center justify-between gap-2 pointer-events-none text-[11px] text-[#CBD5E1]">
                    <span>● 청록(C) · 주황빨강(O) · 네이비블루(N) · 에메랄드(F) · 황금링(활성포켓 잔기)</span>
                    <span class="font-mono-num">점선 = 비공유 수소결합 · π-스태킹 접촉 (Å)</span>
                  </div>
                </div>
              </div>

              <div class="lg:col-span-5 space-y-3">
                <div id="b3dKpiCards" class="grid grid-cols-2 gap-2.5"></div>
                <div class="subtle-box p-3">
                  <div id="caption-b3d-contacts" class="text-[12px] font-bold text-ink mb-2">활성 포켓 아미노산 비공유 접촉 인스펙터</div>
                  <div tabindex="0" role="region" aria-labelledby="caption-b3d-contacts" class="table-wrapper" style="max-block-size: 255px;">
                    <table class="data-table" id="b3dContactsTable">
                      <thead><tr><th scope="col">포켓 잔기</th><th scope="col">역할</th><th scope="col">원자</th><th scope="col">거리(Å)</th><th scope="col">결합 유형</th></tr></thead>
                      <tbody></tbody>
                    </table>
                  </div>
                </div>
              </div>
            </div>
          </div>
        </div>

        <!-- 3. Stage 11 Natural Product Semi-Synthetic Derivative Studio -->
        <div class="surface-card">
          <div class="card-header">
            <div>
              <h2 id="heading-stage11" class="card-title">Stage 11 — 한약 선도성분 기반 반합성 신약 유도화 스튜디오 (MolMIM / GenMol NIM &amp; RDKit Bioisostere)</h2>
              <div class="text-[12px] text-muted">고극성 배당체·폴리페놀의 경구 흡수 한계(<code>TPSA</code>·간 <code>UGT</code> 포합·<code>PAINS</code>)를 극복하는 유도체를 생성하고 원클릭으로 위 3D 포켓에 도킹합니다.</div>
            </div>
            <div id="s11EngineBadge" class="font-mono-num text-[11.5px] px-3 py-1 rounded subtle-box font-semibold">대기 중</div>
          </div>
          <div class="card-body space-y-5">
            <form id="stage11Form" action="/api/bionemo/stage11-optimize" method="POST" aria-labelledby="heading-stage11" class="grid grid-cols-1 md:grid-cols-12 gap-3 items-end">
              <div class="md:col-span-4 flex flex-col gap-1">
                <label for="s11SeedSelect" class="text-[12px] font-semibold text-ink">선도 천연물 (현재 처방 구성 성분)</label>
                <select id="s11SeedSelect" name="seed_preset" class="ui-input px-2.5 py-1.5 text-[12.5px]"></select>
              </div>
              <div class="md:col-span-4 flex flex-col gap-1">
                <label for="s11ObjectiveSelect" class="text-[12px] font-semibold text-ink">의약화학 최적화 목표</label>
                <select id="s11ObjectiveSelect" name="objective" class="ui-input px-2.5 py-1.5 text-[12.5px]">
                  <option value="oral_bioavailability_qed" selected>경구 생체이용률 &amp; QED 극대화 (TPSA 절감 · UGT 회피)</option>
                  <option value="parenteral_solubility_safety">주사제·약침 수용해도 향상 &amp; 비만세포(MRGPRX2) 안전성 최적화</option>
                  <option value="bbb_cns_penetration">뇌혈관장벽 (BBB CNS-MPO · TPSA &lt; 90 Å²) 투과 최적화</option>
                  <option value="potency_lipophilicity">소수성 결합 포켓 친화도 (LogP · 코어 보존) 최적화</option>
                </select>
              </div>
              <div class="md:col-span-2 flex flex-col gap-1">
                <label for="s11TargetSelect" class="text-[12px] font-semibold text-ink">검증 표적 허브</label>
                <select id="s11TargetSelect" name="target_symbol" class="ui-input px-2.5 py-1.5 text-[12.5px] font-semibold"></select>
              </div>
              <div class="md:col-span-2">
                <button type="submit" id="btnRunStage11" class="btn-obsidian w-full justify-center">유도체 생성·선별</button>
              </div>
              <div class="md:col-span-9 flex flex-col gap-1">
                <label for="s11SmilesInput" class="text-[11.5px] font-semibold text-muted">선도물질 SMILES (자유 편집 가능)</label>
                <input id="s11SmilesInput" name="seed_smiles" type="text" required autocorrect="off" autocapitalize="none" spellcheck="false" class="ui-input px-3 py-1.5 text-[12px] font-mono-num" />
              </div>
              <div class="md:col-span-3 flex flex-col gap-1">
                <label for="s11NameInput" class="text-[11.5px] font-semibold text-muted">선도물질 명칭</label>
                <input id="s11NameInput" name="seed_name" type="text" class="ui-input px-3 py-1.5 text-[12px]" />
              </div>
            </form>

            <div id="s11ResultsContainer" class="space-y-4"></div>
          </div>
        </div>
      </section>

      <!-- PANEL 8: SEPARATED DUAL-TRACK (KMD vs BIOSCIENCE) CASE-SPECIFIC MASTERCLASS -->
      <section class="panel" id="tab-tutorial" aria-labelledby="heading-tutorial">
        <div class="surface-card">
          <div class="card-header">
            <div>
              <h1 id="heading-tutorial" tabindex="-1" class="card-title panel-focus-heading">한의학 방제·본초 트랙 vs 생명과학·생명정보학 전공자 트랙 — 케이스별 전 도표 1:1 심층 튜토리얼</h1>
              <div class="text-[12px] text-muted">선택된 처방·구성 본초 각각의 병리·물질기초와 9종 도표 전체를 두 개의 독립 전공 관점으로 분리하여 상세 해석합니다.</div>
            </div>
            <div class="flex flex-wrap gap-2">
              <button type="button" class="btn-ghost" onclick="setTutorialTrack('kmd')">한의학 트랙 열기</button>
              <button type="button" class="btn-ghost" onclick="setTutorialTrack('bio')">생명과학 트랙 열기</button>
              <a id="downloadKmdTutBtn" class="btn-ghost" href="#" download>
                <span class="ms-icon" aria-hidden="true">download</span><span>한의학 해설 HTML</span>
              </a>
              <a id="downloadBioTutBtn" class="btn-obsidian" href="#" download>
                <span class="ms-icon" aria-hidden="true">download</span><span>생명과학 해설 HTML</span>
              </a>
            </div>
          </div>
          <iframe id="tutorialIframe" title="한의학 및 생명과학 전공자 2-트랙 심층 해독 튜토리얼" class="studio-frame" style="height:880px;"></iframe>
        </div>
      </section>

      <!-- PANEL 9: STAGE 1 & 3 TABLES -->
      <section class="panel" id="tab-stages13" aria-labelledby="caption-s1-adme">
        <div class="surface-card mb-6">
          <div class="card-header"><h1 id="caption-s1-adme" tabindex="-1" class="card-title panel-focus-heading">Stage 1 — RDKit 표준화 · 장내 미생물 효소 생물전환 계보 · ADME Tier 분류</h1></div>
          <div tabindex="0" role="region" aria-labelledby="caption-s1-adme" class="table-wrapper" style="max-block-size: 400px;">
            <table class="data-table" id="s1Table">
              <thead><tr><th scope="col">성분명</th><th scope="col">계보</th><th scope="col">기원 약재(용량)</th><th scope="col">분류</th><th scope="col">MW</th><th scope="col">TPSA</th><th scope="col">QED</th><th scope="col">ADME</th><th scope="col">배정 Tier</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
        <div class="surface-card">
          <div class="card-header"><h2 id="caption-s3-gut" class="card-title">Stage 3 — MASI v2.0 + gutMGene v2.0 다층 부호 전파 &amp; 부호일관성(SCI)</h2></div>
          <div tabindex="0" role="region" aria-labelledby="caption-s3-gut" class="table-wrapper" style="max-block-size: 400px;">
            <table class="data-table" id="s3Table">
              <thead><tr><th scope="col">숙주 유전자</th><th scope="col">P_gut</th><th scope="col">순 부호</th><th scope="col">SCI</th><th scope="col">경로수</th><th scope="col">핵심 균주(L2)</th><th scope="col">신호 대사체(L3)</th></tr></thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </section>

      <!-- PANEL 10: STANDALONE REPORT & PUBMED RAG -->
      <section class="panel" id="tab-report" aria-labelledby="heading-report">
        <div class="surface-card mb-6">
          <div class="card-header">
            <h1 id="heading-report" tabindex="-1" class="card-title panel-focus-heading">PubMed RAG 영문 논문 초안 (Results · Discussion · Limitations) &amp; PMID 무결성 감사</h1>
            <div class="flex gap-2">
              <a id="downloadReportBtn" class="btn-ghost" href="#" download>자립형 HTML 리포트 저장</a>
              <a id="downloadMsBtn" class="btn-obsidian" href="#" download>논문 초안(.md) 저장</a>
            </div>
          </div>
          <div class="card-body space-y-3">
            <div id="pmidAuditBanner" class="audit-banner px-4 py-2.5 rounded-md text-[12.5px] font-semibold"></div>
            <pre id="manuscriptBox" class="subtle-box whitespace-pre-wrap p-6 text-[14px] leading-relaxed m-0 text-ink" style="font-family: Georgia, 'Noto Serif KR', serif;"></pre>
          </div>
        </div>
        <div class="surface-card">
          <div class="card-header"><h2 class="card-title">자립형(Base64 내장) 통합 HTML 리포트 원문</h2></div>
          <iframe id="fullReportIframe" title="자립형 통합 HTML 리포트" class="studio-frame" style="height:760px;"></iframe>
        </div>
      </section>

      <!-- PANEL 11: NATURE RADAR 2026 (01~12) CALIBRATION, EPISTEMIC AUDIT & HARDWARE TIERS -->
      <section class="panel" id="tab-nature-radar" aria-labelledby="heading-nature-radar">
        <div class="surface-card mb-6">
          <div class="card-header">
            <div>
              <div class="font-mono-num text-[11px] uppercase tracking-wider text-muted">Nature Portfolio 2026.01–12 · 29,018 Screened &rarr; 517 Curated Studies</div>
              <h1 id="heading-nature-radar" tabindex="-1" class="card-title panel-focus-heading text-[18px]">Nature Radar 2026 4-층위 비합산 보정 감사 &amp; 컴퓨팅 티어 아키텍처 (<span id="nrActiveSlugLabel" class="font-mono-num text-gut">—</span>)</h1>
            </div>
            <button type="button" class="btn-obsidian text-[12px]" onclick="loadNatureRadarAudit(CURRENT_SLUG)">
              <span class="ms-icon" aria-hidden="true">refresh</span><span>현재 코호트 2026 기준 재감사</span>
            </button>
          </div>
          <div class="card-body space-y-5">
            <!-- 4-Layer DrugPlayGround Non-Collapsed Scorecard -->
            <div>
              <div class="text-[12.5px] font-bold text-ink mb-2">1. DrugPlayGround (2026.12) 4-층위 비합산 분리 성적표 — 결합·경로편향·조직노출·임상기능 단일점수 합산 금지</div>
              <div id="nrScorecardGrid" class="grid grid-cols-1 md:grid-cols-2 xl:grid-cols-4 gap-3.5"></div>
            </div>

            <!-- DrEval Baseline & CytoSignal/Celcomen Spatial Disentanglement -->
            <div class="grid grid-cols-1 lg:grid-cols-2 gap-4">
              <div id="nrDrevalBox" class="subtle-box p-4 space-y-1.5"></div>
              <div id="nrSpatialBox" class="subtle-box p-4 space-y-1.5"></div>
            </div>

            <!-- NaFM Scaffold/Sidechain + Chemical Space OOD + Runs N' Poses & pAGE 6-Hallmark Tables -->
            <div class="grid grid-cols-1 lg:grid-cols-12 gap-5">
              <div class="lg:col-span-7 surface-card">
                <div class="card-header">
                  <h2 id="caption-nr-nafm" class="card-title text-[13.5px]">2. NaFM 골격·곁사슬 분해 &amp; 화학공간 복원오차(OOD) · Runs N&rsquo; Poses 암기 구간</h2>
                </div>
                <div tabindex="0" role="region" aria-labelledby="caption-nr-nafm" class="table-wrapper" style="max-block-size: 320px;">
                  <table class="data-table" id="nrNafmTable">
                    <thead>
                      <tr>
                        <th scope="col">성분명</th>
                        <th scope="col">NaFM 골격</th>
                        <th scope="col">곁사슬</th>
                        <th scope="col">복원오차(OOD)</th>
                        <th scope="col">PML 가중치</th>
                        <th scope="col">Runs N&rsquo; Poses 판정</th>
                      </tr>
                    </thead>
                    <tbody></tbody>
                  </table>
                </div>
              </div>

              <div class="lg:col-span-5 surface-card">
                <div class="card-header">
                  <h2 id="caption-nr-page" class="card-title text-[13.5px]">3. pAGE 2026 6대 노화·철사멸·대사 홀마크 부호 일관성 &amp; 숙주 CYP 경고</h2>
                </div>
                <div tabindex="0" role="region" aria-labelledby="caption-nr-page" class="table-wrapper" style="max-block-size: 220px;">
                  <table class="data-table" id="nrPageTable">
                    <thead>
                      <tr>
                        <th scope="col">2026 홀마크 축</th>
                        <th scope="col">매칭 표적</th>
                        <th scope="col">방향일치</th>
                        <th scope="col">pAGE 점수</th>
                      </tr>
                    </thead>
                    <tbody></tbody>
                  </table>
                </div>
                <div id="nrCypKineticsBox" class="p-3 border-t border-hairline text-[11.5px] space-y-1"></div>
              </div>
            </div>
          </div>
        </div>

        <!-- Hardware Compute Tier Matrix (PC vs Mac vs Mac + 4x DGX Spark) -->
        <div class="surface-card mb-6">
          <div class="card-header">
            <h2 class="card-title">4. 컴퓨팅 자원 티어별 실행·확장 아키텍처 (현재 PC vs Mac 단독 vs Mac + DGX Spark 4대 클러스터)</h2>
          </div>
          <div class="card-body">
            <div id="nrHardwareTierGrid" class="grid grid-cols-1 lg:grid-cols-3 gap-4"></div>
          </div>
        </div>

        <!-- Interactive 517-Study Nature Radar 2026 Searchable Corpus Table -->
        <div class="surface-card">
          <div class="card-header flex-wrap gap-3">
            <div>
              <h2 id="caption-nr-corpus" class="card-title">5. Nature Radar 2026 전수 문헌 탐색기 (517편: 핵심 연구 271편 + 모델·방법 색인 246건)</h2>
              <div class="text-[11.5px] text-muted">월별·컴퓨팅 티어별·키워드 필터링 및 원문 DOI 즉시 연결 (현재 코호트 자동 매칭 문헌 우선 확인 가능)</div>
            </div>
            <div class="flex flex-wrap items-center gap-2">
              <label for="nrMonthFilter" class="sr-only">출판 월 선택</label>
              <select id="nrMonthFilter" onchange="filterNatureRadarCorpus()" class="ui-input px-2.5 py-1.5 text-[12px]">
                <option value="MATCHED">현재 코호트 연관 문헌 우선</option>
                <option value="ALL">2026년 전체 (01~12월 · 517편)</option>
                <option value="2026-01">2026-01 (유전 변이에서 실제 반응까지)</option>
                <option value="2026-02">2026-02 (소수의 세포와 사람의 차이)</option>
                <option value="2026-03">2026-03 (순서와 상태가 다르다면 · Evo 2)</option>
                <option value="2026-04">2026-04 (천연물의 구조가 알려주지 않는 것 · NaFM)</option>
                <option value="2026-05">2026-05 (점수가 높은 모델은 무엇을 기억했나 · DrEval)</option>
                <option value="2026-06">2026-06 (표적 도달량과 작용 시간 · CytoSignal/pAGE)</option>
                <option value="2026-07">2026-07 (분자 결합에서 사람의 기능까지 · FLOWR.ROOT)</option>
                <option value="2026-08">2026-08 (조직과 세포의 맥락 · VirTues/Boltz)</option>
                <option value="2026-09">2026-09 (가상세포와 실측값 · ProteinTalks)</option>
                <option value="2026-10">2026-10 (눈에 보이는 변화와 기전 · DINOv2/Boltz-2)</option>
                <option value="2026-11">2026-11 (쉬운 기준을 이겨야 하는 이유 · L2G/GPCR-MAPS)</option>
                <option value="2026-12">2026-12 (섭취한 것과 측정한 것 · ICEBERG/PhysDock)</option>
              </select>
              <label for="nrTierFilter" class="sr-only">컴퓨팅 실행 티어 선택</label>
              <select id="nrTierFilter" onchange="filterNatureRadarCorpus()" class="ui-input px-2.5 py-1.5 text-[12px]">
                <option value="ALL">모든 실행 티어</option>
                <option value="Tier0_PC_CPU_Ready">현재 PC 즉시 실행 (CPU/RDKit/SciPy)</option>
                <option value="Tier1_Mac_AppleSilicon_MPS_MLX">Mac 단독 (Apple Silicon MPS/MLX)</option>
                <option value="Tier2_Mac_Plus_4xDGX_Spark_Cluster">Mac + DGX Spark 4대 클러스터 (512GB GB10)</option>
                <option value="WetLab_Clinical_Evidence">Wet-Lab · 임상 RCT 실측 근거</option>
              </select>
              <label for="nrSearchInput" class="sr-only">문헌 키워드 검색</label>
              <input id="nrSearchInput" type="search" placeholder="모델명·표적·질환·DOI 검색..." oninput="filterNatureRadarCorpus()" class="ui-input px-3 py-1.5 text-[12px] w-52"/>
            </div>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-nr-corpus" class="table-wrapper" style="max-block-size: 480px;">
            <table class="data-table" id="nrCorpusTable">
              <thead>
                <tr>
                  <th scope="col">ID · 월</th>
                  <th scope="col">저널 · 구분</th>
                  <th scope="col">연구 제목 (국문 · 영문)</th>
                  <th scope="col">컴퓨팅 실행 티어</th>
                  <th scope="col">DrugTarget 활용 가설 &amp; 해석 한계 가드레일</th>
                  <th scope="col">원문 DOI</th>
                </tr>
              </thead>
              <tbody></tbody>
            </table>
          </div>
        </div>
      </section>

    </main>
  </div>
</div>

<!-- LIGHT-DISMISS STATUS & FEEDBACK MODAL (`light-dismiss-a-dialog` guide) -->
<dialog id="statusDialog" class="app-dialog" closedby="any" aria-labelledby="statusDialogTitle">
  <form method="dialog">
    <div class="card-header">
      <div class="flex items-center gap-2">
        <span id="statusDialogIcon" class="ms-icon text-gut" aria-hidden="true">info</span>
        <h2 id="statusDialogTitle" class="card-title">시스템 알림</h2>
      </div>
    </div>
    <div class="card-body space-y-4">
      <p id="statusDialogBody" class="m-0 text-[13.5px] text-ink whitespace-pre-line"></p>
      <div class="flex justify-end">
        <button type="submit" class="btn-obsidian">확인 (Esc)</button>
      </div>
    </div>
  </form>
</dialog>

<!-- PROGRESSIVE-DISCLOSURE DISPLAY PREFERENCES MODAL (`dark-mode-toggle` + `light-dismiss-a-dialog` guides) -->
<dialog id="prefsDialog" class="app-dialog" closedby="any" aria-labelledby="prefsDialogTitle">
  <form method="dialog">
    <div class="card-header">
      <div class="flex items-center gap-2">
        <span class="ms-icon text-gut" aria-hidden="true">contrast</span>
        <h2 id="prefsDialogTitle" class="card-title">화면 색상 스킴 설정</h2>
      </div>
    </div>
    <div class="card-body space-y-4">
      <p class="m-0 text-[12.5px] text-muted">기본적으로 운영체제(OS) 색상 설정을 따르며, 필요한 경우 라이트 또는 다크 테마를 고정할 수 있습니다.</p>
      <fieldset class="border-0 p-0 m-0 space-y-2">
        <legend class="text-[12px] font-semibold text-ink mb-1.5">색상 테마 선택</legend>
        <label class="subtle-box p-3 flex items-center justify-between cursor-pointer">
          <span class="flex items-center gap-2 text-[13px] font-medium"><span class="ms-icon" aria-hidden="true">desktop_windows</span><span id="sysSchemeLabel">시스템 기본값</span></span>
          <input type="radio" name="colorSchemePref" value="system" onchange="applyColorSchemePref(this.value)"/>
        </label>
        <label class="subtle-box p-3 flex items-center justify-between cursor-pointer">
          <span class="flex items-center gap-2 text-[13px] font-medium"><span class="ms-icon" aria-hidden="true">light_mode</span><span>라이트 모드 고정</span></span>
          <input type="radio" name="colorSchemePref" value="light" onchange="applyColorSchemePref(this.value)"/>
        </label>
        <label class="subtle-box p-3 flex items-center justify-between cursor-pointer">
          <span class="flex items-center gap-2 text-[13px] font-medium"><span class="ms-icon" aria-hidden="true">dark_mode</span><span>다크 모드 고정</span></span>
          <input type="radio" name="colorSchemePref" value="dark" onchange="applyColorSchemePref(this.value)"/>
        </label>
      </fieldset>
      <div class="flex justify-end">
        <button type="submit" class="btn-obsidian">닫기</button>
      </div>
    </div>
  </form>
</dialog>

<!-- HUMAN ORGANOID & MUCOSAL RAW-TRANSCRIPTOME REFERENCE CORPUS MODAL -->
<dialog id="organoidCorpusDialog" class="app-dialog" closedby="any" aria-labelledby="organoidDialogTitle" style="max-inline-size: min(1080px, 95vw); inline-size: 100%;">
  <div class="card-header flex-wrap gap-2">
    <div>
      <h2 id="organoidDialogTitle" class="card-title">인간 환자/건강인 유래 오르가노이드 &amp; 점막 전사체 생데이터(GEO · SRA · GSA) 레퍼런스 코퍼스</h2>
      <div id="organoidCorpusStatsLine" class="text-[11.5px] text-muted">NCBI GEO DataSets &amp; Europe PMC 정기 수집 연동</div>
    </div>
    <div class="flex flex-wrap items-center gap-2">
      <input id="organoidModalSearch" type="search" placeholder="본초·성분·장기·GSE/PRJNA 검색..." oninput="loadOrganoidCorpusTable()" class="ui-input px-2.5 py-1 text-[12px] w-56" />
      <select id="organoidModalTier" onchange="loadOrganoidCorpusTable()" class="ui-input px-2 py-1 text-[12px]">
        <option value="ALL">전체 모델 등급</option>
        <option value="human_3d_organoid">Tier 1 · 인간 3D 오르가노이드</option>
        <option value="human_patient_mucosal_biopsy">Tier 1B · 인간 환자 점막 생검</option>
        <option value="human_mucosal_epithelial_model">Tier 2 · 인간 점막 상피·선택성</option>
      </select>
      <button type="button" class="btn-ghost text-[12px]" onclick="triggerOrganoidRadarRefresh()">NCBI GEO 정기 갱신</button>
      <button type="button" class="btn-obsidian text-[12px]" onclick="document.getElementById('organoidCorpusDialog').close()">닫기</button>
    </div>
  </div>
  <div class="card-body">
    <div tabindex="0" role="region" aria-labelledby="organoidDialogTitle" class="table-wrapper" style="max-block-size: 62vh;">
      <table class="data-table" id="organoidCorpusModalTable">
        <thead>
          <tr>
            <th scope="col">생데이터 번호</th>
            <th scope="col">장기 · 인간 모델</th>
            <th scope="col">처방 · 천연물 · 대사체</th>
            <th scope="col">연관 본초 · 표적 DEG</th>
            <th scope="col">전사체 핵심 규명 및 임상 번역 가드레일</th>
          </tr>
        </thead>
        <tbody></tbody>
      </table>
    </div>
  </div>
</dialog>

<script>
let CATALOG = { formulas: [], herbs: [], formula_compositions: {}, external_db_registry: [] };
let CURRENT_SLUG = "";
let BUILDER_MODE = "formula";
let CART = [];
let INJ_CART = [];
let CUSTOM_COMPOUNDS = [];

const BUILDER_MODES = ['formula', 'single_herb', 'custom_cart', 'federation_only', 'injectable'];

/* Mandatory Safari light-dismiss fallback for `<dialog closedby="any">` */
function initLightDismissDialogs() {
  if (!('closedBy' in HTMLDialogElement.prototype)) {
    document.querySelectorAll('dialog[closedby="any"]').forEach((dialog) => {
      dialog.addEventListener('click', (event) => {
        if (event.target !== dialog) return;
        const rect = dialog.getBoundingClientRect();
        const isDialogContent = (
          rect.top <= event.clientY &&
          event.clientY <= rect.top + rect.height &&
          rect.left <= event.clientX &&
          event.clientX <= rect.left + rect.width
        );
        if (isDialogContent) return;
        dialog.close();
      });
    });
  }
}

function showNoticeDialog(title, message, iconName = 'info') {
  const dlg = document.getElementById('statusDialog');
  document.getElementById('statusDialogTitle').textContent = title;
  document.getElementById('statusDialogBody').textContent = message;
  document.getElementById('statusDialogIcon').textContent = iconName;
  if (!dlg.open) dlg.showModal();
}

/* Color Scheme Override (`dark-mode-toggle` guide: meta sync + clean system revert + storage sync) */
function syncColorSchemeMeta() {
  let stored = null;
  try { stored = localStorage.getItem('color-scheme'); } catch (_) {}
  const meta = document.querySelector('meta[name="color-scheme"]');
  meta.content = (stored === 'light' || stored === 'dark') ? stored : 'light dark';
}

function openDisplayPrefs() {
  const osDark = window.matchMedia('(prefers-color-scheme: dark)').matches;
  document.getElementById('sysSchemeLabel').textContent = `시스템 기본값 (현재 ${osDark ? '다크' : '라이트'})`;
  let stored = null;
  try { stored = localStorage.getItem('color-scheme'); } catch (_) {}
  const current = (stored === 'light' || stored === 'dark') ? stored : 'system';
  document.querySelectorAll('input[name="colorSchemePref"]').forEach((r) => {
    r.checked = (r.value === current);
  });
  document.getElementById('prefsDialog').showModal();
}

function applyColorSchemePref(val) {
  try {
    if (val === 'light' || val === 'dark') {
      localStorage.setItem('color-scheme', val);
    } else {
      localStorage.removeItem('color-scheme');
    }
  } catch (_) {}
  syncColorSchemeMeta();
}

window.addEventListener('storage', (e) => {
  if (e.key === 'color-scheme' || e.key === null) syncColorSchemeMeta();
});

/* Same-Document View Transitions + Mandatory Accessibility Focus Routing (`same-document-transitions` guide) */
function applyPanelDomUpdate(tabId) {
  document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.nav-item').forEach(b => b.removeAttribute('aria-current'));
  const panel = document.getElementById(tabId);
  if (panel) panel.classList.add('active');
  const btn = document.getElementById('btn-' + tabId);
  if (btn) btn.setAttribute('aria-current', 'page');
}

function routeFocusToPanelHeading(tabId) {
  const panel = document.getElementById(tabId);
  const heading = panel?.querySelector('.panel-focus-heading');
  heading?.focus({ preventScroll: true });
}

function switchTab(tabId) {
  if (!document.startViewTransition) {
    applyPanelDomUpdate(tabId);
    routeFocusToPanelHeading(tabId);
    return;
  }
  const transition = document.startViewTransition(() => {
    applyPanelDomUpdate(tabId);
  });
  transition.finished.finally(() => {
    routeFocusToPanelHeading(tabId);
  });
}

/* Accessible Builder Tablist (`tabs` guide: aria-selected, roving tabindex, hidden="until-found", selection follows focus) */
function setBuilderMode(mode, focusTab = false) {
  BUILDER_MODE = mode;
  BUILDER_MODES.forEach(m => {
    const tab = document.getElementById('pill-' + m);
    const panel = document.getElementById('box-' + m);
    const isSelected = (m === mode);
    if (tab) {
      tab.setAttribute('aria-selected', isSelected ? 'true' : 'false');
      tab.tabIndex = isSelected ? 0 : -1;
      if (isSelected && focusTab) {
        tab.focus();
        tab.scrollIntoView({ block: 'nearest', inline: 'nearest' });
      }
    }
    if (panel) {
      if (isSelected) {
        panel.removeAttribute('hidden');
        if (m === 'injectable') {
          renderInjHerbGrid();
          renderInjCart();
          refreshParenteralPreview();
        }
      } else {
        panel.setAttribute('hidden', 'until-found');
      }
    }
  });
}

function initBuilderTablistKeyboard() {
  const tablist = document.getElementById('builderModeTablist');
  tablist?.addEventListener('keydown', (e) => {
    const idx = BUILDER_MODES.indexOf(BUILDER_MODE);
    let nextIdx = -1;
    if (e.key === 'ArrowRight') nextIdx = (idx + 1) % BUILDER_MODES.length;
    else if (e.key === 'ArrowLeft') nextIdx = (idx - 1 + BUILDER_MODES.length) % BUILDER_MODES.length;
    else if (e.key === 'Home') nextIdx = 0;
    else if (e.key === 'End') nextIdx = BUILDER_MODES.length - 1;
    if (nextIdx >= 0) {
      e.preventDefault();
      setBuilderMode(BUILDER_MODES[nextIdx], true);
    }
  });

  BUILDER_MODES.forEach(m => {
    const panel = document.getElementById('box-' + m);
    panel?.addEventListener('beforematch', () => setBuilderMode(m, false));
  });
}

async function initPortal() {
  const res = await fetch('/api/catalog');
  CATALOG = await res.json();

  const cs = CATALOG.cytoscape_desktop || {};
  document.getElementById('sidebarCytoBadge').innerHTML = cs.installed
    ? `<span class="status-dot ${cs.cyrest_running ? 'bg-[#10B981]' : 'bg-[#F59E0B]'}" aria-hidden="true"></span><span class="ms-icon" style="font-size:14px;" aria-hidden="true">${cs.cyrest_running ? 'check_circle' : 'deployed_code'}</span><span>Cytoscape v3.10.3 ${cs.cyrest_running ? 'Connected' : 'Installed'}</span>`
    : `<span class="status-dot bg-[#6B7280]" aria-hidden="true"></span><span class="ms-icon" style="font-size:14px;" aria-hidden="true">public</span><span>Cytoscape.js Web Mode</span>`;

  document.querySelector('#dbRegistryTable tbody').innerHTML = (CATALOG.external_db_registry || []).map(d =>
    `<tr><th scope="row" class="font-mono-num font-semibold text-[11.5px]">${d.db_code}</th><td data-label="연동 방식" class="text-[11.5px] text-muted">${d.mode}</td><td data-label="결합 키 & 역할" class="text-[11.5px]">${d.role}</td></tr>`
  ).join('');

  filterFormulaSelect();
  filterSingleHerbSelect();
  renderHerbCatalogGrid();

  if (CART.length === 0) {
    CART = [
      { herb_slug: 'theobromae_semen', korean_name: '테오브로마(카카오)', grams: 10, processing: 'raw' },
      { herb_slug: 'astragali_radix', korean_name: '황기', grams: 12, processing: 'raw' },
      { herb_slug: 'coptidis_rhizoma', korean_name: '황련', grams: 4, processing: 'wine_fried' }
    ];
  }
  renderCart();

  if (INJ_CART.length === 0) {
    INJ_CART = [
      { herb_slug: 'scutellariae_radix', korean_name: '황금', grams: 6 },
      { herb_slug: 'coptidis_rhizoma', korean_name: '황련', grams: 6 },
      { herb_slug: 'phellodendri_cortex', korean_name: '황백', grams: 6 },
      { herb_slug: 'gardeniae_fructus', korean_name: '치자', grams: 6 }
    ];
  }
  renderInjHerbGrid();
  renderInjCart();

  const rSel = document.getElementById('reportSelect');
  if (CATALOG.completed_reports.length > 0) {
    rSel.innerHTML = CATALOG.completed_reports.map(r => `<option value="${r.slug}">${r.title_ko}</option>`).join('');
    if (!CURRENT_SLUG || !CATALOG.completed_reports.some(r => r.slug === CURRENT_SLUG)) {
      CURRENT_SLUG = CATALOG.completed_reports[0].slug;
    }
    rSel.value = CURRENT_SLUG;
    await loadReportData(CURRENT_SLUG);
  }
}

function filterFormulaSelect() {
  const srcVal = document.getElementById('formulaSourceFilter')?.value || 'ALL';
  const q = (document.getElementById('formulaSearchInput')?.value || '').trim().toLowerCase();
  const filtered = (CATALOG.formulas || []).filter(f => {
    const ctx = String(f.disease_context || '');
    const kname = String(f.korean_name || '');
    const matchSrc =
      srcVal === 'ALL' ? true :
      srcVal === '현대임상' ? (ctx.startsWith('현대전문임상') || ctx.startsWith('현대임상')) :
      srcVal === 'CLASSIC_OTHER' ? (!ctx.startsWith('상한') && !ctx.startsWith('동의수세보원') && !ctx.startsWith('온병') && !ctx.startsWith('현대전문임상') && !ctx.startsWith('현대임상')) :
      (ctx.includes(srcVal) || kname.includes(srcVal));
    if (!matchSrc) return false;
    if (!q) return true;
    const compNames = ((CATALOG.formula_compositions || {})[f.formula_slug] || []).map(c => c.korean_name).join(' ');
    return (
      kname.toLowerCase().includes(q) ||
      String(f.english_name || '').toLowerCase().includes(q) ||
      String(f.indication || '').toLowerCase().includes(q) ||
      compNames.toLowerCase().includes(q)
    );
  });
  const fSel = document.getElementById('formulaSelect');
  fSel.innerHTML = filtered.map((f, idx) =>
    `<option value="${f.formula_slug}" ${idx === 0 ? 'selected' : ''}>${f.korean_name} — ${f.indication}</option>`
  ).join('');
  const badge = document.getElementById('formulaCountBadge');
  if (badge) badge.textContent = `(${filtered.length} / ${(CATALOG.formulas || []).length}방)`;
  previewFormulaComposition();
}

function lookupYakjingJs(hname) {
  const db = CATALOG.yakjing_summary || {};
  const al = CATALOG.yakjing_aliases || {};
  if (db[hname]) return db[hname];
  if (al[hname] && db[al[hname]]) return db[al[hname]];
  return null;
}

function setTutorialTrack(track) {
  if (!CURRENT_SLUG) return;
  const rMeta = CATALOG.completed_reports.find(x => x.slug === CURRENT_SLUG) || {};
  const ts = Date.now();
  if (rMeta.has_dual_tutorials) {
    const fname = (track === 'bio') ? 'tutorial_bioscience_omics.html' : 'tutorial_kmd_traditional.html';
    document.getElementById('tutorialIframe').src = `/reports/${CURRENT_SLUG}/file/${fname}?t=${ts}`;
  } else {
    document.getElementById('tutorialIframe').src = `/reports/${CURRENT_SLUG}/file/academic_tutorial_report.html?track=${track}&t=${ts}`;
  }
}

function previewFormulaComposition() {
  const fslug = document.getElementById('formulaSelect').value;
  if (!fslug) {
    document.getElementById('formulaCompPreview').innerHTML = `<div class="text-muted">검색 조건에 일치하는 처방이 없습니다.</div>`;
    return;
  }
  const comp = (CATALOG.formula_compositions || {})[fslug] || [];
  const fmeta = CATALOG.formulas.find(x => x.formula_slug === fslug) || {};
  const bmeta = (CATALOG.book_dosages || {})[fslug] || {};
  const rawBookBadge = bmeta.book_dosage_raw
    ? `<div class="font-mono-num text-[11.5px] text-[#3C5488] mt-0.5">원전 상용 용량 표기: <b>${bmeta.book_dosage_raw}</b></div>`
    : '';
  const yjRows = comp.map(c => {
    const yj = lookupYakjingJs(c.korean_name);
    return yj
      ? `<div class="text-[11.5px] text-muted"><b class="text-ink">${c.korean_name}(${c.grams}g)</b> · <span class="text-[#1F7A6E] font-semibold">[${yj.section}]</span> ${yj.original} — ${yj.juchi_ko}</div>`
      : '';
  }).filter(Boolean).join('');

  document.getElementById('formulaCompPreview').innerHTML =
    `<div class="text-muted mb-1.5"><b class="text-ink">${fmeta.korean_name || ''}</b> · ${fmeta.indication || ''}${rawBookBadge}</div>` +
    `<div class="flex flex-wrap gap-1.5 mb-2">` +
    comp.map(c => `<span class="ui-input px-2 py-0.5 font-mono-num text-[12px]">${c.korean_name} <b>${c.grams}g</b> (${c.processing_method})</span>`).join('') +
    `</div>` +
    (yjRows ? `<details class="pt-1 border-t border-hairline"><summary class="cursor-pointer text-[11.5px] font-semibold text-[#1F7A6E]">구성 본초 《약징(藥徵)》 주치·방치 요약 보기</summary><div class="space-y-1 pt-1.5">${yjRows}</div></details>` : '');
}

function loadFormulaIntoCart() {
  const fslug = document.getElementById('formulaSelect').value;
  const comp = (CATALOG.formula_compositions || {})[fslug] || [];
  CART = comp.map(c => ({ herb_slug: c.herb_slug, korean_name: c.korean_name, grams: c.grams, processing: c.processing_method || 'raw' }));
  setBuilderMode('custom_cart', true);
  renderCart();
}

function isParenteralOnlyHerb(h) {
  const pSet = new Set(((CATALOG.route_governance || {}).parenteral_only_herb_ids) || []);
  return pSet.has(h.herb_id) || String(h.family || '').startsWith('주사전용');
}

function isOralOnlyHerb(h) {
  const oSet = new Set(((CATALOG.route_governance || {}).oral_only_herb_ids) || []);
  return oSet.has(h.herb_id) || String(h.family || '').startsWith('경구전용');
}

function filterSingleHerbSelect() {
  const q = (document.getElementById('singleHerbFilter').value || '').trim().toLowerCase();
  const sel = document.getElementById('singleHerbSelect');
  const filtered = (CATALOG.herbs || []).filter(h =>
    !isParenteralOnlyHerb(h) &&
    (!q || h.korean_name.toLowerCase().includes(q) || h.english_name.toLowerCase().includes(q) || h.latin_name.toLowerCase().includes(q) || h.family.toLowerCase().includes(q))
  );
  sel.innerHTML = filtered.map((h, idx) =>
    `<option value="${h.herb_slug}" ${idx === 0 ? 'selected' : ''}>[${h.family}] ${h.korean_name} — ${h.latin_name}</option>`
  ).join('');
}

function renderHerbCatalogGrid() {
  const cat = document.getElementById('catFilter').value;
  const q = (document.getElementById('cartSearchInput').value || '').trim().toLowerCase();
  const list = (CATALOG.herbs || []).filter(h =>
    !isParenteralOnlyHerb(h) &&
    (cat === 'ALL' || h.family === cat || String(h.family || '').startsWith(cat)) &&
    (!q || h.korean_name.toLowerCase().includes(q) || h.english_name.toLowerCase().includes(q) || h.latin_name.toLowerCase().includes(q))
  );
  document.getElementById('herbCatalogGrid').innerHTML = list.map(h => `
    <div class="surface-card p-2 flex items-center justify-between gap-1">
      <div class="min-w-0 truncate"><div class="font-semibold text-[12.5px] truncate">${h.korean_name}</div><div class="text-[10.5px] text-muted truncate">${h.latin_name}</div></div>
      <button type="button" class="btn-ghost px-2 py-1 text-[11.5px]" onclick="addToCart('${h.herb_slug}', '${h.korean_name}')">+추가</button>
    </div>
  `).join('');
}

function addToCart(slug, kname) {
  const ex = CART.find(x => x.herb_slug === slug);
  if (ex) ex.grams += 3; else CART.push({ herb_slug: slug, korean_name: kname, grams: 6, processing: 'raw' });
  renderCart();
}

function renderCart() {
  const box = document.getElementById('cartContainer');
  if (CART.length === 0) {
    box.innerHTML = `<div class="subtle-box p-3 text-[12px] text-muted">본초 목록에서 '+추가'를 클릭해 담으세요.</div>`;
    return;
  }
  box.innerHTML = CART.map((item, i) => `
    <div class="surface-card grid grid-cols-12 gap-2 items-center p-2 text-[12.5px]">
      <div class="col-span-5 font-semibold truncate">${item.korean_name} <span class="font-mono-num text-[11px] text-muted">${item.herb_slug}</span></div>
      <div class="col-span-3 flex items-center gap-1"><input type="number" aria-label="${item.korean_name} 그램 수" value="${item.grams}" min="1" max="60" class="ui-input w-16 px-2 py-1 font-mono-num" onchange="CART[${i}].grams=Number(this.value)"/><span>g</span></div>
      <div class="col-span-3">
        <select aria-label="${item.korean_name} 포제법" class="ui-input w-full px-1.5 py-1 text-[12px]" onchange="CART[${i}].processing=this.value">
          <option value="raw" ${item.processing==='raw'?'selected':''}>생용</option>
          <option value="wine_fried" ${item.processing==='wine_fried'?'selected':''}>주자</option>
          <option value="charred" ${item.processing==='charred'?'selected':''}>초탄</option>
          <option value="fermented" ${item.processing==='fermented'?'selected':''}>사전발효</option>
        </select>
      </div>
      <div class="col-span-1 text-right"><button type="button" aria-label="${item.korean_name} 제거" onclick="CART.splice(${i},1);renderCart();" class="text-hub font-bold bg-transparent border-none cursor-pointer">&times;</button></div>
    </div>
  `).join('');
}

async function queryLotusSpecies() {
  const q = document.getElementById('lotusTaxonQuery').value.trim();
  if (!q) return;
  document.getElementById('lotusPreviewBox').textContent = `LOTUS & KNApSAcK 글로벌 천연물 DB에서 '${q}' 식물화학 스펙트럼 실시간 조회 중...`;
  const res = await fetch('/api/federation/lotus?q=' + encodeURIComponent(q) + '&limit=12');
  const js = await res.json();
  if (!js.ok) { document.getElementById('lotusPreviewBox').textContent = js.error || '조회 실패'; return; }
  js.compounds.forEach(c => {
    if (!CUSTOM_COMPOUNDS.some(x => x.smiles === c.smiles)) {
      CUSTOM_COMPOUNDS.push(c);
    }
  });
  const knapInfo = (js.knapsack_xrefs && js.knapsack_xrefs.length) ? ` | KNApSAcK 교차검증 ${js.knapsack_xrefs.length}건 (${js.knapsack_xrefs[0].knapsack_id})` : '';
  document.getElementById('lotusPreviewBox').textContent = `LOTUS 매칭 ${js.total_lotus_matches}건 중 표준화 상위 ${js.n_standardized_returned}종 성분을 분석 리스트에 자동 적재했습니다${knapInfo}.`;
  if (!document.getElementById('customSlugInput').value) {
    document.getElementById('customSlugInput').value = 'LOTUS_' + q.replace(/[^A-Za-z0-9]+/g, '_');
  }
  renderCustomCompounds();
}

async function searchAndAddPubChem() {
  const q = document.getElementById('pubchemQuery').value.trim();
  if (!q) return;
  const res = await fetch('/api/search/compound?q=' + encodeURIComponent(q));
  const js = await res.json();
  if (!js.ok) {
    showNoticeDialog('단일 성분 구조 조회 실패', js.error || 'PubChem / ChEMBL에서 해당 성분을 찾지 못했습니다.', 'warning');
    return;
  }
  const c = js.compound;
  CUSTOM_COMPOUNDS.push({
    compound_name: c.compound_name,
    smiles: c.smiles,
    chembl_id: c.chembl_id,
    effective_mg_g: 15.0,
    is_blood_absorbed: c.mw < 450,
    herb_source: 'PubChem_ChEMBL'
  });
  document.getElementById('pubchemQuery').value = '';
  renderCustomCompounds();
}

function renderCustomCompounds() {
  document.getElementById('customCompList').innerHTML = CUSTOM_COMPOUNDS.map((c, i) =>
    `<div class="surface-card px-2.5 py-1.5 flex items-center justify-between gap-2">
      <span class="truncate"><b class="font-mono-num">${c.compound_name}</b> <span class="text-muted">(${c.lotus_id || c.chembl_id || c.herb_source})</span></span>
      <button type="button" onclick="CUSTOM_COMPOUNDS.splice(${i},1);renderCustomCompounds();if(BUILDER_MODE==='injectable')refreshParenteralPreview();" class="text-hub bg-transparent border-none cursor-pointer font-semibold">제거</button>
    </div>`
  ).join('');
  if (BUILDER_MODE === 'injectable') refreshParenteralPreview();
}

/* ============================================================================
 * Mode 05: Parenteral / Injectable Multi-Solvent Extraction Builder & Live Preview
 * ============================================================================ */
async function queryToxProtLive() {
  const q = (document.getElementById('toxprotQuery')?.value || 'Apis mellifera').trim();
  if (!q) return;
  const pBox = document.getElementById('lotusPreviewBox');
  pBox.textContent = `UniProtKB Tox-Prot & VenomKB에서 '${q}' 정제 베놈 펩타이드·표적 이온채널 조회 중...`;
  try {
    const res = await fetch('/api/federation/toxprot?q=' + encodeURIComponent(q) + '&limit=8');
    const js = await res.json();
    if (!js.ok) { pBox.textContent = js.error || 'Tox-Prot 조회 실패'; return; }
    const entries = js.entries || [];
    const summary = entries.slice(0, 4).map(e => `${e.protein_name} [${e.accession}]`).join(' · ');
    pBox.innerHTML = `<span class="text-gut font-semibold">[UniProt Tox-Prot · ${escHtml(js.source_mode || 'curated')}]</span> 매칭 ${entries.length}건: ${escHtml(summary || '항목 없음')} <span class="text-hub font-semibold">(비경구·약침 전용 펩타이드 — MODE 05에서 정제 분획 선택)</span>`;
  } catch (e) {
    pBox.textContent = 'Tox-Prot 조회 오류: ' + e.message;
  }
}

function renderInjHerbGrid() {
  const grid = document.getElementById('injHerbCatalogGrid');
  if (!grid || !CATALOG.herbs) return;
  const cat = document.getElementById('injCatFilter')?.value || 'ALL';
  const q = (document.getElementById('injHerbSearch')?.value || '').trim().toLowerCase();
  const list = CATALOG.herbs.filter(h =>
    !isOralOnlyHerb(h) &&
    (cat === 'ALL' || h.family === cat || String(h.family || '').startsWith(cat)) &&
    (!q || h.korean_name.toLowerCase().includes(q) || h.english_name.toLowerCase().includes(q) || h.latin_name.toLowerCase().includes(q) || String(h.family || '').toLowerCase().includes(q))
  );
  list.sort((a, b) => (isParenteralOnlyHerb(b) ? 1 : 0) - (isParenteralOnlyHerb(a) ? 1 : 0));
  grid.innerHTML = list.map(h => {
    const bioBadge = isParenteralOnlyHerb(h)
      ? `<span class="font-mono-num text-[9.5px] px-1.5 py-0.5 rounded bg-[#0F766E]/15 text-gut font-bold">주사전용·정제</span> `
      : '';
    return `
      <div class="subtle-box p-2 flex items-center justify-between gap-1">
        <div class="min-w-0 truncate">
          <div class="font-semibold text-[12px] truncate">${bioBadge}${escHtml(h.korean_name)}</div>
          <div class="text-[10px] text-muted truncate">${escHtml(h.latin_name)}</div>
        </div>
        <button type="button" class="btn-ghost px-2 py-1 text-[11px]" onclick="addToInjCart('${escHtml(h.herb_slug)}', '${escHtml(h.korean_name)}')">+선택</button>
      </div>
    `;
  }).join('');
}

function addToInjCart(slug, kname) {
  const ex = INJ_CART.find(x => x.herb_slug === slug);
  if (ex) ex.grams += 4;
  else INJ_CART.push({ herb_slug: slug, korean_name: kname, grams: 6 });
  renderInjCart();
  refreshParenteralPreview();
}

function renderInjCart() {
  const box = document.getElementById('injCartContainer');
  const badge = document.getElementById('injHerbCountBadge');
  if (badge) badge.textContent = String(INJ_CART.length);
  if (!box) return;
  if (INJ_CART.length === 0) {
    box.innerHTML = `<div class="surface-card p-2.5 text-[12px] text-muted">위 본초 목록에서 주사제·약침 추출에 사용할 단일(1미) 또는 복수 약재를 '+선택'해 주세요.</div>`;
    return;
  }
  box.innerHTML = INJ_CART.map((item, i) => `
    <div class="surface-card grid grid-cols-12 gap-2 items-center p-2 text-[12.5px]">
      <div class="col-span-7 font-semibold truncate">${escHtml(item.korean_name)} <span class="font-mono-num text-[11px] text-muted">${escHtml(item.herb_slug)}</span></div>
      <div class="col-span-4 flex items-center gap-1">
        <input type="number" aria-label="${escHtml(item.korean_name)} 원료 그램 수" value="${item.grams}" min="1" max="100" class="ui-input w-20 px-2 py-1 font-mono-num" onchange="INJ_CART[${i}].grams=Math.max(1,Number(this.value)||6); refreshParenteralPreview();"/>
        <span class="text-[11.5px] text-muted">g 원료</span>
      </div>
      <div class="col-span-1 text-right">
        <button type="button" aria-label="${escHtml(item.korean_name)} 제거" onclick="INJ_CART.splice(${i},1); renderInjCart(); refreshParenteralPreview();" class="text-hub font-bold bg-transparent border-none cursor-pointer">&times;</button>
      </div>
    </div>
  `).join('');
}

function onInjExtractMethodChange() {
  const m = document.getElementById('injExtractMethod')?.value || 'water_alcohol_precip';
  const sBox = document.getElementById('injEthanolSliderBox');
  if (sBox) {
    if (m === 'ethanol_gradient') sBox.removeAttribute('hidden');
    else sBox.setAttribute('hidden', '');
  }
  refreshParenteralPreview();
}

function setInjEthanolPct(pct) {
  const el = document.getElementById('injEthanolPct');
  const lbl = document.getElementById('injEthanolPctLabel');
  if (el) el.value = String(pct);
  if (lbl) lbl.textContent = pct + '%';
  refreshParenteralPreview();
}

function applyInjPreset(code) {
  if (code === 'distill_neuro') {
    INJ_CART = [
      { herb_slug: 'cinnamomi_ramulus', korean_name: '계지', grams: 8 },
      { herb_slug: 'paeoniae_radix', korean_name: '백작약', grams: 8 }
    ];
    document.getElementById('injExtractMethod').value = 'steam_distillation';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'water_etoh_antiinf') {
    INJ_CART = [
      { herb_slug: 'scutellariae_radix', korean_name: '황금', grams: 6 },
      { herb_slug: 'coptidis_rhizoma', korean_name: '황련', grams: 6 },
      { herb_slug: 'phellodendri_cortex', korean_name: '황백', grams: 6 },
      { herb_slug: 'gardeniae_fructus', korean_name: '치자', grams: 6 }
    ];
    document.getElementById('injExtractMethod').value = 'water_alcohol_precip';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'scco2_vascular') {
    INJ_CART = [
      { herb_slug: 'salviae_miltiorrhizae_radix', korean_name: '단삼', grams: 10 },
      { herb_slug: 'cnidii_rhizoma', korean_name: '천궁', grams: 8 },
      { herb_slug: 'curcumae_longae_rhizoma', korean_name: '강황', grams: 6 }
    ];
    document.getElementById('injExtractMethod').value = 'supercritical_co2_etoh';
    document.getElementById('injSubRoute').value = 'intramuscular_sc';
    document.getElementById('injVehicle').value = 'cosolvent_micellar';
  } else if (code === 'single_paeonia_etoh70') {
    INJ_CART = [
      { herb_slug: 'paeoniae_radix', korean_name: '작약', grams: 12 }
    ];
    document.getElementById('injExtractMethod').value = 'ethanol_gradient';
    setInjEthanolPct(70);
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'velvet_antler_10kda') {
    INJ_CART = [
      { herb_slug: 'cervi_cornu_ultrafiltered_inj', korean_name: '녹용10kDa한외여과분획(정제녹용약침)', grams: 6 }
    ];
    document.getElementById('injExtractMethod').value = 'water_ultrafiltered';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'sweet_bee_venom') {
    INJ_CART = [
      { herb_slug: 'apis_venom_sweet_purified', korean_name: '정제봉독(스위트비베놈·효소제거)', grams: 5 }
    ];
    document.getElementById('injExtractMethod').value = 'water_ultrafiltered';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'purified_snake_venom') {
    INJ_CART = [
      { herb_slug: 'snake_venom_cobrotoxin_salmosin_inj', korean_name: '정제사독(살모사·코브라무출혈진통분획)', grams: 5 }
    ];
    document.getElementById('injExtractMethod').value = 'water_ultrafiltered';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'pdrn_placenta_regen') {
    INJ_CART = [
      { herb_slug: 'pdrn_salmon_polynucleotide_inj', korean_name: 'PDRN(연어세포DNA재생분획)', grams: 6 },
      { herb_slug: 'hominis_placenta_hydrolysate_inj', korean_name: '자하거가수분해추출액(세포영양약침)', grams: 6 },
      { herb_slug: 'atelocollagen_matrikine_scaffold_inj', korean_name: '아텔로콜라겐(텔로펩타이드제거조직수복분획)', grams: 6 }
    ];
    document.getElementById('injExtractMethod').value = 'water_ultrafiltered';
    document.getElementById('injSubRoute').value = 'acupoint_pharmacopuncture';
    document.getElementById('injVehicle').value = 'saline_wfi';
  } else if (code === 'saponin_buoh_iv') {
    INJ_CART = [
      { herb_slug: 'ginseng_radix', korean_name: '인삼', grams: 10 },
      { herb_slug: 'astragali_radix', korean_name: '황기', grams: 10 }
    ];
    document.getElementById('injExtractMethod').value = 'n_butanol';
    document.getElementById('injSubRoute').value = 'intravenous';
    document.getElementById('injVehicle').value = 'saline_wfi';
  }
  renderInjCart();
  onInjExtractMethodChange();
}

let _INJ_PREVIEW_TIMER = null;
function refreshParenteralPreview() {
  clearTimeout(_INJ_PREVIEW_TIMER);
  _INJ_PREVIEW_TIMER = setTimeout(_execParenteralPreview, 120);
}

async function _execParenteralPreview() {
  const box = document.getElementById('injLivePreviewBox');
  if (!box) return;
  if (INJ_CART.length === 0 && CUSTOM_COMPOUNDS.length === 0) {
    box.innerHTML = `<div class="text-muted">원료 본초를 1종 이상 선택하면 추출 용매별 유효성분 포획률과 안전성이 즉시 시뮬레이션됩니다.</div>`;
    return;
  }
  const fd = new FormData();
  fd.append('cart_json', JSON.stringify(INJ_CART));
  fd.append('custom_compounds_json', JSON.stringify(CUSTOM_COMPOUNDS));
  fd.append('extraction_method', document.getElementById('injExtractMethod').value);
  fd.append('ethanol_pct', document.getElementById('injEthanolPct').value);
  fd.append('parenteral_subtype', document.getElementById('injSubRoute').value);
  fd.append('vehicle', document.getElementById('injVehicle').value);
  fd.append('injection_volume_ml', document.getElementById('injVolumeMl').value);

  try {
    const res = await fetch('/api/parenteral/preview', { method: 'POST', body: fd });
    const js = await res.json();
    if (!js.ok) {
      box.innerHTML = `<div class="text-hub">${escHtml(js.error || '미리보기 계산 오류')}</div>`;
      return;
    }
    const hsp = (js.hsp_solvent || []).join(', ');
    const mrgColor = js.max_mrgprx2_risk >= 0.50 ? 'text-hub font-bold' : 'text-gut font-semibold';
    const hemColor = js.max_hemolysis_risk >= 0.50 ? 'text-hub font-bold' : 'text-gut font-semibold';
    const rowsHtml = (js.rows || []).slice(0, 12).map(r => `
      <tr>
        <td class="font-mono-num font-semibold">${escHtml(r.compound_name)}</td>
        <td class="text-[11px] text-muted">${escHtml(r.herb_ko)}</td>
        <td class="font-mono-num ${r.retained ? 'text-gut font-bold' : 'text-muted'}">${r.total_pct.toFixed(1)}%</td>
        <td class="font-mono-num">${r.hsp_ra}</td>
        <td class="font-mono-num">${r.retained ? r.mrgprx2_risk.toFixed(2) : '—'}</td>
        <td class="font-mono-num">${r.retained ? r.hemolysis_risk.toFixed(2) : '—'}</td>
        <td class="text-[11px]">${escHtml(r.retained ? r.safety_class.split('(')[0] : r.filter_status)}</td>
      </tr>
    `).join('');
    box.innerHTML = `
      <div class="flex flex-wrap items-center justify-between gap-2 border-b border-hairline pb-2">
        <div class="font-semibold text-ink">실시간 다중용매 추출 열역학 &amp; 제균주사액(0.22 &mu;m) 통과 예측</div>
        <span class="font-mono-num text-[11px] text-muted">HSP [&delta;D, &delta;P, &delta;H] = [${escHtml(hsp)}] MPa&frac12;</span>
      </div>
      <div class="grid grid-cols-2 sm:grid-cols-4 gap-2 pt-0.5 text-[11.5px]">
        <div class="subtle-box p-2"><div class="text-muted">제균여과 통과 성분</div><div class="font-mono-num font-bold text-[14px] text-ink">${js.n_retained} / ${js.n_total_records} 레코드</div></div>
        <div class="subtle-box p-2"><div class="text-muted">총 질량 추출 회수율</div><div class="font-mono-num font-bold text-[14px] text-ink">${js.mass_recovery_pct}%</div></div>
        <div class="subtle-box p-2"><div class="text-muted">MRGPRX2 비만세포 위험</div><div class="font-mono-num text-[13px] ${mrgColor}">${js.max_mrgprx2_risk} (${escHtml(js.max_mrgprx2_compound)})</div></div>
        <div class="subtle-box p-2"><div class="text-muted">사포닌 적혈구 용혈 위험</div><div class="font-mono-num text-[13px] ${hemColor}">${js.max_hemolysis_risk} (${escHtml(js.max_hemolysis_compound)})</div></div>
      </div>
      <div class="table-wrapper" style="max-block-size:185px;">
        <table class="data-table text-[11.5px]">
          <thead><tr><th>성분명</th><th>본초</th><th>주사액 회수율</th><th>HSP R_a</th><th>MRGPRX2</th><th>용혈</th><th>분획·안전 판정</th></tr></thead>
          <tbody>${rowsHtml}</tbody>
        </table>
      </div>
    `;
  } catch (_) {}
}

async function submitBuilderJob() {
  const fd = new FormData();
  fd.append('mode', BUILDER_MODE);
  if (BUILDER_MODE === 'formula') {
    fd.append('formula_slug', document.getElementById('formulaSelect').value);
    fd.append('processing', document.getElementById('formulaProc').value);
  } else if (BUILDER_MODE === 'single_herb') {
    fd.append('single_herb_slug', document.getElementById('singleHerbSelect').value);
    fd.append('single_herb_grams', document.getElementById('singleHerbGrams').value);
    fd.append('single_herb_proc', document.getElementById('singleHerbProc').value);
  } else if (BUILDER_MODE === 'custom_cart') {
    if (CART.length === 0 && CUSTOM_COMPOUNDS.length === 0) {
      showNoticeDialog('처방 구성 입력 확인', '자율 배합 모드에서는 본초 또는 외부 DB 성분을 최소 1종 이상 추가해 주세요.', 'error');
      return;
    }
    fd.append('cart_json', JSON.stringify(CART));
  } else if (BUILDER_MODE === 'injectable') {
    if (INJ_CART.length === 0 && CUSTOM_COMPOUNDS.length === 0) {
      showNoticeDialog('주사제·약침 원료 본초 확인', '주사제·약침 모드에서는 단일 또는 복수 원료 본초(또는 외부 DB 성분)를 최소 1종 이상 선택해 주세요.', 'error');
      return;
    }
    fd.append('cart_json', JSON.stringify(INJ_CART));
    fd.append('extraction_method', document.getElementById('injExtractMethod').value);
    fd.append('ethanol_pct', document.getElementById('injEthanolPct').value);
    fd.append('parenteral_subtype', document.getElementById('injSubRoute').value);
    fd.append('vehicle', document.getElementById('injVehicle').value);
    fd.append('injection_volume_ml', document.getElementById('injVolumeMl').value);
  } else if (BUILDER_MODE === 'federation_only') {
    if (CUSTOM_COMPOUNDS.length === 0) {
      showNoticeDialog('외부 DB 성분 적재 필요', 'LOTUS 식물 학명 조회 또는 PubChem 성분 검색으로 최소 1종 이상의 천연물 구조를 먼저 적재해 주세요.', 'error');
      return;
    }
  }
  fd.append('custom_compounds_json', JSON.stringify(CUSTOM_COMPOUNDS));
  fd.append('custom_slug', document.getElementById('customSlugInput').value);
  fd.append('n_ppi_perms', document.getElementById('nPermsInput').value);

  const sf = document.getElementById('scrnaUpload').files[0];
  const vf = document.getElementById('visiumUpload').files[0];
  if (sf) fd.append('scrna_file', sf);
  if (vf) fd.append('visium_file', vf);

  document.getElementById('jobBadge').textContent = 'RUNNING';
  document.getElementById('jobProgressBar').style.width = '10%';
  const res = await fetch('/api/jobs/submit', { method: 'POST', body: fd });
  const js = await res.json();
  pollJob(js.job_id);
}

async function pollJob(jobId) {
  const timer = setInterval(async () => {
    const res = await fetch(`/api/jobs/${jobId}`);
    if (!res.ok) return;
    const st = await res.json();
    document.getElementById('jobBadge').textContent = `${st.state.toUpperCase()} ${st.progress_pct || 0}%`;
    document.getElementById('jobStatusCard').textContent = st.message || '';
    document.getElementById('jobProgressBar').style.width = `${st.progress_pct || 10}%`;
    if (st.recent_log) document.getElementById('jobLogBox').textContent = st.recent_log;

    if (st.state === 'completed' || st.state === 'failed') {
      clearInterval(timer);
      if (st.state === 'completed' && st.herb_slug) {
        CURRENT_SLUG = st.herb_slug;
        await initPortal();
        switchTab('tab-overview');
      } else if (st.state === 'failed') {
        showNoticeDialog('파이프라인 실행 오류', st.message || '작업 로그를 확인해 주세요.', 'error');
      }
    }
  }, 1400);
}

async function loadSelectedReport() {
  const slug = document.getElementById('reportSelect').value;
  if (slug) { CURRENT_SLUG = slug; await loadReportData(slug); }
}

async function pushCurrentToCytoscapeDesktop() {
  if (!CURRENT_SLUG) return;
  const res = await fetch(`/api/cytoscape/push/${encodeURIComponent(CURRENT_SLUG)}`, { method: 'POST' });
  const js = await res.json();
  showNoticeDialog(
    js.ok !== false ? 'Cytoscape Desktop v3.10.3 연동' : 'Cytoscape 전송 안내',
    js.message || JSON.stringify(js),
    js.ok !== false ? 'hub' : 'warning'
  );
  await initPortal();
}

async function loadReportData(slug) {
  const res = await fetch(`/api/reports/${slug}/summary`);
  if (!res.ok) return;
  const d = await res.json();
  window.CURRENT_REPORT_BUNDLE = d;
  if (typeof refreshBionemoSelectorsFromReport === 'function') {
    refreshBionemoSelectorsFromReport(d);
  }
  const std = d.standard, str = d.strict;
  const s5 = std.stage5.results[0], s5_str = str.stage5.results[0];
  const s6 = std.stage6_factorial.results[0], s6_str = str.stage6_factorial.results[0];
  const s7d = std.stage7_deconv, s7d_str = str.stage7_deconv;
  const s8 = std.stage8_pk_admet || {};
  const s9 = std.stage9_koremap || {};

  document.getElementById('activeReportTitle').textContent = d.manifest.title_ko;
  document.getElementById('activeReportIndication').textContent = d.manifest.indication;

  document.getElementById('kpiStrip').innerHTML = `
    <div class="px-5 py-4 border-hairline">
      <div class="text-[11.5px] text-muted font-medium">L4 수렴 허브 / 전체 표적</div>
      <div class="font-mono-num text-[24px] font-bold text-ink mt-1">${std.stage4.n_convergent_dual_genes} <span class="text-[14px] font-normal text-muted">/ ${std.stage4.n_total_l4_genes}</span></div>
      <div class="text-[11.5px] text-gut mt-0.5">공표적 KEGG ${std.stage4.n_enriched_dual_pathways}개 (FDR&lt;0.05)</div>
    </div>
    <div class="px-5 py-4 border-hairline">
      <div class="text-[11.5px] text-muted font-medium">STRING 위상 분리도 (s_AB)</div>
      <div class="font-mono-num text-[24px] font-bold text-ink mt-1">${s5.s_AB_observed.toFixed(3)}</div>
      <div class="font-mono-num text-[11.5px] text-muted mt-0.5">Z = ${s5.z_score.toFixed(2)} &middot; p = ${s5.p_empirical_left.toFixed(4)}</div>
    </div>
    <div class="px-5 py-4 border-hairline">
      <div class="text-[11.5px] text-muted font-medium">2&times;2 전사체 Excess over Bliss</div>
      <div class="font-mono-num text-[24px] font-bold text-ink mt-1">+${s6.excess_over_bliss.toFixed(3)}</div>
      <div class="font-mono-num text-[11.5px] text-gut mt-0.5">ANOVA p = ${s6.anova_p_value.toExponential(2)}</div>
    </div>
    <div class="px-5 py-4 border-hairline">
      <div class="text-[11.5px] text-muted font-medium">Visium 비순환 보정 &theta;_syn</div>
      <div class="font-mono-num text-[24px] font-bold text-ink mt-1">+${s7d.theta_syn_covariate_adjusted.toFixed(4)}</div>
      <div class="font-mono-num text-[11.5px] text-muted mt-0.5">Block Boot p = ${s7d.theta_syn_p_boot.toFixed(4)}</div>
    </div>
    <div class="px-5 py-4 border-hairline">
      <div class="text-[11.5px] text-muted font-medium">Quad-Axis 질환 역전 (Q-TRS)</div>
      <div class="font-mono-num text-[24px] font-bold text-hub mt-1">${s9.top_reversal_trs !== undefined ? '+' + s9.top_reversal_trs.toFixed(3) : '—'}</div>
      <div class="text-[11.5px] text-muted mt-0.5 truncate" title="${(s9.top_repositioned_indication || '').replace('KORE-Map', 'Quad-Axis')}">${((s9.top_repositioned_indication || 'Stage 9 Ready').replace('KORE-Map', 'Quad-Axis')).split('(')[0]}</div>
    </div>
  `;

  const isInjReport = (d.manifest.administration_route === 'injectable');
  const pBanner = document.getElementById('parenteralOverviewBanner');
  if (pBanner) {
    if (isInjReport) {
      const exAud = d.manifest.extraction_audit_summary || {};
      const psSum = s8.parenteral_safety_summary || {};
      const hspTxt = (exAud.hsp_solvent || []).join(', ');
      pBanner.innerHTML = `
        <div class="flex flex-wrap items-center justify-between gap-2">
          <div><b>비경구 주사제 · 약침 추출 열역학 &amp; AI 안전성 감사</b> — <b>${escHtml(exAud.extraction_label_ko || '')}</b> <span class="font-mono-num text-[11.5px]">(HSP [${escHtml(hspTxt)}])</span> &middot; <b>${escHtml(exAud.route_label_ko || '')}</b> <span class="font-mono-num">(F_sys=${Math.round((exAud.f_sys || 0.85)*100)}%)</span></div>
          <span class="font-mono-num font-bold">${escHtml(psSum.parenteral_verdict || '')}</span>
        </div>
        <div class="mt-1 text-[12px]">
          제균여과(0.22 &mu;m) 통과 성분: <b class="font-mono-num">${exAud.n_retained_sterile_injectable ?? 0} / ${exAud.n_raw_constituent_rows ?? 0}</b> (회수율 <span class="font-mono-num">${exAud.overall_mass_recovery_pct ?? 0}%</span>) &nbsp;|&nbsp;
          MRGPRX2 비만세포 아나필락시스양 최대 위험도: <b class="font-mono-num">${psSum.max_mrgprx2_anaphylactoid_risk ?? 0}</b> (${escHtml(psSum.max_mrgprx2_compound || '-')}) &nbsp;|&nbsp;
          사포닌 적혈구 용혈 최대 위험도: <b class="font-mono-num">${psSum.max_saponin_hemolysis_risk ?? 0}</b> (${escHtml(psSum.max_hemolysis_compound || '-')}) &nbsp;|&nbsp;
          주사용수 무침전 안정도: <b class="font-mono-num">${psSum.wfi_reconstitution_stability ?? 1.0}</b>
        </div>
      `;
      pBanner.removeAttribute('hidden');
    } else {
      pBanner.setAttribute('hidden', '');
      pBanner.innerHTML = '';
    }
  }

  const s3RowLabel = isInjReport ? "Stage 3 국소 신경면역·담즙 제2축 조절 유전자" : "Stage 3 장내 미생물 축 조절 유전자";
  const s8RowLabel = isInjReport ? "Stage 8 최상위 장기 귀경 & 주사 안전성 판정" : "Stage 8 최상위 장기 귀경 & PK 상수작용";
  const s8NoteText = isInjReport && s8.parenteral_safety_summary
    ? s8.parenteral_safety_summary.parenteral_verdict
    : `무경고 ADMET 비율 ${((s8.clean_admet_fraction || 1)*100).toFixed(0)}%`;

  const cmpRows = [
    ["Stage 2 전신 표적 유전자 (용량-점유율 반영)", std.stage2.n_systemic_genes, str.stage2.n_systemic_genes, "Strict: Tier2 구조 유사도 예측 배제"],
    [s3RowLabel, std.stage3.n_gut_regulated_genes, str.stage3.n_gut_regulated_genes, `부호일관성 SCI = ${std.stage3.mean_sign_coherence_index.toFixed(3)}`],
    ["Stage 4 양익 직접 수렴 허브 (L4)", std.stage4.n_convergent_dual_genes, str.stage4.n_convergent_dual_genes, std.stage4.convergent_genes.slice(0,9).join(", ") || "-"],
    ["Stage 4 최상위 KEGG 경로 (PCSI)", `${std.stage4.top_synergy_pathway} (${std.stage4.top_pcsi_score.toFixed(4)})`, `${str.stage4.top_synergy_pathway} (${str.stage4.top_pcsi_score.toFixed(4)})`, "BH-FDR < 0.05 양익 공표적"],
    ["Stage 5 STRING v12.0 Menche s_AB", `${s5.s_AB_observed.toFixed(4)} (Z=${s5.z_score.toFixed(2)})`, `${s5_str.s_AB_observed.toFixed(4)} (Z=${s5_str.z_score.toFixed(2)})`, s5.topology_interpretation],
    ["Stage 6 Pseudobulk 2x2 Bliss EoB", `+${s6.excess_over_bliss.toFixed(4)} [${s6.eob_ci95_low.toFixed(3)}, ${s6.eob_ci95_high.toFixed(3)}]`, `+${s6_str.excess_over_bliss.toFixed(4)} [${s6_str.eob_ci95_low.toFixed(3)}, ${s6_str.eob_ci95_high.toFixed(3)}]`, s6.synergy_verdict],
    ["Stage 7 비순환 NNLS 공간 블록 부트스트랩", `+${s7d.theta_syn_covariate_adjusted.toFixed(4)} (p=${s7d.theta_syn_p_boot.toFixed(4)})`, `+${s7d_str.theta_syn_covariate_adjusted.toFixed(4)} (p=${s7d_str.theta_syn_p_boot.toFixed(4)})`, s7d.verdict],
    [s8RowLabel, s8.top_organ_tropism ? `${s8.top_organ_tropism} (${s8.top_organ_score.toFixed(3)})` : "-", isInjReport && s8.parenteral_safety_summary ? `MRGPRX2=${s8.parenteral_safety_summary.max_mrgprx2_anaphylactoid_risk} · 용혈=${s8.parenteral_safety_summary.max_saponin_hemolysis_risk}` : (s8.pk_synergy_composite !== undefined ? `PK Composite = ${s8.pk_synergy_composite.toFixed(3)}` : "-"), s8NoteText],
    ["Stage 9 Quad-Axis 최상위 역전 적응증", (s9.top_repositioned_indication || "-").replace("KORE-Map", "Quad-Axis"), s9.top_reversal_trs !== undefined ? `Q-TRS = +${s9.top_reversal_trs.toFixed(4)} (FDR=${s9.top_reversal_fdr})` : "-", `유의 역전 질환군 ${s9.n_significant_indications_fdr05 || 0}개`]
  ];
  document.querySelector('#auditCompareTbl tbody').innerHTML = cmpRows.map(r =>
    `<tr><th scope="row" class="font-semibold">${r[0]}</th><td data-label="Standard" class="font-mono-num">${r[1]}</td><td data-label="Strict" class="font-mono-num">${r[2]}</td><td data-label="과학적 판정" class="text-muted">${r[3]}</td></tr>`
  ).join('');

  document.querySelector('#l4Table tbody').innerHTML = d.tables.stage4_l4_genes.map(r =>
    `<tr><th scope="row" class="font-mono-num font-bold">${r.gene_symbol}</th><td data-label="Role" class="text-[11.5px]">${r.axis_role}</td><td data-label="P_sys" class="font-mono-num">${Number(r.p_sys).toFixed(3)}</td><td data-label="P_gut" class="font-mono-num">${Number(r.p_gut).toFixed(3)}</td><td data-label="Harmonic" class="font-mono-num font-semibold">${Number(r.harmonic_synergy_score).toFixed(3)}</td><td data-label="Concordance" class="text-[11.5px] text-muted">${r.sign_concordance}</td></tr>`
  ).join('');

  document.querySelector('#l5Table tbody').innerHTML = d.tables.stage4_l5_kegg.map(r =>
    `<tr><th scope="row" class="font-mono-num font-semibold">${r.pathway_id}</th><td data-label="Pathway">${r.pathway_name}</td><td data-label="Sys" class="font-mono-num">${r.n_sys_hits}</td><td data-label="Gut" class="font-mono-num">${r.n_gut_hits}</td><td data-label="Hub" class="font-mono-num font-semibold text-hub">${r.n_shared_convergent_hits}</td><td data-label="PCSI" class="font-mono-num font-bold">${Number(r.pcsi_score).toFixed(4)}</td><td data-label="FDR" class="font-mono-num">${Number(r.fdr_union).toExponential(2)}</td></tr>`
  ).join('');

  document.querySelector('#s1Table tbody').innerHTML = d.tables.stage1_compounds.map(r =>
    `<tr><th scope="row" class="font-mono-num font-semibold">${r.compound_name}</th><td data-label="계보">${r.source_type}</td><td data-label="기원 약재" class="text-[11.5px]">${r.herb_source}</td><td data-label="분류" class="text-[11.5px]">${r.glycoside_class}</td><td data-label="MW" class="font-mono-num">${r.MW}</td><td data-label="TPSA" class="font-mono-num">${r.TPSA}</td><td data-label="QED" class="font-mono-num">${r.QED}</td><td data-label="ADME" class="font-mono-num">${r.ADME_Pass}</td><td data-label="배정 Tier" class="font-mono-num text-[11.5px] font-semibold">${r.compound_tier}</td></tr>`
  ).join('');

  document.querySelector('#s3Table tbody').innerHTML = d.tables.stage3_gut_genes.map(r =>
    `<tr><th scope="row" class="font-mono-num font-bold">${r.gene_symbol}</th><td data-label="P_gut" class="font-mono-num">${Number(r.gut_prob).toFixed(3)}</td><td data-label="순 부호" class="font-mono-num">${Number(r.gut_signed_score).toFixed(3)}</td><td data-label="SCI" class="font-mono-num font-semibold">${Number(r.sign_coherence_index).toFixed(3)}</td><td data-label="경로수" class="font-mono-num">${r.n_paths}</td><td data-label="핵심 균주" class="text-[11.5px]">${r.top_microbes}</td><td data-label="신호 대사체" class="text-[11.5px]">${r.top_metabolites}</td></tr>`
  ).join('');

  const s8Head = document.querySelector('#s8Table thead tr');
  if (s8Head) {
    s8Head.innerHTML = isInjReport
      ? `<th scope="col">성분명</th><th scope="col">수율%</th><th scope="col">MRGPRX2</th><th scope="col">용혈위험</th><th scope="col">hERG</th><th scope="col">BBB</th><th scope="col">비경구 안전 판정</th>`
      : `<th scope="col">성분명</th><th scope="col">MW</th><th scope="col">WLOGP</th><th scope="col">Brenk</th><th scope="col">hERG</th><th scope="col">BBB</th><th scope="col">판정</th>`;
  }
  document.querySelector('#s8Table tbody').innerHTML = (d.tables.stage8_admet || []).map(r =>
    isInjReport
      ? `<tr><th scope="row" class="font-mono-num font-semibold">${r.compound_name}</th><td data-label="수율%" class="font-mono-num">${r.Extraction_Yield_Pct !== undefined ? Number(r.Extraction_Yield_Pct).toFixed(1)+'%' : '-'}</td><td data-label="MRGPRX2" class="font-mono-num">${r.MRGPRX2_Anaphylactoid_Risk !== undefined ? Number(r.MRGPRX2_Anaphylactoid_Risk).toFixed(2) : '-'}</td><td data-label="용혈위험" class="font-mono-num">${r.Saponin_Hemolysis_Risk !== undefined ? Number(r.Saponin_Hemolysis_Risk).toFixed(2) : '-'}</td><td data-label="hERG" class="font-mono-num">${r.hERG_Risk_Flag}</td><td data-label="BBB" class="font-mono-num">${r.BBB_Penetrant_Likely}</td><td data-label="판정" class="text-[11.5px]">${r.Safety_Classification}</td></tr>`
      : `<tr><th scope="row" class="font-mono-num font-semibold">${r.compound_name}</th><td data-label="MW" class="font-mono-num">${r.MW}</td><td data-label="WLOGP" class="font-mono-num">${r.WLOGP}</td><td data-label="Brenk" class="font-mono-num">${r.Brenk_Alerts}</td><td data-label="hERG" class="font-mono-num">${r.hERG_Risk_Flag}</td><td data-label="BBB" class="font-mono-num">${r.BBB_Penetrant_Likely}</td><td data-label="판정" class="text-[11.5px]">${r.Safety_Classification}</td></tr>`
  ).join('');

  document.querySelector('#s9Table tbody').innerHTML = (d.tables.stage9_koremap || []).map(r =>
    `<tr><th scope="row" class="font-semibold">${String(r.indication_cohort || '').replace('KORE-Map', 'Quad-Axis')}</th><td data-label="역전점수(Q-TRS)" class="font-mono-num font-bold">${Number(r.reversal_score_trs).toFixed(4)}</td><td data-label="Z" class="font-mono-num">${r.z_score}</td><td data-label="BH-FDR" class="font-mono-num">${r.fdr_bh}</td><td data-label="역전 유전자" class="font-mono-num text-[11px]">${r.reversed_genes}</td></tr>`
  ).join('');

  const s9OrgBody = document.querySelector('#s9OrganoidTable tbody');
  if (s9OrgBody) {
    const orgEv = d.human_organoid_evidence || [];
    s9OrgBody.innerHTML = orgEv.length ? orgEv.map(ev => `
      <tr>
        <th scope="row" class="font-mono-num text-[11.5px] whitespace-nowrap">
          <a href="${escHtml(ev.raw_data_url)}" target="_blank" rel="noopener noreferrer" class="text-sys underline font-bold">${escHtml(ev.primary_accession)}</a>
          <div class="text-[10px] text-muted">${escHtml((ev.raw_accessions || []).slice(1, 3).join(', '))}${ev.n_samples ? ` · n=${ev.n_samples}` : ''}</div>
        </th>
        <td data-label="인간 모델" class="text-[11.5px]">
          <div class="font-semibold text-ink">${escHtml(ev.organ_system_ko)}</div>
          <div class="text-[10.5px] text-gut font-semibold">${escHtml(ev.donor_origin)}</div>
        </td>
        <td data-label="검증 소재" class="text-[11.5px]">
          <div class="font-semibold">${escHtml(ev.formula_or_agent_ko)}</div>
          <div class="text-[10.5px] text-muted">${escHtml(ev.assay_type)} (${ev.year})</div>
        </td>
        <td data-label="정합도" class="font-mono-num text-[11px]">
          <div class="font-bold text-gut">HOTCS ${Number(ev.hotcs_direction_concordance || 0).toFixed(2)} · Score ${Number(ev.relevance_score || 0).toFixed(2)}</div>
          <div class="text-[10.5px] text-ink">${escHtml(ev.match_rationale_ko || '')}</div>
        </td>
        <td data-label="실증 결과" class="text-[11.5px] max-w-[380px]">
          <div class="text-ink">${escHtml(ev.key_finding_ko)}</div>
          <div class="text-[10.5px] text-muted mt-0.5">가드레일: ${escHtml(ev.translational_guardrail_ko)}</div>
        </td>
      </tr>
    `).join('') : `<tr><td colspan="5" class="text-muted text-[12px]">현재 코호트와 직접 매칭되는 오르가노이드 생데이터가 없습니다. '전체 생데이터 탐색'에서 28+ 코퍼스를 조회할 수 있습니다.</td></tr>`;
  }

  const ts = Date.now();
  const rMeta = CATALOG.completed_reports.find(x => x.slug === slug) || {};
  const ext = rMeta.has_svg ? 'svg' : 'png';
  document.getElementById('cytoStudioIframe').src = rMeta.has_pub_figs
    ? `/reports/${slug}/file/cytoscape_web_studio.html?t=${ts}`
    : `/reports/${slug}/file/dual_wing_interactive.html?t=${ts}`;
  if (rMeta.has_pub_figs) {
    document.getElementById('sankeyIframe').src = `/reports/${slug}/file/sankey_mechanism_flow.html?t=${ts}`;
    document.getElementById('imgKeggPub').src = `/reports/${slug}/file/kegg_enrichment_publication.${ext}?t=${ts}`;
    document.getElementById('keggMapIframe').src = `/reports/${slug}/file/kegg_official_map_viewer.html?t=${ts}`;
    document.getElementById('imgStringPub').src = `/reports/${slug}/file/string_ppi_publication.${ext}?t=${ts}`;
    document.getElementById('imgHeatmapPub').src = `/reports/${slug}/file/dual_axis_heatmap_matrix.${ext}?t=${ts}`;
  }
  if (rMeta.has_stage89) {
    document.getElementById('imgStage8').src = `/reports/${slug}/file/stage8_pk_admet_tropism.${ext}?t=${ts}`;
    document.getElementById('imgStage9').src = `/reports/${slug}/file/stage9_koremap_disease_reversal.${ext}?t=${ts}`;
  }
  if (rMeta.has_tutorial) {
    document.getElementById('tutorialIframe').src = `/reports/${slug}/file/academic_tutorial_report.html?t=${ts}`;
    document.getElementById('downloadKmdTutBtn').href = rMeta.has_dual_tutorials
      ? `/reports/${slug}/file/tutorial_kmd_traditional.html`
      : `/reports/${slug}/file/academic_tutorial_report.html`;
    document.getElementById('downloadBioTutBtn').href = rMeta.has_dual_tutorials
      ? `/reports/${slug}/file/tutorial_bioscience_omics.html`
      : `/reports/${slug}/file/academic_tutorial_report.html`;
  }

  document.getElementById('imgStage6').src = `/reports/${slug}/file/transcriptomic_2x2_interaction.${ext}?t=${ts}`;
  document.getElementById('imgStage7a').src = `/reports/${slug}/file/visium_spatial_gradient.${ext}?t=${ts}`;
  document.getElementById('imgStage7b').src = `/reports/${slug}/file/visium_deconv_block_bootstrap.${ext}?t=${ts}`;

  document.getElementById('fullReportIframe').src = `/reports/${slug}/file/synergy_report.html?t=${ts}`;
  document.getElementById('downloadReportBtn').href = `/reports/${slug}/file/synergy_report.html`;
  document.getElementById('downloadMsBtn').href = `/reports/${slug}/file/manuscript_draft.md`;

  const aud = d.pmid_audit || {};
  document.getElementById('pmidAuditBanner').textContent = aud.audit_passed
    ? `✓ PMID & Numerical Integrity Audit PASSED — Verified PMIDs: [${(aud.verified_pmids || []).join(', ')}] · Unverified PMIDs: 0 · Pipeline Metric Match: 100%`
    : `Manuscript Audit Pending`;
  document.getElementById('manuscriptBox').textContent = d.manuscript_md_text || "";
  if (NATURE_RADAR_OVERVIEW || document.getElementById('tab-nature-radar')?.classList.contains('active')) {
    loadNatureRadarAudit(slug);
  }
}

/* ============================================================================
 * Interactive Mobile-Responsive Zoom/Pan Formula Lineage Atlas & Comparator
 * ============================================================================ */
let ATLAS_DATA = null;
let ATLAS_TRADITION = 'shanghan';
let ATLAS_TRANSFORM = { scale: 1.0, tx: 0.0, ty: 0.0 };
let ATLAS_PANZOOM_BOUND = false;
let ATLAS_REQ_SEQ = 0;

function escHtml(s) {
  return String(s ?? '').replace(/[&<>"']/g, ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
}

async function ensureAtlasLoaded() {
  if (!ATLAS_DATA) {
    await loadFormulaAtlas('shanghan');
  }
}

function getAtlasCanvasSize() {
  const c = (ATLAS_DATA && ATLAS_DATA.canvas) || {};
  return { w: Number(c.width || 2440), h: Number(c.height || 1720) };
}

async function loadFormulaAtlas(tradition) {
  const normTrad = tradition === 'guoyi' ? 'modern_clinical' : tradition;
  const reqSeq = ++ATLAS_REQ_SEQ;
  ATLAS_TRADITION = normTrad;
  const tabBtns = document.querySelectorAll('#atlasTraditionTablist [role="tab"]');
  tabBtns.forEach(btn => {
    const active = btn.getAttribute('data-trad') === normTrad;
    btn.setAttribute('aria-selected', active ? 'true' : 'false');
    btn.setAttribute('tabindex', active ? '0' : '-1');
    if (active && typeof btn.scrollIntoView === 'function') {
      try { btn.scrollIntoView({ block: 'nearest', inline: 'nearest' }); } catch (_) {}
    }
  });
  const res = await fetch('/api/formulas/atlas?tradition=' + encodeURIComponent(normTrad));
  const js = await res.json();
  if (reqSeq !== ATLAS_REQ_SEQ || !js.ok) return;
  ATLAS_DATA = js;

  const { w: cw, h: ch } = getAtlasCanvasSize();
  const svgEl = document.getElementById('atlasSvg');
  if (svgEl) svgEl.setAttribute('viewBox', `0 0 ${cw} ${ch}`);
  resetAtlasView();

  // Populate family filter
  const famSel = document.getElementById('atlasFamilyFilter');
  famSel.innerHTML = `<option value="ALL">전체 계보 군집 보기 (${js.node_count}방 · ${(js.sectors || []).length}군집)</option>` +
    (js.sectors || []).map(s => `<option value="${escHtml(s.family)}">${escHtml(s.family)} (${s.count}방)</option>`).join('');

  // Populate preset comparison strip
  const pStrip = document.getElementById('atlasPresetStrip');
  pStrip.innerHTML = (js.featured_pairs || []).map((p, idx) =>
    `<button type="button" class="preset-chip ${idx === 0 ? 'active' : ''}" onclick="selectAtlasPreset('${p.base}', '${p.target}', this)">${escHtml(p.title)}</button>`
  ).join('');

  // Populate Base A / Target B selects sorted alphabetically by short_name
  const sortedNodes = [...(js.nodes || [])].sort((a, b) => a.short_name.localeCompare(b.short_name, 'ko'));
  const optsHtml = sortedNodes.map(n =>
    `<option value="${escHtml(n.slug)}">${escHtml(n.short_name)} (${escHtml(n.family)})</option>`
  ).join('');
  document.getElementById('cmpBaseSelect').innerHTML = optsHtml;
  document.getElementById('cmpTargetSelect').innerHTML = optsHtml;

  const tradLabelMap = { shanghan: '상한금궤', sasang: '동의수세보원 사상', wenbing: '온병 4대경전 전수', modern_clinical: '현대 전문임상 10인 전집', guoyi: '현대 전문임상 10인 전집' };
  document.getElementById('atlasStatsBadge').textContent =
    `${tradLabelMap[normTrad] || normTrad} ${js.node_count}개 처방 · ${(js.sectors || []).length}개 계보 군집 · ${js.edge_count}개 무순환 계보선`;

  const fp0 = (js.featured_pairs && js.featured_pairs[0]) || null;
  if (fp0) {
    document.getElementById('cmpBaseSelect').value = fp0.base;
    document.getElementById('cmpTargetSelect').value = fp0.target;
  }

  renderAtlasSvg();
  initAtlasPanZoom();
  await runPairComparison(false);
}

function applyAtlasTransform() {
  const g = document.getElementById('atlasWorldGroup');
  if (!g) return;
  g.setAttribute('transform', `translate(${ATLAS_TRANSFORM.tx.toFixed(1)}, ${ATLAS_TRANSFORM.ty.toFixed(1)}) scale(${ATLAS_TRANSFORM.scale.toFixed(3)})`);
  const zb = document.getElementById('atlasZoomBadge');
  if (zb) zb.textContent = `${Math.round(ATLAS_TRANSFORM.scale * 100)}%`;
}

function resetAtlasView() {
  ATLAS_TRANSFORM = { scale: 1.0, tx: 0.0, ty: 0.0 };
  applyAtlasTransform();
}

function zoomAtlasBy(factor, cxVb = null, cyVb = null) {
  const { w: cw, h: ch } = getAtlasCanvasSize();
  const cx = cxVb === null ? cw / 2 : cxVb;
  const cy = cyVb === null ? ch / 2 : cyVb;
  const oldS = ATLAS_TRANSFORM.scale;
  const newS = Math.min(4.8, Math.max(0.45, oldS * factor));
  const ratio = newS / oldS;
  ATLAS_TRANSFORM.tx = cx - ratio * (cx - ATLAS_TRANSFORM.tx);
  ATLAS_TRANSFORM.ty = cy - ratio * (cy - ATLAS_TRANSFORM.ty);
  ATLAS_TRANSFORM.scale = newS;
  applyAtlasTransform();
}

function focusViewBoxRect(minX, minY, maxX, maxY) {
  const { w: cw, h: ch } = getAtlasCanvasSize();
  const w = Math.max(320, (maxX - minX) + 300);
  const h = Math.max(240, (maxY - minY) + 230);
  const sc = Math.min(3.4, Math.max(0.65, Math.min(cw / w, ch / h)));
  const midX = (minX + maxX) / 2;
  const midY = (minY + maxY) / 2;
  ATLAS_TRANSFORM.scale = sc;
  ATLAS_TRANSFORM.tx = (cw / 2) - midX * sc;
  ATLAS_TRANSFORM.ty = (ch / 2) - midY * sc;
  applyAtlasTransform();
}

function focusSelectedPairOnAtlas() {
  if (!ATLAS_DATA) return;
  const bSlug = document.getElementById('cmpBaseSelect').value;
  const tSlug = document.getElementById('cmpTargetSelect').value;
  const nMap = Object.fromEntries(ATLAS_DATA.nodes.map(n => [n.slug, n]));
  const na = nMap[bSlug], nb = nMap[tSlug];
  if (na && nb) {
    focusViewBoxRect(Math.min(na.x, nb.x), Math.min(na.y, nb.y), Math.max(na.x, nb.x), Math.max(na.y, nb.y));
  } else if (na) {
    focusViewBoxRect(na.x - 90, na.y - 70, na.x + 90, na.y + 70);
  }
}

function focusAtlasFamily(fam) {
  if (!ATLAS_DATA) return;
  if (fam === 'ALL') { resetAtlasView(); return; }
  const sec = (ATLAS_DATA.sectors || []).find(s => s.family === fam);
  if (sec) {
    focusViewBoxRect(sec.cx - sec.rx, sec.cy - sec.ry, sec.cx + sec.rx, sec.cy + sec.ry);
  }
}

function searchAtlasNode(query) {
  if (!ATLAS_DATA) return;
  const q = String(query || '').trim().toLowerCase();
  if (q.length < 2) return;
  const hit = ATLAS_DATA.nodes.find(n =>
    n.short_name.toLowerCase().includes(q) ||
    n.title_ko.toLowerCase().includes(q) ||
    (n.hanja_name || '').toLowerCase().includes(q)
  );
  if (hit) {
    onAtlasNodeClick(hit.slug);
    focusViewBoxRect(hit.x - 140, hit.y - 110, hit.x + 140, hit.y + 110);
  }
}

function selectAtlasPreset(baseSlug, targetSlug, btnEl) {
  document.querySelectorAll('#atlasPresetStrip .preset-chip').forEach(b => b.classList.remove('active'));
  if (btnEl) btnEl.classList.add('active');
  document.getElementById('cmpBaseSelect').value = baseSlug;
  document.getElementById('cmpTargetSelect').value = targetSlug;
  runPairComparison(true);
}

function swapComparePair() {
  const bEl = document.getElementById('cmpBaseSelect');
  const tEl = document.getElementById('cmpTargetSelect');
  const tmp = bEl.value;
  bEl.value = tEl.value;
  tEl.value = tmp;
  runPairComparison(false);
}

function renderAtlasSvg() {
  if (!ATLAS_DATA) return;
  const secLayer = document.getElementById('atlasSectorLayer');
  const edgeLayer = document.getElementById('atlasEdgeLayer');
  const nodeLayer = document.getElementById('atlasNodeLayer');
  const bSlug = document.getElementById('cmpBaseSelect').value;
  const tSlug = document.getElementById('cmpTargetSelect').value;
  const nMap = Object.fromEntries(ATLAS_DATA.nodes.map(n => [n.slug, n]));

  // 1. Sector territorial halos (overlapping Venn-like relationship clouds)
  secLayer.innerHTML = (ATLAS_DATA.sectors || []).map(s => `
    <g>
      <ellipse cx="${s.cx}" cy="${s.cy}" rx="${s.rx}" ry="${s.ry}" fill="${s.color}" fill-opacity="0.045" stroke="${s.color}" stroke-opacity="0.24" stroke-width="1.6" stroke-dasharray="6,5"/>
      <text x="${s.cx}" y="${Math.max(26, s.cy - s.ry + 22).toFixed(1)}" text-anchor="middle" font-size="14" font-weight="800" fill="${s.color}" opacity="0.90" paint-order="stroke" stroke="#FFFFFF" stroke-width="3.5" stroke-linejoin="round">${escHtml(s.family)} (${s.count}방)</text>
    </g>
  `).join('');

  // 2. Directed lineage & cross-cluster hybrid relationship edges (restored pre-v5.2 organic network style)
  edgeLayer.innerHTML = (ATLAS_DATA.edges || []).map((e) => {
    const u = nMap[e.source], v = nMap[e.target];
    if (!u || !v) return '';
    const isSelectedEdge = (e.source === bSlug && e.target === tSlug) || (e.source === tSlug && e.target === bSlug);
    const isIncident = (e.source === bSlug || e.target === bSlug || e.source === tSlug || e.target === tSlug);
    const isCrossSector = u.family !== v.family;
    const dx = v.x - u.x, dy = v.y - u.y;
    const mx = (u.x + v.x) / 2 - dy * 0.08;
    const my = (u.y + v.y) / 2 + dx * 0.08;
    const stroke = isSelectedEdge ? '#C84B31' : (isIncident ? '#3C5488' : (isCrossSector ? '#64748B' : '#94A3B8'));
    const sw = isSelectedEdge ? 3.4 : (isIncident ? 2.15 : (isCrossSector ? 1.25 : 1.15));
    const op = isSelectedEdge ? 1.0 : (isIncident ? 0.90 : (isCrossSector ? 0.46 : 0.42));
    const marker = isSelectedEdge ? 'url(#atlasArrowActive)' : 'url(#atlasArrow)';
    const showBadge = isSelectedEdge || (isIncident && (e.curated || isCrossSector));
    const lbl = escHtml((e.label || '').slice(0, 22));
    const bw = Math.max(66, lbl.length * 8.6 + 16);
    return `
      <g class="cursor-pointer" onclick="onAtlasEdgeClick('${e.source}', '${e.target}', event)">
        <path d="M ${u.x} ${u.y} Q ${mx.toFixed(1)} ${my.toFixed(1)} ${v.x} ${v.y}" fill="none" stroke="transparent" stroke-width="14"/>
        <path d="M ${u.x} ${u.y} Q ${mx.toFixed(1)} ${my.toFixed(1)} ${v.x} ${v.y}" fill="none" stroke="${stroke}" stroke-width="${sw}" stroke-opacity="${op}" marker-end="${marker}"/>
        ${showBadge ? `<rect x="${(mx - bw/2).toFixed(1)}" y="${(my - 10).toFixed(1)}" width="${bw.toFixed(1)}" height="19" rx="9.5" fill="#FFFFFF" stroke="${stroke}" stroke-width="1.3"/><text x="${mx.toFixed(1)}" y="${(my + 3.2).toFixed(1)}" text-anchor="middle" font-size="9.5" font-weight="700" fill="${stroke}">${lbl}</text>` : ''}
      </g>
    `;
  }).join('');

  // 3. Prescription nodes
  nodeLayer.innerHTML = (ATLAS_DATA.nodes || []).map(n => {
    const isBase = n.slug === bSlug;
    const isTarget = n.slug === tSlug;
    const r = n.is_root ? 12.5 : (isBase || isTarget ? 11.0 : 7.2);
    const fill = isBase ? '#3C5488' : (isTarget ? '#C84B31' : (n.is_root ? '#1F242D' : '#FFFFFF'));
    const stroke = isBase ? '#1E3A8A' : (isTarget ? '#9B2C2C' : n.color);
    const sw = (isBase || isTarget || n.is_root) ? 2.8 : 1.8;
    const lblWeight = (isBase || isTarget || n.is_root) ? '800' : '600';
    const lblSize = (isBase || isTarget) ? '12.5' : (n.is_root ? '12' : '9.8');
    const lblColor = isBase ? '#1E3A8A' : (isTarget ? '#9B2C2C' : '#1F242D');
    const halo = (isBase || isTarget)
      ? `<circle cx="0" cy="0" r="${r + 6}" fill="none" stroke="${isBase ? '#3C5488' : '#C84B31'}" stroke-width="2" stroke-dasharray="3,2"/>`
      : '';
    const repDot = n.has_report
      ? `<circle cx="${(r - 1).toFixed(1)}" cy="${(-r + 1).toFixed(1)}" r="3.4" fill="#1F7A6E" stroke="#FFFFFF" stroke-width="1"/>`
      : '';
    return `
      <g transform="translate(${n.x}, ${n.y})" class="cursor-pointer" onclick="onAtlasNodeClick('${n.slug}', event)">
        <title>${escHtml(n.short_name)} (${escHtml(n.family)}) — ${escHtml(n.book_dosage_raw || n.dose_summary)}</title>
        ${halo}
        <circle cx="0" cy="0" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${sw}"/>
        ${repDot}
        <text x="0" y="${(r + 12.5).toFixed(1)}" text-anchor="middle" font-size="${lblSize}" font-weight="${lblWeight}" fill="${lblColor}" paint-order="stroke" stroke="#FFFFFF" stroke-width="3.2" stroke-linejoin="round">${escHtml(n.short_name)}</text>
      </g>
    `;
  }).join('');
}

function onAtlasEdgeClick(srcSlug, dstSlug, ev) {
  if (ev) ev.stopPropagation();
  document.getElementById('cmpBaseSelect').value = srcSlug;
  document.getElementById('cmpTargetSelect').value = dstSlug;
  runPairComparison(false);
}

function onAtlasNodeClick(clickedSlug, ev) {
  if (ev) ev.stopPropagation();
  if (!ATLAS_DATA) return;
  const curBase = document.getElementById('cmpBaseSelect').value;
  // Find if clickedSlug is directly connected to curBase
  const direct = ATLAS_DATA.edges.some(e =>
    (e.source === curBase && e.target === clickedSlug) || (e.target === curBase && e.source === clickedSlug)
  );
  if (direct && clickedSlug !== curBase) {
    document.getElementById('cmpTargetSelect').value = clickedSlug;
  } else {
    // Find incoming lineage parent of clickedSlug so one tap immediately reveals its derivation!
    const incoming = ATLAS_DATA.edges.find(e => e.target === clickedSlug);
    if (incoming) {
      document.getElementById('cmpBaseSelect').value = incoming.source;
      document.getElementById('cmpTargetSelect').value = clickedSlug;
    } else {
      const outgoing = ATLAS_DATA.edges.find(e => e.source === clickedSlug);
      if (outgoing) {
        document.getElementById('cmpBaseSelect').value = clickedSlug;
        document.getElementById('cmpTargetSelect').value = outgoing.target;
      } else if (clickedSlug !== curBase) {
        document.getElementById('cmpTargetSelect').value = clickedSlug;
      }
    }
  }
  runPairComparison(false);
}

async function runPairComparison(autoFocus = false) {
  const baseSlug = document.getElementById('cmpBaseSelect').value;
  const targetSlug = document.getElementById('cmpTargetSelect').value;
  if (!baseSlug || !targetSlug) return;
  renderAtlasSvg();
  if (autoFocus) focusSelectedPairOnAtlas();

  const box = document.getElementById('atlasCompareBody');
  const res = await fetch(`/api/formulas/compare?base=${encodeURIComponent(baseSlug)}&target=${encodeURIComponent(targetSlug)}`);
  const js = await res.json();
  if (!js.ok) {
    box.innerHTML = `<div class="text-hub">${escHtml(js.error || '비교 오류')}</div>`;
    return;
  }

  const cm = js.commentary || {};
  const df = js.diff || {};
  const ws = js.wing_shift || {};

  // Build unified gram comparison rows across all herbs in A U B
  const allRows = [
    ...(df.added_herbs || []).map(x => ({ ...x, tag: '+가미', col: '#1F7A6E', bg: '#E6F4F1' })),
    ...(df.removed_herbs || []).map(x => ({ ...x, tag: '−거제', col: '#C84B31', bg: '#FDECEC' })),
    ...(df.dose_changed_herbs || []).map(x => ({ ...x, tag: `⇅${x.fold_ratio}×`, col: '#3C5488', bg: '#EEF2F9' })),
    ...(df.unchanged_herbs || []).map(x => ({ ...x, tag: '공통', col: '#64748B', bg: '#F1F5F9' })),
  ];
  const maxG = Math.max(12, ...allRows.map(r => Math.max(r.base_grams || 0, r.target_grams || 0)));

  const herbBarsHtml = allRows.map(r => {
    const wA = ((r.base_grams || 0) / maxG * 100).toFixed(1);
    const wB = ((r.target_grams || 0) / maxG * 100).toFixed(1);
    const yjHint = (r.tag !== '공통' && r.yakjing_juchi)
      ? `<div class="text-[11px] text-muted pl-1 mt-0.5">└ 《약징》 <b>${escHtml(r.herb_name)}</b>: ${escHtml(r.yakjing_juchi)}</div>`
      : '';
    return `
      <div class="py-1 border-b border-hairline last:border-none">
        <div class="grid grid-cols-12 items-center gap-1.5 text-[11.5px]">
          <div class="col-span-4 font-semibold truncate flex items-center gap-1">
            <span style="background:${r.bg};color:${r.col};padding:1px 6px;border-radius:999px;font-size:10px;font-weight:800;">${escHtml(r.tag)}</span>
            <span>${escHtml(r.herb_name)}</span>
          </div>
          <div class="col-span-5 space-y-1">
            <div class="h-1.5 bg-[#EDF2F7] rounded overflow-hidden"><div style="width:${wA}%;background:#3C5488;height:100%;"></div></div>
            <div class="h-1.5 bg-[#EDF2F7] rounded overflow-hidden"><div style="width:${wB}%;background:#C84B31;height:100%;"></div></div>
          </div>
          <div class="col-span-3 text-right font-mono-num text-[11px]">
            <span class="text-[#3C5488]">${r.base_grams}g</span> &rarr; <b class="text-[#C84B31]">${r.target_grams}g</b>
          </div>
        </div>
        ${yjHint}
      </div>
    `;
  }).join('');

  const geneBarsHtml = (js.gene_deltas || []).slice(0, 8).map(g => {
    const pct = Math.min(48, Math.abs(g.delta) * 90).toFixed(1);
    const pos = g.delta >= 0;
    const col = pos ? '#1F7A6E' : '#C84B31';
    const posStyle = pos ? `left:50%;width:${pct}%;` : `left:${(50 - Number(pct)).toFixed(1)}%;width:${pct}%;`;
    return `
      <div class="grid grid-cols-12 items-center gap-1.5 text-[11px]">
        <div class="col-span-3 font-mono-num font-bold">${escHtml(g.gene)}</div>
        <div class="col-span-6 relative h-2.5 bg-[#EDF0F5] rounded overflow-hidden">
          <div style="position:absolute;left:50%;top:0;bottom:0;width:1px;background:#94A3B8;"></div>
          <div style="position:absolute;top:1px;bottom:1px;${posStyle}background:${col};border-radius:2px;"></div>
        </div>
        <div class="col-span-3 text-right font-mono-num font-semibold" style="color:${col};">${g.delta >= 0 ? '+' : ''}${g.delta.toFixed(3)}</div>
      </div>
    `;
  }).join('');

  const organHtml = (js.organ_comparison || []).map(o => {
    const wA = Math.min(100, o.base_score * 115).toFixed(1);
    const wB = Math.min(100, o.target_score * 115).toFixed(1);
    const dCol = o.delta >= 0.005 ? '#1F7A6E' : (o.delta <= -0.005 ? '#C84B31' : 'var(--muted)');
    return `
      <div class="grid grid-cols-12 items-center gap-1.5 text-[11px]">
        <div class="col-span-4 truncate font-medium">${escHtml(o.organ_ko)}</div>
        <div class="col-span-5 space-y-0.5">
          <div class="h-1.5 bg-[#EDF2F7] rounded overflow-hidden"><div style="width:${wA}%;background:#3C5488;height:100%;"></div></div>
          <div class="h-1.5 bg-[#EDF2F7] rounded overflow-hidden"><div style="width:${wB}%;background:#C84B31;height:100%;"></div></div>
        </div>
        <div class="col-span-3 text-right font-mono-num" style="color:${dCol};">${o.delta >= 0 ? '+' : ''}${o.delta.toFixed(3)}</div>
      </div>
    `;
  }).join('');

  const hasPrebuiltB = (CATALOG.completed_reports || []).some(r => r.slug === js.target.slug);
  const actionBtnB = hasPrebuiltB
    ? `<button type="button" class="btn-obsidian w-full justify-center text-[12px]" onclick="openPrebuiltFromAtlas('${js.target.slug}')"><span class="ms-icon" aria-hidden="true">visibility</span><span>${escHtml(js.target.short_name)} 완성된 10단계 리포트·튜토리얼 즉시 열기</span></button>`
    : `<button type="button" class="btn-obsidian w-full justify-center text-[12px]" onclick="launchFormulaFromAtlas('${js.target.slug}')"><span class="ms-icon" aria-hidden="true">play_arrow</span><span>${escHtml(js.target.short_name)} 4대 축 · 10단계 정밀 분석 실행</span></button>`;

  box.innerHTML = `
    <div class="subtle-box p-3 space-y-1.5">
      <div class="font-bold text-[13px] text-ink">${escHtml(cm.headline || '')}</div>
      ${js.base.book_dosage_raw ? `<div class="font-mono-num text-[11px] text-[#3C5488]">[A] ${escHtml(js.base.short_name)}: ${escHtml(js.base.book_dosage_raw)}</div>` : ''}
      ${js.target.book_dosage_raw ? `<div class="font-mono-num text-[11px] text-[#C84B31]">[B] ${escHtml(js.target.short_name)}: ${escHtml(js.target.book_dosage_raw)}</div>` : ''}
    </div>

    <div class="space-y-2">
      <div class="text-[11.5px] font-bold text-ink">1. 한의학 방의(方意) &amp; 《약징(藥徵)》 변화 해석</div>
      <p class="text-[12.2px] leading-relaxed text-ink m-0">${escHtml(cm.kmd_fangyi || '')}</p>
      <div class="text-[11.5px] font-bold text-ink pt-1">2. 생명과학 · Hill 용량-점유율 4축 네트워크 이동</div>
      <p class="text-[12px] leading-relaxed text-muted m-0">${escHtml(cm.bio_mech || '')}</p>
    </div>

    <div class="subtle-box p-2.5 space-y-1">
      <div class="flex justify-between text-[11.5px] font-bold mb-1">
        <span>3. 약재 가감(+加/−去) · 그램 용량 대비</span>
        <span class="font-mono-num text-[10.5px] text-muted">전신비중 ${ws.base_sys_ratio_pct}% &rarr; ${ws.target_sys_ratio_pct}%</span>
      </div>
      ${herbBarsHtml}
    </div>

    ${geneBarsHtml ? `<div class="subtle-box p-2.5 space-y-1"><div class="text-[11.5px] font-bold mb-1">4. L4 숙주 표적 확률 이동 (&Delta;P_dual = B &minus; A)</div>${geneBarsHtml}</div>` : ''}
    <div class="subtle-box p-2.5 space-y-1">
      <div class="text-[11.5px] font-bold mb-1">5. 6대 장기 귀경 프로파일 변화 (A:남색 vs B:적갈색)</div>
      ${organHtml}
    </div>

    <div class="pt-1">${actionBtnB}</div>
  `;
}

async function openPrebuiltFromAtlas(slug) {
  CURRENT_SLUG = slug;
  const rSel = document.getElementById('reportSelect');
  if (rSel) rSel.value = slug;
  await loadReportData(slug);
  switchTab('tab-overview');
}

function launchFormulaFromAtlas(slug) {
  switchTab('tab-builder');
  setBuilderMode('formula', false);
  document.getElementById('formulaSourceFilter').value = 'ALL';
  document.getElementById('formulaSearchInput').value = '';
  filterFormulaSelect();
  const fSel = document.getElementById('formulaSelect');
  fSel.value = slug;
  previewFormulaComposition();
}

function initAtlasPanZoom() {
  if (ATLAS_PANZOOM_BOUND) return;
  const vp = document.getElementById('atlasMapViewport');
  const svg = document.getElementById('atlasSvg');
  if (!vp || !svg) return;
  ATLAS_PANZOOM_BOUND = true;

  const pointers = new Map();
  let lastPinchDist = 0;

  function clientToViewBox(clientX, clientY) {
    const r = svg.getBoundingClientRect();
    const { w: cw, h: ch } = getAtlasCanvasSize();
    return {
      x: ((clientX - r.left) / Math.max(1, r.width)) * cw,
      y: ((clientY - r.top) / Math.max(1, r.height)) * ch
    };
  }

  const tradList = document.getElementById('atlasTraditionTablist');
  if (tradList) {
    tradList.addEventListener('keydown', (e) => {
      if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(e.key)) return;
      const tabs = Array.from(tradList.querySelectorAll('[role="tab"]'));
      const curIdx = tabs.indexOf(document.activeElement);
      if (curIdx < 0) return;
      e.preventDefault();
      let nextIdx = curIdx;
      if (e.key === 'ArrowRight') nextIdx = (curIdx + 1) % tabs.length;
      else if (e.key === 'ArrowLeft') nextIdx = (curIdx - 1 + tabs.length) % tabs.length;
      else if (e.key === 'Home') nextIdx = 0;
      else if (e.key === 'End') nextIdx = tabs.length - 1;
      tabs[nextIdx].focus();
      tabs[nextIdx].click();
    });
  }

  vp.addEventListener('wheel', (e) => {
    e.preventDefault();
    const pt = clientToViewBox(e.clientX, e.clientY);
    zoomAtlasBy(e.deltaY < 0 ? 1.14 : 0.88, pt.x, pt.y);
  }, { passive: false });

  vp.addEventListener('pointerdown', (e) => {
    if (e.target.closest('.atlas-ctrl-bar')) return;
    pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
  });

  vp.addEventListener('pointermove', (e) => {
    if (!pointers.has(e.pointerId)) return;
    const prev = pointers.get(e.pointerId);
    const cur = { x: e.clientX, y: e.clientY };
    pointers.set(e.pointerId, cur);

    const r = svg.getBoundingClientRect();
    const { w: cw, h: ch } = getAtlasCanvasSize();
    const sx = cw / Math.max(1, r.width);
    const sy = ch / Math.max(1, r.height);

    if (pointers.size === 1) {
      ATLAS_TRANSFORM.tx += (cur.x - prev.x) * sx;
      ATLAS_TRANSFORM.ty += (cur.y - prev.y) * sy;
      applyAtlasTransform();
    } else if (pointers.size === 2) {
      const pts = Array.from(pointers.values());
      const dist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
      const mid = clientToViewBox((pts[0].x + pts[1].x) / 2, (pts[0].y + pts[1].y) / 2);
      if (lastPinchDist > 4) {
        zoomAtlasBy(dist / lastPinchDist, mid.x, mid.y);
      }
      lastPinchDist = dist;
    }
  });

  function clearPtr(e) {
    pointers.delete(e.pointerId);
    if (pointers.size < 2) lastPinchDist = 0;
  }
  vp.addEventListener('pointerup', clearPtr);
  vp.addEventListener('pointercancel', clearPtr);
  vp.addEventListener('pointerleave', clearPtr);

  vp.addEventListener('keydown', (e) => {
    const step = 90;
    if (e.key === 'ArrowLeft') { e.preventDefault(); ATLAS_TRANSFORM.tx += step; applyAtlasTransform(); }
    else if (e.key === 'ArrowRight') { e.preventDefault(); ATLAS_TRANSFORM.tx -= step; applyAtlasTransform(); }
    else if (e.key === 'ArrowUp') { e.preventDefault(); ATLAS_TRANSFORM.ty += step; applyAtlasTransform(); }
    else if (e.key === 'ArrowDown') { e.preventDefault(); ATLAS_TRANSFORM.ty -= step; applyAtlasTransform(); }
    else if (e.key === '+' || e.key === '=') { e.preventDefault(); zoomAtlasBy(1.2); }
    else if (e.key === '-') { e.preventDefault(); zoomAtlasBy(0.83); }
    else if (e.key === '0') { e.preventDefault(); resetAtlasView(); }
  });
}

/* ============================================================================
   NVIDIA BioNeMo 3D Pocket Orbit Studio (Stage 2/3) & Stage 11 Derivative JS
   ============================================================================ */
let BIONEMO_META = { hub_targets: [], gut_enzymes: [], has_api_key: false, nim_api_mode: 'hosted' };
let BIONEMO_READY = false;
let B3D_RESULT = null;
let B3D_CAM = { yaw: 0.52, pitch: 0.30, zoom: 34.0, spinning: !window.matchMedia('(prefers-reduced-motion: reduce)').matches };
let B3D_ANIM_ID = null;

function escapeHtmlSafe(str) {
  return String(str ?? '').replace(/[&<>"']/g, (m) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[m]));
}

async function fetchBionemoStatus() {
  try {
    const res = await fetch('/api/bionemo/status');
    if (!res.ok) return;
    BIONEMO_META = await res.json();
    const badge = document.getElementById('bionemoRuntimeBadge');
    if (badge) {
      if (BIONEMO_META.has_api_key || BIONEMO_META.nim_api_mode === 'local') {
        badge.innerHTML = `<span class="text-[#10B981]">●</span> Quad-Axis 3D 클라우드 공접힘 활성 (${escapeHtmlSafe(BIONEMO_META.nim_api_mode.toUpperCase())}${BIONEMO_META.key_prefix_masked ? ' · ' + escapeHtmlSafe(BIONEMO_META.key_prefix_masked) : ''}) · 캐시 ${BIONEMO_META.cached_nim_runs || 0}건`;
      } else {
        badge.innerHTML = `<span class="text-[#F59E0B]">●</span> Quad-Axis 로컬 RDKit 6-Thread 3D 물리화학 모드 활성 · 캐시 ${BIONEMO_META.cached_nim_runs || 0}건`;
      }
    }
    populateBionemoTargetSelect();
  } catch (e) {
    console.warn('BioNeMo status check failed:', e);
  }
}

function populateBionemoTargetSelect() {
  const ctxSel = document.getElementById('b3dContextSelect');
  const tgtSel = document.getElementById('b3dTargetSelect');
  const s11Tgt = document.getElementById('s11TargetSelect');
  if (!ctxSel || !tgtSel || !s11Tgt) return;

  const isGut = ctxSel.value === 'stage3_gut_enzyme';
  const repGenes = ((window.CURRENT_REPORT_BUNDLE || {}).tables || {}).stage4_l4_genes || [];
  const repSet = new Set(repGenes.map(g => g.gene_symbol));

  if (isGut) {
    const enz = BIONEMO_META.gut_enzymes || [
      { symbol: 'GUSB_ECOLI', protein_name: 'E. coli β-Glucuronidase (gusA)' },
      { symbol: 'BGL_BIFIDO', protein_name: 'Bifidobacterium β-Glucosidase (GH1)' }
    ];
    tgtSel.innerHTML = enz.map(e => `<option value="${escapeHtmlSafe(e.symbol)}">${escapeHtmlSafe(e.symbol)} — ${escapeHtmlSafe(e.protein_name)}</option>`).join('');
  } else {
    const hubs = BIONEMO_META.hub_targets || [];
    const sorted = [...hubs].sort((a, b) => (repSet.has(b.symbol) ? 1 : 0) - (repSet.has(a.symbol) ? 1 : 0));
    tgtSel.innerHTML = sorted.map(h => {
      const mark = repSet.has(h.symbol) ? '★ [현재 처방 허브] ' : '';
      return `<option value="${escapeHtmlSafe(h.symbol)}">${mark}${escapeHtmlSafe(h.symbol)} — ${escapeHtmlSafe(h.pocket_name || h.protein_name)}</option>`;
    }).join('');
  }

  const hubsAll = BIONEMO_META.hub_targets || [{ symbol: 'RELA', protein_name: 'NF-kB p65' }, { symbol: 'NR1H4', protein_name: 'FXR' }];
  s11Tgt.innerHTML = hubsAll.map(h => `<option value="${escapeHtmlSafe(h.symbol)}">${escapeHtmlSafe(h.symbol)}</option>`).join('');
}

function refreshBionemoSelectorsFromReport(d) {
  const cpds = ((d || {}).tables || {}).stage1_compounds || [];
  const b3dSel = document.getElementById('b3dCompoundSelect');
  const s11Sel = document.getElementById('s11SeedSelect');
  if (!b3dSel || !s11Sel) return;

  const valid = cpds.filter(c => c.std_smiles && !String(c.compound_name).includes('Galactan_Unit') && !String(c.compound_name).includes('Mineral_'));
  const list = valid.length ? valid : [
    { compound_name: 'Alisol_B_23_acetate', std_smiles: 'CC(=O)OC(C(C)(C)O)C(O)CC1(C)C2CCC3(C)C(=CCC4C5(C)CCC(=O)C(C)(C)C5CCC43C)C2CC1', TPSA: 89.9, compound_tier: 'Tier1' },
    { compound_name: 'Baicalin', std_smiles: 'O=C(O)C1OC(Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)C(O)C(O)C1O', TPSA: 187.1, compound_tier: 'Tier3' }
  ];

  b3dSel.innerHTML = list.map((c, i) =>
    `<option value="${i}" data-smi="${escapeHtmlSafe(c.std_smiles)}" data-name="${escapeHtmlSafe(c.compound_name)}">${escapeHtmlSafe(c.compound_name)} (TPSA ${c.TPSA} · ${escapeHtmlSafe(c.compound_tier)})</option>`
  ).join('');

  // For Stage 11, prioritize higher-TPSA glycosides/polyphenols first as medicinal chemistry optimization leads
  const s11Sorted = [...list].sort((a, b) => Number(b.TPSA || 0) - Number(a.TPSA || 0));
  s11Sel.innerHTML = s11Sorted.map((c, i) =>
    `<option value="${i}" data-smi="${escapeHtmlSafe(c.std_smiles)}" data-name="${escapeHtmlSafe(c.compound_name)}">${escapeHtmlSafe(c.compound_name)} (TPSA ${c.TPSA} Å² · QED ${c.QED || '-'})</option>`
  ).join('');

  syncB3dCompoundInputs();
  syncS11SeedInputs();
  populateBionemoTargetSelect();
}

function syncB3dCompoundInputs() {
  const sel = document.getElementById('b3dCompoundSelect');
  const opt = sel && sel.selectedOptions ? sel.selectedOptions[0] : null;
  if (!opt) return;
  document.getElementById('b3dSmilesInput').value = opt.dataset.smi || '';
  document.getElementById('b3dNameInput').value = opt.dataset.name || '';
}

function syncS11SeedInputs() {
  const sel = document.getElementById('s11SeedSelect');
  const opt = sel && sel.selectedOptions ? sel.selectedOptions[0] : null;
  if (!opt) return;
  document.getElementById('s11SmilesInput').value = opt.dataset.smi || '';
  document.getElementById('s11NameInput').value = opt.dataset.name || '';
}

async function ensureBionemoStudioReady() {
  await fetchBionemoStatus();
  if (!document.getElementById('b3dSmilesInput').value && window.CURRENT_REPORT_BUNDLE) {
    refreshBionemoSelectorsFromReport(window.CURRENT_REPORT_BUNDLE);
  }
  if (!BIONEMO_READY) {
    BIONEMO_READY = true;
    await submitBionemo3dPrediction();
    await submitStage11Optimization();
  }
  startB3dAnimationLoop();
}

async function submitBionemo3dPrediction() {
  const btn = document.getElementById('btnRun3dComplex');
  const ctxVal = document.getElementById('b3dContextSelect').value;
  const tgtVal = document.getElementById('b3dTargetSelect').value || 'NR1H4';
  const smiVal = document.getElementById('b3dSmilesInput').value.trim();
  const nameVal = document.getElementById('b3dNameInput').value.trim();
  if (!smiVal) return;

  btn.disabled = true;
  btn.textContent = '3D 계산 중...';
  try {
    const fd = new FormData();
    fd.append('stage_context', ctxVal);
    fd.append('target_symbol', tgtVal);
    fd.append('ligand_smiles', smiVal);
    fd.append('compound_name', nameVal);
    const res = await fetch('/api/bionemo/predict-3d', { method: 'POST', body: fd });
    const js = await res.json();
    if (!res.ok || js.ok === false) {
      showNoticeDialog('3D 구조 계산 오류', js.error || '입력 SMILES를 확인해 주세요.', 'error');
      return;
    }
    B3D_RESULT = js;
    renderBionemo3dInspector(js);
    drawBionemo3dFrame();
    await fetchBionemoStatus();
  } finally {
    btn.disabled = false;
    btn.textContent = '3D 결합 실행';
  }
}

function renderBionemo3dInspector(d) {
  const lp = d.ligand_props || {};
  const aff = d.affinity || {};
  const contacts = (d.scene_3d || {}).contacts || [];

  document.getElementById('b3dOverlayMeta').innerHTML = `
    <span class="px-2.5 py-1 rounded bg-[#1E293B]/90 text-[#2DD4BF] font-mono-num font-bold border border-[#334155]">
      ${escapeHtmlSafe(d.target_symbol)} &times; ${escapeHtmlSafe(d.compound_name)}
    </span>
    <span class="px-2.5 py-1 rounded bg-[#1E293B]/90 text-[#F8FAFC] font-semibold border border-[#334155]">
      ${escapeHtmlSafe(d.execution_badge)}
    </span>
  `;

  const affPrimary = aff.pic50 !== null && aff.pic50 !== undefined
    ? `pIC50 ${Number(aff.pic50).toFixed(2)} (${aff.ic50_uM} μM)`
    : `${lp.mmff94_energy_kcal ?? 0} kcal/mol`;
  const affSub = aff.pic50 !== null && aff.pic50 !== undefined
    ? `P(bind) = ${aff.binding_probability ?? '-'}`
    : `포켓 약리 정합도 ${aff.structure_confidence ?? '-'}`;

  document.getElementById('b3dKpiCards').innerHTML = `
    <div class="subtle-box p-3">
      <div class="text-[11px] text-muted">${aff.pic50 !== null && aff.pic50 !== undefined ? 'Boltz-2 결합 친화도' : 'MMFF94 3D 에너지 · 포켓 정합'}</div>
      <div class="font-mono-num text-[15px] font-bold text-ink mt-0.5">${escapeHtmlSafe(affPrimary)}</div>
      <div class="text-[11px] text-gut mt-0.5">${escapeHtmlSafe(affSub)}</div>
    </div>
    <div class="subtle-box p-3">
      <div class="text-[11px] text-muted">리간드 TPSA · QED · BBB</div>
      <div class="font-mono-num text-[15px] font-bold text-ink mt-0.5">${lp.tpsa} Å² &middot; QED ${lp.qed}</div>
      <div class="text-[11px] text-muted mt-0.5">MW ${lp.mw} Da &middot; BBB-MPO ${lp.bbb_mpo_score}</div>
    </div>
  `;

  const tbody = document.querySelector('#b3dContactsTable tbody');
  tbody.innerHTML = contacts.map(c => `
    <tr>
      <th scope="row" class="font-mono-num font-bold">${escapeHtmlSafe(c.residue)}</th>
      <td data-label="역할" class="text-[11.5px] text-muted">${escapeHtmlSafe(c.role)}</td>
      <td data-label="원자" class="font-mono-num">${escapeHtmlSafe(c.atom_elem)}#${c.atom_idx}</td>
      <td data-label="거리(Å)" class="font-mono-num font-bold">${Number(c.distance_A).toFixed(2)} Å</td>
      <td data-label="결합 유형" class="text-[11.5px] font-semibold ${String(c.interaction).includes('Hydrogen') ? 'text-gut' : ''}">${escapeHtmlSafe(c.interaction)}</td>
    </tr>
  `).join('') || '<tr><td colspan="5" class="text-muted">비공유 근접 접촉 없음</td></tr>';
}

function project3DPoint(x, y, z, w, h) {
  const cy = Math.cos(B3D_CAM.yaw), sy = Math.sin(B3D_CAM.yaw);
  const cp = Math.cos(B3D_CAM.pitch), sp = Math.sin(B3D_CAM.pitch);
  const x1 = x * cy - z * sy;
  const z1 = x * sy + z * cy;
  const y2 = y * cp - z1 * sp;
  const z2 = y * sp + z1 * cp;
  const fov = 22.0 / Math.max(8.0, 22.0 + z2);
  return {
    sx: w * 0.5 + x1 * B3D_CAM.zoom * fov,
    sy: h * 0.52 - y2 * B3D_CAM.zoom * fov,
    depth: z2,
    scale: fov
  };
}

function drawBionemo3dFrame() {
  const canvas = document.getElementById('bionemo3dCanvas');
  if (!canvas || !B3D_RESULT) return;
  const ctx = canvas.getContext('2d');
  const w = canvas.width, h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  // Subtle radial obsidian pocket studio backdrop
  const bg = ctx.createRadialGradient(w * 0.5, h * 0.5, 20, w * 0.5, h * 0.5, w * 0.62);
  bg.addColorStop(0, '#17202E');
  bg.addColorStop(1, '#0D1219');
  ctx.fillStyle = bg;
  ctx.fillRect(0, 0, w, h);

  const scene = B3D_RESULT.scene_3d || {};
  const atoms = scene.ligand_atoms || [];
  const bonds = scene.ligand_bonds || [];
  const pocket = scene.pocket_residues || [];
  const contacts = scene.contacts || [];

  const projAtoms = atoms.map(a => ({ ...a, ...project3DPoint(a.x, a.y, a.z, w, h) }));
  const projPocket = pocket.map(r => ({ ...r, ...project3DPoint(r.x, r.y, r.z, w, h) }));

  // 1) Subtle pocket backbone trace connecting active-site residues
  if (projPocket.length > 1) {
    ctx.save();
    ctx.strokeStyle = 'rgba(148, 163, 184, 0.20)';
    ctx.lineWidth = 2.0;
    ctx.beginPath();
    projPocket.forEach((p, idx) => { if (idx === 0) ctx.moveTo(p.sx, p.sy); else ctx.lineTo(p.sx, p.sy); });
    ctx.closePath();
    ctx.stroke();
    ctx.restore();
  }

  // 2) Non-covalent dashed H-bond & π-stacking contact lines
  contacts.forEach(c => {
    const pa = project3DPoint(c.ax, c.ay, c.az, w, h);
    const pr = project3DPoint(c.rx, c.ry, c.rz, w, h);
    const isHbond = String(c.interaction).includes('Hydrogen');
    ctx.save();
    ctx.setLineDash([5, 4]);
    ctx.strokeStyle = isHbond ? 'rgba(45, 212, 191, 0.85)' : 'rgba(245, 158, 11, 0.55)';
    ctx.lineWidth = isHbond ? 1.9 : 1.3;
    ctx.beginPath();
    ctx.moveTo(pa.sx, pa.sy);
    ctx.lineTo(pr.sx, pr.sy);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = isHbond ? '#5EEAD4' : '#FCD34D';
    ctx.font = '600 10.5px "JetBrains Mono", monospace';
    ctx.fillText(`${c.distance_A}Å`, (pa.sx + pr.sx) * 0.5 + 4, (pa.sy + pr.sy) * 0.5 - 3);
    ctx.restore();
  });

  // 3) Ligand covalent bonds
  bonds.forEach(b => {
    const p1 = projAtoms[b.a], p2 = projAtoms[b.b];
    if (!p1 || !p2) return;
    ctx.save();
    ctx.strokeStyle = '#94A3B8';
    ctx.lineCap = 'round';
    if (b.order >= 2) {
      const dx = p2.sx - p1.sx, dy = p2.sy - p1.sy;
      const len = Math.hypot(dx, dy) || 1;
      const nx = (-dy / len) * 2.4, ny = (dx / len) * 2.4;
      ctx.lineWidth = 2.0;
      ctx.beginPath();
      ctx.moveTo(p1.sx + nx, p1.sy + ny); ctx.lineTo(p2.sx + nx, p2.sy + ny);
      ctx.moveTo(p1.sx - nx, p1.sy - ny); ctx.lineTo(p2.sx - nx, p2.sy - ny);
      ctx.stroke();
    } else {
      ctx.lineWidth = 3.0;
      ctx.beginPath();
      ctx.moveTo(p1.sx, p1.sy); ctx.lineTo(p2.sx, p2.sy);
      ctx.stroke();
    }
    ctx.restore();
  });

  // 4) Depth-sorted spheres (ligand atoms + active-site pocket residues)
  const renderables = [
    ...projAtoms.map(a => ({ kind: 'atom', ...a })),
    ...projPocket.map(r => ({ kind: 'res', ...r }))
  ].sort((a, b) => b.depth - a.depth);

  const elemPalette = {
    C: ['#5EEAD4', '#0F766E'],
    O: ['#FCA5A5', '#DC2626'],
    N: ['#93C5FD', '#2563EB'],
    F: ['#6EE7B7', '#059669'],
    S: ['#FDE047', '#CA8A04'],
    Cl: ['#86EFAC', '#16A34A'],
    P: ['#FDBA74', '#EA580C']
  };

  renderables.forEach(item => {
    if (item.kind === 'atom') {
      const [hi, lo] = elemPalette[item.elem] || ['#CBD5E1', '#475569'];
      const rad = Math.max(4.5, (item.elem === 'C' ? 6.8 : 7.8) * item.scale * (B3D_CAM.zoom / 34));
      const g = ctx.createRadialGradient(item.sx - rad * 0.3, item.sy - rad * 0.3, rad * 0.12, item.sx, item.sy, rad);
      g.addColorStop(0, hi);
      g.addColorStop(1, lo);
      ctx.beginPath();
      ctx.arc(item.sx, item.sy, rad, 0, Math.PI * 2);
      ctx.fillStyle = g;
      ctx.fill();
    } else {
      const rad = Math.max(6.5, 9.5 * item.scale * (B3D_CAM.zoom / 34));
      ctx.save();
      ctx.beginPath();
      ctx.arc(item.sx, item.sy, rad, 0, Math.PI * 2);
      ctx.fillStyle = 'rgba(245, 158, 11, 0.18)';
      ctx.fill();
      ctx.lineWidth = 1.7;
      ctx.strokeStyle = '#F59E0B';
      ctx.stroke();
      ctx.fillStyle = '#FEF3C7';
      ctx.font = '700 11px "JetBrains Mono", sans-serif';
      ctx.fillText(item.label, item.sx + rad + 4, item.sy + 3.5);
      ctx.restore();
    }
  });
}

function startB3dAnimationLoop() {
  if (B3D_ANIM_ID) cancelAnimationFrame(B3D_ANIM_ID);
  function tick() {
    const panel = document.getElementById('tab-bionemo');
    if (panel && panel.classList.contains('active') && B3D_CAM.spinning && B3D_RESULT) {
      B3D_CAM.yaw += 0.0055;
      drawBionemo3dFrame();
    }
    B3D_ANIM_ID = requestAnimationFrame(tick);
  }
  B3D_ANIM_ID = requestAnimationFrame(tick);
}

async function submitStage11Optimization() {
  const btn = document.getElementById('btnRunStage11');
  const smi = document.getElementById('s11SmilesInput').value.trim();
  const name = document.getElementById('s11NameInput').value.trim() || 'Herbal_Lead';
  const obj = document.getElementById('s11ObjectiveSelect').value;
  const tgt = document.getElementById('s11TargetSelect').value || 'RELA';
  if (!smi) return;

  btn.disabled = true;
  btn.textContent = '유도체 탐색 중...';
  try {
    const fd = new FormData();
    fd.append('seed_smiles', smi);
    fd.append('seed_name', name);
    fd.append('objective', obj);
    fd.append('target_symbol', tgt);
    fd.append('num_candidates', '6');
    const res = await fetch('/api/bionemo/stage11-optimize', { method: 'POST', body: fd });
    const js = await res.json();
    if (!res.ok || js.ok === false) {
      showNoticeDialog('Stage 11 유도화 오류', js.error || '선도물질 SMILES를 확인해 주세요.', 'error');
      return;
    }
    document.getElementById('s11EngineBadge').textContent = js.execution_badge;
    renderStage11Results(js, tgt);
  } finally {
    btn.disabled = false;
    btn.textContent = '유도체 생성·선별';
  }
}

function dockDerivativeInto3dViewer(smiles, label, targetSym) {
  document.getElementById('b3dContextSelect').value = 'stage2_systemic';
  populateBionemoTargetSelect();
  const tgtSel = document.getElementById('b3dTargetSelect');
  if ([...tgtSel.options].some(o => o.value === targetSym)) tgtSel.value = targetSym;
  document.getElementById('b3dSmilesInput').value = smiles;
  document.getElementById('b3dNameInput').value = label;
  document.getElementById('heading-bionemo-3d').scrollIntoView({ behavior: 'smooth', block: 'start' });
  submitBionemo3dPrediction();
}

function renderStage11Results(js, targetSym) {
  const p = js.parent;
  const cands = js.candidates || [];
  const box = document.getElementById('s11ResultsContainer');

  const cardsHtml = cands.map((c, idx) => {
    const dTpsaCol = c.delta_tpsa <= 0 ? 'text-gut' : 'text-hub';
    const dQedCol = c.delta_qed >= 0 ? 'text-gut' : 'text-hub';
    const derivLabel = `${p.name}_Deriv#${idx + 1}`;
    return `
      <article class="subtle-box p-4 flex flex-col justify-between gap-3">
        <div class="space-y-2">
          <div class="flex items-center justify-between gap-2">
            <span class="font-mono-num text-[11.5px] font-bold px-2 py-0.5 rounded bg-[#1F7A6E]/15 text-gut">#${idx + 1} &middot; Score ${c.composite_score}</span>
            <span class="font-mono-num text-[11px] ${c.pains_clean ? 'text-gut' : 'text-hub'}">${escapeHtmlSafe(c.alert_note)}</span>
          </div>
          <div class="bg-white rounded border border-hairline p-2">${c.svg_2d || ''}</div>
          <div class="text-[12px] font-bold text-ink">${escapeHtmlSafe(c.rationale_ko)}</div>
          <div class="grid grid-cols-2 gap-1.5 text-[11.5px] font-mono-num">
            <div class="p-1.5 rounded bg-[var(--surface)] border border-hairline">TPSA: <strong>${c.tpsa}</strong> <span class="${dTpsaCol}">(${c.delta_tpsa > 0 ? '+' : ''}${c.delta_tpsa})</span></div>
            <div class="p-1.5 rounded bg-[var(--surface)] border border-hairline">QED: <strong>${c.qed}</strong> <span class="${dQedCol}">(${c.delta_qed > 0 ? '+' : ''}${c.delta_qed})</span></div>
            <div class="p-1.5 rounded bg-[var(--surface)] border border-hairline">BBB-MPO: <strong>${c.bbb_mpo_score}</strong></div>
            <div class="p-1.5 rounded bg-[var(--surface)] border border-hairline">코어 유사도: <strong>${c.tanimoto_to_parent}</strong></div>
          </div>
          <div class="font-mono-num text-[10.5px] text-muted break-all">${escapeHtmlSafe(c.smiles)}</div>
        </div>
        <button
          type="button"
          class="btn-obsidian w-full justify-center text-[12px] s11-dock-btn"
          data-smi="${escapeHtmlSafe(c.smiles)}"
          data-lbl="${escapeHtmlSafe(derivLabel)}"
          data-tgt="${escapeHtmlSafe(targetSym)}"
        >
          이 유도체를 ${escapeHtmlSafe(targetSym)} 3D 포켓에 즉시 도킹 &nearr;
        </button>
      </article>
    `;
  }).join('');

  box.innerHTML = `
    <div class="subtle-box p-4 grid grid-cols-1 md:grid-cols-12 gap-4 items-center">
      <div class="md:col-span-3 bg-white rounded border border-hairline p-2">${p.svg_2d || ''}</div>
      <div class="md:col-span-9 space-y-1.5">
        <div class="font-mono-num text-[11px] uppercase text-muted">PARENT NATURAL PRODUCT LEAD (모화합물 기준선)</div>
        <div class="text-[15px] font-bold text-ink">${escapeHtmlSafe(p.name)} <span class="font-mono-num text-[12px] font-normal text-muted">(${escapeHtmlSafe(p.inchikey14)})</span></div>
        <div class="flex flex-wrap gap-3 font-mono-num text-[12px]">
          <span>MW: <strong>${p.mw} Da</strong></span>
          <span>TPSA: <strong>${p.tpsa} Å²</strong></span>
          <span>QED: <strong>${p.qed}</strong></span>
          <span>BBB-MPO: <strong>${p.bbb_mpo_score}</strong></span>
          <span>경구 성문(TPSA&le;131.6): <strong>${p.oral_gate_pass ? '통과' : '미달(장강 잔류)'}</strong></span>
        </div>
        <div class="font-mono-num text-[11px] text-muted break-all">${escapeHtmlSafe(p.smiles)}</div>
      </div>
    </div>
    <div class="grid grid-cols-1 md:grid-cols-2 lg:grid-cols-3 gap-4">${cardsHtml || '<div class="text-muted text-[12.5px]">생성 가능한 유도체 후보가 없습니다. 다른 선도 성분을 선택해 보세요.</div>'}</div>
  `;

  box.querySelectorAll('.s11-dock-btn').forEach(btn => {
    btn.addEventListener('click', () => dockDerivativeInto3dViewer(btn.dataset.smi, btn.dataset.lbl, btn.dataset.tgt));
  });
}

function initBionemoStudioEvents() {
  const keyInput = document.getElementById('bionemoApiKeyInput');
  const toggleBtn = document.getElementById('toggleBionemoKeyBtn');
  const authForm = document.getElementById('bionemoAuthForm');
  const clearBtn = document.getElementById('clearBionemoKeyBtn');
  if (!authForm) return;

  toggleBtn.addEventListener('click', () => {
    const shown = keyInput.type === 'text';
    keyInput.type = shown ? 'password' : 'text';
    toggleBtn.setAttribute('aria-pressed', shown ? 'false' : 'true');
    toggleBtn.textContent = shown ? '표시' : '숨김';
  });

  // Modern Web Guidance forms: clear custom error on input, validate gently on blur
  keyInput.addEventListener('input', () => {
    keyInput.setCustomValidity('');
    keyInput.removeAttribute('aria-invalid');
  });
  keyInput.addEventListener('blur', () => {
    const v = keyInput.value.trim();
    if (v && v.length < 16) {
      keyInput.setCustomValidity('유효한 NVIDIA API Key(보통 nvapi-로 시작하는 30자 이상 토큰)를 입력하거나 비워두세요.');
      keyInput.setAttribute('aria-invalid', 'true');
    }
  });

  authForm.addEventListener('submit', async (e) => {
    e.preventDefault();
    if (!authForm.reportValidity()) return;
    const fd = new FormData(authForm);
    await fetch('/api/bionemo/config', { method: 'POST', body: fd });
    keyInput.value = '';
    await fetchBionemoStatus();
    showNoticeDialog('Quad-Axis 3D 런타임 설정 완료', '세션 메모리에 엔드포인트 설정이 반영되었습니다. 이제 3D 결합 및 Stage 11 유도화가 새 설정으로 실행됩니다.', 'deployed_code');
  });

  clearBtn.addEventListener('click', async () => {
    const fd = new FormData();
    fd.append('api_key', '');
    fd.append('nim_mode', 'hosted');
    await fetch('/api/bionemo/config', { method: 'POST', body: fd });
    keyInput.value = '';
    await fetchBionemoStatus();
  });

  document.getElementById('b3dContextSelect').addEventListener('change', populateBionemoTargetSelect);
  document.getElementById('b3dCompoundSelect').addEventListener('change', syncB3dCompoundInputs);
  document.getElementById('s11SeedSelect').addEventListener('change', syncS11SeedInputs);

  document.getElementById('bionemo3dForm').addEventListener('submit', (e) => {
    e.preventDefault();
    submitBionemo3dPrediction();
  });
  document.getElementById('stage11Form').addEventListener('submit', (e) => {
    e.preventDefault();
    submitStage11Optimization();
  });

  document.getElementById('btnReset3dCamera').addEventListener('click', () => {
    B3D_CAM.yaw = 0.52; B3D_CAM.pitch = 0.30; B3D_CAM.zoom = 34.0;
    drawBionemo3dFrame();
  });
  const spinBtn = document.getElementById('btnToggle3dSpin');
  spinBtn.addEventListener('click', () => {
    B3D_CAM.spinning = !B3D_CAM.spinning;
    spinBtn.setAttribute('aria-pressed', B3D_CAM.spinning ? 'true' : 'false');
    spinBtn.textContent = `자동 회전: ${B3D_CAM.spinning ? '켜짐' : '꺼짐'}`;
  });
  document.getElementById('btnDownload3dStruct').addEventListener('click', () => {
    if (!B3D_RESULT || !B3D_RESULT.structure_text) return;
    const ext = B3D_RESULT.structure_format === 'mmcif' ? 'cif' : 'sdf';
    const blob = new Blob([B3D_RESULT.structure_text], { type: 'chemical/x-' + ext });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `${B3D_RESULT.target_symbol}_${B3D_RESULT.compound_name}.${ext}`;
    a.click();
    URL.revokeObjectURL(a.href);
  });

  // Pointer drag & wheel orbit controls on 3D Canvas
  const canvas = document.getElementById('bionemo3dCanvas');
  let dragging = false, lx = 0, ly = 0;
  canvas.addEventListener('pointerdown', (e) => {
    dragging = true; lx = e.clientX; ly = e.clientY;
    B3D_CAM.spinning = false;
    spinBtn.setAttribute('aria-pressed', 'false');
    spinBtn.textContent = '자동 회전: 꺼짐';
    canvas.setPointerCapture(e.pointerId);
  });
  canvas.addEventListener('pointermove', (e) => {
    if (!dragging) return;
    B3D_CAM.yaw += (e.clientX - lx) * 0.011;
    B3D_CAM.pitch = Math.max(-1.35, Math.min(1.35, B3D_CAM.pitch + (e.clientY - ly) * 0.011));
    lx = e.clientX; ly = e.clientY;
    drawBionemo3dFrame();
  });
  const stopDrag = () => { dragging = false; };
  canvas.addEventListener('pointerup', stopDrag);
  canvas.addEventListener('pointercancel', stopDrag);
  canvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    B3D_CAM.zoom = Math.max(14, Math.min(82, B3D_CAM.zoom * (e.deltaY < 0 ? 1.1 : 0.91)));
    drawBionemo3dFrame();
  }, { passive: false });
  canvas.addEventListener('keydown', (e) => {
    if (e.key === 'ArrowLeft') { e.preventDefault(); B3D_CAM.yaw -= 0.12; drawBionemo3dFrame(); }
    else if (e.key === 'ArrowRight') { e.preventDefault(); B3D_CAM.yaw += 0.12; drawBionemo3dFrame(); }
    else if (e.key === 'ArrowUp') { e.preventDefault(); B3D_CAM.pitch = Math.min(1.35, B3D_CAM.pitch + 0.1); drawBionemo3dFrame(); }
    else if (e.key === 'ArrowDown') { e.preventDefault(); B3D_CAM.pitch = Math.max(-1.35, B3D_CAM.pitch - 0.1); drawBionemo3dFrame(); }
  });
}

/* ============================================================================
   Personal KMD Clinic Prescription Preset Library JS
   ============================================================================ */
let KMD_PRESETS_CACHE = [];

async function fetchKmdPresets() {
  try {
    const res = await fetch('/api/kmd-presets');
    if (!res.ok) return;
    const js = await res.json();
    KMD_PRESETS_CACHE = js.presets || [];
    renderKmdPresetList();
  } catch (e) {
    console.warn('KMD preset fetch error:', e);
  }
}

function renderKmdPresetList() {
  const box = document.getElementById('kmdPresetListBox');
  if (!box) return;
  if (!KMD_PRESETS_CACHE.length) {
    box.innerHTML = '<div class="text-[11.5px] text-muted">저장된 맞춤 처방이 없습니다. 위 배합표를 구성한 뒤 저장해 보세요.</div>';
    return;
  }
  box.innerHTML = KMD_PRESETS_CACHE.map((p, idx) => {
    const summary = (p.herbs || []).map(h => `${h.name_ko}${h.grams}g${h.processing && h.processing !== 'raw' ? '(' + h.processing + ')' : ''}`).join(' · ');
    return `
      <div class="surface-card px-2.5 py-2 flex items-center justify-between gap-2 text-[12px]">
        <div class="min-w-0">
          <div class="font-bold text-ink truncate">${escapeHtmlSafe(p.title_ko)}</div>
          <div class="text-[11px] text-muted truncate">${escapeHtmlSafe(summary)}</div>
        </div>
        <div class="flex items-center gap-1.5 shrink-0">
          <button type="button" onclick="loadKmdPresetIntoCart(${idx})" class="btn-ghost px-2 py-0.5 text-[11px]">불러오기</button>
          <button type="button" onclick="deleteKmdPreset('${escapeHtmlSafe(p.preset_id)}')" aria-label="프리셋 삭제" class="text-hub bg-transparent border-none cursor-pointer font-bold">&times;</button>
        </div>
      </div>
    `;
  }).join('');
}

function loadKmdPresetIntoCart(idx) {
  const p = KMD_PRESETS_CACHE[idx];
  if (!p) return;
  const herbLookup = new Map((CATALOG.herbs || []).map(h => [h.herb_id, h]));
  const herbByKo = new Map((CATALOG.herbs || []).map(h => [h.korean_name, h]));
  CART = (p.herbs || []).map(h => {
    const match = herbLookup.get(h.herb_id) || herbByKo.get(h.name_ko) || { herb_slug: h.herb_id, korean_name: h.name_ko };
    return {
      herb_slug: match.herb_slug,
      korean_name: match.korean_name || h.name_ko,
      grams: Number(h.grams || 6),
      processing: h.processing || 'raw'
    };
  });
  document.getElementById('kmdPresetTitle').value = p.title_ko || '';
  document.getElementById('kmdPresetNote').value = p.indication || '';
  renderCart();
}

async function saveCurrentCartAsPreset() {
  if (!CART.length) {
    showNoticeDialog('맞춤 처방 저장 안내', '먼저 본초 목록에서 최소 1종 이상의 약재를 배합표에 추가해 주세요.', 'warning');
    return;
  }
  const title = document.getElementById('kmdPresetTitle').value.trim();
  const note = document.getElementById('kmdPresetNote').value.trim();
  if (!title) {
    showNoticeDialog('처방명 입력 필요', '맞춤 처방명을 입력해 주세요 (예: 원내 부종 가감방).', 'warning');
    return;
  }
  const herbBySlug = new Map((CATALOG.herbs || []).map(h => [h.herb_slug, h]));
  const herbsPayload = CART.map(item => {
    const meta = herbBySlug.get(item.herb_slug) || {};
    return {
      herb_id: meta.herb_id || item.herb_slug,
      name_ko: item.korean_name,
      grams: Number(item.grams || 6),
      processing: item.processing || 'raw'
    };
  });
  const fd = new FormData();
  fd.append('title_ko', title);
  fd.append('indication', note);
  fd.append('herbs_json', JSON.stringify(herbsPayload));
  const res = await fetch('/api/kmd-presets/save', { method: 'POST', body: fd });
  const js = await res.json();
  if (!res.ok || !js.ok) {
    showNoticeDialog('저장 오류', js.error || '저장에 실패했습니다.', 'error');
    return;
  }
  KMD_PRESETS_CACHE = js.presets || [];
  renderKmdPresetList();
  showNoticeDialog('맞춤 처방 영구 저장 완료', `'${title}' 처방이 configs/custom_presets/kmd_personal_formulas.json에 저장되었습니다.`, 'check_circle');
}

async function deleteKmdPreset(pid) {
  const res = await fetch('/api/kmd-presets/' + encodeURIComponent(pid), { method: 'DELETE' });
  const js = await res.json();
  KMD_PRESETS_CACHE = js.presets || [];
  renderKmdPresetList();
}

async function importKmdPresetFile(inputEl) {
  if (!inputEl.files || !inputEl.files[0]) return;
  const fd = new FormData();
  fd.append('preset_file', inputEl.files[0]);
  const res = await fetch('/api/kmd-presets/import', { method: 'POST', body: fd });
  const js = await res.json();
  inputEl.value = '';
  if (!res.ok || !js.ok) {
    showNoticeDialog('프리셋 가져오기 오류', js.error || 'JSON 형식을 확인해 주세요.', 'error');
    return;
  }
  KMD_PRESETS_CACHE = js.presets || [];
  renderKmdPresetList();
  showNoticeDialog('프리셋 가져오기 완료', `${js.imported_count}개의 맞춤 처방 프리셋을 성공적으로 불러왔습니다.`, 'check_circle');
}

/* ============================================================================
 * Nature Radar 2026 (517 Studies) Calibration, Epistemic Audit & Hardware Tiers
 * ============================================================================ */
let NATURE_RADAR_OVERVIEW = null;
let NATURE_RADAR_MATCHED = [];

async function ensureNatureRadarLoaded() {
  if (!NATURE_RADAR_OVERVIEW) {
    try {
      const res = await fetch('/api/nature-radar/overview');
      const js = await res.json();
      if (js.ok) {
        NATURE_RADAR_OVERVIEW = js;
        renderNatureRadarHardwareTiers(js.hardware_roadmap || []);
      }
    } catch (_) {}
  }
  if (CURRENT_SLUG) {
    await loadNatureRadarAudit(CURRENT_SLUG);
  }
}

function renderNatureRadarHardwareTiers(tiers) {
  const grid = document.getElementById('nrHardwareTierGrid');
  if (!grid) return;
  grid.innerHTML = tiers.map(t => {
    const items = (t.implemented_now || t.unlockable_workloads || t.node_topology || []);
    return `
      <div class="subtle-box p-4 flex flex-col justify-between space-y-3">
        <div class="space-y-2">
          <div class="flex items-center justify-between gap-2">
            <span class="font-bold text-[13px] text-ink">${escHtml(t.name_ko)}</span>
            <span class="font-mono-num text-[11px] px-2 py-0.5 rounded surface-card text-gut font-semibold">${t.study_count ?? 0}편</span>
          </div>
          <div class="font-mono-num text-[11px] text-muted">${escHtml(t.hardware || '')}</div>
          <ul class="m-0 pl-4 space-y-1 text-[11.8px] text-ink leading-relaxed">
            ${items.map(li => `<li>${escHtml(li)}</li>`).join('')}
          </ul>
        </div>
        <div class="pt-2 border-t border-hairline text-[11px] text-hub">
          <b>기술적 한계선:</b> ${escHtml(t.hard_ceiling || '')}
        </div>
      </div>
    `;
  }).join('');
}

async function loadNatureRadarAudit(slug) {
  if (!slug) return;
  const lbl = document.getElementById('nrActiveSlugLabel');
  if (lbl) lbl.textContent = slug;
  try {
    const res = await fetch(`/api/nature-radar/audit/${encodeURIComponent(slug)}`);
    const js = await res.json();
    if (!js.ok) return;
    NATURE_RADAR_MATCHED = js.matched_2026_studies || [];

    const scGrid = document.getElementById('nrScorecardGrid');
    if (scGrid) {
      scGrid.innerHTML = (js.four_layer_scorecard || []).map(s => `
        <div class="subtle-box p-3.5 space-y-1.5">
          <div class="flex items-center justify-between gap-2">
            <span class="text-[12px] font-bold text-ink">${escHtml(s.layer_ko)}</span>
            <span class="font-mono-num text-[15px] font-bold text-gut">${Number(s.score).toFixed(3)}</span>
          </div>
          <div class="text-[11.5px] font-semibold text-sys">${escHtml(s.measured_vs_modeled_ko)}</div>
          <div class="text-[11px] text-muted leading-snug">${escHtml(s.caveat_ko)}</div>
        </div>
      `).join('');
    }

    const drBox = document.getElementById('nrDrevalBox');
    const dr = js.dreval_calibration || {};
    if (drBox) {
      drBox.innerHTML = dr.available
        ? `<div class="text-[12.5px] font-bold text-ink">DrEval 단순 주변평균(Marginal Null) 기준선 검증 <span class="font-mono-num text-[11px] text-muted">(DOI: ${escHtml(dr.reference_doi)})</span></div>
           <div class="font-mono-num text-[12px] text-gut font-semibold">${escHtml(dr.verdict_ko)}</div>
           <div class="text-[11.5px] text-muted font-mono-num">Grand-Mean RMSE=${dr.rmse_grand_mean_null} &rarr; DrEval 가산기준선 RMSE=${dr.rmse_dreval_additive_marginal} &rarr; 양익 상호작용 RMSE=${dr.rmse_dual_interaction_model}</div>`
        : `<div class="text-[12px] text-muted">Stage 6 전사체 반복 데이터가 없습니다.</div>`;
    }

    const spBox = document.getElementById('nrSpatialBox');
    const sp = js.spatial_disentanglement || {};
    if (spBox) {
      spBox.innerHTML = sp.available
        ? `<div class="text-[12.5px] font-bold text-ink">CytoSignal &amp; Celcomen 공간 접촉 vs 확산 신호 분해 <span class="font-mono-num text-[11px] text-muted">(${sp.n_spots} Visium Spots)</span></div>
           <div class="text-[12px] font-semibold text-sys">${escHtml(sp.dominant_spatial_mode_ko)}</div>
           <div class="text-[11.5px] text-muted font-mono-num">자기세포 내재 ${sp.cell_intrinsic_share_pct}% &middot; 1-Hop 직접접촉 ${sp.juxtacrine_contact_share_pct}% &middot; 미세환경 확산기울기 ${sp.paracrine_diffusible_share_pct}%</div>`
        : `<div class="text-[12px] text-muted">Stage 7 Visium 공간 전사체 데이터가 없습니다.</div>`;
    }

    const nafmBody = document.querySelector('#nrNafmTable tbody');
    if (nafmBody) {
      nafmBody.innerHTML = ((js.nafm_chemical_space || {}).compounds || []).map(c => `
        <tr>
          <th scope="row" class="font-mono-num font-semibold">${escHtml(c.compound_name)}</th>
          <td class="font-mono-num">${Number(c.nafm_scaffold_similarity || 0).toFixed(3)}</td>
          <td class="font-mono-num">${Number(c.nafm_sidechain_similarity || 0).toFixed(3)}</td>
          <td class="font-mono-num">${Number(c.ood_reconstruction_error || 0).toFixed(3)}</td>
          <td class="font-mono-num font-semibold text-gut">${Number(c.pml_epistemic_weight || 0).toFixed(3)}</td>
          <td class="text-[11px]">${escHtml(c.memorization_regime_ko || '')}</td>
        </tr>
      `).join('');
    }

    const pageBody = document.querySelector('#nrPageTable tbody');
    const pk = js.page_hallmarks_and_kinetics || {};
    if (pageBody) {
      pageBody.innerHTML = (pk.top_hallmarks || []).map(h => `
        <tr>
          <th scope="row" class="text-[11.5px] font-semibold">${escHtml(h.label_ko)}</th>
          <td class="font-mono-num text-[11px]">${escHtml((h.matched_genes || []).join(', ') || '-')}</td>
          <td class="font-mono-num">${(Number(h.signed_reversal_coherence || 0) * 100).toFixed(0)}%</td>
          <td class="font-mono-num font-bold text-gut">${Number(h.page_rank_score || 0).toFixed(3)}</td>
        </tr>
      `).join('');
    }

    const ckBox = document.getElementById('nrCypKineticsBox');
    if (ckBox) {
      const alerts = (pk.cyp_pharmacogene_alerts || []).map(a =>
        `<div><b class="font-mono-num text-hub">[${escHtml(a.pharmacogene)}] ${escHtml(a.compound)}</b>: ${escHtml(a.note_ko)}</div>`
      );
      const knotes = (pk.kinetics_and_bias_notes || []).map(k =>
        `<div><b class="font-mono-num text-sys">[${escHtml(k.target)}]</b>: ${escHtml(k.principle_ko)}</div>`
      );
      ckBox.innerHTML = [...alerts, ...knotes].join('') || `<div class="text-muted">특이 CYP 대사 유전형 또는 주기성 수용체 경보 없음.</div>`;
    }

    await filterNatureRadarCorpus();
  } catch (_) {}
}

async function filterNatureRadarCorpus() {
  const mVal = document.getElementById('nrMonthFilter')?.value || 'MATCHED';
  const tVal = document.getElementById('nrTierFilter')?.value || 'ALL';
  const qVal = (document.getElementById('nrSearchInput')?.value || '').trim();
  const tbody = document.querySelector('#nrCorpusTable tbody');
  if (!tbody) return;

  let rows = [];
  if (mVal === 'MATCHED' && !qVal && tVal === 'ALL' && NATURE_RADAR_MATCHED.length > 0) {
    rows = NATURE_RADAR_MATCHED;
  } else {
    const params = new URLSearchParams({
      month: mVal === 'MATCHED' ? 'ALL' : mVal,
      tier: tVal,
      q: qVal,
      limit: '120',
    });
    const res = await fetch(`/api/nature-radar/search?${params.toString()}`);
    const js = await res.json();
    rows = js.items || [];
  }

  tbody.innerHTML = rows.map(r => `
    <tr>
      <th scope="row" class="font-mono-num text-[11.5px] whitespace-nowrap">${escHtml(r.study_id)}</th>
      <td class="text-[11.5px]"><div class="font-semibold">${escHtml(r.journal)}</div><div class="text-muted">${escHtml(r.category)}</div></td>
      <td class="text-[12px] max-w-[330px]"><div class="font-bold text-ink">${escHtml(r.title_ko)}</div><div class="text-[11px] text-muted italic">${escHtml(r.title_en)}</div></td>
      <td class="text-[11px] font-semibold">${escHtml(r.tier_label_ko || r.compute_tier)}</td>
      <td class="text-[11.5px] max-w-[360px] text-ink">${escHtml(r.drugtarget_note_ko || r.summary_ko || '')}</td>
      <td class="font-mono-num text-[11px] whitespace-nowrap"><a href="${escHtml(r.doi_url)}" target="_blank" rel="noopener noreferrer" class="text-sys underline">${escHtml(r.doi)}</a></td>
    </tr>
  `).join('');
}

/* ============================================================================
   QTMIG 4-Lineage CPV x 53-LPF x Quad-Axis Probabilistic Oral & Parenteral JS
   ============================================================================ */
let ZHENGSU_SCHEMA = null;
let ZHENGSU_SELECTED = {}; // manual clinician CPV overrides: code -> severity (0.7 | 1.0 | 1.5 | -0.8)
let INTAKE_ANSWERS = {};   // structured 16-section patient intake answers
let INTAKE_ACTIVE_SEC = 'ALL';
let _INTAKE_AUTO_TIMER = null;
let ZHENGSU_AXIS_FILTER = 'ALL';
let ZHENGSU_TEMPLATE_FILTER = 'ALL';
let ZHENGSU_LAST_RESULT = null;
let ZHENGSU_SORT = { col: 'posterior_prob_pct', dir: 'desc' };

async function openOrganoidCorpusModal() {
  const dlg = document.getElementById('organoidCorpusDialog');
  if (!dlg) return;
  await loadOrganoidCorpusTable();
  if (!dlg.open) dlg.showModal();
}

async function loadOrganoidCorpusTable() {
  const q = document.getElementById('organoidModalSearch')?.value || '';
  const tier = document.getElementById('organoidModalTier')?.value || 'ALL';
  const res = await fetch(`/api/organoid-transcriptomes?q=${encodeURIComponent(q)}&tier=${encodeURIComponent(tier)}`);
  const js = await res.json();
  if (!js.ok) return;
  const stLine = document.getElementById('organoidCorpusStatsLine');
  if (stLine) {
    stLine.textContent = `총 ${js.total_corpus_studies}편 (검증 코어 ${js.curated_core_count}편 + 실시간 정기수집 ${js.live_discovered_count}편) · 최근 정기 스캔: ${js.last_routine_sync_utc || '-'}`;
  }
  const tbody = document.querySelector('#organoidCorpusModalTable tbody');
  if (!tbody) return;
  tbody.innerHTML = (js.studies || []).map(st => `
    <tr>
      <th scope="row" class="font-mono-num text-[11.5px] whitespace-nowrap">
        <a href="${escHtml(st.raw_data_url)}" target="_blank" rel="noopener noreferrer" class="text-sys underline font-bold">${escHtml(st.primary_accession)}</a>
        <div class="text-[10px] text-muted">${escHtml((st.raw_accessions || []).slice(1, 3).join(', '))}${st.pmid ? ` · PMID:${escHtml(st.pmid)}` : ''}</div>
      </th>
      <td data-label="장기·모델" class="text-[11.5px]">
        <div class="font-semibold text-ink">${escHtml(st.organ_system_ko)}</div>
        <div class="text-[10.5px] text-gut font-semibold">${escHtml(st.donor_origin)}</div>
      </td>
      <td data-label="처방·천연물" class="text-[11.5px]">
        <div class="font-bold text-ink">${escHtml(st.formula_or_agent_ko)}</div>
        <div class="text-[10.5px] text-muted">${escHtml(st.assay_type)} (${st.year}${st.n_samples ? ` · n=${st.n_samples}` : ''})</div>
      </td>
      <td data-label="연관 본초·DEG" class="font-mono-num text-[11px]">
        <div class="text-ink">${escHtml((st.matched_herbs_ko || []).join(', ') || '-')}</div>
        <div class="text-[10.5px] text-gut">↑${escHtml((st.up_genes || []).slice(0, 4).join(','))} / ↓${escHtml((st.down_genes || []).slice(0, 4).join(','))}</div>
      </td>
      <td data-label="핵심 결과" class="text-[11.5px] max-w-[380px]">
        <div class="text-ink">${escHtml(st.key_finding_ko)}</div>
        <div class="text-[10.5px] text-muted mt-0.5">가드레일: ${escHtml(st.translational_guardrail_ko)}</div>
      </td>
    </tr>
  `).join('');
}

async function triggerOrganoidRadarRefresh() {
  try {
    const res = await fetch('/api/organoid-transcriptomes/refresh', { method: 'POST' });
    const js = await res.json();
    if (!js.ok) {
      showNoticeDialog('생데이터 레이더 갱신 오류', js.error || '갱신 실패', 'warning');
      return;
    }
    showNoticeDialog(
      '인간 오르가노이드 전사체 생데이터 정기 스캔 완료',
      `모드: ${js.sync_mode}\n조회 엔드포인트: ${js.queried_endpoints}개 (NCBI GEO DataSets & Europe PMC)\n신규 추가 생데이터: ${js.newly_discovered_count}건\n현재 보유 레퍼런스 총계: ${js.total_studies}편\n최근 동기화(UTC): ${js.last_routine_sync_utc}`,
      'biotech'
    );
    const dlg = document.getElementById('organoidCorpusDialog');
    if (dlg && dlg.open) await loadOrganoidCorpusTable();
  } catch (e) {
    showNoticeDialog('생데이터 갱신 실패', e.message, 'warning');
  }
}

async function ensureZhengsuStudioReady() {
  if (ZHENGSU_SCHEMA) return;
  try {
    const res = await fetch('/api/zhengsu/schema');
    const js = await res.json();
    if (!js.ok) return;
    ZHENGSU_SCHEMA = js;
    const intakeSchema = js.clinical_intake_questionnaire || {};
    const badge = document.getElementById('zhengsuDbStatsBadge');
    if (badge) {
      const orgCnt = ((js.organoid_corpus_summary || {}).total_studies) || 28;
      const secCnt = intakeSchema.total_sections || 16;
      const itemCnt = intakeSchema.total_selectable_items || 215;
      badge.textContent = `${secCnt}섹션 ${itemCnt}문항 실전문진 · ${js.total_formulas}처방 · ${orgCnt} 오르가노이드 생데이터`;
    }
    const cSel = document.getElementById('zsConstitutionSelect');
    if (cSel) {
      cSel.innerHTML = (js.constitutions || []).map(c =>
        `<option value="${escHtml(c.id)}" ${c.id === 'auto' ? 'selected' : ''}>${escHtml(c.label_ko)}</option>`
      ).join('');
      if ((js.constitutions || []).some(c => c.id === 'auto')) {
        cSel.value = 'auto';
      }
    }
    const intakePresets = intakeSchema.intake_presets || [];
    const pStrip = document.getElementById('zhengsuPresetStrip');
    if (pStrip) {
      const listToRender = intakePresets.length ? intakePresets : (js.presets || []);
      pStrip.innerHTML = listToRender.map((p, idx) =>
        `<button type="button" class="preset-chip ${idx === 0 ? 'active' : ''}" onclick="loadZhengsuPreset('${escHtml(p.preset_id)}', this)">${escHtml(p.title_ko)}</button>`
      ).join('');
    }
    const gBody = document.querySelector('#guoyiRosterTable tbody');
    const rosterList = js.modern_clinical_10_roster || [];
    if (gBody) {
      gBody.innerHTML = rosterList.map(m => {
        const shortMaster = (m.name_ko || '').split(' ')[0];
        return `
          <tr>
            <th scope="row" class="font-bold text-[12.5px] whitespace-nowrap">${escHtml(m.name_ko)}</th>
            <td data-label="전문 분과" class="text-[11.5px] text-muted">${escHtml(m.specialty || m.batch || '')}</td>
            <td data-label="핵심 병기·학술 체계" class="text-[12px] font-semibold text-sys">${escHtml(m.theory)}</td>
            <td data-label="주요 적응 질환군" class="text-[11.8px]">${escHtml(m.domain)}</td>
            <td data-label="전집 조회"><button type="button" class="btn-ghost text-[11.5px] px-2.5 py-1" onclick="jumpToMasterFormulas('${escHtml(shortMaster)}')">전집 보기 &rarr;</button></td>
          </tr>
        `;
      }).join('');
    }
    renderIntakeSectionTabs();
    renderClinicalIntakeQuestionnaire();
    renderZhengsuSymptomDomains('');
    const firstList = intakePresets.length ? intakePresets : (js.presets || []);
    if (firstList.length > 0) {
      await loadZhengsuPreset(firstList[0].preset_id, pStrip ? pStrip.querySelector('button') : null);
    }
  } catch (e) {
    console.warn('QTMIG schema init error:', e);
  }
}

function _countAnsweredInSection(sec) {
  let cnt = 0;
  (sec.questions || []).forEach(q => {
    const ans = INTAKE_ANSWERS[q.id];
    if (ans === undefined || ans === null || ans === '') return;
    if (q.type === 'single_choice') {
      const val = typeof ans === 'object' ? ans.value : ans;
      if (val) cnt += 1;
    } else if (q.type === 'multi_check' && typeof ans === 'object') {
      Object.values(ans).forEach(v => {
        if (v && v !== 'no' && v !== 'off') cnt += 1;
      });
    } else if (q.type === 'numeric') {
      const val = typeof ans === 'object' ? ans.value : ans;
      if (val !== undefined && val !== null && String(val).trim() !== '') cnt += 1;
    }
  });
  return cnt;
}

function setIntakeSectionFilter(secId) {
  INTAKE_ACTIVE_SEC = secId || 'ALL';
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
}

function renderIntakeSectionTabs() {
  const bar = document.getElementById('intakeSectionTabBar');
  const intakeSchema = (ZHENGSU_SCHEMA || {}).clinical_intake_questionnaire || {};
  const sections = intakeSchema.sections || [];
  if (!bar || !sections.length) return;
  const sexVal = document.getElementById('intakeSexSelect')?.value || '';
  let totalAns = 0;
  const secCounts = sections.map(s => {
    if (sexVal === 'male' && s.section_id === 'sec11_women_cycle') return 0;
    const c = _countAnsweredInSection(s);
    totalAns += c;
    return c;
  });

  const allActive = INTAKE_ACTIVE_SEC === 'ALL';
  let html = `<button type="button" role="tab" aria-selected="${allActive ? 'true' : 'false'}" tabindex="${allActive ? '0' : '-1'}" onclick="setIntakeSectionFilter('ALL')" class="${allActive ? 'btn-obsidian' : 'btn-ghost'} text-[11.5px] px-2.5 py-1 flex-none whitespace-nowrap">전체 16영역 (${totalAns})</button>`;
  sections.forEach((sec, idx) => {
    const isAct = INTAKE_ACTIVE_SEC === sec.section_id;
    const c = secCounts[idx];
    const badgeTxt = c > 0 ? ` (${c})` : '';
    html += `<button type="button" role="tab" aria-selected="${isAct ? 'true' : 'false'}" tabindex="${isAct ? '0' : '-1'}" onclick="setIntakeSectionFilter('${escHtml(sec.section_id)}')" class="${isAct ? 'btn-obsidian' : 'btn-ghost'} text-[11.5px] px-2.5 py-1 flex-none whitespace-nowrap">${escHtml(sec.short_title_ko)}${badgeTxt}</button>`;
  });
  bar.innerHTML = html;
}

function renderClinicalIntakeQuestionnaire() {
  const box = document.getElementById('clinicalIntakeSectionsBox');
  const intakeSchema = (ZHENGSU_SCHEMA || {}).clinical_intake_questionnaire || {};
  const sections = intakeSchema.sections || [];
  if (!box) return;
  if (!sections.length) {
    box.innerHTML = `<div class="subtle-box p-4 text-[12.5px] text-muted">문진표 스키마를 불러오는 중입니다...</div>`;
    return;
  }
  const qSearch = String(document.getElementById('intakeQuestionSearch')?.value || '').trim().toLowerCase();
  const sexVal = document.getElementById('intakeSexSelect')?.value || '';

  const renderedSections = sections.map(sec => {
    if (INTAKE_ACTIVE_SEC !== 'ALL' && sec.section_id !== INTAKE_ACTIVE_SEC) return '';
    if (sexVal === 'male' && sec.section_id === 'sec11_women_cycle') {
      if (qSearch) return '';
      return `
        <div class="surface-card p-3.5 flex items-center justify-between gap-2 text-[12px] text-muted">
          <span><b>${escHtml(sec.title_ko)}</b> — 성별이 남성으로 선택되어 자동 생략되었습니다.</span>
          <span class="font-mono-num text-[11px]">자동 제외</span>
        </div>
      `;
    }
    const secAnsCount = _countAnsweredInSection(sec);
    const qBlocks = (sec.questions || []).map(q => {
      const promptMatch = !qSearch || q.prompt_ko.toLowerCase().includes(qSearch) || sec.title_ko.toLowerCase().includes(qSearch);
      const matchingOpts = (q.options || []).filter(o => promptMatch || o.label_ko.toLowerCase().includes(qSearch));
      if (qSearch && q.type !== 'numeric' && !matchingOpts.length) return '';
      if (qSearch && q.type === 'numeric' && !promptMatch) return '';

      if (q.type === 'numeric') {
        const curRaw = INTAKE_ANSWERS[q.id];
        const curVal = (curRaw && typeof curRaw === 'object') ? (curRaw.value ?? '') : (curRaw ?? '');
        return `
          <div class="subtle-box p-2.5 flex flex-wrap items-center justify-between gap-2">
            <label for="inq_${escHtml(q.id)}" class="text-[12.3px] font-semibold text-ink">${escHtml(q.prompt_ko)}</label>
            <div class="flex items-center gap-1.5">
              <input id="inq_${escHtml(q.id)}" type="number"
                ${q.min !== null && q.min !== undefined ? `min="${q.min}"` : ''}
                ${q.max !== null && q.max !== undefined ? `max="${q.max}"` : ''}
                ${q.step !== null && q.step !== undefined ? `step="${q.step}"` : ''}
                placeholder="${escHtml(String(q.placeholder ?? ''))}"
                value="${escHtml(String(curVal))}"
                oninput="setIntakeNumeric('${escHtml(q.id)}', this.value)"
                class="ui-input px-2.5 py-1 text-[12.5px] font-mono-num w-24 text-right" />
              <span class="text-[11.5px] text-muted font-semibold">${escHtml(q.unit_ko || '')}</span>
            </div>
          </div>
        `;
      }

      if (q.type === 'single_choice') {
        const curObj = INTAKE_ANSWERS[q.id];
        const selId = (curObj && typeof curObj === 'object') ? curObj.value : curObj;
        const isUnc = Boolean(curObj && typeof curObj === 'object' && curObj.uncertain);
        const optsToRender = qSearch ? matchingOpts : (q.options || []);
        return `
          <div class="subtle-box p-3 space-y-2" role="group" aria-label="${escHtml(q.prompt_ko)}">
            <div class="text-[12.3px] font-bold text-ink">&middot; ${escHtml(q.prompt_ko)}</div>
            <div class="flex flex-wrap gap-1.5">
              ${optsToRender.map(opt => {
                const active = selId === opt.id;
                const confirmed = active && !isUnc;
                const uncertain = active && isUnc;
                const mainCls = confirmed
                  ? 'btn-obsidian font-bold'
                  : (uncertain ? 'audit-banner border font-bold' : 'surface-card border border-hairline text-ink hover:bg-[var(--surface-hover)]');
                const prefix = confirmed ? '✓ ' : (uncertain ? '? [애매] ' : '○ ');
                return `
                  <div class="inline-flex items-stretch rounded-md overflow-hidden">
                    <button type="button" aria-pressed="${active ? 'true' : 'false'}"
                      onclick="toggleIntakeSingleChoice('${escHtml(q.id)}', '${escHtml(opt.id)}')"
                      class="px-2.5 py-1.5 text-[12px] text-left cursor-pointer ${mainCls}">
                      ${prefix}${escHtml(opt.label_ko)}
                    </button>
                    ${q.allow_uncertain !== false ? `
                      <button type="button" aria-pressed="${uncertain ? 'true' : 'false'}"
                        title="헷갈림·애매함 표시 (? · 0.42 가중 반영)"
                        onclick="setIntakeSingleUncertain('${escHtml(q.id)}', '${escHtml(opt.id)}')"
                        class="px-1.5 py-1 text-[11px] font-mono-num font-bold border-y border-r border-hairline cursor-pointer ${uncertain ? 'btn-obsidian' : 'surface-card text-muted hover:text-ink'}">?</button>
                    ` : ''}
                  </div>
                `;
              }).join('')}
            </div>
          </div>
        `;
      }

      // multi_check
      const curMap = (INTAKE_ANSWERS[q.id] && typeof INTAKE_ANSWERS[q.id] === 'object') ? INTAKE_ANSWERS[q.id] : {};
      const optsToRender = qSearch ? matchingOpts : (q.options || []);
      return `
        <div class="subtle-box p-3 space-y-2" role="group" aria-label="${escHtml(q.prompt_ko)}">
          <div class="text-[12.3px] font-bold text-ink">&middot; ${escHtml(q.prompt_ko)}</div>
          <div class="grid grid-cols-1 md:grid-cols-2 gap-1.5">
            ${optsToRender.map(opt => {
              const st = curMap[opt.id];
              const isYes = st === 'yes' || st === true;
              const isUnc = st === 'uncertain' || st === '?';
              const rowCls = isYes
                ? 'surface-card border-2 border-[var(--accent-primary)] font-bold text-ink'
                : (isUnc ? 'audit-banner border font-semibold' : 'surface-card border border-hairline text-ink');
              const mark = isYes ? '☑ ' : (isUnc ? '? [애매] ' : '☐ ');
              return `
                <div class="flex items-center justify-between gap-1.5 px-2.5 py-1.5 rounded-md ${rowCls}">
                  <button type="button" aria-pressed="${(isYes || isUnc) ? 'true' : 'false'}"
                    onclick="toggleIntakeMultiCheck('${escHtml(q.id)}', '${escHtml(opt.id)}')"
                    class="text-left text-[12px] bg-transparent border-0 p-0 cursor-pointer flex-1 leading-snug text-inherit">
                    ${mark}${escHtml(opt.label_ko)}
                  </button>
                  <button type="button" aria-pressed="${isUnc ? 'true' : 'false'}"
                    title="헷갈림·애매함 (? · 0.42 가중 반영)"
                    onclick="toggleIntakeMultiUncertain('${escHtml(q.id)}', '${escHtml(opt.id)}')"
                    class="px-1.5 py-0.5 rounded border border-hairline font-mono-num text-[11px] font-bold cursor-pointer ${isUnc ? 'btn-obsidian' : 'btn-ghost'}">?</button>
                </div>
              `;
            }).join('')}
          </div>
        </div>
      `;
    }).filter(Boolean);

    if (!qBlocks.length) return '';

    return `
      <fieldset class="surface-card p-0 overflow-hidden m-0 border border-hairline">
        <div class="card-header subtle-box py-2.5 px-4">
          <div>
            <legend class="card-title text-[13.5px] m-0 p-0">${escHtml(sec.title_ko)}</legend>
            <div class="text-[11.5px] text-muted mt-0.5">${escHtml(sec.subtitle_ko || '')}</div>
          </div>
          <div class="flex items-center gap-2">
            <span class="font-mono-num text-[10.5px] px-2 py-0.5 rounded surface-card border border-hairline text-sys font-semibold">${escHtml(sec.lineage_pill || '')}</span>
            <span class="font-mono-num text-[11px] font-bold ${secAnsCount > 0 ? 'text-gut' : 'text-muted'}">응답 ${secAnsCount}건</span>
          </div>
        </div>
        <div class="p-3.5 space-y-2.5">
          ${qBlocks.join('')}
        </div>
      </fieldset>
    `;
  }).filter(Boolean);

  box.innerHTML = renderedSections.length
    ? renderedSections.join('')
    : `<div class="subtle-box p-4 text-[12.5px] text-muted">검색어와 일치하는 문진 질문이 없습니다.</div>`;
}

function scheduleAutoIntakeInference(delayMs = 240) {
  const badge = document.getElementById('intakeLiveSummaryBadge');
  if (badge) badge.textContent = '응답 변경 감지 · 확률 자동 연산 중...';
  if (_INTAKE_AUTO_TIMER) clearTimeout(_INTAKE_AUTO_TIMER);
  _INTAKE_AUTO_TIMER = setTimeout(() => {
    submitZhengsuInference();
  }, delayMs);
}

function toggleIntakeSingleChoice(qId, optId) {
  const cur = INTAKE_ANSWERS[qId];
  const curVal = (cur && typeof cur === 'object') ? cur.value : cur;
  const curUnc = Boolean(cur && typeof cur === 'object' && cur.uncertain);
  if (curVal === optId && !curUnc) {
    delete INTAKE_ANSWERS[qId];
  } else {
    INTAKE_ANSWERS[qId] = { value: optId, uncertain: false };
  }
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  scheduleAutoIntakeInference();
}

function setIntakeSingleUncertain(qId, optId) {
  const cur = INTAKE_ANSWERS[qId];
  const curVal = (cur && typeof cur === 'object') ? cur.value : cur;
  const curUnc = Boolean(cur && typeof cur === 'object' && cur.uncertain);
  if (curVal === optId && curUnc) {
    delete INTAKE_ANSWERS[qId];
  } else {
    INTAKE_ANSWERS[qId] = { value: optId, uncertain: true };
  }
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  scheduleAutoIntakeInference();
}

function toggleIntakeMultiCheck(qId, optId) {
  if (!INTAKE_ANSWERS[qId] || typeof INTAKE_ANSWERS[qId] !== 'object') {
    INTAKE_ANSWERS[qId] = {};
  }
  const cur = INTAKE_ANSWERS[qId][optId];
  if (cur === 'yes' || cur === true) {
    delete INTAKE_ANSWERS[qId][optId];
  } else {
    INTAKE_ANSWERS[qId][optId] = 'yes';
  }
  if (Object.keys(INTAKE_ANSWERS[qId]).length === 0) delete INTAKE_ANSWERS[qId];
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  scheduleAutoIntakeInference();
}

function toggleIntakeMultiUncertain(qId, optId) {
  if (!INTAKE_ANSWERS[qId] || typeof INTAKE_ANSWERS[qId] !== 'object') {
    INTAKE_ANSWERS[qId] = {};
  }
  const cur = INTAKE_ANSWERS[qId][optId];
  if (cur === 'uncertain') {
    delete INTAKE_ANSWERS[qId][optId];
  } else {
    INTAKE_ANSWERS[qId][optId] = 'uncertain';
  }
  if (Object.keys(INTAKE_ANSWERS[qId]).length === 0) delete INTAKE_ANSWERS[qId];
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  scheduleAutoIntakeInference();
}

function setIntakeNumeric(qId, rawVal) {
  const trimmed = String(rawVal ?? '').trim();
  if (trimmed === '') {
    delete INTAKE_ANSWERS[qId];
  } else {
    const num = Number(trimmed);
    if (!Number.isNaN(num)) {
      INTAKE_ANSWERS[qId] = num;
    }
  }
  renderIntakeSectionTabs();
  scheduleAutoIntakeInference(360);
}

function onIntakeHeaderInput() {
  scheduleAutoIntakeInference(420);
}

function onIntakeSexOrHeaderChange() {
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  scheduleAutoIntakeInference(180);
}

function buildIntakePayloadFromDom() {
  const bmiStr = document.getElementById('zsBmiInput')?.value || '';
  return {
    header: {
      chief_complaint_1: document.getElementById('intakeCc1')?.value || '',
      chief_complaint_2: document.getElementById('intakeCc2')?.value || '',
      chief_complaint_3: document.getElementById('intakeCc3')?.value || '',
      current_medications: document.getElementById('intakeMeds')?.value || '',
      past_history: document.getElementById('intakeHistory')?.value || '',
      extra_notes: document.getElementById('zsFreeTextInput')?.value || '',
      sex: document.getElementById('intakeSexSelect')?.value || '',
      bmi: bmiStr ? Number(bmiStr) : null,
      body_frame: document.getElementById('zsBodyFrameSelect')?.value || '',
    },
    answers: INTAKE_ANSWERS,
  };
}

function jumpToMasterFormulas(masterKo) {
  switchTab('tab-builder');
  setBuilderMode('formula');
  const fSel = document.getElementById('formulaSourceFilter');
  if (fSel) {
    fSel.value = masterKo;
    filterFormulaSelect();
  }
}

function setZhengsuAxisFilter(axisId) {
  ZHENGSU_AXIS_FILTER = axisId || 'ALL';
  document.querySelectorAll('#zsAxisFilterBar [role="tab"]').forEach(btn => {
    const active = btn.dataset.axis === ZHENGSU_AXIS_FILTER;
    btn.setAttribute('aria-selected', active ? 'true' : 'false');
    btn.className = (active ? 'btn-obsidian' : 'btn-ghost') + ' text-[11px] px-2 py-0.5 flex-none';
    if (active) btn.scrollIntoView({ block: 'nearest', inline: 'nearest' });
  });
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
}

function setZhengsuTemplateFilter(tmplId) {
  ZHENGSU_TEMPLATE_FILTER = tmplId || 'ALL';
  document.querySelectorAll('#zsTemplateFilterBar [role="tab"]').forEach(btn => {
    const active = btn.dataset.template === ZHENGSU_TEMPLATE_FILTER;
    btn.setAttribute('aria-selected', active ? 'true' : 'false');
    btn.className = (active ? 'btn-obsidian' : 'btn-ghost') + ' text-[11.5px] px-2.5 py-1 flex-none';
    if (active) btn.scrollIntoView({ block: 'nearest', inline: 'nearest' });
  });
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
}

async function applyInferredConstitution(constId) {
  const cSel = document.getElementById('zsConstitutionSelect');
  if (cSel && constId) {
    cSel.value = constId;
    updateAxisCoverageMeter();
    await submitZhengsuInference();
  }
}

function updateAxisCoverageMeter() {
  if (!ZHENGSU_SCHEMA) return;
  const codeToItem = {};
  const codeToAxis = {};
  (ZHENGSU_SCHEMA.symptom_domains || []).forEach(dom => {
    (dom.items || []).forEach(it => {
      codeToItem[it.code] = it;
      codeToAxis[it.code] = it.lineage_axis || dom.lineage_axis || 'axis_modern_organ_neuro';
    });
  });
  const cVal = document.getElementById('zsConstitutionSelect')?.value || 'neutral';
  const counts = {
    axis_shanghan_yakjing: 0,
    axis_sasang_constitution: cVal !== 'neutral' ? 1 : 0,
    axis_wenbing_mucosal: 0,
    axis_modern_organ_neuro: 0,
  };
  Object.keys(ZHENGSU_SELECTED).forEach(c => {
    const ax = codeToAxis[c] || 'axis_modern_organ_neuro';
    counts[ax] = (counts[ax] || 0) + 1;
  });
  const coveredAxes = Object.values(counts).filter(v => v > 0).length;
  const el = document.getElementById('zsAxisBalanceSummary');
  if (el) {
    el.textContent = `4계열 진단 커버리지(${coveredAxes}/4축): 상한·복진 ${counts.axis_shanghan_yakjing} · 사상·체질 ${counts.axis_sasang_constitution} · 온병·점막 ${counts.axis_wenbing_mucosal} · 현대장기·신경혈관 ${counts.axis_modern_organ_neuro}`;
  }
  const tray = document.getElementById('zsSelectedTray');
  if (tray) {
    const entries = Object.entries(ZHENGSU_SELECTED);
    if (!entries.length) {
      tray.innerHTML = `<span class="text-muted">현재 선택된 CPV가 없습니다. 아래 4대 계열 도메인에서 증상·복진·설맥 항목을 클릭하거나 상단 시나리오 프리셋을 선택하세요.</span>`;
    } else {
      tray.innerHTML = `<span class="font-semibold text-ink mr-1">활성 CPV 트레이:</span>` + entries.map(([c, sev]) => {
        const it = codeToItem[c] || { label_ko: c };
        const shortLbl = String(it.label_ko || c).split(' (')[0];
        const isNeg = sev < 0;
        return `<button type="button" onclick="toggleZhengsuSymptom('${escHtml(c)}')" title="클릭하여 해제" class="px-2 py-0.5 rounded border border-hairline surface-card cursor-pointer font-mono-num text-[11px] ${isNeg ? 'text-hub font-semibold' : 'text-ink'}">${isNeg ? '⊘' : '✓'} ${escHtml(shortLbl)} (${sev > 0 ? '×' + sev : sev}) &times;</button>`;
      }).join('');
    }
  }
}

function renderZhengsuSymptomDomains(filterQuery = '') {
  if (!ZHENGSU_SCHEMA) return;
  const q = String(filterQuery || '').trim().toLowerCase();
  const box = document.getElementById('zsSymptomDomainsBox');
  if (!box) return;

  const axisBadgeMap = {
    axis_shanghan_yakjing: 'Axis I · 상한·복진',
    axis_sasang_constitution: 'Axis II · 사상·체질',
    axis_wenbing_mucosal: 'Axis III · 온병·점막',
    axis_modern_organ_neuro: 'Axis IV · 현대장기·신경혈관',
  };

  box.innerHTML = (ZHENGSU_SCHEMA.symptom_domains || []).map(dom => {
    const items = (dom.items || []).filter(it => {
      const itAxis = it.lineage_axis || dom.lineage_axis || 'axis_modern_organ_neuro';
      if (ZHENGSU_AXIS_FILTER !== 'ALL' && itAxis !== ZHENGSU_AXIS_FILTER) return false;
      const itTemplates = it.templates || ['ALL'];
      if (ZHENGSU_TEMPLATE_FILTER !== 'ALL' && !itTemplates.includes(ZHENGSU_TEMPLATE_FILTER)) return false;
      return !q || it.label_ko.toLowerCase().includes(q) || (it.keywords || []).some(k => k.toLowerCase().includes(q));
    });
    if (!items.length) return '';
    const domAxisTag = axisBadgeMap[dom.lineage_axis] || '4-Lineage CPV';
    return `
      <div class="surface-card p-3 space-y-2">
        <div class="flex items-center justify-between gap-2 border-b border-hairline pb-1">
          <span class="text-[12px] font-bold text-sys">${escHtml(dom.domain)}</span>
          <span class="font-mono-num text-[10px] text-muted">${escHtml(domAxisTag)}</span>
        </div>
        <div class="space-y-1.5">
          ${items.map(it => {
            const sev = ZHENGSU_SELECTED[it.code];
            const isOn = sev !== undefined;
            const isNeg = isOn && sev < 0;
            const mark = !isOn ? '☐ ' : (isNeg ? '⊘ [배제] ' : '☑ ');
            const textCls = !isOn ? 'text-muted' : (isNeg ? 'font-bold text-hub' : 'font-bold text-ink');
            return `
              <div class="flex flex-wrap items-center justify-between gap-1.5 p-1.5 rounded ${isOn ? 'subtle-box border border-hairline' : ''}">
                <button type="button" aria-pressed="${isOn ? 'true' : 'false'}" onclick="toggleZhengsuSymptom('${escHtml(it.code)}')" class="text-left text-[12px] ${textCls} cursor-pointer bg-transparent border-0 p-0 flex-1">
                  ${mark}${escHtml(it.label_ko)}
                </button>
                ${isOn ? `
                  <div class="inline-flex gap-1 font-mono-num text-[10.5px]" role="group" aria-label="CPV 중증도 및 음성 배제">
                    <button type="button" onclick="setZhengsuSeverity('${escHtml(it.code)}', 0.7)" class="px-1.5 py-0.5 rounded border cursor-pointer ${sev === 0.7 ? 'btn-obsidian' : 'btn-ghost'}">경0.7</button>
                    <button type="button" onclick="setZhengsuSeverity('${escHtml(it.code)}', 1.0)" class="px-1.5 py-0.5 rounded border cursor-pointer ${sev === 1.0 ? 'btn-obsidian' : 'btn-ghost'}">중1.0</button>
                    <button type="button" onclick="setZhengsuSeverity('${escHtml(it.code)}', 1.5)" class="px-1.5 py-0.5 rounded border cursor-pointer ${sev === 1.5 ? 'btn-obsidian' : 'btn-ghost'}">주1.5</button>
                    <button type="button" onclick="setZhengsuSeverity('${escHtml(it.code)}', -0.8)" title="음성 배제 징후 (SLL-SCC 음수 우도 반영)" class="px-1.5 py-0.5 rounded border cursor-pointer ${sev < 0 ? 'btn-obsidian' : 'btn-ghost'}">배제−0.8</button>
                  </div>
                ` : ''}
              </div>
            `;
          }).join('')}
        </div>
      </div>
    `;
  }).join('');

  const allVals = Object.values(ZHENGSU_SELECTED);
  const posCnt = allVals.filter(v => v > 0).length;
  const negCnt = allVals.filter(v => v < 0).length;
  const cBadge = document.getElementById('zsSelectedCountBadge');
  if (cBadge) cBadge.textContent = `선택 CPV: 양성 ${posCnt}개` + (negCnt ? ` · 배제 ${negCnt}개` : '');
  updateAxisCoverageMeter();
}

function filterZhengsuSymptomGrid(val) {
  renderZhengsuSymptomDomains(val);
}

function toggleZhengsuSymptom(code) {
  if (ZHENGSU_SELECTED[code] !== undefined) {
    delete ZHENGSU_SELECTED[code];
  } else {
    ZHENGSU_SELECTED[code] = 1.0;
  }
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
  scheduleAutoIntakeInference(200);
}

function setZhengsuSeverity(code, sev) {
  ZHENGSU_SELECTED[code] = Number(sev);
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
  scheduleAutoIntakeInference(200);
}

function clearZhengsuSymptoms() {
  ZHENGSU_SELECTED = {};
  INTAKE_ANSWERS = {};
  ['intakeCc1', 'intakeCc2', 'intakeCc3', 'intakeMeds', 'intakeHistory', 'zsFreeTextInput', 'zsBmiInput', 'intakeQuestionSearch'].forEach(id => {
    const el = document.getElementById(id);
    if (el) el.value = '';
  });
  const sexSel = document.getElementById('intakeSexSelect');
  if (sexSel) sexSel.value = '';
  const frameSel = document.getElementById('zsBodyFrameSelect');
  if (frameSel) frameSel.value = '';
  const cSel = document.getElementById('zsConstitutionSelect');
  if (cSel && Array.from(cSel.options).some(o => o.value === 'auto')) cSel.value = 'auto';
  document.querySelectorAll('#zhengsuPresetStrip .preset-chip').forEach(b => b.classList.remove('active'));
  const badge = document.getElementById('intakeLiveSummaryBadge');
  if (badge) badge.textContent = '문진표 초기화됨 · 항목을 체크하면 즉시 연산됩니다';
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
}

async function loadZhengsuPreset(presetId, btnEl) {
  if (!ZHENGSU_SCHEMA) return;
  const intakeSchema = ZHENGSU_SCHEMA.clinical_intake_questionnaire || {};
  const intakePreset = (intakeSchema.intake_presets || []).find(x => x.preset_id === presetId);
  document.querySelectorAll('#zhengsuPresetStrip .preset-chip').forEach(b => b.classList.remove('active'));
  if (btnEl) btnEl.classList.add('active');

  if (intakePreset) {
    ZHENGSU_SELECTED = {};
    INTAKE_ANSWERS = JSON.parse(JSON.stringify(intakePreset.answers || {}));
    const hdr = intakePreset.header || {};
    const setVal = (id, v) => { const el = document.getElementById(id); if (el) el.value = v ?? ''; };
    setVal('intakeCc1', hdr.chief_complaint_1 || '');
    setVal('intakeCc2', hdr.chief_complaint_2 || '');
    setVal('intakeCc3', hdr.chief_complaint_3 || '');
    setVal('intakeMeds', hdr.current_medications || '');
    setVal('intakeHistory', hdr.past_history || '');
    setVal('zsFreeTextInput', hdr.extra_notes || '');
    setVal('intakeSexSelect', hdr.sex || '');
    setVal('zsBmiInput', hdr.bmi ?? '');
    setVal('zsBodyFrameSelect', hdr.body_frame || '');
    const cSel = document.getElementById('zsConstitutionSelect');
    if (cSel) cSel.value = 'auto';
    const tSel = document.getElementById('zsTraditionFilter');
    if (tSel) tSel.value = 'all';
    renderIntakeSectionTabs();
    renderClinicalIntakeQuestionnaire();
    renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
    await submitZhengsuInference();
    return;
  }

  const p = (ZHENGSU_SCHEMA.presets || []).find(x => x.preset_id === presetId);
  if (!p) return;
  INTAKE_ANSWERS = {};
  ZHENGSU_SELECTED = {};
  (p.symptoms || []).forEach(s => { ZHENGSU_SELECTED[s.code] = Number(s.severity || 1.0); });
  const cSel = document.getElementById('zsConstitutionSelect');
  if (cSel) cSel.value = p.constitution || 'auto';
  const tSel = document.getElementById('zsTraditionFilter');
  if (tSel) tSel.value = p.tradition_filter || 'all';
  const ft = document.getElementById('zsFreeTextInput');
  if (ft) ft.value = p.free_text || '';
  renderIntakeSectionTabs();
  renderClinicalIntakeQuestionnaire();
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
  await submitZhengsuInference();
}

async function submitZhengsuInference() {
  if (_INTAKE_AUTO_TIMER) {
    clearTimeout(_INTAKE_AUTO_TIMER);
    _INTAKE_AUTO_TIMER = null;
  }
  const btn = document.getElementById('btnRunZhengsuInfer');
  const out = document.getElementById('zhengsuResultContainer');
  if (!out) return;
  const symptoms = Object.entries(ZHENGSU_SELECTED).map(([code, severity]) => ({ code, severity }));
  const intake = buildIntakePayloadFromDom();
  const constitution = document.getElementById('zsConstitutionSelect')?.value || 'auto';
  const tradition_filter = document.getElementById('zsTraditionFilter')?.value || 'all';
  const parenteral_route = document.getElementById('zsParenteralRoute')?.value || 'auto';
  const free_text = document.getElementById('zsFreeTextInput')?.value || '';
  const bmiVal = document.getElementById('zsBmiInput')?.value || '';
  const frameVal = document.getElementById('zsBodyFrameSelect')?.value || '';
  const anthropometrics = {
    bmi: bmiVal ? Number(bmiVal) : null,
    body_frame: frameVal || null,
  };

  if (btn) btn.disabled = true;
  out.innerHTML = `<div class="surface-card p-5 text-[13px] text-muted">16섹션 실전 문진 응답 &rarr; 136-CPV 변환 &rarr; 53-LPF (AST L0&le;8) &times; 체질 자동 판별 &times; 890 경구처방 &times; 비경구 동물성/식물성 약침 &times; 인간 오르가노이드 생데이터(HOTCS) 실시간 연산 중...</div>`;
  try {
    const res = await fetch('/api/zhengsu/infer', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ symptoms, intake, constitution, tradition_filter, parenteral_route, free_text, anthropometrics, top_n: 12 }),
    });
    const js = await res.json();
    if (!js.ok) {
      out.innerHTML = `<div class="surface-card p-4 text-hub font-semibold">추론 오류: ${escHtml(js.error || '알 수 없는 오류')}</div>`;
      return;
    }
    ZHENGSU_LAST_RESULT = js;
    const ic = js.intake_compilation || {};
    const ansSum = ic.answered_summary || {};
    const liveBadge = document.getElementById('intakeLiveSummaryBadge');
    if (liveBadge) {
      const confN = ansSum.confirmed_count || 0;
      const uncN = ansSum.uncertain_count || 0;
      const numN = ansSum.numeric_count || 0;
      const posCpv = (js.differentiation?.resolved_symptoms || []).filter(s => s.severity > 0).length;
      const negCpv = (js.differentiation?.resolved_symptoms || []).filter(s => s.severity < 0).length;
      liveBadge.textContent = `자동 연산 완료 · ✓ ${confN}건 · ? ${uncN}건 · 수치 ${numN}건 → CPV +${posCpv}` + (negCpv ? ` / 배제 −${negCpv}` : '');
    }
    const axCov = js.differentiation?.axis_coverage || {};
    const axEl = document.getElementById('zsAxisBalanceSummary');
    if (axEl) {
      const covCnt = Object.values(axCov).filter(v => v > 0).length;
      axEl.textContent = `4계열 문진 신호(${covCnt}/4축): 상한 ${axCov.axis_shanghan_yakjing || 0} · 사상 ${axCov.axis_sasang_constitution || 0} · 온병 ${axCov.axis_wenbing_mucosal || 0} · 현대전문 ${axCov.axis_modern_organ_neuro || 0}`;
    }
    const cBadge = document.getElementById('zsSelectedCountBadge');
    if (cBadge) {
      const totResolved = (js.differentiation?.resolved_symptoms || []).length;
      const manualCnt = Object.keys(ZHENGSU_SELECTED).length;
      cBadge.textContent = `파생 CPV ${totResolved}개` + (manualCnt ? ` (수동보정 ${manualCnt}개 포함)` : '');
    }
    renderZhengsuInferenceResult();
  } catch (e) {
    out.innerHTML = `<div class="surface-card p-4 text-hub font-semibold">네트워크 오류: ${escHtml(e.message)}</div>`;
  } finally {
    if (btn) btn.disabled = false;
  }
}

function sortZhengsuOralTable(col) {
  if (ZHENGSU_SORT.col === col) {
    ZHENGSU_SORT.dir = ZHENGSU_SORT.dir === 'desc' ? 'asc' : 'desc';
  } else {
    ZHENGSU_SORT = { col, dir: 'desc' };
  }
  renderZhengsuInferenceResult();
}

async function applyDifferentialPromptAnswer(code, sev) {
  ZHENGSU_SELECTED[code] = Number(sev);
  renderZhengsuSymptomDomains(document.getElementById('zsSymptomSearch')?.value || '');
  await submitZhengsuInference();
}

async function launchDiagnosticFormulaInMode01(slug) {
  if (!slug) return;
  const hasPrebuilt = (CATALOG.completed_reports || []).some(r => r.slug === slug);
  if (hasPrebuilt) {
    await openPrebuiltFromAtlas(slug);
    return;
  }
  launchFormulaFromAtlas(slug);
}

async function openDiagnosticFormulaInAtlas(tradition, slug) {
  const validTrad = ['shanghan', 'sasang', 'wenbing', 'modern_clinical'].includes(tradition) ? tradition : 'shanghan';
  switchTab('tab-atlas');
  await loadFormulaAtlas(validTrad);
  if (ATLAS_DATA && (ATLAS_DATA.nodes || []).some(n => n.slug === slug)) {
    const hit = ATLAS_DATA.nodes.find(n => n.slug === slug);
    onAtlasNodeClick(slug);
    if (hit) focusViewBoxRect(hit.x - 150, hit.y - 120, hit.x + 150, hit.y + 120);
  }
}

function loadZhengsuHerbsIntoOralCart(herbsList, customTitle) {
  if (!Array.isArray(herbsList) || !herbsList.length) return;
  const herbById = Object.fromEntries((CATALOG.herbs || []).map(h => [h.herb_id, h]));
  CART = herbsList.map(item => {
    const hm = herbById[item.herb_id] || {};
    return {
      herb_slug: hm.herb_slug || item.herb_id,
      korean_name: item.herb_name || hm.korean_name || item.herb_id,
      grams: Number(item.grams || 6),
      processing: item.processing || 'raw',
    };
  });
  switchTab('tab-builder');
  setBuilderMode('custom_cart');
  renderCart();
  const cSlug = document.getElementById('customSlugInput');
  if (cSlug && customTitle) cSlug.value = customTitle.replace(/[^가-힣a-zA-Z0-9_]/g, '_').slice(0, 36);
}

function loadZhengsuProposalIntoInjectable(listKind, propIdx) {
  const ph = (ZHENGSU_LAST_RESULT || {}).pharmacopuncture_analysis || {};
  const list =
    listKind === 'single' ? (ph.single_herb_ranked || []) :
    listKind === 'few' ? (ph.few_herb_compositions || []) :
    listKind === 'biologic' ? (ph.parenteral_venom_cell_biologics || []) :
    (ph.proposals || []);
  const p = list[propIdx];
  if (!p) return;
  const herbById = Object.fromEntries((CATALOG.herbs || []).map(h => [h.herb_id, h]));
  const weightItems = Array.isArray(p.herb_weights) && p.herb_weights.length
    ? p.herb_weights
    : (p.herb_ids || []).map(hid => ({ herb_id: hid, grams: 6 }));
  INJ_CART = weightItems.map(w => {
    const hm = herbById[w.herb_id] || {};
    return {
      herb_slug: hm.herb_slug || w.herb_id,
      korean_name: w.herb_name || hm.korean_name || w.herb_id,
      grams: Number(w.grams || 6),
    };
  });
  switchTab('tab-builder');
  setBuilderMode('injectable', true);
  const mSel = document.getElementById('injExtractMethod');
  if (mSel) mSel.value = p.extraction_method || 'water_alcohol_precip';
  if (typeof onInjExtractMethodChange === 'function') onInjExtractMethodChange();
  if (p.ethanol_pct !== undefined && typeof setInjEthanolPct === 'function' && p.extraction_method === 'ethanol_gradient') {
    setInjEthanolPct(Number(p.ethanol_pct || 70));
  }
  const rSel = document.getElementById('injSubRoute');
  if (rSel) rSel.value = p.route_id || 'acupoint_pharmacopuncture';
  const vSel = document.getElementById('injVehicle');
  if (vSel) vSel.value = p.vehicle_id || 'saline_wfi';
  renderInjCart();
  if (typeof refreshParenteralPreview === 'function') refreshParenteralPreview();
}

function renderZhengsuInferenceResult() {
  const js = ZHENGSU_LAST_RESULT;
  const out = document.getElementById('zhengsuResultContainer');
  if (!js || !out) return;
  const diff = js.differentiation || {};
  const lineageBest = js.oral_best_per_lineage || [];
  const oralRows = [...(js.oral_ranked_prescriptions || [])];
  oralRows.sort((a, b) => {
    const va = Number(a[ZHENGSU_SORT.col] ?? 0);
    const vb = Number(b[ZHENGSU_SORT.col] ?? 0);
    return ZHENGSU_SORT.dir === 'desc' ? (vb - va) : (va - vb);
  });
  const mods = js.oral_within_formula_modifications || {};
  const dn = js.oral_de_novo_synthesis || {};
  const ph = js.pharmacopuncture_analysis || {};
  const bioRows = ph.parenteral_venom_cell_biologics || [];
  const orgEvidence = js.human_organoid_evidence || [];
  const constAssess = diff.constitutional_assessment || {};

  const vEntries = Object.entries(diff.v_patient_signature || {})
    .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
    .slice(0, 12);
  const orgEntries = Object.entries(diff.organ_demand || {})
    .sort((a, b) => Number(b[1]) - Number(a[1]));
  const diffQuestions = diff.active_differential_questions || [];
  const completedSet = new Set((CATALOG.completed_reports || []).map(r => r.slug));

  const tierColor =
    ph.feasibility_tier === 'Tier_A_Recommended' ? 'text-[#10B981]' :
    ph.feasibility_tier === 'Tier_C_Oral_Mandatory' ? 'text-hub' : 'text-[#F59E0B]';

  const sortAttr = (col) => ZHENGSU_SORT.col === col ? (ZHENGSU_SORT.dir === 'desc' ? 'descending' : 'ascending') : 'none';
  const sortArrow = (col) => ZHENGSU_SORT.col === col ? (ZHENGSU_SORT.dir === 'desc' ? ' ↓' : ' ↑') : '';
  const intakeComp = js.intake_compilation || {};
  const medNotes = intakeComp.medication_safety_notes || [];

  out.innerHTML = `
    ${medNotes.length ? `
      <div class="surface-card border border-[#F59E0B] p-3.5 space-y-1 text-[12px]">
        <div class="font-bold text-[#B45309]">◎ 복용 중인 양약 · 병용 안전성 자동 점검 알림</div>
        <ul class="m-0 pl-4 space-y-0.5 text-ink">
          ${medNotes.map(n => `<li>${escHtml(n)}</li>`).join('')}
        </ul>
      </div>
    ` : ''}
    <!-- 0. BAYESIAN ACTIVE DIFFERENTIAL QUESTIONS (INFORMATION-GAIN NEXT-BEST CPV PROMPTS) -->
    ${diffQuestions.length ? `
      <div class="surface-card">
        <div class="card-header">
          <div>
            <h2 class="card-title">Active Bayesian Differential Prompts · 감별 정밀도를 높이는 추천 확인 문진 (Top ${diffQuestions.length} Information-Gain CPV)</h2>
            <div class="text-[12px] text-muted">현재 경쟁 중인 상위 잠재 병태생리 인자(LPF) 간 우도 분산과 미탐색 진단 계열을 분석하여, 추가 확인 시 처방 사후확률 변별력을 가장 크게 높이는 문진 항목입니다.</div>
          </div>
        </div>
        <div class="card-body grid grid-cols-1 md:grid-cols-2 xl:grid-cols-5 gap-2.5">
          ${diffQuestions.map(dq => `
            <div class="subtle-box p-2.5 flex flex-col justify-between space-y-2">
              <div class="space-y-1">
                <div class="font-mono-num text-[10px] text-sys font-bold">${escHtml(dq.domain)} · IG ${dq.info_gain_score}</div>
                <div class="text-[12px] font-semibold text-ink leading-snug">${escHtml(dq.label_ko.split(' (')[0])}</div>
                ${(dq.discriminates_lpfs || []).length ? `<div class="text-[10.5px] text-muted">감별 표적: ${escHtml(dq.discriminates_lpfs.join(' vs '))}</div>` : ''}
              </div>
              <div class="flex gap-1 pt-1">
                <button type="button" class="btn-obsidian text-[10.5px] px-2 py-0.5 flex-1 justify-center" onclick="applyDifferentialPromptAnswer('${escHtml(dq.code)}', 1.0)">+양성</button>
                <button type="button" class="btn-ghost text-[10.5px] px-2 py-0.5 flex-1 justify-center" onclick="applyDifferentialPromptAnswer('${escHtml(dq.code)}', -0.8)">&minus;배제</button>
              </div>
            </div>
          `).join('')}
        </div>
      </div>
    ` : ''}

    <!-- 1. QTMIG LPF ENDOTYPE DECOMPOSITION, STAGE 8 ORGAN DEMAND & STAGE 9 TRANSCRIPTOMIC DEMAND CARD -->
    <div class="surface-card">
      <div class="card-header">
        <div>
          <h2 class="card-title">Step 1 · Composite Pathophysiological Endotype (CPE): <span class="text-gut">${escHtml(diff.composite_endotype_en || diff.composite_syndrome_ko || '')}</span></h2>
          <div class="text-[12px] text-muted mt-0.5">${escHtml(diff.threshold_mode || '')} · 장관-전신 구획 게이트(&gamma;_gut)=<b class="font-mono-num">${diff.gamma_gut_patient}</b> · Thermal Index=<b class="font-mono-num">${diff.patient_heat_index}</b> · Bioenergetic Deficiency Index=<b class="font-mono-num">${diff.patient_deficiency_index}</b></div>
        </div>
        <div class="font-mono-num text-[11.5px] px-2.5 py-1 rounded subtle-box">${escHtml((diff.constitution || {}).label_ko || '')}</div>
      </div>
      ${(constAssess.sasang_probabilities || []).length ? `
        <div class="px-5 py-2.5 border-b border-hairline subtle-box flex flex-wrap items-center justify-between gap-2 text-[11.8px]">
          <div>
            <b class="text-ink">문진(소증·체형·CCMQ) 기반 체질 확률 추정:</b>
            <span class="font-mono-num text-sys font-semibold ml-1">사상 1위: ${escHtml(constAssess.sasang_probabilities[0].label_ko.split(' (')[0])} (${constAssess.sasang_probabilities[0].probability_pct}%)</span>
            ${(constAssess.nine_type_probabilities || []).length ? `<span class="font-mono-num text-gut font-semibold ml-2">· 9종체질 1위: ${escHtml(constAssess.nine_type_probabilities[0].label_ko.split('] ')[1] || constAssess.nine_type_probabilities[0].label_ko)} (${constAssess.nine_type_probabilities[0].probability_pct}%)</span>` : ''}
          </div>
          ${constAssess.recommended_constitution_id && constAssess.recommended_constitution_id !== ((diff.constitution || {}).id) ? `
            <button type="button" class="btn-ghost text-[11px] px-2.5 py-0.5" onclick="applyInferredConstitution('${escHtml(constAssess.recommended_constitution_id)}')">추정 체질(${escHtml(constAssess.recommended_label_ko.split(' (')[0])}) 사전분포로 즉시 재적용 &rarr;</button>
          ` : '<span class="font-mono-num text-[11px] text-gut font-semibold">현재 체질 사전분포 반영됨</span>'}
        </div>
      ` : ''}
      <div class="card-body grid grid-cols-1 lg:grid-cols-12 gap-4">
        <div class="lg:col-span-3 subtle-box p-3.5 space-y-2">
          <div class="text-[12px] font-bold text-sys">Anatomical Compartment Factors (ACF · #01~#20)</div>
          <div class="space-y-1.5">
            ${(diff.active_locations || []).map(z => `
              <div class="text-[12px]"><b class="text-ink">${escHtml(z.name_ko)}</b> <span class="font-mono-num text-gut font-bold">${z.score} pts</span> <span class="text-[11px] text-muted">(${escHtml(z.grade)})</span><div class="text-[11px] text-muted">${escHtml((z.evidence || []).join(' · '))}</div></div>
            `).join('') || '<div class="text-muted text-[12px]">성립 ACF 구획 없음</div>'}
          </div>
        </div>
        <div class="lg:col-span-3 subtle-box p-3.5 space-y-2">
          <div class="text-[12px] font-bold text-hub">Pathophysiological Perturbation Factors (PPF · #21~#53)</div>
          <div class="space-y-1.5">
            ${(diff.active_natures || []).map(z => `
              <div class="text-[12px]"><b class="text-ink">${escHtml(z.name_ko)}</b> <span class="font-mono-num text-hub font-bold">${z.score} pts</span> <span class="text-[11px] text-muted">(${escHtml(z.grade)})</span><div class="text-[11px] text-muted">${escHtml((z.evidence || []).join(' · '))}</div></div>
            `).join('') || '<div class="text-muted text-[12px]">성립 PPF 병태 없음</div>'}
          </div>
        </div>
        <div class="lg:col-span-3 subtle-box p-3.5 space-y-2">
          <div class="text-[12px] font-bold text-ink">Stage 8 · 6-Organ Tropism Demand (<code>u_organ</code>)</div>
          <div class="space-y-1.5">
            ${orgEntries.map(([orgName, val]) => {
              const shortOrg = String(orgName).includes('(') ? String(orgName).split('(')[1].replace(')', '') : orgName;
              const pctW = Math.min(100, Math.round(Number(val) * 210));
              return `
                <div class="space-y-0.5">
                  <div class="flex justify-between text-[11px]"><span>${escHtml(shortOrg)}</span><span class="font-mono-num font-semibold">${(Number(val) * 100).toFixed(1)}%</span></div>
                  <div class="h-1.5 rounded bg-[#E2E8F0] overflow-hidden"><div style="width:${pctW}%;height:100%;background:var(--accent-gut);"></div></div>
                </div>
              `;
            }).join('')}
          </div>
        </div>
        <div class="lg:col-span-3 subtle-box p-3.5 space-y-2">
          <div class="text-[12px] font-bold text-ink">Stage 9 · Host-Gene Demand Vector (<code>v_patient</code>)</div>
          <div class="flex flex-wrap gap-1.5">
            ${vEntries.map(([g, val]) => `
              <span class="font-mono-num text-[11px] px-2 py-0.5 rounded surface-card ${val > 0 ? 'text-hub' : 'text-sys'}">${escHtml(g)} ${val > 0 ? '+' : ''}${Number(val).toFixed(2)}</span>
            `).join('')}
          </div>
          <div class="text-[11px] text-muted pt-1">양수(+) 과발현 병적 유전자는 억제(&minus;), 음수(&minus;) 결핍 보호 유전자(eNOS·TJP1·AMPK 등)는 복구(+)할수록 Stage 9 코사인 역전(<code>TRS</code>)이 극대화됩니다.</div>
        </div>
      </div>
    </div>

    <!-- 1B. 4-LINEAGE BEST-MATCHED CONSENSUS MATRIX -->
    ${lineageBest.length ? `
      <div class="surface-card">
        <div class="card-header">
          <div>
            <h2 class="card-title">Step 2A-0 · 4-Lineage Consensus Matrix (4대 임상 계열별 #1 최상위 정합 처방 &amp; 기존 워크스테이션 직결)</h2>
            <div class="text-[12px] text-muted">동일 환자의 CPV &rarr; 53-LPF &rarr; Stage 8·9 수요에 대해 상한금궤·사상의학·온병학·현대전문임상 각 계열에서 독립 도출된 최상위 처방을 기존 <code>MODE 01</code>·<code>4대 계보도</code>·<code>MODE 03</code>로 곧바로 연결합니다.</div>
          </div>
        </div>
        <div class="card-body grid grid-cols-1 md:grid-cols-2 xl:grid-cols-4 gap-3.5">
          ${lineageBest.map(lb => {
            const isPrebuilt = completedSet.has(lb.slug);
            return `
              <div class="subtle-box p-3.5 flex flex-col justify-between space-y-2.5">
                <div class="space-y-1">
                  <div class="font-mono-num text-[10.5px] font-bold text-sys uppercase">${escHtml(lb.lineage_label_ko)}</div>
                  <div class="font-bold text-[13px] text-ink">${escHtml(lb.korean_name)}</div>
                  <div class="font-mono-num text-[11.5px] text-gut font-semibold">Score ${Number(lb.composite_score).toFixed(3)} · TRS ${Number(lb.trs_patient).toFixed(4)} · Z=${Number(lb.z_spec).toFixed(2)}</div>
                  <div class="text-[11.5px] text-muted leading-snug">${escHtml(lb.herb_summary_ko)}</div>
                </div>
                <div class="flex flex-wrap gap-1 pt-1">
                  <button type="button" class="btn-obsidian text-[11px] px-2 py-1 flex-1 justify-center" onclick="launchDiagnosticFormulaInMode01('${escHtml(lb.slug)}')">${isPrebuilt ? '10단계 리포트 열기' : 'MODE 01 원방 실행'}</button>
                  <button type="button" class="btn-ghost text-[11px] px-2 py-1 justify-center" onclick="openDiagnosticFormulaInAtlas('${escHtml(lb.lineage_key)}', '${escHtml(lb.slug)}')">계보도</button>
                  <button type="button" class="btn-ghost text-[11px] px-2 py-1 justify-center" onclick='loadZhengsuHerbsIntoOralCart(${JSON.stringify(lb.herbs)}, ${JSON.stringify(lb.slug)})'>MODE 03</button>
                </div>
              </div>
            `;
          }).join('')}
        </div>
      </div>
    ` : ''}

    <!-- 2. ORAL RANKED PRESCRIPTIONS (SORTABLE RESPONSIVE TABLE) -->
    <div class="surface-card">
      <div class="card-header">
        <div>
          <h2 id="caption-zs-oral" class="card-title">Step 2A · [경구 탕제] 890처방 통합 사후확률 순위 (한국 1첩 등가 용량 표준화 &times; LPF 정합 &times; Stage 1~9 전사체 역전)</h2>
          <div class="text-[12px] text-muted">한·중 용량 단위 차이(한국 <code>1첩[0.5일분]</code> vs 중국 현대 <code>1일1제[×0.50 환산]</code>·온병 <code>1일1제[×0.72 환산]</code>·대환제 <code>1첩 등가</code>) 및 약재 수·성분 밀도를 직교 보정한 공정 비교 순위입니다.</div>
        </div>
      </div>
      <div tabindex="0" role="region" aria-labelledby="caption-zs-oral" class="table-wrapper">
        <table class="data-table">
          <thead>
            <tr>
              <th scope="col">순위 · 처방명</th>
              <th scope="col" aria-sort="${sortAttr('posterior_prob_pct')}"><button type="button" onclick="sortZhengsuOralTable('posterior_prob_pct')" class="bg-transparent border-0 p-0 font-bold text-ink cursor-pointer">Posterior P(%)${sortArrow('posterior_prob_pct')}</button></th>
              <th scope="col" aria-sort="${sortAttr('s_zhengsu')}"><button type="button" onclick="sortZhengsuOralTable('s_zhengsu')" class="bg-transparent border-0 p-0 font-bold text-ink cursor-pointer">LPF Concordance${sortArrow('s_zhengsu')}</button></th>
              <th scope="col" aria-sort="${sortAttr('trs_patient')}"><button type="button" onclick="sortZhengsuOralTable('trs_patient')" class="bg-transparent border-0 p-0 font-bold text-ink cursor-pointer">Transcriptome TRS${sortArrow('trs_patient')}</button></th>
              <th scope="col" aria-sort="${sortAttr('z_spec')}"><button type="button" onclick="sortZhengsuOralTable('z_spec')" class="bg-transparent border-0 p-0 font-bold text-ink cursor-pointer">Specificity Z${sortArrow('z_spec')}</button></th>
              <th scope="col">역전 표적 유전자</th>
              <th scope="col">구성 본초 (g) &amp; 워크스테이션 실행</th>
            </tr>
          </thead>
          <tbody>
            ${oralRows.map((r) => `
              <tr>
                <th scope="row" class="text-[12px]">
                  <div class="font-bold text-ink">#${r.rank} ${escHtml(r.korean_name)}</div>
                  <div class="text-[11px] text-muted">${escHtml(r.category)} · ${escHtml(r.confidence_grade)}</div>
                  ${r.dosage_basis_badge_ko ? `<div class="mt-0.5"><span class="font-mono-num text-[10px] px-1.5 py-0.5 rounded bg-slate-100 text-slate-700 border border-slate-200">${escHtml(r.dosage_basis_badge_ko)} · 1첩 ${Number(r.korean_1cheop_total_grams || 0).toFixed(1)}g${(r.dosage_kappa && Number(r.dosage_kappa) < 0.99) ? ` (원전 1제 ${Number(r.raw_total_grams || 0).toFixed(1)}g)` : ''}</span></div>` : ''}
                  ${(r.organoid_evidence_badges || []).length ? `<div class="flex flex-wrap gap-1 mt-1">${r.organoid_evidence_badges.map(b => `<span class="font-mono-num text-[10px] px-1.5 py-0.5 rounded bg-[#0F766E]/12 text-gut font-semibold">Organoid ${escHtml(b)}</span>`).join('')}</div>` : ''}
                </th>
                <td data-label="사후확률" class="font-mono-num font-bold text-gut text-[13px]">${Number(r.posterior_prob_pct).toFixed(2)}%</td>
                <td data-label="LPF 정합도" class="font-mono-num">${Number(r.s_zhengsu).toFixed(3)}</td>
                <td data-label="전사체 TRS" class="font-mono-num font-semibold text-sys">${Number(r.trs_patient).toFixed(4)}</td>
                <td data-label="특이도 Z" class="font-mono-num">${Number(r.z_spec).toFixed(2)}</td>
                <td data-label="역전 유전자" class="font-mono-num text-[11px]">${escHtml((r.reversed_genes || []).join(', ') || '-')}</td>
                <td data-label="구성 및 실행" class="text-[11.5px] space-y-1.5">
                  <div>${escHtml(r.herb_summary_ko)}</div>
                  <div class="font-mono-num text-[10.5px] text-muted">Stage4·8 귀경/양익=${Number(r.s_organ_wing).toFixed(2)} · 체질/약징=${Number(r.s_constitution).toFixed(2)} · ADMET=${Number(r.clean_admet_fraction).toFixed(2)}</div>
                  <div class="flex flex-wrap gap-1">
                    <button type="button" class="btn-obsidian text-[11px] px-2 py-0.5" onclick="launchDiagnosticFormulaInMode01('${escHtml(r.slug)}')">${completedSet.has(r.slug) ? '리포트 열기' : 'MODE 01 원방'}</button>
                    <button type="button" class="btn-ghost text-[11px] px-2 py-0.5" onclick="openDiagnosticFormulaInAtlas('${escHtml(r.tradition)}', '${escHtml(r.slug)}')">계보도 비교</button>
                    <button type="button" class="btn-ghost text-[11px] px-2 py-0.5" onclick='loadZhengsuHerbsIntoOralCart(${JSON.stringify(r.herbs)}, ${JSON.stringify(r.slug)})'>MODE 03 가감 &rarr;</button>
                  </div>
                </td>
              </tr>
            `).join('')}
          </tbody>
        </table>
      </div>
    </div>

    <!-- 3. ORAL WITHIN-FORMULA MODIFICATION & DE NOVO SYNTHESIS -->
    <div class="grid grid-cols-1 lg:grid-cols-12 gap-6">
      <div class="lg:col-span-6 surface-card">
        <div class="card-header">
          <div>
            <h2 class="card-title">Step 2B · [경구] 1위 처방 반사실적 가감(+가미/&minus;거제) 및 Hill 용량비율 최적화</h2>
            <div class="text-[12px] text-muted">기준: <b>${escHtml(mods.base_korean_name || '')}</b> (기본 TRS=${mods.base_trs ?? 0})</div>
          </div>
        </div>
        <div class="card-body space-y-2.5">
          ${(mods.proposals || []).map(m => `
            <div class="subtle-box p-3 space-y-1.5">
              <div class="flex flex-wrap items-center justify-between gap-2">
                <span class="font-bold text-[12.5px] text-ink">[${escHtml(m.mod_type)}] ${escHtml(m.action_ko)}</span>
                <span class="font-mono-num text-[12px] font-bold text-gut">&Delta;TRS ${m.delta_trs >= 0 ? '+' : ''}${Number(m.delta_trs).toFixed(4)} &rarr; ${Number(m.new_trs).toFixed(4)}</span>
              </div>
              <div class="text-[11.5px] text-muted">${escHtml(m.rationale_ko)}</div>
              <button type="button" class="btn-ghost text-[11px] px-2.5 py-1" onclick='loadZhengsuHerbsIntoOralCart(${JSON.stringify(m.modified_herbs)}, "QTMIG_Mod")'>이 가감·용량조정안으로 분석 &rarr;</button>
            </div>
          `).join('') || '<div class="text-muted text-[12px]">원방 구성이 현재 전사체 수요에 이미 최적 수렴되어 있습니다.</div>'}
        </div>
      </div>

      <div class="lg:col-span-6 surface-card">
        <div class="card-header">
          <div>
            <h2 class="card-title">Step 2C · [경구] QTMIG De Novo 5-Herb Oral Synthesis (신규 자율 구성)</h2>
            <div class="text-[12px] text-muted">경구 유효 225종 소재에서 전사체 역전·양익 시너지·체질 안전성을 부분모듈 최적화한 맞춤 신방 (주사전용 펩타이드 자동 배제)</div>
          </div>
        </div>
        <div class="card-body space-y-3">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <span class="font-bold text-[13px] text-sys">${escHtml(dn.title_ko || '')}</span>
            <span class="font-mono-num text-[12px] font-bold text-gut">TRS=${dn.trs_patient} · Clean ADMET=${dn.clean_admet_fraction}</span>
          </div>
          <div class="space-y-1.5">
            ${(dn.herbs || []).map(h => `
              <div class="subtle-box px-3 py-2 flex flex-wrap items-center justify-between gap-2 text-[12px]">
                <div><b class="text-ink">${escHtml(h.herb_name)} ${h.grams}g</b> <span class="text-muted">(${escHtml(h.role_ko)})</span></div>
                <div class="text-[11px] text-muted">${escHtml(h.yakjing_note)}</div>
              </div>
            `).join('')}
          </div>
          <div class="flex flex-wrap items-center justify-between gap-2 pt-1">
            <span class="font-mono-num text-[11px] text-muted">역전 유전자: ${escHtml((dn.reversed_genes || []).join(', '))}</span>
            <button type="button" class="btn-obsidian text-[12px]" onclick='loadZhengsuHerbsIntoOralCart(${JSON.stringify(dn.herbs || [])}, "QTMIG_DeNovo_5Herb")'>이 신방으로 10-Stage 실행 &rarr;</button>
          </div>
        </div>
      </div>
    </div>

    <!-- 3B. HUMAN PATIENT/DONOR ORGANOID & MUCOSAL RAW-TRANSCRIPTOME EVIDENCE GROUNDING -->
    <div class="surface-card">
      <div class="card-header flex-wrap gap-2">
        <div>
          <h2 class="card-title">Step 2D · 인간 환자/건강인 유래 오르가노이드 &amp; 점막 생검 전사체 생데이터(GEO / SRA / GSA) 실증 근거</h2>
          <div class="text-[12px] text-muted">현재 문진에서 도출된 병태 엔도타입(<code>CPE</code>)·표적 장기 점막 및 상위 추천 처방/본초를 실제 인간 오르가노이드·점막 전사체 생데이터(<code>HOTCS</code> 유전자 방향 정합도)와 자동 교차 검증한 근거입니다.</div>
        </div>
        <div class="flex gap-2">
          <button type="button" class="btn-ghost text-[11.5px]" onclick="openOrganoidCorpusModal()">전체 생데이터 레퍼런스 보기</button>
          <button type="button" class="btn-obsidian text-[11.5px]" onclick="triggerOrganoidRadarRefresh()">정기 생데이터 스캔 갱신</button>
        </div>
      </div>
      <div class="card-body grid grid-cols-1 md:grid-cols-2 xl:grid-cols-3 gap-3.5">
        ${orgEvidence.length ? orgEvidence.map(ev => `
          <div class="subtle-box p-3.5 flex flex-col justify-between space-y-2">
            <div class="space-y-1">
              <div class="flex items-center justify-between gap-2">
                <a href="${escHtml(ev.raw_data_url)}" target="_blank" rel="noopener noreferrer" class="font-mono-num text-[11.5px] font-bold text-sys underline">${escHtml(ev.primary_accession)}${ev.n_samples ? ` (n=${ev.n_samples})` : ''} &nearr;</a>
                <span class="font-mono-num text-[10.5px] px-1.5 py-0.5 rounded surface-card text-gut font-bold">HOTCS ${Number(ev.hotcs_direction_concordance || 0).toFixed(2)}</span>
              </div>
              <div class="text-[11px] font-semibold text-gut">${escHtml(ev.donor_origin)}</div>
              <div class="font-bold text-[12.5px] text-ink leading-snug">${escHtml(ev.formula_or_agent_ko)}</div>
              <div class="text-[11.5px] text-ink leading-relaxed">${escHtml(ev.key_finding_ko)}</div>
            </div>
            <div class="pt-1.5 border-t border-hairline space-y-1 text-[10.8px]">
              <div class="font-semibold text-sys">${escHtml(ev.match_rationale_ko)}</div>
              <div class="text-muted">번역 한계 가드레일: ${escHtml(ev.translational_guardrail_ko)}</div>
            </div>
          </div>
        `).join('') : '<div class="text-muted text-[12px] col-span-full">직접 매칭되는 인간 오르가노이드 생데이터 항목이 없습니다. 우측 상단 버튼에서 전체 레퍼런스를 조회할 수 있습니다.</div>'}
      </div>
    </div>

    <!-- 4. INDEPENDENT ROUTE-SEPARATED PARENTERAL / PHARMACOPUNCTURE (BOTANICAL 1~3 HERB + ANIMAL TISSUE/CELL & PURIFIED VENOM) -->
    <div class="surface-card">
      <div class="card-header flex-wrap gap-2">
        <div>
          <h2 class="card-title">Step 3 · [비경구 · 약침 독립 추론 트랙] 식물성 단방(1미)·소수복합(2~3미) 추출액 &amp; 비경구 전용 동물성 약침(조직·세포 재생 &amp; 정제 동물독) 추론</h2>
          <div class="text-[12.5px] font-bold mt-1 ${tierColor}">${escHtml(ph.feasibility_badge_ko || '')}</div>
        </div>
        <div class="font-mono-num text-[11px] px-2.5 py-1 rounded subtle-box">
          스크리닝: <b>${ph.screened_botanical_herbs || 172}식물본초 &times; ${ph.screened_extraction_regimes || 8}추출법 + ${ph.screened_animal_biologics || 9}종 비경구 전용 동물성 분획</b> · 커버리지 <b>${ph.parenteral_coverage_pct ?? 0}%</b>
        </div>
      </div>
      <div class="card-body space-y-5">
        <div class="subtle-box p-3.5 space-y-2 text-[12.3px] leading-relaxed">
          <div class="font-semibold text-ink">${escHtml(ph.feasibility_summary_ko || '')}</div>
          <div class="text-[12px] text-sys font-semibold">표적 투여 혈위 · 분절 가이드: ${escHtml(ph.segmental_acupoint_guide_ko || '')}</div>
          <ul class="m-0 pl-4 space-y-1 text-[11.5px] text-muted">
            ${(ph.scientific_constraints_ko || []).map(c => `<li>${escHtml(c)}</li>`).join('')}
          </ul>
        </div>

        <!-- 3A. SINGLE-HERB (단방 1미) BOTANICAL EXTRACTION RANKING -->
        <div class="space-y-2">
          <div class="flex flex-wrap items-baseline justify-between gap-2">
            <h3 id="caption-zs-inj-single" class="text-[13.5px] font-bold text-ink m-0">Step 3A · 식물성 단방(1미) 다중용매 추출 약침 확률 순위</h3>
            <span class="text-[11.5px] text-muted">단일 식물 원약재 추출 (공침전 &Delta;HSP = 0 · 0.22 &mu;m 제균여과 통과)</span>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-zs-inj-single" class="table-wrapper">
            <table class="data-table">
              <thead>
                <tr>
                  <th scope="col">순위 · 단방 본초</th>
                  <th scope="col">Posterior P(%)</th>
                  <th scope="col">최적 추출공법 · 대체공법</th>
                  <th scope="col">0.22 &mu;m 보존 유효성분</th>
                  <th scope="col">비경구 TRS · Z</th>
                  <th scope="col">MRGPRX2 / 용혈</th>
                  <th scope="col">MODE 05 연동</th>
                </tr>
              </thead>
              <tbody>
                ${(ph.single_herb_ranked || []).map((p, idx) => `
                  <tr>
                    <th scope="row" class="text-[12px]">
                      <div class="font-bold text-ink">#${p.rank || (idx + 1)} ${escHtml(p.herbs_ko)}</div>
                      <div class="text-[11px] text-muted">${escHtml(p.rationale_ko || p.design_type)}</div>
                    </th>
                    <td data-label="사후확률" class="font-mono-num font-bold text-gut text-[13px]">${Number(p.posterior_prob_pct ?? 0).toFixed(2)}%</td>
                    <td data-label="추출공법·경로" class="text-[11.8px]">
                      <div class="font-semibold text-sys">${escHtml(p.extraction_label_ko)}</div>
                      <div class="text-muted">${escHtml(p.route_label_ko)} · ${escHtml(p.vehicle_label_ko)}</div>
                      ${(p.alternate_extractions_ko || []).length ? `<div class="text-[10.8px] text-muted">차선: ${escHtml(p.alternate_extractions_ko.join(' / '))}</div>` : ''}
                    </td>
                    <td data-label="보존 유효성분" class="text-[11.5px]">
                      <div class="font-mono-num">${escHtml((p.retained_compounds || []).join(', '))}</div>
                      ${(p.filtered_out || []).length ? `<div class="text-[10.8px] text-muted">여과배제: ${escHtml(p.filtered_out.join(', '))}</div>` : ''}
                    </td>
                    <td data-label="비경구 TRS" class="font-mono-num font-bold text-gut">
                      ${Number(p.trs_parenteral).toFixed(4)} <span class="text-[11px] text-sys">(Z=${Number(p.z_spec_inj ?? 0).toFixed(2)})</span>
                      <div class="text-[10.5px] font-normal text-muted">${escHtml((p.reversed_genes || []).slice(0, 5).join(', '))}</div>
                    </td>
                    <td data-label="안전성 QSAR" class="font-mono-num text-[11.5px]">
                      <div>MRGPRX2: <b>${p.mrgprx2_risk}</b> · 용혈: <b>${p.hemolysis_risk}</b></div>
                      <div class="text-[11px] text-gut font-semibold">${escHtml(p.safety_grade)}</div>
                    </td>
                    <td data-label="스튜디오 적재">
                      <button type="button" class="btn-ghost text-[11.5px] px-2.5 py-1" onclick="loadZhengsuProposalIntoInjectable('single', ${idx})">MODE 05 단방 적재 &rarr;</button>
                    </td>
                  </tr>
                `).join('')}
              </tbody>
            </table>
          </div>
        </div>

        <!-- 3B. FEW-HERB (2~3미 소수 복합) BOTANICAL EXTRACTION COMPOSITIONS -->
        <div class="space-y-2 pt-2">
          <div class="flex flex-wrap items-baseline justify-between gap-2">
            <h3 id="caption-zs-inj-few" class="text-[13.5px] font-bold text-ink m-0">Step 3B · 식물성 소수 약재(2~3미) 복합 추출 약침 구성 추론 (동일용매 공추출 &amp; 증류+수침 이원배합)</h3>
            <span class="text-[11.5px] text-muted">단방 대비 미역전 표적 유전자 상보 결합 (&Delta;TRS 시너지 검증)</span>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-zs-inj-few" class="table-wrapper">
            <table class="data-table">
              <thead>
                <tr>
                  <th scope="col">순위 · 2~3미 추출 배합 (g 비율)</th>
                  <th scope="col">Posterior P(%)</th>
                  <th scope="col">공추출 · 이원배합 공정 &amp; 호환도</th>
                  <th scope="col">0.22 &mu;m 통과 주요 성분</th>
                  <th scope="col">복합 TRS (&Delta;시너지)</th>
                  <th scope="col">복합 안전성 QSAR</th>
                  <th scope="col">MODE 05 연동</th>
                </tr>
              </thead>
              <tbody>
                ${(ph.few_herb_compositions || []).map((p, idx) => `
                  <tr>
                    <th scope="row" class="text-[12px]">
                      <div class="font-bold text-ink">#${p.rank || (idx + 1)} ${escHtml(p.herbs_ko)}</div>
                      <div class="text-[11px] text-muted">${escHtml(p.design_type)} · ${escHtml(p.rationale_ko || '')}</div>
                    </th>
                    <td data-label="사후확률" class="font-mono-num font-bold text-gut text-[13px]">${Number(p.posterior_prob_pct ?? 0).toFixed(2)}%</td>
                    <td data-label="공추출·경로" class="text-[11.8px]">
                      <div class="font-semibold text-sys">${escHtml(p.extraction_label_ko)}</div>
                      <div class="text-[11px] text-ink">${escHtml(p.co_extraction_mode_ko || '')}</div>
                      <div class="text-muted text-[11px]">${escHtml(p.route_label_ko)} · ${escHtml(p.vehicle_label_ko)}</div>
                    </td>
                    <td data-label="보존 유효성분" class="text-[11.5px]">
                      <div class="font-mono-num">${escHtml((p.retained_compounds || []).join(' · '))}</div>
                    </td>
                    <td data-label="복합 TRS" class="font-mono-num font-bold text-gut">
                      ${Number(p.trs_parenteral).toFixed(4)}
                      <span class="text-[11px] ${Number(p.synergy_delta_trs || 0) >= 0 ? 'text-sys' : 'text-muted'}">(&Delta;${Number(p.synergy_delta_trs || 0) >= 0 ? '+' : ''}${Number(p.synergy_delta_trs || 0).toFixed(4)})</span>
                      <div class="text-[10.5px] font-normal text-muted">${escHtml((p.reversed_genes || []).slice(0, 5).join(', '))}</div>
                    </td>
                    <td data-label="복합 안전성" class="font-mono-num text-[11.5px]">
                      <div>MRGPRX2: <b>${p.mrgprx2_risk}</b> · 용혈: <b>${p.hemolysis_risk}</b> · 침전: <b>${p.wfi_precip_risk}</b></div>
                      <div class="text-[11px] text-gut font-semibold">${escHtml(p.safety_grade)}</div>
                    </td>
                    <td data-label="스튜디오 적재">
                      <button type="button" class="btn-obsidian text-[11.5px] px-2.5 py-1" onclick="loadZhengsuProposalIntoInjectable('few', ${idx})">MODE 05 복합 적재 &rarr;</button>
                    </td>
                  </tr>
                `).join('')}
              </tbody>
            </table>
          </div>
        </div>

        <!-- 3C. ROUTE-SEPARATED ANIMAL-DERIVED PHARMACOPUNCTURE (ANIMAL TISSUE/CELL REGENERATIVE & PURIFIED ANIMAL VENOM PEPTIDES) -->
        <div class="space-y-2 pt-2">
          <div class="flex flex-wrap items-baseline justify-between gap-2">
            <h3 id="caption-zs-inj-bio" class="text-[13.5px] font-bold text-ink m-0">Step 3C · [비경구 전용 동물성 약침] 동물 조직·세포 재생 분획(녹용·자하거·PDRN·아텔로콜라겐) &amp; 정제 동물독[베놈] 펩타이드(봉독·아파민·사독·히루딘·오공) 추론</h3>
            <span class="text-[11.5px] text-gut font-semibold">경구 소화효소 분해(F_oral &lt; 2%)로 경구 트랙 원천 배제 · 비경구 정제 동물성 분획 전용</span>
          </div>
          <div tabindex="0" role="region" aria-labelledby="caption-zs-inj-bio" class="table-wrapper">
            <table class="data-table">
              <thead>
                <tr>
                  <th scope="col">순위 · 비경구 전용 동물성 분획</th>
                  <th scope="col">Posterior P(%)</th>
                  <th scope="col">국제 검증 DB &amp; 정제 규격</th>
                  <th scope="col">비경구 TRS · 역전 표적</th>
                  <th scope="col">DBAASP 용혈 · MRGPRX2 프로토콜</th>
                  <th scope="col">MODE 05 연동</th>
                </tr>
              </thead>
              <tbody>
                ${bioRows.length ? bioRows.map((b, idx) => `
                  <tr>
                    <th scope="row" class="text-[12px]">
                      <div class="font-bold text-ink">#${b.rank || (idx + 1)} ${escHtml(b.herbs_ko)}</div>
                      <div class="text-[11px] text-muted">${escHtml(b.biologic_class)} · 경구흡수율 ${b.gi_oral_bioavailability_pct}%</div>
                    </th>
                    <td data-label="사후확률" class="font-mono-num font-bold text-gut text-[13px]">${Number(b.posterior_prob_pct ?? 0).toFixed(2)}%</td>
                    <td data-label="검증 DB·정제" class="text-[11.5px]">
                      <div class="font-semibold text-sys">${escHtml(b.source_db)}</div>
                      <div class="text-muted">${escHtml(b.purification_process_ko)} (${b.standard_conc_mg_ml} mg/mL)</div>
                    </td>
                    <td data-label="비경구 TRS" class="font-mono-num font-bold text-gut">
                      ${Number(b.trs_parenteral).toFixed(4)}
                      <div class="text-[10.5px] font-normal text-muted">${escHtml((b.reversed_genes || []).join(', '))}</div>
                    </td>
                    <td data-label="안전성 프로토콜" class="text-[11.3px]">
                      <div class="font-mono-num">MRGPRX2: <b>${b.mrgprx2_risk}</b> · 용혈: <b>${b.hemolysis_risk}</b></div>
                      <div class="text-muted">${escHtml(b.safety_protocol_ko)}</div>
                    </td>
                    <td data-label="스튜디오 적재">
                      <button type="button" class="btn-ghost text-[11.5px] px-2.5 py-1" onclick="loadZhengsuProposalIntoInjectable('biologic', ${idx})">MODE 05 동물성 적재 &rarr;</button>
                    </td>
                  </tr>
                `).join('') : `<tr><td colspan="6" class="text-muted text-[12px]">현재 경로(예: 정맥 IV 등) 안전성 게이트에 의해 활성화된 비경구 동물성 약침 분획이 없습니다.</td></tr>`}
              </tbody>
            </table>
          </div>
        </div>
      </div>
    </div>
  `;
}

window.addEventListener('DOMContentLoaded', () => {
  initLightDismissDialogs();
  initBuilderTablistKeyboard();
  initBionemoStudioEvents();
  fetchKmdPresets();
  initPortal();
  ensureAtlasLoaded();
});
</script>
</body>
</html>
"""


@app.get("/", response_class=HTMLResponse)
def index_page() -> HTMLResponse:
    return HTMLResponse(INDEX_HTML)


def main() -> None:
    parser = argparse.ArgumentParser(description="NP Quad-Axis Systems Pharmacology Workstation v5.3")
    parser.add_argument("--host", type=str, default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--reload", action="store_true", help="Enable Uvicorn auto-reload on code changes")
    args = parser.parse_args()
    if args.reload:
        uvicorn.run("webapp_main:app", host=args.host, port=args.port, reload=True, log_level="info")
    else:
        uvicorn.run(app, host=args.host, port=args.port, log_level="info")


if __name__ == "__main__":
    main()
