"""
Tests for NVIDIA BioNeMo Hybrid Structural Pharmacology (Stage 2/3) and
Stage 11 Natural Product Derivative Studio (`test_bionemo_bridge.py`).
"""

from __future__ import annotations

import asyncio
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from bionemo_structural_engine import (
    get_bionemo_runtime_status,
    predict_target_ligand_3d_complex,
    run_stage3_gut_enzyme_check,
)
from stage11_bionemo_derivative_studio import run_stage11_derivative_optimization
import webapp_main

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_bionemo_skills_installed() -> None:
    skills_dir = PROJECT_ROOT / ".agents" / "skills"
    expected = [
        "boltz2-nim",
        "diffdock-nim",
        "msa-search-nim",
        "evo2-nim",
        "openfold3-nim",
        "genmol-nim",
        "molmim-nim",
        "drug-discovery-pipeline",
        "bionemo-quad-axis-bridge",
    ]
    for name in expected:
        assert (skills_dir / name / "SKILL.md").is_file(), f"Missing skill: {name}"


def test_stage2_and_stage3_3d_pocket_engine() -> None:
    st = get_bionemo_runtime_status()
    assert "boltz2-nim" in st["supported_nims"]

    alisol_smi = "CC(=O)OC(C(C)(C)O)C(O)CC1(C)C2CCC3(C)C(=CCC4C5(C)CCC(=O)C(C)(C)C5CCC43C)C2CC1"
    res2 = predict_target_ligand_3d_complex("NR1H4", alisol_smi, compound_name="Alisol_B_23_acetate")
    assert res2["ok"] is True
    assert len(res2["scene_3d"]["ligand_atoms"]) > 20
    assert len(res2["scene_3d"]["pocket_residues"]) >= 4
    assert res2["structure_text"]

    baicalin_smi = "O=C(O)C1OC(Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)C(O)C(O)C1O"
    res3 = run_stage3_gut_enzyme_check("GUSB_ECOLI", baicalin_smi, glycoside_name="Baicalin")
    assert res3["ok"] is True
    assert res3["gut_enzyme_meta"]["enzyme_id"] == "GUSB_ECOLI"


def test_stage11_derivative_studio_and_api() -> None:
    baicalin_smi = "O=C(O)C1OC(Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)C(O)C(O)C1O"
    s11 = run_stage11_derivative_optimization(
        seed_smiles=baicalin_smi,
        seed_name="Baicalin",
        objective="oral_bioavailability_qed",
        target_symbol="RELA",
        num_candidates=5,
    )
    assert s11["ok"] is True
    assert len(s11["candidates"]) >= 3
    best = s11["candidates"][0]
    assert best["qed"] > s11["parent"]["qed"]
    assert best["tpsa"] < s11["parent"]["tpsa"]
    assert "<svg" in best["svg_2d"]

    r_stat = webapp_main.api_bionemo_status()
    assert r_stat.status_code == 200
    assert json.loads(r_stat.body.decode("utf-8"))["ok"] is True

    r_3d = asyncio.run(
        webapp_main.api_bionemo_predict_3d(
            stage_context="stage2_systemic",
            target_symbol="RELA",
            ligand_smiles=best["smiles"],
            compound_name="Baicalin_Deriv1",
        )
    )
    assert r_3d.status_code == 200
    assert json.loads(r_3d.body.decode("utf-8"))["ok"] is True


def test_kmd_custom_presets_and_fermentation_stoichiometry(tmp_path: Path) -> None:
    from kmd_custom_presets import list_personal_presets, save_personal_preset
    from np_duckdb_resolver import resolve_prescription

    saved = save_personal_preset(
        title_ko="테스트 맞춤 가감방",
        herbs=[
            {"herb_id": "H17", "name_ko": "택사", "grams": 10.0, "processing": "raw"},
            {"herb_id": "H03", "name_ko": "인삼", "grams": 8.0, "processing": "fermented"},
        ],
        indication="맞춤 설계 테스트",
        root=tmp_path,
    )
    assert saved["title_ko"] == "테스트 맞춤 가감방"
    assert len(list_personal_presets(root=tmp_path)) >= 1

    # Verify fermented processing adjusts glycoside vs aglycone stoichiometry cleanly
    import shutil
    import pandas as pd

    try:
        raw_res = resolve_prescription(
            PROJECT_ROOT,
            formula_slug=None,
            herb_queries=["황금"],
            herb_weights={"황금": 6.0},
            herb_processings={"황금": "raw"},
            out_slug="_test_scut_raw",
        )
        ferm_res = resolve_prescription(
            PROJECT_ROOT,
            formula_slug=None,
            herb_queries=["황금"],
            herb_weights={"황금": 6.0},
            herb_processings={"황금": "fermented"},
            out_slug="_test_scut_ferm",
        )
        df_raw = pd.read_csv(raw_res["compounds_csv"]).set_index("compound_name")
        df_ferm = pd.read_csv(ferm_res["compounds_csv"]).set_index("compound_name")
        assert df_ferm.loc["Baicalin", "effective_mg_g"] < df_raw.loc["Baicalin", "effective_mg_g"]
        assert df_ferm.loc["Baicalein", "effective_mg_g"] > df_raw.loc["Baicalein", "effective_mg_g"]
    finally:
        shutil.rmtree(PROJECT_ROOT / "data" / "resolved" / "_test_scut_raw", ignore_errors=True)
        shutil.rmtree(PROJECT_ROOT / "data" / "resolved" / "_test_scut_ferm", ignore_errors=True)
