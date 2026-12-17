"""
Automated Verification Suite for `nature_radar_2026_engine.py` (v4.8 Nature Radar 2026 Calibration & Tiers).
"""

from __future__ import annotations

from pathlib import Path

from bionemo_structural_engine import predict_target_ligand_3d_complex
from nature_radar_2026_engine import (
    evaluate_molecule_nature2026_profile,
    export_public_bibliographic_index,
    get_hardware_tier_roadmap_spec,
    parse_monthly_nature_radar_pdfs,
    run_nature_radar_2026_audit,
)
from stage11_bionemo_derivative_studio import run_stage11_derivative_optimization

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_monthly_2026_corpus_and_public_index() -> None:
    corpus = parse_monthly_nature_radar_pdfs(PROJECT_ROOT)
    assert corpus["total_studies"] == 517
    assert corpus["core_studies"] == 271
    assert corpus["extended_index_studies"] == 246
    assert len(corpus["months_summary"]) == 12

    pub_path = export_public_bibliographic_index(PROJECT_ROOT)
    assert pub_path.is_file()
    assert pub_path.stat().st_size > 50_000

    roadmap = get_hardware_tier_roadmap_spec(PROJECT_ROOT)
    assert len(roadmap["tiers"]) == 3


def test_nafm_ood_and_runs_n_poses_regime() -> None:
    known = evaluate_molecule_nature2026_profile(
        smiles="O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12",
        compound_name="Baicalein",
    )
    exotic = evaluate_molecule_nature2026_profile(
        smiles="FC(F)(F)S(=O)(=O)N1CCN(C2=NC3=CC(Br)=CC=C3S2)CC1",
        compound_name="Synthetic_Halogen_Sulfonamide",
    )
    assert known["valid"] is True
    assert exotic["valid"] is True
    assert known["nafm_scaffold_similarity"] > exotic["nafm_scaffold_similarity"]
    assert known["memorization_regime"] == "Interpolation_Known_Scaffold"
    assert known["pml_epistemic_weight"] > exotic["pml_epistemic_weight"]


def test_report_level_nature_radar_audit_oral_and_bionemo_hooks() -> None:
    res = run_nature_radar_2026_audit(PROJECT_ROOT, slug="Scutellaria_Coptis_Colitis")
    assert res["ok"] is True
    assert len(res["four_layer_scorecard"]) == 4
    assert res["dreval_calibration"]["available"] is True
    assert res["dreval_calibration"]["rmse_dual_interaction_model"] < res["dreval_calibration"]["rmse_dreval_additive_marginal"]

    sp = res["spatial_disentanglement"]
    assert sp["available"] is True
    tot_pct = sp["cell_intrinsic_share_pct"] + sp["juxtacrine_contact_share_pct"] + sp["paracrine_diffusible_share_pct"]
    assert 99.5 <= tot_pct <= 100.5
    assert len(res["matched_2026_studies"]) >= 5

    # Check Stage 11 Potency-vs-PK decoupling & BioNeMo 3D Runs N' Poses hooks
    s11 = run_stage11_derivative_optimization(
        seed_smiles="O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12",
        seed_name="Baicalein",
        objective="oral_bioavailability_qed",
        target_symbol="RELA",
        num_candidates=3,
    )
    assert s11["ok"] is True
    assert "potency_pk_decoupling_verdict" in s11["candidates"][0]
    assert "nafm_scaffold_retention" in s11["candidates"][0]

    d3 = predict_target_ligand_3d_complex(
        target_symbol="MRGPRX2",
        ligand_smiles="COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2",
        compound_name="Berberine",
    )
    assert d3["ok"] is True
    assert "nature2026_cofolding_guardrail" in d3
    assert "GPCR" in d3["nature2026_cofolding_guardrail"].get("boltz2_calibration_note_ko", "")
