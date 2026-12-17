"""
Automated verification tests for v4.7 Parenteral / Injectable (약침 · 한약 주사제)
Multi-Solvent Extraction Thermodynamics, Parenteral Dual-Wing PK, AI Safety (MRGPRX2 / Hemolysis),
and Oral Model Invariance.
"""

from __future__ import annotations

from pathlib import Path
import pytest

from bionemo_structural_engine import HUMAN_HUB_TARGET_CATALOG, predict_target_ligand_3d_complex
from np_duckdb_resolver import init_and_seed_duckdb, resolve_prescription
from parenteral_extraction_engine import (
    compute_compound_extraction_profile,
    evaluate_parenteral_compound_safety,
    normalize_parenteral_config,
)
from stage11_bionemo_derivative_studio import run_stage11_derivative_optimization

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_classical_formula_rejected_in_injectable_mode() -> None:
    init_and_seed_duckdb(PROJECT_ROOT)
    with pytest.raises(ValueError):
        resolve_prescription(
            PROJECT_ROOT,
            formula_slug="Oryeong_San",
            herb_queries=None,
            administration_route="injectable",
        )


def test_multisolvent_extraction_thermodynamics_selectivity() -> None:
    smi_cinnamaldehyde = "O=C/C=C/c1ccccc1"
    smi_baicalin = "O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O"
    smi_galactan = "OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@H]1O"
    smi_baicalein = "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12"

    cfg_steam = normalize_parenteral_config({"extraction_method": "steam_distillation"})
    p_cin_steam = compute_compound_extraction_profile(smi_cinnamaldehyde, "Cinnamaldehyde", "Phenylpropanoid", 20.0, cfg_steam)
    p_bai_steam = compute_compound_extraction_profile(smi_baicalin, "Baicalin", "Flavone_O_Glucuronide", 50.0, cfg_steam)
    p_gal_steam = compute_compound_extraction_profile(smi_galactan, "Prebiotic_Galactan_Unit", "Prebiotic_Saccharide_Unit", 30.0, cfg_steam)

    assert p_cin_steam["eta_total"] > 0.55
    assert p_bai_steam["eta_total"] < 0.01
    assert p_gal_steam["eta_total"] < 0.01

    cfg_water_alc = normalize_parenteral_config({"extraction_method": "water_alcohol_precip"})
    p_bai_wa = compute_compound_extraction_profile(smi_baicalin, "Baicalin", "Flavone_O_Glucuronide", 50.0, cfg_water_alc)
    p_gal_wa = compute_compound_extraction_profile(smi_galactan, "Prebiotic_Galactan_Unit", "Prebiotic_Saccharide_Unit", 30.0, cfg_water_alc)
    assert p_bai_wa["eta_total"] > 0.60
    assert p_gal_wa["filter_status"] != "Retained_Sterile_Injectable" or p_gal_wa["is_glycan"]

    cfg_scco2 = normalize_parenteral_config({"extraction_method": "supercritical_co2", "vehicle": "cosolvent_micellar"})
    cfg_scco2_etoh = normalize_parenteral_config({"extraction_method": "supercritical_co2_etoh", "vehicle": "cosolvent_micellar"})
    p_agly_pure = compute_compound_extraction_profile(smi_baicalein, "Baicalein", "Flavone_Aglycone", 14.0, cfg_scco2)
    p_agly_mod = compute_compound_extraction_profile(smi_baicalein, "Baicalein", "Flavone_Aglycone", 14.0, cfg_scco2_etoh)
    assert p_agly_mod["eta_extract"] > p_agly_pure["eta_extract"]


def test_parenteral_mrgprx2_and_saponin_hemolysis_safety() -> None:
    cfg_iv = normalize_parenteral_config({"extraction_method": "n_butanol", "parenteral_subtype": "intravenous"})
    smi_berberine = "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"
    smi_saikosaponin = "C[C@]12CC[C@H](O[C@@H]3O[C@H](CO)[C@@H](O)[C@H](O)[C@H]3O)C(C)(CO)[C@@H]1CC[C@@]1(C)C2=CC2[C@@]3(C)CC[C@](C)(C)C[C@H]3[C@@H](O)C[C@]21C"

    s_berb = evaluate_parenteral_compound_safety(smi_berberine, "Berberine", "Isoquinoline_Alkaloid", 18.0, cfg_iv)
    s_saiko = evaluate_parenteral_compound_safety(smi_saikosaponin, "Saikosaponin_A", "Triterpene_O_Glycoside", 18.0, cfg_iv)
    assert s_berb["mrgprx2_anaphylactoid_risk"] >= 0.45
    assert s_saiko["saponin_hemolysis_risk"] >= 0.55

    assert "MRGPRX2" in HUMAN_HUB_TARGET_CATALOG
    res_3d = predict_target_ligand_3d_complex("MRGPRX2", smi_berberine, "Berberine")
    assert res_3d["ok"] is True
    assert len(res_3d["scene_3d"]["pocket_residues"]) >= 4

    s11 = run_stage11_derivative_optimization(
        seed_smiles="O=C(O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O)/C=C/c1ccc(O)c(O)c1",
        seed_name="Chlorogenic_acid",
        objective="parenteral_solubility_safety",
        target_symbol="MRGPRX2",
        num_candidates=4,
    )
    assert s11["ok"] is True
    assert len(s11["candidates"]) >= 2
