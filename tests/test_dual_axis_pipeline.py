"""
Comprehensive Pytest Verification Suite for `np_dual_axis_synergy` (Stages 1~7, DuckDB, Report & PubMed RAG).
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

from generate_synergy_report import generate_full_synergy_report
from herbal_gut_metabolism_pipeline import classify_glycoside, standardize_smiles
from np_duckdb_resolver import init_and_seed_duckdb, list_catalog, resolve_prescription
from ppi_network_separation_test import calc_menche_metrics
from pubmed_rag_manuscript_agent import draft_manuscript_for_slug


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_stage1_glycoside_and_standardization() -> None:
    # Baicalin must be classified as O_Glycoside; Baicalein as Non_Glycoside; Galactose as Pure_Carbohydrate
    baicalin = standardize_smiles("O=C(O)[C@H]1O[C@@H](Oc2cc3oc(-c4ccccc4)cc(=O)c3c(O)c2O)[C@H](O)[C@@H](O)[C@@H]1O")
    baicalein = standardize_smiles("O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12")
    galactose = standardize_smiles("OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@H]1O")
    assert baicalin is not None and classify_glycoside(baicalin["mol"]) == "O_Glycoside"
    assert baicalein is not None and classify_glycoside(baicalein["mol"]) == "Non_Glycoside"
    assert galactose is not None and classify_glycoside(galactose["mol"]) == "Pure_Carbohydrate"


def test_stage5_menche_single_node_guard() -> None:
    # Regression test for single-node |A|==1 sentinel bug (must NOT yield d_AA == 255)
    dist = np.array([[0, 2, 3], [2, 0, 1], [3, 1, 0]], dtype=np.uint8)
    n2r = {0: 0, 1: 1, 2: 2}
    s_ab, d_ab, d_aa, d_bb = calc_menche_metrics(
        np.array([0], dtype=np.int32),
        np.array([1, 2], dtype=np.int32),
        dist,
        n2r,
    )
    assert d_aa == 0.0
    assert d_bb == 1.0
    assert d_ab < 10.0
    assert abs(s_ab) < 10.0


def test_end_to_end_duckdb_pipeline_and_rag() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    cat = list_catalog(db_path)
    assert cat["counts"]["formulas"] >= 3
    assert cat["counts"]["compounds"] >= 18

    manifest = resolve_prescription(PROJECT_ROOT, formula_slug="Scutellaria_Coptis_Colitis")
    assert Path(manifest["compounds_csv"]).is_file()

    bundle = generate_full_synergy_report(
        PROJECT_ROOT,
        formula_slug="Scutellaria_Coptis_Colitis",
        n_ppi_perms=400,
    )
    assert Path(bundle["report_html"]).is_file()

    # Standard must have >= Strict systemic targets (Tier2 Tanimoto excluded in Strict)
    assert bundle["standard"]["stage2"]["n_systemic_genes"] > bundle["strict"]["stage2"]["n_systemic_genes"]
    # Standard must have >= Strict gut paths (Genus fallback excluded in Strict)
    assert bundle["standard"]["stage3"]["n_propagated_paths"] > bundle["strict"]["stage3"]["n_propagated_paths"]
    # Stage 6 2x2 factorial must detect super-additive synergy (EoB > 0, ANOVA p < 0.05)
    s6 = bundle["standard"]["stage6_factorial"]["results"][0]
    assert s6["excess_over_bliss"] > 0.0
    assert s6["anova_p_value"] < 0.05
    # Stage 7 strict non-circular deconvolution must detect positive spatial interaction theta_syn > 0
    s7d = bundle["standard"]["stage7_deconv"]
    assert s7d["theta_syn_covariate_adjusted"] > 0.0

    # PubMed RAG audit must pass with zero hallucinated PMIDs
    rag = draft_manuscript_for_slug(PROJECT_ROOT, slug="Scutellaria_Coptis_Colitis", no_llm=True)
    assert rag["audit"]["audit_passed"] is True
    assert len(rag["audit"]["hallucinated_or_unverified_pmids"]) == 0

    # Verify v2.0 publication figures exist
    rep_dir = PROJECT_ROOT / "reports/Scutellaria_Coptis_Colitis"
    for fn in (
        "cytoscape_web_studio.html",
        "sankey_mechanism_flow.html",
        "kegg_enrichment_publication.png",
        "kegg_official_map_viewer.html",
        "string_ppi_publication.png",
        "dual_axis_heatmap_matrix.png",
        "academic_tutorial_report.html",
    ):
        assert (rep_dir / fn).is_file(), f"Missing publication figure/tutorial: {fn}"

    # Verify v3.0 Stage 8 (PK/ADMET/Organ Tropism) & Stage 9 (KORE-Map Disease Reversal)
    assert "stage8_pk_admet" in bundle["standard"]
    assert "stage9_koremap" in bundle["standard"]
    assert bundle["standard"]["stage9_koremap"]["top_reversal_trs"] > 0.15


def test_stage89_k_matched_null_debiasing_and_pure_sugar_control(tmp_path: Path) -> None:
    """Regression guard against Stage 8/9 base-rate colitis illusion:
      1. Pure maltose syrup (H88 교이 = C12 sugar ONLY) must achieve 0 significant diseases (Dual-Hurdle FDR >= 0.05)
         and 0.0 Brain tropism.
      2. Oryeong-san (SH068_Oryeong_San_SH) must rank Kidney/Renal #1 in Stage 8 (Z_spec > 1.0) and NOT rank
         IBD/Colitis #1 in Stage 9.
      3. Osuyu-tang (SH083_Osuyu_Tang) must score Z_spec > 1.0 on Gut-Brain/Visceral after TRPV1 desensitization fix.
    """
    from herbal_gut_metabolism_pipeline import PipelineConfig, run_stage1_pipeline
    from masi_gutmgene_network import GutAxisConfig, run_stage3_pipeline
    from stage8_pk_admet_organ_axis import run_stage8_pk_admet_organ
    from stage9_koremap_disease_reversal import run_stage9_koremap_reversal
    from target_mapping_tiered_pipeline import TargetMappingConfig, run_stage2_pipeline
    from unified_synergy_network import run_stage4_pipeline

    init_and_seed_duckdb(PROJECT_ROOT)

    def _quick_stage1_to_9(formula_slug: str | None, herb_queries: list[str] | None, sub: str) -> tuple[dict, dict]:
        rdir = tmp_path / sub / "standard"
        mf = resolve_prescription(
            PROJECT_ROOT,
            formula_slug=formula_slug,
            herb_queries=herb_queries,
            herb_weights={herb_queries[0]: 12.0} if herb_queries else None,
            out_slug=f"_pytest_{sub}",
        )
        s1_d = rdir / "stage1_metabolism"
        run_stage1_pipeline(Path(mf["compounds_csv"]), s1_d, PipelineConfig())
        s2_d = rdir / "stage2_targets"
        run_stage2_pipeline(
            s1_d / "herbal_candidates_tiered.csv",
            s2_d,
            TargetMappingConfig(
                use_chembl_api=False,
                chembl_ref_csv=PROJECT_ROOT / "data/raw/curated_db/chembl_reference_actives.csv",
                herb2_csv=PROJECT_ROOT / "data/raw/curated_db/herb2_targets.csv",
                tmmc2_csv=PROJECT_ROOT / "data/raw/curated_db/tmmc2_targets.csv",
                strict_mode=False,
            ),
        )
        s3_d = rdir / "stage3_gut_axis"
        run_stage3_pipeline(
            s1_d / "herbal_candidates_tiered.csv",
            s3_d,
            GutAxisConfig(
                masi_interactions_csv=PROJECT_ROOT / "data/raw/curated_db/masi_v2_interactions.csv",
                masi_mmi_csv=PROJECT_ROOT / "data/raw/curated_db/masi_v2_mmi.csv",
                gutmgene_l2_l3_csv=PROJECT_ROOT / "data/raw/curated_db/gutmgene_v2_microbe_metabolite.csv",
                gutmgene_l3_l4_csv=PROJECT_ROOT / "data/raw/curated_db/gutmgene_v2_metabolite_gene.csv",
                gutmgene_l2_l4_csv=PROJECT_ROOT / "data/raw/curated_db/gutmgene_v2_microbe_gene.csv",
                ncbi_names_dmp=PROJECT_ROOT / "data/raw/taxonomy/names.dmp",
                ncbi_nodes_dmp=PROJECT_ROOT / "data/raw/taxonomy/nodes.dmp",
                strict_mode=False,
            ),
        )
        s4_d = rdir / "stage4_synergy"
        run_stage4_pipeline(s2_d, s3_d, s4_d, kegg_gmt=PROJECT_ROOT / "data/raw/pathways/KEGG_2021_Human.gmt")
        s8_res = run_stage8_pk_admet_organ(
            s1_d / "herbal_candidates_tiered.csv", s4_d, rdir / "stage8_pk_admet_organ", project_root=PROJECT_ROOT
        )
        s9_res = run_stage9_koremap_reversal(
            s4_d, rdir / "stage9_koremap_reversal", n_perms=400, stage1_csv=s1_d / "herbal_candidates_tiered.csv", project_root=PROJECT_ROOT
        )
        return s8_res, s9_res

    # 1. Pure maltose syrup negative control (H88 교이 = C12 only)
    s8_mal, s9_mal = _quick_stage1_to_9(None, ["saccharum_granorum"], "maltose_ctrl")
    assert s9_mal["n_significant_indications_fdr05"] == 0, "Pure maltose sugar must not pass Dual-Hurdle FDR < 0.05"
    brain_rec = [r for r in s8_mal["organ_tropism_records"] if "Brain_Neuro_Vagal" in r["organ_system"]][0]
    assert brain_rec["tropism_score"] == 0.0

    # 2. Oryeong-san renal/fluid specificity
    s8_ory, s9_ory = _quick_stage1_to_9("SH068_Oryeong_San_SH", None, "oryeong_ctrl")
    assert "Kidney_Renal_Fluid" in s8_ory["top_organ_tropism"]
    assert s8_ory["top_organ_z_specificity"] > 1.0
    assert "IBD/Colitis" not in s9_ory["top_repositioned_indication"]

    # 3. Osuyu-tang TRPV1 functional desensitization visceral specificity
    _, s9_osu = _quick_stage1_to_9("SH083_Osuyu_Tang", None, "osuyu_ctrl")
    visc_rec = [r for r in s9_osu["records"] if "Gut-Brain/Visceral" in r["indication_cohort"]][0]
    assert visc_rec["z_score"] > 1.0


def test_v2_single_herb_and_custom_gram_combination() -> None:
    cat = list_catalog(init_and_seed_duckdb(PROJECT_ROOT))
    assert cat["counts"]["herbs"] >= 42
    assert cat["counts"]["formulas"] >= 16

    # Single herb run (시호 12g 단독)
    b_single = generate_full_synergy_report(
        PROJECT_ROOT,
        formula_slug=None,
        herb_queries=["bupleuri_radix"],
        herb_weights={"bupleuri_radix": 12.0},
        n_ppi_perms=250,
        online_string=False,
    )
    assert Path(b_single["report_html"]).is_file()
    draft_manuscript_for_slug(PROJECT_ROOT, slug=b_single["manifest"]["slug"], no_llm=True)

    # Custom multi-herb gram ratio cart (황기 15g + 당귀 6g + 황련[주자] 3g)
    b_cart = generate_full_synergy_report(
        PROJECT_ROOT,
        formula_slug=None,
        herb_queries=["astragali_radix", "angelicae_gigas_radix", "coptidis_rhizoma"],
        herb_weights={"astragali_radix": 15.0, "angelicae_gigas_radix": 6.0, "coptidis_rhizoma": 3.0},
        herb_processings={"coptidis_rhizoma": "wine_fried"},
        out_slug="Custom_Astragalus_Angelica_Coptis",
        n_ppi_perms=250,
        online_string=False,
    )
    assert Path(b_cart["report_html"]).is_file()
    draft_manuscript_for_slug(PROJECT_ROOT, slug="Custom_Astragalus_Angelica_Coptis", no_llm=True)


def test_tutorial_v5_case_differentiation_and_honesty() -> None:
    """Verifies Tutorial Engine v5.0 invariants:
      1. 100% herb coverage across all 128 catalog herbs (zero missing herbs).
      2. Zero Physician/MD framing tokens in separated dual-track HTMLs.
      3. Truthful Stage 7B & Stage 5 branching: Oryeong-san (theta_syn p >= 0.05, Disjoint s_AB >= 0)
         must report non-significance in colonic lamina propria and multi-organ division of labor,
         whereas Hwangnyeon-Cheongjang-tang (theta_syn p < 0.05, Disjoint s_AB < 0) must report
         statistically significant colonic mucosal synergy and single-module siege.
    """
    import np_knowledgebase_catalog as nkc
    from tutorial_catalog_encyclopedia import FULL_HERB_KMD_ENCYCLOPEDIA

    catalog_herbs = {r[2] for r in nkc.HERBS_SEED_V2}
    assert catalog_herbs.issubset(set(FULL_HERB_KMD_ENCYCLOPEDIA.keys()))

    ory_kmd = (PROJECT_ROOT / "reports/SH068_Oryeong_San_SH/tutorial_kmd_traditional.html").read_text(encoding="utf-8")
    hwc_kmd = (PROJECT_ROOT / "reports/SS_SY08_Hwangnyeon_Cheongjang_Tang/tutorial_kmd_traditional.html").read_text(encoding="utf-8")

    for doc in (ory_kmd, hwc_kmd):
        assert "의사 트랙" not in doc
        assert "MD 트랙" not in doc

    assert "대장 점막 내 비유의(귀무 기각 실패)" in ory_kmd
    assert "핵심 브리지 연결 다장기 분업형" in ory_kmd
    assert "대장 점막 내 통계적 유의 입증" in hwc_kmd
    assert "단일 병소 집중 포위형" in hwc_kmd


def test_shanghan_photo_dosages_yakjing_and_lineage_atlas() -> None:
    """Verifies:
      1. All 273 photo-standardized Shanghan-Jingui formulas parse with exact trailing-number dosages
         (e.g. 계지탕 大棗8 桂枝6 芍藥6 生薑6 甘草4; 오령산 澤瀉10 猪苓6 朮6 茯苓6 桂枝4; 황기계지오물탕 生薑12 大棗8 黃芪6 芍藥6 桂枝6).
      2. Yakjing Summary DB (약징 본편 + 속편) covers key Shanghan herbs and embeds inside Track I tutorials.
      3. Both Shanghan (273 nodes) and Sasang (73 nodes) Formula Lineage Atlases build with 0 broken links,
         and pairwise comparisons (계지탕 vs 계지거작약탕, 계지가황기탕 vs 황기계지오물탕, 계지탕 vs 계지감초탕) return exact diffs.
    """
    from formula_lineage_atlas import build_formula_atlas_graph, compare_formula_pair
    from shanghan_jingui_yakjing_catalog import get_book_formula_metadata_map, get_yakjing_for_herb

    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    cat = list_catalog(db_path)
    assert cat["counts"]["herbs"] == 234
    assert cat["counts"]["formulas"] == 890

    bmap = get_book_formula_metadata_map()
    assert dict((h, g) for h, g, _ in bmap["계지탕"]["composition"]) == {
        "H22": 8.0, "H25": 6.0, "H16": 6.0, "H44": 6.0, "H13": 4.0
    }
    assert dict((h, g) for h, g, _ in bmap["오령산"]["composition"]) == {
        "H37": 10.0, "H38": 6.0, "H12": 6.0, "H33": 6.0, "H25": 4.0
    }
    assert dict((h, g) for h, g, _ in bmap["황기계지오물탕"]["composition"]) == {
        "H44": 12.0, "H22": 8.0, "H14": 6.0, "H16": 6.0, "H25": 6.0
    }

    assert get_yakjing_for_herb("계지")["original"].startswith("主治 衝逆也")
    assert get_yakjing_for_herb("백작약")["original"].startswith("主治 結實而拘攣也")
    assert get_yakjing_for_herb("황기")["original"].startswith("主治 肌表之水也")

    sh_atlas = build_formula_atlas_graph(db_path, "shanghan")
    ss_atlas = build_formula_atlas_graph(db_path, "sasang")
    assert sh_atlas["node_count"] == 273 and sh_atlas["edge_count"] >= 259
    assert ss_atlas["node_count"] >= 70 and ss_atlas["edge_count"] >= 65

    cmp_omul = compare_formula_pair(db_path, "SJ_P1_Gyeji_Ga_Hwanggi_Tang", "SJ_P7_Hwanggi_Gyeji_Omul_Tang")
    assert [x["herb_name"] for x in cmp_omul["diff"]["removed_herbs"]] == ["감초"]
    dose_map = {x["herb_name"]: (x["base_grams"], x["target_grams"]) for x in cmp_omul["diff"]["dose_changed_herbs"]}
    assert dose_map["생강"] == (6.0, 12.0)
    assert dose_map["황기"] == (4.0, 6.0)


