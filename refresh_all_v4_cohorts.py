"""
Batch Regenerator for v4.0 Nature Bioinformatics Figures & Dual-Track Tutorials (`refresh_all_v4_cohorts.py`).
Regenerates/upgrades all existing cohorts in `reports/` and adds canonical Shanghan Lun (오령산 원방)
and Donguisusebowon (태양·소양·태음·소음 4체질 대표방) showcase reports so every cohort in the workstation
displays 100% unified vector `.svg` graphics and separated KMD / Bioscience tutorials.
"""

from __future__ import annotations

import json
from pathlib import Path

from academic_tutorial_generator import generate_academic_tutorial_report
from generate_synergy_report import generate_full_synergy_report
from publication_figures import generate_all_publication_figures
from pubmed_rag_manuscript_agent import draft_manuscript_for_slug
from spatial_deconv_covariate_synergy import run_stage7_deconv_synergy
from spatial_visium_synergy_analysis import run_stage7_visium_analysis
from stage8_pk_admet_organ_axis import run_stage8_pk_admet_organ
from stage9_koremap_disease_reversal import run_stage9_koremap_reversal
from transcriptomic_synergy_factorial_test import run_stage6_factorial_test

PROJECT_ROOT = Path(__file__).resolve().parent


def upgrade_existing_report_graphics_and_tutorials(slug: str) -> None:
    rep_dir = PROJECT_ROOT / "reports" / slug
    mfile = rep_dir / "synergy_comparison_metrics.json"
    if not mfile.is_file():
        return
    bundle = json.loads(mfile.read_text(encoding="utf-8"))
    std = bundle["standard"]
    std_run = Path(std["run_dir"])
    if not std_run.is_dir():
        return

    visium_file = PROJECT_ROOT / "data/raw/omics/demo_visium_colon_colitis.csv"
    markers_file = PROJECT_ROOT / "data/raw/omics/celltype_markers_noncircular.csv"

    # Re-render Stage 6–9 & Publication Figures in v4.0 Nature Vector SVG + 300-DPI PNG
    s6_dir = std_run / "stage6_transcriptomics"
    if (s6_dir / "transcriptomic_pseudobulk_scores.csv").is_file():
        _, std["stage6_factorial"] = run_stage6_factorial_test(s6_dir / "transcriptomic_pseudobulk_scores.csv", s6_dir, n_boot=400)

    s7_dir = std_run / "stage7_spatial"
    s4_dir = std_run / "stage4_synergy"
    if visium_file.is_file() and s4_dir.is_dir():
        _, std["stage7_visium"] = run_stage7_visium_analysis(visium_file, s4_dir, s7_dir, moran_perms=300)
        _, std["stage7_deconv"] = run_stage7_deconv_synergy(
            visium_file, s4_dir, s7_dir / "visium_spot_synergy_scores.csv", markers_file, s7_dir, n_block_boot=300
        )

    s1_csv = std_run / "stage1_metabolism/herbal_candidates_tiered.csv"
    if s1_csv.is_file() and s4_dir.is_dir():
        std["stage8_pk_admet"] = run_stage8_pk_admet_organ(s1_csv, s4_dir, std_run / "stage8_pk_admet_organ")
        std["stage9_koremap"] = run_stage9_koremap_reversal(s4_dir, std_run / "stage9_koremap_reversal", n_perms=500)

    std["pub_figures"] = generate_all_publication_figures(PROJECT_ROOT, slug, std_run, rep_dir, online_string=True)
    tut_res = generate_academic_tutorial_report(PROJECT_ROOT, slug, bundle)
    bundle["academic_tutorial_html"] = tut_res["tutorial_html"]
    bundle["tutorial_kmd_html"] = tut_res["tutorial_kmd_html"]
    bundle["tutorial_bioscience_html"] = tut_res["tutorial_bioscience_html"]
    mfile.write_text(json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[Upgraded v4.0 Graphics + 2-Track Tutorials] {slug}")


def main() -> None:
    new_classic_cohorts = [
        "SH068_Oryeong_San_SH",
        "Oryeong_San",
        "SS_TE04_Yeolda_Hanso_Tang",
        "SS_SY04_Hyeongbang_Jihwang_Tang",
        "SS_TY01_Ogapi_Jangcheok_Tang",
        "SS_SE14_Soeumin_Bojung_Ikgi_Tang",
    ]
    for fslug in new_classic_cohorts:
        print(f"[Running Full 10-Stage v4.0 Pipeline] {fslug} ...")
        generate_full_synergy_report(PROJECT_ROOT, formula_slug=fslug, n_ppi_perms=500)
        draft_manuscript_for_slug(PROJECT_ROOT, slug=fslug, no_llm=True, online_pubmed=False)

    rep_root = PROJECT_ROOT / "reports"
    if rep_root.is_dir():
        for sub in sorted(rep_root.iterdir()):
            if sub.is_dir() and sub.name not in set(new_classic_cohorts):
                upgrade_existing_report_graphics_and_tutorials(sub.name)


if __name__ == "__main__":
    main()
