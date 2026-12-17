"""
Integrated Dual-Axis Synergy Pipeline Runner & Standard-vs-Strict Comparative Report Generator.
Executes Stages 1~7 in both `standard` and `strict` modes, compares robustness across evidence filters,
and generates a standalone Base64-embedded HTML report + Markdown report + interactive subnetwork views.
"""

from __future__ import annotations

import argparse
import base64
import json
import logging
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd

from academic_tutorial_generator import generate_academic_tutorial_report
from external_db_federation import ingest_external_dropin_tables
from herbal_gut_metabolism_pipeline import PipelineConfig, run_stage1_pipeline
from masi_gutmgene_network import GutAxisConfig, run_stage3_pipeline
from np_duckdb_resolver import init_and_seed_duckdb, resolve_prescription
from ppi_network_separation_test import SeparationConfig, run_stage5_pipeline
from publication_figures import generate_all_publication_figures
from spatial_deconv_covariate_synergy import run_stage7_deconv_synergy
from spatial_visium_synergy_analysis import run_stage7_visium_analysis
from stage8_pk_admet_organ_axis import run_stage8_pk_admet_organ
from stage9_koremap_disease_reversal import run_stage9_koremap_reversal
from subnetwork_viewer import build_pyvis_subnetwork_html
from target_mapping_tiered_pipeline import TargetMappingConfig, run_stage2_pipeline
from transcriptomic_synergy_factorial_test import run_stage6_factorial_test
from unified_synergy_network import run_stage4_pipeline
from validate_synergy_transcriptomics import run_stage6_scoring
from visualize_dual_wing_cytoscape import render_dual_wing_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("generate_synergy_report")


def _img_to_b64(img_path: Path) -> str:
    if not img_path.is_file():
        return ""
    raw = img_path.read_bytes()
    return "data:image/png;base64," + base64.b64encode(raw).decode("ascii")


def execute_single_mode(
    project_root: Path,
    slug: str,
    compounds_csv: Path,
    strict_mode: bool,
    scrna_path: Optional[Path] = None,
    visium_path: Optional[Path] = None,
    markers_path: Optional[Path] = None,
    n_ppi_perms: int = 1000,
    online_chembl: bool = False,
    administration_route: str = "oral",
    parenteral_config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    mode_name = "strict" if strict_mode else "standard"
    route_mode = "injectable" if str(administration_route or "oral").strip().lower() in ("injectable", "parenteral") else "oral"
    run_dir = project_root / "runs" / slug / mode_name
    run_dir.mkdir(parents=True, exist_ok=True)

    scrna_file = scrna_path or (project_root / "data/raw/omics/demo_scrna_2x2_colitis.csv")
    visium_file = visium_path or (project_root / "data/raw/omics/demo_visium_colon_colitis.csv")
    markers_file = markers_path or (project_root / "data/raw/omics/celltype_markers_noncircular.csv")

    # Stage 1
    s1_dir = run_dir / "stage1_metabolism"
    _, s1_sum = run_stage1_pipeline(
        compounds_csv,
        s1_dir,
        PipelineConfig(
            bt_jar_path=project_root / "external/biotransformer/biotransformer-3.0.0.jar",
            administration_route=route_mode,
        ),
    )

    # Stage 2
    s2_dir = run_dir / "stage2_targets"
    _, _, s2_sum = run_stage2_pipeline(
        s1_dir / "herbal_candidates_tiered.csv",
        s2_dir,
        TargetMappingConfig(
            use_chembl_api=online_chembl,
            cache_dir=project_root / "data/cache/chembl_cache",
            chembl_ref_csv=project_root / "data/raw/curated_db/chembl_reference_actives.csv",
            herb2_csv=project_root / "data/raw/curated_db/herb2_targets.csv",
            tmmc2_csv=project_root / "data/raw/curated_db/tmmc2_targets.csv",
            strict_mode=strict_mode,
            administration_route=route_mode,
        ),
    )

    # Stage 3
    s3_dir = run_dir / "stage3_gut_axis"
    if route_mode == "injectable":
        from parenteral_extraction_engine import normalize_parenteral_config, run_stage3_parenteral_secondary_wing

        pcfg = normalize_parenteral_config(parenteral_config)
        _, _, _, s3_sum = run_stage3_parenteral_secondary_wing(
            s1_dir / "herbal_candidates_tiered.csv",
            s3_dir,
            pcfg=pcfg,
            strict_mode=strict_mode,
        )
    else:
        _, _, _, s3_sum = run_stage3_pipeline(
            s1_dir / "herbal_candidates_tiered.csv",
            s3_dir,
            GutAxisConfig(
                masi_interactions_csv=project_root / "data/raw/curated_db/masi_v2_interactions.csv",
                masi_mmi_csv=project_root / "data/raw/curated_db/masi_v2_mmi.csv",
                gutmgene_l2_l3_csv=project_root / "data/raw/curated_db/gutmgene_v2_microbe_metabolite.csv",
                gutmgene_l3_l4_csv=project_root / "data/raw/curated_db/gutmgene_v2_metabolite_gene.csv",
                gutmgene_l2_l4_csv=project_root / "data/raw/curated_db/gutmgene_v2_microbe_gene.csv",
                ncbi_names_dmp=project_root / "data/raw/taxonomy/names.dmp",
                ncbi_nodes_dmp=project_root / "data/raw/taxonomy/nodes.dmp",
                strict_mode=strict_mode,
            ),
        )

    # Stage 4
    s4_dir = run_dir / "stage4_synergy"
    _, l5_df, _, s4_sum = run_stage4_pipeline(
        s2_dir, s3_dir, s4_dir, kegg_gmt=project_root / "data/raw/pathways/KEGG_2021_Human.gmt"
    )
    vis_out = render_dual_wing_outputs(s4_dir / "unified_dual_axis_network.graphml", s4_dir)

    # Stage 5
    s5_dir = run_dir / "stage5_ppi"
    _, s5_sum = run_stage5_pipeline(
        s2_dir,
        s3_dir,
        s5_dir,
        SeparationConfig(
            string_info_path=project_root / "data/raw/ppi/9606.protein.info.v12.0.txt.gz",
            string_links_path=project_root / "data/raw/ppi/9606.protein.links.v12.0.txt.gz",
            n_permutations=n_ppi_perms,
        ),
    )

    # Stage 6
    s6_dir = run_dir / "stage6_transcriptomics"
    _, _, s6a_sum = run_stage6_scoring(scrna_file, s4_dir, s6_dir)
    _, s6b_sum = run_stage6_factorial_test(s6_dir / "transcriptomic_pseudobulk_scores.csv", s6_dir)

    # Stage 7
    s7_dir = run_dir / "stage7_spatial"
    _, s7a_sum = run_stage7_visium_analysis(visium_file, s4_dir, s7_dir)
    _, s7b_sum = run_stage7_deconv_synergy(
        visium_file,
        s4_dir,
        s7_dir / "visium_spot_synergy_scores.csv",
        markers_file,
        s7_dir,
    )

    # Stage 8 (Axis III: PK Bioenhancer / Parenteral Safety, ADMET & 6-Organ Compartment/Null-Calibrated Tropism)
    s8_dir = run_dir / "stage8_pk_admet_organ"
    s8_sum = run_stage8_pk_admet_organ(
        s1_dir / "herbal_candidates_tiered.csv",
        s4_dir,
        s8_dir,
        project_root=project_root,
        strict_mode=strict_mode,
        administration_route=route_mode,
        parenteral_config=parenteral_config,
    )

    # Stage 9 (Axis IV: KORE-Map 8-Disease Compartment/Null-Calibrated Transcriptome Reversal)
    s9_dir = run_dir / "stage9_koremap_reversal"
    s9_sum = run_stage9_koremap_reversal(
        s4_dir,
        s9_dir,
        stage1_csv=s1_dir / "herbal_candidates_tiered.csv",
        project_root=project_root,
        strict_mode=strict_mode,
    )

    top_pid = str(l5_df.iloc[0]["pathway_id"]) if not l5_df.empty else None
    sub_html = build_pyvis_subnetwork_html(
        s4_dir / "unified_dual_axis_network.graphml",
        s4_dir / "top_pathway_subnetwork.html",
        pathway_id=top_pid,
    )

    return {
        "mode": mode_name,
        "run_dir": str(run_dir),
        "stage1": s1_sum,
        "stage2": s2_sum,
        "stage3": s3_sum,
        "stage4": s4_sum,
        "stage4_vis": vis_out,
        "stage4_subnetwork_html": str(sub_html),
        "stage5": s5_sum,
        "stage6_scoring": s6a_sum,
        "stage6_factorial": s6b_sum,
        "stage7_visium": s7a_sum,
        "stage7_deconv": s7b_sum,
        "stage8_pk_admet": s8_sum,
        "stage9_koremap": s9_sum,
    }


def _build_html_report(
    manifest: Dict[str, Any],
    std_res: Dict[str, Any],
    str_res: Dict[str, Any],
    l4_std: pd.DataFrame,
    l5_std: pd.DataFrame,
) -> str:
    s5_std = std_res["stage5"]["results"][0]
    s5_str = str_res["stage5"]["results"][0]
    s5_dis_std = std_res["stage5"]["results"][1] if len(std_res["stage5"]["results"]) > 1 else s5_std
    s6_std = std_res["stage6_factorial"]["results"][0]
    s6_str = str_res["stage6_factorial"]["results"][0]
    s7v_std = std_res["stage7_visium"]
    s7v_str = str_res["stage7_visium"]
    s7d_std = std_res["stage7_deconv"]
    s7d_str = str_res["stage7_deconv"]

    img_net = _img_to_b64(Path(std_res["stage4_vis"]["png_path"]))
    img_kegg_pub = _img_to_b64(Path(std_res.get("pub_figures", {}).get("kegg_publication_png", "")))
    img_string_pub = _img_to_b64(Path(std_res.get("pub_figures", {}).get("string_ppi_publication", std_res.get("pub_figures", {}).get("string_ppi_png", ""))))
    img_heatmap = _img_to_b64(Path(std_res.get("pub_figures", {}).get("heatmap_png", "")))
    img_ppi = _img_to_b64(Path(std_res["stage5"]["plot_png"]))
    img_s6 = _img_to_b64(Path(std_res["stage6_factorial"]["plot_png"]))
    img_s7a = _img_to_b64(Path(std_res["stage7_visium"]["plot_png"]))
    img_s7b = _img_to_b64(Path(std_res["stage7_deconv"]["plot_png"]))

    is_inj = manifest.get("administration_route") == "injectable"
    ext_aud = manifest.get("extraction_audit_summary") or {}
    psafe_sum = (std_res.get("stage8_pk_admet") or {}).get("parenteral_safety_summary") or {}
    parenteral_banner_html = ""
    if is_inj:
        hsp_txt = ", ".join(str(x) for x in ext_aud.get("hsp_solvent", []))
        parenteral_banner_html = f"""
  <div style="background:#f0fdf4;border:1.5px solid #0d9488;border-radius:12px;padding:16px 20px;margin:16px 0 22px;font-size:13.5px;">
    <div style="font-weight:800;color:#0f766e;font-size:15px;margin-bottom:6px;">
      💉 비경구 주사제 · 약침 다중용매 추출 열역학 &amp; AI 비경구 안전성 감사 (FastSolv/HSP · MRGPRX2 · Hemolysis)
    </div>
    <div><b>추출 공정:</b> {ext_aud.get('extraction_label_ko', '-')} (용매 3D HSP [&delta;<sub>D</sub>, &delta;<sub>P</sub>, &delta;<sub>H</sub>] = [{hsp_txt}] MPa<sup>1/2</sup>) &nbsp;|&nbsp;
         <b>주사 경로:</b> {ext_aud.get('route_label_ko', '-')} (생체이용률 F<sub>sys</sub> = {int(round(float(ext_aud.get('f_sys', 0.85))*100))}%) &nbsp;|&nbsp;
         <b>부형액:</b> {ext_aud.get('vehicle_label_ko', '-')}</div>
    <div style="margin-top:5px;"><b>제균 여과(0.22 &mu;m) 통과 성분:</b> {ext_aud.get('n_retained_sterile_injectable', 0)} / {ext_aud.get('n_raw_constituent_rows', 0)} 레코드 (질량 회수율 {ext_aud.get('overall_mass_recovery_pct', 0)}%) &nbsp;|&nbsp;
         <b>MRGPRX2 비만세포 탈과립 최대 위험도:</b> {psafe_sum.get('max_mrgprx2_anaphylactoid_risk', 0)} ({psafe_sum.get('max_mrgprx2_compound', '-')}) &nbsp;|&nbsp;
         <b>사포닌 적혈구 용혈 최대 위험도:</b> {psafe_sum.get('max_saponin_hemolysis_risk', 0)} ({psafe_sum.get('max_hemolysis_compound', '-')}) &nbsp;|&nbsp;
         <b>종합 판정:</b> <b>{psafe_sum.get('parenteral_verdict', '-')}</b></div>
  </div>"""
    wing_b_label = "국소 신경면역·담즙 제2축 조절 유전자 (Stage 3)" if is_inj else "Gut-Regulated Host Genes (Stage 3)"
    comp_rows = [
        ("Systemic Target Genes (Stage 2)", std_res["stage2"]["n_systemic_genes"], str_res["stage2"]["n_systemic_genes"], "Tier2 Tanimoto excluded in Strict"),
        (wing_b_label, std_res["stage3"]["n_gut_regulated_genes"], str_res["stage3"]["n_gut_regulated_genes"], "Parenteral Wing-B Microenvironment" if is_inj else "Genus fallback excluded in Strict"),
        ("Mean Gut Sign Coherence (SCI)", f"{std_res['stage3']['mean_sign_coherence_index']:.3f}", f"{str_res['stage3']['mean_sign_coherence_index']:.3f}", "Pathway sign consistency [0..1]"),
        ("Dual-Axis Convergent Hubs (L4)", std_res["stage4"]["n_convergent_dual_genes"], str_res["stage4"]["n_convergent_dual_genes"], "Direct gene-level convergence"),
        ("Co-Targeted KEGG Pathways (FDR<0.05)", std_res["stage4"]["n_enriched_dual_pathways"], str_res["stage4"]["n_enriched_dual_pathways"], f"Top: {std_res['stage4']['top_synergy_pathway']}"),
        ("PPI Menche Separation s_AB (Z-score)", f"{s5_std['s_AB_observed']:.4f} (Z={s5_std['z_score']:.2f})", f"{s5_str['s_AB_observed']:.4f} (Z={s5_str['z_score']:.2f})", f"Disjoint s_AB={s5_dis_std['s_AB_observed']:.4f}"),
        ("2x2 ANOVA Interaction beta (p-val)", f"{s6_std['anova_beta_interaction']:.4f} (p={s6_std['anova_p_value']:.4g})", f"{s6_str['anova_beta_interaction']:.4f} (p={s6_str['anova_p_value']:.4g})", "Replicate Pseudobulk OLS"),
        ("Excess over Bliss EoB [95% CI]", f"+{s6_std['excess_over_bliss']:.4f} [{s6_std['eob_ci95_low']:.3f}, {s6_std['eob_ci95_high']:.3f}]", f"+{s6_str['excess_over_bliss']:.4f} [{s6_str['eob_ci95_low']:.3f}, {s6_str['eob_ci95_high']:.3f}]", s6_std["synergy_verdict"]),
        ("Visium Bivariate Moran's I (Z)", f"{s7v_std['bivariate_morans_i']:.4f} (Z={s7v_std['bivariate_morans_z']:.2f})", f"{s7v_str['bivariate_morans_i']:.4f} (Z={s7v_str['bivariate_morans_z']:.2f})", "Epithelial-LP co-localization"),
        ("Deconv-Adjusted Spatial theta_syn", f"{s7d_std['theta_syn_covariate_adjusted']:.4f} [{s7d_std['theta_syn_ci95_low']:.3f}, {s7d_std['theta_syn_ci95_high']:.3f}]", f"{s7d_str['theta_syn_covariate_adjusted']:.4f} [{s7d_str['theta_syn_ci95_low']:.3f}, {s7d_str['theta_syn_ci95_high']:.3f}]", "Non-circular NNLS + Block Bootstrap"),
    ]
    tr_comp = "\n".join(
        f"<tr><td><b>{m}</b></td><td>{v1}</td><td>{v2}</td><td><span class='badge'>{nt}</span></td></tr>"
        for m, v1, v2, nt in comp_rows
    )

    l4_top = l4_std.head(12)
    tr_l4 = "\n".join(
        f"<tr><td><b>{r['gene_symbol']}</b></td><td>{r['axis_role']}</td><td>{r['p_sys']:.3f}</td><td>{r['p_gut']:.3f}</td>"
        f"<td>{r['harmonic_synergy_score']:.3f}</td><td>{r['noisy_or_score']:.3f}</td><td>{r['sign_concordance']}</td></tr>"
        for _, r in l4_top.iterrows()
    )

    l5_top = l5_std.head(9)
    tr_l5 = "\n".join(
        f"<tr><td><b>{r['pathway_id']}</b></td><td>{r['pathway_name']}</td><td>{r['n_sys_hits']}</td><td>{r['n_gut_hits']}</td>"
        f"<td>{r['n_shared_convergent_hits']}</td><td><b>{r['pcsi_score']:.4f}</b></td><td>{r['fdr_union']:.2e}</td></tr>"
        for _, r in l5_top.iterrows()
    )

    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    return f"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<title>Dual-Axis Synergy Report — {manifest['title_ko']}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Malgun Gothic', sans-serif; background: #f1f5f9; color: #0f172a; margin: 0; padding: 28px; line-height: 1.55; }}
  .container {{ max-width: 1240px; margin: 0 auto; background: #ffffff; border-radius: 16px; padding: 34px 40px; box-shadow: 0 10px 30px rgba(15,23,42,0.08); }}
  h1 {{ margin-top: 0; font-size: 26px; color: #0f172a; border-bottom: 3px solid #2563eb; padding-bottom: 12px; }}
  h2 {{ margin-top: 34px; font-size: 19px; color: #1e293b; border-left: 5px solid #2563eb; padding-left: 12px; }}
  .meta {{ color: #475569; font-size: 14px; margin-bottom: 22px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 16px; margin: 20px 0 28px; }}
  .kpi {{ background: linear-gradient(135deg, #f8fafc, #eff6ff); border: 1px solid #bfdbfe; border-radius: 12px; padding: 16px 18px; }}
  .kpi .label {{ font-size: 12.5px; color: #475569; font-weight: 600; }}
  .kpi .val {{ font-size: 23px; font-weight: 800; color: #1d4ed8; margin-top: 4px; }}
  .kpi .sub {{ font-size: 12px; color: #059669; margin-top: 3px; }}
  table {{ width: 100%; border-collapse: collapse; margin: 14px 0 24px; font-size: 13.5px; }}
  th {{ background: #1e293b; color: #ffffff; text-align: left; padding: 10px 12px; }}
  td {{ padding: 9px 12px; border-bottom: 1px solid #e2e8f0; }}
  tr:nth-child(even) {{ background: #f8fafc; }}
  .badge {{ background: #e0f2fe; color: #0369a1; padding: 2px 8px; border-radius: 999px; font-size: 12px; font-weight: 600; }}
  .fig-box {{ margin: 18px 0; text-align: center; background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 12px; padding: 14px; }}
  .fig-box img {{ max-width: 100%; height: auto; border-radius: 8px; }}
  .caption {{ font-size: 12.5px; color: #475569; margin-top: 8px; }}
</style>
</head>
<body>
<div class="container">
  <h1>{'천연물 주사제·약침 다중용매 추출 열역학 & 비경구 양익(혈중 순환 + 국소 신경면역) 통합 검증 리포트' if is_inj else '천연물 양익(전신 흡수 + 장내 미생물 축) 시너지 통합 검증 리포트'}</h1>
  <div class="meta">
    <b>처방 / 분석 대상:</b> {manifest['title_ko']} (<code>{manifest['slug']}</code>) &nbsp;|&nbsp;
    <b>적응증:</b> {manifest['indication']} &nbsp;|&nbsp;
    <b>생성 시각:</b> {ts}
  </div>
  {parenteral_banner_html}

  <div class="kpi-grid">
    <div class="kpi">
      <div class="label">양익 수렴 허브 유전자 (L4)</div>
      <div class="val">{std_res['stage4']['n_convergent_dual_genes']}종 (Strict: {str_res['stage4']['n_convergent_dual_genes']}종)</div>
      <div class="sub">최상위 PCSI 경로: {std_res['stage4']['top_synergy_pathway']}</div>
    </div>
    <div class="kpi">
      <div class="label">PPI 위상 분리도 (Menche s_AB)</div>
      <div class="val">{s5_std['s_AB_observed']:.3f} (Z = {s5_std['z_score']:.2f})</div>
      <div class="sub">p = {s5_std['p_empirical_left']:.4f} (근접 시너지 모듈)</div>
    </div>
    <div class="kpi">
      <div class="label">전사체 2x2 Excess over Bliss</div>
      <div class="val">+{s6_std['excess_over_bliss']:.3f}</div>
      <div class="sub">ANOVA p = {s6_std['anova_p_value']:.4g} | 초가산 시너지</div>
    </div>
    <div class="kpi">
      <div class="label">Visium 디컨볼루션 보정 &theta;<sub>syn</sub></div>
      <div class="val">+{s7d_std['theta_syn_covariate_adjusted']:.4f}</div>
      <div class="sub">Moran's I = {s7v_std['bivariate_morans_i']:.3f} (p = {s7d_std['theta_syn_p_boot']:.4f})</div>
    </div>
  </div>

  <h2>1. Standard vs. Strict(--strict) 민감도 및 강건성 비교 감사</h2>
  <table>
    <thead><tr><th>검증 지표 (Stage 2 ~ Stage 7)</th><th>Standard 모드</th><th>Strict 모드 (실험근거 전용)</th><th>비고 및 판정</th></tr></thead>
    <tbody>{tr_comp}</tbody>
  </table>

  <h2>2. 양익(전신 흡수 Wing &harr; 숙주 L4/L5 &harr; 장내 미생물 Wing) 통합 네트워크</h2>
  <div class="fig-box">
    <img src="{img_net}" alt="Dual-Wing Synergy Network"/>
    <div class="caption">좌측: 혈중 흡수 성분 및 장내 미생물 탈당화 아글리콘(Track A-C) | 중앙: 양익 수렴 유전자(적색) 및 공표적 KEGG 경로(보라) | 우측: 장내 대사체(SCFA/인돌/담즙산), 미생물 균주 및 비흡수 배당체/당류(Track D)</div>
  </div>

  <h2>3. 상위 L4 양익 수렴 및 주요 표적 유전자 (Top 12)</h2>
  <table>
    <thead><tr><th>Gene</th><th>양익 역할</th><th>P_sys</th><th>P_gut</th><th>Harmonic Synergy</th><th>Noisy-OR</th><th>부호 정합성</th></tr></thead>
    <tbody>{tr_l4}</tbody>
  </table>

  <h2>4. 상위 L5 공표적 KEGG 신호전달 경로 (논문형 Bubble Plot &amp; BH-FDR/PCSI)</h2>
  {f'<div class="fig-box"><img src="{img_kegg_pub}" alt="KEGG Publication Dot Plot"/><div class="caption">좌: KEGG Gene Ratio Bubble Plot (-log10 BH-FDR 컬러, 타격 유전자 수 크기) | 우: 전신 단독(청)·양익 수렴(적)·장내 단독(녹) 분할 타격 및 PCSI 지수</div></div>' if img_kegg_pub else ''}
  <table>
    <thead><tr><th>KEGG ID</th><th>경로명</th><th>전신 타격수</th><th>장내 타격수</th><th>수렴 허브수</th><th>PCSI 점수</th><th>통합 FDR</th></tr></thead>
    <tbody>{tr_l5}</tbody>
  </table>

  <h2>5. Stage 5 — 인간 STRING v12.0 PPI 클러스터 서브네트워크 · 허브 중심성 · Menche 위상 분리도</h2>
  <div class="fig-box">
    <img src="{img_string_pub or img_ppi}" alt="STRING PPI Publication Figure"/>
    {f'<img src="{img_heatmap}" alt="Dual-Axis Evidence Heatmap" style="max-width:680px;margin-top:14px;"/>' if img_heatmap else ''}
    <div class="caption">상단: 인간 STRING v12.0 모듈 클러스터링 PPI 네트워크, 상위 허브 중심성(Degree/Betweenness), 차수 보존 귀무분포 대비 관측 Menche s_AB | 하단: 다중 근거·중심성 통합 히트맵</div>
  </div>

  <h2>6. Stage 6 — 전사체 Pseudobulk 2x2 요인 설계 (Two-way ANOVA &amp; Bliss EoB)</h2>
  <div class="fig-box">
    <img src="{img_s6}" alt="Transcriptomics 2x2 Synergy"/>
    <div class="caption">생물학적 반복(Pseudobulk) 수준에서의 단독 축 대비 양익 병용(Dual_Combo) 초가산적 상호작용 검정</div>
  </div>

  <h2>7. Stage 7 — 공간전사체(Visium) 경계면 홉 구배 &amp; 비순환 가중 NNLS 디컨볼루션 블록 부트스트랩</h2>
  <div class="fig-box">
    <img src="{img_s7a}" alt="Visium Spatial Gradient"/>
    <img src="{img_s7b}" alt="Visium Deconvolution Block Bootstrap" style="margin-top:14px;"/>
    <div class="caption">상단: 상피-점막고유층 경계면(Hop=0) 양익 공국소화(Bivariate Moran's I) | 하단: 표적 유전자 완전 배제 비순환 NNLS 세포비율 잔차화 후 2D 공간 블록 부트스트랩 교호작용(&theta;<sub>syn</sub>)</div>
  </div>
</div>
</body>
</html>
"""


def generate_full_synergy_report(
    project_root: Path,
    formula_slug: Optional[str] = "Scutellaria_Coptis_Colitis",
    herb_queries: Optional[List[str]] = None,
    processing_override: Optional[str] = None,
    out_slug: Optional[str] = None,
    scrna_path: Optional[Path] = None,
    visium_path: Optional[Path] = None,
    n_ppi_perms: int = 1000,
    herb_weights: Optional[Dict[str, float]] = None,
    herb_processings: Optional[Dict[str, str]] = None,
    custom_compounds: Optional[List[Dict[str, Any]]] = None,
    online_string: bool = True,
    administration_route: str = "oral",
    parenteral_config: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    init_and_seed_duckdb(project_root)
    manifest = resolve_prescription(
        project_root,
        formula_slug=formula_slug,
        herb_queries=herb_queries,
        processing_override=processing_override,
        out_slug=out_slug,
        herb_weights=herb_weights,
        herb_processings=herb_processings,
        custom_compounds=custom_compounds,
        administration_route=administration_route,
        parenteral_config=parenteral_config,
    )
    slug = str(manifest["slug"])
    comp_csv = Path(manifest["compounds_csv"])
    use_online_chembl = bool(custom_compounds)
    eff_route = str(manifest.get("administration_route") or "oral")
    eff_pcfg = manifest.get("parenteral_config")

    std_res = execute_single_mode(
        project_root, slug, comp_csv, strict_mode=False,
        scrna_path=scrna_path, visium_path=visium_path, n_ppi_perms=n_ppi_perms,
        online_chembl=use_online_chembl,
        administration_route=eff_route,
        parenteral_config=eff_pcfg,
    )
    str_res = execute_single_mode(
        project_root, slug, comp_csv, strict_mode=True,
        scrna_path=scrna_path, visium_path=visium_path, n_ppi_perms=n_ppi_perms,
        online_chembl=use_online_chembl,
        administration_route=eff_route,
        parenteral_config=eff_pcfg,
    )

    rep_dir = project_root / "reports" / slug
    rep_dir.mkdir(parents=True, exist_ok=True)

    std_s4_dir = Path(std_res["run_dir"]) / "stage4_synergy"
    l4_std = pd.read_csv(std_s4_dir / "l4_gene_synergy_table.csv")
    l5_std = pd.read_csv(std_s4_dir / "l5_kegg_pathway_synergy.csv")

    pub_figs = generate_all_publication_figures(
        project_root=project_root,
        slug=slug,
        std_run_dir=Path(std_res["run_dir"]),
        rep_dir=rep_dir,
        online_string=online_string,
    )
    std_res["pub_figures"] = pub_figs

    # Copy interactive HTML viewers to reports/<slug>/ for instant browser access
    for fname in ("dual_wing_interactive.html", "top_pathway_subnetwork.html"):
        src = std_s4_dir / fname
        if src.is_file():
            (rep_dir / fname).write_text(src.read_text(encoding="utf-8"), encoding="utf-8")

    html_str = _build_html_report(manifest, std_res, str_res, l4_std, l5_std)
    html_path = rep_dir / "synergy_report.html"
    html_path.write_text(html_str, encoding="utf-8")

    s5_0 = std_res["stage5"]["results"][0]
    s6_0 = std_res["stage6_factorial"]["results"][0]
    s7d = std_res["stage7_deconv"]
    md_str = f"""# {manifest['title_ko']} (`{slug}`) — 양익 시너지 통합 분석 요약

- **적응증**: {manifest['indication']}
- **고유 대사/원성분 수 (Stage 1)**: {std_res['stage1']['n_unique_compounds']}종 (`{std_res['stage1']['engine_mode']}`)
- **전신 표적 유전자 (Stage 2)**: Standard {std_res['stage2']['n_systemic_genes']}종 / Strict {str_res['stage2']['n_systemic_genes']}종
- **장내 미생물 축 조절 유전자 (Stage 3)**: Standard {std_res['stage3']['n_gut_regulated_genes']}종 / Strict {str_res['stage3']['n_gut_regulated_genes']}종 (평균 부호일관성 SCI = {std_res['stage3']['mean_sign_coherence_index']:.3f})
- **양익 수렴 허브 유전자 (Stage 4 L4)**: {', '.join(std_res['stage4']['convergent_genes'])}
- **최상위 공표적 KEGG 경로 (Stage 4 L5)**: {std_res['stage4']['top_synergy_pathway']} (PCSI = {std_res['stage4']['top_pcsi_score']:.4f})
- **STRING PPI 위상 분리도 (Stage 5)**: Menche `s_AB = {s5_0['s_AB_observed']:.4f}` (`Z = {s5_0['z_score']:.2f}`, `p = {s5_0['p_empirical_left']:.4f}`)
- **전사체 2x2 시너지 검정 (Stage 6)**: `beta_int = {s6_0['anova_beta_interaction']:.4f}` (`p = {s6_0['anova_p_value']:.4g}`), `Excess over Bliss = +{s6_0['excess_over_bliss']:.4f}`
- **Visium 공간 디컨볼루션 보정 시너지 (Stage 7)**: `Moran's I = {std_res['stage7_visium']['bivariate_morans_i']:.4f}`, `theta_syn = +{s7d['theta_syn_covariate_adjusted']:.4f}` (`p = {s7d['theta_syn_p_boot']:.4f}`)
"""
    md_path = rep_dir / "synergy_report.md"
    md_path.write_text(md_str, encoding="utf-8")

    bundle = {
        "manifest": manifest,
        "standard": std_res,
        "strict": str_res,
        "report_html": str(html_path),
        "report_md": str(md_path),
        "interactive_network_html": str(rep_dir / "dual_wing_interactive.html"),
        "subnetwork_html": str(rep_dir / "top_pathway_subnetwork.html"),
    }
    tut_res = generate_academic_tutorial_report(project_root, slug, bundle)
    bundle["academic_tutorial_html"] = tut_res["tutorial_html"]
    bundle["tutorial_kmd_html"] = tut_res.get("tutorial_kmd_html", "")
    bundle["tutorial_bioscience_html"] = tut_res.get("tutorial_bioscience_html", "")
    ingest_external_dropin_tables(project_root)

    (rep_dir / "synergy_comparison_metrics.json").write_text(
        json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("통합 리포트 생성 완료 [%s]: %s", slug, html_path)
    return bundle


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Standard vs Strict Dual-Axis Synergy Pipeline & Generate HTML Report")
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument("--demo", action="store_true", help="Run full demo on Scutellaria_Coptis_Colitis")
    parser.add_argument("--formula", type=str, default="Scutellaria_Coptis_Colitis")
    parser.add_argument("--herbs", type=str, default=None)
    parser.add_argument("--processing", type=str, default=None)
    parser.add_argument("--out-slug", type=str, default=None)
    parser.add_argument("--scrna-csv", type=Path, default=None)
    parser.add_argument("--visium-csv", type=Path, default=None)
    parser.add_argument("--n-ppi-perms", type=int, default=1000)
    parser.add_argument("--route", type=str, default="oral", choices=["oral", "injectable"])
    parser.add_argument("--extraction-method", type=str, default="water_alcohol_precip")
    parser.add_argument("--ethanol-pct", type=float, default=70.0)
    parser.add_argument("--parenteral-route", type=str, default="acupoint_pharmacopuncture")
    parser.add_argument("--vehicle", type=str, default="saline_wfi")
    args = parser.parse_args()

    root = args.project_root.resolve()
    hlist = [x.strip() for x in args.herbs.split(",") if x.strip()] if args.herbs else None
    f_slug = "Scutellaria_Coptis_Colitis" if args.demo else (None if (hlist or args.route == "injectable") else args.formula)
    pcfg = (
        {
            "extraction_method": args.extraction_method,
            "ethanol_pct": args.ethanol_pct,
            "parenteral_subtype": args.parenteral_route,
            "vehicle": args.vehicle,
        }
        if args.route == "injectable"
        else None
    )

    generate_full_synergy_report(
        project_root=root,
        formula_slug=f_slug,
        herb_queries=hlist,
        processing_override=args.processing,
        out_slug=args.out_slug,
        scrna_path=args.scrna_csv,
        visium_path=args.visium_csv,
        n_ppi_perms=args.n_ppi_perms,
        administration_route=args.route,
        parenteral_config=pcfg,
    )


if __name__ == "__main__":
    main()
