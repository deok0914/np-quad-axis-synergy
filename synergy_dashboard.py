"""
6-Tab Interactive Scientific Dashboard (`synergy_dashboard.py` — Streamlit).
Allows side-by-side Standard vs `--strict` comparison, interactive Plotly Dual-Wing & PyVis KEGG
subnetwork exploration, Stage 5~7 statistical charts, and PubMed RAG manuscript auditing.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from generate_synergy_report import generate_full_synergy_report
from np_duckdb_resolver import init_and_seed_duckdb, list_catalog
from pubmed_rag_manuscript_agent import draft_manuscript_for_slug

PROJECT_ROOT = Path(__file__).resolve().parent
st.set_page_config(page_title="NP Dual-Axis Synergy Dashboard", layout="wide")


def main() -> None:
    db_path = init_and_seed_duckdb(PROJECT_ROOT)
    cat = list_catalog(db_path)

    st.title("천연물 양익(전신 흡수 + 장내 미생물 축) 시너지 인터랙티브 대시보드")
    rep_root = PROJECT_ROOT / "reports"
    available = sorted(
        [
            p.name for p in rep_root.iterdir()
            if p.is_dir() and (p / "synergy_comparison_metrics.json").is_file()
        ],
        key=lambda s: (0 if s == "Scutellaria_Coptis_Colitis" else 1, s),
    ) if rep_root.is_dir() else []

    with st.sidebar:
        st.header("처방 선택 및 파이프라인 실행")
        if available:
            selected_slug = st.selectbox("완료된 리포트 선택", available, index=0)
        else:
            selected_slug = ""

        st.divider()
        st.subheader("새 처방 / 포제 즉시 분석")
        f_options = {f["formula_slug"]: f["korean_name"] for f in cat["formulas"]}
        chosen_f = st.selectbox("표준 처방", list(f_options.keys()), format_func=lambda k: f_options[k])
        chosen_proc = st.selectbox("포제법", ["raw", "wine_fried", "charred"])
        if st.button("양익 파이프라인 + RAG 초안 실행", type="primary"):
            with st.spinner("Stage 1~7 (Standard & Strict) 및 PubMed RAG 초안 생성 중..."):
                b = generate_full_synergy_report(PROJECT_ROOT, formula_slug=chosen_f, processing_override=chosen_proc)
                s_slug = str(b["manifest"]["slug"])
                draft_manuscript_for_slug(PROJECT_ROOT, slug=s_slug, no_llm=True)
                st.success(f"분석 완료: {s_slug}")
                st.rerun()

    if not selected_slug:
        st.info("좌측 사이드바에서 '양익 파이프라인 + RAG 초안 실행' 버튼을 눌러 분석을 시작하세요.")
        return

    rep_dir = rep_root / selected_slug
    bundle = json.loads((rep_dir / "synergy_comparison_metrics.json").read_text(encoding="utf-8"))
    std, strict = bundle["standard"], bundle["strict"]
    std_run = Path(std["run_dir"])

    s5 = std["stage5"]["results"][0]
    s6 = std["stage6_factorial"]["results"][0]
    s7d = std["stage7_deconv"]

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("L4 양익 수렴 허브", f"{std['stage4']['n_convergent_dual_genes']}종", f"Strict: {strict['stage4']['n_convergent_dual_genes']}종")
    c2.metric("STRING PPI Menche s_AB", f"{s5['s_AB_observed']:.3f}", f"Z = {s5['z_score']:.2f} (p={s5['p_empirical_left']:.4f})")
    c3.metric("전사체 2x2 Excess over Bliss", f"+{s6['excess_over_bliss']:.3f}", f"ANOVA p={s6['anova_p_value']:.2e}")
    c4.metric("Visium 보정 theta_syn", f"+{s7d['theta_syn_covariate_adjusted']:.4f}", f"p={s7d['theta_syn_p_boot']:.4f}")

    tabs = st.tabs([
        "1. 대사체·ADME & 전신 표적",
        "2. 장내 미생물 축 & SCI",
        "3. L4 유전자 & L5 KEGG 시너지",
        "4. 양익 & 서브네트워크 뷰어",
        "5. PPI · 전사체 · Visium 검증",
        "6. PubMed RAG 논문 초안",
    ])

    with tabs[0]:
        st.subheader("Stage 1 — 장내 미생물 효소 대사 및 ADME Tier 분류")
        st.dataframe(pd.read_csv(std_run / "stage1_metabolism/herbal_candidates_tiered.csv"), use_container_width=True)
        st.subheader("Stage 2 — 전신 표적 매핑 (Standard vs Strict)")
        col_a, col_b = st.columns(2)
        col_a.caption(f"Standard 모드 ({std['stage2']['n_systemic_genes']} 유전자)")
        col_a.dataframe(pd.read_csv(std_run / "stage2_targets/systemic_gene_scores.csv"), use_container_width=True)
        col_b.caption(f"Strict 모드 ({strict['stage2']['n_systemic_genes']} 유전자)")
        col_b.dataframe(pd.read_csv(Path(strict["run_dir"]) / "stage2_targets/systemic_gene_scores.csv"), use_container_width=True)

    with tabs[1]:
        st.subheader("Stage 3 — MASI v2.0 + gutMGene v2.0 장내 축 조절 유전자 및 부호일관성(SCI)")
        st.dataframe(pd.read_csv(std_run / "stage3_gut_axis/gut_gene_scores.csv"), use_container_width=True)
        st.subheader("다층 부호 전파 경로 (L1 -> L2 -> L3 -> L4)")
        st.dataframe(pd.read_csv(std_run / "stage3_gut_axis/gut_axis_paths.csv"), use_container_width=True)

    with tabs[2]:
        st.subheader("Stage 4 — L4 숙주 유전자 양익 수렴 시너지")
        st.dataframe(pd.read_csv(std_run / "stage4_synergy/l4_gene_synergy_table.csv"), use_container_width=True)
        st.subheader("Stage 4 — L5 공표적 KEGG 경로 (BH-FDR & PCSI)")
        st.dataframe(pd.read_csv(std_run / "stage4_synergy/l5_kegg_pathway_synergy.csv"), use_container_width=True)

    with tabs[3]:
        view_mode = st.radio("네트워크 뷰 선택", ["전체 양익 레이아웃 (Plotly)", "최상위 KEGG 서브네트워크 (PyVis)"], horizontal=True)
        hfile = rep_dir / ("dual_wing_interactive.html" if "Plotly" in view_mode else "top_pathway_subnetwork.html")
        if hfile.is_file():
            components.html(hfile.read_text(encoding="utf-8"), height=740, scrolling=True)

    with tabs[4]:
        st.image(str(Path(std["stage5"]["plot_png"])), caption="Stage 5: STRING v12.0 Menche s_AB & Degree-Preserving Null")
        st.image(str(Path(std["stage6_factorial"]["plot_png"])), caption="Stage 6: Replicate Pseudobulk 2x2 ANOVA & Excess over Bliss")
        st.image(str(Path(std["stage7_visium"]["plot_png"])), caption="Stage 7A: Visium Boundary Hop Gradient & Bivariate Moran's I")
        st.image(str(Path(std["stage7_deconv"]["plot_png"])), caption="Stage 7B: Non-Circular NNLS Deconvolution & Spatial Block Bootstrap")

    with tabs[5]:
        audit_p = rep_dir / "pmid_integrity_audit.json"
        if audit_p.is_file():
            aud = json.loads(audit_p.read_text(encoding="utf-8"))
            st.success(f"PMID 무결성 감사 통과: {aud['audit_passed']} | 검증 PMID: {aud['verified_pmids']}")
        ms_p = rep_dir / "manuscript_draft.md"
        if ms_p.is_file():
            st.markdown(ms_p.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
