"""
Builds the self-contained macOS distribution folder and `.zip` archive (preserving Unix LF line endings
and `0o755` executable permissions on all `.command` launchers) plus `ALL_PIPELINE_MODULES_BUNDLE.md`.
"""

from __future__ import annotations

import os
import stat
import zipfile
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent

MAC_INSTALL_COMMAND = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "============================================================"
echo " [NP Dual-Axis Synergy] macOS Auto-Installer (Apple Silicon & Intel)"
echo "============================================================"

export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

if ! command -v uv >/dev/null 2>&1; then
  echo "[1/3] Installing Astral uv package manager..."
  curl -LsSf https://astral.sh/uv/install.sh | sh
  export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"
else
  echo "[1/3] Found uv: $(command -v uv)"
fi

echo "[2/3] Creating isolated Python 3.12 environment & installing scientific packages..."
uv sync --python 3.12

echo "[3/3] Verifying DuckDB knowledgebase, Stage 1~7 pipeline & PubMed RAG smoke tests..."
uv run python np_duckdb_resolver.py --demo
uv run python generate_synergy_report.py --demo
uv run python pubmed_rag_manuscript_agent.py --demo --no-llm
uv run pytest tests/test_dual_axis_pipeline.py -q

echo ""
echo "============================================================"
echo " Installation & Smoke Tests SUCCEEDED!"
echo " Double-click '2_Start_WebApp_Mac.command' anytime to launch the WebApp."
echo "============================================================"
open "reports/Scutellaria_Coptis_Colitis/synergy_report.html" || true
"""

MAC_WEBAPP_COMMAND = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

if [ ! -d ".venv" ]; then
  echo "First-time run detected: bootstrapping Python 3.12 environment..."
  ./1_Install_Mac.command
elif [ ! -f "reports/Scutellaria_Coptis_Colitis/synergy_report.html" ]; then
  echo "Generating initial demo synergy report & PubMed RAG manuscript..."
  uv run python np_duckdb_resolver.py --demo
  uv run python generate_synergy_report.py --demo
  uv run python pubmed_rag_manuscript_agent.py --demo --no-llm
fi

echo "Starting NP Dual-Axis Synergy Web Portal on http://127.0.0.1:8000 ..."
echo "(Press Ctrl+C in this window when you want to stop the server.)"
(sleep 2 && open "http://127.0.0.1:8000") &
uv run python webapp_main.py --host 127.0.0.1 --port 8000
"""

MAC_DASHBOARD_COMMAND = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

if [ ! -d ".venv" ]; then
  ./1_Install_Mac.command
fi

echo "Starting 6-Tab Streamlit Scientific Dashboard on http://127.0.0.1:8501 ..."
uv run streamlit run synergy_dashboard.py --server.port 8501
"""

MAC_BRIDGE_COMMAND = """#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

DRIVE_DIR=""
for cand in "$HOME"/Library/CloudStorage/GoogleDrive-*/"내 드라이브"/np_dual_axis_synergy \\
            "$HOME"/Library/CloudStorage/GoogleDrive-*/"My Drive"/np_dual_axis_synergy; do
  if [ -d "$cand" ]; then
    DRIVE_DIR="$cand"
    break
  fi
done

if [ -z "$DRIVE_DIR" ]; then
  echo "Could not auto-detect Google Drive for Desktop folder."
  echo "Usage: uv run python drive_antigravity_bridge.py --drive-root /path/to/np_dual_axis_synergy --local-root ."
  exit 1
fi

echo "Watching Google Drive folder: $DRIVE_DIR"
uv run python drive_antigravity_bridge.py --drive-root "$DRIVE_DIR" --local-root "$(pwd)"
"""

CORE_PY_FILES = [
    "setup_antigravity_workspace.py",
    "drive_antigravity_bridge.py",
    "shanghan_jingui_yakjing_catalog.py",
    "classical_formulas_catalog.py",
    "formula_lineage_atlas.py",
    "np_knowledgebase_catalog.py",
    "external_db_federation.py",
    "parenteral_extraction_engine.py",
    "nature_radar_2026_engine.py",
    "np_duckdb_resolver.py",
    "herbal_gut_metabolism_pipeline.py",
    "target_mapping_tiered_pipeline.py",
    "masi_gutmgene_network.py",
    "unified_synergy_network.py",
    "visualize_dual_wing_cytoscape.py",
    "subnetwork_viewer.py",
    "nature_figure_theme.py",
    "publication_figures.py",
    "cytoscape_desktop_bridge.py",
    "ppi_network_separation_test.py",
    "validate_synergy_transcriptomics.py",
    "transcriptomic_synergy_factorial_test.py",
    "spatial_visium_synergy_analysis.py",
    "spatial_deconv_covariate_synergy.py",
    "stage89_specificity_calibrator.py",
    "stage8_pk_admet_organ_axis.py",
    "stage9_koremap_disease_reversal.py",
    "bionemo_structural_engine.py",
    "stage11_bionemo_derivative_studio.py",
    "kmd_custom_presets.py",
    "tutorial_catalog_encyclopedia.py",
    "academic_tutorial_generator.py",
    "generate_synergy_report.py",
    "pubmed_rag_manuscript_agent.py",
    "job_worker.py",
    "webapp_main.py",
    "synergy_dashboard.py",
]


def write_all_modules_bundle_md(root: Path) -> Path:
    parts = [
        "# `ALL_PIPELINE_MODULES_BUNDLE.md` — `np_dual_axis_synergy` 전체 파이썬 모듈 통합 번들\n\n",
        "이 문서는 Stage 1~7 핵심 파이프라인, DuckDB 리졸버, 통합 리포트 생성기, PubMed RAG 에이전트, 비동기 워커 및 웹앱 전체 소스코드를 하나로 묶은 레퍼런스 번들입니다.\n\n",
    ]
    for fname in CORE_PY_FILES:
        fpath = root / fname
        if fpath.is_file():
            code = fpath.read_text(encoding="utf-8")
            parts.append(f"---\n\n## `{fname}`\n\n```python\n{code}\n```\n\n")
    out_md = root / "ALL_PIPELINE_MODULES_BUNDLE.md"
    out_md.write_text("".join(parts), encoding="utf-8")
    return out_md


def build_mac_bundle(root: Path) -> Path:
    dist_dir = root / "dist_macos"
    dist_dir.mkdir(parents=True, exist_ok=True)

    # Save standalone LF .command launchers in dist_macos/launchers
    launchers = {
        "1_Install_Mac.command": MAC_INSTALL_COMMAND,
        "2_Start_WebApp_Mac.command": MAC_WEBAPP_COMMAND,
        "3_Start_Streamlit_Dashboard_Mac.command": MAC_DASHBOARD_COMMAND,
        "4_Start_Drive_Bridge_Mac.command": MAC_BRIDGE_COMMAND,
    }
    for lname, lcontent in launchers.items():
        lp = dist_dir / lname
        lp.write_bytes(lcontent.replace("\r\n", "\n").encode("utf-8"))

    zip_path = dist_dir / "np_dual_axis_synergy_mac_complete.zip"
    exclude_top = {".venv", "__pycache__", ".pytest_cache", "dist_macos", ".git", "jobs", "runs", "data", "reports", "logs", "lib", "monthly-2026-12-16"}

    prefix = "np_dual_axis_synergy_mac"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        # 1. Add executable .command scripts with 0o755 Unix permissions
        for lname, lcontent in launchers.items():
            zi = zipfile.ZipInfo(f"{prefix}/{lname}")
            zi.create_system = 3  # Unix
            zi.external_attr = (stat.S_IFREG | 0o755) << 16
            zf.writestr(zi, lcontent.replace("\r\n", "\n").encode("utf-8"))

        # 2. Add project source, configs, tests, docs, resolved data, and pre-built reports
        for item in sorted(root.rglob("*")):
            rel = item.relative_to(root)
            if rel.parts[0] in exclude_top:
                continue
            if any(p == "__pycache__" or p.endswith(".pyc") for p in rel.parts):
                continue
            if rel.name.endswith(".bat") or rel.name.endswith(".command") or rel.name in {"uv.lock", "ALL_PIPELINE_MODULES_BUNDLE.md"}:
                continue
            if item.is_file():
                arcname = f"{prefix}/{rel.as_posix()}"
                zi = zipfile.ZipInfo(arcname)
                zi.create_system = 3
                zi.external_attr = (stat.S_IFREG | 0o644) << 16
                raw_bytes = item.read_bytes()
                # Normalize text files to LF for clean macOS compatibility
                if item.suffix.lower() in {".py", ".md", ".toml", ".txt", ".yaml", ".yml", ".json", ".html", ".csv", ".gmt", ".dmp"}:
                    raw_bytes = raw_bytes.replace(b"\r\n", b"\n")
                zf.writestr(zi, raw_bytes)

    return zip_path


if __name__ == "__main__":
    b_md = write_all_modules_bundle_md(PROJECT_ROOT)
    z_p = build_mac_bundle(PROJECT_ROOT)
    print(f"Bundle MD: {b_md} ({b_md.stat().st_size} bytes)")
    print(f"macOS ZIP: {z_p} ({z_p.stat().st_size} bytes)")
