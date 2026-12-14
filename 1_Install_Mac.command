#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"

echo "============================================================================"
echo " [NP Quad-Axis v4.6] macOS 1-Click Auto-Installer (Apple Silicon & Intel)"
echo "============================================================================"

export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

if ! command -v uv >/dev/null 2>&1; then
  echo "[1/3] Installing Astral uv package manager..."
  curl -LsSf https://astral.sh/uv/install.sh | sh
  export PATH="$HOME/.local/bin:$HOME/.cargo/bin:$PATH"
else
  echo "[1/3] Found uv: $(command -v uv)"
fi

echo "[2/3] Creating isolated Python 3.12 environment & installing packages..."
uv sync --python 3.12

echo "[3/3] Initializing 359-formula DuckDB pharmacopoeia & running verification..."
uv run python np_duckdb_resolver.py --demo
if [ ! -f "reports/Scutellaria_Coptis_Colitis/synergy_comparison_metrics.json" ]; then
  uv run python generate_synergy_report.py --demo
fi

echo ""
echo "============================================================================"
echo " Installation Complete! Double-click '2_Start_WebApp_Mac.command' anytime."
echo "============================================================================"
