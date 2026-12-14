#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$HOME/.cargo/bin:/opt/homebrew/bin:/usr/local/bin:$PATH"

if [ ! -d ".venv" ]; then
  ./1_Install_Mac.command
fi

echo "Starting NP Quad-Axis v4.6 Workstation on http://127.0.0.1:8000 ..."
(sleep 2 && open "http://127.0.0.1:8000") &
uv run python webapp_main.py --host 127.0.0.1 --port 8000
