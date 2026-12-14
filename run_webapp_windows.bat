@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo [NP Dual-Axis Synergy] Starting Integrated Web Portal on http://127.0.0.1:8000 ...
if not exist ".venv\Scripts\python.exe" (
    echo Virtual environment not found. Running uv sync --python 3.12 ...
    uv sync --python 3.12
)
start "" "http://127.0.0.1:8000"
".venv\Scripts\python.exe" webapp_main.py --host 127.0.0.1 --port 8000
pause
