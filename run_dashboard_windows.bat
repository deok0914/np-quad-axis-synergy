@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo [NP Dual-Axis Synergy] Starting 6-Tab Streamlit Scientific Dashboard on http://127.0.0.1:8501 ...
if not exist ".venv\Scripts\streamlit.exe" (
    uv sync --python 3.12
)
".venv\Scripts\streamlit.exe" run synergy_dashboard.py --server.port 8501
pause
