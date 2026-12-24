@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo [NP Quad-Axis v5.2] Stopping any previous server instance and starting on http://127.0.0.1:8000 ...
if not exist ".venv\Scripts\python.exe" (
    echo Virtual environment not found. Running uv sync --python 3.12 ...
    uv sync --python 3.12
)
powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='python.exe' AND CommandLine LIKE '%%webapp_main.py%%'\" | ForEach-Object { Stop-Process -Id $_.ProcessId -Force -ErrorAction SilentlyContinue }" >nul 2>&1
start "" "http://127.0.0.1:8000"
".venv\Scripts\python.exe" webapp_main.py --host 127.0.0.1 --port 8000 --reload
pause
