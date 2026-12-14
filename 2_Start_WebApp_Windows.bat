@echo off
chcp 65001 >nul
cd /d "%~dp0"
set "PATH=%USERPROFILE%\.local\bin;%PATH%"

if not exist ".venv\Scripts\python.exe" (
    call 1_Install_Windows.bat
)

echo Starting NP Quad-Axis v4.6 Workstation on http://127.0.0.1:8000 ...
start "" "http://127.0.0.1:8000"
".venv\Scripts\python.exe" webapp_main.py --host 127.0.0.1 --port 8000
