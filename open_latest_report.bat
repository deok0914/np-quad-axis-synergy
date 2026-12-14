@echo off
chcp 65001 >nul
cd /d "%~dp0"
if exist "reports\Scutellaria_Coptis_Colitis\synergy_report.html" (
    start "" "reports\Scutellaria_Coptis_Colitis\synergy_report.html"
) else (
    echo Generating demo report first...
    ".venv\Scripts\python.exe" generate_synergy_report.py --demo
    start "" "reports\Scutellaria_Coptis_Colitis\synergy_report.html"
)
