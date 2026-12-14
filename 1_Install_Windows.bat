@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo ============================================================================
echo  [NP Quad-Axis v4.6] Windows 1-Click Auto-Installer for KMD ^& Researchers
echo ============================================================================

where uv >nul 2>nul
if %ERRORLEVEL% NEQ 0 (
    echo [1/3] Installing Astral uv Python manager...
    powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
    set "PATH=%USERPROFILE%\.local\bin;%PATH%"
) else (
    echo [1/3] Found Astral uv.
)

echo [2/3] Creating isolated Python 3.12 virtual environment ^& installing packages...
uv sync --python 3.12

echo [3/3] Initializing 359-formula DuckDB pharmacopoeia ^& running smoke check...
uv run python np_duckdb_resolver.py --demo
if not exist "reports\SH068_Oryeong_San_SH\synergy_comparison_metrics.json" (
    uv run python generate_synergy_report.py --demo
)

echo.
echo ============================================================================
echo  Installation Complete! Double-click "2_Start_WebApp_Windows.bat" anytime.
echo ============================================================================
pause
