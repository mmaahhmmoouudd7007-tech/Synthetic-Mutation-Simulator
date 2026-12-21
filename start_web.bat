@echo off
cd /d "%~dp0"
where py >nul 2>nul && (py -m mutsim web) || (python -m mutsim web)
pause
