@echo off
setlocal EnableExtensions DisableDelayedExpansion
chcp 65001 >nul
set PYTHONUTF8=1
set "TARGET=%~1"
if not defined TARGET set /p "TARGET=Paste the full results folder path: "
set "TARGET=%TARGET:"=%"
if not defined TARGET goto fail
if exist "%~dp0.venv\Scripts\python.exe" (
  "%~dp0.venv\Scripts\python.exe" "%~dp0run.py" slices "%TARGET%"
) else (
  python "%~dp0run.py" slices "%TARGET%"
)
if errorlevel 1 goto fail
echo Done. Open the results folder.
pause
exit /b 0
:fail
echo Export failed or incomplete. See the messages and export logs.
pause
exit /b 1
