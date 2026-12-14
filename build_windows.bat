@echo off
REM Build "NV Zeeman Interactive.exe" for Windows with PyInstaller.
REM Requirements: Python 3.10+ from python.org (tick "Add python.exe to PATH").
REM Usage: double-click this file, or run it from a Command Prompt in this folder.
REM Result: dist\NV Zeeman Interactive.exe  (single file, runs without Python)

setlocal
cd /d "%~dp0"

set VENV=%TEMP%\nvzeeman_build_venv
set WORK=%TEMP%\nvzeeman_build_work

if not exist "%VENV%\Scripts\python.exe" (
    py -3 -m venv "%VENV%" 2>nul || python -m venv "%VENV%"
    if errorlevel 1 goto :nopython
    "%VENV%\Scripts\python.exe" -m pip install -q --upgrade pip
    "%VENV%\Scripts\python.exe" -m pip install -q numpy scipy matplotlib pyinstaller
    if errorlevel 1 goto :fail
)

"%VENV%\Scripts\python.exe" -m PyInstaller ^
  --noconfirm --onefile --windowed ^
  --name "NV Zeeman Interactive" ^
  --paths "%~dp0src" ^
  --hidden-import nv_zeeman_simulation ^
  --hidden-import matplotlib.backends.backend_tkagg ^
  --distpath "%~dp0dist" ^
  --workpath "%WORK%" ^
  --specpath "%WORK%" ^
  "%~dp0src\nv_zeeman_interactive.py"
if errorlevel 1 goto :fail

echo.
echo Built: %~dp0dist\NV Zeeman Interactive.exe
pause
exit /b 0

:nopython
echo Python not found. Install it from https://www.python.org/downloads/windows/
echo and tick "Add python.exe to PATH" during setup, then run this again.
pause
exit /b 1

:fail
echo Build failed - see messages above.
pause
exit /b 1
