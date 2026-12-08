@echo off
setlocal
cd /d "%~dp0\.."
set "PYW=%LOCALAPPDATA%\Programs\Python\Python312\pythonw.exe"
if exist "%PYW%" (
  start "" "%PYW%" "%~dp0ssh_health_probe.py" --gui
  exit /b 0
)
where pythonw >nul 2>&1
if %errorlevel%==0 (
  start "" pythonw "%~dp0ssh_health_probe.py" --gui
  exit /b 0
)
python "%~dp0ssh_health_probe.py" --gui
if errorlevel 1 pause
