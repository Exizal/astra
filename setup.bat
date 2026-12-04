@echo off
cd /d "%~dp0"
py -3.13 -c "import sys" >nul 2>&1
if not errorlevel 1 goto install
where winget >nul 2>&1
if errorlevel 1 goto missing
winget install --id Python.Python.3.13 --exact --scope user
if errorlevel 1 goto missing
:install
py -3.13 install.py
if errorlevel 1 goto failed
exit /b 0
:missing
echo Install 64-bit Python 3.13 from python.org, then reopen setup.bat.
:failed
echo Setup did not finish. Check your connection and the message above.
pause
exit /b 1
