@echo off
cd /d "%~dp0"
".venv\Scripts\python.exe" app.py --stop %*
if errorlevel 1 echo No running ASTRA instance could be stopped.
