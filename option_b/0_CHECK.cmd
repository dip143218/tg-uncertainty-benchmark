@echo off
rem Option B step 0: checks only. Starts no simulation, writes nothing.
cd /d "%~dp0"
python optionB_campaign.py --dry-run
echo.
echo Exit code %ERRORLEVEL% (0 = ready to start).
pause
