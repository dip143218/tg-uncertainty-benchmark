@echo off
rem Option B step 1: the simulation campaign (100 Flex20 runs, rate 1e-3, seeds 101-200, 2 at a time, about 7 h).
rem Safe to stop (Ctrl+C) and to start again: finished runs are never repeated.
cd /d "%~dp0"
python optionB_campaign.py %*
echo.
echo Campaign finished with exit code %ERRORLEVEL% (0 = all 100 runs ok; 1 = some failed but at least 60 finished; 2 = fewer than 60).
pause
