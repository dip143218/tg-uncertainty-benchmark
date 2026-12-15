@echo off
rem Option B step 2: the frozen analysis (about 0.5 to 1.5 h). Run only after step 1 has written optionB_data\FINALIZED.txt.
cd /d "%~dp0"
python optionB_analyze.py --timing
python optionB_analyze.py %*
echo.
echo Analysis finished with exit code %ERRORLEVEL%.
pause
