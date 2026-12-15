@echo off
rem Option B in one command: campaign, then analysis, then collection of the files to send back.
cd /d "%~dp0"
python optionB_campaign.py --dry-run || goto :fail
python optionB_campaign.py
if %ERRORLEVEL% GEQ 2 goto :fail
python optionB_analyze.py || goto :fail
call 3_COLLECT_OUTPUTS.cmd
goto :eof
:fail
echo Stopped: see the messages above and optionB_data\campaign_log.txt
pause
