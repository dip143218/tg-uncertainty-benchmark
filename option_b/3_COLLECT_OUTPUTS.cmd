@echo off
rem Option B step 3: collects the small output files (no raw run folders) into OptionB_RETURN.zip.
cd /d "%~dp0"
if exist OptionB_RETURN rmdir /s /q OptionB_RETURN
mkdir OptionB_RETURN
copy optionB_data\*.txt OptionB_RETURN\ >nul
copy optionB_data\*.csv OptionB_RETURN\ >nul
xcopy optionB_out OptionB_RETURN\optionB_out\ /e /i /y >nul
if exist optionB_out_noflagged xcopy optionB_out_noflagged OptionB_RETURN\optionB_out_noflagged\ /e /i /y >nul
python -c "import optionB_design as D,sys; print('frozen files ok' if not D.check_frozen() else 'FROZEN FILES CHANGED')" > OptionB_RETURN\frozen_check.txt
powershell -NoProfile -Command "Compress-Archive -Path OptionB_RETURN\* -DestinationPath OptionB_RETURN.zip -Force"
echo.
echo Send this file back: %~dp0OptionB_RETURN.zip
pause
