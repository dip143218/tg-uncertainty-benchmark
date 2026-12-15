# Option B package: Flex20 bootstrap-calibration campaign

Everything is in this one folder. Nothing outside it is read or changed. Python 3.8+ with numpy, scipy and pandas, and LAMMPS (`lmp`) on the PATH, are needed (the same as for the earlier Flex20 runs).

## Where to put it
Copy the whole folder to a path outside OneDrive, e.g. `C:\TgOptionB\OptionB_Flex20_Calibration` (OneDrive sync of thousands of small files slows the runs). Keep the laptop plugged in; the campaign blocks automatic sleep but closing the lid sleeps the laptop.

## Commands (Windows CMD)
```
cd /d C:\TgOptionB\OptionB_Flex20_Calibration
python optionB_campaign.py --dry-run
python optionB_campaign.py --max-runs 2
python optionB_campaign.py
python optionB_analyze.py --timing
python optionB_analyze.py
3_COLLECT_OUTPUTS.cmd
```
1. `--dry-run` checks Python, numpy, the five frozen files, LAMMPS, disk and seeds, and starts nothing. Expect all lines OK.
2. `--max-runs 2` (optional, about 8 min) runs two seeds only, to see that LAMMPS works. These two runs are real and are kept; the campaign later skips them.
3. `python optionB_campaign.py` is the campaign (about 7 h). Stop with Ctrl+C at any time and start the same command again: finished runs are never repeated.
4. `--timing` prints the measured fit speed and the expected analysis time.
5. `python optionB_analyze.py` is the frozen analysis. It refuses to run if a frozen file changed or FINALIZED.txt is missing.
6. `3_COLLECT_OUTPUTS.cmd` makes `OptionB_RETURN.zip`.

One-command version: `RUN_ALL.cmd` (dry run, campaign, analysis, collection). The numbered `.cmd` files do the same steps one by one.

If the campaign ends with exit code 1 (some runs failed, at least 60 finished) it still finalizes; start it once more to retry failed seeds. If a flagged run exists, also run `python optionB_analyze.py --exclude-flagged`.

## Do not
Do not edit any `.py` or `in.kg_cool` file, change seeds, or delete run folders while the campaign runs. Do not run two campaigns at once (a lock file prevents it). The analysis is designed to be run once; re-running it gives identical numbers (fixed seeds).

## What to send back
`OptionB_RETURN.zip` (small; it holds campaign_log.txt, run_times.csv, run_checks_optionB.csv, flagged_runs.txt, structure_screen_optionB.txt, environment_record.txt, FINALIZED.txt, all_curves_optionB.csv, and the optionB_out folder with coverage_summary.csv, subset_results_primary.csv, subset_results_fixed.csv, toy_reference.csv, decision.txt, OptionB_Results_Summary.txt, analysis_environment.txt). Also tell me anything unusual you saw on the screen. Do not send the run folders.

## Files
- `optionB_design.py` frozen constants; `optionB_campaign.py` simulation driver; `optionB_analyze.py` frozen analysis.
- `OptionB_Design_FROZEN.md` the design, rules and hashes.
- Frozen copies of the existing programs: `in.kg_cool`, `kg_run.py`, `kg_rate_analysis.py`, `kg_structure_check.py`, `tg_benchmark.py`.
