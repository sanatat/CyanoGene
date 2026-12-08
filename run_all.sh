#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python cyanogene_phase1.py 2>&1 | tee phase1.log
Rscript cyanogene_phase2.R 2>&1 | tee phase2.log
python cyanogene_phase3_v2.py 2>&1 | tee phase3_v2.log
python cyanogene_phase4.py 2>&1 | tee phase4.log
python cyanogene_phase5.py 2>&1 | tee phase5.log
python cyanogene_phase6.py 2>&1 | tee phase6.log
python cyanogene_phase7.py --locus-column Annotation --score-column prob_ensemble_with_position 2>&1 | tee phase7.log
python cyanogene_phase7.py --fox-csv cyanogene_phase7_results/FOX_unknown_app_table_cleaned.csv --locus-column Annotation --score-column prob_ensemble_mean_no_position --output cyanogene_phase7_no_position_results 2>&1 | tee phase7_no_position.log
