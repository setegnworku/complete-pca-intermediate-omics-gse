#!/bin/bash
# Rebuild Tables 1-4 from the result files in ../results/, then compare every analysis number of the manuscript with the
# files (check_manuscript_numbers.py). Takes a few seconds; no cluster and no data download needed.
# Usage: bash run_all.sh [path to Zhao et al.'s accuracy_final.omics_gblup_1200.txt]
#        (the optional file is fetched by 01_zhao_data/download_zhao_data.sh into <work>/zhao_published/; without it the
#         two comparisons with Zhao et al.'s published accuracies are reported as SKIPPED)
# Outputs: output/table1.csv ... table4.csv (+ *_unrounded.csv, table4_paired_differences.csv), output/manuscript_check.csv
set -e
ZHAO=()
if [ -n "${1:-}" ]; then ZHAO=(--zhao "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"); fi
cd "$(dirname "$0")"
mkdir -p output
for s in make_table1.R make_table2.R make_table3.R make_table4.R; do echo "== $s"; Rscript $s; done
echo "== check_manuscript_numbers.py"
${PYTHON:-python3} check_manuscript_numbers.py "${ZHAO[@]}" --csv output/manuscript_check.csv
