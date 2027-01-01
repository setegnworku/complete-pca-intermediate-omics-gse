# 05 Tables and the manuscript check

[← back to the main README](../README.md)

These scripts need only the result files in `../results/` (no data download, no cluster).

```bash
bash run_all.sh [<work>/zhao_published/accuracy_final.omics_gblup_1200.txt]
```

| Script | Manuscript item | Inputs (`../results/`) | Output (`output/`) |
|---|---|---|---|
| `make_table1.R` | Table 1 (paired differences, paired t-tests over 20 data sets) | `01_zhao_data/nnmm_per_run.csv`, `pcs_per_data_set.csv`, `agreement_per_data_set.csv` | `table1.csv`, `table1_unrounded.csv` |
| `make_table2.R` | Table 2 | `02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv`, `agreement_per_replicate.csv` | `table2.csv`, `table2_unrounded.csv` |
| `make_table3.R` | Table 3 | `03_barley/<trait>/result_*.csv`, `guo2023_published.csv`, `ebv_original_vs_complete_pca.csv` | `table3.csv`, `table3_unrounded.csv` |
| `make_table4.R` | Table 4 | `04_missing_omics/nnmm_per_data_set.csv`, `agreement_per_data_set.csv`, `masked_individuals_and_pcs.csv` | `table4.csv`, `table4_paired_differences.csv` |
| `check_manuscript_numbers.py` | every analysis number in the manuscript: all cells of Tables 1-4, the legends, and the numbers in the Abstract, Methods, Results and Discussion | the files above and the outputs of the four table scripts | printed; `manuscript_check.csv` with `run_all.sh` |
| `ebv_agreement.py` | the correlations with the original features in Tables 1, 2 and 4 (and the accuracies of Table 2) | EBV files of the NN-MM runs (not distributed; paths in its CONFIG block) | the `agreement_*.csv` files in `../results/` |
| `ebv_agreement_ds11to20_p2000.py` | the same for data sets 11-20 (Table 4) and p = 2,000 (Table 2) | as above, plus the packages of `../04_missing_omics/pack_runs.sh` | the data set 11-20 and p = 2,000 rows of those files |

- The table scripts print any printed value that differs from the manuscript and then "X of N values matched".
- `check_manuscript_numbers.py` prints, for each number, where it is in the manuscript, the value as printed, the value in
  the file (rounded to the digits reported, or the quantity behind a worded statement such as "more than tripled" or
  "in all 20 data sets") and PASS or FAIL. Numbers taken from the literature are not checked.
- `common.R` holds the shared helpers of the R scripts (paired differences with SE and paired t-test, rounding, the
  comparison with the manuscript). The R scripts use base R only; the check needs Python 3 with pandas.
