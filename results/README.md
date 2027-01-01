# Result files behind each table and number

[← back to the main README](../README.md)

Small CSV files with one row per run or per data set, written from the saved outputs of the runs (the run outputs
themselves, such as MCMC samples, are not in this repository). The tables are built from them by `../05_results/`.
Licence: CC BY 4.0 (`../LICENSE-results`).

| File | Content | Written by |
|---|---|---|
| `01_zhao_data/nnmm_per_run.csv` | accuracy and b, 20 data sets × 5 representations, 5,000 samples each | `01_zhao_data/compute_dispersion_v2.jl` |
| `01_zhao_data/pcs_per_data_set.csv` | number of PCs (and NN-MM nodes) per data set and representation | `01_zhao_data/pca_reduce.jl` (columns of the PCA files) |
| `01_zhao_data/agreement_per_data_set.csv` | correlation of predictions, each PCA vs original features, validation individuals | `05_results/ebv_agreement.py` |
| `01_zhao_data/diagnostic_effective_sample_size.csv` | effective sample size of the predicted breeding values of five validation individuals (columns 956-960), data set 1 | `01_zhao_data/mcmc_convergence_diagnostics.py` |
| `01_zhao_data/runtime_benchmark/` | run time of 5,000 iterations, data set 1 (five runs started together on one node): result lines, job records, summary | `01_zhao_data/runtime_benchmark/summarise_benchmark.py`, `slurm/01_zhao_data/cleanup_and_time.sh` |
| `02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv` | wall time, peak memory, node and other jobs on the node, per run (3 replicates × 4 p × 2 inputs) | `02_simulation_p_gt_n/collect_runs.py` |
| `02_simulation_p_gt_n/populations.csv` | columns, nonzero PCs, PCA columns and md5 of every simulated population | `slurm/02_simulation_p_gt_n/run_prep.slurm` (md5), `02_simulation_p_gt_n/prep_c3.R` |
| `02_simulation_p_gt_n/agreement_per_replicate.csv` | accuracy, b and correlation of predictions per replicate | `05_results/ebv_agreement.py` (p = 2,000: `ebv_agreement_ds11to20_p2000.py`) |
| `03_barley/<trait>/result_*.csv` | per fold and pooled predictive ability and regression coefficient, per model | `03_barley/barley_corrected.R`, `03_barley/truncation/barley_p31.R` |
| `03_barley/ebv_original_vs_complete_pca.csv` | predicted breeding values with the original features vs complete PCA | `03_barley/check_ebv_full_vs_pca.py` |
| `03_barley/guo2023_published.csv` | Guo et al. (2023) Tables 2 and 4 (published values, for comparison) | typed from the paper |
| `04_missing_omics/nnmm_per_data_set.csv` | accuracy and b of the validation individuals per data set and representation, 10-70% missing, 20 data sets | collectors in `04_missing_omics/` and `01_zhao_data/compute_dispersion_v2.jl` |
| `04_missing_omics/agreement_per_data_set.csv` | correlation of predictions, complete PCA (scaled and unscaled) vs original features | `05_results/ebv_agreement.py` (data sets 11-20: `ebv_agreement_ds11to20_p2000.py`) |
| `04_missing_omics/masked_individuals_and_pcs.csv` | masked individuals, nonzero PCs and scale factor per run | `04_missing_omics/pca_observed.jl` and the collectors |

Notes
- The per-run tables of the collectors were joined into these files by selecting and renaming columns. Every accuracy
  and b of an NN-MM run was also recomputed from its EBV file by `05_results/ebv_agreement.py` or
  `ebv_agreement_ds11to20_p2000.py` and agreed to 1e-6.
- Node names in the run tables (for example `compute05`) are generic cluster node names. They are kept because they show
  which runs shared a node.
