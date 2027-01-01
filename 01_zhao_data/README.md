# 01 Zhao et al. data: Table 1 and the numbers in the text

[← back to the main README](../README.md)

The 20 simulated data sets of Christensen et al. (2021), as published by Zhao et al. (2022) (1,055 individuals, 1,200
omics features; individuals 956-1055 are the validation individuals). NN-MM with the original features, complete PCA
and PCA truncated at 95, 75 and 50% of the omics variation.

| Step | Script | Output |
|---|---|---|
| 1. Download data, masks and Zhao et al.'s accuracies; set up the work folder | `download_zhao_data.sh [work]` | `<work>/pca_experiment/data/data<k>/`, `<work>/jwas_experiment/`, `<work>/zhao_published/` |
| 2. PCA per data set (centred, not scaled, all 1,055 individuals) | `pca_reduce.jl <k>` | `data<k>/full/`, `data<k>/pca/{100,95,75,50}/` (the script also writes 25%, not used) |
| 3. NN-MM, 5,000 iterations | `nngblup_features.jl <k> <full\|100\|95\|75\|50> 5000` (jobs: `../slurm/01_zhao_data/`) | `jwas_experiment/results/mcmc_rep<k>_feat<fs>_pct0.00/`, `nngblup_rep<k>_feat<fs>_pct0.00.txt` |
| 4. Accuracy and b from the full MCMC traces | `compute_dispersion_v2.jl > dispersion_results.csv` | accuracy and b per run: `../results/01_zhao_data/nnmm_per_run.csv` |
| 5. Correlation with the original-feature predictions | `../05_results/ebv_agreement.py` | `../results/01_zhao_data/agreement_per_data_set.csv` |
| 6. Effective sample size (data set 1; five validation individuals, columns 956-960) | `mcmc_convergence_diagnostics.py` (set `WORK`) | `../results/01_zhao_data/diagnostic_effective_sample_size.csv` |
| 7. Comparison with Zhao et al.'s published accuracies | `compare_with_zhao.py <accuracy_final.omics_gblup_1200.txt>` | printed |
| 8. Run time of 5,000 iterations, data set 1 (five runs started together on one node) | `runtime_benchmark/nngblup_features_bench.jl` (jobs: `../slurm/01_zhao_data/run_bench.slurm`, `cleanup_and_time.sh`), then `runtime_benchmark/summarise_benchmark.py` | `../results/01_zhao_data/runtime_benchmark/` |

Then build Table 1 with `../05_results/make_table1.R`; the text numbers are checked by
`../05_results/check_manuscript_numbers.py`.

Notes
- The Julia scripts sit in `<work>/jwas_experiment/scripts/` (the download script copies them there) and find the data
  from that location. Run them with `julia --project=<work>/jwas_experiment/JWASenv16`.
- Numbers of PCs per data set and representation: `../results/01_zhao_data/pcs_per_data_set.csv`. Complete PCA has 1,054
  nonzero PCs and was run with 1,055 nodes, including one zero-variance column.
- The variance components are fixed at the simulated values (`estimateVariance=false`, `estimate_variance=false`).
- `mcmc_convergence_diagnostics.py` also writes a burn-in table and trace plots, which are not used in the paper.
