# 04 Missing omics: Table 4

[← back to the main README](../README.md)

The 20 data sets of Zhao et al. (data sets 1-10 first, then data sets 11-20 with the same scripts and settings). Zhao et
al.'s mask k, applied to data set k, removes the omics of 10, 30, 50 or 70% of the training individuals (95, 286, 477 or
668 individuals). The validation individuals keep their omics. Three representations, with the same NN-MM settings as in
Table 1:

| Representation | How | NN-MM script |
|---|---|---|
| Original features | the 1,200 features; the masked omics are sampled by JWAS | `../01_zhao_data/nngblup_features.jl <k> full 5000 <pct>` |
| Complete PCA | PCA of the individuals with omics (959, 768, 577, 386 PCs); the masked PC scores are sampled by JWAS | `../01_zhao_data/nngblup_features.jl <k> obs<pct> 5000 <pct>` |
| Complete PCA, scaled (50% and 70%) | as above, with the genetic and residual variances of every PC multiplied by p/r (2.08 at 50%, 3.11 at 70%) | `nngblup_features_pr.jl <k> obs<pct> 5000 <pct>` |

`<pct>` is `0.10z`, `0.30z`, `0.50z` or `0.70z`; the masks are `<work>/jwas_experiment/masks/missingIndex.rep<k>.pct<pct>.txt`
(fetched by `../01_zhao_data/download_zhao_data.sh`).

| Step | Script | Output |
|---|---|---|
| 1. PCA of the individuals with omics | `pca_observed.jl <work> <k> <pct> [<pct> ...]` (jobs: `../slurm/04_missing_omics/run_prep_obs*.slurm`) | `data<k>/pca/obs<pct>/` |
| 2. NN-MM runs (table above) | jobs: `../slurm/04_missing_omics/` and `../slurm/01_zhao_data/run_nngblup_features.slurm` | `mcmc_rep<k>_feat<fs>_pct<pct>/` |
| 3. Accuracy and b per run, data sets 1-10 | `collect_obs.py`, `collect_pr.py` (complete PCA); `../01_zhao_data/compute_dispersion_v2.jl` (original features); at 50% also `compare_three_arms.py` | per-run tables |
| 4. Accuracy and b per run, data sets 11-20: copy the EBV and result files of the finished runs (read only), then collect with checks | `pack_runs.sh` (on each cluster), then `collect_ds11to20.py` | `ds11to20_per_data_set.csv` |
| 5. Correlation with the original-feature predictions | `../05_results/ebv_agreement.py` (data sets 11-20: `ebv_agreement_ds11to20_p2000.py`) | `../results/04_missing_omics/agreement_per_data_set.csv` |

Accuracy and b of the validation individuals per data set and representation are in
`../results/04_missing_omics/nnmm_per_data_set.csv`, and the numbers of masked individuals, PCs and scale factors in
`masked_individuals_and_pcs.csv`. Then build Table 4 and the paired differences over the 20 data sets with
`../05_results/make_table4.R`.
