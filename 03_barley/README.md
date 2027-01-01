# 03 Barley: Table 3

[← back to the main README](../README.md)

Spring barley data of Guo et al. (2023): 2,430 plots of 562 genotyped lines, 24,018 NMR metabolomic features, five
malting-quality traits (FS filtering speed, EY extract yield, WC wort colour, BG β-glucan, WV wort viscosity). MGBLUPg
(Guo et al.'s masking: the phenotypes and metabolomics of the test year are removed) with the original features, with
complete PCA and with truncated PCA, leave-one-year-out (2014, 2015, 2016), BLUPF90+ 2.63. Variance components are
estimated by REML once on all 2,430 plots and then held fixed in the folds. Q = MM′/24,018 + 0.01I for every representation.

| Step | Script | Output |
|---|---|---|
| 1. Download the Mendeley deposit (https://doi.org/10.17632/s3s4ft92wj.1) into `<datadir>` | — | `Table_S1_Genotypic_data_for_each_line.txt`, `Table_S2_Phenotypic_data_for_malting_quality_traits.txt`, `Table_S3_Metabolomic_data_for_each_plot.txt` |
| 2. Per trait: analysis set, G, GBLUP and corrected phenotypes | `barley_corrected.R prep <trait> <outdir> <datadir> <blupf90>` | `<outdir>/<trait>/result_GBLUP.csv`, `prep.rds` |
| 3. MGBLUPg, original features and complete PCA | `barley_corrected.R scenario <trait> <outdir> <datadir> <blupf90> <full\|pc_complete> g` | `result_MGBLUP_full_g.csv`, `result_MGBLUP_pc_complete_g.csv`, `predictions.csv` |
| 4. Truncated PCA (95, 75, 50% of the variation) | `truncation/barley_p31.R scenario <trait> <outdir> <datadir> <blupf90> <pc95\|pc75\|pc50> g fixed` | `result_MGBLUP_pc<T>_g_fixed.csv` |
| 5. Predicted breeding values, original features vs complete PCA | `check_ebv_full_vs_pca.py <outdir>` | `../results/03_barley/ebv_original_vs_complete_pca.csv` |

Jobs: `../slurm/03_barley/submit_trait.sh <trait> full:g pc_complete:g` (steps 2-3), `run_p31.slurm` (step 4).
The saved per-trait results are in `../results/03_barley/<trait>/`, and Guo et al.'s published values (their Tables 2
and 4) in `../results/03_barley/guo2023_published.csv`. Then build Table 3 with `../05_results/make_table3.R`.

Notes
- The data are not redistributed here. The script rebuilds Guo et al.'s analysis set from the deposit (plots with all
  five traits, genotyped lines, values inside the ranges of Guo et al.'s Table 1).
- Table 3 uses only the scenarios `full`, `pc_complete`, `pc95`, `pc75` and `pc50` with masking `g`, and for the truncated
  PCA only the mode `fixed`. The scripts offer further options that the paper does not use.
- Each scenario starts with REML on all 2,430 plots (the slowest part), then runs three folds. The job scripts request
  4 CPUs, 48 GB and 24 h per job.
