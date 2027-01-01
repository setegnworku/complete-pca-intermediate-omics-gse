# Complete principal component analysis preserves genomic prediction in linear models with intermediate omics features

Code and results for the paper

> Alemu SW. Complete principal component analysis preserves genomic prediction in linear models with intermediate
> omics features. Submitted to *Genetics Selection Evolution*.

Author: Setegn Worku Alemu, International Livestock Research Institute (ILRI), Nairobi, Kenya. How to cite: `CITATION.cff`.

**Summary.** Under a linear model in which all omics features share a common genomic shrinkage, replacing the features
by all their nonzero principal components (complete PCA) gives the same predicted breeding values as the original
features. At most n − 1 principal components are needed for n individuals, so the cost of fitting each omics feature
explicitly, as in the neural-network mixed model (NN-MM), depends on the number of individuals and not on the number of
features. When omics records are missing for some individuals, multiplying the variances of the principal components by
p/r (features over principal components) removes the over-dispersion of the predictions.

## Quick check (seconds, no cluster, no data download)

```bash
bash 05_results/run_all.sh [<work>/zhao_published/accuracy_final.omics_gblup_1200.txt]
```

This rebuilds Tables 1-4 from the result files in `results/` and then compares every analysis number in the manuscript
(tables, legends and text) with the files, printing PASS or FAIL for each (`05_results/check_manuscript_numbers.py`;
report in `05_results/output/manuscript_check.csv`). The optional file is Zhao et al.'s published accuracies, fetched by
`01_zhao_data/download_zhao_data.sh`; without it the two comparisons with their values are reported as SKIPPED.
It needs R (base R only) and Python 3 with pandas.

## Where each result comes from

| Manuscript item | Folder and scripts | Output file | How to run |
|---|---|---|---|
| Table 1: original features, complete and truncated PCA (20 data sets of Zhao et al.) | `01_zhao_data/`: `pca_reduce.jl`, `nngblup_features.jl`, `compute_dispersion_v2.jl`; correlations `05_results/ebv_agreement.py` | `results/01_zhao_data/nnmm_per_run.csv`, `pcs_per_data_set.csv`, `agreement_per_data_set.csv` → `05_results/output/table1.csv` | `01_zhao_data/README.md`; jobs in `slurm/01_zhao_data/`; then `Rscript 05_results/make_table1.R` |
| Text: reproduction of Zhao et al., effective sample sizes, run time in data set 1 | `01_zhao_data/compare_with_zhao.py`, `mcmc_convergence_diagnostics.py`, `runtime_benchmark/` | `results/01_zhao_data/diagnostic_effective_sample_size.csv`, `runtime_benchmark/benchmark_summary.csv` | `01_zhao_data/README.md` |
| Table 2: more features than individuals (p = 500 to 2,000; n = 500) | `02_simulation_p_gt_n/`: `simulate_c3.R`, `prep_c3.R`, `nngblup_c3.jl`, `collect_runs.py`; seeds in `seeds.csv` | `results/02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv`, `agreement_per_replicate.csv`, `populations.csv` → `05_results/output/table2.csv` | `02_simulation_p_gt_n/README.md`; jobs in `slurm/02_simulation_p_gt_n/`; then `Rscript 05_results/make_table2.R` |
| Table 3: barley, five malting-quality traits | `03_barley/`: `barley_corrected.R`, `truncation/barley_p31.R`, `check_ebv_full_vs_pca.py` | `results/03_barley/<trait>/result_*.csv`, `ebv_original_vs_complete_pca.csv` → `05_results/output/table3.csv` | `03_barley/README.md`; jobs in `slurm/03_barley/`; then `Rscript 05_results/make_table3.R` |
| Table 4: missing omics records (10-70%, 20 data sets) | `04_missing_omics/`: `pca_observed.jl`, `nngblup_features_pr.jl`, collectors | `results/04_missing_omics/nnmm_per_data_set.csv`, `agreement_per_data_set.csv`, `masked_individuals_and_pcs.csv` → `05_results/output/table4.csv` | `04_missing_omics/README.md`; jobs in `slurm/04_missing_omics/`; then `Rscript 05_results/make_table4.R` |
| Key numbers in the text (ratios, ranges, "in all 20 data sets", legends) | `05_results/check_manuscript_numbers.py` | `05_results/output/manuscript_check.csv` | `bash 05_results/run_all.sh` |

Each folder has a README with the steps, commands and outputs; `results/README.md` describes every result file.

## Data (not redistributed here)

- **Simulated data of Christensen et al. (2021), as published by Zhao, Zeng and Cheng (2022).** The 20 data sets, Zhao
  et al.'s masks of missing omics and their published accuracies are downloaded from https://github.com/zhaotianjing/NN-MM
  (folder `Part1_NNLMM_vs_singlestep/`) by `bash 01_zhao_data/download_zhao_data.sh [<work>]`, which also sets up the work
  folder used by the Julia scripts.
- **Spring barley data of Guo et al. (2023)** (Mendeley Data, https://doi.org/10.17632/s3s4ft92wj.1):
  1. open the DOI and download the files of the deposit;
  2. put `Table_S1_Genotypic_data_for_each_line.txt`, `Table_S2_Phenotypic_data_for_malting_quality_traits.txt` and
     `Table_S3_Metabolomic_data_for_each_plot.txt` in one folder, `<datadir>`;
  3. run `03_barley/barley_corrected.R` with that folder (see `03_barley/README.md`). The script rebuilds the analysis set
     of Guo et al. (2,430 plots of 562 lines).
- **Simulated populations of Table 2** are not stored; they are regenerated from their seeds. `02_simulation_p_gt_n/seeds.csv`
  gives the seed of each population (seed = replicate number, 1 to 3, for every p). `simulate_c3.R` with AlphaSimR
  2.1.0.9023 reproduces a population exactly from its seed; compare the md5 of the new `subsample.rds` with
  `subsample_md5` in `results/02_simulation_p_gt_n/populations.csv` (printed by `slurm/02_simulation_p_gt_n/run_prep.slurm`),
  and use `02_simulation_p_gt_n/check_repro.R` to compare two populations element by element.

## Software

- Julia 1.6.7 and JWAS 1.0.0 (BayesNN branch), with the environment pinned in `environment/Project.toml` and
  `environment/Manifest.toml` (instantiate with `julia --project=environment -e 'using Pkg; Pkg.instantiate()'`).
- AlphaSimR development version 2.1.0.9023, commit `96d589f0` of https://github.com/gaynorr/AlphaSimR (Table 2 populations).
- R 4.3.1 on the cluster (simulation, NN-MM inputs, barley; `environment/R_sessionInfo_cluster.txt`) and R 4.3.3 for the
  tables (base R only; `environment/R_sessionInfo_tables.txt`); data.table 1.14.8.
- BLUPF90+ 2.63 (barley).
- Python 3.13 with numpy, pandas, scipy and matplotlib (`requirements.txt`).

Details: `environment/software_versions.md`.

## Computing

The NN-MM runs need a compute cluster: the original-feature run with p = 2,000 features took about 23 h and 151 GiB of
memory (Table 2), so all NN-MM runs were made on a SLURM cluster with 4 threads per run. The job scripts are in `slurm/`;
the lines that depend on the cluster (work folder, partitions, nodes, paths to Julia, R and BLUPF90+) are marked
`CLUSTER-SPECIFIC`. The PCA, the summaries and the table scripts run on a laptop.

## Repository layout

```
01_zhao_data/           Table 1 and the Zhao-data numbers in the text (+ data download)
02_simulation_p_gt_n/   Table 2 (simulation from seeds, NN-MM inputs, runs)
03_barley/              Table 3
04_missing_omics/       Table 4
05_results/             table scripts, manuscript check, rebuilt tables (output/)
results/                result files behind every table and number
environment/            Julia environment, R session information, software versions
slurm/                  job scripts that ran the analyses (cluster-specific lines marked)
```

## Licence

Code: MIT (`LICENSE`). Result files in `results/` and `05_results/output/`: CC BY 4.0 (`LICENSE-results`).
