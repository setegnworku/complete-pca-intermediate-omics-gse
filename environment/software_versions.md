# Software versions

[← back to the main README](../README.md)

| Software | Version | Used for |
|---|---|---|
| Julia | 1.6.7 | PCA (`pca_reduce.jl`, `pca_observed.jl`) and NN-MM |
| JWAS | 1.0.0, branch BayesNN (git-tree `fec2c29d`), https://github.com/reworkhow/JWAS.jl | NN-MM (NN-GBLUP with identity activation) |
| Julia packages | as pinned in `Manifest.toml` (CSV 0.8.5, DataFrames 0.22.7, Distributions 0.24.18) | |
| R (cluster) | 4.3.1 (`R_sessionInfo_cluster.txt`) | simulation, NN-MM inputs, barley |
| R (tables) | 4.3.3 (`R_sessionInfo_tables.txt`), base R only | `05_results/make_table*.R` |
| AlphaSimR | development version 2.1.0.9023 (commit `96d589f0`) | Table 2 populations (`02_simulation_p_gt_n/simulate_c3.R`) |
| data.table (R) | 1.14.8 | barley scripts, simulation scripts |
| BLUPF90+ | 2.63, http://nce.ads.uga.edu/wiki/doku.php?id=readme.blupf90plus | barley REML and BLUP (`03_barley/`) |
| Python | 3.13 (numpy 2.4.4, pandas 3.0.2, scipy 1.17.1, matplotlib 3.10.8; `../requirements.txt`) | collectors, checks, `05_results/ebv_agreement.py`, `05_results/check_manuscript_numbers.py` |
| Slurm, GNU time | as installed on the cluster | job scripts in `../slurm/` |

## Notes
- The released AlphaSimR 2.1.0 does not regenerate a population exactly from its seed. The development version
  2.1.0.9023 does, so the Table 2 populations were simulated with it. Install it from the AlphaSimR GitHub repository
  (https://github.com/gaynorr/AlphaSimR) at commit `96d589f0` into a separate library and set `R_LIBS` for the
  simulation step only (see `../slurm/02_simulation_p_gt_n/run_prep.slurm`).
- The JWAS environment (`Project.toml`, `Manifest.toml`) is the one every NN-MM run used. Instantiate it with
  `julia --project=environment -e 'using Pkg; Pkg.instantiate()'`. The download script also copies it to
  `<work>/jwas_experiment/JWASenv16/`, where the Zhao-data scripts expect it.
- NN-MM settings in all runs: 4 threads, JWAS default precision (single), 5,000 iterations, seed 123, no burn-in,
  thinning 1, variance components fixed (`estimate_variance=false`).
