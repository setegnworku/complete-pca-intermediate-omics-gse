# 02 More features than individuals: Table 2

[← back to the main README](../README.md)

Populations simulated with AlphaSimR development version 2.1.0.9023 (commit `96d589f0`) with the design of Christensen et
al. (2021): p = 500, 1,000, 1,500 and 2,000 omics features, 400 training and 100 validation individuals, three
replicates per p. The seed of each population is its replicate number (`seeds.csv`).

| Step | Script | Output |
|---|---|---|
| 1. Simulate one population | `simulate_c3.R <outdir> <seed> <p> 400 100` | `subsample.rds` (md5 per population in `../results/02_simulation_p_gt_n/populations.csv`) |
| 2. NN-MM inputs: original features and complete PCA | `prep_c3.R <subsample.rds> <outdir>` | `<outdir>/full/`, `<outdir>/pca100/`, `vc.csv` |
| 3. NN-MM, 5,000 iterations, under GNU time | `nngblup_c3.jl <datadir> <vc.csv> <label> 5000 <outdir>` | result file, `EBV_NonLinear.txt`, `run.time` |
| 4. Wall time, peak memory, node | `collect_runs.py` | `../results/02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv` |
| 5. Accuracy and correlation with the original-feature predictions | `../05_results/ebv_agreement.py` (p = 2,000: `ebv_agreement_ds11to20_p2000.py`) | `../results/02_simulation_p_gt_n/agreement_per_replicate.csv` |
| Check: regenerate a population from its seed | compare `md5sum subsample.rds` with `populations.csv`; `check_repro.R <new subsample.rds> <other subsample.rds> <out.txt>` compares two populations element by element | printed |

Jobs: `../slurm/02_simulation_p_gt_n/run_prep.slurm` (steps 1-2, prints the md5), `run_nnmm.slurm` (step 3),
`submit_full.sh` (p = 2,000 original features: `submit_more_p.sh`). Replicate 1 was timed with each run alone on one
node; replicates 2 and 3 were run for accuracy. Then build Table 2 with `../05_results/make_table2.R`.

Notes
- Complete PCA: the omics are centred over all 500 individuals and all min(n, p) = 500 columns are kept, i.e. 499
  nonzero PCs plus one zero-variance column (`populations.csv`, columns `nonzero_pcs` and `pca_columns`).
- `nngblup_c3.jl` reads each population's simulated variance components from `vc.csv` (written by `prep_c3.R`) and keeps
  them fixed.
- AlphaSimR 2.1.0.9023 must be installed in a separate library and used for the simulation step only
  (`R_LIBS` in `run_prep.slurm`; see `../environment/software_versions.md`).
