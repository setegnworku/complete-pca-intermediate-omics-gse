# Slurm job scripts

[← back to the main README](../README.md)

These are the job scripts that ran the analyses, one folder per analysis. Every line that depends on the cluster is
marked:

- the block `---- CLUSTER-SPECIFIC settings ----` at the top (or lines marked `# CLUSTER-SPECIFIC`) sets `WORK` (work
  folder), `JULIA` (Julia 1.6.7), `RS` (Rscript), `BLUPF90` and `BARLEY_DATA`, or the nodes and partitions. Edit it, or
  set these as environment variables;
- `<partition>`, `<node>`, `<node1>`, `<node2>` in `#SBATCH` lines are placeholders for your partition and node names.

The memory requests follow the measured peaks. The NN-MM runs use 4 threads (`--cpus-per-task=4`).

| Folder | Scripts |
|---|---|
| `01_zhao_data/` | `submit_grid.sh` (data sets 1-10), `submit_lanes.sh` (data sets 11-20), `run_nngblup_features.slurm`, `run_zhao20.slurm`; run time in data set 1: `run_bench.slurm` and `cleanup_and_time.sh` |
| `02_simulation_p_gt_n/` | `run_prep.slurm` (simulate and prepare), `run_nnmm.slurm` (one NN-MM run under GNU time), `submit_full.sh`, `submit_more_p.sh` (p = 2,000 original features) |
| `03_barley/` | `submit_trait.sh` and `run_step.slurm` (original features, complete PCA), `run_p31.slurm` (truncated PCA) |
| `04_missing_omics/` | `run_prep_obs.slurm`, `run_prep_obs_all.slurm`, `run_prep_obs_sets.slurm` (data sets 11-20) (PCA of the individuals with omics), `run_missing_obs.slurm` (complete PCA), `run_missing_obs_pr.slurm` (scaled complete PCA); the `_cluster2` copies differ only in the partition |

The original-feature runs with missing omics used `01_zhao_data/run_nngblup_features.slurm` with a mask level
(`<pctstring>`, for example `0.50z`).
