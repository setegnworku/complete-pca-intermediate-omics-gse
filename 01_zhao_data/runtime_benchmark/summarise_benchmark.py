"""Runtime and peak memory of the NN-MM benchmark (data set 1, five representations; Table 1, runtime column).

Inputs (in results/):
  nngblup_rep1_feat<fs>_pct0.00.txt  one line per run, written by nngblup_features_bench.jl;
                                     elapsed_sec is the JWAS run time (runMCMC), as reported in Table 1
  slurm_timings.txt                  sacct output appended by cleanup_and_time.sh, with the fields
                                     JobID|JobName|State|Elapsed|ElapsedRaw|MaxRSS|NodeList|Start|End
Output: results/benchmark_summary.csv
Usage : python summarise_benchmark.py   (from this folder or from the repository root)
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "..", "results", "01_zhao_data", "runtime_benchmark")
LABEL = {"full": "original", "100": "complete", "95": "95%", "75": "75%", "50": "50%"}
JOB = {"full": "bench_full", "100": "bench_100", "95": "bench_95", "75": "bench_75", "50": "bench_50"}

cols = ["JobID", "JobName", "State", "Elapsed", "ElapsedRaw", "MaxRSS", "NodeList", "Start", "End"]
sacct = pd.read_csv(os.path.join(RES, "slurm_timings.txt"), sep="|", header=None, names=cols, dtype=str)
name_of_job = sacct[sacct.JobName.str.startswith("bench_")].set_index("JobID").JobName.to_dict()
steps = sacct[sacct.JobID.str.endswith(".batch")].copy()
steps["JobName"] = steps.JobID.str.replace(".batch", "", regex=False).map(name_of_job)

rows = []
for fs, label in LABEL.items():
    run = pd.read_csv(os.path.join(RES, f"nngblup_rep1_feat{fs}_pct0.00.txt")).iloc[0]
    step = steps[steps.JobName == JOB[fs]].iloc[0]
    rows.append({
        "representation": label,
        "nodes": int(run.num_features),
        "chain_length": int(run.chain_length),
        "jwas_runtime_min": round(run.elapsed_sec / 60, 1),
        "job_elapsed_min": round(int(step.ElapsedRaw) / 60, 1),
        "peak_memory_gib": round(int(step.MaxRSS.rstrip("K")) / 1024 ** 2, 1),
        "state": step.State,
        "start": step.Start,
    })

out = pd.DataFrame(rows)
out.to_csv(os.path.join(RES, "benchmark_summary.csv"), index=False)
print(out.to_string(index=False))
print("\nAll five jobs started within", (pd.to_datetime(out.start).max() - pd.to_datetime(out.start).min()).seconds,
      "s of each other on", ", ".join(sorted(set(steps.NodeList))))
