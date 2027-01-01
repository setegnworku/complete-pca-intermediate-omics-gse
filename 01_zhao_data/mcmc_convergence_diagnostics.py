"""
MCMC convergence diagnostics for the NN-GBLUP simulation study, comparing mixing behavior
across feature representations (full 1200 raw features vs PCA-100/95/75/50%) for one
replicate at 0% missing, to check whether fixing the variance components at known/simulated
values (rather than estimating them) produces fast, well-behaved convergence, and whether
PCA's orthogonal components mix faster than the correlated raw features.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FEATURESETS = ["full", "100", "95", "75", "50"]
REP = 1
BASE = os.path.join(os.environ.get("WORK", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "work")),
                    "jwas_experiment", "results")   # NN-MM output folders of data set 1
TEST_COLS = [956, 957, 958, 959, 960]  # a handful of individual test animals (1-based column labels)

results = {}
for fs in FEATURESETS:
    path = f"{BASE}/mcmc_rep{REP}_feat{fs}_pct0.00/MCMC_samples_EBV_NonLinear.txt"
    print(f"reading {fs} ...", flush=True)
    df = pd.read_csv(path)
    df.columns = [str(c) for c in df.columns]
    n_iter = len(df)
    pop_mean_trace = df.mean(axis=1).values  # overall population-mean EBV per iteration
    indiv_traces = {c: df[c].values for c in map(str, TEST_COLS)}
    results[fs] = {"n_iter": n_iter, "pop_mean_trace": pop_mean_trace, "indiv_traces": indiv_traces}
    print(f"  {fs}: n_iter={n_iter}", flush=True)


def autocorr(x, max_lag=100):
    x = x - x.mean()
    n = len(x)
    var = np.dot(x, x) / n
    acf = np.array([np.dot(x[:n - k], x[k:]) / ((n - k) * var) for k in range(max_lag + 1)])
    return acf


def ess(x, max_lag=200):
    acf = autocorr(x, max_lag)
    # sum until autocorrelation drops below ~0.05 (or goes negative), standard practical cutoff
    s = 1.0
    for k in range(1, len(acf)):
        if acf[k] < 0.05:
            break
        s += 2 * acf[k]
    return len(x) / s, acf


# ---- Diagnostic 1: how much would the posterior mean change under different burn-in choices? ----
print("\n=== Sensitivity of posterior mean to burn-in choice (population-mean trace) ===")
burnin_rows = []
for fs in FEATURESETS:
    trace = results[fs]["pop_mean_trace"]
    n = len(trace)
    full_mean = trace.mean()
    row = {"featureset": fs, "n_iter": n, "mean_all_samples": full_mean}
    for pct in [0.10, 0.20, 0.50]:
        k = int(n * pct)
        mean_after_burnin = trace[k:].mean()
        row[f"mean_after_{int(pct*100)}pct_burnin"] = mean_after_burnin
        row[f"abs_diff_{int(pct*100)}pct"] = abs(mean_after_burnin - full_mean)
    burnin_rows.append(row)
burnin_df = pd.DataFrame(burnin_rows)
burnin_df.to_csv("diagnostic_burnin_sensitivity.csv", index=False)
print(burnin_df.to_string(index=False))

# ---- Diagnostic 2: effective sample size per featureset (averaged over 5 test individuals) ----
print("\n=== Effective sample size (5 test individuals, mean +/- range) ===")
ess_rows = []
for fs in FEATURESETS:
    ess_vals = []
    for col, trace in results[fs]["indiv_traces"].items():
        e, _ = ess(trace)
        ess_vals.append(e)
    ess_rows.append({"featureset": fs, "n_iter": results[fs]["n_iter"],
                      "mean_ess": np.mean(ess_vals), "min_ess": np.min(ess_vals), "max_ess": np.max(ess_vals),
                      "ess_pct_of_chain": np.mean(ess_vals) / results[fs]["n_iter"] * 100})
ess_df = pd.DataFrame(ess_rows)
ess_df.to_csv("diagnostic_effective_sample_size.csv", index=False)
print(ess_df.to_string(index=False))

# ---- Figure: trace + running mean for one individual, all featuresets ----
fig, axes = plt.subplots(len(FEATURESETS), 2, figsize=(13, 3 * len(FEATURESETS)))
example_col = str(TEST_COLS[0])
for i, fs in enumerate(FEATURESETS):
    trace = results[fs]["indiv_traces"][example_col]
    running_mean = np.cumsum(trace) / np.arange(1, len(trace) + 1)
    axes[i, 0].plot(trace, linewidth=0.3, color="steelblue")
    axes[i, 0].set_ylabel(f"{fs}\nEBV (animal {example_col})", fontsize=9)
    axes[i, 0].set_title("Raw trace" if i == 0 else "", fontsize=10)

    axes[i, 1].plot(running_mean, color="darkorange", linewidth=1)
    axes[i, 1].axhline(running_mean[-1], color="grey", linestyle="--", linewidth=0.8)
    axes[i, 1].set_title("Running (cumulative) mean" if i == 0 else "", fontsize=10)
    if i == len(FEATURESETS) - 1:
        axes[i, 0].set_xlabel("MCMC iteration")
        axes[i, 1].set_xlabel("MCMC iteration")
plt.tight_layout()
plt.savefig("diagnostic_trace_plots.png", dpi=200, bbox_inches="tight")
print("\nSaved diagnostic_trace_plots.png, diagnostic_burnin_sensitivity.csv, diagnostic_effective_sample_size.csv")
print("DIAGNOSTICS_DONE")
