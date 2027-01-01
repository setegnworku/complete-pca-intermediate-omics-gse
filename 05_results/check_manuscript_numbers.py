"""Check every analysis number of the manuscript against the saved output files.

Reads only files in this repository: results/**.csv and 05_results/output/*.csv (written by 05_results/make_table*.R, so
run those first, or use run_all.sh). For each item it prints where the number is in the manuscript, the value as printed,
the value in the file (rounded to the digits the manuscript reports, or the quantity behind a worded statement such as
"more than tripled" or "in all 20 data sets"), and PASS or FAIL. Numbers taken from the literature are not checked.
The manuscript values are written below as printed in the submitted version.

Usage: python check_manuscript_numbers.py [--repo DIR] [--zhao accuracy_final.omics_gblup_1200.txt] [--csv OUT.csv]
  --zhao  Zhao et al.'s published accuracies (fetched by 01_zhao_data/download_zhao_data.sh into <work>/zhao_published/);
          without it the two comparisons with the published values are reported as SKIPPED.
  --csv   also write the report to a CSV file.
Needs Python 3 with pandas. Exit status 1 if any item fails.
"""
import argparse
import os
import sys

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--repo", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ap.add_argument("--zhao", default=None)
ap.add_argument("--csv", default=None)
a = ap.parse_args()
R = os.path.join(a.repo, "results")
O = os.path.join(a.repo, "05_results", "output")
rd = lambda *p, **k: pd.read_csv(os.path.join(*p), **k)

ROWS = []


def chk(where, item, printed, got, ok, files, script):
    ROWS.append(dict(where=where, item=item, manuscript=printed, file_value=got,
                     result="PASS" if ok else "FAIL", files=files, script=script))


def same(where, item, printed, got, files, script):
    """PASS if the file value, formatted with the manuscript's digits, equals the printed string."""
    n = lambda s: str(s).replace("\u2212", "-").strip()
    chk(where, item, printed, got, n(printed) == n(got), files, script)


f = lambda x, d: f"{x:.{d}f}"
c = lambda x: f"{int(round(x)):,}"

# ============================================================== Table 1 and Zhao data (complete records)
t1 = rd(O, "table1.csv", dtype=str, keep_default_na=False)
t1u = rd(O, "table1_unrounded.csv")
nn = rd(R, "01_zhao_data", "nnmm_per_run.csv")
pcs = rd(R, "01_zhao_data", "pcs_per_data_set.csv")
ag1 = rd(R, "01_zhao_data", "agreement_per_data_set.csv")
ess = rd(R, "01_zhao_data", "diagnostic_effective_sample_size.csv", dtype={"featureset": str})
bm = rd(R, "01_zhao_data", "runtime_benchmark", "benchmark_summary.csv")
F1 = "results/01_zhao_data/{nnmm_per_run,pcs_per_data_set,agreement_per_data_set}.csv -> 05_results/output/table1.csv"
S1 = "compute_dispersion_v2.jl, pca_reduce.jl, ebv_agreement.py -> make_table1.R"
T1 = {  # manuscript Table 1, as printed
    "Original features": ["1200", "0.533 (0.017)", "0.853 (0.031)", "", "", ""],
    "Complete PCA": ["1054", "0.535 (0.017)", "0.857 (0.031)", "+0.002 (0.0005); <0.001", "+0.004 (0.0011); 0.004", "0.999 (0.999)"],
    "95% PCA": ["626 to 628", "0.532 (0.017)", "0.807 (0.031)", "\u22120.001 (0.0024); 0.60", "\u22120.046 (0.0044); <0.001", "0.990 (0.984)"],
    "75% PCA": ["304 to 306", "0.526 (0.016)", "0.787 (0.030)", "\u22120.007 (0.0069); 0.34", "\u22120.066 (0.0137); <0.001", "0.925 (0.900)"],
    "50% PCA": ["128 to 129", "0.483 (0.017)", "0.779 (0.034)", "\u22120.050 (0.0131); 0.001", "\u22120.074 (0.0217); 0.003", "0.825 (0.762)"],
}
cols = list(t1.columns[1:])
for rep, vals in T1.items():
    row = t1[t1.Representation == rep].iloc[0]
    for col, v in zip(cols, vals):
        if v:
            same("Table 1", f"{rep} | {col}", v, row[col], F1, S1)

W = lambda col: nn.pivot(index="data_set", columns="representation", values=col)
A, B = W("accuracy"), W("dispersion_b")
r1 = ag1[ag1.representation == "complete PCA"].r_validation
same("Abstract; Results; Discussion", "predictions of complete PCA and original features correlated (mean)", "0.999",
     f(r1.mean(), 3), "results/01_zhao_data/agreement_per_data_set.csv", "ebv_agreement.py")
same("Results; Discussion", "correlated 0.999 in every data set (smallest of 20)", "0.999", f(r1.min(), 3),
     "results/01_zhao_data/agreement_per_data_set.csv", "ebv_agreement.py")
same("Abstract", "mean accuracies, complete PCA and original features", "0.535 and 0.533",
     f"{f(A.complete.mean(), 3)} and {f(A.original.mean(), 3)}", "results/01_zhao_data/nnmm_per_run.csv", "compute_dispersion_v2.jl")
same("Results", "accuracies of complete PCA and original features differed by at most (per data set)", "0.006",
     f((A.complete - A.original).abs().max(), 3), "results/01_zhao_data/nnmm_per_run.csv", "compute_dispersion_v2.jl")
if a.zhao:
    z = pd.read_csv(a.zhao, sep=r"\s+", header=None, names=["data_set", "zhao"])
    z["data_set"] = z.data_set.astype(int)
    m = A[["original"]].reset_index().merge(z, on="data_set")
    ok = len(m) == 20
    same("Results", "mean accuracy here and published (Zhao et al.)", "0.533 / 0.535",
         f"{f(m.original.mean(), 3)} / {f(m.zhao.mean(), 3)}" if ok else "data sets missing",
         "results/01_zhao_data/nnmm_per_run.csv + Zhao et al. accuracy file", "compare_with_zhao.py")
    same("Results", "accuracies differed from the published values by at most (per data set)", "0.012",
         f((m.original - m.zhao).abs().max(), 3), "results/01_zhao_data/nnmm_per_run.csv + Zhao et al. accuracy file",
         "compare_with_zhao.py")
else:
    for it in ("mean accuracy here and published (Zhao et al.)", "accuracies differed from the published values by at most"):
        ROWS.append(dict(where="Results", item=it, manuscript="", file_value="", result="SKIPPED (no --zhao)",
                         files="Zhao et al. accuracy file", script="compare_with_zhao.py"))
e = ess.set_index("featureset")
same("Results", "effective sample size, complete PCA, data set 1 (min to max)", "3,327 to 4,146",
     f"{c(e.loc['100', 'min_ess'])} to {c(e.loc['100', 'max_ess'])}",
     "results/01_zhao_data/diagnostic_effective_sample_size.csv", "mcmc_convergence_diagnostics.py")
same("Results", "effective sample size, original features, data set 1 (min to max)", "2,590 to 2,858",
     f"{c(e.loc['full', 'min_ess'])} to {c(e.loc['full', 'max_ess'])}",
     "results/01_zhao_data/diagnostic_effective_sample_size.csv", "mcmc_convergence_diagnostics.py")
same("Table 1 legend", "effective sample sizes, data set 1, ranged from (original features) to (50% PCA)", "2,590 to 5,000",
     f"{c(e.min_ess.min())} to {c(e.max_ess.max())}",
     "results/01_zhao_data/diagnostic_effective_sample_size.csv", "mcmc_convergence_diagnostics.py")
chk("Table 1 legend", "smallest ESS is original features, largest is 50% PCA", "original / 50%",
    f"{e.min_ess.idxmin()} / {e.max_ess.idxmax()}", e.min_ess.idxmin() == "full" and e.max_ess.idxmax() == "50",
    "results/01_zhao_data/diagnostic_effective_sample_size.csv", "mcmc_convergence_diagnostics.py")
k = pcs.pivot(index="data_set", columns="representation", values="pcs")
kn = pcs.pivot(index="data_set", columns="representation", values="nodes")
chk("Methods; Table 1 legend", "complete PCA: 1,054 nonzero PCs plus one zero-variance column (all 20 data sets)",
    "1,054 (+1)", f"PCs {k.complete.min()}-{k.complete.max()}, nodes {kn.complete.min()}-{kn.complete.max()}",
    (k.complete == 1054).all() and (kn.complete == 1055).all(), "results/01_zhao_data/pcs_per_data_set.csv", "pca_reduce.jl")
same("Methods; Discussion", "PCs kept for 95, 75 and 50% of the omics variation",
     "626 to 628, 304 to 306 and 128 to 129",
     f"{k['95%'].min()} to {k['95%'].max()}, {k['75%'].min()} to {k['75%'].max()} and {k['50%'].min()} to {k['50%'].max()}",
     "results/01_zhao_data/pcs_per_data_set.csv", "pca_reduce.jl")
same("Discussion", "about 60% of the nonzero PCs needed to explain 95% (mean over data sets, nearest 10%)", "60%",
     f"{int(round(100 * (k['95%'] / k.complete).mean(), -1))}%",
     "results/01_zhao_data/pcs_per_data_set.csv", "pca_reduce.jl")
u = t1u.set_index("representation")
chk("Results", "95% PCA: dispersion slope decreased in all 20 data sets", "20 of 20",
    f"{int(u.loc['95%', 'b_lower_in'])} of 20", int(u.loc["95%", "b_lower_in"]) == 20,
    "05_results/output/table1_unrounded.csv", "make_table1.R")
d75 = A["75%"] - A.original
chk("Results; Discussion", "75% PCA: the change in accuracy varied among data sets (some up, some down)",
    "varied", f"{d75.min():+.3f} to {d75.max():+.3f}", d75.min() < 0 < d75.max(),
    "results/01_zhao_data/nnmm_per_run.csv", "compute_dispersion_v2.jl")
same("Results", "predictions of truncated PCA correlated (mean) at 95, 75 and 50%, against complete PCA",
     "0.990, 0.925 and 0.825; 0.999",
     ", ".join(f(ag1[ag1.representation == r].r_validation.mean(), 3) for r in ("95% PCA", "75% PCA"))
     + f" and {f(ag1[ag1.representation == '50% PCA'].r_validation.mean(), 3)}; {f(r1.mean(), 3)}",
     "results/01_zhao_data/agreement_per_data_set.csv", "ebv_agreement.py")
same("Discussion", "dispersion slope from original features to 95% PCA", "0.853 to 0.807",
     f"{f(B.original.mean(), 3)} to {f(B['95%'].mean(), 3)}", "results/01_zhao_data/nnmm_per_run.csv", "compute_dispersion_v2.jl")
rt = bm.set_index("representation").jwas_runtime_min
same("Results; Discussion", "runtime of 5,000 iterations, data set 1: original to complete PCA (min)", "980 to 763",
     f"{rt['original']:.0f} to {rt['complete']:.0f}", "results/01_zhao_data/runtime_benchmark/benchmark_summary.csv",
     "summarise_benchmark.py (nngblup_features_bench.jl, cleanup_and_time.sh)")
same("Results", "runtime with 95, 75 and 50% PCA (min)", "268, 93 and 32",
     f"{rt['95%']:.0f}, {rt['75%']:.0f} and {rt['50%']:.0f}", "results/01_zhao_data/runtime_benchmark/benchmark_summary.csv",
     "summarise_benchmark.py")
st = pd.to_datetime(bm.start)
sl = rd(R, "01_zhao_data", "runtime_benchmark", "slurm_timings.txt", sep="|", header=None, dtype=str)
chk("Results", "data set 1: all runs made at the same time on one compute node", "same node, same start",
    f"{sl[6].nunique()} node; starts within {(st.max() - st.min()).total_seconds():.0f} s",
    sl[6].nunique() == 1 and (st.max() - st.min()).total_seconds() < 60,
    "results/01_zhao_data/runtime_benchmark/{slurm_timings.txt,benchmark_summary.csv}", "cleanup_and_time.sh")

# ============================================================== Table 2 (p > n)
t2 = rd(O, "table2.csv", dtype=str, keep_default_na=False)
t2u = rd(O, "table2_unrounded.csv")
ag2 = rd(R, "02_simulation_p_gt_n", "agreement_per_replicate.csv")
runs = rd(R, "02_simulation_p_gt_n", "nnmm_runs_p500_to_p2000.csv")
pops = rd(R, "02_simulation_p_gt_n", "populations.csv")
F2 = "results/02_simulation_p_gt_n/{nnmm_runs_p500_to_p2000,agreement_per_replicate}.csv -> 05_results/output/table2.csv"
S2 = "collect_runs.py, ebv_agreement.py, ebv_agreement_ds11to20_p2000.py -> make_table2.R"
T2 = [["0.548", "", "12.8 GiB", "1.6 h"], ["0.546", "0.9993", "12.8 GiB", "1.5 h"],
      ["0.520", "", "39.6 GiB", "5.7 h"], ["0.526", "0.9992", "12.8 GiB", "1.6 h"],
      ["0.480", "", "86.1 GiB", "12.5 h"], ["0.481", "0.9991", "12.7 GiB", "1.5 h"],
      ["0.610", "", "151.3 GiB", "22.9 h"], ["0.612", "0.9987", "12.8 GiB", "1.5 h"]]
for i, vals in enumerate(T2):
    row = t2.iloc[i]
    for col, v in zip(t2.columns[2:], vals):
        if v:
            same("Table 2", f"{row.iloc[0]} {row.iloc[1]} | {col}", v, row[col], F2, S2)
q = lambda p, r, k: t2u[(t2u.p == p) & (t2u.input == r)][k].iloc[0]
tr = q(1000, "full", "wall_sec") / q(500, "full", "wall_sec")
mr = q(1000, "full", "peak_rss_kB") / q(500, "full", "peak_rss_kB")
chk("Results; Discussion", "original features, p 500 -> 1,000: total time and peak memory more than tripled", "> 3",
    f"time x{tr:.2f}, memory x{mr:.2f}", tr > 3 and mr > 3, "05_results/output/table2_unrounded.csv", "collect_runs.py")
ct = t2u[t2u.input == "pca100"]
chk("Results; Discussion", "complete PCA kept the cost of p = 500 at every p (time and memory within 5%)", "unchanged",
    f"time {ct.total_time_h.min():.2f}-{ct.total_time_h.max():.2f} h, memory {ct.peak_memory_gib.min():.2f}-{ct.peak_memory_gib.max():.2f} GiB",
    ct.wall_sec.max() / ct.wall_sec.min() < 1.05 and ct.peak_rss_kB.max() / ct.peak_rss_kB.min() < 1.05,
    "05_results/output/table2_unrounded.csv", "collect_runs.py")
same("Abstract; Results", "p = 2,000: total time, complete PCA against original features (h)", "1.5 against 22.9",
     f"{f(q(2000, 'pca100', 'total_time_h'), 1)} against {f(q(2000, 'full', 'total_time_h'), 1)}",
     "05_results/output/table2_unrounded.csv", "collect_runs.py")
same("Abstract; Results", "p = 2,000: peak memory, complete PCA against original features (GiB)", "12.8 against 151.3",
     f"{f(q(2000, 'pca100', 'peak_memory_gib'), 1)} against {f(q(2000, 'full', 'peak_memory_gib'), 1)}",
     "05_results/output/table2_unrounded.csv", "collect_runs.py")
same("Abstract; Discussion", "p = 2,000: complete PCA about N-fold faster", "15",
     f"{q(2000, 'full', 'wall_sec') / q(2000, 'pca100', 'wall_sec'):.0f}",
     "05_results/output/table2_unrounded.csv", "collect_runs.py")
same("Abstract; Discussion", "p = 2,000: complete PCA about N-fold less memory", "12",
     f"{q(2000, 'full', 'peak_rss_kB') / q(2000, 'pca100', 'peak_rss_kB'):.0f}",
     "05_results/output/table2_unrounded.csv", "collect_runs.py")
rmin = ag2.r_validation.min()
chk("Results", "in all three replicates of each p, predictions correlated at least 0.998", ">= 0.998", f"{rmin:.4f}",
    rmin >= 0.998 and len(ag2) == 12, "results/02_simulation_p_gt_n/agreement_per_replicate.csv",
    "ebv_agreement.py, ebv_agreement_ds11to20_p2000.py")
mo = ag2.groupby("scenario").accuracy_A.mean()
same("Table 2 legend", "mean accuracy over replicates, p = 500, 1,000, 1,500, 2,000 (original features)",
     "0.57, 0.50, 0.58 and 0.49", ", ".join(f(mo[f"p={p}"], 2) for p in (500, 1000, 1500)) + f" and {f(mo['p=2000'], 2)}",
     "results/02_simulation_p_gt_n/agreement_per_replicate.csv", "ebv_agreement.py, ebv_agreement_ds11to20_p2000.py")
sd_within = ag2.groupby("scenario").accuracy_A.std().mean()
sd_between = mo.std()
chk("Table 2 legend", "accuracy varied more between replicates of each p than between values of p",
    "within > between", f"mean SD within p {sd_within:.3f}; SD of p means {sd_between:.3f}", sd_within > sd_between,
    "results/02_simulation_p_gt_n/agreement_per_replicate.csv", "ebv_agreement.py")
tm = runs[runs.role == "timed"]
chk("Methods; Table 2 legend", "replicate 1: each run alone on one node, AMD EPYC 7451, four threads",
    "alone, EPYC 7451, 4", f"{len(tm)} runs; other jobs {int(tm.load_lines_other_jobs.sum())}; "
    f"{'/'.join(sorted(tm.cpu_model.str.extract(r'(EPYC \d+)')[0].unique()))}; cpus {sorted(tm.cpus.unique())}",
    len(tm) == 8 and (tm.load_lines_other_jobs == 0).all() and tm.cpu_model.str.contains("EPYC 7451").all() and (tm.cpus == 4).all(),
    "results/02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv", "collect_runs.py")
cp = pops[pops.representation == "complete_pca"]
chk("Methods", "complete PCA had 500 columns; four p x three replicates", "500; 12 populations",
    f"columns {cp.pca_columns.unique().tolist()}; {len(cp)} populations", (cp.pca_columns == 500).all() and len(cp) == 12,
    "results/02_simulation_p_gt_n/populations.csv", "prep_c3.R, run_prep.slurm")
chk("Table 2; Table 2 legend", "complete PCA: 499 nonzero PCs plus one zero-variance column (all 12 populations)", "499 (+1)",
    f"nonzero PCs {cp.nonzero_pcs.min()}-{cp.nonzero_pcs.max()}, columns {cp.pca_columns.min()}-{cp.pca_columns.max()}",
    (cp.nonzero_pcs == 499).all() and (cp.pca_columns == 500).all() and len(cp) == 12,
    "results/02_simulation_p_gt_n/populations.csv", "prep_c3.R, run_prep.slurm")
same("Table 2", "Input (nodes) of the four complete PCA rows", "Complete PCA (499)", "; ".join(sorted(set(t2.iloc[[1, 3, 5, 7], 1]))),
     "05_results/output/table2.csv", "make_table2.R")

# ============================================================== Table 3 (barley)
t3 = rd(O, "table3.csv", dtype=str, keep_default_na=False, encoding="utf-8")
t3u = rd(O, "table3_unrounded.csv")
guo = rd(R, "03_barley", "guo2023_published.csv").set_index("trait")
ebv = rd(R, "03_barley", "ebv_original_vs_complete_pca.csv").set_index("trait")
F3 = "results/03_barley/<trait>/result_*.csv, guo2023_published.csv -> 05_results/output/table3.csv"
S3 = "barley_corrected.R, truncation/barley_p31.R (mode fixed) -> make_table3.R"
T3 = {"Filtering speed": ["0.13 / 1.19", "0.14 / 1.04", "0.14 / 1.04", "0.14 / 1.04", "0.13 / 0.95", "0.13 / 0.94"],
      "Extract yield": ["0.27 / 1.05", "0.27 / 1.08", "0.27 / 1.08", "0.27 / 1.05", "0.27 / 1.00", "0.27 / 0.99"],
      "Wort colour": ["0.30 / 0.75", "0.30 / 0.74", "0.30 / 0.74", "0.30 / 0.76", "0.30 / 0.77", "0.30 / 0.75"],
      "\u03b2-glucan": ["0.22 / 0.86", "0.23 / 0.78", "0.23 / 0.78", "0.21 / 0.76", "0.19 / 0.65", "0.19 / 0.63"],
      "Wort viscosity": ["0.12 / 0.56", "0.14 / 0.52", "0.14 / 0.52", "0.13 / 0.54", "0.11 / 0.42", "0.11 / 0.42"]}
for tr_, vals in T3.items():
    row = t3[t3.Trait == tr_].iloc[0]
    for col, v in zip(t3.columns[1:], vals):
        same("Table 3", f"{tr_} | {col}", v, row[col], F3 if "Guo" not in col else "results/03_barley/guo2023_published.csv (typed from Guo et al.)",
             S3 if "Guo" not in col else "published values")
for col, v in zip(t3.columns[3:], ["Complete PCA (1317 to 1782 PCs)", "95% PCA (11 to 20 PCs)", "75% PCA (2 to 3 PCs)", "50% PCA (1 PC)"]):
    same("Table 3; Abstract; Methods; Results", "number of PCs in the header", v, col, "results/03_barley/<trait>/result_MGBLUP_*.csv (nodes)", S3)
BAR = os.path.join(R, "03_barley")
res = lambda t, fn: pd.read_csv(os.path.join(BAR, t, fn), dtype={"year": str})
cpn = res("BG", "result_MGBLUP_pc_complete_g.csv").set_index("year").nodes
same("Methods", "complete PCA: PCs with 2014, 2015 and 2016 held out", "1,758, 1,782 and 1,317",
     f"{c(cpn['2014'])}, {c(cpn['2015'])} and {c(cpn['2016'])}", "results/03_barley/BG/result_MGBLUP_pc_complete_g.csv", "barley_corrected.R")
nplots = {t: int(res(t, "result_MGBLUP_full_g.csv").query("year in ['2014','2015','2016']").n.sum()) for t in guo.index}
chk("Methods; Table 3 legend", "2,430 plots in the cross-validation (every trait)", "2,430",
    ", ".join(f"{t} {v:,}" for t, v in nplots.items()), all(v == 2430 for v in nplots.values()),
    "results/03_barley/<trait>/result_MGBLUP_full_g.csv (n)", "barley_corrected.R")
U3 = lambda rep, k: t3u[t3u.representation == rep].set_index("trait")[k]
orig, gbl, comp = U3("original", "cor"), U3("gblup", "cor"), U3("complete", "cor")
dpa = (orig - guo.mgblupg_cor).abs().max()
chk("Results", "original features: predictive abilities within 0.02 of Guo et al., all five traits", "within 0.02",
    f"largest difference {dpa:.4f}", dpa <= 0.02 + 1e-12, "05_results/output/table3_unrounded.csv; guo2023_published.csv", "barley_corrected.R")
for k_, lab in (("c2m", "metabolomic variance ratios"), ("h2m", "heritabilities")):
    dd = (U3("original", k_) - guo[k_]).abs().max()
    chk("Results", f"and so were the estimated {lab} (within 0.02)", "within 0.02", f"largest difference {dd:.4f}",
        dd <= 0.02 + 1e-12, "results/03_barley/<trait>/result_MGBLUP_full_g.csv; guo2023_published.csv", "barley_corrected.R")
dg = (gbl - guo.gblupg_cor).abs().max()
chk("Methods", "GBLUP check: predictive abilities within 0.01 of the published values, all five traits", "within 0.01",
    f"largest difference {dg:.4f}", dg <= 0.01 + 1e-12, "results/03_barley/<trait>/result_GBLUP.csv; guo2023_published.csv", "barley_corrected.R")
dreg = (U3("original", "reg") - guo.mgblupg_reg).abs()
chk("Results", "regression coefficients agreed except filtering speed and beta-glucan (those two differ most)",
    "FS, BG differ", "; ".join(f"{t} {v:.3f}" for t, v in dreg.items()),
    min(dreg["FS"], dreg["BG"]) > max(dreg["EY"], dreg["WC"], dreg["WV"]),
    "05_results/output/table3_unrounded.csv; guo2023_published.csv", "barley_corrected.R")
dc = (comp - orig).abs().max(); dcr = (U3("complete", "reg") - U3("original", "reg")).abs().max()
chk("Results", "complete PCA: predictive abilities and regression coefficients identical (two decimals)", "identical",
    f"largest difference {dc:.1e} / {dcr:.1e}", (comp.round(2) == orig.round(2)).all() and
    (U3("complete", "reg").round(2) == U3("original", "reg").round(2)).all(), "05_results/output/table3_unrounded.csv", "barley_corrected.R")
same("Results", "predicted breeding values differed by at most ... against a standard deviation of ... (beta-glucan)",
     "0.00017, 28.4", f"{f(ebv.loc['BG', 'max_abs_diff_ebv'], 5)}, {f(ebv.loc['BG', 'sd_ebv_full'], 1)}",
     "results/03_barley/ebv_original_vs_complete_pca.csv", "check_ebv_full_vs_pca.py")
chk("Results", "largest EBV difference over the five traits is the beta-glucan one", "BG",
    ebv.max_abs_diff_ebv.idxmax(), ebv.max_abs_diff_ebv.idxmax() == "BG", "results/03_barley/ebv_original_vs_complete_pca.csv",
    "check_ebv_full_vs_pca.py")
same("Discussion", "complete PCA reduces the barley omics layer N- to M-fold (24,018 / PCs)", "13- to 18-fold",
     f"{24018 / cpn.max():.0f}- to {24018 / cpn.min():.0f}-fold", "results/03_barley/BG/result_MGBLUP_pc_complete_g.csv", "barley_corrected.R")
three = ["FS", "EY", "WC"]
dmg = (orig - gbl)[three].abs().max()
dtr = max((U3(r, "cor") - orig)[three].abs().max() for r in ("pc95", "pc75", "pc50"))
chk("Results; Discussion", "FS, EY, WC: no gain over GBLUP, and truncation did not change predictive ability (|diff| < 0.005)",
    "no change", f"largest |MGBLUP - GBLUP| {dmg:.4f}; largest |truncated - original| {dtr:.4f}", dmg < 0.005 and dtr < 0.005,
    "05_results/output/table3_unrounded.csv", S3)
same("Results", "GBLUP to MGBLUP: beta-glucan; wort viscosity", "0.194 to 0.229; 0.112 to 0.136",
     f"{f(gbl['BG'], 3)} to {f(orig['BG'], 3)}; {f(gbl['WV'], 3)} to {f(orig['WV'], 3)}", "05_results/output/table3_unrounded.csv", S3)
sh = lambda t, r: (U3(r, "cor")[t] - gbl[t]) / (orig[t] - gbl[t])
same("Results; Discussion", "share of the metabolomic gain kept with 95% PCA: beta-glucan and wort viscosity", "58% and 90%",
     f"{100 * sh('BG', 'pc95'):.0f}% and {100 * sh('WV', 'pc95'):.0f}%", "05_results/output/table3_unrounded.csv", S3)
none = max(sh(t, r) for t in ("BG", "WV") for r in ("pc75", "pc50"))
chk("Results; Discussion", "with 75% or 50% PCA none of the gain remained (BG, WV)", "none", f"largest share {100 * none:.0f}%",
    none <= 0, "05_results/output/table3_unrounded.csv", S3)
low = sum((U3("pc75", "reg")[t] < U3("original", "reg")[t]) and (U3("pc50", "reg")[t] < U3("original", "reg")[t]) for t in guo.index)
chk("Results", "stronger truncation (75%, 50%) lowered the regression coefficient for four of the five traits", "4 of 5",
    f"{low} of 5", low == 4, "05_results/output/table3_unrounded.csv", S3)

# ============================================================== Table 4 (missing omics)
t4 = rd(O, "table4.csv", dtype=str, keep_default_na=False, encoding="utf-8")
pd4 = rd(O, "table4_paired_differences.csv")
ag4 = rd(R, "04_missing_omics", "agreement_per_data_set.csv")
msk = rd(R, "04_missing_omics", "masked_individuals_and_pcs.csv")
F4 = "results/04_missing_omics/{nnmm_per_data_set,masked_individuals_and_pcs,agreement_per_data_set}.csv -> 05_results/output/table4.csv"
S4 = "pca_observed.jl, collectors (collect_obs.py, collect_pr.py, compare_three_arms.py, collect_ds11to20.py), ebv_agreement*.py -> make_table4.R"
T4 = [["959", "as for features", "0.516 / 0.517", "0.839 / 0.839", "0.999 (0.999)"],
      ["768", "as for features", "0.486 / 0.487", "0.810 / 0.801", "0.999 (0.998)"],
      ["577", "as for features", "0.464 / 0.462", "0.827 / 0.787", "0.997 (0.994)"],
      ["577", "\u00d7 p/r = 2.08", "0.464 / 0.462", "0.827 / 0.829", "0.998 (0.996)"],
      ["386", "as for features", "0.419 / 0.413", "0.770 / 0.657", "0.991 (0.985)"],
      ["386", "\u00d7 p/r = 3.11", "0.419 / 0.414", "0.770 / 0.763", "0.994 (0.991)"]]
for i, vals in enumerate(T4):
    row = t4.iloc[i]
    for col, v in zip(t4.columns[1:], vals):
        same("Table 4", f"{row.iloc[0]} {row.iloc[2]} | {col}", v, row[col], F4, S4)
nm = [int(msk[msk.missing == lv].n_missing.iloc[0]) for lv in ("10%", "30%", "50%", "70%")]
same("Methods", "training individuals without omics at 10, 30, 50, 70%", "95, 286, 477 or 668", f"{nm[0]}, {nm[1]}, {nm[2]} or {nm[3]}",
     "results/04_missing_omics/masked_individuals_and_pcs.csv", "pca_observed.jl")
P = lambda lv, arm, st: pd4[(pd4.missing == lv) & (pd4.comparison == f"{arm} - arm1_original") & (pd4.group == "validation") & (pd4.statistic == st)].iloc[0]
acc_all = {f"{lv} {arm[5:]}": P(lv, arm, "accuracy").diff_mean for lv, arm in
           (("10%", "arm2_unscaled"), ("30%", "arm2_unscaled"), ("50%", "arm2_unscaled"), ("70%", "arm2_unscaled"),
            ("50%", "arm3_scaled"), ("70%", "arm3_scaled"))}
chk("Abstract; Results", "accuracy of complete PCA (scaled or not) within 0.01 of the original features at 10-70%",
    "< 0.01", "; ".join(f"{k_} {v:+.4f}" for k_, v in acc_all.items()), max(abs(v) for v in acc_all.values()) < 0.01,
    "05_results/output/table4_paired_differences.csv", "make_table4.R")
same1030 = [P(lv, "arm2_unscaled", "accuracy").diff_mean for lv in ("10%", "30%")]
chk("Results", "10% and 30%: same accuracy (difference rounds to 0.00)", "same", ", ".join(f"{v:+.4f}" for v in same1030),
    all(abs(v) < 0.005 for v in same1030), "05_results/output/table4_paired_differences.csv", "make_table4.R")
b1030 = max(-P(lv, "arm2_unscaled", "b").diff_mean for lv in ("10%", "30%"))
same("Results", "10% and 30%: b was at most ... lower", "0.009", f(b1030, 3), "05_results/output/table4_paired_differences.csv", "make_table4.R")
r1030 = [ag4[(ag4.scenario == f"missing {lv}") & (ag4.representation == "complete PCA") & ag4.reference.str.startswith("original")].r_validation.mean() for lv in ("10%", "30%")]
same("Results", "10% and 30%: predictions correlated", "0.999", "/".join(sorted({f(v, 3) for v in r1030})),
     "results/04_missing_omics/agreement_per_data_set.csv", "ebv_agreement.py, ebv_agreement_ds11to20_p2000.py")
for lv, v in (("50%", "0.040"), ("70%", "0.113")):
    x = P(lv, "arm2_unscaled", "b")
    same("Results", f"{lv}: slope b lower with unscaled complete PCA", v, f(-x.diff_mean, 3), "05_results/output/table4_paired_differences.csv", "make_table4.R")
    chk("Results", f"{lv}: b lower in all 20 data sets", "20 of 20", f"{int(x.n_lower)} of {int(x.n)}", int(x.n_lower) == 20 and int(x.n) == 20,
        "05_results/output/table4_paired_differences.csv", "make_table4.R")
for lv, v in (("50%", "0.829 against 0.827"), ("70%", "0.763 against 0.770")):
    x = P(lv, "arm3_scaled", "b")
    same("Results", f"{lv}: scaled complete PCA b against original features", v, f"{f(x.mean_pca, 3)} against {f(x.mean_original, 3)}",
         "05_results/output/table4_paired_differences.csv", "make_table4.R")
rs = [ag4[(ag4.scenario == f"missing {lv}") & (ag4.representation == "scaled complete PCA") & ag4.reference.str.startswith("original")].r_validation.mean() for lv in ("50%", "70%")]
same("Results", "scaled: predictions correlated, 50% and 70%", "0.998 and 0.994", f"{f(rs[0], 3)} and {f(rs[1], 3)}",
     "results/04_missing_omics/agreement_per_data_set.csv", "ebv_agreement.py, ebv_agreement_ds11to20_p2000.py")
sc = msk[msk.arm == "arm3_scaled"].scale
same("Discussion", "scaling tested with p/r up to", "3.11", f(sc.max(), 2), "results/04_missing_omics/masked_individuals_and_pcs.csv", "pca_observed.jl")
nn4 = rd(R, "04_missing_omics", "nnmm_per_data_set.csv")
cnt = nn4.groupby(["missing", "arm"]).data_set.nunique()
arms = {"10%": 2, "30%": 2, "50%": 3, "70%": 3}
chk("Methods; Table 4", "all 20 data sets at every level and representation", "20",
    f"{cnt.min()}-{cnt.max()} data sets; {len(cnt)} level x representation cells",
    (cnt == 20).all() and len(cnt) == sum(arms.values()) and
    all((ag4.scenario == f"missing {lv}").sum() == 20 * (arms[lv] - 1) for lv in arms),
    "results/04_missing_omics/{nnmm_per_data_set,agreement_per_data_set}.csv", "collectors, ebv_agreement*.py")

# ============================================================== report
out = pd.DataFrame(ROWS)
pd.set_option("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 500)
print(out[["where", "item", "manuscript", "file_value", "result"]].to_string(index=False))
n_pass = (out.result == "PASS").sum(); n_fail = (out.result == "FAIL").sum(); n_skip = out.result.str.startswith("SKIP").sum()
print(f"\n{n_pass} PASS, {n_fail} FAIL, {n_skip} SKIPPED, of {len(out)} items")
if a.csv:
    out.to_csv(a.csv, index=False)
sys.exit(1 if n_fail else 0)
