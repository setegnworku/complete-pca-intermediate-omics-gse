"""Collect accuracy and dispersion of the observed-basis PCA runs (missing omics), on the cluster.

Run on the cluster from the work directory:  python3 collect_obs.py > obs_runs.csv
(10/30/50%); other levels as arguments: python3 collect_obs.py 0.70z > obs_runs_70.csv
Needs numpy only.

Same statistics as for the original-feature runs (01_zhao_data/compute_dispersion_v2.jl):
  validation animals 956-1055; EBV = JWAS posterior mean (EBV_NonLinear.txt);
  accuracy = cor(EBV, tbv_m); dispersion = OLS slope of tbv_m on EBV; intercept; bias = mean(EBV) - mean(tbv_m).
Checks: IDs 1..1055 in order; the recomputed accuracy equals JWAS's accuracy_test; tbv_m.txt of the feature set
equals data<r>/tbv_m.txt; the sample trace has 5,000 complete rows. Only finished runs (result file written) are listed.
"""
import os
import re
import sys
import numpy as np

BASE = os.environ.get("WORK", os.path.expanduser("~/complete-pca-work"))   # work directory
RES = os.path.join(BASE, "jwas_experiment", "results")
LOGS = os.path.join(BASE, "jwas_experiment", "logs")
DATA = os.path.join(BASE, "pca_experiment", "data")
TEST = slice(955, 1055)
# missing levels: command-line arguments (e.g. 0.70z); default 10, 30 and 50%
LEVELS = tuple(sys.argv[1:]) or ("0.10z", "0.30z", "0.50z")
assert all(re.fullmatch(r"0\.\d\dz", p) for p in LEVELS), LEVELS


def read_ebv(path):
    with open(path) as f:
        assert f.readline().strip() == "ID,EBV,PEV"
        d = np.array([[float(x) for x in l.split(",")] for l in f if l.strip()])
    assert d.shape[0] == 1055 and (d[:, 0] == np.arange(1, 1056)).all(), path
    return d[:, 1]


def trace_rows(path):
    n_ok, ncol = 0, None
    with open(path) as f:
        ncol = len(f.readline().split(","))
        for l in f:
            p = l.rstrip("\n").split(",")
            if len(p) == ncol:
                n_ok += 1
    return n_ok, ncol


def log_info(r, pct):
    for fn in os.listdir(LOGS):
        # obs_r*: runs on the first cluster and the runs moved to the second; bk_r*: two backup runs of data set 10 on the second cluster
        if fn.startswith(("obs_r%d_%s_" % (r, pct[:4]), "bk_r%d_%s_" % (r, pct[:4]))) and fn.endswith(".out"):
            txt = open(os.path.join(LOGS, fn)).read()
            m = re.search(r"julia_exit=(\d+).*wall_sec=(\d+) peak_rss_kB=(\d+)", txt)
            if m:
                return fn.split("_")[-1][:-4], m.group(1), m.group(2), m.group(3)
    return "", "", "", ""


print("replicate,featureset,pct,n_pcs,n_missing,n_samples,accuracy,dispersion_slope,intercept,bias,"
      "jwas_accuracy_test,job,julia_exit,wall_sec,peak_rss_kB")
for r in range(1, 11):
    for pct in LEVELS:
        fs = "obs" + pct
        resfile = os.path.join(RES, "nngblup_rep%d_feat%s_pct%s.txt" % (r, fs, pct))
        mdir = os.path.join(RES, "mcmc_rep%d_feat%s_pct%s" % (r, fs, pct))
        if not os.path.isfile(resfile):
            continue
        lines = open(resfile).read().strip().splitlines()
        hdr, val = lines[0].split(","), lines[-1].split(",")
        rf = dict(zip(hdr, val))
        tbv = np.loadtxt(os.path.join(DATA, "data%d" % r, "pca", fs, "tbv_m.txt"))
        tbv0 = np.loadtxt(os.path.join(DATA, "data%d" % r, "tbv_m.txt"))
        assert np.array_equal(tbv, tbv0) and tbv.shape == (1055,)
        ebv = read_ebv(os.path.join(mdir, "EBV_NonLinear.txt"))
        n_ok, ncol = trace_rows(os.path.join(mdir, "MCMC_samples_EBV_NonLinear.txt"))
        assert ncol == 1055
        e, t = ebv[TEST], tbv[TEST]
        me, mt = e.mean(), t.mean()
        acc = np.corrcoef(e, t)[0, 1]
        slope = ((e - me) * (t - mt)).sum() / ((e - me) ** 2).sum()
        assert abs(acc - float(rf["accuracy_test"])) < 1e-8, (r, pct, acc, rf["accuracy_test"])
        job, ex, wall, rss = log_info(r, pct)
        print("%d,%s,%s,%s,%s,%d,%.10f,%.10f,%.10f,%.10f,%s,%s,%s,%s,%s" % (
            r, fs, pct, rf["num_features"], rf["n_missing"], n_ok, acc, slope, mt - slope * me, me - mt,
            rf["accuracy_test"], job, ex, wall, rss))
