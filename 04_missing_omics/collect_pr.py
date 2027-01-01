"""Collect accuracy and dispersion of the arm 3 runs (p/r scaling of the PC-node variances), 50% missing.

Run from the work directory:  python3 collect_pr.py > pr_runs.csv   (50%)
Other levels as arguments: python3 collect_pr.py 0.70z > pr_runs_70.csv
Needs Python 3 with numpy only.

Arm 3 = arm 2 (complete PCA from the individuals with omics, masked PC scores sampled by JWAS) with G and R of every
PC node multiplied by p_orig/r (nngblup_features_pr.jl, md5 f6adc831). Its outputs carry '_pr' in their names.
Same statistics and checks as collect_obs.py (validation animals 956-1055; EBV = JWAS posterior mean;
accuracy = cor(EBV, tbv_m); dispersion = OLS slope of tbv_m on EBV). In addition the scale printed by the
script (ARM3_PR_SCALING line in the log) is read and reported, so a run without the scaling cannot be listed.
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
# missing levels: command-line arguments (e.g. 0.70z); default 50%
LEVELS = tuple(sys.argv[1:]) or ("0.50z",)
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
        if fn.startswith("pr_r%d_%s_" % (r, pct[:4])) and fn.endswith(".out"):
            txt = open(os.path.join(LOGS, fn)).read()
            m = re.search(r"julia_exit=(\d+).*wall_sec=(\d+) peak_rss_kB=(\d+)", txt)
            s = re.search(r"ARM3_PR_SCALING p_orig=(\d+) r=(\d+) scale=([0-9.eE+-]+)", txt)
            if m:
                return (fn.split("_")[-1][:-4], m.group(1), m.group(2), m.group(3),
                        s.group(1) if s else "", s.group(2) if s else "", s.group(3) if s else "")
    return "", "", "", "", "", "", ""


print("replicate,featureset,pct,n_pcs,n_missing,n_samples,accuracy,dispersion_slope,intercept,bias,"
      "jwas_accuracy_test,job,julia_exit,wall_sec,peak_rss_kB,p_orig,r,scale")
for r in range(1, 11):
    for pct in LEVELS:
        fs = "obs" + pct
        resfile = os.path.join(RES, "nngblup_rep%d_feat%s_pr_pct%s.txt" % (r, fs, pct))
        mdir = os.path.join(RES, "mcmc_rep%d_feat%s_pr_pct%s" % (r, fs, pct))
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
        job, ex, wall, rss, porig, rr, scale = log_info(r, pct)
        assert scale != "" and rr == rf["num_features"], ("scaling line missing or r differs", r, pct, rr)
        print("%d,%s,%s,%s,%s,%d,%.10f,%.10f,%.10f,%.10f,%s,%s,%s,%s,%s,%s,%s,%s" % (
            r, fs, pct, rf["num_features"], rf["n_missing"], n_ok, acc, slope, mt - slope * me, me - mt,
            rf["accuracy_test"], job, ex, wall, rss, porig, rr, scale))
