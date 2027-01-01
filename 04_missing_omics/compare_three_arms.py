"""50% missing omics: original features vs complete PCA vs scaled complete PCA, per data set and group.

Purpose : accuracy and b of the three representations for the validation individuals (Table 4 at 50%, data sets 1-10);
          the script also computes them for the training individuals without omics (not reported in the paper).
Arms    : (same data set r, same Zhao mask r, 477 training individuals without omics, same JWAS settings)
  arm1_original   1,200 original features, masked omics sampled by JWAS
  arm2_unscaled   complete PCA from the individuals with omics (r = 577 PCs), G = 1.22, R = 0.78 per PC node
  arm3_scaled     as arm 2, G and R of every PC node multiplied by c = 1,200 / r   (nngblup_features_pr.jl)
Groups  : validation = individuals 956-1055 (100; have omics, phenotype masked);
          training_no_omics = the masked training individuals of mask r (477 at 50%)
Statistics (as collect_obs.py / collect_pr.py): accuracy = cor(EBV, tbv_m); b = OLS slope of tbv_m on EBV.
EBV = JWAS posterior mean of the mediated breeding value (EBV_NonLinear.txt).
Checks  : the validation accuracy equals JWAS's accuracy_test of the run, and accuracy and b equal the per-run
          collectors (compute_dispersion_v2.jl results for arm 1, collect_obs.py, collect_pr.py), to 1e-8.
Inputs  : set in the CONFIG block (EBV files and result files of the runs are not distributed).
Outputs : <OUT>/three_arms_per_data_set.csv, differences_vs_original.csv, paired_summary.csv, ebv_files_md5.csv
          (the validation rows of three_arms_per_data_set.csv are the 50% rows of ../results/04_missing_omics/nnmm_per_data_set.csv)
Usage   : python compare_three_arms.py
This is the script that produced these numbers, with the input paths moved into the CONFIG block and two parts that
are not used in the paper removed (run time and memory per cluster node; a decision rule).
"""
import os
import glob
import hashlib
import numpy as np
import pandas as pd
from scipy import stats as st

# ------------------------------------------------------------------ CONFIG (edit, or set the environment variables)
HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("THREE_ARM_INPUTS", os.path.join(HERE, "..", "work", "three_arms"))
EBV = os.environ.get("ARM23_EBV", os.path.join(IN, "ebv"))                  # arm<2|3>_*_rep<r>_EBV_NonLinear.txt
RESF = os.environ.get("RESULT_FILES", os.path.join(IN, "result_files"))     # <arm>_rep<r>_*.txt (JWAS result lines)
ARM1_EBV = os.environ.get("ARM1_EBV", os.path.join(IN, "arm1_ebv"))        # rep<r>_featfull_pct0.50z.txt
N1CSV = os.environ.get("ARM1_RESULTS", os.path.join(IN, "arm1_results.csv"))  # replicate, featureset, pct, accuracy, dispersion_slope
OBSRES = os.environ.get("OBS_RESULTS", os.path.join(IN, "obs_results"))    # collect_obs.py outputs
OBS_FILES = os.environ.get("OBS_FILES", "obs_runs.csv").split(",")
PR_GLOB = os.environ.get("PR_GLOB", os.path.join(IN, "pr_results", "pr_runs_*.csv"))   # collect_pr.py outputs
DATADIRS = os.environ.get("DATADIRS", os.path.join(HERE, "..", "work", "pca_experiment", "data")).split(os.pathsep)
MASKDIR = os.environ.get("MASKDIR", os.path.join(IN, "masks"))             # missingIndex.pct0.5.rep<r>.txt (Zhao's names)
MD5LIST = os.environ.get("MD5LIST", "")                                     # optional: md5sum list of the cluster copies
OUT = os.environ.get("OUT", os.path.join(HERE, "output"))
# ------------------------------------------------------------------
VAL = np.arange(955, 1055)
cl_md5 = {f: h for h, f in (l.split() for l in open(MD5LIST) if l.strip())} if MD5LIST else {}


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def read_ebv(path):
    d = pd.read_csv(path)
    assert list(d.columns) == ["ID", "EBV", "PEV"] and len(d) == 1055 and (d.ID.values == np.arange(1, 1056)).all(), path
    return d.EBV.values


def tbv_m(r):
    for D in DATADIRS:
        f = os.path.join(D, "data%d" % r, "tbv_m.txt")
        if os.path.isfile(f):
            if cl_md5:
                assert md5(f) == cl_md5["pca_experiment/data/data%d/tbv_m.txt" % r], f
            return np.loadtxt(f)
    raise FileNotFoundError(r)


def mask(r):
    f = os.path.join(MASKDIR, "missingIndex.pct0.5.rep%d.txt" % r)
    if cl_md5:
        assert md5(f) == cl_md5["jwas_experiment/masks/missingIndex.rep%d.pct0.50z.txt" % r], f
    m = np.loadtxt(f, dtype=int).reshape(-1) - 1
    assert len(m) == 477 and len(set(m)) == 477 and m.min() >= 0 and m.max() < 955
    return np.sort(m)


def acc_b(e, t):
    e0, t0 = e - e.mean(), t - t.mean()
    return float(np.corrcoef(e, t)[0, 1]), float((e0 * t0).sum() / (e0 ** 2).sum())


def one_file(pattern):
    f = glob.glob(os.path.join(RESF, pattern))
    assert len(f) == 1, (pattern, f)
    return f[0]


reps = sorted(int(os.path.basename(f).split("_rep")[1].split("_")[0])
              for f in glob.glob(os.path.join(EBV, "arm3_scaled_rep*_EBV_NonLinear.txt")))
n1 = pd.read_csv(N1CSV, dtype={"featureset": str})
n1 = n1[(n1.featureset == "full") & (n1.pct == "50%")].set_index("replicate")
obs = pd.concat([pd.read_csv(os.path.join(OBSRES, f), dtype={"pct": str}) for f in OBS_FILES])
obs = obs[obs.pct == "0.50z"].set_index("replicate")
pr = pd.concat([pd.read_csv(f, dtype={"pct": str}) for f in glob.glob(PR_GLOB)])
pr = pr.set_index("replicate")
assert not pr.index.duplicated().any() and not obs.index.duplicated().any()

rows, diffs, files = [], [], []
for r in reps:
    t, m = tbv_m(r), mask(r)
    paths = {"arm1_original": os.path.join(ARM1_EBV, "rep%d_featfull_pct0.50z.txt" % r),
             "arm2_unscaled": os.path.join(EBV, "arm2_unscaled_rep%d_EBV_NonLinear.txt" % r),
             "arm3_scaled": os.path.join(EBV, "arm3_scaled_rep%d_EBV_NonLinear.txt" % r)}
    e = {a: read_ebv(p) for a, p in paths.items()}
    for a, p in paths.items():
        files.append(dict(data_set=r, arm=a, ebv_file=os.path.basename(p), md5=md5(p)))
    # cross-checks against the per-run records (validation individuals)
    jw = {a: float(pd.read_csv(one_file("%s_rep%d_*.txt" % (a, r))).accuracy_test.iloc[-1]) for a in paths}
    ref = {"arm1_original": (n1.loc[r, "accuracy"], n1.loc[r, "dispersion_slope"]),
           "arm2_unscaled": (obs.loc[r, "accuracy"], obs.loc[r, "dispersion_slope"]),
           "arm3_scaled": (pr.loc[r, "accuracy"], pr.loc[r, "dispersion_slope"])}
    st_ = {}
    for a in paths:
        for g, idx in (("validation", VAL), ("training_no_omics", m)):
            ac, b = acc_b(e[a][idx], t[idx])
            st_[a, g] = (ac, b)
            rows.append(dict(data_set=r, arm=a, group=g, n=len(idx), accuracy=ac, b=b))
        ac, b = st_[a, "validation"]
        assert abs(ac - jw[a]) < 1e-8, (r, a, "accuracy differs from JWAS accuracy_test", ac, jw[a])
        assert abs(ac - ref[a][0]) < 1e-8 and abs(b - ref[a][1]) < 1e-8, (r, a, "differs from collector", ac, b, ref[a])
    for g in ("validation", "training_no_omics"):
        a1, a2, a3 = st_["arm1_original", g], st_["arm2_unscaled", g], st_["arm3_scaled", g]
        diffs.append(dict(data_set=r, group=g,
                          d_acc_arm2_minus_arm1=a2[0] - a1[0], d_acc_arm3_minus_arm1=a3[0] - a1[0],
                          d_acc_arm3_minus_arm2=a3[0] - a2[0],
                          d_b_arm2_minus_arm1=a2[1] - a1[1], d_b_arm3_minus_arm1=a3[1] - a1[1],
                          d_b_arm3_minus_arm2=a3[1] - a2[1]))

os.makedirs(OUT, exist_ok=True)
per = pd.DataFrame(rows); per.to_csv(os.path.join(OUT, "three_arms_per_data_set.csv"), index=False)
dif = pd.DataFrame(diffs); dif.to_csv(os.path.join(OUT, "differences_vs_original.csv"), index=False)
pd.DataFrame(files).to_csv(os.path.join(OUT, "ebv_files_md5.csv"), index=False)

if len(reps) >= 3:
    summ = []
    for g in ("validation", "training_no_omics"):
        x = dif[dif.group == g]
        for col in [c for c in dif.columns if c.startswith("d_")]:
            v = x[col].values
            summ.append(dict(group=g, difference=col, n_data_sets=len(v), mean=v.mean(), se=v.std(ddof=1) / np.sqrt(len(v)),
                             paired_t_p=float(st.ttest_1samp(v, 0).pvalue), n_negative=int((v < 0).sum()),
                             min=v.min(), max=v.max()))
    pd.DataFrame(summ).to_csv(os.path.join(OUT, "paired_summary.csv"), index=False)

pd.set_option("display.width", 250)
print("data sets:", reps)
print(per.pivot_table(index=["group", "data_set"], columns="arm", values=["accuracy", "b"]).round(4).to_string())
print()
print(dif.round(4).to_string(index=False))
