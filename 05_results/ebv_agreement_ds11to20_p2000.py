"""Correlation of predictions with the original features, added for the 20-data-set Table 4 and the p = 2,000 rows of Table 2:
  S3 = missing omics 10-70%, data sets 11-20 (data sets 1-10: ebv_agreement.py, block S3), and
  T2 = p = 2,000, n = 500, seeds 1-3 (p = 500-1,500: ebv_agreement.py, block T2).
Same statistics as ebv_agreement.py: r_validation = correlation of the two EBV vectors in the validation individuals
(956-1055; Table 2 populations: 401-500). Every EBV file is checked first: accuracy cor(EBV, tbv_m) and b = cov(tbv_m, EBV) /
var(EBV) are recomputed and compared with the collected result of that run (tolerance 1e-6).
Inputs : PACKAGES     comma-separated package folders of ../04_missing_omics/pack_runs.sh (EBVs and tbv_m, data sets 11-20)
         DS11_PER     ../04_missing_omics/collect_ds11to20.py output (accuracy and b per run)
         P2000_EBV    folder with mcmc_sp_p2000_s<seed>_<full|pca100>_it5000_<timed|acc>.txt (copies of EBV_NonLinear.txt of
                      the p = 2,000 runs) and tbv_m_p2000_seed<seed>_<full|pca100>.txt
         T2_ACCURACY  per-run table of the Table 2 runs (p, seed, representation, chain, role, status, accuracy, dispersion_b)
Outputs: <OUT>/agreement_ds11to20.csv   = the data set 11-20 rows of ../results/04_missing_omics/agreement_per_data_set.csv
         <OUT>/agreement_p2000.csv      = the p = 2,000 rows of ../results/02_simulation_p_gt_n/agreement_per_replicate.csv
Usage  : set the paths below (or the environment variables), then python ebv_agreement_ds11to20_p2000.py
This is the script that produced these correlations, with the input paths moved into the CONFIG block and its self-tests
(which reproduced the existing rows for 70% missing, data sets 1-10, and for p = 1,500 to 1e-12 from local copies) left out.
"""
import os
import numpy as np
import pandas as pd

# ------------------------------------------------------------------ CONFIG (edit, or set the environment variables)
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
IN = os.environ.get("EBV_INPUTS", os.path.join(REPO, "work", "ebv_inputs"))
PACKAGES = os.environ.get("PACKAGES", os.path.join(REPO, "work", "packages_ds11to20")).split(",")
DS11_PER = os.environ.get("DS11_PER", os.path.join(REPO, "04_missing_omics", "output", "ds11to20_per_data_set.csv"))
P2K = os.environ.get("P2000_EBV", os.path.join(IN, "p2000"))
SPC = os.environ.get("T2_ACCURACY", os.path.join(IN, "table2_accuracy.csv"))
OUT = os.environ.get("OUT", os.path.join(HERE, "output", "ebv_agreement"))
# ------------------------------------------------------------------
TOL = 1e-6
VAL = slice(955, 1055); VAL5 = slice(400, 500)
PCTS = {"0.10z": "10%", "0.30z": "30%", "0.50z": "50%", "0.70z": "70%"}


def read_ebv(path, n):
    lines = [l for l in open(path).read().splitlines() if l.strip()]
    assert lines[0].strip() == "ID,EBV,PEV" and len(lines) == n + 1, path
    d = np.array([[float(x) for x in l.split(",")[:2]] for l in lines[1:]])
    assert (d[:, 0] == np.arange(1, n + 1)).all(), path
    return d[:, 1]


def read_vec(path, n):
    v = np.array([float(x) for x in open(path).read().split()]); assert len(v) == n, path
    return v


def stats(e, t, val):                       # identical to ebv_agreement.py
    e, t = e[val], t[val]
    c = np.cov(t, e)
    return float(np.corrcoef(e, t)[0, 1]), float(c[0, 1] / c[1, 1])


def run(label, e, t, val, ref):
    acc, b = stats(e, t, val)
    diff = max(abs(acc - ref[0]), abs(b - ref[1]))
    assert diff <= TOL, (label, diff)
    return dict(ebv=e, acc=acc, b=b, status="ok", label=label)


ROWS = []


def compare(block, scenario, rep_b, rep_a, scaled, ds, A, B):
    ea, eb = A["ebv"], B["ebv"]
    val = VAL5 if len(ea) == 500 else VAL
    ROWS.append(dict(block=block, scenario=scenario, representation=rep_b, reference=rep_a, data_set=ds, scaled=scaled,
                     n_validation=val.stop - val.start, r_validation=float(np.corrcoef(ea[val], eb[val])[0, 1]),
                     accuracy_A=A["acc"], b_A=A["b"], accuracy_B=B["acc"], b_B=B["b"], check_A=A["status"],
                     check_B=B["status"], run_A=A["label"], run_B=B["label"]))


# ---------------- S3, data sets 11-20
per = pd.read_csv(DS11_PER)
per = per[per.group == "validation"]
loc = {}
for c in PACKAGES:
    for f in os.listdir(os.path.join(c, "ebv")):
        loc[f.replace("_EBV_NonLinear.txt", "")] = c
ARM1 = "original features, arm 1 (NN-MM)"
for pct in PCTS:
    for r in range(11, 21):
        t = read_vec(os.path.join(PACKAGES[0], "tbv", f"data{r}_tbv_m.txt"), 1055)
        res = {}
        for arm, tag, lab in (("arm1_original", f"rep{r}_featfull_pct{pct}", f"ds{r} featfull pct{pct}"),
                              ("arm2_unscaled", f"rep{r}_featobs{pct}_pct{pct}", f"ds{r} arm2_unscaled pct{pct}"),
                              ("arm3_scaled", f"rep{r}_featobs{pct}_pr_pct{pct}", f"ds{r} arm3_scaled pct{pct}")):
            if tag not in loc:
                continue
            q = per[(per.missing == PCTS[pct]) & (per.data_set == r) & (per.arm == arm)].iloc[0]
            res[arm] = run(lab, read_ebv(os.path.join(loc[tag], "ebv", tag + "_EBV_NonLinear.txt"), 1055), t, VAL,
                           (q.accuracy, q.b))
        assert set(res) >= {"arm1_original", "arm2_unscaled"}, (r, pct)
        sc = f"missing {PCTS[pct]}"
        compare("S3", sc, "complete PCA", ARM1, "no", r, res["arm1_original"], res["arm2_unscaled"])
        if "arm3_scaled" in res:
            compare("S3", sc, "scaled complete PCA", ARM1, "yes (c = 1,200/r)", r, res["arm1_original"], res["arm3_scaled"])
            compare("S3", sc, "scaled complete PCA", "complete PCA, unscaled, arm 2 (NN-MM)", "yes vs no", r,
                    res["arm2_unscaled"], res["arm3_scaled"])
s3 = pd.DataFrame(ROWS); ROWS.clear()
assert len(s3) == 80, len(s3)

# ---------------- T2, p = 2,000
sp = pd.read_csv(SPC); sp = sp[(sp.p == 2000) & (sp.chain == 5000) & (sp.status == "finished")]
for s in (1, 2, 3):
    role = "timed" if s == 1 else "acc"
    t = read_vec(os.path.join(P2K, f"tbv_m_p2000_seed{s}_full.txt"), 500)
    assert np.array_equal(t, read_vec(os.path.join(P2K, f"tbv_m_p2000_seed{s}_pca100.txt"), 500))
    rr = {}
    for rep, rn in (("full", "original"), ("pca100", "complete_pca")):
        q = sp[(sp.seed == s) & (sp.representation == rep) & (sp.role == role)]; assert len(q) == 1, (s, rep)
        q = q.iloc[0]
        rr[rn] = run(f"p2000 seed{s} {rn}", read_ebv(os.path.join(P2K, f"mcmc_sp_p2000_s{s}_{rep}_it5000_{role}.txt"), 500),
                     t, VAL5, (q.accuracy, q.dispersion_b))
    compare("T2", "p=2000", "complete PCA", "original features (NN-MM)", None, s, rr["original"], rr["complete_pca"])
t2 = pd.DataFrame(ROWS).drop(columns="scaled")
assert len(t2) == 3

os.makedirs(OUT, exist_ok=True)
s3.to_csv(os.path.join(OUT, "agreement_ds11to20.csv"), index=False)
t2.to_csv(os.path.join(OUT, "agreement_p2000.csv"), index=False)
pd.set_option("display.width", 200)
print(pd.concat([s3, t2]).groupby(["block", "scenario", "representation", "reference"]).r_validation
      .agg(["size", "mean", "min"]).round(4).to_string())
print("written:", os.path.join(OUT, "agreement_ds11to20.csv"), len(s3), "rows;", os.path.join(OUT, "agreement_p2000.csv"),
      len(t2), "rows; all EBV checks ok")
