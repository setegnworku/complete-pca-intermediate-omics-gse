"""Collect the missing-omics runs of data sets 11-20 (10, 30, 50 and 70% missing): accuracy and b per data set, representation
and group, from the packages written by pack_runs.sh (one package folder per cluster).

Representations (data set r, Zhao et al.'s mask r, 5,000 iterations, seed 123, as for data sets 1-10):
  arm1_original  featureset full: the 1,200 original features; the masked omics are sampled by JWAS
                 (../01_zhao_data/nngblup_features.jl)
  arm2_unscaled  featureset obs<pct>: complete PCA from the individuals with omics (pca_observed.jl), G and R of a single feature
  arm3_scaled    featureset obs<pct>_pr: as arm 2 with G and R x 1,200 / r (nngblup_features_pr.jl), 50% and 70%
Groups: validation = individuals 956-1055 (100; Table 4); training_no_omics = the masked individuals of mask r (50% and 70%;
  computed, not reported in the paper).
Statistics (as for data sets 1-10): EBV = JWAS posterior mean (EBV_NonLinear.txt); accuracy = cor(EBV, tbv_m);
  b = OLS slope of tbv_m on EBV.
Checks: md5 of every copied file = manifest; 5,000 complete sample rows x 1,055 columns; julia_exit = 0; recomputed validation
  accuracy = JWAS accuracy_test (1e-8); n_missing = mask size; features 1,200 (arm 1) or individuals with omics - 1 (arms 2, 3);
  arm 3 scaling line p_orig 1,200, r = features, scale = 1,200 / r; tbv_m and masks md5-identical in every package and to the
  masks given here; no run in two packages.
Inputs : PACKAGES  comma-separated package folders (each: manifest.csv, ebv/, result_files/, tbv/, md5_inputs.txt)
         MASKS     folder with Zhao et al.'s masks missingIndex.rep<r>.pct0.<10|30|50|70>z.txt (../01_zhao_data/download_zhao_data.sh)
Output : <OUT>/ds11to20_per_data_set.csv  (missing, data_set, arm, group, accuracy, b): its validation rows are the data
         set 11-20 rows of ../results/04_missing_omics/nnmm_per_data_set.csv
Usage  : PACKAGES=pkg1,pkg2 MASKS=<work>/jwas_experiment/masks python collect_ds11to20.py
This is the script that collected the data set 11-20 results, with the input paths moved into the CONFIG block and parts that
are not used in the paper removed.
"""
import hashlib
import os
import re

import numpy as np
import pandas as pd

# ------------------------------------------------------------------ CONFIG (edit, or set the environment variables)
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PACKAGES = os.environ.get("PACKAGES", os.path.join(REPO, "work", "packages_ds11to20")).split(",")
MASKS = os.environ.get("MASKS", os.path.join(REPO, "work", "jwas_experiment", "masks"))
OUT = os.environ.get("OUT", os.path.join(HERE, "output"))
# ------------------------------------------------------------------
VAL = np.arange(955, 1055)
LEVELS = {"0.10z": ("10%", 95, 959), "0.30z": ("30%", 286, 768), "0.50z": ("50%", 477, 577), "0.70z": ("70%", 668, 386)}
TRAINING_LEVELS = ("50%", "70%")       # training individuals without omics: 50% and 70% only


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def read_ebv(path):
    d = pd.read_csv(path)
    assert list(d.columns) == ["ID", "EBV", "PEV"] and len(d) == 1055 and (d.ID.values == np.arange(1, 1056)).all(), path
    return d.EBV.values


def acc_b(e, t):
    e0, t0 = e - e.mean(), t - t.mean()
    return float(np.corrcoef(e, t)[0, 1]), float((e0 * t0).sum() / (e0 ** 2).sum())


def load_mask(path, n):
    m = np.loadtxt(path, dtype=int).reshape(-1) - 1
    assert len(m) == n and len(set(m)) == n and m.min() >= 0 and m.max() < 955, (path, len(m))
    return np.sort(m)


# ---------- inputs ----------
tbv_md5, cl_mask_md5 = {}, {}
for c in PACKAGES:
    for line in open(os.path.join(c, "md5_inputs.txt")):
        h, f = line.split()
        if f.endswith("_tbv_m.txt"):
            assert tbv_md5.setdefault(f, h) == h, ("tbv_m differs between packages", f)
        else:
            cl_mask_md5.setdefault(f, set()).add(h)
for r in range(11, 21):
    f = "data%d_tbv_m.txt" % r
    for c in PACKAGES:
        assert md5(os.path.join(c, "tbv", f)) == tbv_md5[f]
for f, hs in cl_mask_md5.items():
    if os.path.isfile(os.path.join(MASKS, f)):
        assert hs == {md5(os.path.join(MASKS, f))}, ("package mask differs from MASKS", f, hs)

tags = {}
for c in PACKAGES:
    man = pd.read_csv(os.path.join(c, "manifest.csv"), dtype=str, keep_default_na=False)
    for _, q in man.iterrows():
        assert q.tag not in tags, ("run in two packages", q.tag)
        tags[q.tag] = (c, q)

rows = []
pat = re.compile(r"^rep(\d+)_feat(full|obs(0\.\d\dz)(_pr)?)_pct(0\.\d\dz)$")
for tag in sorted(tags):
    c, q = tags[tag]
    mm = pat.match(tag)
    assert mm, tag
    r, fs, fpct, pr, pct = int(mm.group(1)), mm.group(2), mm.group(3), mm.group(4), mm.group(5)
    if pct not in LEVELS:
        continue                                   # other levels: not in the paper
    assert 11 <= r <= 20 and (fs == "full" or fpct == pct), tag
    arm = "arm1_original" if fs == "full" else ("arm3_scaled" if pr else "arm2_unscaled")
    lab, nmask, npc = LEVELS[pct]
    ebvf = os.path.join(c, "ebv", tag + "_EBV_NonLinear.txt")
    resf = os.path.join(c, "result_files", tag + ".txt")
    assert md5(ebvf) == q.ebv_md5 and md5(resf) == q.result_md5, tag
    assert q.trace_rows == "5000" and q.trace_cols == "1055" and q.julia_exit == "0", (tag, q.trace_rows, q.trace_cols)
    rl = pd.read_csv(resf).iloc[-1]
    assert int(rl.n_missing) == nmask, (tag, rl.n_missing)
    assert int(rl.num_features) == (1200 if arm == "arm1_original" else npc), (tag, rl.num_features)
    if arm == "arm3_scaled":
        s = dict(x.split("=") for x in q.pr_scaling.split(";"))
        assert int(s["p_orig"]) == 1200 and int(s["r"]) == npc and abs(float(s["scale"]) - 1200 / npc) < 1e-6, (tag, s)
    m = load_mask(os.path.join(MASKS, "missingIndex.rep%d.pct%s.txt" % (r, pct)), nmask)
    t = np.loadtxt(os.path.join(c, "tbv", "data%d_tbv_m.txt" % r))
    assert t.shape == (1055,)
    e = read_ebv(ebvf)
    for g, idx in (("validation", VAL), ("training_no_omics", m)):
        a, b = acc_b(e[idx], t[idx])
        if g == "validation":
            assert abs(a - float(rl.accuracy_test)) < 1e-8, (tag, a, rl.accuracy_test)
        elif lab not in TRAINING_LEVELS:
            continue
        rows.append(dict(missing=lab, data_set=r, arm=arm, group=g, accuracy=a, b=b))

per = pd.DataFrame(rows)
assert not per.duplicated(["missing", "data_set", "arm", "group"]).any()
n_exp = 4 * 10 * 2 + 2 * 10 + 2 * 10 * 3      # validation: arms 1-2 at 4 levels, arm 3 at 2; training: 3 arms at 2 levels
assert len(per) == n_exp, (len(per), n_exp)
order = {v[0]: i for i, v in enumerate(LEVELS.values())}
aorder = {"arm1_original": 0, "arm2_unscaled": 1, "arm3_scaled": 2}
key = lambda s: s.map(order) if s.name == "missing" else (s.map(aorder) if s.name == "arm" else s)
os.makedirs(OUT, exist_ok=True)
per.sort_values(["missing", "data_set", "arm", "group"], key=key).to_csv(os.path.join(OUT, "ds11to20_per_data_set.csv"),
                                                                         index=False)
print("rows written:", len(per), "->", os.path.join(OUT, "ds11to20_per_data_set.csv"))
print("all checks passed")
