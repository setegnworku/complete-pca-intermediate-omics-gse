"""Correlation between the EBVs of the original-feature run and of each PC representation, per data set.

Purpose : the "Correlation with original features" columns of Tables 1, 2 and 4 (mean and smallest r over data sets,
          validation individuals). Every EBV file is checked first: validation accuracy cor(EBV, tbv_m) and
          b = cov(tbv_m, EBV) / var(EBV) are recomputed and compared with the collected result of that run (tolerance
          1e-6). A comparison that involves a run failing its check is kept in the per-data-set file with its status and
          left out of the summary.
Inputs  : EBV_NonLinear.txt of every NN-MM run and tbv_m.txt of every data set (not distributed: the run outputs are
          large; the paths are set in the CONFIG block below), and the per-run result CSVs written by the collectors
          (01_zhao_data/compute_dispersion_v2.jl -> ../results/01_zhao_data/nnmm_per_run.csv;
          04_missing_omics/collect_obs.py and collect_pr.py; the Table 2 accuracy file).
Outputs : <OUT>/agreement_per_data_set.csv   one row per comparison and data set (blocks T1, T2, S3)
          <OUT>/ebv_file_checks.csv          the recomputed accuracy and b of every EBV file and its check
          <OUT>/agreement_summary.csv        mean, SE, smallest and largest r per scenario
          The committed files ../results/0X_*/agreement_per_*.csv are the NN-MM columns of agreement_per_data_set.csv.
Blocks  : T1 = complete records, data sets 1-20 (Table 1); T2 = p = 500, 1,000, 1,500, n = 500, seeds 1-3 (Table 2);
          S3 = 10-70% missing omics, data sets 1-10 (Table 4). Data sets 11-20 (S3) and p = 2,000 (T2):
          ebv_agreement_ds11to20_p2000.py.
Usage   : python ebv_agreement.py      (set the paths below, or the environment variables named there)
This is the script that produced the published correlations, with the input paths moved into the CONFIG block and the
blocks for analyses that are not in the paper removed (the in-scope rows were checked to be unchanged).
"""
import hashlib, os
import numpy as np
import pandas as pd

# ------------------------------------------------------------------ CONFIG (edit, or set the environment variables)
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
IN = os.environ.get("EBV_INPUTS", os.path.join(REPO, "work", "ebv_inputs"))


def P(var, *default):
    return os.environ.get(var, os.path.join(IN, *default))


RAW = P("RAW_EBV", "raw_ebv")                  # data sets 1-10: rep<r>_feat<fs>_pct<pct>.txt (copies of EBV_NonLinear.txt)
TBV10 = P("TBV10", "true_values")              # data sets 1-10: data<r>/full/tbv_m.txt
N1_STREAM_A = P("N1_STREAM_A", "n1", "rerun_stream.txt")   # clean EBVs of 6 reruns (see N1_CLEAN below)
N1_STREAM_B = P("N1_STREAM_B", "n1", "ds2_stream.txt")     # clean EBV of 1 rerun (data set 2, 75% PCA, 10% missing)
N1_CSV = P("N1_CSV", "n1", "jwas_dispersion_bias_accuracy_all_replicates_N1corrected.csv")  # arm 1 results, missing omics
MS = P("MISSING_SCALED", "missing_scaled")     # 50%: data/ebv/arm<2|3>_*_rep<r>_EBV_NonLinear.txt, results/three_arms_per_data_set.csv
                                               # 70%: data/levels/ebv/*, results/levels/three_arms_per_data_set_levels.csv
OBS = P("OBS_RESULTS", "missing_obs_results")  # collect_obs.py / collect_pr.py outputs (file names below)
OBS_FILES = os.environ.get("OBS_FILES", "obs_runs.csv").split(",")   # arm 2 (unscaled complete PCA)
PR_FILES = os.environ.get("PR_FILES", "pr_runs.csv").split(",")      # arm 3 (scaled complete PCA)
SPC = P("T2_ACCURACY", "table2_accuracy.csv")  # Table 2 runs: p, seed, representation, accuracy, dispersion_b, jobid, role
FETCH1 = P("FETCH1", "cluster1")               # EBVs copied from the first cluster:  zhao20/, missing_obs/
FETCH2 = P("FETCH2", "cluster2")               # EBVs copied from the second cluster: zhao20/, missing_obs/, scaling_p/
NNMM_PER_RUN = os.path.join(REPO, "results", "01_zhao_data", "nnmm_per_run.csv")
OUT = os.environ.get("OUT", os.path.join(HERE, "output", "ebv_agreement"))
# ------------------------------------------------------------------
TOL = 1e-6
VAL = slice(955, 1055)
REPR = {"full": "original", "100": "complete", "95": "95%", "75": "75%", "50": "50%"}
PCTS = {"0.10z": "10%", "0.30z": "30%", "0.50z": "50%", "0.70z": "70%"}
LEVEL_PCTS = ("0.70z",)                        # runs collected into missing_scaled/data/levels


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def ebv_lines(lines, n, what):
    """EBV_NonLinear.txt lines (header ID,EBV,PEV + n rows, IDs 1..n in order) -> EBV vector."""
    lines = [l for l in lines if l.strip()]
    assert lines[0].strip() == "ID,EBV,PEV", (what, lines[0])
    assert len(lines) == n + 1, (what, len(lines))
    d = np.array([[float(x) for x in l.split(",")[:2]] for l in lines[1:]])   # ID, EBV (PEV is not used; empty in one file)
    assert (d[:, 0] == np.arange(1, n + 1)).all(), (what, "IDs not 1..n")
    return d[:, 1]


def read_ebv(path, n=1055):
    raw = open(path, "rb").read()
    assert raw.count(b"\n") == n + 1, (path, raw.count(b"\n"), "lines, expected", n + 1)
    return ebv_lines(raw.decode().splitlines(), n, path), md5(path)


def read_vec(path, n=1055):
    v = np.array([float(x) for x in open(path).read().split()])
    assert len(v) == n, (path, len(v))
    return v


def parse_stream(path):
    """Extract stream of the reruns: '### <name>' blocks."""
    blocks, cur = {}, None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("###COUNT"):
            continue
        if line.startswith("### "):
            cur = line[4:].strip(); blocks[cur] = []
        elif cur is not None and line.strip():
            blocks[cur].append(line)
    return blocks


def stats(e, t, val):
    e, t = e[val], t[val]
    c = np.cov(t, e)
    return float(np.corrcoef(e, t)[0, 1]), float(c[0, 1] / c[1, 1])


# ------------------------------------------------------------------ references
nnmm = pd.read_csv(NNMM_PER_RUN)
REF_T1 = {(int(r.data_set), r.representation): (r.accuracy, r.dispersion_b) for r in nnmm.itertuples()}
n1c = pd.read_csv(N1_CSV, dtype={"featureset": str})
REF_N1 = {(int(r.replicate), r.featureset, r.pct): (r.accuracy, r.dispersion_slope) for r in n1c.itertuples()}


def collector(files):
    d = {}
    for f in files:
        for r in pd.read_csv(os.path.join(OBS, f), dtype={"pct": str}).itertuples():
            d[(int(r.replicate), r.pct)] = (r.accuracy, r.dispersion_slope, f)
    return d


REF_OBS = collector(OBS_FILES)        # arm 2
REF_PR = collector(PR_FILES)          # arm 3
ta = pd.read_csv(os.path.join(MS, "results", "three_arms_per_data_set.csv"))
ta = ta[ta.group == "validation"]
REF_3A = {(int(r.data_set), r.arm, "0.50z"): (r.accuracy, r.b, "three_arms_per_data_set.csv") for r in ta.itertuples()}
tl = pd.read_csv(os.path.join(MS, "results", "levels", "three_arms_per_data_set_levels.csv"))
tl = tl[(tl.group == "validation") & (tl.missing == "70%")]
for r in tl.itertuples():
    REF_3A[(int(r.data_set), r.arm, "0.70z")] = (r.accuracy, r.b, "three_arms_per_data_set_levels.csv")
spc = pd.read_csv(SPC)
REF_SP = {(int(r.p), int(r.seed), r.representation): (r.accuracy, r.dispersion_b, r.jobid, r.role)
          for r in spc.itertuples()}

# Clean EBVs of the 7 runs whose first saved EBV copy came from a damaged MCMC trace; they were rerun and the clean
# EBV_NonLinear.txt were extracted into two stream files, with the tbv_m used
STREAM_A = parse_stream(N1_STREAM_A)
STREAM_B = parse_stream(N1_STREAM_B)
N1_CLEAN = {(r, "100", "0.00"): (STREAM_A, f"mcmc_rep{r}_feat100_pct0.00/EBV_NonLinear.txt") for r in (3, 4, 5, 6, 9, 10)}
N1_CLEAN[(2, "75", "0.10z")] = (STREAM_B, "mcmc_rep2_feat75_pct0.10z1/EBV_NonLinear.txt")

# ------------------------------------------------------------------ tbv_m
TBV = {}


def tbv(r):
    if r not in TBV:
        p = (os.path.join(TBV10, f"data{r}", "full", "tbv_m.txt") if r <= 10 else
             os.path.join(FETCH2, "zhao20", f"tbv_m_data{r}.txt"))
        TBV[r] = read_vec(p)
    return TBV[r]


for r in (2, 3, 4, 5, 6, 9, 10):   # the tbv_m in the rerun stream equal the copies used here
    assert np.array_equal(np.array([float(x) for x in STREAM_A[f"tbv_m data{r}"]]), tbv(r)), r

# ------------------------------------------------------------------ runs
RUNS, CHECKS = {}, []


def check(label, ebv, t, val, refs, src, m5):
    """refs: list of (accuracy, b, source); the first is the reference, the others cross-checks."""
    acc, b = stats(ebv, t, val)
    if not refs:
        status, diff = "NO REFERENCE", np.nan
    else:
        diff = 0.0
        for (ra, rb, _) in refs:
            diff = max(diff, abs(acc - ra), abs(b - rb) if rb is not None else 0.0)
        status = "ok" if diff <= TOL else "FAIL"
    CHECKS.append(dict(run=label, source=src, md5=m5, n=len(ebv), accuracy=acc, b=b,
                       ref_accuracy=refs[0][0] if refs else "", ref_b=refs[0][1] if refs and refs[0][1] is not None else "",
                       reference=" + ".join(x[2] for x in refs), max_abs_diff=diff, status=status))
    return dict(ebv=ebv, acc=acc, b=b, status=status, src=src, label=label)


def run_ds(r, fs, pct):
    """Data sets 1-20: original features or PCs of all 1,055 individuals."""
    key = ("ds", r, fs, pct)
    if key in RUNS:
        return RUNS[key]
    label = f"ds{r} feat{fs} pct{pct}"
    if pct == "0.00":
        refs = [(*REF_T1[(r, REPR[fs])], "nnmm_per_run.csv")] if (r, REPR[fs]) in REF_T1 else []
    else:
        refs = [(*REF_N1[(r, fs, PCTS[pct])], "N1corrected.csv")] if (r, fs, PCTS[pct]) in REF_N1 else []
    if fs == "full" and (r, "arm1_original", pct) in REF_3A:
        refs.append(REF_3A[(r, "arm1_original", pct)])
    if (r, fs, pct) in N1_CLEAN:                        # clean EBV; the first saved copy is checked for the record only
        blocks, name = N1_CLEAN[(r, fs, pct)]
        rawp = os.path.join(RAW, f"rep{r}_feat{fs}_pct{pct}.txt")
        if os.path.exists(rawp):
            e0, m0 = read_ebv(rawp)
            check(label + " (first copy, NOT used: rerun)", e0, tbv(r), VAL, refs, os.path.basename(rawp), m0)
        lines = blocks[name]
        e = ebv_lines(lines, 1055, name)
        src = f"{'stream A' if blocks is STREAM_A else 'stream B'} :: {name}"
        m5 = hashlib.md5(("\n".join(lines) + "\n").encode()).hexdigest()
    elif r == 2 and fs == "100" and pct == "0.00":     # data set 2 complete PCA: the 5,000-sample rerun
        rawp = os.path.join(RAW, "rep2_feat100_pct0.00.txt")
        e0, m0 = read_ebv(rawp)
        check(label + " (first copy, NOT used: first run, 4,955 intact samples)", e0, tbv(r), VAL, refs,
              os.path.basename(rawp), m0)
        e, m5 = read_ebv(os.path.join(FETCH2, "zhao20", "mcmc_rep2_feat100_pct0.00.txt"))
        src = "cluster 2 jwas_experiment/results/mcmc_rep2_feat100_pct0.00/EBV_NonLinear.txt"
    elif r <= 10:
        p = os.path.join(RAW, f"rep{r}_feat{fs}_pct{pct}.txt")
        e, m5 = read_ebv(p); src = os.path.basename(p)
    else:
        cl, fd = ("cluster 1", FETCH1) if (r >= 17 and fs in ("100", "full")) else ("cluster 2", FETCH2)
        e, m5 = read_ebv(os.path.join(fd, "zhao20", f"mcmc_rep{r}_feat{fs}_pct{pct}.txt"))
        src = f"{cl} jwas_experiment/results/mcmc_rep{r}_feat{fs}_pct{pct}/EBV_NonLinear.txt"
    RUNS[key] = check(label, e, tbv(r), VAL, refs, src, m5)
    return RUNS[key]


def run_arm(arm, r, pct):
    """arm2 = complete PCA of the individuals with omics (unscaled); arm3 = the same, G and R x c = 1,200/r."""
    key = (arm, r, pct)
    if key in RUNS:
        return RUNS[key]
    armname = {"arm2": "arm2_unscaled", "arm3": "arm3_scaled"}[arm]
    p = src = None
    if pct == "0.50z":
        p = os.path.join(MS, "data", "ebv", f"{armname}_rep{r}_EBV_NonLinear.txt")
    elif pct in LEVEL_PCTS:
        p = os.path.join(MS, "data", "levels", "ebv", f"{armname}_rep{r}_pct{pct}_EBV_NonLinear.txt")
    elif arm == "arm2":                                 # 10% and 30%: copied from the cluster that ran it
        for cl, fd in (("cluster 1", FETCH1), ("cluster 2", FETCH2)):
            q = os.path.join(fd, "missing_obs", f"mcmc_rep{r}_featobs{pct}_pct{pct}.txt")
            if os.path.exists(q):
                p = q
                src = f"{cl} jwas_experiment/results/mcmc_rep{r}_featobs{pct}_pct{pct}/EBV_NonLinear.txt"
    if p is None or not os.path.exists(p):
        RUNS[key] = None
        return None
    src = src or os.path.basename(p)
    e, m5 = read_ebv(p)
    refs = []
    rc = (REF_OBS if arm == "arm2" else REF_PR).get((r, pct))
    if rc is not None:
        refs.append(rc)
    if (r, armname, pct) in REF_3A:
        refs.append(REF_3A[(r, armname, pct)])
    RUNS[key] = check(f"ds{r} {armname} pct{pct}", e, tbv(r), VAL, refs, src, m5)
    return RUNS[key]


def run_sp(p, s, rep):
    key = ("sp", p, s, rep)
    if key in RUNS:
        return RUNS[key]
    ra, rb, job, role = REF_SP[(p, s, rep)]
    lab = f"sp_p{p}_s{s}_{'full' if rep == 'original' else 'pca100'}_it5000_{role}"
    e, m5 = read_ebv(os.path.join(FETCH2, "scaling_p", f"mcmc_{lab}.txt"), n=500)
    t = read_vec(os.path.join(FETCH2, "scaling_p", f"tbv_m_p{p}_seed{s}_full.txt"), 500)
    assert np.array_equal(t, read_vec(os.path.join(FETCH2, "scaling_p", f"tbv_m_p{p}_seed{s}_pca100.txt"), 500))
    src = f"results/p{p}/seed{s}/nnmm_*/mcmc_{lab}/EBV_NonLinear.txt (job {job})"
    RUNS[key] = check(f"p{p} seed{s} {rep}", e, t, slice(400, 500), [(ra, rb, "Table 2 accuracy file")], src, m5)
    return RUNS[key]


# ------------------------------------------------------------------ comparisons
ROWS = []


def compare(block, scenario, design, rep_b, rep_a, scaled, ds, A, B, note=""):
    if A is None or B is None:
        return
    ea, eb = A["ebv"], B["ebv"]
    val = slice(400, 500) if len(ea) == 500 else VAL
    ok = A["status"] == "ok" and B["status"] == "ok"
    ROWS.append(dict(block=block, scenario=scenario, design=design, representation=rep_b, reference=rep_a,
                     scaled=scaled, data_set=ds, n_validation=val.stop - val.start, n_all=len(ea),
                     r_validation=float(np.corrcoef(ea[val], eb[val])[0, 1]), r_all=float(np.corrcoef(ea, eb)[0, 1]),
                     accuracy_A=A["acc"], b_A=A["b"], accuracy_B=B["acc"], b_B=B["b"],
                     check_A=A["status"], check_B=B["status"], in_summary="yes" if ok else "no",
                     run_A=A["label"], run_B=B["label"], source_A=A["src"], source_B=B["src"], note=note))


LAB = {"100": "complete PCA", "95": "95% PCA", "75": "75% PCA", "50": "50% PCA"}
ORIG = "original features (NN-MM)"
ARM1 = "original features, arm 1 (NN-MM)"
PCA_ALL = "PCA of all 1,055 individuals"
PCA_OBS = "PCA of the individuals with omics"

# T1: complete records, data sets 1-20 (Table 1)
for r in range(1, 21):
    A = run_ds(r, "full", "0.00")
    for fs in ("100", "95", "75", "50"):
        compare("T1", "complete records", PCA_ALL, LAB[fs], ORIG, "no", r, A, run_ds(r, fs, "0.00"))

# T2: p > n (n = 500), 3 seeds per p (Table 2)
for p in (500, 1000, 1500):
    for s in (1, 2, 3):
        compare("T2", f"p={p}", "n = 500 (seed = data set)", "complete PCA", ORIG, "no", s,
                run_sp(p, s, "original"), run_sp(p, s, "complete_pca"), note=f"seed {s}")

# S3: missing omics 10-70%, data sets 1-10 (Table 4)
for pct in ("0.10z", "0.30z", "0.50z", "0.70z"):
    for r in range(1, 11):
        a1, a2 = run_ds(r, "full", pct), run_arm("arm2", r, pct)
        a3 = run_arm("arm3", r, pct) if pct in ("0.50z",) + LEVEL_PCTS else None
        sc = f"missing {PCTS[pct]}"
        compare("S3", sc, PCA_OBS, "complete PCA", ARM1, "no", r, a1, a2)
        compare("S3", sc, PCA_OBS, "scaled complete PCA", ARM1, "yes (c = 1,200/r)", r, a1, a3)
        compare("S3", sc, PCA_OBS, "scaled complete PCA", "complete PCA, unscaled, arm 2 (NN-MM)", "yes vs no", r, a2, a3)

# ------------------------------------------------------------------ outputs
os.makedirs(OUT, exist_ok=True)
per = pd.DataFrame(ROWS)
per.to_csv(os.path.join(OUT, "agreement_per_data_set.csv"), index=False)
pd.DataFrame(CHECKS).to_csv(os.path.join(OUT, "ebv_file_checks.csv"), index=False)

ok = per[per.in_summary == "yes"]
keys = ["block", "scenario", "design", "representation", "reference", "scaled"]
summ = []
for k, g in ok.groupby(keys, sort=False):
    rv = g.r_validation
    se = float(rv.std(ddof=1) / np.sqrt(len(rv))) if len(rv) > 1 else np.nan
    summ.append(dict(zip(keys, k), n=len(g), mean_r_validation=rv.mean(), se_r_validation=se, min_r_validation=rv.min(),
                     max_r_validation=rv.max(), mean_r_all=g.r_all.mean(), min_r_all=g.r_all.min(),
                     max_r_all=g.r_all.max(), data_sets=" ".join(str(x) for x in g.data_set),
                     note="data sets = seeds" if k[0] == "T2" else ""))
pd.DataFrame(summ).to_csv(os.path.join(OUT, "agreement_summary.csv"), index=False)

used_bad = [c for c in CHECKS if c["status"] != "ok" and "NOT used" not in c["run"]]
print(f"{len(CHECKS)} EBV checks, {sum(c['status'] == 'ok' for c in CHECKS)} ok; used runs not ok: {len(used_bad)}")
for c in CHECKS:
    if c["status"] != "ok":
        print("  ", c["status"], "|", c["run"], "|", c["max_abs_diff"])
print("max |diff| over used runs:", max(c["max_abs_diff"] for c in CHECKS if "NOT used" not in c["run"] and c["status"] == "ok"))
print(f"{len(per)} comparisons, {len(ok)} in the summary")
pd.set_option("display.width", 250)
print(pd.DataFrame(summ)[["block", "scenario", "representation", "reference", "n", "mean_r_validation",
                          "min_r_validation"]].to_string(index=False))
