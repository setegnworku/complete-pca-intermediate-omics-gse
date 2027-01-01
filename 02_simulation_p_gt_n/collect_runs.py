# Purpose : one row per NN-MM run folder of Table 2, read-only from the files each run wrote (wall time, peak memory,
#           node, and whether other jobs shared the node).
# Inputs  : per $WORK/p_gt_n/results/p<P>/seed<S>/nnmm_<rep>_it<chain>_<role>/:
#             run.time       GNU time: wall, peak RSS, CPU %          (missing while the run is going)
#             node_load.txt  every 5 min: load averages and running jobs on the node (timed runs)
#           and $WORK/p_gt_n/logs/*.out for the job id, node, CPU model and "jwas exit=".
# Output  : $WORK/p_gt_n/results/p_gt_n_runs.csv (or $OUT); its rows for p = 500, 1,000, 1,500, 2,000 are
#           ../results/02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv.
# Usage   : WORK=<work directory> python3 collect_runs.py
# Accuracy and b of these runs are recomputed from the EBV files by 05_results/ebv_agreement.py.
import csv, glob, os, re

BASE = os.path.join(os.environ.get("WORK", os.path.expanduser("~/complete-pca-work")), "p_gt_n")
OUT = os.environ.get("OUT", os.path.join(BASE, "results", "p_gt_n_runs.csv"))

def wall_sec(s):
    parts = [float(x) for x in s.split(":")]
    sec = 0.0
    for x in parts:
        sec = sec * 60 + x
    return sec

# job logs
logs = {}
for f in glob.glob(os.path.join(BASE, "logs", "*.out")):
    txt = open(f, errors="replace").read()
    m = re.search(r"node=(\S+) job=(\d+) p=(\d+) seed=(\d+) rep=(\S+) chain=(\d+) role=(\S+) cpus=(\S+) node_cpus_allocated=(\S+)", txt)
    if not m:
        continue
    node, job, p, seed, rep, chain, role, cpus, alloc = m.groups()
    cpu = re.search(r"Model name:\s*(.+)", txt)
    ex = re.search(r"jwas exit=(\d+)", txt)
    mc = re.search(r"mcmc folder before clean-up: (\S+)", txt)
    key = (int(p), int(seed), rep, int(chain), role)
    rec = dict(jobid=int(job), node=node, cpu_model=cpu.group(1).strip() if cpu else "", cpus=cpus,
               jwas_exit=ex.group(1) if ex else "", mcmc_size_before_cleanup=mc.group(1) if mc else "")
    # keep the job that finished; among several, the latest
    old = logs.get(key)
    if old is None or (rec["jwas_exit"] != "" and (old["jwas_exit"] == "" or rec["jobid"] > old["jobid"])) \
            or (rec["jwas_exit"] == "" and old["jwas_exit"] == "" and rec["jobid"] > old["jobid"]):
        logs[key] = rec

rows = []
for d in sorted(glob.glob(os.path.join(BASE, "results", "p*", "seed*", "nnmm_*_it*_*"))):
    m = re.search(r"p(\d+)/seed(\d+)/nnmm_(\w+?)_it(\d+)_(\w+)$", d)
    if not m:
        continue
    p, seed, rep, chain, role = int(m.group(1)), int(m.group(2)), m.group(3), int(m.group(4)), m.group(5)
    r = dict(p=p, seed=seed, representation=rep, chain=chain, role=role)
    r.update(logs.get((p, seed, rep, chain, role), dict(jobid="", node="", cpu_model="", cpus="", jwas_exit="", mcmc_size_before_cleanup="")))
    # GNU time
    # GNU time opens run.time when the run starts and fills it at the end, so "finished" needs a parsed wall time
    tf = os.path.join(d, "run.time")
    r["wall_sec"] = r["peak_rss_kB"] = r["cpu_pct"] = ""
    if os.path.exists(tf):
        t = open(tf).read()
        w = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t)
        rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", t)
        cp = re.search(r"Percent of CPU this job got: (\d+)%", t)
        r["wall_sec"] = round(wall_sec(w.group(1)), 2) if w else ""
        r["peak_rss_kB"] = int(rss.group(1)) if rss else ""
        r["cpu_pct"] = int(cp.group(1)) if cp else ""
    r["status"] = "finished" if (r["wall_sec"] != "" and r["jwas_exit"] != "") else "running_or_cancelled"
    # node load
    r["load1_max"] = r["load_lines"] = r["load_lines_other_jobs"] = r["other_jobs_seen"] = ""
    lf = os.path.join(d, "node_load.txt")
    if os.path.exists(lf):
        loads, other, seen = [], 0, set()
        user = os.environ.get("USER", "")
        own = f"1*{user}:{r['cpus']}" if r["cpus"] else f"1*{user}:4"
        for line in open(lf):
            mm = re.search(r"load=([\d.]+),[\d.]+,[\d.]+ jobs=(.*)$", line.strip())
            if not mm:
                continue
            loads.append(float(mm.group(1)))
            jobs = mm.group(2).split()
            if jobs != [own]:
                other += 1
                seen.update(j for j in jobs if j != own)
        r["load1_max"] = max(loads) if loads else ""
        r["load_lines"] = len(loads)
        r["load_lines_other_jobs"] = other
        r["other_jobs_seen"] = " ".join(sorted(seen))
    rows.append(r)

cols = ["p", "seed", "representation", "chain", "role", "status", "jobid", "node", "cpu_model", "cpus", "jwas_exit",
        "wall_sec", "peak_rss_kB", "cpu_pct", "load1_max", "load_lines", "load_lines_other_jobs", "other_jobs_seen",
        "mcmc_size_before_cleanup"]
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)
print(OUT, len(rows), "rows")
