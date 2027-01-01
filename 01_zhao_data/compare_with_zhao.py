"""Compare our NN-MM accuracies with the original features (complete records) with Zhao et al. (2022), data set by data set.

Inputs : ../results/01_zhao_data/nnmm_per_run.csv (per-run table) and Zhao's published results file
         Part1_NNLMM_vs_singlestep/results/no_missing/NNGBLUP_results/accuracy_final.omics_gblup_1200.txt
         from https://github.com/zhaotianjing/NN-MM (two columns: data set, accuracy; not redistributed here).
Output : a table printed to the screen (data set, ours, Zhao, difference) and the means over data sets 1-10, 11-20
         and 1-20.
Usage  : python compare_with_zhao.py <accuracy_final.omics_gblup_1200.txt>
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
nn = pd.read_csv(os.path.join(HERE, "..", "results", "01_zhao_data", "nnmm_per_run.csv"))
zhao = pd.read_csv(sys.argv[1], sep=r"\s+", header=None, names=["data_set", "zhao"])
zhao["data_set"] = zhao.data_set.astype(int)
o = nn[nn.representation == "original"][["data_set", "accuracy"]]
t = o.merge(zhao, on="data_set").sort_values("data_set").set_index("data_set")
t["difference"] = t.accuracy - t.zhao
print(t.round(4).to_string())
for a, b in [(1, 10), (11, 20), (1, 20)]:
    s = t.loc[a:b]
    print(f"data sets {a}-{b}: mean ours {s.accuracy.mean():.4f}  mean Zhao {s.zhao.mean():.4f}  "
          f"max |difference| {s.difference.abs().max():.4f}")
