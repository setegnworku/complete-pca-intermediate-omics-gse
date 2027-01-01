"""Barley: compare the predicted breeding values of MGBLUPg with the original metabolomic features and with complete PCA.

Inputs : for each trait, the two predictions.csv files written by barley_corrected.R
         (<results>/<trait>/mgblup_full_g/predictions.csv and <results>/<trait>/mgblup_pc_complete_g/predictions.csv;
         columns year, plot, yc, ebv; one row per test plot over the three leave-one-year-out folds).
Output : one row per trait: number of test plots, max |EBV difference|, SD of the EBVs, correlation (CSV to stdout).
Usage  : python check_ebv_full_vs_pca.py <results_dir>
"""
import os
import sys

import pandas as pd

base = sys.argv[1]
print("trait,n_plots,max_abs_diff_ebv,sd_ebv_full,sd_ebv_pca,cor_ebv_full_pca")
for tr in ("FS", "EY", "WC", "BG", "WV"):
    f = pd.read_csv(os.path.join(base, tr, "mgblup_full_g", "predictions.csv"))
    q = pd.read_csv(os.path.join(base, tr, "mgblup_pc_complete_g", "predictions.csv"))
    assert (f["plot"].values == q["plot"].values).all() and (f["year"].values == q["year"].values).all()
    d = (f["ebv"] - q["ebv"]).abs()
    print(f"{tr},{len(f)},{d.max():.6g},{f['ebv'].std():.6g},{q['ebv'].std():.6g},{f['ebv'].corr(q['ebv']):.12f}")
