#!/usr/bin/env Rscript
# Table 2: JWAS input for NN-MM on a population with p > n (400 training + 100 validation animals), written for BOTH the
# original features and the complete PCs.
# Adapted from an earlier input script of the author (not part of this repository) with two changes:
#   (1) n is read from the data (the earlier script required n = 1,055); training rows first and validation rows last is checked;
#   (2) vc.csv holds this population's simulated variance components:
#       G = h2m = 0.61 and R = 1 - h2m = 0.39 per node, s2_yobs = 1 - c2m - h2ar, s2_w = mean(alpha^2);
#       plus n, n_train and n_val, read by nngblup_c3.jl.
#   <outdir>/full/   : omics.txt = the p original features, unchanged (as the main runs: not centred, not scaled)
#   <outdir>/pca100/ : omics.txt = complete-PCA scores, as pca_reduce.jl: centred over all n animals, not scaled, SVD,
#                      all min(n, p) columns kept (n - 1 nonzero PCs plus one zero-variance column)
#   both             : y.txt (phenotype incl. a_r), tbv.txt (a_m + a_r), tbv_m.txt (a_m), GRM_geno.txt (H = 0.95 G + 0.05 I)
# Usage: Rscript prep_c3.R <subsample.rds> <outdir>
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
sub <- readRDS(args[1]); outdir <- args[2]
M <- sub$M_raw; n <- nrow(M); p <- ncol(M); nV <- sum(sub$is_val); nT <- n - nV
stopifnot(nV > 0, all(!sub$is_val[seq_len(nT)]), all(sub$is_val[(nT + 1):n]))
side <- function(d) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(sub$y), file.path(d, "y.txt"), col.names = FALSE)
  fwrite(data.table(sub$a), file.path(d, "tbv.txt"), col.names = FALSE)
  fwrite(data.table(sub$am), file.path(d, "tbv_m.txt"), col.names = FALSE)
  fwrite(as.data.table(sub$H), file.path(d, "GRM_geno.txt"), sep = " ", col.names = FALSE)
}
side(file.path(outdir, "full"))
fwrite(as.data.table(M), file.path(outdir, "full", "omics.txt"), sep = " ", col.names = FALSE)
Mc <- sweep(M, 2, colMeans(M))
sv <- svd(Mc, nu = min(n, p), nv = 0)
scores <- sv$u %*% diag(sv$d)                         # = Mc %*% V, n x min(n, p)
side(file.path(outdir, "pca100"))
fwrite(as.data.table(scores), file.path(outdir, "pca100", "omics.txt"), sep = " ", col.names = FALSE)
pr <- sub$params
vc <- data.table(G = pr$h2m, R = 1 - pr$h2m, s2_yobs = 1 - pr$c2m - pr$h2ar, s2_w = mean(sub$alpha^2), p = p,
                 n = n, n_train = nT, n_val = nV, seed = pr$seed,
                 nonzero_pcs = sum(sv$d > max(sv$d) * 1e-10), pca_columns = ncol(scores))
fwrite(vc, file.path(outdir, "vc.csv"))
print(vc)
