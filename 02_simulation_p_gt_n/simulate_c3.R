#!/usr/bin/env Rscript
# Table 2 populations: adapted from an earlier simulation script of the author (simulate_scaling.R, not part of this
# repository) for a small population
# in which NN-MM can be run on both the original features and the complete PCs. ONE change: the numbers of training and
# validation animals are inputs (the original fixes 955 + 100). The genetic design, the sampling of the analysed animals
# (uniform over generations 1-10 for training, generation 11 for validation) and H are unchanged.
# Usage: Rscript simulate_c3.R <outdir> <seed> <p> <n_train> <n_val> [smoke]
# ---- original header follows ----
# Paper 1 computational scaling: simulate one Christensen et al. (2021) population with p omics features
# (p may far exceed the number of analysed animals) and save a Paper-1-sized subsample
# (955 training animals from generations 1-10 + 100 validation animals from generation 11).
#
# Adapted from an earlier simulation script of the author (itself from a validated replica,
# which reproduced Christensen's Table 3). The genetic design is unchanged: AlphaSimR founders, 20 chr x 1000
# loci (750 SNP + 250 QTL), 1000F + 100M founders, 11 generations, top-10% sires on phenotype, 10 dams/sire,
# 2 offspring/mating, 500 QTL per feature and for a_r from one shared pool with one master effect per locus,
# common h2_m = 0.61, h2_ar = 0.20, c2m = (0.47 - 0.20)/0.61, VanRaden G from gen-1 frequencies, H = 0.95 G + 0.05 I.
# Changes, for memory only (the model is unchanged):
#  1. p is an input (Christensen: 1,200).
#  2. The training and validation animals are drawn BEFORE the generations are simulated (same uniform sampling
#     over generations 1-10 and generation 11 as before, because generation sizes are fixed). Only these 1,055
#     animals get the full p-feature matrix m = g + eps. For every other animal the phenotype needs only
#     M alpha = g alpha + eps alpha, and these are generated exactly: g alpha = QTL %*% w with w = sum_k alpha_k eff_k,
#     and eps alpha ~ N(0, sum_k alpha_k^2 phi_k), the same distribution as with the full matrix.
#
# Usage: Rscript simulate_scaling.R <outdir> <seed> <p> [smoke]

suppressMessages(library(AlphaSimR))
args <- commandArgs(trailingOnly = TRUE)
outdir <- args[1]; seed <- as.integer(args[2]); P_FEAT <- as.integer(args[3])
N_TRAIN_ARG <- as.integer(args[4]); N_VAL_ARG <- as.integer(args[5])   # change
SMOKE <- length(args) >= 6 && args[6] == "smoke"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)
H2M <- 0.61; H2_R <- 0.20; CM2 <- (0.47 - 0.20) / 0.61
SIGMA_EE <- 1 - CM2 - H2_R
t0 <- Sys.time()
tlog <- function(...) cat(sprintf("[%.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), sprintf(...), "\n", sep = "")

if (!SMOKE) {
  N_CHR <- 20; LOCI_PER_CHR <- 1000; QTL_PER_CHR <- 250; MARKER_PER_CHR <- 750
  N_F <- 1000; N_M <- 100; N_GEN <- 11; N_SIRES <- 100; DAMS_PER_SIRE <- 10
  QTL_PER_TRAIT <- 500; N_TRAIN <- N_TRAIN_ARG; N_VAL <- N_VAL_ARG   # change (was 955 and 100)
} else {
  N_CHR <- 2; LOCI_PER_CHR <- 400; QTL_PER_CHR <- 100; MARKER_PER_CHR <- 300
  N_F <- 200; N_M <- 20; N_GEN <- 3; N_SIRES <- 20; DAMS_PER_SIRE <- 10
  QTL_PER_TRAIT <- 50; N_TRAIN <- 250; N_VAL <- 50
}
PSI <- H2M; PHI <- 1 - H2M                    # every feature: Var(g) = 0.61, Var(eps) = 0.39
tlog("seed=%d p=%d h2m=%.2f h2ar=%.2f c2m=%.4f smoke=%s", seed, P_FEAT, H2M, H2_R, CM2, SMOKE)

# ---- which animals form the analysed subsample (drawn up front; generation sizes are fixed) ----
gen_size <- c(N_F + N_M, rep(2 * N_SIRES * DAMS_PER_SIRE, N_GEN - 1))
gen_start <- cumsum(c(0, gen_size))[seq_len(N_GEN)]
n_before_last <- sum(gen_size[-N_GEN])
train_glob <- sort(sample.int(n_before_last, N_TRAIN))
val_glob <- sort(sample.int(gen_size[N_GEN], N_VAL)) + gen_start[N_GEN]
keep_glob <- c(train_glob, val_glob)
keep_in_gen <- lapply(seq_len(N_GEN), function(g) {
  idx <- keep_glob[keep_glob > gen_start[g] & keep_glob <= gen_start[g] + gen_size[g]] - gen_start[g]
  idx
})

# ---- founders ---------------------------------------------------------------
founderPop <- runMacs(nInd = N_F + N_M, nChr = N_CHR, segSites = LOCI_PER_CHR,
                      inbred = FALSE, species = "GENERIC", manualGenLen = 1)
SP <- SimParam$new(founderPop)
SP$addTraitA(nQtlPerChr = QTL_PER_CHR, mean = 0, var = 1)   # only to define the QTL pool
SP$addSnpChip(nSnpPerChr = MARKER_PER_CHR)
gen1 <- newPop(founderPop, simParam = SP)
gen1@sex <- sample(c(rep("F", N_F), rep("M", N_M)))
qtl1 <- pullQtlGeno(gen1, simParam = SP)
n_qtl <- ncol(qtl1)
snp1 <- pullSnpGeno(gen1, simParam = SP); p_snp <- colMeans(snp1) / 2; rm(snp1)

# ---- architecture: one master effect per QTL locus; each feature = 500 QTL scaled to Var(g) = PSI ----
master <- rnorm(n_qtl)
feat_idx <- vector("list", P_FEAT); feat_eff <- vector("list", P_FEAT)
for (k in seq_len(P_FEAT)) {
  idx <- sample.int(n_qtl, QTL_PER_TRAIT)
  eff <- master[idx]
  eff <- eff * sqrt(PSI / var(as.vector(qtl1[, idx] %*% eff)))
  feat_idx[[k]] <- idx; feat_eff[[k]] <- eff
}
ar_idx <- sample.int(n_qtl, QTL_PER_TRAIT)
ar_eff <- master[ar_idx]
ar_eff <- ar_eff * sqrt(H2_R / var(as.vector(qtl1[, ar_idx] %*% ar_eff)))

locus_weight <- function(a) {                 # w = sum_k a_k eff_k, accumulated on loci
  w <- numeric(n_qtl)
  for (k in seq_len(P_FEAT)) w[feat_idx[[k]]] <- w[feat_idx[[k]]] + a[k] * feat_eff[[k]]
  w
}
alpha_raw <- rnorm(P_FEAT)
var_Ma <- var(as.vector(qtl1 %*% locus_weight(alpha_raw))) + sum(alpha_raw^2 * PHI)
alpha <- alpha_raw * sqrt(CM2 / var_Ma)
w_alpha <- locus_weight(alpha)
sd_eps_alpha <- sqrt(sum(alpha^2 * PHI))
tlog("architecture done (%d QTL loci)", n_qtl)

full_features <- function(qtl_rows) {         # g (rows x p) for the analysed animals only
  g <- matrix(0, nrow(qtl_rows), P_FEAT)
  for (k in seq_len(P_FEAT)) g[, k] <- qtl_rows[, feat_idx[[k]]] %*% feat_eff[[k]]
  g
}

pheno <- function(pop, keep) {
  qtl <- pullQtlGeno(pop, simParam = SP)
  n <- nrow(qtl)
  gA <- as.vector(qtl %*% w_alpha)                        # g alpha for everyone
  ar <- as.vector(qtl[, ar_idx] %*% ar_eff)
  eA <- rnorm(n, sd = sd_eps_alpha)                       # eps alpha for animals not analysed
  m <- NULL
  if (length(keep)) {
    g <- full_features(qtl[keep, , drop = FALSE])
    eps <- matrix(rnorm(length(g), sd = sqrt(PHI)), nrow(g))
    m <- g + eps
    eA[keep] <- as.vector(eps %*% alpha)                   # the analysed animals use their own eps
  }
  y <- gA + eA + ar + rnorm(n, sd = sqrt(SIGMA_EE))
  list(y = y, am = gA, ar = ar, m = m, keep = keep)
}

pop <- gen1; gen_pops <- list(gen1)
ph <- list(pheno(gen1, keep_in_gen[[1]]))
for (g in 2:N_GEN) {
  males <- pop[pop@sex == "M"]; females <- pop[pop@sex == "F"]
  ym <- ph[[g - 1]]$y[pop@sex == "M"]
  sires <- males[order(ym, decreasing = TRUE)[1:N_SIRES]]
  perm <- sample(nInd(females))
  plan <- cbind(perm[seq_len(N_SIRES * DAMS_PER_SIRE)], rep(seq_len(N_SIRES), each = DAMS_PER_SIRE))
  o1 <- makeCross2(females, sires, crossPlan = plan, nProgeny = 1, simParam = SP)
  o2 <- makeCross2(females, sires, crossPlan = plan, nProgeny = 1, simParam = SP)
  pop <- c(o1, o2); pop@sex <- rep(c("M", "F"), length.out = nInd(pop))
  stopifnot(nInd(pop) == gen_size[g])
  gen_pops[[g]] <- pop
  ph[[g]] <- pheno(pop, keep_in_gen[[g]])
  tlog("gen %d: var_y=%.3f var_am=%.3f", g, var(ph[[g]]$y), var(ph[[g]]$am))
}

# ---- assemble the subsample in the order train (gens 1-10) then validation (gen 11) ----
M_raw <- do.call(rbind, lapply(ph, function(p) p$m))
pick <- function(field) unlist(lapply(seq_len(N_GEN), function(g) ph[[g]][[field]][keep_in_gen[[g]]]))
snp <- do.call(rbind, lapply(seq_len(N_GEN), function(g)
  if (length(keep_in_gen[[g]])) pullSnpGeno(gen_pops[[g]][keep_in_gen[[g]]], simParam = SP) else NULL))
Z <- sweep(snp, 2, 2 * p_snp)
G <- tcrossprod(Z) / (2 * sum(p_snp * (1 - p_snp))); G <- G / mean(diag(G))
H <- 0.95 * G + 0.05 * diag(nrow(G))
y <- pick("y"); am <- pick("am"); ar <- pick("ar")
stopifnot(nrow(M_raw) == N_TRAIN + N_VAL, length(y) == N_TRAIN + N_VAL)
sub <- list(M_raw = M_raw, y = y, am = am, ar = ar, a = am + ar, H = H,
            is_val = c(rep(FALSE, N_TRAIN), rep(TRUE, N_VAL)), alpha = alpha,
            params = list(seed = seed, p = P_FEAT, h2m = H2M, h2ar = H2_R, c2m = CM2, smoke = SMOKE))
saveRDS(sub, file.path(outdir, "subsample.rds"))
tlog("saved %s (n=%d, p=%d)", file.path(outdir, "subsample.rds"), nrow(M_raw), P_FEAT)
