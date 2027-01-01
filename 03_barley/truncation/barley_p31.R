# Barley truncation of Table 3 (95%, 75% and 50% PCA). Copy of ../barley_corrected.R
# (the corrected Guo et al. 2023 MGBLUPg LOYO pipeline). Changes, and nothing else:
#  1. scenarios pc95, pc75, pc50, pc25 added (PCs reaching 95/75/50/25% of the variance; pc99 existed already);
#  2. an 8th argument <fixed|reml>: "fixed" = as before (VCs estimated once on all 2,430 plots with the representation's
#     own Q, then held fixed in the folds); "reml" = in each fold, MGBLUP1 and MGBLUP2 VCs re-estimated by EM-REML on
#     the training plots (same BLUPF90 options; the all-data VCs are only the starting values);
#  3. output names carry the VC mode; fold-level VCs are written to <scenario dir>/fold_vcs.csv.
# The paper uses only the mode "fixed" with pc95, pc75 and pc50.
# Usage: Rscript barley_p31.R prep <trait> <outdir> <datadir> <blupf90>
#        Rscript barley_p31.R scenario <trait> <outdir> <datadir> <blupf90> <full|pc_complete|pc99|pc95|pc75|pc50|pc25> <g|gm> <fixed|reml>
#!/usr/bin/env Rscript
# Description of the analysis it was copied from (../barley_corrected.R):
# It follows Guo et al. (2023, GSE 55:61) as closely as the deposited data allow.
# Outputs: <outdir>/<trait>/result_<model>_<scenario>_<masking>.csv (per fold and pooled) and predictions.csv per scenario.
#
#  Data   : Mendeley deposit (doi:10.17632/s3s4ft92wj.1). Guo's analysis set is reproduced
#           exactly: plots with all 5 traits (FS, EY, WC = column WCO, BG, WV), genotyped lines,
#           and values inside Guo's Table 1 min/max -> 2,430 plots, 562 lines.
#           Wort clearness (WCL) is excluded, as in Guo.
#  Omics  : the 24,018 NMR columns (names starting with "X"); the Sample.1 ID column is excluded.
#           Standardised (mean 0, SD 1). Q = M M' / 24018 + 0.01 I (1% ridge, as Christensen 2021).
#           PCA scores S come from the eigendecomposition of M M' (S S' = M M' exactly), with the
#           SAME denominator 24018, so Q is identical for full features and complete PCA.
#  G      : VanRaden method 1; genotype codes -1/0/1 -> 0/1/2; missing -> heterozygote (Guo).
#  Models : GBLUP and MGBLUP1 + MGBLUP2 with LYT fixed and g, l, ig (G per location-year env),
#           il, batch (MM) random; EBV = g1 + g2 (Guo eq. 3). BLUPF90+ with EM-REML.
#  VCs    : estimated once on all 2,430 plots, then held fixed in cross-validation (as in Guo).
#  CV     : leave-one-year-out. masking "g" (Guo's Table 4): the phenotypes AND metabolomics of the
#           test year are removed (MGBLUP1 and MGBLUP2 use training plots only; Q and the PCA
#           come from training plots only). masking "gm": only phenotypes removed (for comparison).
#  Metric : predictive ability = cor(corrected phenotype, EBV) on test plots, where the corrected
#           phenotype = y - LYT solution - batch solution from GBLUP on all data (Guo). Also the
#           regression of the corrected phenotype on the EBV. Reported per fold and pooled.
#
# Usage: see the first lines of this file.
suppressMessages({ library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]; trait <- args[2]; outdir <- args[3]; datadir <- args[4]; BLUPF90 <- args[5]
TRAITS <- c(FS = "FS", EY = "EY", WC = "WCO", BG = "BG", WV = "WV")
GUO_RANGE <- list(FS = c(2.30, 6.30), EY = c(70.38, 92.39), WCO = c(3.59, 8.99), BG = c(70, 752), WV = c(1.29, 1.73))
N_FEAT <- 24018L; RIDGE_Q <- 0.01
stopifnot(trait %in% names(TRAITS))
tcol <- TRAITS[[trait]]
tdir <- file.path(outdir, trait); dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time(); tlog <- function(...) cat(sprintf("[%6.0fs] ", as.numeric(Sys.time() - t0, units = "secs")), sprintf(...), "\n", sep = "")

# ---------------------------------------------------------------- helpers
write_lower <- function(Minv, path, ids = seq_len(nrow(Minv))) {
  idx <- which(lower.tri(Minv, diag = TRUE), arr.ind = TRUE)
  v <- Minv[idx]; keep <- abs(v) > 1e-12
  a <- ids[idx[keep, 1]]; b <- ids[idx[keep, 2]]
  fwrite(data.table(pmax(a, b), pmin(a, b), sprintf("%.12g", v[keep])), path, sep = " ", col.names = FALSE)
}
run_bf <- function(par, wd) {
  old <- getwd(); setwd(wd); on.exit(setwd(old))
  system(sprintf("echo %s | %s > %s.log 2>&1", par, BLUPF90, par))
  readLines(paste0(par, ".log"))
}
final_vc <- function(txt, n) {
  i <- grep("^ *Final Estimates", txt); stopifnot(length(i) == 1)
  nums <- c(); j <- i + 1
  while (length(nums) < n && j <= length(txt)) { v <- suppressWarnings(as.numeric(trimws(txt[j]))); if (!is.na(v)) nums <- c(nums, v); j <- j + 1 }
  stopifnot(length(nums) == n); nums
}
sols <- function(wd, eff) { s <- fread(file.path(wd, "solutions"), skip = 1, header = FALSE, col.names = c("trait", "effect", "level", "sol"))
  s <- s[effect == eff]; setorder(s, level); s }
# effects: list of c(column, nlevels); randoms: list(list(eff, type, file, var)); resid var
write_par <- function(path, datafile, obs_col, effects, randoms, resid, vce) {
  L <- c("DATAFILE", datafile, "NUMBER_OF_TRAITS", "1", "NUMBER_OF_EFFECTS", length(effects),
         "OBSERVATION(S)", obs_col, "WEIGHT(S)", "", "EFFECTS:",
         sapply(effects, function(e) sprintf("%d %d cross", e[1], e[2])),
         "RANDOM_RESIDUAL VALUES", sprintf("%.10g", resid))
  for (r in randoms) L <- c(L, "RANDOM_GROUP", r$eff, "RANDOM_TYPE", r$type, "FILE", r$file, "(CO)VARIANCES", sprintf("%.10g", r$var))
  if (vce) L <- c(L, "OPTION method VCE", "OPTION EM-REML", "OPTION conv_crit 1d-9", "OPTION maxrounds 1000")
  writeLines(L, path)
}
metrics <- function(yc, ebv) c(cor = cor(yc, ebv), reg = unname(coef(lm(yc ~ ebv))[2]), n = length(yc))

# ---------------------------------------------------------------- data (Guo's 2,430 plots)
load_pheno <- function() {
  ph <- fread(file.path(datadir, "Table_S2_Phenotypic_data_for_malting_quality_traits.txt"))
  for (t in TRAITS) ph[[t]] <- suppressWarnings(as.numeric(ph[[t]]))
  geno_lines <- fread(file.path(datadir, "Table_S1_Genotypic_data_for_each_line.txt"), select = 1)[[1]]
  keep <- complete.cases(ph[, ..TRAITS]) & ph$Line %in% geno_lines
  for (t in TRAITS) keep <- keep & ph[[t]] >= GUO_RANGE[[t]][1] - 1e-9 & ph[[t]] <= GUO_RANGE[[t]][2] + 1e-9
  ph <- ph[keep]
  stopifnot(nrow(ph) == 2430, uniqueN(ph$Line) == 562)
  ph[, LYT := as.character(LYT)][, env := substr(LYT, 1, 5)][, year := substr(LYT, 2, 5)]
  ph[, GbyE := as.character(GbyE)][, MM := as.character(MM)]
  lines <- sort(unique(as.character(ph$Line)))
  ph[, line_i := match(as.character(Line), lines)]
  ph[, lyt_i := as.integer(factor(LYT))][, gbye_i := as.integer(factor(GbyE))][, mm_i := as.integer(factor(MM))]
  ph[, env_i := as.integer(factor(env))]
  stopifnot(uniqueN(ph$env) == 6, uniqueN(ph$year) == 3)
  chk <- unique(ph[, .(gbye_i, line_i, env_i)]); stopifnot(!anyDuplicated(chk$gbye_i))
  list(ph = ph, lines = lines, gbye_map = chk)
}

# ================================================================= PREP
if (mode == "prep") {
  D <- load_pheno(); ph <- D$ph
  tlog("%s: %d plots, %d lines, %d LYT, %d GbyE, %d batches", trait, nrow(ph), length(D$lines), max(ph$lyt_i), max(ph$gbye_i), max(ph$mm_i))
  # --- G: VanRaden method 1, missing -> heterozygote
  gt <- fread(file.path(datadir, "Table_S1_Genotypic_data_for_each_line.txt"))
  X <- as.matrix(gt[match(D$lines, as.character(gt$Line)), -1]) + 1      # -1/0/1 -> 0/1/2
  X[is.na(X)] <- 1
  p <- colMeans(X) / 2; X <- X[, p > 0 & p < 1]; p <- p[p > 0 & p < 1]
  Z <- sweep(X, 2, 2 * p)
  G <- tcrossprod(Z) / (2 * sum(p * (1 - p)))
  diag(G) <- diag(G) + 0.01 * mean(diag(G))    # centred G has rank <= n-1; 1% ridge (same convention as Q)
  tlog("G: %d SNP, mean diag %.3f, min eigen %.2e", ncol(X), mean(diag(G)), min(eigen(G, only.values = TRUE)$values))
  write_lower(solve(G), file.path(tdir, "Ginv.txt"))
  gm <- D$gbye_map; rows <- list()
  for (e in sort(unique(gm$env_i))) {
    s <- gm[env_i == e]; Gi <- solve(G[s$line_i, s$line_i, drop = FALSE])
    idx <- which(lower.tri(Gi, diag = TRUE), arr.ind = TRUE)
    a <- s$gbye_i[idx[, 1]]; b <- s$gbye_i[idx[, 2]]
    rows[[e]] <- data.table(pmax(a, b), pmin(a, b), Gi[idx])   # BLUPF90 needs one triangle only
  }
  gb <- rbindlist(rows); gb <- gb[abs(V3) > 1e-12]
  fwrite(gb[, .(V1, V2, sprintf("%.12g", V3))], file.path(tdir, "Ginv_byenv.txt"), sep = " ", col.names = FALSE)

  # --- GBLUP on all data: variance components + corrected phenotypes
  y <- ph[[tcol]]; vy <- var(y)
  gdat <- data.table(ph$lyt_i, ph$line_i, ph$line_i, ph$gbye_i, ph$gbye_i, ph$mm_i, y)
  gdir <- file.path(tdir, "gblup_full"); dir.create(gdir, showWarnings = FALSE)
  file.copy(file.path(tdir, c("Ginv.txt", "Ginv_byenv.txt")), gdir, overwrite = TRUE)
  fwrite(gdat, file.path(gdir, "data.txt"), sep = " ", col.names = FALSE)
  eff <- list(c(1, max(ph$lyt_i)), c(2, length(D$lines)), c(3, length(D$lines)), c(4, max(ph$gbye_i)), c(5, max(ph$gbye_i)), c(6, max(ph$mm_i)))
  mk_rand <- function(v) list(list(eff = 2, type = "user_file", file = "Ginv.txt", var = v[1]),
                              list(eff = 3, type = "diagonal", file = "", var = v[2]),
                              list(eff = 4, type = "user_file", file = "Ginv_byenv.txt", var = v[3]),
                              list(eff = 5, type = "diagonal", file = "", var = v[4]),
                              list(eff = 6, type = "diagonal", file = "", var = v[5]))
  write_par(file.path(gdir, "vce.par"), "data.txt", 7, eff, mk_rand(vy * c(.15, .05, .05, .05, .05)), vy * .65, TRUE)
  txt <- run_bf("vce.par", gdir); vc <- final_vc(txt, 6)
  gvc <- list(g = vc[1], l = vc[2], ig = vc[3], il = vc[4], t = vc[5], e = vc[6])
  tlog("GBLUP VCs: %s", paste(sprintf("%s=%.4g", names(gvc), unlist(gvc)), collapse = " "))
  b <- sols(gdir, 1)$sol; tt <- sols(gdir, 6)$sol
  ph[, yc := y - b[lyt_i] - tt[mm_i]]
  h2 <- gvc$g * mean(diag(G)) / sum(unlist(gvc) * c(mean(diag(G)), 1, mean(diag(G)), 1, 1, 1))
  tlog("GBLUP genomic h2 (plot) = %.3f", h2)

  # --- GBLUP LOYO (the check against Guo Table 4, GBLUPg column)
  res <- list(); allp <- list()
  for (yr in sort(unique(ph$year))) {
    tr <- ph$year != yr; fdir <- file.path(tdir, paste0("gblup_loyo_", yr)); dir.create(fdir, showWarnings = FALSE)
    file.copy(file.path(tdir, c("Ginv.txt", "Ginv_byenv.txt")), fdir, overwrite = TRUE)
    fwrite(gdat[tr], file.path(fdir, "data.txt"), sep = " ", col.names = FALSE)
    write_par(file.path(fdir, "blup.par"), "data.txt", 7, eff, mk_rand(unlist(gvc)[1:5]), gvc$e, FALSE)
    run_bf("blup.par", fdir)
    g <- sols(fdir, 2); ebv <- g$sol[match(ph$line_i[!tr], g$level)]
    m <- metrics(ph$yc[!tr], ebv); res[[yr]] <- data.table(year = yr, t(m))
    allp[[yr]] <- data.table(year = yr, yc = ph$yc[!tr], ebv = ebv)
  }
  P <- rbindlist(allp); pooled <- metrics(P$yc, P$ebv)
  out <- rbind(rbindlist(res), data.table(year = "pooled", t(pooled)), data.table(year = "mean_of_folds", t(colMeans(rbindlist(res)[, .(cor, reg, n)]))))
  out[, `:=`(trait = trait, model = "GBLUP", scenario = "none", masking = "g", nodes = NA)]
  fwrite(out, file.path(tdir, "result_GBLUP.csv"))
  print(out)
  saveRDS(list(ph = ph, lines = D$lines, gvc = gvc, h2_gblup = h2, meanG = mean(diag(G))), file.path(tdir, "prep.rds"))
  tlog("prep done")
  quit(save = "no")
}

# ================================================================= SCENARIO (MGBLUP)
scen <- args[6]; masking <- args[7]
vcmode <- if (length(args) >= 8) args[8] else "fixed"
THR <- c(pc99 = 0.99, pc95 = 0.95, pc75 = 0.75, pc50 = 0.50, pc25 = 0.25)
stopifnot(scen %in% c("full", "pc_complete", names(THR)), masking %in% c("g", "gm"), vcmode %in% c("fixed", "reml"))
P0 <- readRDS(file.path(tdir, "prep.rds")); ph <- P0$ph; gvc <- P0$gvc
sdir <- file.path(tdir, paste0("mgblup_", scen, "_", masking, "_", vcmode)); dir.create(sdir, showWarnings = FALSE)
tlog("%s scenario=%s masking=%s vcmode=%s", trait, scen, masking, vcmode)

# --- metabolomics for the 2,430 plots, matched by (Line, Sample), 24,018 NMR columns only
hdr <- names(fread(file.path(datadir, "Table_S3_Metabolomic_data_for_each_plot.txt"), nrows = 0))
nmr <- grep("^X[0-9]", hdr, value = TRUE); stopifnot(length(nmr) == N_FEAT, !("Sample.1" %in% nmr))
mt <- fread(file.path(datadir, "Table_S3_Metabolomic_data_for_each_plot.txt"), select = c("Line", "Sample", nmr))
key_ph <- paste(ph$Line, ph$Sample); key_mt <- paste(mt$Line, mt$Sample)
stopifnot(!anyDuplicated(key_mt), all(key_ph %in% key_mt))
Mraw <- as.matrix(mt[match(key_ph, key_mt), ..nmr]); rm(mt); gc()
stopifnot(!anyNA(Mraw))
tlog("M: %d x %d", nrow(Mraw), ncol(Mraw))

# kernel for a set of plots: standardise on those plots, Q = K/24018 + ridge, K from features or PCs
kernel <- function(rows) {
  M <- scale(Mraw[rows, , drop = FALSE]); M[, attr(M, "scaled:scale") == 0] <- 0
  K <- tcrossprod(M); rm(M)
  info <- list(nodes = N_FEAT)
  if (scen != "full") {
    ev <- eigen(K, symmetric = TRUE); lam <- pmax(ev$values, 0)
    r <- sum(lam > max(lam) * 1e-10)
    q <- if (scen == "pc_complete") r else which(cumsum(lam) / sum(lam) >= THR[[scen]])[1]
    S <- ev$vectors[, 1:q, drop = FALSE] %*% diag(sqrt(lam[1:q]), q)   # PC scores, S S' = K (complete)
    K <- tcrossprod(S); info <- list(nodes = q, rank = r)
  }
  Q <- K / N_FEAT; diag(Q) <- diag(Q) + RIDGE_Q
  list(Q = Q, info = info)
}

nl <- length(P0$lines)
eff1 <- function(np) list(c(1, max(ph$lyt_i)), c(2, np), c(3, nl), c(4, nl), c(5, max(ph$gbye_i)), c(6, max(ph$gbye_i)), c(7, max(ph$mm_i)))
eff2 <- list(c(1, max(ph$lyt_i)), c(2, nl), c(3, nl), c(4, max(ph$gbye_i)), c(5, max(ph$gbye_i)), c(6, max(ph$mm_i)))
rand1 <- function(v) list(list(eff = 2, type = "user_file", file = "Qinv.txt", var = v[1]),
                          list(eff = 3, type = "user_file", file = "Ginv.txt", var = v[2]),
                          list(eff = 4, type = "diagonal", file = "", var = v[3]),
                          list(eff = 5, type = "user_file", file = "Ginv_byenv.txt", var = v[4]),
                          list(eff = 6, type = "diagonal", file = "", var = v[5]),
                          list(eff = 7, type = "diagonal", file = "", var = v[6]))
rand2 <- function(v) list(list(eff = 2, type = "user_file", file = "Ginv.txt", var = v[1]),
                          list(eff = 3, type = "diagonal", file = "", var = v[2]),
                          list(eff = 4, type = "user_file", file = "Ginv_byenv.txt", var = v[3]),
                          list(eff = 5, type = "diagonal", file = "", var = v[4]),
                          list(eff = 6, type = "diagonal", file = "", var = v[5]))
d1 <- function(rows, yv) data.table(ph$lyt_i[rows], seq_along(rows), ph$line_i[rows], ph$line_i[rows], ph$gbye_i[rows], ph$gbye_i[rows], ph$mm_i[rows], yv)
d2 <- function(rows, u) data.table(ph$lyt_i[rows], ph$line_i[rows], ph$line_i[rows], ph$gbye_i[rows], ph$gbye_i[rows], ph$mm_i[rows], u)
prepdir <- function(d) { dir.create(d, showWarnings = FALSE); file.copy(file.path(tdir, c("Ginv.txt", "Ginv_byenv.txt")), d, overwrite = TRUE) }

# --- variance components on all 2,430 plots (as Guo)
all <- seq_len(nrow(ph)); y <- ph[[tcol]]; vy <- var(y)
kq <- kernel(all); vdir <- file.path(sdir, "vce_full"); prepdir(vdir)
write_lower(solve(kq$Q), file.path(vdir, "Qinv.txt")); nodes_full <- kq$info$nodes; rm(kq); gc()
fwrite(d1(all, y), file.path(vdir, "data1.txt"), sep = " ", col.names = FALSE)
write_par(file.path(vdir, "vce1.par"), "data1.txt", 8, eff1(length(all)), rand1(vy * c(.5, .03, .02, .02, .02, .02)), vy * .39, TRUE)
vc1 <- final_vc(run_bf("vce1.par", vdir), 7)
u_all <- sols(vdir, 2)$sol
fwrite(d2(all, u_all), file.path(vdir, "data2.txt"), sep = " ", col.names = FALSE)
vu <- var(u_all)
write_par(file.path(vdir, "vce2.par"), "data2.txt", 7, eff2, rand2(vu * c(.3, .1, .1, .1, .1)), vu * .3, TRUE)
vc2 <- final_vc(run_bf("vce2.par", vdir), 6)
Qbar <- 1 + RIDGE_Q
tot1 <- vc1[1] * Qbar + (vc1[2] + vc1[4]) * P0$meanG + vc1[3] + vc1[5] + vc1[6] + vc1[7]
h2m <- vc2[1] * P0$meanG / (vc2[1] * P0$meanG + vc2[2] + vc2[3] * P0$meanG + vc2[4] + vc2[5] + vc2[6])
tlog("MGBLUP1 VCs: %s", paste(signif(vc1, 4), collapse = " "))
tlog("MGBLUP2 VCs: %s", paste(signif(vc2, 4), collapse = " "))
tlog("c2m=%.3f h2d=%.3f h2m=%.3f", vc1[1] * Qbar / tot1, vc1[2] * P0$meanG / tot1, h2m)

# --- leave-one-year-out
res <- list(); allp <- list(); fvc <- list()
for (yr in sort(unique(ph$year))) {
  tr <- which(ph$year != yr); te <- which(ph$year == yr)
  fdir <- file.path(sdir, paste0("loyo_", yr)); prepdir(fdir)
  if (masking == "g") {            # test-year phenotypes and metabolomics removed
    rows1 <- tr; y1 <- y[tr]
  } else {                         # gm: all metabolomics kept, test phenotypes missing
    rows1 <- all; y1 <- ifelse(ph$year == yr, -999999, y)
  }
  kq <- kernel(rows1); write_lower(solve(kq$Q), file.path(fdir, "Qinv.txt")); nodes <- kq$info$nodes; rm(kq); gc()
  fwrite(d1(rows1, y1), file.path(fdir, "data1.txt"), sep = " ", col.names = FALSE)
  v1 <- vc1; v2 <- vc2
  if (vcmode == "reml") {          # re-estimate MGBLUP1 VCs on this fold's training plots (all-data VCs = start values)
    stopifnot(masking == "g")
    write_par(file.path(fdir, "vce1.par"), "data1.txt", 8, eff1(length(rows1)), rand1(vc1[1:6]), vc1[7], TRUE)
    v1 <- final_vc(run_bf("vce1.par", fdir), 7)
  }
  write_par(file.path(fdir, "b1.par"), "data1.txt", 8, eff1(length(rows1)), rand1(v1[1:6]), v1[7], FALSE)
  if (masking == "gm") write(sprintf("OPTION missing %d", -999999), file.path(fdir, "b1.par"), append = TRUE)
  run_bf("b1.par", fdir)
  g1 <- sols(fdir, 3); u <- sols(fdir, 2)$sol
  fwrite(d2(rows1, u), file.path(fdir, "data2.txt"), sep = " ", col.names = FALSE)
  if (vcmode == "reml") {          # re-estimate MGBLUP2 VCs on this fold's u_hat
    write_par(file.path(fdir, "vce2.par"), "data2.txt", 7, eff2, rand2(vc2[1:5]), vc2[6], TRUE)
    v2 <- final_vc(run_bf("vce2.par", fdir), 6)
  }
  fvc[[yr]] <- data.table(year = yr, stage = c(rep(1, 7), rep(2, 6)), component = c(1:7, 1:6), vc = c(v1, v2))
  write_par(file.path(fdir, "b2.par"), "data2.txt", 7, eff2, rand2(v2[1:5]), v2[6], FALSE)
  run_bf("b2.par", fdir)
  g2 <- sols(fdir, 2)
  li <- ph$line_i[te]
  ebv <- g1$sol[match(li, g1$level)] + g2$sol[match(li, g2$level)]
  m <- metrics(ph$yc[te], ebv); res[[yr]] <- data.table(year = yr, t(m), nodes = nodes)
  allp[[yr]] <- data.table(year = yr, plot = te, yc = ph$yc[te], ebv = ebv)
  tlog("  %s: n=%d cor=%.4f reg=%.4f nodes=%d", yr, length(te), m["cor"], m["reg"], nodes)
}
P <- rbindlist(allp); pooled <- metrics(P$yc, P$ebv)
R <- rbindlist(res)
out <- rbind(R, data.table(year = "pooled", t(pooled), nodes = NA),
             data.table(year = "mean_of_folds", t(colMeans(R[, .(cor, reg, n)])), nodes = NA))
out[, `:=`(trait = trait, model = "MGBLUP", scenario = scen, masking = masking, vcmode = vcmode)]
out[, `:=`(nodes_full_data = nodes_full, c2m = vc1[1] * Qbar / tot1, h2m = h2m)]
fwrite(out, file.path(tdir, sprintf("result_MGBLUP_%s_%s_%s.csv", scen, masking, vcmode)))
fwrite(rbindlist(fvc), file.path(sdir, "fold_vcs.csv"))
fwrite(P, file.path(sdir, "predictions.csv"))
print(out)
tlog("scenario done")
