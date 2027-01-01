# Table 4: NN-MM with missing omics records (the 20 data sets of Zhao et al., their masks): original features, complete
# PCA and scaled complete PCA. Paired differences, SE and P-values are written to output/table4_paired_differences.csv
# (not in the printed table; validation individuals). Also checks the missing-omics numbers of the Results text.
# Inputs : ../results/04_missing_omics/nnmm_per_data_set.csv          accuracy and b per data set and arm (validation individuals)
#          ../results/04_missing_omics/masked_individuals_and_pcs.csv  masked individuals, nonzero PCs, scale p/r
#          ../results/04_missing_omics/agreement_per_data_set.csv      correlation of predictions with the original features
# Usage  : Rscript make_table4.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
M <- file.path(RES, "04_missing_omics")
d <- read.csv(file.path(M, "nnmm_per_data_set.csv")); k <- read.csv(file.path(M, "masked_individuals_and_pcs.csv"))
ag <- read.csv(file.path(M, "agreement_per_data_set.csv"))
get <- function(lv, arm, grp, col) { x <- d[d$missing == lv & d$arm == arm & d$group == grp, ]; x <- x[order(x$data_set), ]
                                     stopifnot(nrow(x) == 20, all(x$data_set == 1:20)); x[[col]] }
rows <- list(); pd <- list()
for (s in list(c("10%", "arm2_unscaled"), c("30%", "arm2_unscaled"), c("50%", "arm2_unscaled"), c("50%", "arm3_scaled"),
               c("70%", "arm2_unscaled"), c("70%", "arm3_scaled"))) {
  lv <- s[1]; arm <- s[2]; kk <- k[k$missing == lv & k$arm == arm, ]; stopifnot(nrow(kk) == 20, length(unique(kk$n_pcs)) == 1)
  rep <- if (arm == "arm3_scaled") "scaled complete PCA" else "complete PCA"
  g <- ag[ag$scenario == paste("missing", lv) & ag$representation == rep & grepl("^original features", ag$reference), ]
  stopifnot(nrow(g) == 20)
  ao <- get(lv, "arm1_original", "validation", "accuracy"); ap <- get(lv, arm, "validation", "accuracy")
  bo <- get(lv, "arm1_original", "validation", "b"); bp <- get(lv, arm, "validation", "b")
  rows[[length(rows) + 1]] <- c(lv, kk$n_pcs[1], if (arm == "arm3_scaled") sprintf("\u00d7 p/r = %.2f", unique(round(kk$scale, 2))) else "as for features",
    sprintf("%s / %s", f3(mean(ao)), f3(mean(ap))), sprintf("%s / %s", f3(mean(bo)), f3(mean(bp))),
    sprintf("%s (%s)", f3(mean(g$r_validation)), f3(min(g$r_validation))))
  for (grp in c("validation")) for (col in c("accuracy", "b")) {
    x <- get(lv, arm, grp, col); o <- get(lv, "arm1_original", grp, col); pp <- paired(x, o)
    pd[[length(pd) + 1]] <- data.frame(missing = lv, comparison = paste(arm, "- arm1_original"), group = grp, statistic = col,
      mean_original = mean(o), mean_pca = mean(x), diff_mean = pp[["mean"]], diff_se = pp[["se"]], p_paired_t = pp[["p"]],
      n = pp[["n"]], n_lower = pp[["n_lower"]], n_masked = kk$n_missing[1])
  }
}
t4 <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(t4) <- c("Missing records", "PCs", "Variances of the PCs", "Accuracy, original / complete PCA", "b, original / complete PCA",
               "Correlation with original features")
write.csv(t4, file.path(OUT, "table4.csv"), row.names = FALSE, fileEncoding = "UTF-8")
P <- do.call(rbind, pd); write.csv(P, file.path(OUT, "table4_paired_differences.csv"), row.names = FALSE)
exp <- c("959", "as for features", "0.516 / 0.517", "0.839 / 0.839", "0.999 (0.999)",
         "768", "as for features", "0.486 / 0.487", "0.810 / 0.801", "0.999 (0.998)",
         "577", "as for features", "0.464 / 0.462", "0.827 / 0.787", "0.997 (0.994)",
         "577", "\u00d7 p/r = 2.08", "0.464 / 0.462", "0.827 / 0.829", "0.998 (0.996)",
         "386", "as for features", "0.419 / 0.413", "0.770 / 0.657", "0.991 (0.985)",
         "386", "\u00d7 p/r = 3.11", "0.419 / 0.414", "0.770 / 0.763", "0.994 (0.991)")
got <- as.vector(t(as.matrix(t4[, -1]))); lab <- as.vector(t(outer(paste(t4[[1]], t4[[3]]), names(t4)[-1], paste, sep = " | ")))
table4 <- got; compare(table4, exp, lab)
q <- function(lv, cmp, grp, st) P[P$missing == lv & P$comparison == cmp & P$group == grp & P$statistic == st, ]
u50 <- q("50%", "arm2_unscaled - arm1_original", "validation", "b"); u70 <- q("70%", "arm2_unscaled - arm1_original", "validation", "b")
acc5070 <- sapply(list(c("50%", "arm2_unscaled"), c("50%", "arm3_scaled"), c("70%", "arm2_unscaled"), c("70%", "arm3_scaled")),
                  function(s) abs(q(s[1], paste(s[2], "- arm1_original"), "validation", "accuracy")$diff_mean))
b1030 <- sapply(c("10%", "30%"), function(lv) q(lv, "arm2_unscaled - arm1_original", "validation", "b")$diff_mean)
text_table4 <- c(paste(sapply(c("10%", "30%", "50%", "70%"), function(lv) k$n_missing[k$missing == lv][1]), collapse = ", "),
  sprintf("%s", all(acc5070 < 0.01)),
  sprintf("%.3f lower at 50%% (%d of %d), %.3f lower at 70%% (%d of %d)", -u50$diff_mean, u50$n_lower, u50$n, -u70$diff_mean, u70$n_lower, u70$n),
  sprintf("%.3f", max(-b1030)))
compare(text_table4,
  c("95, 286, 477, 668", "TRUE", "0.040 lower at 50% (20 of 20), 0.113 lower at 70% (20 of 20)", "0.009"),
  c("masked individuals", "|accuracy change| < 0.01 at 50% and 70%", "b lower with unscaled complete PCA",
    "10% and 30%, complete PCA - original b, validation ('b was at most 0.009 lower')"))
