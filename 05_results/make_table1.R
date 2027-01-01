# Table 1: accuracy and dispersion of NN-MM with the original features, complete PCA and truncated PCA
# (20 data sets of Zhao et al., complete omics records).
# Inputs : ../results/01_zhao_data/nnmm_per_run.csv          accuracy and b per data set x representation
#          ../results/01_zhao_data/pcs_per_data_set.csv      number of PCs per data set x representation
#          ../results/01_zhao_data/agreement_per_data_set.csv correlation of predictions with the original features
# Outputs: output/table1.csv (as printed), output/table1_unrounded.csv; checks every printed value against the manuscript.
# Usage  : Rscript make_table1.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
nn <- read.csv(file.path(RES, "01_zhao_data", "nnmm_per_run.csv"), check.names = FALSE)
pcs <- read.csv(file.path(RES, "01_zhao_data", "pcs_per_data_set.csv"), check.names = FALSE)
ag <- read.csv(file.path(RES, "01_zhao_data", "agreement_per_data_set.csv"), check.names = FALSE)
stopifnot(nrow(nn) == 100, all(nn$mcmc_samples == 5000))
REPS <- c("original", "complete", "95%", "75%", "50%")
LAB <- c("Original features", "Complete PCA", "95% PCA", "75% PCA", "50% PCA")
w <- function(col) { x <- reshape(nn[, c("data_set", "representation", col)], idvar = "data_set",
                                  timevar = "representation", direction = "wide"); x <- x[order(x$data_set), ]
                     names(x) <- sub(paste0("^", col, "\\."), "", names(x)); stopifnot(nrow(x) == 20); x }
A <- w("accuracy"); B <- w("dispersion_b")
rows <- list(); unr <- list()
for (i in seq_along(REPS)) {
  r <- REPS[i]; k <- pcs$pcs[pcs$representation == r]
  nodes <- if (min(k) == max(k)) as.character(min(k)) else paste(min(k), "to", max(k))
  a <- A[[r]]; b <- B[[r]]
  row <- c(LAB[i], nodes, sprintf("%s (%s)", f3(mean(a)), f3(sd(a) / sqrt(20))),
           sprintf("%s (%s)", f3(mean(b)), f3(sd(b) / sqrt(20))), "", "", "")
  u <- data.frame(representation = r, accuracy_mean = mean(a), accuracy_se = sd(a) / sqrt(20),
                  b_mean = mean(b), b_se = sd(b) / sqrt(20))
  if (r != "original") {
    pa <- paired(a, A$original); pb <- paired(b, B$original)
    lab <- sub("complete", "complete PCA", sub("%$", "% PCA", r))
    g <- ag[ag$representation == lab, ]; stopifnot(nrow(g) == 20)
    row[5] <- sprintf("%s (%.4f); %s", sgn(pa["mean"], 3), pa["se"], fp(pa["p"]))
    row[6] <- sprintf("%s (%.4f); %s", sgn(pb["mean"], 3), pb["se"], fp(pb["p"]))
    row[7] <- sprintf("%s (%s)", f3(mean(g$r_validation)), f3(min(g$r_validation)))
    u <- cbind(u, acc_diff = pa["mean"], acc_diff_se = pa["se"], acc_diff_p = pa["p"], b_diff = pb["mean"],
               b_diff_se = pb["se"], b_diff_p = pb["p"], b_lower_in = pb["n_lower"],
               cor_mean = mean(g$r_validation), cor_min = min(g$r_validation))
  }
  rows[[i]] <- row; unr[[i]] <- u
}
t1 <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(t1) <- c("Representation", "Nodes", "Accuracy", "b", "Difference in accuracy (SE); P",
               "Difference in b (SE); P", "Correlation with original features")
write.csv(t1, file.path(OUT, "table1.csv"), row.names = FALSE)
u <- do.call(rbind, lapply(unr, function(x) { for (n in setdiff(names(unr[[5]]), names(x))) x[[n]] <- NA; x[names(unr[[5]])] }))
write.csv(u, file.path(OUT, "table1_unrounded.csv"), row.names = FALSE)
# Table 1 as printed in the manuscript
exp <- c("1200", "0.533 (0.017)", "0.853 (0.031)", "", "", "",
         "1054", "0.535 (0.017)", "0.857 (0.031)", "+0.002 (0.0005); <0.001", "+0.004 (0.0011); 0.004", "0.999 (0.999)",
         "626 to 628", "0.532 (0.017)", "0.807 (0.031)", "\u22120.001 (0.0024); 0.60", "\u22120.046 (0.0044); <0.001", "0.990 (0.984)",
         "304 to 306", "0.526 (0.016)", "0.787 (0.030)", "\u22120.007 (0.0069); 0.34", "\u22120.066 (0.0137); <0.001", "0.925 (0.900)",
         "128 to 129", "0.483 (0.017)", "0.779 (0.034)", "\u22120.050 (0.0131); 0.001", "\u22120.074 (0.0217); 0.003", "0.825 (0.762)")
got <- as.vector(t(as.matrix(t1[, -1])))
lab <- as.vector(t(outer(t1$Representation, names(t1)[-1], paste, sep = " | ")))
table1 <- got; compare(table1, exp, lab)
