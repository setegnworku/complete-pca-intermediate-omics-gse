# Table 2: computing cost and accuracy of NN-MM as the number of features increases (p = 500, 1,000, 1,500, 2,000; n = 500).
# Inputs : ../results/02_simulation_p_gt_n/nnmm_runs_p500_to_p2000.csv      NN-MM runs (GNU time: wall_sec, peak_rss_kB)
#          ../results/02_simulation_p_gt_n/agreement_per_replicate.csv     accuracy (accuracy_A original, accuracy_B complete
#                                                                           PCA) and correlation of predictions (ebv_agreement.py)
# Outputs: output/table2.csv (as printed), output/table2_unrounded.csv; checks the printed values and the Results text.
# The table shows the first replicate (role "timed": each run alone on one node); replicates 2 and 3 are used for
# the statement that the predictions correlated at least 0.998 in all three replicates and for the mean accuracy per p in
# the legend (checked by check_manuscript_numbers.py).
# Usage  : Rscript make_table2.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
r <- read.csv(file.path(RES, "02_simulation_p_gt_n", "nnmm_runs_p500_to_p2000.csv"))
ag <- read.csv(file.path(RES, "02_simulation_p_gt_n", "agreement_per_replicate.csv"))
t <- r[r$role == "timed", ]; stopifnot(nrow(t) == 8, all(t$seed == 1), all(t$jwas_exit == 0), all(t$load_lines_other_jobs == 0))
t$mem_gib <- t$peak_rss_kB / 1024^2; t$time_h <- t$wall_sec / 3600
rows <- list(); u <- list()
for (p in c(500, 1000, 1500, 2000)) for (rep in c("full", "pca100")) {
  x <- t[t$p == p & t$representation == rep, ]; stopifnot(nrow(x) == 1)
  a <- ag[ag$scenario == paste0("p=", p) & ag$data_set == 1, ]; stopifnot(nrow(a) == 1)
  x$accuracy <- if (rep == "full") a$accuracy_A else a$accuracy_B
  input <- if (rep == "full") sprintf("Original features (%d)", p) else "Complete PCA (499)"  # 499 nonzero PCs + 1 zero-variance column (populations.csv)
  rows[[length(rows) + 1]] <- c(sprintf("%d / 500", p), input, f3(x$accuracy),
                                if (rep == "full") "" else sprintf("%.4f", a$r_validation),
                                sprintf("%.1f GiB", x$mem_gib), sprintf("%.1f h", x$time_h))
  u[[length(u) + 1]] <- data.frame(p = p, input = rep, jobid = x$jobid, accuracy = x$accuracy,
                                   cor_with_original = if (rep == "full") NA else a$r_validation,
                                   peak_rss_kB = x$peak_rss_kB, peak_memory_gib = x$mem_gib, wall_sec = x$wall_sec, total_time_h = x$time_h)
}
t2 <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(t2) <- c("Features (p) / animals (n)", "Input (nodes)", "Accuracy", "Correlation with original features", "Peak memory", "Total time")
write.csv(t2, file.path(OUT, "table2.csv"), row.names = FALSE)
U <- do.call(rbind, u); write.csv(U, file.path(OUT, "table2_unrounded.csv"), row.names = FALSE)
exp <- c("0.548", "", "12.8 GiB", "1.6 h",   "0.546", "0.9993", "12.8 GiB", "1.5 h",
         "0.520", "", "39.6 GiB", "5.7 h",   "0.526", "0.9992", "12.8 GiB", "1.6 h",
         "0.480", "", "86.1 GiB", "12.5 h",  "0.481", "0.9991", "12.7 GiB", "1.5 h",
         "0.610", "", "151.3 GiB", "22.9 h", "0.612", "0.9987", "12.8 GiB", "1.5 h")
got <- as.vector(t(as.matrix(t2[, 3:6])))
lab <- as.vector(t(outer(paste(t2[[1]], t2[[2]]), names(t2)[3:6], paste, sep = " | ")))
table2 <- got; compare(table2, exp, lab)
# Results text
o5 <- U[U$p == 500 & U$input == "full", ]; o10 <- U[U$p == 1000 & U$input == "full", ]
o15 <- U[U$p == 1500 & U$input == "full", ]; c15 <- U[U$p == 1500 & U$input == "pca100", ]
o20 <- U[U$p == 2000 & U$input == "full", ]; c20 <- U[U$p == 2000 & U$input == "pca100", ]
P4 <- c("p=500", "p=1000", "p=1500", "p=2000")
rmin <- tapply(ag$r_validation, ag$scenario, min)
txt <- c(sprintf("%.2f", o10$wall_sec / o5$wall_sec), sprintf("%.2f", o10$peak_rss_kB / o5$peak_rss_kB),
         sprintf("%.1f", o20$wall_sec / c20$wall_sec), sprintf("%.1f", o20$peak_rss_kB / c20$peak_rss_kB),
         paste(sprintf("%.5f", rmin[P4]), collapse = " "))
text_table2 <- txt
compare(text_table2,
        c(sprintf("%.2f", o10$wall_sec / o5$wall_sec), sprintf("%.2f", o10$peak_rss_kB / o5$peak_rss_kB), "15.1", "11.9",
          paste(sprintf("%.5f", rmin[P4]), collapse = " ")),
        c("time ratio p 1,000 / 500, original ('more than tripled')", "memory ratio p 1,000 / 500, original ('more than tripled')",
          "time ratio original / complete PCA at p = 2,000 ('about 15-fold')", "memory ratio at p = 2,000 ('about 12-fold')",
          "smallest correlation over the 3 replicates, p = 500 / 1,000 / 1,500 / 2,000 ('at least 0.998')"))
stopifnot(o10$wall_sec / o5$wall_sec > 3, o10$peak_rss_kB / o5$peak_rss_kB > 3, length(rmin) == 4, all(rmin >= 0.998),
          round(o20$wall_sec / c20$wall_sec) == 15, round(o20$peak_rss_kB / c20$peak_rss_kB) == 12)
cat(sprintf("Total time, complete PCA: p = 500 %.4f h, p = 1,000 %.4f h, p = 1,500 %.4f h, p = 2,000 %.4f h\n",
            U$total_time_h[U$p == 500 & U$input == "pca100"], U$total_time_h[U$p == 1000 & U$input == "pca100"],
            c15$total_time_h, c20$total_time_h))
