# Table 3: predictive ability / regression coefficient (b) in barley with the original features, complete PCA and
# truncated PCA (leave-one-year-out, MGBLUPg of Guo et al. 2023), and the barley numbers quoted in the Results text.
# Inputs : ../results/03_barley/<trait>/result_*.csv        output files of barley_corrected.R and barley_p31.R
#          ../results/03_barley/guo2023_published.csv        published values (Guo et al. 2023, Tables 2 and 4)
#          ../results/03_barley/ebv_original_vs_complete_pca.csv  largest difference between predicted breeding values
# Outputs: output/table3.csv (as printed), output/table3_unrounded.csv; checks against the manuscript.
# Usage  : Rscript make_table3.R
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "common.R"))
B <- file.path(RES, "03_barley")
TR <- c(FS = "Filtering speed", EY = "Extract yield", WC = "Wort colour", BG = "\u03b2-glucan", WV = "Wort viscosity")
FILES <- c(gblup = "result_GBLUP.csv", original = "result_MGBLUP_full_g.csv", complete = "result_MGBLUP_pc_complete_g.csv",
           pc95 = "result_MGBLUP_pc95_g_fixed.csv", pc75 = "result_MGBLUP_pc75_g_fixed.csv", pc50 = "result_MGBLUP_pc50_g_fixed.csv")
guo <- read.csv(file.path(B, "guo2023_published.csv"))
rd <- function(t, f) read.csv(file.path(B, t, FILES[[f]]), colClasses = c(year = "character"))
pooled <- function(t, f) { x <- rd(t, f); x[x$year == "pooled", ] }
U <- do.call(rbind, lapply(names(TR), function(t) do.call(rbind, lapply(names(FILES), function(f) {
  p <- pooled(t, f); data.frame(trait = t, representation = f, cor = p$cor, reg = p$reg,
                                c2m = if ("c2m" %in% names(p)) p$c2m else NA, h2m = if ("h2m" %in% names(p)) p$h2m else NA) }))))
write.csv(U, file.path(OUT, "table3_unrounded.csv"), row.names = FALSE)
v <- function(t, f, k) U[U$trait == t & U$representation == f, k]
cell <- function(r, b) sprintf("%.2f / %.2f", r, b)
rows <- lapply(names(TR), function(t) { g <- guo[guo$trait == t, ]
  c(TR[[t]], cell(g$mgblupg_cor, g$mgblupg_reg), sapply(c("original", "complete", "pc95", "pc75", "pc50"),
                                                        function(f) cell(v(t, f, "cor"), v(t, f, "reg")))) })
t3 <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
nodes <- function(f) { n <- unlist(lapply(names(TR), function(t) { x <- rd(t, f); as.integer(x$nodes[x$year %in% c("2014", "2015", "2016")]) }))
                       if (min(n) == max(n)) sprintf("%d PC%s", min(n), if (min(n) == 1) "" else "s") else sprintf("%d to %d PCs", min(n), max(n)) }
names(t3) <- c("Trait", "Guo et al. (24018 features)", "Original features (24018)", sprintf("Complete PCA (%s)", nodes("complete")),
               sprintf("95%% PCA (%s)", nodes("pc95")), sprintf("75%% PCA (%s)", nodes("pc75")), sprintf("50%% PCA (%s)", nodes("pc50")))
write.csv(t3, file.path(OUT, "table3.csv"), row.names = FALSE, fileEncoding = "UTF-8")
exp <- c("0.13 / 1.19", "0.14 / 1.04", "0.14 / 1.04", "0.14 / 1.04", "0.13 / 0.95", "0.13 / 0.94",
         "0.27 / 1.05", "0.27 / 1.08", "0.27 / 1.08", "0.27 / 1.05", "0.27 / 1.00", "0.27 / 0.99",
         "0.30 / 0.75", "0.30 / 0.74", "0.30 / 0.74", "0.30 / 0.76", "0.30 / 0.77", "0.30 / 0.75",
         "0.22 / 0.86", "0.23 / 0.78", "0.23 / 0.78", "0.21 / 0.76", "0.19 / 0.65", "0.19 / 0.63",
         "0.12 / 0.56", "0.14 / 0.52", "0.14 / 0.52", "0.13 / 0.54", "0.11 / 0.42", "0.11 / 0.42")
got <- c(as.vector(t(as.matrix(t3[, -1]))), names(t3)[4:7])
lab <- c(as.vector(t(outer(names(TR), names(t3)[-1], paste, sep = " | "))), "header complete", "header 95%", "header 75%", "header 50%")
table3 <- got
compare(table3, c(exp, "Complete PCA (1317 to 1782 PCs)", "95% PCA (11 to 20 PCs)", "75% PCA (2 to 3 PCs)", "50% PCA (1 PC)"), lab)
# PCs per held-out year (Methods)
cp <- rd("BG", "complete"); cp <- cp[cp$year %in% c("2014", "2015", "2016"), c("year", "nodes")]
# Results text
# "within L" of the published (two-decimal) values: unrounded, or only after rounding ours to two decimals
within <- function(x, pub, L) { d <- max(abs(x - pub)); d2 <- max(abs(round(x, 2) - pub))
  if (d <= L + 1e-12) sprintf("within %g", L) else if (d2 <= L + 1e-12)
    sprintf("within %g only at two decimals (largest unrounded difference %.4f)", L, d) else sprintf("not within %g (%.4f)", L, d) }
ebv <- read.csv(file.path(B, "ebv_original_vs_complete_pca.csv"))
o <- sapply(names(TR), function(t) v(t, "original", "cor")); gb <- sapply(names(TR), function(t) v(t, "gblup", "cor"))
share <- function(t, f) (v(t, f, "cor") - v(t, "gblup", "cor")) / (v(t, "original", "cor") - v(t, "gblup", "cor"))
b_lower <- sapply(names(TR), function(t) v(t, "pc50", "reg") < v(t, "original", "reg") & v(t, "pc75", "reg") < v(t, "original", "reg"))
text_table3 <- c(paste(cp$nodes, collapse = " / "),
  within(o, guo$mgblupg_cor, 0.02), within(gb, guo$gblupg_cor, 0.01),
  within(sapply(names(TR), function(t) v(t, "original", "c2m")), guo$c2m, 0.02),
  within(sapply(names(TR), function(t) v(t, "original", "h2m")), guo$h2m, 0.02),
  sprintf("%.5f / %.1f", ebv$max_abs_diff_ebv[ebv$trait == "BG"], ebv$sd_ebv_full[ebv$trait == "BG"]),
  sprintf("%s", ebv$trait[which.max(ebv$max_abs_diff_ebv)]),
  sprintf("%.3f to %.3f; %.3f to %.3f", gb["BG"], o["BG"], gb["WV"], o["WV"]),
  sprintf("%.0f%% and %.0f%%", 100 * share("BG", "pc95"), 100 * share("WV", "pc95")),
  sprintf("%s", all(c(share("BG", "pc75"), share("BG", "pc50"), share("WV", "pc75"), share("WV", "pc50")) <= 0)),
  sprintf("%d of 5", sum(b_lower)),
  sprintf("%.0f- to %.0f-fold", 24018 / max(cp$nodes), 24018 / min(cp$nodes)))
compare(text_table3,
  c("1758 / 1782 / 1317", "within 0.02", "within 0.01", "within 0.02", "within 0.02", "0.00017 / 28.4", "BG",
    "0.194 to 0.229; 0.112 to 0.136", "58% and 90%", "TRUE", "4 of 5", "13- to 18-fold"),
  c("complete PCA PCs, 2014 / 2015 / 2016 held out", "max |original - Guo| predictive ability", "max |GBLUP - Guo GBLUPg|",
    "max |c2m - Guo|", "max |h2m - Guo|", "largest EBV difference / SD (beta-glucan)", "trait with the largest EBV difference",
    "GBLUP to MGBLUP, beta-glucan; wort viscosity", "metabolomic gain kept at 95%", "no gain kept at 75% or 50%",
    "b lower at 75% and 50% than original", "reduction of the omics layer, 24,018 features / complete PCs (Discussion)"))
