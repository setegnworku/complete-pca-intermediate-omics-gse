# Shared helpers for the table scripts in 05_results.
# Paired comparisons: difference = representation minus original features within data set; mean, SE (SD / sqrt(n))
# and two-sided paired t-test over data sets.
args_all <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args_all[grep("^--file=", args_all)])))
RES <- file.path(HERE, "..", "results")
OUT <- file.path(HERE, "output")
dir.create(OUT, showWarnings = FALSE)

paired <- function(x, ref) {
  d <- x - ref
  c(mean = mean(d), se = sd(d) / sqrt(length(d)), p = t.test(x, ref, paired = TRUE)$p.value,
    n = length(d), n_lower = sum(d < 0))
}
f3 <- function(v) sprintf("%.3f", v)
sgn <- function(v, dig) { s <- sprintf(paste0("%+.", dig, "f"), v); sub("^\\+(0\\.0+)$", "\\1", s) }
fp <- function(p) ifelse(p < 0.001, "<0.001", ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))
norm <- function(s) gsub("\u2212", "-", trimws(s))          # printed minus sign -> ASCII
compare <- function(got, expected, label) {
  ok <- norm(got) == norm(expected)
  res <- data.frame(item = label, script = got, manuscript = expected, match = ifelse(ok, "matched", "NOT MATCHED"))
  if (any(!ok)) print(res[!ok, ], row.names = FALSE, right = FALSE)
  cat(sprintf("%s: %d of %d values matched\n\n", deparse(substitute(got)), sum(ok), length(ok)))
  invisible(res)
}
