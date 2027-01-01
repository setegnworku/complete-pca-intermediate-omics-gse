#!/usr/bin/env Rscript
# Reproducibility check: does a population regenerated from its seed equal the saved one, element by element?
# ("C4" in the output = the saved population.)
# Usage: Rscript check_repro.R <new subsample.rds> <saved subsample.rds> <out.txt>
a <- commandArgs(trailingOnly = TRUE)
x <- readRDS(a[1]); y <- readRDS(a[2])
same <- identical(x, y)
parts <- sapply(names(y), function(k) identical(x[[k]], y[[k]]))
maxdiff <- sapply(names(y), function(k) if (is.numeric(y[[k]]) && length(x[[k]]) == length(y[[k]]))
  max(abs(as.numeric(unlist(x[[k]])) - as.numeric(unlist(y[[k]])))) else NA)
md5 <- unname(tools::md5sum(c(a[1], a[2])))
out <- c(sprintf("new: %s  md5 %s", a[1], md5[1]), sprintf("C4:  %s  md5 %s", a[2], md5[2]),
         sprintf("identical(whole object) = %s", same),
         sprintf("  %-7s identical = %-5s  max abs diff = %s", names(y), parts, format(maxdiff)))
writeLines(out, a[3]); cat(out, sep = "\n")
