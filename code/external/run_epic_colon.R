# Run the published EPIC implementation on the colon series and write its fractions.
# Input: colon_genes_log2.csv (gene x sample, log2), colon_group.csv (1 = UC baseline, 0 = control)

suppressPackageStartupMessages(library(EPIC))
ext <- "D:/new-chat/paradol/bioinfo/Paper3/ext"
out <- "D:/new-chat/paradol/bioinfo/Paper3"

m <- as.matrix(read.csv(file.path(ext, "colon_genes_log2.csv"), row.names = 1, check.names = FALSE))
grp <- read.csv(file.path(ext, "colon_group.csv"), row.names = 1)
cat("matrix", dim(m), "\n")

# EPIC expects non-log expression, so undo the log2 transform used by the in-house estimator
lin <- 2^m
cat("range", range(lin), "\n")

res <- EPIC(bulk = lin)
fr <- res$cellFractions
write.csv(fr, file.path(ext, "EPIC_original_colon_fractions.csv"))
cat("EPIC fractions", dim(fr), "\n")
print(round(colMeans(fr), 4))

# group means and a Welch test per cell type, to compare with the in-house route
g <- grp[rownames(fr), 1]
for (ct in colnames(fr)) {
  a <- fr[g == 1, ct]; b <- fr[g == 0, ct]
  tt <- try(t.test(a, b), silent = TRUE)
  p <- if (inherits(tt, "try-error")) NA else tt$p.value
  cat(sprintf("%-14s UC %.4f  control %.4f  p %.4g\n", ct, mean(a), mean(b), p))
}
