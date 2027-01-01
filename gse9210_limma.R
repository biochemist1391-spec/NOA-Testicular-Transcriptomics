# GSE9210 probe-level NOA vs OA (limma, robust empirical Bayes).
# REIMPLEMENTED from the Methods text; not the original script.
# Usage: Rscript reimplementation/gse9210_limma.R [expression.csv samples.csv]
#   without arguments the series is downloaded from GEO (needs GEOquery).
#   expression.csv: probe ID in column 1, one column per sample; samples.csv: sample,group (NOA/OA)
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 2) {
  x <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
  sm <- read.csv(args[2]); group <- sm$group[match(colnames(x), sm$sample)]
} else {
  suppressPackageStartupMessages(library(GEOquery))
  es <- getGEO("GSE9210", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
  x <- Biobase::exprs(es)
  txt <- apply(Biobase::pData(es), 1, paste, collapse = " ")
  noa <- grepl("non[- ]?obstructive|\\bNOA", txt, ignore.case = TRUE)
  oa <- !noa & grepl("obstructive|\\bOA", txt, ignore.case = TRUE)
  group <- ifelse(noa, "NOA", ifelse(oa, "OA", NA))
  if (sum(group %in% "NOA") != 47 || sum(group %in% "OA") != 11)
    stop("Could not assign 47 NOA / 11 OA from GEO annotations; supply samples.csv instead.")
}
stopifnot(!anyNA(group))
ref <- read.csv("data/gse9210_probe_results.csv.gz", check.names = FALSE)
x <- x[intersect(as.character(ref$ID_REF), rownames(x)), ]
design <- model.matrix(~ factor(group, levels = c("OA", "NOA")))
fit <- eBayes(lmFit(x, design), robust = TRUE)
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
dir.create("results", showWarnings = FALSE)
write.csv(data.frame(ID_REF = rownames(x), tt), "results/gse9210_limma.csv", row.names = FALSE)
i <- match(rownames(x), ref$ID_REF)
cat(sprintf("probes %d (reported %d); logFC correlation %.5f; max |difference| %.3g; FDR<0.05 %d (reported 11954)\n",
            nrow(x), nrow(ref), cor(tt$logFC, ref$logFC[i], use = "complete.obs"),
            max(abs(tt$logFC - ref$logFC[i]), na.rm = TRUE), sum(tt$adj.P.Val < 0.05, na.rm = TRUE)))
