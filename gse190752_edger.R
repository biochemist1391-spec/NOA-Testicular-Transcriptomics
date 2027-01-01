# GSE190752 gene-level NOA vs OA (edgeR TMM + robust quasi-likelihood) with leave-one-out.
# REIMPLEMENTED from the Methods text; not the original script. The original filtering rule
# was not retained, so the genes listed in the reported results are used as the filtered set.
# Usage: Rscript reimplementation/gse190752_edger.R counts.csv samples.csv
#   counts.csv: gene symbol in column 1, one column of raw counts per sample (from the GEO
#   supplementary file of GSE190752); samples.csv: sample,group (NOA/OA)
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: gse190752_edger.R counts.csv samples.csv")
x <- read.csv(args[1], check.names = FALSE)
sm <- read.csv(args[2])
ref <- read.csv("data/gse190752_gene_results.csv.gz", check.names = FALSE)
stopifnot(!anyDuplicated(x[[1]]), all(ref$gene_id %in% x[[1]]), all(sm$sample %in% names(x)))
counts <- as.matrix(x[match(ref$gene_id, x[[1]]), sm$sample])
rownames(counts) <- ref$gene_id
run <- function(keep) {
  group <- factor(sm$group[keep], levels = c("OA", "NOA"))
  y <- normLibSizes(DGEList(counts[, keep]), method = "TMM")
  design <- model.matrix(~ group)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  list(table = topTags(glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table,
       factors = y$samples$norm.factors)
}
full <- run(seq_len(nrow(sm)))
tt <- full$table
dir.create("results", showWarnings = FALSE)
write.csv(data.frame(gene_id = rownames(counts), tt), "results/gse190752_edger.csv", row.names = FALSE)
cat("TMM factor range:", signif(range(full$factors), 4), "(reported 0.954-1.095)\n")
cat(sprintf("logFC correlation %.5f; FDR<0.05 %d (reported 11602)\n",
            cor(tt$logFC, ref$logFC), sum(tt$FDR < 0.05)))
sig <- tt$FDR < 0.05
loo <- do.call(rbind, lapply(seq_len(nrow(sm)), function(i) {
  l <- run(setdiff(seq_len(nrow(sm)), i))$table
  data.frame(omitted = sm$sample[i], retained_pct = 100 * mean(l$FDR[sig] < 0.05),
             same_direction = sum(sign(l$logFC[sig]) == sign(tt$logFC[sig])),
             r = cor(l$logFC, tt$logFC))
}))
write.csv(loo, "results/leave_one_out.csv", row.names = FALSE)
print(loo)
