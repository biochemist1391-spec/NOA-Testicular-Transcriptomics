# Direction-specific GO over-representation analysis.
# RECONSTRUCTED script: the code originally used for the reported results was not retained.
# Specification: provenance audit (2026-12-18) and the reported output tables.
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(AnnotationDbi)
})
dir.create("results", showWarnings = FALSE)
s <- read.csv("data/shared_gene_directions.csv", stringsAsFactors = FALSE)
m <- AnnotationDbi::select(org.Hs.eg.db, keys = s$Gene_symbol,
                           keytype = "SYMBOL", columns = "ENTREZID")
m <- unique(m[!is.na(m$ENTREZID), ])
n <- table(m$SYMBOL)
m <- m[m$SYMBOL %in% names(n)[n == 1], ]          # one-to-one mappings only
ids <- function(sym) unique(m$ENTREZID[m$SYMBOL %in% sym])
universe <- ids(s$Gene_symbol)
targets <- lapply(c(Down = "Down", Up = "Up"), function(d)
  ids(s$Gene_symbol[s$GSE9210_direction == d & s$GSE190752_direction == d]))
cat("background:", length(universe), "(expected 11325)\n")
cat("Up:", length(targets$Up), "(expected 4868)  Down:", length(targets$Down), "(expected 3682)\n")

all <- list()
for (ont in c("BP", "CC", "MF")) {
  res <- do.call(rbind, lapply(names(targets), function(d) {
    e <- enrichGO(gene = targets[[d]], universe = universe, OrgDb = org.Hs.eg.db,
                  keyType = "ENTREZID", ont = ont, pAdjustMethod = "BH",
                  pvalueCutoff = 0.05, qvalueCutoff = 0.2,
                  minGSSize = 10, maxGSSize = 500, readable = TRUE)
    data.frame(Direction = d, Ontology = ont, as.data.frame(e))
  }))
  write.csv(res, sprintf("results/go_%s.csv", tolower(ont)), row.names = FALSE)
  all[[ont]] <- res
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
