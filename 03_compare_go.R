# Compare the re-run (results/) with the reported tables (data/). Exit status 1 on any mismatch.
ok <- TRUE
report <- character()
for (ont in c("bp", "cc", "mf")) {
  new <- read.csv(sprintf("results/go_%s.csv", ont))
  old <- read.csv(sprintf("data/reported_go_%s.csv", ont))
  key <- function(x) paste(x$Direction, x$ID)
  missing <- setdiff(key(old), key(new)); extra <- setdiff(key(new), key(old))
  i <- match(key(old), key(new)); f <- !is.na(i)
  bad_count <- sum(old$Count[f] != new$Count[i[f]])
  rel <- function(a, b) if (length(a)) max(abs(a - b) / a) else 0
  p <- rel(old$pvalue[f], new$pvalue[i[f]]); q <- rel(old$p.adjust[f], new$p.adjust[i[f]])
  pass <- !length(missing) && !length(extra) && bad_count == 0 && p < 1e-6 && q < 1e-6
  ok <- ok && pass
  report <- c(report, sprintf(
    "%s: %s | reported %d, re-run %d, missing %d, extra %d, count mismatches %d, max rel. diff P %.1e, adj.P %.1e",
    toupper(ont), if (pass) "PASS" else "FAIL", nrow(old), nrow(new),
    length(missing), length(extra), bad_count, p, q))
}
writeLines(report); writeLines(report, "results/comparison_report.txt")
if (!ok) quit(status = 1)
