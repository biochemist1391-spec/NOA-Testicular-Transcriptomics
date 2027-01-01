# Testicular transcriptomics in non-obstructive azoospermia (NOA vs OA)

Code and derived data for the manuscript *Cross-dataset testicular transcriptomics and human
evidence for candidate genes in non-obstructive azoospermia* (GEO: GSE9210, GSE190752; reference: GSE112013).

## Important: how this code was produced
The script originally used for the reported GO enrichment was not retained. The scripts here
were reconstructed with AI assistance (Claude, Anthropic) from the project's provenance records,
the manuscript Methods and the reported output tables.

## What has been checked
| Item | Status |
|---|---|
| Direction counts (11,453 shared; 8,648 concordant) | Recomputed, identical |
| 1,289 GO raw P values, gene membership, counts, set sizes 10-500 | Consistent with the inputs |
| Jaccard reduction (666 terms) | Identical to the reported table |
| Figures | Script runs on the reported tables |
| Full `enrichGO` re-run | Performed by the GitHub Actions workflow; see the Actions tab |
| limma and edgeR analyses | Reimplemented from Methods; **not validated against the raw data** |

## Files
| File | Purpose |
|---|---|
| `scripts/01_check_concordance.py` | Direction counts (Table 2, Fig. 3) |
| `scripts/02_go_enrichment.R` | GO over-representation analysis; writes `results/go_*.csv` |
| `scripts/03_compare_go.R` | Compares the re-run with the reported tables |
| `scripts/04_jaccard_reduction.py` | Redundancy reduction (Table S7) |
| `scripts/05_verify_go_tables.py` | Database-free check of the GO tables |
| `scripts/06_figures.py` | Figures 1-3, S1, S2 (Figures 1-2 are redrawings, styled slightly differently) |
| `reimplementation/gse9210_limma.R` | Probe-level differential expression |
| `reimplementation/gse190752_edger.R` | Gene-level differential expression and leave-one-out |
| `data/shared_gene_directions.csv` | Supporting Table S3 |
| `data/reported_go_{bp,cc,mf}.csv` | Supporting Tables S4-S6 |
| `data/reported_go_jaccard.csv` | Supporting Table S7 |
| `data/gse9210_probe_results.csv.gz` | Supporting Table S1 |
| `data/gse190752_gene_results.csv.gz` | Supporting Table S2 |
| `.github/workflows/reproduce-go.yml` | Runs scripts 02 and 03 on GitHub |
| `requirements.txt`, `LICENSE`, `.gitignore` | Python packages, MIT licence, ignored files |

## How to run
Python 3.10+ (from the repository root):

    pip install -r requirements.txt
    python scripts/01_check_concordance.py
    python scripts/04_jaccard_reduction.py
    python scripts/05_verify_go_tables.py
    python scripts/06_figures.py

R with Bioconductor 3.20 (the original run used R 4.4.3, clusterProfiler 4.14.6,
org.Hs.eg.db 3.20.0, AnnotationDbi 1.68.0):

    Rscript scripts/02_go_enrichment.R
    Rscript scripts/03_compare_go.R

## Not covered
Germline/somatic reference annotation (GSE112013), the Pearson and Spearman correlations and the
280-gene sensitivity analysis: their scripts or intermediate inputs were not retained.
