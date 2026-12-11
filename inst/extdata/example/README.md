# Example input

`GSE47042_MCF7_nutlin3a_ranking.csv` is a ranked differential-expression result for GEO series GSE47042: MCF7 cells
treated with Nutlin-3a compared with vehicle.

- **Columns:** `gene` holds the gene symbol; `stat` holds the limma moderated t statistic.
- **Size:** 14,818 genes.
- **Used for:** the example of `pai_app()` and of the one-call report.

To run the same report from R:

```r
deg <- read.csv(system.file("extdata", "example", "GSE47042_MCF7_nutlin3a_ranking.csv", package = "L1000PAI"))
pai_deg_report(deg, contrast = "GSE47042: MCF7, Nutlin-3a vs vehicle", out_dir = "report")
```
