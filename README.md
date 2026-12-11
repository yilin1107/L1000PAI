
<!-- README.md is generated from README.Rmd. Please edit that file -->

# L1000PAI

`L1000PAI` is an R package for **direction-aware perturbation activity
inference** from ranked transcriptomic signatures using L1000-style
perturbation-signature libraries.

The package supports:

- **paired libraries** with `Up` / `Down` signatures
- **single-signature libraries** with one consensus signature per
  perturbagen
- **one-step analysis** through `run_l1000_pai()`
- **L1000 signature libraries** downloaded and verified by the companion
  package `L1000PAIdata`
- **ExpressionSet-to-rank pipeline** for direct use after transcriptomic
  preprocessing
- **library-aware score direction handling** for drug-like versus
  target-activity libraries

## Installation

``` r
# install.packages("remotes")
remotes::install_github("yilin1107/L1000PAIdata")
remotes::install_github("yilin1107/L1000PAI")

# Download and verify the CRISPR knockout and chemical perturbation libraries
# (about 32 MB, once per machine):
L1000PAIdata::download_l1000pai_data(c("crispr", "chem"))
```

`L1000PAI` depends on Bioconductor packages (`clusterProfiler`, `limma`,
`Biobase`, `AnnotationDbi`, `org.Hs.eg.db`, `fgsea`). If they are
missing, install them first with `BiocManager::install()`.

The signature libraries are not distributed with either package.
`L1000PAIdata` fetches them from their public source and accepts a file
only when its content matches the reference release used for the
L1000PAI analyses; see the [`L1000PAIdata`
README](https://github.com/yilin1107/L1000PAIdata) for sources, terms of
use and data citations.

## Quick start: one-call report

`pai_deg_report()` turns a differential-expression table (limma, DESeq2 or
edgeR output) into a PDF report of up to 19 pages written for readers who are not
specialists, an Excel workbook with every table behind it, and an RDS file
with the R objects. Gene symbols, Ensembl or Entrez IDs and the ranking
statistic are recognised automatically; the L1000 libraries are downloaded on
first use.

```r
library(L1000PAI)
deg <- read.csv("treated_vs_control_limma.csv")   # one row per tested gene
pai_deg_report(deg, contrast = "Treated vs control", out_dir = "L1000PAI_report")
```

Each page answers one question (Was the table read correctly? Which gene
knockouts and which compounds does the contrast resemble? Which pathways? What
should be checked before drawing conclusions?). Seven quality checks flag
weak coverage, few calls, many Discordant pairs, a proliferation signal in the
input, compounds that are common hits in unrelated perturbation experiments, and
called genes absent from the input. The checks are aids to interpretation, not
validation of the calls.

## Browser interface

``` r
install.packages(c("shiny", "bslib", "DT"))   # once
L1000PAI::pai_app()
```

`pai_app()` opens the same report in a web browser. The steps are:

- upload a differential-expression table (CSV, TSV or XLSX), or use the bundled example;
- check which gene column and ranking statistic will be used;
- run the report;
- download the PDF, the Excel workbook and the result object.

The gene, compound and pathway tabs draw the main plots of the package. The number of items, the direction and
the pathway collection can be changed on the page. Rows selected in a table are shown in the evidence card, and
every plot can be saved as PDF or PNG. A saved result (`_objects.rds`) opens without scoring again.

The interface runs on your computer. A report takes 4-5 minutes and about 6 GB of memory.

### Without installing R

The container image serves the same interface:

``` sh
docker run --rm -p 3838:3838 -v l1000pai-cache:/cache ghcr.io/yilin1107/l1000pai:1.2.0
```

Then open <http://localhost:3838>.
- **Memory:** give Docker at least 8 GB.
- **Libraries:** the L1000 libraries are downloaded into the `l1000pai-cache` volume at the first run.
- **Building the image yourself:** run `docker build -f docker/Dockerfile -t l1000pai .` from the repository root.

## Main ideas

`L1000PAI` supports two related perturbation-analysis settings.

### 1. Paired libraries

For paired libraries, perturbagen activity is summarized using a
direction-aware score:

- `NES_Down - NES_Up`
- or `NES_Up - NES_Down`

The direction is controlled by `score_direction` and can be resolved
automatically according to the library type.

Paired inference separates two statistical questions:

- `padj_coherent` is the strict directional intersection-union test:
  both Up and Down arms must support the same activity direction.
- `activity_gls_z` and `p_gls_global` quantify a shared latent activity
  when synchronized Up/Down null draws are supplied.

The GLS p-value is deliberately not used as a replacement for
`padj_coherent`. A strong single arm may support latent activity without
proving that both arms are coherent. Legacy `activity_score`,
`p_combined`, and `padj_combined` columns remain available for
comparisons.

Typical defaults are:

- `crispr` -\> `down_minus_up`
- `single_drug`, `chem`, `ligand`, `oe`, `kinase_gpcr` -\>
  `up_minus_down`

### 2. Single-signature libraries

For single-signature libraries, the package summarizes and classifies
enrichment directly from a single `NES` per perturbagen.

## Core workflow

The main one-step wrapper is `run_l1000_pai()`.

### Minimal paired example with a user-supplied TERM2GENE table

``` r
library(L1000PAI)

de_tbl <- data.frame(
  gene = c("GeneA", "GeneB", "GeneC", "GeneD", "GeneE", "GeneF"),
  stat = c(3, 2, 1, -1, -2, -3),
  stringsAsFactors = FALSE
)

term2gene_paired <- data.frame(
  term = c(
    "DrugA_Up", "DrugA_Up",
    "DrugA_Down", "DrugA_Down",
    "DrugB_Up", "DrugB_Up",
    "DrugB_Down", "DrugB_Down"
  ),
  gene = c(
    "GeneE", "GeneF",
    "GeneA", "GeneB",
    "GeneA", "GeneB",
    "GeneE", "GeneF"
  ),
  stringsAsFactors = FALSE
)

res <- run_l1000_pai(
  x = de_tbl,
  gene_col = "gene",
  stat_col = "stat",
  term2gene = term2gene_paired,
  library_mode = "paired",
  score_direction = "down_minus_up",
  min_gs_size = 2,
  max_gs_size = 500,
  pvalue_cutoff = 1,
  seed = TRUE,
  combine_p_method = "max",
  activity_threshold = 0.5,
  classify_p_value_threshold = 0.25
)

res
```

### Extract results

``` r
result_mode(res)
head(gsea_table(res))
head(result_table(res))
pai_metadata(res)
```

## Stepwise workflow

``` r
ranks <- rank_genes(de_tbl, gene_col = "gene", stat_col = "stat")
ranks
```

``` r
gsea_res <- run_l1000_gsea(
  ranks = ranks,
  term2gene = term2gene_paired,
  min_gs_size = 2,
  max_gs_size = 500,
  pvalue_cutoff = 1,
  seed = TRUE,
  by = "fgsea"
)

head(gsea_res)
```

``` r
pair_res <- collapse_pairs(
  gsea_table = gsea_res,
  combine_p_method = "max",
  score_direction = "down_minus_up"
)

pair_res
```

``` r
classified_res <- classify_activity(
  pair_table = pair_res,
  activity_threshold = 0.5,
  p_value_threshold = 0.25,
  score_direction = "down_minus_up"
)

classified_res
```

## Covariance-aware paired scoring

`score_joint_activity()` estimates a separate 2-by-2 null covariance for
every perturbagen. Its `joint_null` input must contain synchronized
draws with this schema:

``` text
perturbagen | permutation_id | NES_Up | NES_Down
```

For example, after generating the null draws with a common permutation
index:

``` r
pair_gls <- score_joint_activity(
  pair_table = pair_res,
  joint_null = joint_null,
  score_direction = "down_minus_up",
  min_null_draws = 100,
  ridge = 0
)

pair_gls[, c(
  "perturbagen", "activity_score", "activity_gls_z",
  "p_gls_global", "padj_coherent", "heterogeneity_Q"
)]
```

Do not construct `joint_null` from the observed perturbagen rows. It
must come from common gene-label, sample-label, block-respecting, or
residual permutations. The default fgsea summary does not expose
synchronized null draws, so the package will not silently assume zero
Up/Down correlation.

Strict calls with a GLS score threshold can be made without changing the
conjunction evidence column:

``` r
classified_gls <- classify_activity(
  pair_gls,
  score_col = "activity_gls_z",
  p_col = "padj_coherent",
  activity_threshold = 1,
  p_value_threshold = 0.05,
  score_direction = "down_minus_up"
)
```

## ExpressionSet workflow

`L1000PAI` also provides helpers for moving from an `ExpressionSet` to a
ranked gene signature suitable for L1000PAI.

### Inspect an `ExpressionSet`

``` r
inspect_eset(eset)
```

### Convert an `ExpressionSet` to `rank_input`

``` r
res_eset <- eset_to_rank_input(
  eset = eset,
  group_col = "source_name_ch1",
  control_label = "MCF7_unstimulated",
  case_label = "MCF7_Nutlin stimulated",
  stat_col = "t",
  use_voom = "auto"
)

head(res_eset$rank_input)
head(res_eset$tt_gene[, c("SYMBOL", "logFC", "adj.P.Val", "t")], 20)
```

### Run L1000PAI directly from `rank_input`

``` r
res_pai <- run_l1000_pai(
  x = res_eset$rank_input,
  gene_col = "gene",
  stat_col = "stat",
  library = "chem",
  library_mode = "auto",
  score_direction = "auto",
  by = "DOSE",
  nPerm = 1000,
  min_gs_size = 5,
  max_gs_size = 500,
  pvalue_cutoff = 1,
  seed = TRUE
)

head(result_table(res_pai), 20)
```

## Signature libraries from `L1000PAIdata`

`L1000PAI` can analyze any user-supplied `TERM2GENE` table. The L1000
libraries are provided by the companion package `L1000PAIdata`:

``` r
available_l1000_libraries()
L1000PAIdata::download_l1000pai_data("all")   # crispr, chem and kinase/GPCR
L1000PAIdata::list_l1000pai_data_files()
```

The `ligand`, `oe` and `single_drug` libraries have no confirmed public
source and are not downloaded; a local copy whose content matches the
reference release can be added with
`L1000PAIdata::register_l1000pai_data_file()`.

## Switching across libraries

The same ranked transcriptomic input can be analyzed against different
libraries by switching the `library` argument.

``` r
res_crispr <- run_l1000_pai(
  x = tt,
  gene_col = "gene",
  stat_col = "t",
  library = "crispr",
  library_mode = "auto",
  score_direction = "auto"
)

res_chem <- run_l1000_pai(
  x = tt,
  gene_col = "gene",
  stat_col = "t",
  library = "chem",
  library_mode = "auto",
  score_direction = "auto"
)

res_kg <- run_l1000_pai(
  x = tt,
  gene_col = "gene",
  stat_col = "t",
  library = "kinase_gpcr",
  library_mode = "auto",
  score_direction = "auto"
)
```

Individual libraries can also be retrieved directly:

``` r
gmt_crispr <- get_l1000_library("crispr")
gmt_chem <- get_l1000_library("chem")
gmt_kg <- get_l1000_library("kinase_gpcr")
```

## Paired versus single-signature modes

`L1000PAI` can automatically detect library structure:

``` r
term2gene_single <- data.frame(
  term = c("TP53", "TP53", "RB1", "RB1"),
  gene = c("GeneA", "GeneB", "GeneE", "GeneF"),
  stringsAsFactors = FALSE
)

detect_library_mode(term2gene_paired)
detect_library_mode(term2gene_single)
```

When `library_mode = "auto"`, `run_l1000_pai()` chooses:

- **paired mode** for `Up` / `Down` libraries
- **single mode** for consensus-signature libraries

## Result-table utilities

To make downstream merging and plotting easier, paired result tables
also include a unified `term` column equal to `perturbagen`.

Utility helpers are also available for compareCluster-like workflows:

``` r
tbl <- result_table(res_pai)

tbl2 <- add_cluster_column(tbl)
head(tbl2[, c("Cluster", "term")])
```

``` r
final_merged_df <- prepare_cluster_result(
  df = single_drug_df,
  other = multi_drug_df
)
```

These helpers strip common directional suffixes such as:

- `-up` / `-dn`
- `_Up` / `_Down`
- `Up` / `Down`

## GSEA backend notes

`run_l1000_pai()` supports both:

- `by = "fgsea"`
- `by = "DOSE"`

Recommended usage:

- use `by = "fgsea"` for typical runs
- use `by = "DOSE", nPerm = 1000` when needed for backend compatibility
- avoid manually passing `nPerm` to `fgsea` mode

### Reproducing published results

The fgsea multilevel P values are Monte Carlo estimates, and their
implementation has changed between Bioconductor releases. With the same seed,
newer releases (for example fgsea 1.38.0, clusterProfiler 4.20.2 and DOSE
4.6.0) give the same normalised enrichment scores as the releases used for the
L1000PAI manuscript, within 3e-6, but some P values differ, so some calls near
the threshold change between called and not called. To reproduce published
results exactly, install the Bioconductor 3.20 releases of the three scoring
packages (fgsea 1.32.4, DOSE 4.0.1, clusterProfiler 4.14.6) into a separate
library and put it first on the library path:

```r
source(system.file("scripts", "install_pinned_scoring_packages.R",
                   package = "L1000PAI"))   # into ./pai_scoring_lib or PAI_SCORING_LIB
# then, in a new R session:
.libPaths(c("pai_scoring_lib", .libPaths()))
library(L1000PAI)
```

The three packages are built from source (Windows needs Rtools); everything
else stays as installed. With these releases, scoring every term of a ranking
of more than 30,000 genes (`keep_all_terms = TRUE`) can need about 6 GB of
memory.

Seeded runs (`seed = TRUE`, the default in `pai_deg_report()`) reset the
random-number generator to the same state before fgsea, as clusterProfiler
and DOSE do, so they reproduce exactly whatever value `rng_seed` has. To see
how much the Monte Carlo P values move, score again after `set.seed()` with
`seed = FALSE`.

## Interpretation

For paired libraries, the interpretation of `Activated` / `Inhibited`
depends on score direction.

For drug-like libraries such as `chem` or `single_drug`:

- `Activated` usually indicates **concordant perturbation**
- `Inhibited` usually indicates **reverse perturbation**

For target-oriented libraries such as `crispr`, the same labels are
typically interpreted more directly as inferred target-state
relationships.

For single-signature libraries, default classes include:

- `Positive_enrichment`
- `Negative_enrichment`
- `Not_significant`

## Chem compound annotation (taxonomy 3.0.2)

Each of the 5,425 paired Chem perturbagens has a mechanism call built from
public databases. The compound is matched by structure (LINCS 2020 InChIKey
to ChEMBL), and its primary target genes and action are taken from the first
of: ChEMBL drug mechanisms, the IUPHAR/BPS Guide to PHARMACOLOGY primary
targets, the LINCS 2020 compound annotation, or ChEMBL bioactivity
(pChEMBL >= 6.5 on human single proteins). Each call carries:

- an evidence tier: `A` curated mechanism, `B` bioactivity only, `C`/`D` only
  the earlier label, `U` unknown, `X` not a small molecule;
- a confidence flag: `corroborated` when a second independent source agrees,
  `single`, or `conflict`;
- three class levels (`TargetClass`, `FamilyClass`, `BroadClass`) and the
  record identifiers behind it.

Where the databases are known to be wrong or misleading, an author decision
replaces or relabels them and is listed in
`get_chem_family_catalog("curation_log")`. Mubritinib is assigned to
mitochondrial complex I rather than ERBB2. RG-7388 and AMG-232, whose ChEMBL
mechanism names the MDM2-p53 interaction, are labelled MDM2-p53 interaction
inhibitors with primary gene MDM2; this relabel is the only difference between
taxonomy 3.0.2 (L1000PAI 1.1.1) and 3.0.1 (L1000PAI 1.1.0).

``` r
calls <- get_l1000_annotation_catalog("chem")            # one row per compound
chem_tables <- build_l1000_annotation_tables(chem_result) # class summaries
evidence <- get_chem_family_catalog("evidence")           # records per call
```

Strict mechanism families keep the curated v2 families and grade each
membership: `A` the family rule is met and two sources agree; `B` a curated v2
member that the new evidence does not contradict; `C` a single-source
candidate; `U` a v2 member contradicted by the new evidence. The default
`evidence_tier = c("A", "B")` keeps the first two.

``` r
chem_long <- annotate_chem_families(
  chem_result,
  family_level = "direct_moa",
  evidence_tier = c("A", "B")
)
verify_chem_family_catalogs()
```

`annotate_chem_families()` returns a long many-to-many mapping and performs no
family aggregation or enrichment. Use the frozen `analysis_unit_id` downstream
so aliases of one drug programme give a single vote. The earlier annotation
stays available: `get_l1000_annotation_catalog("chem", version = "legacy")`
and `annotate_chem_families(..., version = "2.0.0")`.

## Plotting the results

From version 1.1.0, plotting functions draw the calls, their two arms and the
pathways enriched among the Activated and the Inhibited targets. Colour means
direction only: Activated targets are warm, Inhibited targets cool and
Discordant targets lavender diamonds. Every function returns a ggplot or
patchwork object with the values drawn in `attr(p, "plot_data")` and a
recommended size that `pai_save()` uses.

``` r
res <- run_l1000_pai(x = rank_input, library = "crispr")

# targets
pai_dotplot(res, n = 10)              # top calls in each direction
pai_armplot(res, label = "TP53")      # both arms of every target
pai_evidence_card(res, n = 20)        # result table with a two-arm glyph
pai_gseaplot(res, "TP53")             # running sums of the two arms

# pathways of the Activated and of the Inhibited targets
e <- pai_enrich(res)                  # GO, KEGG, Reactome, Elsevier
pai_gobubble(e)
pai_gocircle(e, n = 10)
pai_armmap(e, n = 8)                  # pathway members on the two arms
pai_ladder(e, n = 20)                 # members' activity scores, pathway by pathway

# hub genes of the Inhibited pathways
h <- pai_enrich_hubs(e, direction = "Inhibited")
pai_hubplot(h)

p <- pai_gocircle(e, n = 20)
pai_save(p, "gocircle_top20.pdf")     # saved at its recommended size
```

`n` always means the top n; `terms` and `targets` choose by name. The
z-score of the GOplot-style displays defaults to a balanced z-score that allows
for the different sizes of the two call lists; `z = "goplot"` gives GOplot's
(up - down) / sqrt(n). `?pai_plotting` lists every function, and
`pai_use_palette()` and `pai_style_guide()` show the colours.

Save PDF files with `pai_save()` or `ggsave(..., device = cairo_pdf)`. The
labels use arrows, a dagger and the greater-or-equal sign, which R's base
`pdf()` device (the default of `ggsave()` for PDF files) replaces with dots.

`pai_enrich()` builds GO sets from org.Hs.eg.db and downloads KEGG, Reactome
and the Elsevier Pathway Collection from Enrichr on first use (Enrichr's terms
of use apply); a GMT file of your own also works, for example
`pai_enrich(res, collections = c(MySets = "my_sets.gmt"))`.

## Suggested downstream analyses

Typical downstream uses include:

- ranking candidate perturbagens by `activity_gls_z`, legacy
  `activity_score`, or `NES`
- filtering strict paired calls on `padj_coherent`
- separating `Activated` and `Inhibited` perturbagens
- extracting perturbagen genes for downstream ORA or GSEA
- comparing direct DEG-based enrichment with perturbation-inferred
  regulator-level enrichment
- switching across the `crispr`, `chem` and `kinase_gpcr` libraries
- visualizing KEGG pathways with `pathview`

## Citation

``` r
citation("L1000PAI")
```

When you use the L1000 libraries, also cite the data sources listed in
the [`L1000PAIdata` README](https://github.com/yilin1107/L1000PAIdata).

## License

The package code is released under the MIT license. The signature
libraries are not part of the package and remain under the terms of
their providers.

The Chem taxonomy 3.0.2 data files in `inst/extdata/annotation_catalogs/v3`
are adapted from ChEMBL (CC BY-SA 3.0) and the Guide to PHARMACOLOGY (ODbL /
CC BY-SA 4.0) and are released under CC BY-SA 4.0; see `LICENSE_DATA.md` in
that folder. Please cite ChEMBL and the Guide to PHARMACOLOGY when you use
them.

The MSigDB Hallmark E2F targets and G2M checkpoint gene sets in
`inst/extdata/report`, used by the proliferation check of `pai_deg_report()`,
are distributed by the Broad Institute under CC BY 4.0 (copyright 2004-2025
Broad Institute); please cite Liberzon et al., Cell Systems 2015. The
common-hit reference in the same folder is part of L1000PAI (MIT); that
folder's `README.md` describes how it was made.
