test_that("the browser interface reads CSV, TSV, gzipped and XLSX tables", {
  d <- data.frame(gene = c("TP53", "MDM2", "CDKN1A"), logFC = c(1.2, -0.4, 2.1), P.Value = c(0.01, 0.2, 0.001),
                  check.names = FALSE)
  csv <- tempfile(fileext = ".csv"); utils::write.csv(d, csv, row.names = FALSE)
  tsv <- tempfile(fileext = ".tsv"); utils::write.table(d, tsv, sep = "\t", row.names = FALSE, quote = FALSE)
  gz <- tempfile(fileext = ".txt.gz"); con <- gzfile(gz, "w"); utils::write.table(d, con, sep = "\t", row.names = FALSE, quote = FALSE); close(con)
  xlsx <- tempfile(fileext = ".xlsx"); openxlsx::write.xlsx(d, xlsx)
  for (f in c(csv, tsv, gz, xlsx)) {
    r <- L1000PAI:::.app_read_table(f, basename(f))
    expect_equal(names(r), names(d))
    expect_equal(r$gene, d$gene)
    expect_equal(r$logFC, d$logFC)
  }
  one <- tempfile(fileext = ".csv"); writeLines("gene", one)
  expect_error(L1000PAI:::.app_read_table(one), "at least two columns")
})

test_that("the bundled example is found and read as the report would read it", {
  f <- L1000PAI:::.app_example_path()
  expect_true(file.exists(f))
  d <- L1000PAI:::.app_read_table(f)
  expect_equal(nrow(d), 14818)
  p <- L1000PAI:::.app_preview(d)
  expect_equal(p$n, 14818)
  expect_equal(p$gene_col, "gene")
  expect_match(p$stat, "stat")
  p2 <- L1000PAI:::.app_preview(d, gene_col = "gene", stat_col = "stat", id_type = "symbol")
  expect_equal(p2$n, 14818)
})

test_that("pai_app() builds the application without running it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  app <- pai_app(run = FALSE)
  expect_s3_class(app, "shiny.appobj")
  html <- paste(as.character(L1000PAI:::.app_ui()), collapse = "\n")
  for (s in c("Run report", "Gene targets", "Compounds", "Pathways", "How to cite", "Or open a saved result"))
    expect_match(html, s, fixed = TRUE)
  expect_false(grepl("Or open a saved result", paste(as.character(L1000PAI:::.app_ui(allow_rds = FALSE)), collapse = "\n"),
                     fixed = TRUE))
})

test_that("a saved result opens and every panel draws from it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  fx <- toy_plot_fixture()
  e <- suppressWarnings(pai_enrich(fx$x, collections = c(Toy = fx$gmt), min_size = 5, library = "crispr"))
  d <- as.data.frame(result_table(fx$x))
  r <- structure(list(
    files = c(pdf = tempfile(fileext = ".pdf")), contrast = "Toy contrast",
    checks = data.frame(check = c("Gene coverage", "Formal calls"), status = c("OK", "Caution"), result = c("all", "few"),
                        meaning = c("m1", "m2"), stringsAsFactors = FALSE),
    findings = list(input = "A finding."),
    tables = list(crispr_targets = data.frame(target = d$term, call = ifelse(d$activity_class == "Inhibited", "Inhibited (KO-like)",
                                                                              as.character(d$activity_class))),
                  chem_compounds = data.frame(compound = d$term, call = "Not called"),
                  pathways = data.frame(collection = e$table$collection, term = e$table$Description, padj = e$table$p.adjust)),
    results = list(crispr = fx$x, chem = fx$x, enrichment = e, pathway_gsea = NULL, hubs = list()),
    params = data.frame(setting = "pathway view", value = "ora")), class = "pai_deg_report")
  f <- tempfile(fileext = ".rds"); saveRDS(r, f)
  shiny::testServer(L1000PAI:::.app_server(), {
    session$setInputs(g_n = 8, g_dir = "both", c_n = 8, c_dir = "both", p_n = 6, p_dir = "both", p_coll = "")
    session$setInputs(rds = list(datapath = f, name = "toy_objects.rds"))
    expect_equal(st$state, "loaded")
    expect_identical(res()$contrast, "Toy contrast")
    for (id in c("g_dot", "g_arm", "g_card", "c_dot", "p_ladder", "p_bubble", "p_armmap"))
      expect_true(inherits(built[[id]](), "gg"), info = id)
    expect_s3_class(built$c_fam(), "error")   # the toy result is not a compound library
    expect_true(grepl("Toy contrast", as.character(output$result_panel$html)))
    session$setInputs(example = 1)
    expect_equal(nrow(st$deg), 14818)
    expect_equal(preview()$n, 14818)
  })
  shiny::testServer(L1000PAI:::.app_server(allow_rds = FALSE), {
    session$setInputs(rds = list(datapath = f, name = "toy_objects.rds"))
    expect_null(st$result)
  })
})
