#' Browser interface for the one-call report
#'
#' Opens L1000PAI in a web browser. Upload a differential-expression table, run [pai_deg_report()],
#' download the PDF report and the Excel workbook, and explore the gene, compound and pathway results
#' with the plotting functions of the package. A saved result (the `_objects.rds` file written next to
#' every report) can be opened again without scoring.
#'
#' The interface runs in this R session. Apart from the first download of the L1000 libraries and of
#' the gene-set collections (see [pai_deg_report()]), nothing is sent elsewhere. A report takes 4-5
#' minutes and about 6 GB of memory; one report runs at a time in each R process, and the page waits
#' while it runs.
#'
#' The example is the ranking of GEO series GSE47042 (MCF7 cells, Nutlin-3a against vehicle; limma
#' moderated t statistic, 14,818 genes), shipped in
#' `system.file("extdata", "example", package = "L1000PAI")`.
#'
#' @param host,port Address and port of the web server. `host = "0.0.0.0"` serves other computers, for
#'   example from a container; `port = NULL` picks a free port.
#' @param launch.browser Open a browser window.
#' @param max_upload_mb Largest file that can be uploaded, in MB.
#' @param out_dir Folder for the report files. By default a temporary folder for each browser session.
#' @param allow_rds Allow saved results (`.rds`) to be opened. Reading an `.rds` file restores R objects,
#'   so on a server shared with people you do not know, set it to `FALSE`.
#' @param run Run the application (default) or return the Shiny app object.
#' @return With `run = TRUE`, runs until the application is stopped; with `run = FALSE`, a
#'   `shiny.appobj`.
#' @examples
#' if (interactive()) pai_app()
#' @family report
#' @export
pai_app <- function(host = "127.0.0.1", port = NULL, launch.browser = interactive(), max_upload_mb = 200,
                    out_dir = NULL, allow_rds = TRUE, run = TRUE) {
  for (p in c("shiny", "bslib")) {
    if (!requireNamespace(p, quietly = TRUE))
      stop("pai_app() needs the ", p, " package: install.packages(\"", p, "\").", call. = FALSE)
  }
  app <- shiny::shinyApp(ui = .app_ui(allow_rds), server = .app_server(out_dir, allow_rds, max_upload_mb))
  if (!isTRUE(run)) return(app)
  op <- options(shiny.maxRequestSize = max_upload_mb * 1024^2); on.exit(options(op), add = TRUE)
  shiny::runApp(app, host = host, port = port, launch.browser = launch.browser)
}

# ------------------------------------------------------------------ input helpers

# Read an uploaded differential-expression table: CSV, TSV or TXT (optionally gzipped) or XLSX.
.app_read_table <- function(path, name = basename(path)) {
  ext <- tolower(sub(".*\\.", "", sub("\\.gz$", "", name)))
  if (ext == "xlsx") {
    d <- openxlsx::read.xlsx(path, sheet = 1, check.names = FALSE)
  } else {
    con <- if (grepl("\\.gz$", name)) gzfile(path) else file(path)
    first <- readLines(con, n = 1, warn = FALSE)
    sep <- if (ext == "csv" || (!grepl("\t", first) && grepl(",", first))) "," else "\t"
    d <- utils::read.table(if (grepl("\\.gz$", name)) gzfile(path) else path, header = TRUE, sep = sep, quote = "\"",
                           comment.char = "", check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  }
  if (!is.data.frame(d) || nrow(d) < 1 || ncol(d) < 2)
    stop("The file should be a table with one row per gene and at least two columns.", call. = FALSE)
  d
}

# What pai_deg_report() would use from this table.
.app_preview <- function(deg, gene_col = NULL, stat_col = NULL, id_type = "auto") {
  p <- .deg_prepare(deg, if (nzchar(gene_col %||% "")) gene_col else NULL, if (nzchar(stat_col %||% "")) stat_col else NULL, id_type)
  list(n = nrow(p$rank_input), gene_col = p$gene_col, id_type = p$id_type, stat = p$stat_method)
}

.app_example_path <- function() system.file("extdata", "example", "GSE47042_MCF7_nutlin3a_ranking.csv", package = "L1000PAI")

.app_library_status <- function() {
  if (!requireNamespace("L1000PAIdata", quietly = TRUE)) return(c(crispr = FALSE, chem = FALSE, package = FALSE))
  have <- tryCatch(names(L1000PAIdata::list_l1000pai_data_files(verify_hash = FALSE)), error = function(e) character())
  c(crispr = "crispr" %in% have, chem = "chem" %in% have, package = TRUE)
}

# Report messages -> share of the run, for the progress bar.
.app_progress_steps <- c("^Read " = 0.03, "^Scoring the CRISPR" = 0.05, "^Scoring the (Chem|compound)" = 0.35,
                         "^Pathways" = 0.65, "^Checks" = 0.75, "^Writing the PDF" = 0.8, "^Writing the Excel" = 0.95, "^Done" = 1)

.app_validate_result <- function(r) {
  ok <- inherits(r, "pai_deg_report") && is.list(r$results) && methods::is(r$results$crispr, "L1000PAIResult") &&
    methods::is(r$results$chem, "L1000PAIResult") && is.list(r$tables)
  if (!ok) stop("This is not a saved L1000PAI report (the _objects.rds file written by pai_deg_report()).", call. = FALSE)
  r
}

.app_pathway_mode <- function(r) {
  v <- r$params$value[r$params$setting == "pathway view"]
  if (length(v) == 1 && v %in% c("ora", "gsea", "none")) return(v)
  if (!is.null(r$results$enrichment)) "ora" else if (!is.null(r$results$pathway_gsea)) "gsea" else "none"
}

# Plot size in pixels from the size the plotting function recommends (mm), at 96 dpi.
.app_px <- function(p, dim = c("width", "height"), default = c(width = 180, height = 120), scale = 1.25) {
  dim <- match.arg(dim)
  sz <- attr(p, "size_mm") %||% default
  round(sz[[dim]] / 25.4 * 96 * scale)
}

.app_call_counts <- function(r) {
  ct <- table(factor(r$tables$crispr_targets$call, levels = c("Activated", "Inhibited (KO-like)", "Discordant", "Not called")))
  cc <- table(factor(r$tables$chem_compounds$call, levels = c("Concordant", "Opposing", "Discordant", "Not called")))
  pw <- r$tables$pathways
  n_pw <- if (is.null(pw) || !nrow(pw) || !"padj" %in% names(pw)) 0L else sum(pw$padj < 0.05, na.rm = TRUE)
  list(crispr = ct, chem = cc, pathways = n_pw)
}

.app_status_class <- function(s) c(OK = "pai-ok", Check = "pai-check", Caution = "pai-caution")[s] %||% "pai-check"

# ------------------------------------------------------------------ user interface

.app_css <- "
:root { --pai-warm: #B0402E; --pai-cool: #2E6E9E; --pai-ink: #141414; --pai-ink2: #52514E; --pai-rule: #DCDCDC;
        --pai-tint-warm: #F3E1DC; --pai-tint-cool: #DDE8F1; --pai-paper: #FAFAF8; }
body { background: var(--pai-paper); color: var(--pai-ink); }
.navbar { border-bottom: 1px solid var(--pai-rule); background: #FFFFFF !important; }
.navbar-brand { font-weight: 700; letter-spacing: 0.01em; }
.pai-ver { font-weight: 400; color: var(--pai-ink2); font-size: 0.8em; margin-left: 0.4em; }
.pai-step { font-size: 0.72rem; font-weight: 700; letter-spacing: 0.08em; text-transform: uppercase; color: var(--pai-ink2);
            margin: 0.4rem 0 0.5rem; }
.pai-note { font-size: 0.82rem; color: var(--pai-ink2); }
.pai-kv { display: grid; grid-template-columns: max-content 1fr; gap: 0.25rem 1rem; font-size: 0.9rem; }
.pai-kv dt { color: var(--pai-ink2); font-weight: 400; } .pai-kv dd { margin: 0; font-weight: 600; }
.pai-badge { display: inline-block; min-width: 4.6rem; text-align: center; border-radius: 999px; padding: 0.1rem 0.6rem;
             font-size: 0.78rem; font-weight: 700; }
.pai-ok { background: #E3EFE6; color: #2F6B3D; } .pai-check { background: #F6EBD6; color: #7A5413; }
.pai-caution { background: var(--pai-tint-warm); color: var(--pai-warm); }
.pai-checks td { vertical-align: top; padding: 0.35rem 0.6rem; border-bottom: 1px solid #EEEDEA; font-size: 0.88rem; }
.pai-checks td.meaning { color: var(--pai-ink2); }
.pai-findings li { margin-bottom: 0.35rem; }
.pai-count { font-variant-numeric: tabular-nums; }
.pai-count .num { font-size: 1.6rem; font-weight: 700; line-height: 1.1; }
.pai-count .lab { font-size: 0.78rem; color: var(--pai-ink2); }
.pai-warm { color: var(--pai-warm); } .pai-cool { color: var(--pai-cool); }
.pai-log { font-size: 0.78rem; max-height: 12rem; overflow-y: auto; background: #F5F5F3; border: 0; }
.pai-empty { color: var(--pai-ink2); padding: 2rem 0; text-align: center; }
.card { border-color: var(--pai-rule); }
.card-header { background: #FFFFFF; font-weight: 600; }
.pai-dl .btn { margin-right: 0.4rem; margin-bottom: 0.3rem; }
.card-header .pai-dl .btn { margin: 0 0 0 0.3rem; }
table.dataTable td { white-space: nowrap; max-width: 28rem; overflow: hidden; text-overflow: ellipsis; }
"

.app_plot_card <- function(id, title, note = NULL) {
  bslib::card(
    full_screen = TRUE,
    bslib::card_header(shiny::div(class = "d-flex w-100 justify-content-between align-items-center gap-2", shiny::span(title),
      shiny::span(class = "pai-dl", shiny::downloadButton(paste0(id, "_pdf"), "PDF", class = "btn-sm btn-outline-secondary"),
                  shiny::downloadButton(paste0(id, "_png"), "PNG", class = "btn-sm btn-outline-secondary")))),
    if (!is.null(note)) shiny::p(class = "pai-note", note),
    shiny::uiOutput(paste0(id, "_ui")))
}

.app_ui <- function(allow_rds = TRUE) {
  ver <- as.character(utils::packageVersion("L1000PAI"))
  theme <- bslib::bs_theme(version = 5, bg = "#FFFFFF", fg = "#141414", primary = "#2E6E9E", secondary = "#52514E",
                           base_font = bslib::font_collection("Helvetica Neue", "Arial", "sans-serif"),
                           code_font = bslib::font_collection("Menlo", "Consolas", "monospace"), "border-radius" = "0.4rem")
  has_dt <- requireNamespace("DT", quietly = TRUE)
  tab_out <- function(id) if (has_dt) DT::DTOutput(id) else shiny::tableOutput(id)

  run_sidebar <- bslib::sidebar(
    width = 340, open = list(desktop = "always", mobile = "always-above"),
    shiny::div(class = "pai-step", "1 \u00b7 Input"),
    shiny::fileInput("deg", "Differential-expression table", accept = c(".csv", ".tsv", ".txt", ".gz", ".xlsx"),
                     placeholder = "CSV, TSV or XLSX"),
    shiny::actionLink("example", "Use the example: GSE47042, MCF7, Nutlin-3a vs vehicle"),
    shiny::tags$div(style = "height: 0.8rem"),
    shiny::textInput("contrast", "Contrast label", placeholder = "Treated vs control"),
    shiny::selectInput("gene_col", "Gene column", choices = c(Automatic = "")),
    shiny::selectInput("stat_col", "Ranking statistic", choices = c(Automatic = "")),
    shiny::selectInput("id_type", "Gene identifiers", choices = c(Automatic = "auto", Symbol = "symbol", Ensembl = "ensembl",
                                                                  Entrez = "entrez")),
    shiny::div(class = "pai-step", "2 \u00b7 Report"),
    shiny::checkboxGroupInput("collections", "Pathway collections",
                              choices = c("GO biological process" = "GO_BP", "GO molecular function" = "GO_MF",
                                          "GO cellular component" = "GO_CC", "KEGG" = "KEGG", "Reactome" = "Reactome"),
                              selected = c("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome")),
    shiny::radioButtons("enrichment", "Pathway pages in the PDF", inline = TRUE,
                        choices = c(All = "full", Core = "core", None = "none")),
    shiny::checkboxInput("excel", "Excel workbook of every table", TRUE),
    shiny::actionButton("run", "Run report", class = "btn-primary w-100", icon = shiny::icon("play")),
    shiny::p(class = "pai-note mt-2", "A report takes 4\u20135 minutes and about 6 GB of memory. The first run downloads the ",
             "L1000 libraries (about 32 MB) and the gene-set collections."),
    if (isTRUE(allow_rds)) shiny::tagList(
      shiny::hr(),
      shiny::div(class = "pai-step", "Or open a saved result"),
      shiny::fileInput("rds", NULL, accept = ".rds", placeholder = "_objects.rds of a report"))
  )

  run_main <- shiny::tagList(
    bslib::layout_columns(
      col_widths = c(5, 7), fill = FALSE,
      bslib::card(bslib::card_header("Input check"), shiny::uiOutput("input_summary")),
      bslib::card(bslib::card_header("Progress"), shiny::uiOutput("status"),
                  shiny::verbatimTextOutput("log", placeholder = FALSE))),
    shiny::uiOutput("result_panel"))

  bslib::page_navbar(
    title = shiny::span("L1000PAI", shiny::span(class = "pai-ver", ver)),
    id = "nav", theme = theme, fillable = FALSE, window_title = "L1000PAI",
    header = shiny::tags$head(shiny::tags$style(shiny::HTML(.app_css))),
    bslib::nav_panel("Report", value = "run", bslib::layout_sidebar(sidebar = run_sidebar, run_main, fillable = FALSE)),
    bslib::nav_panel("Gene targets", value = "genes", bslib::layout_sidebar(fillable = FALSE,
      sidebar = bslib::sidebar(width = 260,
        shiny::sliderInput("g_n", "Targets shown", min = 5, max = 40, value = 15, step = 1),
        shiny::radioButtons("g_dir", "Evidence for", choices = c(Both = "both", Activated = "Activated",
                                                                 "Inhibited (KO-like)" = "Inhibited")),
        shiny::p(class = "pai-note", "Select rows in the table to show their evidence instead.")),
      shiny::uiOutput("g_empty"),
      bslib::layout_columns(col_widths = c(6, 6), .app_plot_card("g_dot", "Strongest calls"),
                            .app_plot_card("g_arm", "The two arms of every signature")),
      .app_plot_card("g_card", "Evidence of each call"),
      bslib::card(bslib::card_header("All gene knockouts"), tab_out("g_table")))),
    bslib::nav_panel("Compounds", value = "compounds", bslib::layout_sidebar(fillable = FALSE,
      sidebar = bslib::sidebar(width = 260,
        shiny::sliderInput("c_n", "Compounds shown", min = 5, max = 40, value = 15, step = 1),
        shiny::radioButtons("c_dir", "Evidence for", choices = c(Both = "both", Concordant = "Activated", Opposing = "Inhibited")),
        shiny::p(class = "pai-note", "Select rows in the table to show their evidence instead.")),
      shiny::uiOutput("c_empty"),
      bslib::layout_columns(col_widths = c(6, 6), .app_plot_card("c_dot", "Strongest calls"),
                            .app_plot_card("c_fam", "Drug families")),
      .app_plot_card("c_card", "Evidence of each call"),
      bslib::card(bslib::card_header("All compounds"), tab_out("c_table")))),
    bslib::nav_panel("Pathways", value = "pathways", bslib::layout_sidebar(fillable = FALSE,
      sidebar = bslib::sidebar(width = 260,
        shiny::selectInput("p_coll", "Collection", choices = c(All = "")),
        shiny::sliderInput("p_n", "Pathways shown", min = 4, max = 20, value = 10, step = 1),
        shiny::radioButtons("p_dir", "Direction", choices = c(Both = "both", Activated = "Activated",
                                                              "Inhibited (KO-like)" = "Inhibited"))),
      shiny::uiOutput("p_body"),
      bslib::card(bslib::card_header("All pathways"), tab_out("p_table")))),
    bslib::nav_panel("About", value = "about", shiny::div(class = "container-fluid", style = "max-width: 54rem;", .app_about())),
    bslib::nav_spacer(),
    bslib::nav_item(shiny::tags$a(href = "https://github.com/yilin1107/L1000PAI", target = "_blank", "GitHub"))
  )
}

.app_about <- function() {
  cit <- tryCatch(format(utils::citation("L1000PAI"), style = "text"), error = function(e) "See citation(\"L1000PAI\").")
  shiny::tagList(
    shiny::h4("What the report shows"),
    shiny::p("L1000PAI compares your ranked differential-expression result with paired Up/Down signatures of the LINCS ",
             "L1000 CRISPR-knockout and compound libraries. Each half of a signature is tested by preranked enrichment, and a ",
             "call needs both halves to support the same direction. A gene knockout is called Activated when your profile ",
             "looks opposite to its knockout, and Inhibited (KO-like) when it looks like it; a compound is Concordant or Opposing."),
    shiny::h4("Reading the results"),
    shiny::tags$ul(
      shiny::tags$li("Scores measure similarity to L1000 cell-line signatures, not causation, and a call is not a measurement ",
                     "of protein activity."),
      shiny::tags$li("The seven quality checks flag known ways a result can mislead; they do not validate the calls."),
      shiny::tags$li("A target without a call can still be active: calls need both halves of its signature.")),
    shiny::h4("Running it"),
    shiny::tags$ul(
      shiny::tags$li("Upload the full table of tested genes (limma, DESeq2 or edgeR output), not only significant genes."),
      shiny::tags$li("A report takes 4\u20135 minutes and about 6 GB of memory; one report runs at a time."),
      shiny::tags$li("The interface runs on your computer. Only the first download of the L1000 libraries and gene sets ",
                     "uses the internet."),
      shiny::tags$li("The same report from R: ", shiny::code("pai_deg_report(deg, contrast = \"...\")"), ".")),
    shiny::h4("How to cite"),
    shiny::tags$pre(style = "white-space: pre-wrap;", paste(cit, collapse = "\n\n")),
    shiny::p(class = "pai-note", "The example table is GEO series GSE47042 (MCF7, Nutlin-3a vs vehicle), ranked by the limma ",
             "moderated t statistic.")
  )
}

# ------------------------------------------------------------------ server

.app_server <- function(out_dir = NULL, allow_rds = TRUE, max_upload_mb = 200) {
  force(out_dir); force(allow_rds); force(max_upload_mb)
  function(input, output, session) {
    options(shiny.maxRequestSize = max_upload_mb * 1024^2)
    has_dt <- requireNamespace("DT", quietly = TRUE)
    dir <- out_dir %||% file.path(tempdir(), "pai_app", session$token)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    st <- shiny::reactiveValues(deg = NULL, name = NULL, label = NULL, err = NULL, log = character(), state = "idle",
                                result = NULL, run_error = NULL, warnings = character())

    load_table <- function(path, name, label) {
      st$err <- NULL
      d <- tryCatch(.app_read_table(path, name), error = function(e) { st$err <- conditionMessage(e); NULL })
      st$deg <- d; st$name <- name; st$label <- label
      cols <- if (is.null(d)) character() else names(d)
      shiny::updateSelectInput(session, "gene_col", choices = c(Automatic = "", stats::setNames(cols, cols)))
      shiny::updateSelectInput(session, "stat_col", choices = c(Automatic = "", stats::setNames(cols, cols)))
    }
    shiny::observeEvent(input$deg, load_table(input$deg$datapath, input$deg$name, input$deg$name))
    shiny::observeEvent(input$example, {
      load_table(.app_example_path(), "GSE47042_MCF7_nutlin3a_ranking.csv", "GSE47042 example ranking (gene, moderated t)")
      shiny::updateTextInput(session, "contrast", value = "GSE47042: MCF7, Nutlin-3a vs vehicle")
    })

    preview <- shiny::reactive({
      shiny::req(st$deg)
      tryCatch(.app_preview(st$deg, input$gene_col, input$stat_col, input$id_type), error = function(e) e)
    })

    output$input_summary <- shiny::renderUI({
      if (!is.null(st$err)) return(shiny::div(class = "text-danger", st$err))
      if (is.null(st$deg)) return(shiny::div(class = "pai-empty", "Upload a table or use the example."))
      p <- preview()
      if (inherits(p, "error")) return(shiny::div(class = "text-danger", conditionMessage(p)))
      lib <- .app_library_status()
      shiny::tagList(
        shiny::tags$dl(class = "pai-kv",
          shiny::tags$dt("File"), shiny::tags$dd(st$name),
          shiny::tags$dt("Rows"), shiny::tags$dd(.fmt_n(nrow(st$deg))),
          shiny::tags$dt("Genes used"), shiny::tags$dd(.fmt_n(p$n)),
          shiny::tags$dt("Gene column"), shiny::tags$dd(sprintf("%s (%s)", p$gene_col, p$id_type)),
          shiny::tags$dt("Ranked by"), shiny::tags$dd(p$stat)),
        if (p$n < 2000) shiny::p(class = "text-danger mt-2", "Fewer than 2,000 genes: give the full table of tested genes."),
        if (!lib[["package"]]) shiny::p(class = "text-danger mt-2", "The L1000PAIdata package is not installed: ",
                                        shiny::code("remotes::install_github(\"yilin1107/L1000PAIdata\")")) else
        if (!all(lib[c("crispr", "chem")])) shiny::p(class = "pai-note mt-2", "The L1000 libraries are not on this computer yet; ",
                                                      "they are downloaded and verified at the first run."))
    })

    output$status <- shiny::renderUI({
      switch(st$state,
        idle = shiny::p(class = "pai-note", "Ready."),
        running = shiny::p("Running \u2026"),
        done = shiny::p(class = "text-success", shiny::icon("check"), " Done. The results are below and in the other tabs."),
        loaded = shiny::p(class = "text-success", shiny::icon("check"), " Saved result opened."),
        error = shiny::div(class = "text-danger", shiny::icon("triangle-exclamation"), " ", st$run_error))
    })
    output$log <- shiny::renderText(if (length(st$log)) paste(st$log, collapse = "\n") else NULL)

    shiny::observeEvent(input$run, {
      if (is.null(st$deg)) { shiny::showNotification("Upload a table or use the example first.", type = "warning"); return() }
      if (!length(input$collections)) { shiny::showNotification("Choose at least one pathway collection.", type = "warning"); return() }
      st$state <- "running"; st$log <- character(); st$warnings <- character(); st$run_error <- NULL
      contrast <- if (nzchar(input$contrast)) input$contrast else "Contrast"
      shiny::withProgress(message = "Running the report", value = 0, {
        res <- tryCatch(withCallingHandlers(
          pai_deg_report(st$deg, contrast = contrast, out_dir = dir,
                         gene_col = if (nzchar(input$gene_col)) input$gene_col else NULL,
                         stat_col = if (nzchar(input$stat_col)) input$stat_col else NULL,
                         id_type = input$id_type, collections = input$collections, enrichment = input$enrichment,
                         excel = isTRUE(input$excel), input_label = st$label, verbose = TRUE),
          message = function(m) {
            txt <- gsub(paste0(normalizePath(dir, winslash = "/"), "/"), "", sub("\n$", "", conditionMessage(m)), fixed = TRUE)
            st$log <- c(st$log, txt)
            hit <- vapply(names(.app_progress_steps), function(k) grepl(k, txt), logical(1))
            if (any(hit)) shiny::setProgress(value = max(.app_progress_steps[hit]), detail = strsplit(txt, "\n")[[1]][1])
            invokeRestart("muffleMessage")
          },
          warning = function(w) { st$warnings <- c(st$warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
          error = function(e) e)
      })
      if (inherits(res, "error")) {
        st$state <- "error"; st$run_error <- conditionMessage(res); st$result <- NULL
      } else {
        st$result <- res; st$state <- "done"
        if (length(st$warnings)) st$log <- c(st$log, paste("Warning:", st$warnings))
      }
    })

    shiny::observeEvent(input$rds, {
      if (!isTRUE(allow_rds)) return()
      r <- tryCatch(.app_validate_result(readRDS(input$rds$datapath)), error = function(e) e)
      if (inherits(r, "error")) { st$state <- "error"; st$run_error <- conditionMessage(r); return() }
      st$result <- r; st$state <- "loaded"; st$log <- character()
    })

    res <- shiny::reactive(st$result)

    # ---- result panel
    output$result_panel <- shiny::renderUI({
      r <- res(); if (is.null(r)) return(NULL)
      cnt <- .app_call_counts(r)
      count <- function(n, lab, cls = "") shiny::div(class = "pai-count", shiny::div(class = paste("num", cls), .fmt_n(n)),
                                                     shiny::div(class = "lab", lab))
      ck <- r$checks
      rows <- lapply(seq_len(nrow(ck)), function(i) shiny::tags$tr(
        shiny::tags$td(shiny::span(class = paste("pai-badge", .app_status_class(ck$status[i])), ck$status[i])),
        shiny::tags$td(shiny::strong(ck$check[i]), shiny::br(), ck$result[i]),
        shiny::tags$td(class = "meaning", ck$meaning[i])))
      files <- r$files[file.exists(r$files %||% character())]
      shiny::tagList(
        bslib::card(bslib::card_header(r$contrast),
          bslib::layout_columns(col_widths = c(2, 2, 2, 2, 2, 2),
            count(cnt$crispr[["Activated"]], "Activated knockouts", "pai-warm"),
            count(cnt$crispr[["Inhibited (KO-like)"]], "Inhibited (KO-like)", "pai-cool"),
            count(cnt$chem[["Concordant"]], "Concordant compounds", "pai-warm"),
            count(cnt$chem[["Opposing"]], "Opposing compounds", "pai-cool"),
            count(cnt$pathways, "Pathways, adj. P < 0.05"),
            shiny::div(class = "pai-dl",
              if ("pdf" %in% names(files)) shiny::downloadButton("dl_pdf", "PDF report", class = "btn-primary btn-sm"),
              if ("xlsx" %in% names(files)) shiny::downloadButton("dl_xlsx", "Excel", class = "btn-outline-primary btn-sm"),
              if ("rds" %in% names(files)) shiny::downloadButton("dl_rds", "Result (.rds)", class = "btn-outline-secondary btn-sm")))),
        bslib::layout_columns(col_widths = c(6, 6),
          bslib::card(bslib::card_header("Key findings"),
                      shiny::tags$ul(class = "pai-findings", lapply(unname(unlist(r$findings)), shiny::tags$li))),
          bslib::card(bslib::card_header("Quality checks"),
                      shiny::p(class = "pai-note", "Aids to interpretation; they do not validate the calls."),
                      shiny::tags$table(class = "pai-checks w-100", shiny::tags$tbody(rows)))))
    })
    dl_file <- function(key) shiny::downloadHandler(
      filename = function() basename(res()$files[[key]]),
      content = function(file) file.copy(res()$files[[key]], file, overwrite = TRUE))
    output$dl_pdf <- dl_file("pdf"); output$dl_xlsx <- dl_file("xlsx"); output$dl_rds <- dl_file("rds")

    # ---- plots
    empty_msg <- function() shiny::div(class = "pai-empty", "Run a report or open a saved result on the Report tab.")
    output$g_empty <- shiny::renderUI(if (is.null(res())) empty_msg())
    output$c_empty <- shiny::renderUI(if (is.null(res())) empty_msg())

    selected <- function(table_id, tab, col) {
      i <- input[[paste0(table_id, "_rows_selected")]]
      if (length(i)) tab[[col]][i] else NULL
    }
    show_tab <- function(tab) {
      tab <- as.data.frame(tab)
      num <- vapply(tab, is.numeric, logical(1))
      tab[num] <- lapply(tab[num], function(v) signif(v, 3))
      tab
    }
    tables <- list(
      g_table = function(r) r$tables$crispr_targets,
      c_table = function(r) r$tables$chem_compounds,
      p_table = function(r) { t <- r$tables$pathways; if (nzchar(input$p_coll %||% "") && "collection" %in% names(t))
        t[t$collection == input$p_coll, , drop = FALSE] else t })
    for (id in names(tables)) local({
      id <- id
      if (has_dt) {
        output[[id]] <- DT::renderDT({
          r <- res(); shiny::req(r)
          DT::datatable(show_tab(tables[[id]](r)), rownames = FALSE, filter = "top", class = "compact stripe hover",
                        selection = if (id == "p_table") "none" else "multiple",
                        options = list(pageLength = 10, scrollX = TRUE))
        }, server = TRUE)
      } else {
        output[[id]] <- shiny::renderTable({ r <- res(); shiny::req(r); utils::head(show_tab(tables[[id]](r)), 50) })
      }
    })

    plots <- list(
      g_dot = function(r) pai_dotplot(r$results$crispr, n = input$g_n, library = "crispr"),
      g_arm = function(r) pai_armplot(r$results$crispr, library = "crispr"),
      g_card = function(r) {
        tg <- selected("g_table", r$tables$crispr_targets, "target")
        pai_evidence_card(r$results$crispr, targets = tg, n = input$g_n, direction = input$g_dir, library = "crispr")
      },
      c_dot = function(r) pai_dotplot(r$results$chem, n = input$c_n, library = "chem"),
      c_fam = function(r) suppressMessages(pai_familyplot(r$results$chem)),
      c_card = function(r) {
        tg <- selected("c_table", r$tables$chem_compounds, "compound")
        pai_evidence_card(r$results$chem, targets = tg, n = input$c_n, direction = input$c_dir, library = "chem")
      },
      p_ladder = function(r) pai_ladder(r$results$enrichment, n = input$p_n, direction = input$p_dir, collections = coll()),
      p_bubble = function(r) pai_gobubble(r$results$enrichment, n_label = input$p_n, collections = coll()),
      p_armmap = function(r) pai_armmap(r$results$enrichment, n = min(input$p_n, 12), direction = input$p_dir, collections = coll()),
      p_gsea = function(r) pai_pathwayplot(r$results$pathway_gsea, n = max(2, round(input$p_n / 2)), collections = coll()))
    coll <- function() if (nzchar(input$p_coll %||% "")) input$p_coll else NULL

    built <- lapply(stats::setNames(names(plots), names(plots)), function(id) shiny::reactive({
      r <- res(); shiny::req(r)
      tryCatch(plots[[id]](r), error = function(e) e)
    }))
    for (id in names(plots)) local({
      id <- id
      output[[paste0(id, "_ui")]] <- shiny::renderUI({
        p <- built[[id]](); shiny::req(p)
        if (inherits(p, "error")) return(shiny::p(class = "pai-note", "Not available for this result: ", conditionMessage(p)))
        shiny::plotOutput(paste0(id, "_plot"), height = paste0(.app_px(p, "height"), "px"))
      })
      output[[paste0(id, "_plot")]] <- shiny::renderPlot({
        p <- built[[id]](); shiny::req(p, !inherits(p, "error")); print(p)
      }, res = 96 * 1.25)
      for (fmt in c("pdf", "png")) local({
        fmt <- fmt
        output[[paste0(id, "_", fmt)]] <- shiny::downloadHandler(
          filename = function() sprintf("L1000PAI_%s.%s", id, fmt),
          content = function(file) {
            p <- built[[id]](); if (inherits(p, "error")) stop(conditionMessage(p))
            tmp <- file.path(tempdir(), sprintf("pai_%s_%s.%s", session$token, id, fmt))
            pai_save(p, tmp); file.copy(tmp, file, overwrite = TRUE); unlink(tmp)
          })
      })
    })

    # ---- pathways tab body depends on the pathway result
    shiny::observe({
      r <- res(); if (is.null(r)) return()
      cl <- unique(r$tables$pathways$collection %||% character())
      shiny::updateSelectInput(session, "p_coll", choices = c(All = "", stats::setNames(cl, cl)))
    })
    output$p_body <- shiny::renderUI({
      r <- res(); if (is.null(r)) return(empty_msg())
      switch(.app_pathway_mode(r),
        ora = shiny::tagList(
          .app_plot_card("p_ladder", "Pathways over-represented among the calls"),
          bslib::layout_columns(col_widths = c(6, 6), .app_plot_card("p_bubble", "Pathway overview"),
                                .app_plot_card("p_armmap", "Calls behind each pathway"))),
        gsea = shiny::tagList(
          shiny::p(class = "pai-note", "No pathway was over-represented among the calls; the pathways below come from the ",
                   "ranked test over all genes by activity score."),
          .app_plot_card("p_gsea", "Pathways from the ranked test")),
        none = shiny::div(class = "pai-empty", "No pathway result for this report."))
    })
  }
}
