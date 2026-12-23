## Display BioProject level results
##
## QC figures and download instructions for a single BioProject. All content is
## static HTML pointing at the public TEDEdb file server.
## ----------------------------------------------------------------------------

QC_BASE_URL <- "https://data.coriell.org/TEDEdb"
QC_DEFAULT_PROJECT <- "PRJNA244098"

# QC figures generated for every BioProject (some may be missing on the server)
QC_FIGURES <- list(
  list(file = "abundance-hist.png", title = "Abundance Histogram"),
  list(file = "logCPM-boxplots.png", title = "RLE Boxplots"),
  list(file = "logCPM-density.png", title = "logCPM Density"),
  list(file = "pca-biplot.png", title = "PCA Plot"),
  list(file = "quantro-plot.png", title = "Quantro Plot"),
  list(file = "sa-plot.png", title = "SA Plot")
)

# Replace a broken image with a muted message instead of a broken-image icon
QC_IMG_ONERROR <- paste0(
  "this.onerror=null;",
  "this.replaceWith(Object.assign(document.createElement('div'),",
  "{className:'text-secondary fst-italic p-3 text-center',",
  "textContent:'Figure not available for this BioProject'}));"
)

# R snippet for building a SummarizedExperiment from the downloaded quants.
# It does not depend on the selected project.
QC_R_SNIPPET <- r"(library(SummarizedExperiment)
library(data.table)

# List paths to all quant files (one <Run>_quants/ folder per run)
quant_files <- list.files(
  path = "quants",
  pattern = "quant\\.sf\\.gz$",
  recursive = TRUE,
  full.names = TRUE
)

# Name each quant file by its Run ID (taken from the <Run>_quants folder)
names(quant_files) <- sub("_quants$", "", basename(dirname(quant_files)))

# Read the locus IDs once, then only NumReads from each file into a
# preallocated matrix (every file lists the loci in the same order)
loci <- fread(quant_files[[1]], select = "Name")$Name
counts <- vapply(quant_files, function(f) {
  x <- fread(f, select = c("Name", "NumReads"))
  stopifnot(identical(x$Name, loci))
  x$NumReads
}, numeric(length(loci)))
rownames(counts) <- loci

# Read in the run-level metadata for the project
metadata <- fread("annotation.tsv")
setDF(metadata, rownames = metadata$Run)

# Read in the mapping from MD5 hashsum to feature
features <- fread("tx2gene_REdiscoverTE.tsv.gz")
setDF(features, rownames = features$md5)

# Quantified loci that are not annotated in tx2gene are dropped below
n_unannotated <- sum(!rownames(counts) %in% rownames(features))
message(
  n_unannotated, " of ", nrow(counts),
  " quantified loci are not in tx2gene and will be dropped"
)

# Organize in SummarizedExperiment for downstream analysis
se <- SummarizedExperiment(
  assays = list(
    counts = counts[match(rownames(features), rownames(counts)), ]
  ),
  colData = metadata[colnames(counts), ],
  rowData = features
))"

# Code block; the text is HTML-escaped by htmltools
qc_code_block <- function(code, language) {
  tags$pre(.noWS = "inside", tags$code(class = paste0("language-", language), code))
}

qcPlotsUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "BioProject QC",
      width = 320,
      open = "desktop",
      selectizeInput(
        NS(id, "selected_project"),
        label = "Select Experiment",
        choices = NULL,
        multiple = FALSE,
        options = list(placeholder = "e.g. PRJNA12345")
      ),
      tags$div(
        class = "form-text",
        "QC figures and download instructions are shown for the selected BioProject."
      )
    ),
    uiOutput(NS(id, "qc_plots_grid")),
    bslib::card(
      tedb_card_header(icon("download"), "Download locus-level quants and metadata"),
      bslib::card_body(
        tags$p(
          class = "text-secondary",
          "Copy and run the snippet below in your terminal to download ",
          "the locus-level data and annotations for this experiment."
        ),
        uiOutput(NS(id, "code_template")),
        tags$p(
          class = "text-secondary mt-3",
          "Then copy and run the snippet below in your local R session to ",
          "create a SummarizedExperiment for the locus-level counts."
        ),
        uiOutput(NS(id, "code_template2"))
      )
    )
  )
}

qcPlotsServer <- function(id, projects) {
  moduleServer(id, function(input, output, session) {
    projects <- sort(setdiff(unique(as.character(projects)), c(NA, "", MISSING_LABEL)))
    updateSelectizeInput(
      session,
      "selected_project",
      choices = projects,
      # Default project if available, else the first one (none if empty)
      selected = head(intersect(c(QC_DEFAULT_PROJECT, projects), projects), 1),
      server = TRUE
    )

    # Selected project, validated against the known BioProjects before it is
    # put into any URL or command
    project <- reactive({
      req(length(input$selected_project) == 1, input$selected_project %in% projects)
      input$selected_project
    })

    output$qc_plots_grid <- renderUI({
      proj <- project()
      fig_url <- paste(QC_BASE_URL, "bioprojects", proj, "results", "figures", sep = "/")

      plot_tags <- lapply(QC_FIGURES, \(plot) {
        bslib::card(
          full_screen = TRUE,
          tedb_card_header(plot$title),
          bslib::card_body(
            class = "p-2",
            tags$img(
              src = paste(fig_url, plot$file, sep = "/"),
              alt = paste(plot$title, "for", proj),
              class = "tedb-qc-img",
              loading = "lazy",
              onerror = QC_IMG_ONERROR
            )
          )
        )
      })

      do.call(
        bslib::layout_column_wrap,
        c(list(width = "420px"), plot_tags)
      )
    })

    # wget commands for downloading the raw data
    output$code_template <- renderUI({
      proj_url <- paste(QC_BASE_URL, "bioprojects", project(), sep = "/")

      script <- paste0(
        "# Download all locus-level quants for this BioProject:\n",
        "wget -r -np -nH --cut-dirs=3 -A 'quant.sf.gz' -R 'index.html*' '",
        proj_url, "/quants/'\n\n",
        "# Download Run annotations for this dataset:\n",
        "wget '", proj_url, "/annotation.tsv'\n\n",
        "# Download annotation mapping each locus MD5sum to gene/repElems:\n",
        "wget '", QC_BASE_URL, "/resources/REdiscoverTE_hg38/tx2gene_REdiscoverTE.tsv.gz'"
      )

      qc_code_block(script, "bash")
    })

    # R script for locus-level analysis
    output$code_template2 <- renderUI({
      project()
      qc_code_block(QC_R_SNIPPET, "r")
    })
  })
}
