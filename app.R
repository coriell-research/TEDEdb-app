suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(data.table))

# Load modules
source("utils.R")
source("mod-selectIds.R")
source("mod-pca.R")
source("mod-umap.R")
source("mod-metaAnalysis.R")
source("mod-ranking.R")
source("mod-de.R")
source("mod-gsea.R")
source("mod-overrep.R")
source("mod-qc.R")
source("theme.R")

# Load global data
# In-memory SummarizedExperiment of DE results and GSEA gene sets
# (built by TEDEdb/scripts/05_create-appdata.R)
se <- qs2::qs_read("data/se.qs2", nthreads = 2)
coldata <- prepare_coldata(se)
choices <- sapply(
  names(coldata),
  \(col) filter_choices(coldata[[col]], col),
  simplify = FALSE
)

# MSigDB collections offered in GSEA (h, c2, c5, c6, c7), stored with the SE
pathways <- S4Vectors::metadata(se)$gene_sets
if (is.null(pathways)) {
  stop(
    "data/se.qs2 has no metadata(se)$gene_sets. Rebuild it with ",
    "TEDEdb/scripts/05_create-appdata.R."
  )
}

# GO term-to-gene table for over-representation (built and cached on first run)
go_annotation <- load_go_annotation("data/go_annotation.rds")

# App ---------------------------------------------------------------------

ui <- bslib::page_navbar(
  title = tags$span(
    tags$span(class = "tedb-brand-mark", icon("dna")),
    "TEDEdb",
    tags$span(class = "tedb-brand-sub d-none d-lg-inline", "Transposable Element Differential Expression Database")
  ),
  window_title = "TEDEdb",
  theme = tedb_theme,
  fillable = FALSE,
  navbar_options = bslib::navbar_options(
    bg = tedb_colors$navy,
    theme = "dark",
    position = "static-top"
  ),
  header = tagList(
    useBusyIndicators(),
  ),
  bslib::nav_panel(
    "Meta-Analysis",
    icon = icon("layer-group"),
    tags$div(
      class = "tedb-steps",
      bslib::navset_pill(
        bslib::nav_panel(
          "1. Data Selection",
          icon = icon("filter"),
          selectIdUI("ids")
        ),
        bslib::nav_panel(
          "2. PCA",
          icon = icon("diagram-project"),
          pcaUI("pca")
        ),
        bslib::nav_panel(
          "3. UMAP",
          icon = icon("circle-nodes"),
          umapUI("umap")
        ),
        bslib::nav_panel(
          "4. Meta-Combine",
          icon = icon("object-group"),
          metaUI("meta")
        ),
        bslib::nav_panel(
          "5. Ranked Expression",
          icon = icon("ranking-star"),
          rankUI("rank")
        )
      )
    )
  ),
  bslib::nav_panel(
    "Differential Expression",
    icon = icon("chart-column"),
    deUI("de")
  ),
  bslib::nav_panel(
    "GSEA",
    icon = icon("chart-line"),
    gseaUI("gsea", names(pathways))
  ),
  bslib::nav_panel(
    "Over-representation",
    icon = icon("circle-dot"),
    overrepUI("overrep")
  ),
  bslib::nav_panel(
    "BioProject QC",
    icon = icon("clipboard-check"),
    qcPlotsUI("qc")
  ),
  bslib::nav_spacer(),
  bslib::nav_panel(
    "About",
    icon = icon("circle-info"),
    tags$div(
      class = "container tedb-about py-4",
      bslib::card(
        bslib::card_body(
          class = "p-4 p-lg-5",
          htmltools::includeMarkdown("about.md")
        )
      )
    )
  ),
  bslib::nav_item(
    tags$a(
      href = "https://data.coriell.org/TEDEdb/",
      target = "_blank",
      rel = "noopener",
      title = "TEDEdb data server",
      icon("database"),
      tags$span(class = "d-lg-none ms-1", "Data")
    )
  ),
  bslib::nav_item(
    tags$a(
      href = "https://github.com/coriell-research/TEDEdb-app",
      target = "_blank",
      rel = "noopener",
      title = "Source code on GitHub",
      icon("github"),
      tags$span(class = "d-lg-none ms-1", "GitHub")
    )
  )
)

server <- function(input, output, session) {
  selected <- selectIdServer("ids", coldata, choices)
  pcaServer("pca", se, selected)
  umapServer("umap", se, selected)
  metaServer("meta", se, selected)
  rankServer("rank", se, selected)
  deServer("de", se, choices$id)
  gseaServer("gsea", se, pathways, choices$id)
  overrepServer("overrep", se, go_annotation, choices$id)
  qcPlotsServer("qc", choices$experiment)
}

shinyApp(ui, server)
