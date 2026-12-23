suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(data.table))

# Load modules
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
se <- HDF5Array::loadHDF5SummarizedExperiment("data/se_hdf5")
DelayedArray::setAutoBlockSize(250e6)
choices <- lapply(SummarizedExperiment::colData(se), \(x) sort(unique(x)))

pathways <- readRDS("data/pathways.rds")
pathway_dt <- data.table::fread(
  "data/pathway_dt.tsv.gz",
  sep = "\t",
  colClasses = c("character", "character"),
  key = "Name"
)

# App ---------------------------------------------------------------------

# Let ggplot2 output follow the bslib theme (fonts, colors)
thematic::thematic_shiny(font = "auto")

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
    position = "fixed-top"
  ),
  header = tagList(
    useBusyIndicators(),
    tags$style("body { padding-top: 4.25rem; }")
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
    gseaUI("gsea", pathway_dt[, Name])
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
  selected <- selectIdServer("ids", se, choices)
  pcaServer("pca", se, selected)
  umapServer("umap", se, selected)
  metaServer("meta", se, selected)
  rankServer("rank", se, selected)
  deServer("de", se)
  gseaServer("gsea", se, pathways, pathway_dt)
  overrepServer("overrep", se)
  qcPlotsServer("qc", se)
}

shinyApp(ui, server)
