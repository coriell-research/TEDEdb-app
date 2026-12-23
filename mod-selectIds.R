## Select IDs to be used in meta-analysis steps
##
## Filters operate on a logical vector over the prepared colData data.frame
## (see prepare_coldata() / filter_match() in utils.R). The returned reactive
## holds the IDs of contrasts that match the sidebar filters AND the table's
## own column / search filters.
## ----------------------------------------------------------------------------

# Columns that always get a sidebar filter
SELECT_FILTER_COLS <- c(
  "experiment",
  "treatment",
  "clinical_phase",
  "epigenetic_class",
  "epigenetic_class_fine",
  "mechanism_of_action",
  "targets",
  "stripped_cell_line",
  "oncotree_primary_disease",
  "oncotree_lineage",
  "sample_collection_site",
  "outlier_flags"
)

# Columns shown in the table, with display names
SELECT_TABLE_COLS <- c(
  "BioProject" = "experiment",
  "Contrast" = "contrast",
  "Treatment" = "treatment",
  "Clinical Phase" = "clinical_phase",
  "Mechanism of Action" = "mechanism_of_action",
  "Target(s)" = "targets",
  "Epigenetic Class" = "epigenetic_class",
  "Epigenetic Class (fine)" = "epigenetic_class_fine",
  "Cell Line" = "stripped_cell_line",
  "Cell Lineage" = "oncotree_lineage",
  "Primary Disease" = "oncotree_primary_disease"
)

# Dynamic filters with more choices than this are populated server-side
SELECT_CLIENT_MAX <- 1000L

selectIdUI <- function(id) {
  filter_input <- function(name, label, placeholder) {
    selectizeInput(
      NS(id, name),
      label,
      choices = NULL,
      multiple = TRUE,
      options = list(placeholder = placeholder)
    )
  }

  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Filter contrasts",
      width = 340,
      open = "desktop",
      bslib::accordion(
        open = c("Study", "Drug"),
        bslib::accordion_panel(
          "Study",
          icon = icon("book-open"),
          filter_input("experiment", "Experiment(s)", "e.g. 'PRJNA12345'"),
          filter_input("outlier_flags", "Outlier Flag(s)", "e.g. None")
        ),
        bslib::accordion_panel(
          "Drug",
          icon = icon("pills"),
          filter_input("treatment", "Drug(s)", "e.g. Decitabine"),
          filter_input("clinical_phase", "Clinical Phase", "e.g. Preclinical"),
          filter_input("epigenetic_class", "Epigenetic Class(es)", "e.g. Reader"),
          filter_input(
            "epigenetic_class_fine",
            "Epigenetic Class(es) - Fine",
            "e.g. HDACi"
          ),
          filter_input(
            "mechanism_of_action",
            "Mechanism of Action",
            "e.g. cdk inhibitor"
          ),
          filter_input("targets", "Target(s)", "e.g. CDK12")
        ),
        bslib::accordion_panel(
          "Biology",
          icon = icon("dna"),
          filter_input("stripped_cell_line", "Cell Line(s)", "e.g. SW48"),
          filter_input(
            "oncotree_primary_disease",
            "Primary Disease(s)",
            "e.g. Acute Myeloid Leukemia"
          ),
          filter_input("oncotree_lineage", "Lineage(s)", "e.g. Breast"),
          filter_input(
            "sample_collection_site",
            "Collection Site(s)",
            "e.g. Colon"
          )
        ),
        bslib::accordion_panel(
          "Additional variables",
          icon = icon("sliders"),
          # Dynamic selection of additional variables
          selectizeInput(
            NS(id, "additional_vars"),
            "Filter by additional variables:",
            choices = NULL,
            multiple = TRUE,
            options = list(placeholder = "e.g. dose")
          ),
          uiOutput(NS(id, "dynamic_filters_ui"))
        )
      ),
      tags$div(
        class = "tedb-actions",
        tedb_download_button(NS(id, "download"))
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(
        icon("table"),
        "Selected contrasts",
        tags$span(
          class = "badge text-bg-secondary ms-2",
          textOutput(NS(id, "n_selected"), inline = TRUE)
        )
      ),
      tags$p(
        class = "text-muted small mb-2",
        icon("circle-info"),
        "Contrasts matching the sidebar filters are listed below. The table's",
        "search box and column filters narrow the selection further: only the",
        "rows left in the table are passed to PCA, UMAP, Meta-analysis and",
        "Ranking."
      ),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

selectIdServer <- function(id, coldata, choices) {
  moduleServer(id, function(input, output, session) {
    filter_cols <- intersect(SELECT_FILTER_COLS, names(coldata))
    extra_cols <- setdiff(names(coldata), c(filter_cols, NON_FILTER_COLS))
    all_ids <- rownames(coldata)

    # Fixed filters -----------------------------------------------------------
    for (col in filter_cols) {
      updateSelectizeInput(
        session,
        col,
        choices = choices[[col]],
        server = TRUE
      )
    }

    updateSelectizeInput(
      session,
      "additional_vars",
      choices = extra_cols,
      server = TRUE
    )

    # Dynamic filters ---------------------------------------------------------
    output$dynamic_filters_ui <- renderUI({
      req(input$additional_vars)
      cols <- intersect(input$additional_vars, extra_cols)

      dynamic_inputs <- lapply(cols, function(col_name) {
        clean_label <- tools::toTitleCase(gsub("_", " ", col_name))
        current <- isolate(input[[col_name]])
        col_choices <- choices[[col_name]]
        large <- length(col_choices) > SELECT_CLIENT_MAX

        if (large) {
          # Send the choices once the input exists in the page
          session$onFlushed(function() {
            updateSelectizeInput(
              session,
              col_name,
              choices = col_choices,
              selected = current,
              server = TRUE
            )
          })
        }

        selectizeInput(
          inputId = session$ns(col_name),
          label = clean_label,
          choices = if (large) current else col_choices,
          selected = current,
          multiple = TRUE,
          options = list(placeholder = paste("Select", clean_label))
        )
      })

      do.call(tagList, dynamic_inputs)
    })

    # Sidebar filtering -------------------------------------------------------
    sidebar_ids <- reactive({
      keep <- rep(TRUE, nrow(coldata))
      active <- c(filter_cols, intersect(input$additional_vars, extra_cols))
      for (col_name in active) {
        vals <- input[[col_name]]
        if (length(vals)) {
          keep <- keep & filter_match(coldata[[col_name]], vals, col_name)
        }
      }
      all_ids[keep]
    })

    sidebar_df <- reactive({
      coldata[sidebar_ids(), , drop = FALSE]
    })

    # Table filtering ---------------------------------------------------------
    # Row indices left by the DT search / column filters. Reset whenever the
    # sidebar result changes: the table is re-rendered with its filters cleared,
    # and old indices would point at the wrong rows.
    table_rows <- reactiveVal(NULL)

    observeEvent(sidebar_ids(), table_rows(NULL), priority = 10)

    observeEvent(
      input$table_rows_all,
      table_rows(as.integer(unlist(input$table_rows_all))),
      ignoreNULL = FALSE
    )

    selected_ids <- reactive({
      ids <- sidebar_ids()
      if (!length(ids)) return(character(0))
      idx <- table_rows()
      if (is.null(input$table_rows_all) || is.null(idx)) return(ids)
      idx <- idx[!is.na(idx) & idx >= 1L & idx <= length(ids)]
      ids[sort(unique(idx))]
    })

    output$n_selected <- renderText({
      n <- length(selected_ids())
      paste(
        format(n, big.mark = ","),
        if (n == 1) "contrast selected" else "contrasts selected"
      )
    })

    output$table <- DT::renderDataTable(
      {
        df <- sidebar_df()
        validate(need(nrow(df) > 0, "No contrasts match the current filters."))
        df <- df[, intersect(SELECT_TABLE_COLS, names(df)), drop = FALSE]

        # BioProject column stays plain text (so searching does not match the
        # link markup) and is rendered as a link in the browser
        link_js <- DT::JS(
          "function(data, type, row, meta) {",
          "  if (type !== 'display' || data === null) return data;",
          "  return '<a href=\"https://data.coriell.org/TEDEdb/bioprojects/' +",
          "    encodeURIComponent(data) + '\" target=\"_blank\" rel=\"noopener\">' +",
          "    data + '</a>';",
          "}"
        )

        DT::datatable(
          df,
          rownames = FALSE,
          escape = TRUE,
          selection = "none",
          colnames = SELECT_TABLE_COLS[SELECT_TABLE_COLS %in% names(df)],
          options = list(
            columnDefs = list(
              list(targets = 0, render = link_js)
            )
          ),
          style = "auto",
          class = "table table-hover table-sm",
          filter = "top"
        )
      },
      server = TRUE
    )

    # Download ----------------------------------------------------------------
    output$download <- downloadHandler(
      filename = function() {
        paste0("selected-contrasts_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        df <- coldata[selected_ids(), , drop = FALSE]
        data.table::fwrite(df, file, sep = "\t")
      },
      contentType = "text/tab-separated-values"
    )

    selected_ids
  })
}
