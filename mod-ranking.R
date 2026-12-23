## Perform ranking of experiments by significant features
##
##
## ----------------------------------------------------------------------------

rankUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Ranking settings",
      width = 320,
      open = "desktop",
      tedb_segmented(
        NS(id, "features"),
        label = "Select features",
        choices = c(
          "Genes" = "gene",
          "TEs" = "TE",
          "Both" = "both"
        ),
        selected = "gene"
      ),
      tedb_section("Thresholds"),
      numericInput(
        NS(id, "fdr"),
        label = "FDR cutoff",
        value = 0.05,
        min = 0,
        max = 1,
        step = 0.01
      ),
      numericInput(
        NS(id, "lfc"),
        label = "logFC cutoff",
        value = 0,
        min = 0,
        max = Inf,
        step = 0.5
      ),
      tags$div(
        class = "tedb-actions",
        tedb_download_button(NS(id, "download"))
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("ranking-star"), "Ranked expression"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

rankServer <- function(id, se, keep) {
  moduleServer(id, function(input, output, session) {
    # Debounce the numeric thresholds so typing a value does not trigger a
    # recount on every keystroke
    thresholds <- reactive(list(fdr = input$fdr, lfc = input$lfc)) |>
      debounce(500)

    # Per-contrast counts of significant up/down features. Untested features
    # are NA in every assay, so Total counts the tested features only.
    data <- reactive({
      th <- thresholds()
      ids <- keep()
      validate(
        need(length(ids) > 0, "No contrasts match the current filters."),
        need(
          is.numeric(th$fdr) && length(th$fdr) == 1 && is.finite(th$fdr) &&
            th$fdr > 0 && th$fdr <= 1,
          "FDR cutoff must be a number in (0, 1]."
        ),
        need(
          is.numeric(th$lfc) && length(th$lfc) == 1 && is.finite(th$lfc) &&
            th$lfc >= 0,
          "logFC cutoff must be a number >= 0."
        )
      )

      rows <- feature_rows(se, input$features)
      lfc <- assay_cols(se, "logFC", rows, ids)
      adj <- assay_cols(se, "adj.P.Val", rows, ids)

      l <- abs(th$lfc)
      sig <- adj < th$fdr

      dt <- data.table::data.table(
        id = colnames(adj),
        Total = colSums(!is.na(adj)),
        N_up = colSums(lfc > l & sig, na.rm = TRUE),
        N_down = colSums(lfc < -l & sig, na.rm = TRUE)
      )
      dt[, N_non := Total - N_up - N_down]
      dt[, `:=`(
        Pct_up = 100 * N_up / Total,
        Pct_down = 100 * N_down / Total
      )]
      dt[, Pct_non := 100 - Pct_up - Pct_down]

      # Attach contrast metadata by id (not by position)
      cd <- as.data.frame(SummarizedExperiment::colData(se))
      cd <- cd[match(dt$id, cd$id), setdiff(names(cd), "id"), drop = FALSE]
      dt <- cbind(dt, data.table::as.data.table(cd))

      # Most dysregulated first
      data.table::setorder(dt, Pct_non)
      data.table::setcolorder(
        dt,
        c("experiment", "contrast", "Pct_up", "Pct_down", "Pct_non")
      )
      dt
    }) |>
      bindCache(input$features, thresholds(), keep())

    output$table <- DT::renderDataTable({
      keep_cols <- c(
        "experiment",
        "contrast",
        "Pct_up",
        "Pct_down",
        "Pct_non",
        "N_up",
        "N_down",
        "Total",
        "treatment",
        "clinical_phase",
        "mechanism_of_action",
        "targets",
        "epigenetic_class",
        "epigenetic_class_fine",
        "stripped_cell_line",
        "oncotree_lineage",
        "oncotree_primary_disease"
      )

      # Column subset returns a copy; the cached data() is never modified
      df <- data()[, ..keep_cols]

      DT::datatable(
        df,
        rownames = FALSE,
        colnames = c(
          "BioProject" = "experiment",
          "Contrast" = "contrast",
          "Percent Up" = "Pct_up",
          "Percent Down" = "Pct_down",
          "Percent Non-DE" = "Pct_non",
          "N Up" = "N_up",
          "N Down" = "N_down",
          "N Tested" = "Total",
          "Treatment" = "treatment",
          "Clinical Phase" = "clinical_phase",
          "Mechanism of Action" = "mechanism_of_action",
          "Target(s)" = "targets",
          "Epigenetic Class" = "epigenetic_class",
          "Epigenetic Class (fine)" = "epigenetic_class_fine",
          "Cell Line" = "stripped_cell_line",
          "Cell Lineage" = "oncotree_lineage",
          "Primary Disease" = "oncotree_primary_disease"
        ),
        lazyRender = FALSE,
        style = "auto",
        class = "table table-hover table-sm"
      ) |>
        DT::formatRound(
          c("Percent Up", "Percent Down", "Percent Non-DE"),
          digits = 1
        )
    })

    output$download <- downloadHandler(
      filename = function() {
        th <- thresholds()
        paste0(
          "ranking_", input$features,
          "_fdr", safe_name(format(th$fdr)),
          "_lfc", safe_name(format(th$lfc)),
          "_", format(Sys.time(), "%Y-%m-%d"), ".tsv"
        )
      },
      content = function(file) {
        data.table::fwrite(data(), file, sep = "\t")
      },
      contentType = "text/tab-separated-values"
    )
  })
}
