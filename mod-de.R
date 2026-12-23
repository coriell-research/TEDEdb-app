## Differential expression plots for single contrasts
##
## Volcano plot, MA plot and results table for one contrast. Features that were
## not tested in the contrast are NA in every assay and are dropped.
## ----------------------------------------------------------------------------

DE_DEFAULT_ID <- "PRJNA413957.YB5.HH1.10uM_vs_DMSO_96hr"
DE_ASSAYS <- c("logFC", "z", "P.Value", "adj.P.Val", "SE")

# User interface for ID selection
deUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Differential expression",
      width = 320,
      open = "desktop",
      selectizeInput(
        NS(id, "ID"),
        label = "Select Experimental Contrast",
        choices = NULL,
        multiple = FALSE,
        options = list(placeholder = "e.g. Decitabine vs Control")
      ),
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
        label = "FDR Cutoff",
        value = 0.05,
        min = 0,
        max = 1,
        step = 0.01
      ),
      numericInput(
        NS(id, "fc"),
        label = "Fold-change Cutoff",
        value = 1.2,
        min = 1,
        max = Inf,
        step = 1
      ),
      helpText(
        "FDR (adj.P.Val) was computed jointly over genes and TEs within each",
        "contrast, so the TE-only view is not an FDR controlled within TEs."
      ),
      tags$div(
        class = "tedb-actions",
        tedb_download_button(NS(id, "download"))
      )
    ),
    bslib::layout_columns(
      col_widths = c(6, 6),
      bslib::card(
        full_screen = TRUE,
        tedb_card_header(icon("chart-column"), "Volcano plot"),
        plotOutput(NS(id, "volcano"))
      ),
      bslib::card(
        full_screen = TRUE,
        tedb_card_header(icon("chart-line"), "MA plot"),
        plotOutput(NS(id, "ma"))
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "Results"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

# Single-contrast DE results. `ids` is the character vector of contrast ids.
deServer <- function(id, se, ids) {
  moduleServer(id, function(input, output, session) {
    ids <- sort(unique(ids))
    updateSelectizeInput(
      session,
      "ID",
      choices = ids,
      selected = if (DE_DEFAULT_ID %in% ids) DE_DEFAULT_ID else ids[1],
      server = TRUE
    )

    ftype <- SummarizedExperiment::rowData(se)$feature_type

    # Results for one contrast, read straight from the in-memory assays.
    # Treat as read-only: it is shared through the cache.
    data <- reactive({
      req(input$ID, input$features)
      j <- match(input$ID, colnames(se))
      validate(need(!is.na(j), "Unknown contrast id."))
      rows <- which(feature_rows(se, input$features))

      df <- data.table::data.table(
        feature_id = rownames(se)[rows],
        feature_type = ftype[rows]
      )
      for (a in DE_ASSAYS) {
        m <- SummarizedExperiment::assay(se, a, withDimnames = FALSE)
        data.table::set(df, j = a, value = m[rows, j])
      }
      data.table::set(df, j = "AveExpr", value = ave_expr(se, rows, input$ID)[, 1])
      data.table::setcolorder(
        df,
        c("feature_id", "feature_type", "logFC", "AveExpr", "z",
          "P.Value", "adj.P.Val", "SE")
      )

      # Untested features are NA in every assay
      df <- df[!is.na(adj.P.Val)]
      data.table::setorder(df, adj.P.Val)
      df
    }) |>
      bindCache(input$ID, input$features)

    thresholds <- reactive({
      validate(
        need(
          isTruthy(input$fdr) && input$fdr > 0 && input$fdr <= 1,
          "FDR cutoff must be in (0, 1]."
        ),
        need(
          isTruthy(input$fc) && input$fc >= 1,
          "Fold-change cutoff must be >= 1."
        )
      )
      list(fdr = input$fdr, fc = input$fc, lfc = log2(input$fc))
    }) |>
      debounce(500)

    ptitle <- reactive({
      gsub("_vs_", " vs ", sub("^PRJNA[0-9]+\\.", "", input$ID))
    })

    plot_data <- reactive({
      df <- data()
      validate(need(nrow(df) > 0, "No tested features of this type in this contrast."))
      df
    })

    vplot <- reactive({
      th <- thresholds()
      coriell::plot_volcano(
        df = plot_data(),
        y = "adj.P.Val",
        fdr = th$fdr,
        lfc = th$lfc,
        up_shape = 16,
        down_shape = 16,
        nonde_shape = "."
      ) +
        ggplot2::ggtitle(ptitle()) +
        coriell::theme_coriell()
    })
    output$volcano <- renderPlot(vplot()) |>
      bindCache(input$ID, input$features, thresholds()$fdr, thresholds()$fc)

    maplot <- reactive({
      th <- thresholds()
      coriell::plot_md(
        df = plot_data(),
        x = "AveExpr",
        sig_col = "adj.P.Val",
        fdr = th$fdr,
        lfc = th$lfc,
        up_shape = 16,
        down_shape = 16,
        nonde_shape = "."
      ) +
        ggplot2::ggtitle(ptitle()) +
        coriell::theme_coriell()
    })
    output$ma <- renderPlot(maplot()) |>
      bindCache(input$ID, input$features, thresholds()$fdr, thresholds()$fc)

    output$table <- DT::renderDataTable({
      df <- data()
      validate(need(nrow(df) > 0, "No tested features of this type in this contrast."))

      DT::datatable(
        df,
        rownames = FALSE,
        selection = "none",
        style = "auto",
        class = "table table-hover table-sm"
      ) |>
        DT::formatRound(c("logFC", "AveExpr", "z", "SE"), digits = 2) |>
        DT::formatSignif(c("P.Value", "adj.P.Val"), digits = 3)
    })

    output$download <- downloadHandler(
      filename = function() {
        paste0(
          "differential-expression_",
          safe_name(input$ID),
          "_",
          input$features,
          "_",
          format(Sys.Date(), "%Y-%m-%d"),
          ".zip"
        )
      },
      content = function(file) {
        th <- thresholds()
        df <- data.table::copy(data())
        df[, call := data.table::fcase(
          adj.P.Val < th$fdr & abs(logFC) > th$lfc & logFC > 0, "up",
          adj.P.Val < th$fdr & abs(logFC) > th$lfc & logFC < 0, "down",
          default = "ns"
        )]
        df[, `:=`(contrast = input$ID, fdr_cutoff = th$fdr, fc_cutoff = th$fc)]
        data.table::setcolorder(df, "contrast")

        write_zip(file, function(d) {
          paths <- file.path(d, c("data.tsv", "volcano-plot.pdf", "ma-plot.pdf"))
          data.table::fwrite(df, paths[1], sep = "\t")
          ggplot2::ggsave(paths[2], plot = vplot(), device = "pdf", width = 8, height = 6)
          ggplot2::ggsave(paths[3], plot = maplot(), device = "pdf", width = 8, height = 6)
          paths
        })
      },
      contentType = "application/zip"
    )
  })
}
