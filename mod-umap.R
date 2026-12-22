## Perform UMAP on the PCA results
##
##
## ---------------------------------------------------------------------------

# Function for plotting UMAP results with plotly
plotUmap <- function(df, col) {
  vline <- function(x = 0, color = "#7E96AE") {
    list(
      type = "line",
      y0 = 0,
      y1 = 1,
      yref = "paper",
      x0 = x,
      x1 = x,
      line = list(color = color, dash = "dot")
    )
  }

  hline <- function(y = 0, color = "#7E96AE") {
    list(
      type = "line",
      x0 = 0,
      x1 = 1,
      xref = "paper",
      y0 = y,
      y1 = y,
      line = list(color = color, dash = "dot")
    )
  }

  plotly::plot_ly(
    data = df,
    customdata = rownames(df),
    x = ~V1,
    y = ~V2,
    color = ~ get(col),
    size = 12,
    text = ~ paste(
      "Contrast:",
      contrast,
      "\n",
      "BioProject:",
      experiment,
      "\n",
      "Treatment:",
      treatment,
      "\n",
      "Cell Line:",
      cell_line
    ),
    type = "scatter",
    mode = "markers"
  ) |>
    plotly::layout(
      shapes = list(hline(), vline()),
      dragmode = "lasso",
      xaxis = list(title = "UMAP 1"),
      yaxis = list(title = "UMAP 2"),
      showlegend = FALSE
    ) |>
    tedb_plotly_layout() |>
    plotly::event_register("plotly_selected")
}

umapUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "UMAP settings",
      width = 320,
      open = "desktop",
      tedb_section("Data"),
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
      tedb_segmented(
        NS(id, "dataset"),
        label = "Select data",
        choices = c(
          "z-statistic" = "z",
          "logFC" = "lfc",
          "P-value" = "p"
        ),
        selected = "z"
      ),
      tedb_section("Preprocessing"),
      bslib::input_switch(NS(id, "center"), "Center data", value = TRUE),
      bslib::input_switch(NS(id, "scale"), "Scale data", value = TRUE),
      bslib::input_switch(
        NS(id, "complete"),
        "Use complete cases",
        value = FALSE
      ),
      numericInput(
        NS(id, "removeVar"),
        label = "Remove proportion low variance features",
        value = 0.9,
        min = 0,
        max = 1,
        step = 0.1
      ),
      tedb_section("UMAP"),
      numericInput(
        NS(id, "neighbors"),
        "N neighbors",
        value = 15,
        min = 2,
        max = Inf,
        step = 1
      ),
      numericInput(
        NS(id, "mindist"),
        "Minimum distance",
        value = 0.01,
        min = 0,
        max = 1,
        step = 0.1
      ),
      shinyWidgets::pickerInput(
        NS(id, "metric"),
        "Metric",
        choices = c("Euclidean" = "euclidean", "Manhattan" = "manhattan"),
        selected = "euclidean"
      ),
      tags$div(
        class = "tedb-actions",
        tedb_run_button(NS(id, "run"), "Run UMAP")
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(
        icon("circle-nodes"),
        "UMAP embedding",
        settings_title = "UMAP parameters",
        settings = tagList(
          selectInput(
            NS(id, "col"),
            label = "Color By",
            choices = c(
              "Epigenetic Class (fine)" = "epigenetic_class_fine",
              "Treatment" = "treatment",
              "Mechanism of Action" = "mechanism_of_action",
              "Cell Line" = "cell_line",
              "Cell Lineage" = "oncotree_lineage",
              "Primary Disease" = "oncotree_primary_disease",
              "BioProject" = "experiment"
            )
          ),
          checkboxInput(NS(id, "legend"), label = "Show Legend", value = FALSE)
        )
      ),
      verbatimTextOutput(NS(id, "test")),
      plotly::plotlyOutput(NS(id, "umap"))
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "Contrasts"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

umapServer <- function(id, se, keep) {
  moduleServer(id, function(input, output, session) {
    # Perform UMAP with selected parameters and data
    udata <- reactive({
      shinyWidgets::show_alert(
        title = "Performing UMAP",
        text = "Please Wait...",
        closeOnClickOutside = FALSE,
        btn_labels = NA,
      )

      # Select relevant data and features
      keep_rows <- switch(
        input$features,
        gene = SummarizedExperiment::rowData(se)$feature_type == "Gene",
        TE = SummarizedExperiment::rowData(se)$feature_type == "TE",
        both = rep(TRUE, nrow(se))
      )

      filtered <- se[keep_rows, keep()]
      df <- data.frame(SummarizedExperiment::colData(filtered))
      m <- switch(
        input$dataset,
        lfc = SummarizedExperiment::assay(filtered, "logFC"),
        p = SummarizedExperiment::assay(filtered, "P.Value"),
        z = SummarizedExperiment::assay(filtered, "z")
      )

      # Use only complete cases if selected
      if (isTRUE(input$complete)) {
        has_missing <- DelayedMatrixStats::rowAnyNAs(SummarizedExperiment::assay(
          filtered,
          "P.Value"
        ))
        m <- m[!has_missing, ]
      }

      # Remove zero-variance features to avoid PCA failing
      if (is.na(input$removeVar) || input$removeVar == 0) {
        m <- m[
          DelayedMatrixStats::rowVars(m, useNames = FALSE, na.rm = TRUE) != 0,
        ]
      } else {
        v <- DelayedMatrixStats::rowVars(m, useNames = FALSE, na.rm = TRUE)
        o <- order(v, decreasing = TRUE)
        m <- head(m[o, ], n = max(1, ncol(m) * (1 - input$removeVar)))
      }

      # Attempt UMAP calculation
      result <- tryCatch(
        {
          pca_res <- PCAtools::pca(
            m,
            metadata = df,
            center = input$center,
            scale = input$scale,
            rank = min(c(input$rank, ncol(m), nrow(m))),
            BSPARAM = BiocSingular::FastAutoParam()
          )

          uwot::umap(
            pca_res$rotated,
            n_neighbors = input$neighbors,
            metric = input$metric,
            min_dist = input$mindist
          )
        },
        error = function(e) {
          return(NULL)
        },
        warning = function(e) {
          return(NULL)
        }
      )

      if (is.null(result)) {
        shinyWidgets::closeSweetAlert()
        validate("Computation failed! Adjust inputs and try again.")
      }

      shinyWidgets::closeSweetAlert()

      # Add metadata to the UMAP result
      result <- cbind(as.data.frame(result), df)

      return(result)
    }) |>
      bindEvent(input$run)

    # UMAP plot
    output$umap <- plotly::renderPlotly({
      u <- plotUmap(udata(), col = input$col)
      if (isTRUE(input$legend)) {
        u |> plotly::layout(showlegend = TRUE)
      } else {
        u
      }
    })

    output$table <- DT::renderDataTable({
      d <- plotly::event_data("plotly_selected")

      keep_cols <- c(
        "experiment",
        "contrast",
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

      df <- udata()[, keep_cols]

      if (!is.null(d)) {
        df <- df[d$customdata, ]
      }

      DT::datatable(
        df,
        rownames = FALSE,
        colnames = c(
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
        ),
        lazyRender = FALSE,
        style = "auto",
        class = "table table-hover table-sm"
      )
    })
  })
}
