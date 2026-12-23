## Perform PCA on the selected sample IDs
##
## The PCA input matrix is built by dimred_matrix() (utils.R): features x
## contrasts, optionally complete cases only, zero-variance features dropped and
## the lowest-variance proportion removed.
## ----------------------------------------------------------------------------

PCA_TABLE_COLS <- c(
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

# Function for plotting PCA results with plotly
plotBiplot <- function(obj, x, y, col, source, showlegend = FALSE) {
  rotated <- obj$rotated
  metadata <- obj$metadata
  var_x <- round(obj$variance[[x]], 1)
  var_y <- round(obj$variance[[y]], 1)

  # Color groups: NA / empty values shown as an explicit group
  grp <- as.character(metadata[[col]])
  grp[is.na(grp) | trimws(grp) == ""] <- MISSING_LABEL
  lev <- sort(unique(grp))
  pal <- grDevices::hcl.colors(
    length(lev),
    if (length(lev) <= 8) "Set 2" else "Dark 3"
  )
  pal <- stats::setNames(pal, lev)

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

  hover <- paste(
    "Contrast:", metadata$contrast, "\n",
    "BioProject:", metadata$experiment, "\n",
    "Treatment:", metadata$treatment, "\n",
    "Cell Line:", metadata$cell_line
  )

  plotly::plot_ly(
    source = source,
    customdata = rownames(rotated),
    x = rotated[[x]],
    y = rotated[[y]],
    color = grp,
    colors = pal,
    text = hover,
    hoverinfo = "text",
    marker = list(size = 9),
    type = "scatter",
    mode = "markers"
  ) |>
    plotly::layout(
      shapes = list(hline(), vline()),
      dragmode = "lasso",
      showlegend = showlegend
    ) |>
    tedb_plotly_layout() |>
    plotly::layout(
      xaxis = list(title = paste0(x, " [", var_x, "%]")),
      yaxis = list(title = paste0(y, " [", var_y, "%]"))
    ) |>
    plotly::event_register("plotly_selected")
}

# Set up the input parameters for PCA
pcaUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "PCA settings",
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
          "Signed -log10 P" = "p"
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
      tedb_section("Algorithm"),
      numericInput(
        NS(id, "rank"),
        label = "Number of components",
        value = 10,
        min = 3,
        max = Inf,
        step = 1
      ),
      shinyWidgets::pickerInput(
        NS(id, "algorithm"),
        label = "PCA algorithm",
        choices = c(
          "FastAuto" = "fast",
          "Irlba" = "irlba",
          "Random" = "random",
          "Exact" = "exact"
        ),
        selected = "fast",
        multiple = FALSE
      ),
      tags$div(
        class = "tedb-actions",
        tedb_run_button(NS(id, "run"), "Run PCA")
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(
        icon("diagram-project"),
        "PCA biplot",
        uiOutput(NS(id, "summary"), inline = TRUE),
        settings_title = "Biplot parameters",
        settings = tagList(
          selectInput(
            NS(id, "x"),
            label = "x",
            choices = paste0("PC", 1:10),
            selected = "PC1"
          ),
          selectInput(
            NS(id, "y"),
            label = "y",
            choices = paste0("PC", 1:10),
            selected = "PC2"
          ),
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
      plotly::plotlyOutput(NS(id, "biplot"))
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "Contrasts"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

# PCA server
pcaServer <- function(id, se, keep) {
  moduleServer(id, function(input, output, session) {
    biplot_src <- session$ns("biplot")

    # Perform PCA on 'Run'
    pcaobj <- reactive({
      ids <- keep()
      validate(
        need(length(ids) >= 3, "Select at least 3 contrasts to run PCA."),
        need(
          input$features %in% c("gene", "TE", "both"),
          "Unknown feature type."
        ),
        need(input$dataset %in% c("z", "lfc", "p"), "Unknown dataset."),
        need(
          isTRUE(is.finite(input$rank) && input$rank >= 2),
          "Number of components must be at least 2."
        ),
        need(
          isTRUE(is.finite(input$removeVar) &&
            input$removeVar >= 0 && input$removeVar < 1),
          "Proportion of low variance features to remove must be in [0, 1)."
        )
      )

      run_with_alert(
        {
          dm <- dimred_matrix(
            se,
            dataset = input$dataset,
            rows = feature_rows(se, input$features),
            cols = ids,
            complete = input$complete,
            removeVar = input$removeVar
          )
          m <- dm$m
          validate(need(
            nrow(m) >= 3,
            paste0(
              "Only ", nrow(m), " variable features remain. ",
              "Turn off 'Use complete cases', lower the proportion of ",
              "low variance features removed, or select more contrasts."
            )
          ))

          k <- min(as.integer(input$rank), nrow(m) - 1L, ncol(m) - 1L)
          validate(need(
            k >= 2,
            "Need at least 3 contrasts and 3 variable features for 2 components."
          ))

          algo <- switch(
            input$algorithm,
            irlba = BiocSingular::IrlbaParam(),
            random = BiocSingular::RandomParam(),
            exact = BiocSingular::ExactParam(),
            BiocSingular::FastAutoParam()
          )
          # Approximate SVDs warn (and irlba can fail when scaling) if a large
          # share of the singular values is requested; an exact SVD is cheap
          # at that size.
          if (2L * k >= min(dim(m))) algo <- BiocSingular::ExactParam()

          md <- as.data.frame(SummarizedExperiment::colData(se))[
            colnames(m), ,
            drop = FALSE
          ]

          set.seed(123)
          p <- PCAtools::pca(
            m,
            metadata = md,
            center = isTRUE(input$center),
            scale = isTRUE(input$scale),
            rank = k,
            BSPARAM = algo
          )

          list(
            pca = p,
            n_features = nrow(m),
            n_total = dm$n_total,
            n_complete = dm$n_complete,
            n_contrasts = ncol(m)
          )
        },
        title = "Performing PCA"
      )
    }) |>
      bindCache(
        keep(),
        input$features,
        input$dataset,
        input$complete,
        input$removeVar,
        input$center,
        input$scale,
        input$rank,
        input$algorithm
      ) |>
      bindEvent(input$run)

    # Keep the PC choices in sync with the computed components
    observeEvent(pcaobj(), {
      comps <- pcaobj()$pca$components
      sel_x <- if (isTRUE(input$x %in% comps)) input$x else comps[1]
      sel_y <- if (isTRUE(input$y %in% comps)) input$y else comps[2]
      updateSelectInput(session, "x", choices = comps, selected = sel_x)
      updateSelectInput(session, "y", choices = comps, selected = sel_y)
    })

    output$summary <- renderUI({
      r <- pcaobj()
      tags$small(
        class = "text-muted ms-2",
        sprintf(
          "%s features used (%s of %s tested in all contrasts) | %s contrasts",
          format(r$n_features, big.mark = ","),
          format(r$n_complete, big.mark = ","),
          format(r$n_total, big.mark = ","),
          format(r$n_contrasts, big.mark = ",")
        )
      )
    })

    # Display a biplot of the PCA results
    output$biplot <- plotly::renderPlotly({
      p <- pcaobj()$pca
      req(input$x, input$y, input$col)
      validate(need(
        all(c(input$x, input$y) %in% p$components),
        "Selected components are not available. Choose other PCs."
      ))
      plotBiplot(
        p,
        x = input$x,
        y = input$y,
        col = input$col,
        source = biplot_src,
        showlegend = isolate(isTRUE(input$legend))
      )
    })

    # Toggle the legend without rebuilding the plot
    observeEvent(
      input$legend,
      {
        plotly::plotlyProxy("biplot", session) |>
          plotly::plotlyProxyInvoke(
            "relayout",
            list(showlegend = isTRUE(input$legend))
          )
      },
      ignoreInit = TRUE
    )

    output$table <- DT::renderDataTable({
      md <- pcaobj()$pca$metadata
      cols <- intersect(PCA_TABLE_COLS, names(md))
      df <- md[, cols, drop = FALSE]

      sel <- plotly_selected_ids(biplot_src)
      if (length(sel)) {
        sel <- intersect(sel, rownames(df))
        if (length(sel)) df <- df[sel, , drop = FALSE]
      }

      DT::datatable(
        df,
        rownames = FALSE,
        colnames = PCA_TABLE_COLS[PCA_TABLE_COLS %in% cols],
        lazyRender = FALSE,
        style = "auto",
        class = "table table-hover table-sm"
      )
    })
  })
}
