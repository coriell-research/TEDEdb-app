## Perform UMAP on the PCA results
##
## The selected contrasts are reduced to their top principal components
## (PCAtools) and the PC scores are embedded with uwot::umap. Both steps are
## seeded so that identical settings always give the same embedding, which also
## makes the result safe to cache.
## ---------------------------------------------------------------------------

UMAP_SEED <- 42L

# Evaluate `expr` with a fixed RNG seed and restore the caller's RNG state
# afterwards (irlba draws a random start vector).
with_umap_seed <- function(expr, seed = UMAP_SEED) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old <- get(".Random.seed", envir = globalenv())
  on.exit(
    if (had_seed) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    },
    add = TRUE
  )
  set.seed(seed)
  expr
}

# Qualitative palette sized to the number of groups (Set2 only has 8 colours)
umap_palette <- function(x) {
  n <- length(unique(x))
  if (n <= 8) "Set2" else grDevices::hcl.colors(n, "Dark 3")
}

# Function for plotting UMAP results with plotly. `df` has columns V1, V2 and
# the colData of the contrasts, with contrast ids as rownames.
plotUmap <- function(df, col, source, legend = FALSE) {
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

  p <- plotly::plot_ly(
    data = df,
    source = source,
    customdata = rownames(df),
    x = ~V1,
    y = ~V2,
    color = df[[col]],
    colors = umap_palette(df[[col]]),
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
      showlegend = isTRUE(legend)
    ) |>
    tedb_plotly_layout()

  # WebGL keeps rendering and lasso selection responsive with many points
  if (nrow(df) > 1000) p <- plotly::toWebGL(p)

  plotly::event_register(p, "plotly_selected")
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
        max = 0.99,
        step = 0.1
      ),
      tedb_section("UMAP"),
      numericInput(
        NS(id, "npcs"),
        "Number of PCs used as input",
        value = 30,
        min = 2,
        step = 1
      ),
      numericInput(
        NS(id, "neighbors"),
        "N neighbors",
        value = 15,
        min = 2,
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
    # colData with missing values labelled, computed once per session
    cd <- prepare_coldata(se)
    plot_source <- session$ns("umap")

    # Perform PCA + UMAP with the selected parameters and data
    udata <- reactive({
      ids <- intersect(keep(), colnames(se))
      validate(
        need(
          length(ids) >= 3,
          "Select at least 3 contrasts in 'Data Selection' to run UMAP."
        ),
        need(
          isTRUE(input$removeVar >= 0 && input$removeVar < 1),
          "'Remove proportion low variance features' must be in [0, 1)."
        ),
        need(
          isTRUE(input$npcs >= 2),
          "'Number of PCs' must be at least 2."
        ),
        need(
          isTRUE(input$neighbors >= 2),
          "'N neighbors' must be at least 2."
        ),
        need(
          isTRUE(input$neighbors < length(ids)),
          paste0(
            "'N neighbors' must be smaller than the number of selected ",
            "contrasts (", length(ids), ")."
          )
        ),
        need(
          isTRUE(input$mindist >= 0 && input$mindist <= 1),
          "'Minimum distance' must be in [0, 1]."
        ),
        need(
          input$metric %in% c("euclidean", "manhattan"),
          "Select a distance metric."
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
          validate(
            need(
              nrow(m) >= 3,
              paste0(
                "Too few features left after filtering (", nrow(m), "; ",
                dm$n_complete, " of ", dm$n_total,
                " features are tested in every selected contrast). ",
                "Turn off 'Use complete cases' or lower the proportion removed."
              )
            )
          )

          k <- as.integer(min(input$npcs, nrow(m) - 1L, ncol(m) - 1L))
          validate(need(k >= 2, "Too few features or contrasts for 2 PCs."))
          bsparam <- if (min(dim(m)) < 500) {
            BiocSingular::ExactParam()
          } else {
            BiocSingular::IrlbaParam()
          }

          pcs <- with_umap_seed(
            PCAtools::pca(
              m,
              center = isTRUE(input$center),
              scale = isTRUE(input$scale),
              rank = k,
              BSPARAM = bsparam
            )$rotated
          )

          emb <- uwot::umap(
            as.matrix(pcs),
            n_neighbors = as.integer(input$neighbors),
            metric = input$metric,
            min_dist = input$mindist,
            seed = UMAP_SEED,
            n_threads = 1,
            verbose = FALSE
          )
          colnames(emb) <- c("V1", "V2")
          rownames(emb) <- colnames(m)

          cbind(as.data.frame(emb), cd[colnames(m), , drop = FALSE])
        },
        title = "Performing UMAP"
      )
    }) |>
      bindCache(
        keep(),
        input$features,
        input$dataset,
        input$center,
        input$scale,
        input$complete,
        input$removeVar,
        input$npcs,
        input$neighbors,
        input$mindist,
        input$metric
      ) |>
      bindEvent(input$run)

    # UMAP plot
    output$umap <- plotly::renderPlotly({
      df <- udata()
      validate(need(input$col %in% names(df), "Select a column to colour by."))
      plotUmap(df, col = input$col, source = plot_source, legend = input$legend)
    })

    output$table <- DT::renderDataTable({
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

      df <- udata()
      df <- df[, keep_cols, drop = FALSE]

      # Restrict to the lasso selection made in this module's plot
      sel <- plotly_selected_ids(plot_source)
      if (!is.null(sel)) {
        df <- df[intersect(sel, rownames(df)), , drop = FALSE]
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
