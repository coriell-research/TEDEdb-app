## GSEA analysis
##
## Performs preranked GSEA (fgsea multilevel) on the selected contrast. Genes
## are ranked by the limma TREAT z statistic; genes not tested in the contrast
## (NA) are excluded.
##
## Gene sets come from S4Vectors::metadata(se)$gene_sets: a named list of
## MSigDB collections (h, c2, c5, c6, c7), each a named list of gene symbols
## restricted to the database's genes. The MSigDB release is recorded in
## metadata(se)$build$gene_sets.
##
## ----------------------------------------------------------------------------

# MSigDB collections that can be offered, in display order
GSEA_COLLECTIONS <- c(
  "Hallmark" = "h",
  "C2: curated (KEGG/Reactome/...)" = "c2",
  "C5: GO" = "c5",
  "C6: oncogenic" = "c6",
  "C7: immunologic" = "c7"
)

GSEA_DEFAULT_ID <- "PRJNA413957.YB5.HH1.10uM_vs_DMSO_96hr"

gseaUI <- function(id, collections) {
  collection_choices <- GSEA_COLLECTIONS[GSEA_COLLECTIONS %in% collections]

  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "GSEA settings",
      width = 320,
      open = "desktop",
      selectizeInput(
        NS(id, "ID"),
        label = "Select Experimental Contrast",
        choices = NULL,
        multiple = FALSE,
        options = list(placeholder = "e.g. Decitabine vs Control")
      ),
      shinyWidgets::pickerInput(
        NS(id, "pathway"),
        label = "MSigDB Gene Set Collection",
        choices = collection_choices,
        selected = if ("h" %in% collection_choices) "h" else unname(collection_choices[1]),
        multiple = FALSE,
        options = list(
          title = "Select collection",
          size = 10
        )
      ),
      tags$div(
        class = "form-text mt-n1 mb-2",
        "Genes are ranked by the limma TREAT z statistic, which is 0 when ",
        "|logFC| \u2264 log2(1.2), so many genes are tied at 0. ",
        "Genes not tested in the contrast are excluded."
      ),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Advanced parameters",
          icon = icon("sliders"),
          numericInput(
            NS(id, "perm"),
            label = "Permutations (nPermSimple)",
            value = 1000,
            min = 1000,
            max = Inf,
            step = 1000
          ),
          numericInput(
            NS(id, "size"),
            label = "Multilevel sample size (sampleSize)",
            value = 101,
            min = 3,
            max = Inf,
            step = 10
          ),
          numericInput(
            NS(id, "min"),
            label = "Minimum gene set size",
            value = 15,
            min = 5,
            max = Inf,
            step = 1
          ),
          numericInput(
            NS(id, "max"),
            label = "Maximum gene set size",
            value = 500,
            min = 10,
            max = Inf,
            step = 10
          )
        )
      ),
      tags$div(
        class = "tedb-actions",
        tedb_run_button(NS(id, "run"), "Run GSEA"),
        tedb_download_button(NS(id, "download"))
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(
        icon("chart-line"),
        "Enrichment plot",
        settings_title = "GSEA plot",
        settings = shinyWidgets::pickerInput(
          NS(id, "geneset"),
          label = "Select gene set to plot",
          choices = NULL,
          selected = NULL,
          multiple = FALSE,
          options = list(
            title = "Select gene set",
            size = 10,
            `live-search` = TRUE,
            container = "body"
          )
        )
      ),
      plotOutput(NS(id, "plot"))
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "GSEA results"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

gseaServer <- function(id, se, pathways, ids) {
  moduleServer(id, function(input, output, session) {
    updateSelectizeInput(
      session,
      "ID",
      choices = ids,
      selected = if (GSEA_DEFAULT_ID %in% ids) GSEA_DEFAULT_ID else ids[1],
      server = TRUE
    )

    # Gene rows are fixed: compute once
    gene_idx <- which(feature_rows(se, "gene"))
    gene_names <- rownames(se)[gene_idx]

    is_num <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)

    data <- reactive({
      req(input$ID, input$pathway)
      validate(
        need(input$ID %in% colnames(se), "Unknown contrast id."),
        need(input$pathway %in% names(pathways), "Unknown gene set collection."),
        need(is_num(input$perm) && input$perm >= 1000, "Permutations (nPermSimple) must be a number >= 1000."),
        need(is_num(input$size) && input$size >= 3, "Multilevel sample size must be a number >= 3."),
        need(is_num(input$min) && input$min >= 5, "Minimum gene set size must be a number >= 5."),
        need(is_num(input$max) && (!is_num(input$min) || input$max >= input$min), "Maximum gene set size must be a number >= the minimum.")
      )

      z <- SummarizedExperiment::assay(se, "z", withDimnames = FALSE)[gene_idx, input$ID]
      names(z) <- gene_names
      stats <- z[!is.na(z)]
      validate(need(length(stats) > 0, "No genes were tested in this contrast."))

      res <- run_with_alert(
        {
          set.seed(42)
          fgsea::fgsea(
            pathways = pathways[[input$pathway]],
            stats = stats,
            minSize = input$min,
            maxSize = input$max,
            sampleSize = input$size,
            nPermSimple = input$perm,
            BPPARAM = BiocParallel::SerialParam()
          )
        },
        title = "Performing GSEA"
      )
      res <- res[order(padj, pval)]
      validate(need(
        nrow(res) > 0,
        "No gene sets passed the size filters. Try adjusting the minimum/maximum gene set size."
      ))

      list(
        results = res,
        collection = input$pathway,
        id = input$ID,
        stats = stats
      )
    }) |>
      bindCache(input$ID, input$pathway, input$min, input$max, input$perm, input$size) |>
      bindEvent(input$run)

    # Fill the gene set picker from the results of the run
    observeEvent(data(), {
      sets <- data()$results$pathway
      shinyWidgets::updatePickerInput(
        session,
        "geneset",
        choices = sets,
        selected = sets[1]
      )
    })

    # Enrichment Plot (always tied to the collection and stats of the run)
    eplot <- reactive({
      req(data(), input$geneset)
      gs <- pathways[[data()$collection]][[input$geneset]]
      req(gs)
      fgsea::plotEnrichment(pathway = gs, stats = data()$stats) +
        ggplot2::ggtitle(input$geneset, subtitle = data()$id) +
        coriell::theme_coriell()
    })
    output$plot <- renderPlot(eplot())

    # GSEA results table
    output$table <- DT::renderDataTable({
      df <- data.table::copy(data()$results)
      df[, leadingEdge := NULL]

      DT::datatable(
        df,
        rownames = FALSE,
        colnames = c(
          "Pathway" = "pathway",
          "P.Value" = "pval",
          "adj.P.Val" = "padj"
        ),
        lazyRender = TRUE,
        style = "auto",
        class = "table table-hover table-sm"
      ) |>
        DT::formatSignif(c("P.Value", "adj.P.Val"), 3) |>
        DT::formatRound(c("log2err", "ES", "NES"), 3)
    })

    output$download <- downloadHandler(
      filename = function() {
        d <- data()
        paste0(
          "gsea_", safe_name(d$id), "_", d$collection, "_",
          format(Sys.Date(), "%Y-%m-%d"), ".zip"
        )
      },
      content = function(file) {
        d <- data()
        write_zip(file, function(dir) {
          base <- paste0("gsea_", safe_name(d$id), "_", d$collection)
          res <- data.table::copy(d$results)
          res[, `:=`(contrast = d$id, collection = d$collection)]
          data_path <- file.path(dir, paste0(base, ".tsv"))
          data.table::fwrite(res, data_path, sep = "\t", sep2 = c("", ",", ""))
          paths <- data_path

          p <- tryCatch(eplot(), error = function(e) NULL)
          if (!is.null(p)) {
            eplot_path <- file.path(
              dir,
              paste0(base, "_", safe_name(input$geneset), ".pdf")
            )
            ggplot2::ggsave(eplot_path, plot = p, device = "pdf", width = 8, height = 6)
            paths <- c(paths, eplot_path)
          }
          paths
        })
      },
      contentType = "application/zip"
    )
  })
}
