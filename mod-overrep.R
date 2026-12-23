## Perform GO over-representation testing with clusterProfiler::enricher
##
## The GO term-to-gene table is built once from org.Hs.eg.db / GO.db (keyed by
## Ensembl gene id) and cached on disk, so each run only performs the
## hypergeometric tests.
## ----------------------------------------------------------------------------

# Load the GO annotation used for over-representation testing. If `path` does
# not exist the annotation is built from org.Hs.eg.db and GO.db and saved to
# `path`; a failure to write still returns the object.
#   t2g: data.table(ont, term, gene) with gene = Ensembl gene id (no version)
#   t2n: data.table(term, name)
#   versions: package versions used to build the annotation
load_go_annotation <- function(path) {
  if (file.exists(path)) {
    return(readRDS(path))
  }

  message("Building GO annotation from org.Hs.eg.db (cached to ", path, ")")
  orgdb <- org.Hs.eg.db::org.Hs.eg.db
  go <- suppressMessages(AnnotationDbi::select(
    orgdb,
    keys = AnnotationDbi::keys(orgdb, "ENSEMBL"),
    columns = c("GOALL", "ONTOLOGYALL"),
    keytype = "ENSEMBL"
  ))
  go <- data.table::as.data.table(go)
  t2g <- unique(go[
    !is.na(GOALL) & !is.na(ENSEMBL),
    .(ont = ONTOLOGYALL, term = GOALL, gene = ENSEMBL)
  ])
  data.table::setkey(t2g, ont)

  terms <- unique(t2g$term)
  t2n <- data.table::data.table(
    term = terms,
    name = unname(AnnotationDbi::Term(terms))
  )

  annotation <- list(
    t2g = t2g,
    t2n = t2n,
    versions = c(
      org.Hs.eg.db = as.character(utils::packageVersion("org.Hs.eg.db")),
      GO.db = as.character(utils::packageVersion("GO.db")),
      built = format(Sys.Date())
    )
  )

  tryCatch(
    saveRDS(annotation, path),
    error = function(e) {
      message("Could not cache GO annotation to ", path, ": ", conditionMessage(e))
    }
  )
  annotation
}

# Run enricher for one gene list. Returns NULL when there are no genes or no
# gene set passes the size filters. geneID is translated to gene symbols with
# `symbols` (named by Ensembl id) and an ONTOLOGY column is added.
run_go_enricher <- function(genes, universe, t2g, t2n, term_ont, symbols, params) {
  if (!length(genes)) return(NULL)
  res <- clusterProfiler::enricher(
    gene = genes,
    universe = universe,
    TERM2GENE = t2g,
    TERM2NAME = t2n,
    pAdjustMethod = params$adj,
    pvalueCutoff = params$pval,
    qvalueCutoff = params$qval,
    minGSSize = params$minss,
    maxGSSize = params$maxss
  )
  if (is.null(res)) return(NULL)

  # Keep only the terms passing the cutoffs (what as.data.frame() reports), so
  # the cached object stays small and the symbol mapping below is cheap
  r <- res@result
  r <- r[r$ID %in% as.data.frame(res)$ID, , drop = FALSE]

  # Display symbols instead of Ensembl ids and keep the ontology of each term
  r$geneID <- vapply(
    strsplit(r$geneID, "/", fixed = TRUE),
    \(g) paste(symbols[g], collapse = "/"),
    character(1)
  )
  r <- cbind(ONTOLOGY = unname(term_ont[r$ID]), r)
  res@result <- r
  res@gene2Symbol <- symbols[res@gene]
  # Only the reported terms are needed downstream; keeps cached objects small
  res@geneSets <- res@geneSets[intersect(names(res@geneSets), r$ID)]
  res
}

overrepUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "GO over-representation",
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
        NS(id, "ontology"),
        label = "Ontology",
        choices = c(
          "BP" = "BP",
          "MF" = "MF",
          "CC" = "CC",
          "All" = "ALL"
        ),
        selected = "BP"
      ),
      tags$div(
        class = "form-text mt-n1 mb-2",
        "BP: Biological Process · MF: Molecular Function · CC: Cellular Component"
      ),
      tedb_section("Thresholds"),
      numericInput(
        NS(id, "fdr"),
        label = "FDR cutoff (experiment)",
        value = 0.05,
        min = 0,
        max = 1,
        step = 0.01
      ),
      numericInput(
        NS(id, "lfc"),
        label = "|logFC| cutoff (experiment)",
        value = 0,
        min = 0,
        max = Inf,
        step = 0.1
      ),
      numericInput(
        NS(id, "pval"),
        label = "Adjusted p-value cutoff (GO)",
        value = 0.05,
        min = 0,
        max = 1,
        step = 0.01
      ),
      numericInput(
        NS(id, "qval"),
        label = "Q-value cutoff (GO)",
        value = 0.1,
        min = 0,
        max = 1,
        step = 0.01
      ),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Advanced parameters",
          icon = icon("sliders"),
          shinyWidgets::pickerInput(
            NS(id, "adj"),
            label = "P.adjust method",
            choices = c(
              "Holm" = "holm",
              "Hochberg" = "hochberg",
              "Hommel" = "hommel",
              "Bonferroni" = "bonferroni",
              "BH (FDR)" = "BH",
              "BY" = "BY",
              "None" = "none"
            ),
            selected = "BH",
            multiple = FALSE
          ),
          tags$div(
            class = "form-text mt-n1 mb-2",
            "With 'None' the cutoff applies to raw p-values and the q-value cutoff is ignored."
          ),
          numericInput(
            NS(id, "maxss"),
            label = "Max gene set size",
            value = 500,
            min = 1,
            max = Inf,
            step = 10
          ),
          numericInput(
            NS(id, "minss"),
            label = "Min gene set size",
            value = 10,
            min = 1,
            max = Inf,
            step = 10
          )
        )
      ),
      tags$div(
        class = "tedb-actions",
        tedb_run_button(NS(id, "run"), "Run GO"),
        tedb_download_button(NS(id, "download"))
      )
    ),
    bslib::layout_columns(
      col_widths = c(6, 6),
      bslib::card(
        full_screen = TRUE,
        tedb_card_header(
          icon("circle-dot"),
          "Dotplot",
          settings_title = "Dotplot parameters",
          settings = tagList(
            selectInput(
              NS(id, "geneset"),
              label = "Gene Set",
              choices = c("Up-regulated" = "up", "Down-regulated" = "down"),
              selected = "up"
            ),
            numericInput(
              NS(id, "n"),
              label = "Number of terms to display",
              value = 10,
              min = 1,
              max = Inf,
              step = 1
            )
          )
        ),
        plotOutput(NS(id, "dotplot"))
      ),
      bslib::card(
        full_screen = TRUE,
        tedb_card_header(
          icon("share-nodes"),
          "Enrichment map",
          settings_title = "EM plot parameters",
          settings = tagList(
            selectInput(
              NS(id, "geneset2"),
              label = "Gene Set",
              choices = c("Up-regulated" = "up", "Down-regulated" = "down"),
              selected = "up"
            ),
            numericInput(
              NS(id, "nodes"),
              label = "Number of terms to display",
              value = 10,
              min = 1,
              max = Inf,
              step = 1
            ),
            numericInput(
              NS(id, "similarity"),
              label = "Minimum similarity threshold",
              value = 0.5,
              min = 0,
              max = 1,
              step = 0.01
            )
          )
        ),
        plotOutput(NS(id, "emmap"))
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "GO results"),
      uiOutput(NS(id, "note")),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

# GO over-representation of up- and down-regulated genes for one contrast
overrepServer <- function(id, se, go, ids) {
  moduleServer(id, function(input, output, session) {
    default_id <- "PRJNA413957.YB5.HH1.10uM_vs_DMSO_96hr"
    updateSelectizeInput(
      session,
      "ID",
      choices = ids,
      selected = if (default_id %in% ids) default_id else ids[1],
      server = TRUE
    )

    # Gene rows and their Ensembl ids / symbols (fixed for the app lifetime)
    gene_rows <- which(feature_rows(se, "gene"))
    gene_ens <- sub("\\..*$", "", SummarizedExperiment::rowData(se)$gene_id[gene_rows])
    gene_sym <- rownames(se)[gene_rows]
    has_ens <- !is.na(gene_ens) & nzchar(gene_ens)
    # Ensembl id -> symbol (first row wins for duplicated ids, e.g. PAR_Y)
    ens2sym <- gene_sym[has_ens][!duplicated(gene_ens[has_ens])]
    names(ens2sym) <- gene_ens[has_ens][!duplicated(gene_ens[has_ens])]

    term_ont <- unique(go$t2g[, .(term, ont)])
    term_ont <- stats::setNames(term_ont$ont, term_ont$term)

    gene_set_label <- c(up = "Up-regulated", down = "Down-regulated")

    data <- reactive({
      validate(
        need(isTruthy(input$ID) && input$ID %in% ids, "Select a contrast."),
        need(input$ontology %in% c("BP", "MF", "CC", "ALL"), "Select an ontology."),
        need(
          isTRUE(input$fdr > 0 && input$fdr <= 1),
          "The experiment FDR cutoff must be in (0, 1]."
        ),
        need(isTRUE(input$lfc >= 0), "The |logFC| cutoff must be >= 0."),
        need(
          isTRUE(input$pval > 0 && input$pval <= 1),
          "The GO adjusted p-value cutoff must be in (0, 1]."
        ),
        need(
          isTRUE(input$qval > 0 && input$qval <= 1),
          "The GO q-value cutoff must be in (0, 1]."
        ),
        need(isTruthy(input$adj), "Select a p-value adjustment method."),
        need(
          isTRUE(input$minss >= 1 && input$minss <= input$maxss),
          "Gene set sizes must satisfy 1 <= min <= max."
        )
      )

      params <- list(
        adj = input$adj,
        pval = input$pval,
        qval = if (input$adj == "none") 1 else input$qval,
        minss = input$minss,
        maxss = input$maxss
      )

      run_with_alert(
        {
          padj <- assay_cols(se, "adj.P.Val", gene_rows, input$ID)[, 1]
          lfc <- assay_cols(se, "logFC", gene_rows, input$ID)[, 1]

          tested <- !is.na(padj) & has_ens
          sig <- tested & padj < input$fdr & abs(lfc) >= input$lfc
          universe <- unique(gene_ens[tested])
          up <- unique(gene_ens[sig & lfc > 0])
          down <- unique(gene_ens[sig & lfc < 0])
          validate(need(length(universe) > 0, "No tested genes in this contrast."))

          t2g <- if (input$ontology == "ALL") {
            go$t2g
          } else {
            go$t2g[.(input$ontology), on = "ont"]
          }
          t2g <- t2g[, .(term, gene)]

          run <- \(genes) run_go_enricher(
            genes, universe, t2g, go$t2n, term_ont, ens2sym, params
          )
          list(
            up = run(up),
            down = run(down),
            n_up = length(up),
            n_down = length(down),
            n_universe = length(universe),
            id = input$ID,
            ontology = input$ontology
          )
        },
        title = "Performing Gene Ontology Analysis"
      )
    }) |>
      bindCache(
        input$ID, input$ontology, input$fdr, input$lfc, input$pval,
        input$qval, input$adj, input$minss, input$maxss
      ) |>
      bindEvent(input$run)

    # Term similarity for the enrichment map, computed once per result
    termsim <- reactive({
      lapply(data()[c("up", "down")], \(x) {
        if (is.null(x) || nrow(as.data.frame(x)) < 2) return(NULL)
        enrichplot::pairwise_termsim(x)
      })
    })

    plot_title <- function(geneset) {
      d <- data()
      paste0(
        gene_set_label[[geneset]], " GO terms (", d$ontology, ")\n", d$id
      )
    }

    # Which result to plot, with a clear message when there is none
    selected_result <- function(geneset) {
      validate(need(
        isTRUE(geneset %in% names(gene_set_label)),
        "Select a gene set."
      ))
      d <- data()
      res <- d[[geneset]]
      n_genes <- d[[paste0("n_", geneset)]]
      validate(need(n_genes > 0, paste0(
        "No ", tolower(gene_set_label[[geneset]]),
        " genes at this FDR / logFC cutoff. Check the other gene set."
      )))
      validate(
        need(!is.null(res) && nrow(as.data.frame(res)) > 0, paste0(
          "No enriched GO terms for ", tolower(gene_set_label[[geneset]]),
          " genes at these cutoffs. Check the other gene set."
        ))
      )
      res
    }

    # Note on the gene lists behind the current results
    output$note <- renderUI({
      d <- data()
      n_terms <- vapply(
        d[c("up", "down")],
        \(x) if (is.null(x)) 0L else nrow(as.data.frame(x)),
        integer(1)
      )
      empty <- names(n_terms)[n_terms == 0]
      tags$div(
        class = "form-text px-3 pt-2",
        sprintf(
          "%s (%s): %d up- and %d down-regulated genes tested against a universe of %d genes.",
          d$id, d$ontology, d$n_up, d$n_down, d$n_universe
        ),
        if (length(empty)) {
          sprintf(
            " No enriched terms for %s genes.",
            paste(tolower(gene_set_label[empty]), collapse = " or ")
          )
        }
      )
    })

    # Table of results
    output$table <- DT::renderDataTable({
      d <- data()
      res <- Filter(
        Negate(is.null),
        list(`Up-regulated` = d$up, `Down-regulated` = d$down)
      )
      dt <- data.table::rbindlist(
        lapply(res, as.data.frame),
        idcol = "Gene Set",
        fill = TRUE
      )
      validate(need(
        nrow(dt) > 0,
        "No enriched GO terms for either gene set at these cutoffs."
      ))
      dt <- dt[, setdiff(names(dt), "geneID"), with = FALSE]
      if (d$ontology != "ALL") dt <- dt[, setdiff(names(dt), "ONTOLOGY"), with = FALSE]

      round_cols <- intersect(c("RichFactor", "FoldEnrichment", "zScore"), names(dt))
      p_cols <- intersect(c("pvalue", "p.adjust", "qvalue"), names(dt))

      DT::datatable(
        dt,
        rownames = FALSE,
        lazyRender = TRUE,
        style = "auto",
        class = "table table-hover table-sm"
      ) |>
        DT::formatRound(round_cols, digits = 3) |>
        DT::formatSignif(p_cols, digits = 3)
    })

    # Dotplot
    dplot <- reactive({
      validate(need(isTRUE(input$n >= 1), "Number of terms must be >= 1."))
      selected <- selected_result(input$geneset)
      enrichplot::dotplot(selected, showCategory = input$n) +
        ggplot2::ggtitle(plot_title(input$geneset))
    })
    output$dotplot <- renderPlot(dplot())

    # Enrichment map
    eplot <- reactive({
      validate(
        need(isTRUE(input$nodes >= 1), "Number of terms must be >= 1."),
        need(
          isTRUE(input$similarity >= 0 && input$similarity <= 1),
          "Similarity threshold must be in [0, 1]."
        )
      )
      selected_result(input$geneset2)
      res <- termsim()[[input$geneset2]]
      validate(need(
        !is.null(res),
        "At least two enriched terms are needed for an enrichment map."
      ))
      enrichplot::emapplot(
        res,
        showCategory = input$nodes,
        min_edge = input$similarity
      ) +
        ggplot2::ggtitle(plot_title(input$geneset2))
    })
    output$emmap <- renderPlot(eplot())

    output$download <- downloadHandler(
      filename = function() {
        d <- data()
        paste0(
          "GO-overrep_", safe_name(d$id), "_", d$ontology, "_",
          format(Sys.Date(), "%Y-%m-%d"), ".zip"
        )
      },
      content = function(file) {
        d <- data()
        write_zip(file, function(dir) {
          paths <- character()
          for (g in c("up", "down")) {
            res <- d[[g]]
            out <- if (is.null(res) || nrow(as.data.frame(res)) == 0) {
              data.frame(note = paste0(
                "No enriched GO terms for ", tolower(gene_set_label[[g]]),
                " genes (", d[[paste0("n_", g)]], " genes at the cutoff)."
              ))
            } else {
              as.data.frame(res)
            }
            path <- file.path(
              dir,
              paste0(safe_name(d$id), "_", d$ontology, "_", g, "-regulated.tsv")
            )
            data.table::fwrite(out, path, sep = "\t")
            paths <- c(paths, path)
          }
          paths
        })
      },
      contentType = "application/zip"
    )
  })
}
