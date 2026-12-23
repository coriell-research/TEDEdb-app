## Perform P-value combination and meta-analysis
##
## P-values of the selected contrasts are combined per feature with a metapod
## parallel* combiner (untested features are NA and simply do not contribute).
## A fixed-effect inverse-variance meta-logFC/z/p is computed alongside.
## ----------------------------------------------------------------------------

# Benjamini-Hochberg on natural-log p-values. Returns log q-values so that very
# small p-values that underflow on the linear scale keep their ordering.
bh_log <- function(lp) {
  out <- rep(NA_real_, length(lp))
  ok <- which(!is.na(lp))
  n <- length(ok)
  if (!n) return(out)
  o <- order(lp[ok], decreasing = TRUE)
  q <- cummin(lp[ok][o] + log(n) - log(n:1))
  out[ok[o]] <- pmin(q, 0)
  out
}

META_METHODS <- c(
  Berger = "parallelBerger",
  Fisher = "parallelFisher",
  HolmMin = "parallelHolmMin",
  Pearson = "parallelPearson",
  Simes = "parallelSimes",
  Stouffer = "parallelStouffer",
  Wilkinson = "parallelWilkinson"
)

# Volcano y choices and the log10 column that is plotted for each, so that
# p-values that underflow to 0 are still shown
META_Y_LOG10 <- c(
  Meta.Pval = "Meta.log10P",
  Rep.Pval = "Rep.log10P",
  Combined.Pval = "Combined.log10P",
  Combined.FDR = "Combined.log10FDR"
)

metaUI <- function(id) {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Meta-analysis settings",
      width = 320,
      open = "desktop",
      shinyWidgets::pickerInput(
        NS(id, "method"),
        label = "Combination Method",
        choices = names(META_METHODS),
        selected = "Wilkinson"
      ),
      bslib::input_switch(
        NS(id, "logp"),
        "Log Transform P-Values?",
        value = TRUE
      ),
      tedb_section("Holm / Wilkinson"),
      numericInput(
        NS(id, "min_n"),
        label = "Min N (Holm, Wilkinson)",
        value = 1,
        min = 1,
        max = Inf,
        step = 1
      ),
      numericInput(
        NS(id, "min_prop"),
        label = "Min Prop. (Holm, Wilkinson)",
        value = 0.5,
        min = 0.01,
        max = 1,
        step = 0.1
      ),
      tags$div(
        class = "tedb-actions",
        tedb_run_button(NS(id, "run"), "Run Meta-Analysis"),
        tedb_download_button(NS(id, "download"))
      ),
      tags$p(
        class = "small text-muted mt-2 mb-0",
        icon("triangle-exclamation"),
        "Combined p-values assume the contrasts are independent. Many contrasts",
        "share control samples within an experiment, so Fisher, Stouffer and",
        "Pearson in particular can be anti-conservative. Untested features do",
        "not contribute to a feature's combined p-value."
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(
        icon("object-group"),
        "Meta-volcano",
        settings_title = "Meta-Volcano parameters",
        settings = tagList(
          selectInput(
            NS(id, "x"),
            label = "x",
            choices = c(
              "Meta.logFC",
              "Rep.logFC",
              "Median.logFC",
              "Mean.logFC",
              "Min.logFC",
              "Max.logFC"
            ),
            selected = "Meta.logFC"
          ),
          selectInput(
            NS(id, "y"),
            label = "y",
            choices = names(META_Y_LOG10),
            selected = "Meta.Pval"
          )
        )
      ),
      plotly::plotlyOutput(NS(id, "metavolcano")),
      bslib::card_footer(
        class = "small text-muted",
        textOutput(NS(id, "volcano_caption"), inline = TRUE)
      )
    ),
    bslib::card(
      full_screen = TRUE,
      tedb_card_header(icon("table"), "Combined results"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

metaServer <- function(id, se, keep) {
  moduleServer(id, function(input, output, session) {
    src <- session$ns("metavolcano")
    direction_colors <- c(
      up = tedb_colors$up,
      down = tedb_colors$down,
      mixed = tedb_colors$mixed,
      none = "#9CA3AF"
    )

    # Returns list(res = data.table, removed = number of features dropped,
    # method = combination method used)
    results <- reactive({
      ids <- keep()
      validate(
        need(length(ids) >= 2, "Select at least 2 contrasts to combine."),
        need(input$method %in% names(META_METHODS), "Select a combination method."),
        need(
          is.numeric(input$min_n) && is.finite(input$min_n) && input$min_n >= 1,
          "Min N must be a number >= 1."
        ),
        need(
          is.numeric(input$min_prop) && is.finite(input$min_prop) &&
            input$min_prop > 0 && input$min_prop <= 1,
          "Min Prop. must be a number in (0, 1]."
        )
      )
      log_p <- isTRUE(input$logp)
      method <- input$method

      run_with_alert(
        {
          # In-memory sub-SE with only the assays meta_de needs. Untested
          # features stay NA so metapod ignores them.
          sub <- se[, ids]
          SummarizedExperiment::assays(sub) <-
            SummarizedExperiment::assays(sub)[c("logFC", "P.Value", "SE")]
          pval <- "P.Value"
          if (log_p) {
            p <- SummarizedExperiment::assay(sub, "P.Value")
            SummarizedExperiment::assay(sub, "logp") <-
              log(pmax(p, .Machine$double.xmin))
            pval <- "logp"
          }

          args <- list(
            sub,
            getExportedValue("metapod", META_METHODS[[method]]),
            pval = pval,
            lfc = "logFC",
            se = "SE",
            impute_missing = FALSE,
            log.p = log_p
          )
          if (method %in% c("HolmMin", "Wilkinson")) {
            args$min.n <- input$min_n
            args$min.prop <- input$min_prop
          }
          res <- do.call(coriell::meta_de, args)

          # metapod's log.p path for Pearson returns -Inf when all p-values of
          # a feature are tiny (precision loss in log(1 - p)); the linear-scale
          # combiner is exact there, so recompute those features on that scale
          if (log_p && method == "Pearson") {
            bad <- which(is.infinite(res$Combined.Pval))
            if (length(bad)) {
              p_bad <- SummarizedExperiment::assay(sub, "P.Value")[bad, , drop = FALSE]
              lin <- metapod::parallelPearson(asplit(p_bad, 2))$p.value
              res[bad, Combined.Pval := log(lin)]
            }
          }

          # Keep log10 p-values so that tiny p-values do not underflow to 0
          if (log_p) {
            res[, `:=`(
              Combined.log10P = Combined.Pval / log(10),
              Rep.log10P = Rep.Pval / log(10)
            )]
            res[, `:=`(
              Combined.Pval = exp(Combined.Pval),
              Rep.Pval = exp(Rep.Pval)
            )]
          } else {
            res[, `:=`(
              Combined.log10P = log10(Combined.Pval),
              Rep.log10P = log10(Rep.Pval)
            )]
          }
          res[, Meta.log10P := (pnorm(-abs(Meta.z), log.p = TRUE) + log(2)) / log(10)]

          # Drop features whose p-values could not be combined
          before <- nrow(res)
          res <- res[!is.na(Combined.log10P)]
          removed <- before - nrow(res)

          res[, Combined.log10FDR := bh_log(Combined.log10P * log(10)) / log(10)]
          res[, Combined.FDR := 10^Combined.log10FDR]
          data.table::setorder(res, Combined.log10P)
          data.table::setcolorder(
            res,
            c("Feature", "Direction", "Combined.Pval", "Combined.FDR")
          )

          list(res = res, removed = removed, method = method)
        },
        title = "Processing Meta-Analysis",
        text = "Please wait...\nPlots may take additional time to render"
      )
    }) |>
      bindCache(keep(), input$method, input$logp, input$min_n, input$min_prop) |>
      bindEvent(input$run)

    data <- reactive(results()$res)

    observeEvent(results(), {
      n <- results()$removed
      if (n > 0) {
        showNotification(
          paste(
            "Removed", n,
            "features whose P-values could not be combined (e.g. untested in",
            "all selected contrasts)"
          ),
          type = "message",
          duration = 10,
          closeButton = TRUE
        )
      }
    })

    volcano_data <- reactive({
      req(input$x, input$y %in% names(META_Y_LOG10))
      df <- data()
      x <- df[[input$x]]
      y <- -df[[META_Y_LOG10[[input$y]]]]
      ok <- is.finite(x) & is.finite(y)
      list(
        df = data.table::data.table(
          Feature = df$Feature[ok],
          Direction = factor(df$Direction[ok], levels = names(direction_colors)),
          x = x[ok],
          y = y[ok]
        ),
        dropped = sum(!ok)
      )
    })

    output$volcano_caption <- renderText({
      v <- volcano_data()
      paste0(
        format(nrow(v$df), big.mark = ","), " features plotted",
        if (v$dropped > 0) {
          paste0(
            "; ", format(v$dropped, big.mark = ","),
            " omitted because ", input$x, " or ", input$y, " is missing or non-finite"
          )
        },
        "."
      )
    })

    output$metavolcano <- plotly::renderPlotly({
      v <- volcano_data()
      validate(need(nrow(v$df) > 0, "No features with finite values to plot."))
      plotly::plot_ly(
        data = v$df,
        source = src,
        x = ~x,
        y = ~y,
        color = ~Direction,
        colors = direction_colors,
        text = ~ paste("Feature:", Feature),
        customdata = ~Feature,
        hovertemplate = paste0(
          "%{text}<br>", input$x, ": %{x:.3f}<br>-log10(", input$y,
          "): %{y:.2f}<extra>%{fullData.name}</extra>"
        ),
        type = "scatter",
        mode = "markers"
      ) |>
        plotly::layout(
          title = "Meta-Volcano",
          xaxis = list(title = input$x),
          yaxis = list(title = paste0("-log10(", input$y, ")")),
          dragmode = "lasso"
        ) |>
        tedb_plotly_layout() |>
        plotly::event_register("plotly_selected") |>
        plotly::toWebGL()
    })

    output$table <- DT::renderDataTable({
      df <- data()
      sel <- plotly_selected_ids(src)
      if (!is.null(sel)) df <- df[Feature %chin% sel]

      p_cols <- c("Combined.Pval", "Combined.FDR", "Rep.Pval", "Meta.Pval")
      num_cols <- c(
        "Rep.logFC", "Median.logFC", "Mean.logFC", "Min.logFC", "Max.logFC",
        "Meta.logFC", "Meta.z", "Combined.log10P", "Combined.log10FDR",
        "Rep.log10P", "Meta.log10P"
      )

      DT::datatable(
        df,
        rownames = FALSE,
        style = "auto",
        class = "table table-hover table-sm",
        options = list(deferRender = TRUE)
      ) |>
        DT::formatSignif(intersect(p_cols, names(df)), 3) |>
        DT::formatRound(intersect(num_cols, names(df)), 2)
    })

    output$download <- downloadHandler(
      filename = function() {
        method <- tryCatch(results()$method, error = \(e) input$method)
        paste0(
          "meta-combine_", safe_name(method), "_",
          format(Sys.time(), "%Y-%m-%d"), ".zip"
        )
      },
      content = function(file) {
        r <- results()
        res <- r$res
        method <- r$method
        write_zip(file, \(dir) {
          f <- file.path(dir, paste0("meta-combine_", safe_name(method), ".tsv"))
          data.table::fwrite(res, f, sep = "\t")
          f
        })
      },
      contentType = "application/zip"
    )
  })
}
