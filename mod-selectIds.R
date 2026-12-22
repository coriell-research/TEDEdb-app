## Select IDs to be used in meta-analysis steps
##
##
## ----------------------------------------------------------------------------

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
      tedb_card_header(icon("table"), "Selected contrasts"),
      DT::dataTableOutput(NS(id, "table"))
    )
  )
}

selectIdServer <- function(id, se, choices) {
  moduleServer(id, function(input, output, session) {
    filter_cols <- c(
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

    lapply(filter_cols, function(col) {
      updateSelectizeInput(
        session,
        col,
        choices = choices[[col]],
        server = TRUE
      )
    })

    extra_cols <- setdiff(names(choices), filter_cols)
    updateSelectizeInput(
      session,
      "additional_vars",
      choices = extra_cols,
      server = TRUE
    )

    output$dynamic_filters_ui <- renderUI({
      req(input$additional_vars)

      dynamic_inputs <- lapply(input$additional_vars, function(col_name) {
        clean_label <- tools::toTitleCase(gsub("_", " ", col_name))

        selectizeInput(
          inputId = session$ns(col_name),
          label = clean_label,
          choices = choices[[col_name]],
          multiple = TRUE,
          options = list(placeholder = paste("Select", clean_label))
        )
      })

      do.call(tagList, dynamic_inputs)
    })

    filtered_se <- reactive({
      filtered <- se

      all_active_filters <- c(filter_cols, input$additional_vars)

      for (col_name in all_active_filters) {
        selected_values <- input[[col_name]]

        if (!is.null(selected_values) && length(selected_values) > 0) {
          filtered <- filtered[,
            filtered[[col_name]] %in% selected_values,
            drop = FALSE
          ]
        }
      }

      return(filtered)
    })

    selected_df <- reactive({
      se_obj <- filtered_se()
      if (ncol(se_obj) > 0) {
        as.data.frame(SummarizedExperiment::colData(se_obj))
      } else {
        data.frame()
      }
    })

    output$table <- DT::renderDataTable(
      {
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

        df <- selected_df()[, keep_cols, drop = FALSE]

        req(nrow(df) > 0)

        # Convert the experiment column into clickable HTML links
        df$experiment <- paste0(
          '<a href="https://data.coriell.org/TEDEdb/bioprojects/',
          df$experiment,
          '" target="_blank">',
          df$experiment,
          '</a>'
        )

        DT::datatable(
          df,
          rownames = FALSE,
          escape = FALSE,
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
          class = "table table-hover table-sm",
          filter = "top"
        )
      },
      server = TRUE
    )

    output$download <- downloadHandler(
      filename = function() {
        paste0("selected-data_", format(Sys.time(), "%Y-%m-%d"), ".zip")
      },
      content = function(file) {
        df_to_save <- selected_df()
        tmp <- tempdir()
        data.table::fwrite(df_to_save, file.path(tmp, "data.tsv"), sep = "\t")
        zip(zipfile = file, files = file.path(tmp, "data.tsv"), flags = "-j")
      },
      contentType = "application/zip"
    )

    return(reactive(colnames(filtered_se())))
  })
}
