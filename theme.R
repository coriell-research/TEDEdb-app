# Theme and shared UI helpers ---------------------------------------------

# Brand colors sampled from the Coriell Institute logo
tedb_colors <- list(
  navy = "#1F3051", # logo wordmark / helix
  orange = "#F2953A", # "For Medical Research" tagline
  steel = "#7E96AE", # helix gradient
  slate = "#5D6D89", # darker helix tone, used for secondary text
  border = "#E3E8EF",
  bg = "#F7F8FB",
  fg = "#1A2236",
  up = "#DC2626",
  down = "#2563EB",
  mixed = "#7C3AED"
)

tedb_theme <- bslib::bs_theme(
  version = 5,
  bg = tedb_colors$bg,
  fg = tedb_colors$fg,
  primary = tedb_colors$navy,
  secondary = tedb_colors$slate,
  info = tedb_colors$steel,
  success = "#16A34A",
  warning = "#D97706",
  danger = "#DC2626",
  # local = FALSE: the browser loads the fonts from Google Fonts, so the R
  # process never has to download them (works on servers without outbound
  # internet or with a cold sass cache; clients fall back to system fonts)
  base_font = bslib::font_google("Inter", wght = c(400, 500, 600, 700), local = FALSE),
  heading_font = bslib::font_google("Inter Tight", wght = c(500, 600, 700), local = FALSE),
  code_font = bslib::font_google("JetBrains Mono", local = FALSE),
  "font-size-base" = "0.925rem",
  "border-radius" = "0.6rem",
  "border-radius-sm" = "0.4rem",
  "border-radius-lg" = "0.8rem",
  "card-border-color" = tedb_colors$border,
  "card-cap-bg" = "#FFFFFF",
  "card-bg" = "#FFFFFF",
  "input-border-color" = "#C9D2DE",
  "navbar-padding-y" = "0.6rem",
  "headings-font-weight" = 600,
  "tedb-accent" = tedb_colors$orange,
  "tedb-steel" = tedb_colors$steel
) |>
  # Kept outside www/ so the SCSS source is not served publicly
  bslib::bs_add_rules(sass::sass_file("scss/tedb.scss"))

# Card header with a title on the left and an optional gear popover on the right
tedb_card_header <- function(title, ..., settings = NULL, settings_title = "Plot settings") {
  gear <- if (!is.null(settings)) {
    bslib::popover(
      tags$button(
        type = "button",
        class = "btn btn-sm btn-link text-secondary p-0 tedb-gear",
        title = settings_title,
        `aria-label` = settings_title,
        icon("gear")
      ),
      settings,
      title = settings_title,
      placement = "left"
    )
  }
  bslib::card_header(
    class = "d-flex justify-content-between align-items-center",
    tags$span(class = "tedb-card-title", title, ...),
    gear
  )
}

# Small labelled divider used to group sidebar controls
tedb_section <- function(label) {
  tags$div(class = "tedb-section", label)
}

# Full-width primary "run" button (same input semantics as actionButton)
tedb_run_button <- function(inputId, label) {
  actionButton(
    inputId,
    label = label,
    icon = icon("play"),
    class = "btn-primary w-100"
  )
}

# Full-width secondary download button
tedb_download_button <- function(outputId, label = "Download") {
  downloadButton(
    outputId,
    label = label,
    class = "btn-outline-secondary w-100"
  )
}

# Segmented control for features (genes / TEs / both)
tedb_segmented <- function(inputId, label, choices, selected) {
  shinyWidgets::radioGroupButtons(
    inputId,
    label = label,
    choices = choices,
    selected = selected,
    size = "sm",
    justified = TRUE,
    status = "outline-primary"
  )
}

# Shared plotly styling
tedb_plotly_layout <- function(p) {
  axis_style <- list(
    gridcolor = tedb_colors$border,
    zerolinecolor = "#C9D2DE",
    linecolor = "#C9D2DE"
  )
  p |>
    plotly::layout(
      font = list(family = "Inter, system-ui, sans-serif", color = tedb_colors$fg),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor = "rgba(0,0,0,0)",
      xaxis = axis_style,
      yaxis = axis_style,
      hoverlabel = list(font = list(family = "Inter, system-ui, sans-serif"))
    ) |>
    plotly::config(displaylogo = FALSE)
}

# Table defaults: let wide tables scroll horizontally inside their cards.
# Note: a module that passes its own `options = list(...)` to DT::datatable()
# replaces these defaults entirely (they are not merged), so such modules must
# include scrollX = TRUE themselves.
options(DT.options = list(scrollX = TRUE))
