## Shared helpers used across modules
##
## The app data (data/se.qs2) is a SummarizedExperiment holding plain in-memory
## matrices: logFC, z, P.Value, adj.P.Val and SE. Features that were not tested
## in a contrast are NA in every assay. AveExpr is constant within a BioProject
## and is stored once per BioProject in metadata(se)$AveExpr_bp.
## ----------------------------------------------------------------------------

MISSING_LABEL <- "(missing)"

# colData columns that hold delimited lists of values. Filters on these match a
# contrast when any of its tokens is selected.
TOKEN_COLS <- c(
  targets = "\\s*[|+]\\s*",
  mechanism_of_action = "\\s*\\|\\s*",
  epigenetic_class = "\\s*\\|\\s*",
  epigenetic_class_fine = "\\s*\\|\\s*",
  clinical_phase = "\\s*\\|\\s*",
  outlier_flags = "\\s*,\\s*"
)

# Columns that are identifiers or free text and make poor filters
NON_FILTER_COLS <- c(
  "id", "contrast", "description", "comment", "public_comments",
  "cell_line_comment", "rrid", "catalog_number", "ccle_name"
)

# colData helpers ------------------------------------------------------------

# Return colData as a data.frame with empty strings / NA in character columns
# recoded to MISSING_LABEL so that they are selectable in filters.
prepare_coldata <- function(se) {
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  for (k in names(cd)) {
    if (is.character(cd[[k]])) {
      x <- trimws(cd[[k]])
      x[is.na(x) | x == ""] <- MISSING_LABEL
      cd[[k]] <- x
    }
  }
  cd
}

# Split a delimited column into a list of unique tokens per row
split_tokens <- function(x, pattern) {
  lapply(strsplit(x, pattern, perl = TRUE), \(t) unique(t[t != ""]))
}

# Sorted unique values offered in a filter. NA in numeric columns is offered as
# MISSING_LABEL; token columns offer their individual tokens.
filter_choices <- function(x, col) {
  if (col %in% names(TOKEN_COLS)) {
    vals <- unique(unlist(split_tokens(x, TOKEN_COLS[[col]]), use.names = FALSE))
  } else {
    vals <- unique(x)
  }
  has_na <- anyNA(vals)
  vals <- sort(vals[!is.na(vals)])
  vals <- as.character(vals)
  if (has_na) vals <- c(vals, MISSING_LABEL)
  # Keep the missing label at the end of the list
  c(setdiff(vals, MISSING_LABEL), intersect(MISSING_LABEL, vals))
}

# Logical vector: which rows of column `x` match any of the selected values
filter_match <- function(x, vals, col) {
  if (!length(vals)) return(rep(TRUE, length(x)))
  if (col %in% names(TOKEN_COLS)) {
    toks <- split_tokens(x, TOKEN_COLS[[col]])
    return(vapply(toks, \(t) any(t %in% vals), logical(1)))
  }
  hit <- as.character(x) %in% vals
  if (MISSING_LABEL %in% vals) hit <- hit | is.na(x)
  hit
}

# Assay helpers --------------------------------------------------------------

# Logical row index for the feature-type switch used by several modules
feature_rows <- function(se, features = c("gene", "TE", "both")) {
  features <- match.arg(features)
  ft <- SummarizedExperiment::rowData(se)$feature_type
  switch(
    features,
    gene = ft == "Gene",
    TE = ft == "TE",
    both = rep(TRUE, length(ft))
  )
}

# Plain matrix subset of one assay
assay_cols <- function(se, assay, rows = TRUE, cols = TRUE) {
  m <- SummarizedExperiment::assay(se, assay, withDimnames = TRUE)
  m[rows, cols, drop = FALSE]
}

# AveExpr for the given contrasts, expanded from the per-BioProject matrix
ave_expr <- function(se, rows = TRUE, cols) {
  ave_bp <- S4Vectors::metadata(se)$AveExpr_bp
  bp <- se$experiment[match(cols, colnames(se))]
  m <- ave_bp[rows, bp, drop = FALSE]
  colnames(m) <- cols
  m
}

# Features x contrasts matrix for PCA / UMAP.
#   dataset: "z", "lfc" or "p" (signed -log10 P-value)
#   complete: keep only features tested in every selected contrast; otherwise
#             untested cells are imputed as 0 (no change)
#   removeVar: proportion of the lowest-variance features to remove
# Returns list(m, n_total, n_complete)
dimred_matrix <- function(se, dataset, rows, cols, complete, removeVar) {
  m <- switch(
    dataset,
    z = assay_cols(se, "z", rows, cols),
    lfc = assay_cols(se, "logFC", rows, cols),
    p = {
      p <- assay_cols(se, "P.Value", rows, cols)
      lfc <- assay_cols(se, "logFC", rows, cols)
      -log10(pmax(p, .Machine$double.xmin)) * sign(lfc)
    },
    stop("Unknown dataset: ", dataset)
  )
  n_total <- nrow(m)
  untested <- matrixStats::rowAnyNAs(m)
  n_complete <- sum(!untested)

  if (isTRUE(complete)) {
    m <- m[!untested, , drop = FALSE]
  } else {
    m[is.na(m)] <- 0
  }

  # Always drop zero-variance features (they break scaling and add nothing)
  v <- matrixStats::rowVars(m, useNames = FALSE)
  ok <- is.finite(v) & v > 0
  m <- m[ok, , drop = FALSE]
  v <- v[ok]

  rv <- if (is.numeric(removeVar) && is.finite(removeVar)) removeVar else 0
  rv <- min(max(rv, 0), 0.99)
  if (rv > 0 && nrow(m) > 2) {
    n_keep <- max(2L, ceiling(nrow(m) * (1 - rv)))
    m <- m[head(order(v, decreasing = TRUE), n_keep), , drop = FALSE]
  }

  list(m = m, n_total = n_total, n_complete = n_complete)
}

# Benjamini-Hochberg adjustment that leaves NA untouched
bh_na <- function(p) {
  q <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  q[ok] <- stats::p.adjust(p[ok], "BH")
  q
}

# Computation helpers --------------------------------------------------------

# Evaluate `expr` behind a blocking modal. The modal is always closed, warnings
# are logged rather than treated as failures, and errors are shown to the user
# through validate().
run_with_alert <- function(expr, title, text = "Please wait...") {
  shinyWidgets::show_alert(
    title = title,
    text = text,
    closeOnClickOutside = FALSE,
    btn_labels = NA
  )
  on.exit(shinyWidgets::closeSweetAlert(), add = TRUE)
  tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        message("[", title, "] warning: ", conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      if (inherits(e, "shiny.silent.error")) stop(e)
      message("[", title, "] error: ", conditionMessage(e))
      validate(paste0(title, " failed: ", conditionMessage(e)))
    }
  )
}

# Download helpers -----------------------------------------------------------

# Write files into a private temporary directory and zip them into `file`.
# `writer` is a function(dir) that writes its files into `dir` and returns
# their paths.
write_zip <- function(file, writer) {
  d <- tempfile("tedb_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  paths <- writer(d)
  zip::zip(zipfile = file, files = paths, mode = "cherry-pick")
}

# Filename-safe version of a contrast id or label
safe_name <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}

# Plot helpers ---------------------------------------------------------------

# IDs (customdata) of points lasso-selected in a namespaced plotly source.
# Returns NULL when nothing is selected.
plotly_selected_ids <- function(source) {
  d <- plotly::event_data("plotly_selected", source = source)
  if (is.null(d) || !NROW(d) || is.null(d$customdata)) return(NULL)
  unique(as.character(d$customdata))
}
