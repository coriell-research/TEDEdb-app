#!/usr/bin/env Rscript
# Convert the legacy HDF5-backed appdata (data/se_hdf5) into the in-memory
# format used by the app (data/se.qs2).
#
# The legacy builder imputed logFC = 0, z = 0 and P.Value = 1 for features that
# were not tested in a contrast. The untested cells are exactly the cells where
# adj.P.Val (and AveExpr / SE) is NA, so the original missingness can be restored
# losslessly. AveExpr is constant within a BioProject, so it is stored once per
# BioProject in metadata(se)$AveExpr_bp instead of once per contrast.
#
# The builder in coriell-research/TEDEdb (scripts/05_create-appdata.R) writes the
# same object directly; this script only exists to migrate existing appdata.
#
# Usage: Rscript scripts/convert-appdata.R [data_dir]
# ----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(HDF5Array)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args)) args[[1]] else "data"
h5_dir <- file.path(data_dir, "se_hdf5")
stopifnot("legacy se_hdf5 directory not found" = dir.exists(h5_dir))

message("Loading HDF5-backed SummarizedExperiment...")
h5 <- loadHDF5SummarizedExperiment(h5_dir)

realize <- function(name) {
  m <- as.matrix(assay(h5, name, withDimnames = TRUE))
  storage.mode(m) <- "double"
  m
}

message("Realizing assays...")
adj <- realize("adj.P.Val")
untested <- is.na(adj)

keep_assays <- c("logFC", "z", "P.Value", "adj.P.Val", "SE")
assays <- setNames(vector("list", length(keep_assays)), keep_assays)
for (a in keep_assays) {
  m <- if (a == "adj.P.Val") adj else realize(a)
  if (a %in% c("logFC", "z", "P.Value")) m[untested] <- NA_real_
  stopifnot(identical(is.na(m), untested))
  assays[[a]] <- m
}

message("Collapsing AveExpr to one column per BioProject...")
ave <- realize("AveExpr")
bp <- colData(h5)$experiment
first_col <- match(unique(bp), bp)
ave_bp <- ave[, first_col, drop = FALSE]
colnames(ave_bp) <- unique(bp)
# Verify that AveExpr really is constant within each BioProject
recon <- ave_bp[, match(bp, colnames(ave_bp)), drop = FALSE]
stopifnot(
  "AveExpr is not constant within BioProject" =
    isTRUE(all.equal(unname(recon), unname(ave), check.attributes = FALSE))
)
rm(ave, recon)

se <- SummarizedExperiment(
  assays = assays,
  rowData = rowData(h5),
  colData = colData(h5)
)
metadata(se) <- list(
  AveExpr_bp = ave_bp,
  build = list(
    date = Sys.Date(),
    source = "converted from legacy se_hdf5 by scripts/convert-appdata.R",
    gencode = "v26",
    session = utils::sessionInfo()
  )
)

# Sanity checks ------------------------------------------------------------
stopifnot(identical(dim(se), dim(h5)), identical(dimnames(se), dimnames(h5)))
set.seed(1)
for (j in sample(ncol(se), 50)) {
  p <- assay(se, "P.Value")[, j]
  q <- assay(se, "adj.P.Val")[, j]
  ok <- !is.na(p)
  stopifnot(isTRUE(all.equal(q[ok], p.adjust(p[ok], "BH"))))
}

out <- file.path(data_dir, "se.qs2")
message("Writing ", out, " ...")
qs2::qs_save(se, out, nthreads = 4)

# Pathways: keep only the collections offered in the GSEA module ------------
pw_file <- file.path(data_dir, "pathways.rds")
if (file.exists(pw_file)) {
  pw <- readRDS(pw_file)
  offered <- c("h", "c2", "c5", "c6", "c7")
  if (!all(names(pw) %in% offered)) {
    stopifnot(all(offered %in% names(pw)))
    message("Trimming pathways.rds to: ", paste(offered, collapse = ", "))
    saveRDS(pw[offered], pw_file)
  }
}

message("Done. ", format(file.size(out) / 1024^2, digits = 4), " MB written.")
