## TEDEdb-app

This repository contains the code for the "Transposable Element Differential Expression Database" 
Shiny application. The app is organized into modules for each page. A 'data' directory containing 
the resources needed to run the app is located in the [appdata](https://data.coriell.org/TEDEdb/appdata/) directory of the database FTP server. The DESCRIPTION file lists required dependencies. 

### Data layout

The app expects a `data/` directory (not tracked in git) next to `app.R`:

| File | Description |
|------|-------------|
| `data/se.qs2` | A `SummarizedExperiment` (features x contrasts) of DE results, built by `scripts/05_create-appdata.R` in [coriell-research/TEDEdb](https://github.com/coriell-research/TEDEdb) and saved with `qs2::qs_save()`. Assays are plain in-memory double matrices: `logFC`, `z`, `P.Value`, `adj.P.Val` and `SE`. Features that were not tested in a contrast are `NA` in every assay (they are not imputed). Average expression is constant within a BioProject, so it is stored once per BioProject in `S4Vectors::metadata(se)$AveExpr_bp` (features x BioProjects). The MSigDB gene sets for GSEA are stored in `S4Vectors::metadata(se)$gene_sets`: a named list of the collections the app offers (`h`, `c2`, `c5`, `c6`, `c7`), each a named list of gene symbols restricted to the database's genes. They are built with `msigdbr`, and the MSigDB release is recorded in `metadata(se)$build$gene_sets`. `rowData` has `feature_type` (`"Gene"`/`"TE"`), `gene_id` (Ensembl ID with version, `NA` for TEs) and the TE `class`/`family`/`subfamily`. `colData` holds the contrast metadata used by the filters. |
| `data/go_annotation.rds` | GO term-to-gene table used by the over-representation tab. You do not need to download it: the app builds it from `org.Hs.eg.db`/`GO.db` and caches it here on first start. That first start is slower. If `data/` is not writable, the table cannot be cached and is rebuilt on every start. |

### Memory requirements

`se.qs2` loads fully into memory. Each R process that runs the app uses about **2 GB RSS** once the data is loaded, so size each Shiny Server / Posit Connect worker for that. Each additional worker process needs its own ~2 GB.

### Fonts

The theme uses Google Fonts (Inter, Inter Tight, JetBrains Mono) with `local = FALSE`. The visitor's browser loads the fonts directly from Google, so the R server needs no outbound internet. Browsers that cannot reach Google Fonts fall back to system fonts.
