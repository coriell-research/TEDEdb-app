## TEDEdb-app

This repository contains the code for the "Transposable Element Differential Expression Database" 
Shiny application. The app is organized into modules for each page. A 'data' directory containing 
the resources needed to run the app is located in the [appdata](https://data.coriell.org/TEDEdb/appdata/) directory of the database FTP server. The DESCRIPTION file lists required dependencies. 

### Data layout

The app expects a `data/` directory (not tracked in git) next to `app.R`:

| File | Description |
|------|-------------|
| `data/se.qs2` | A `SummarizedExperiment` (features x contrasts) of DE results, saved with `qs2::qs_save()`. Assays are plain in-memory double matrices: `logFC`, `z`, `P.Value`, `adj.P.Val` and `SE`. Features that were not tested in a contrast are `NA` in every assay (they are not imputed). Average expression is constant within a BioProject, so it is stored once per BioProject in `S4Vectors::metadata(se)$AveExpr_bp` (features x BioProjects). `rowData` has `feature_type` (`"Gene"`/`"TE"`), `gene_id` (Ensembl ID with version, `NA` for TEs) and the TE `class`/`family`/`subfamily`. `colData` holds the contrast metadata used by the filters. |
| `data/pathways.rds` | MSigDB gene sets for GSEA, a named list of collections trimmed to the ones the app offers: `h`, `c2`, `c5`, `c6`, `c7`. |
| `data/go_annotation.rds` | GO term-to-gene table used by the over-representation tab. You do not need to download it: the app builds it from `org.Hs.eg.db`/`GO.db` and caches it here on first start. That first start is slower. If `data/` is not writable, the table cannot be cached and is rebuilt on every start. |

### Migrating legacy appdata

Older appdata releases shipped an HDF5-backed `data/se_hdf5/` directory. In those releases untested features were imputed (logFC = 0, z = 0, P.Value = 1), and `AveExpr` was stored once per contrast. To convert one into the current format, run this from the app directory:

```bash
Rscript scripts/convert-appdata.R data
```

The script needs `HDF5Array`, which is listed under `Suggests`. The app itself does not need it. The script restores the original missingness, collapses `AveExpr` to one column per BioProject, checks the result, and writes `data/se.qs2`. If `data/pathways.rds` holds more collections than the app offers, the script also trims it. Once `data/se.qs2` exists, you can delete `data/se_hdf5/`. The app no longer uses `data/pathway_dt.tsv.gz` either.

### Memory requirements

`se.qs2` loads fully into memory. Each R process that runs the app uses about **2 GB RSS** once the data is loaded, so size each Shiny Server / Posit Connect worker for that. Each additional worker process needs its own ~2 GB.

### Fonts

The theme uses Google Fonts (Inter, Inter Tight, JetBrains Mono) with `local = FALSE`. The visitor's browser loads the fonts directly from Google, so the R server needs no outbound internet. Browsers that cannot reach Google Fonts fall back to system fonts.
