#!/usr/bin/env Rscript

# Extract the annotated ATAC cell map without bundling the ArchR project.
# Usage: Rscript data-raw/build_scatac_data.R ARCHR_PROJECT.rds Colors.RData

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript data-raw/build_scatac_data.R ARCHR_PROJECT.rds Colors.RData")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
data_dir <- file.path(package_root, "inst", "extdata", "scatac")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ArchR))
project_path <- normalizePath(args[[1]], mustWork = TRUE)
colors_path <- normalizePath(args[[2]], mustWork = TRUE)
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject")) stop("Input is not an ArchRProject.")

metadata <- project@cellColData
needed <- c("Celltype", "TissuesSub", "Sample")
if (!all(needed %in% colnames(metadata))) {
  stop("Missing ATAC metadata: ", paste(setdiff(needed, colnames(metadata)), collapse = ", "))
}
if (!"TSNE_withBatchEffect" %in% names(project@embeddings)) {
  stop("ArchR project has no TSNE_withBatchEffect embedding.")
}
embedding <- project@embeddings[["TSNE_withBatchEffect"]][["df"]]
cell_ids <- project$cellNames
if (!identical(rownames(metadata), cell_ids) ||
    !identical(rownames(embedding), cell_ids) || ncol(embedding) < 2L) {
  stop("ATAC embedding and metadata do not align with project cell names.")
}

cells <- data.frame(
  cell_id = cell_ids,
  tsne_1 = as.numeric(embedding[[1]]),
  tsne_2 = as.numeric(embedding[[2]]),
  cell_type = as.character(metadata$Celltype),
  tissue = as.character(metadata$TissuesSub),
  sample = as.character(metadata$Sample),
  stringsAsFactors = FALSE
)
if (anyNA(cells) || !all(is.finite(cells$tsne_1)) ||
    !all(is.finite(cells$tsne_2))) {
  stop("ATAC cell map contains missing or non-finite values.")
}

color_env <- new.env(parent = emptyenv())
load(colors_path, envir = color_env)
if (!exists("ATAC_celltype_color", color_env, inherits = FALSE) ||
    !exists("tissue_color", color_env, inherits = FALSE)) {
  stop("Colors.RData must contain ATAC_celltype_color and tissue_color.")
}
cell_types <- sort(unique(cells$cell_type))
tissues <- sort(unique(cells$tissue))
celltype_colors <- color_env$ATAC_celltype_color[cell_types]
tissue_colors <- color_env$tissue_color[tissues]
if (anyNA(celltype_colors) || anyNA(tissue_colors) ||
    !all(grepl("^#[[:xdigit:]]{6}$", c(celltype_colors, tissue_colors)))) {
  stop("ATAC cell types or tissues are missing valid colors.")
}

manifest <- list(
  data_version = 1L,
  source_object = basename(project_path),
  source_md5 = unname(tools::md5sum(project_path)),
  color_source = basename(colors_path),
  color_source_md5 = unname(tools::md5sum(colors_path)),
  reduction = "TSNE_withBatchEffect",
  cell_type_field = "Celltype",
  tissue_field = "TissuesSub",
  n_cells = nrow(cells),
  n_cell_types = length(cell_types),
  n_tissues = length(tissues)
)
saveRDS(cells, file.path(data_dir, "cells.rds"), compress = "gzip")
saveRDS(celltype_colors, file.path(data_dir, "celltype_colors.rds"))
saveRDS(tissue_colors, file.path(data_dir, "tissue_colors.rds"))
saveRDS(manifest, file.path(data_dir, "manifest.rds"))
cat("Done:", manifest$n_cells, "cells,", manifest$n_cell_types,
    "cell types,", manifest$n_tissues, "tissues;",
    round(sum(file.info(list.files(data_dir, full.names = TRUE))$size) / 1024^2, 1),
    "MiB of app data\n")
