#!/usr/bin/env Rscript

# Extract compact group means from the three ATAC matrices in the final
# ArchRProject. ArchR and the Arrow files are needed only to rebuild data.
# Usage: Rscript data-raw/build_scatac_matrix_summaries.R ARCHR_PROJECT.rds GENE_ID_MAP.rds

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript data-raw/build_scatac_matrix_summaries.R ARCHR_PROJECT.rds GENE_ID_MAP.rds")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
project_path <- normalizePath(args[[1]], mustWork = TRUE)
map_path <- normalizePath(args[[2]], mustWork = TRUE)
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "matrices")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ArchR))
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject")) stop("Input is not an ArchRProject.")
cells <- readRDS(file.path(package_root, "inst", "extdata", "scatac", "cells.rds"))
gene_map <- readRDS(map_path)
if (!all(c("gene_id", "symbol") %in% names(gene_map)) ||
    anyDuplicated(gene_map$symbol) || anyDuplicated(gene_map$gene_id)) {
  stop("Gene map must have unique symbol and gene_id columns.")
}
if (!setequal(project$cellNames, cells$cell_id)) {
  stop("Project cells do not match the bundled ATAC cell map.")
}

# The source project refers to Arrow files by basename. Resolve them from the
# directory containing the project so extraction does not depend on the
# caller's working directory.
setwd(dirname(project_path))
arrow_files <- getArrowFiles(project)
if (!all(file.exists(arrow_files))) {
  stop("Missing Arrow files: ", paste(arrow_files[!file.exists(arrow_files)], collapse = ", "))
}
required <- c("GeneScoreMatrix", "TF-MotifMatrix", "PeakMatrix")
available <- getAvailableMatrices(project)
if (!all(required %in% available)) {
  stop("Missing ATAC matrices: ", paste(setdiff(required, available), collapse = ", "))
}

specs <- list(
  gene_scores = list(source = "GeneScoreMatrix", units = "NormCounts"),
  motif_z = list(source = "TF-MotifMatrix", units = "DeviationZScore"),
  peak_counts = list(source = "PeakMatrix", units = "Counts")
)
groupings <- c(celltype = "Celltype", tissue = "TissuesSub")
feature_catalogs <- list()
outputs <- character()

write_rds <- function(value, path) {
  temporary <- tempfile("build-", tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(value, temporary, compress = "gzip")
  if (!file.rename(temporary, path)) stop("Could not write ", path)
}

for (key in names(specs)) {
  source <- specs[[key]]$source
  for (group_key in names(groupings)) {
    group_field <- groupings[[group_key]]
    cat("Extracting", source, "by", group_field, "\n")
    se <- getGroupSE(
      ArchRProj = project, useMatrix = source, groupBy = group_field,
      divideN = TRUE, scaleTo = NULL, threads = 1, verbose = FALSE,
      logFile = file.path(tempdir(), paste0("RiceAtlas-", key, "-", group_key, ".log"))
    )
    features <- as.data.frame(SummarizedExperiment::rowData(se))
    values <- as.matrix(SummarizedExperiment::assay(se))
    if (identical(key, "gene_scores")) {
      mapped <- match(features$name, gene_map$symbol)
      if (anyNA(mapped)) stop("Some GeneScoreMatrix symbols lack RAPDB IDs.")
      features$symbol <- features$name
      features$name <- gene_map$gene_id[mapped]
      if (anyDuplicated(features$name)) {
        stop("GeneScoreMatrix symbols do not map to unique RAPDB IDs.")
      }
    }
    if (identical(key, "motif_z")) {
      keep <- features$seqnames == "z"
      features <- features[keep, , drop = FALSE]
      values <- values[keep, , drop = FALSE]
    }
    if (nrow(values) != nrow(features) || anyNA(values) ||
        any(!is.finite(values))) {
      stop("Invalid summary values in ", source, " by ", group_field)
    }
    if (is.null(feature_catalogs[[key]])) {
      feature_catalogs[[key]] <- features
      write_rds(features, file.path(data_dir, paste0(key, "_features.rds")))
    } else if (!identical(feature_catalogs[[key]], features)) {
      stop("Feature order differs between groupings for ", source)
    }

    group_names <- colnames(se)
    n_cells <- as.integer(SummarizedExperiment::colData(se)$nCells)
    names(n_cells) <- group_names
    expected <- table(if (identical(group_key, "celltype")) cells$cell_type else cells$tissue)
    if (!setequal(group_names, names(expected)) ||
        !identical(unname(n_cells[names(expected)]), as.integer(expected))) {
      stop("Grouped cells do not match the ATAC cell map for ", group_field)
    }
    if (!identical(colnames(values), group_names)) {
      stop("Summary columns do not match group labels.")
    }
    out_name <- paste0(key, "_by_", group_key, ".rds")
    write_rds(list(values = values, n_cells = n_cells,
                   source_matrix = source, units = specs[[key]]$units,
                   group_field = group_field),
              file.path(data_dir, out_name))
    outputs <- c(outputs, out_name)
    cat("Wrote", out_name, "(", nrow(values), "features ×",
        ncol(values), "groups )\n")
    rm(se, features, values)
    gc(verbose = FALSE)
  }
}

manifest <- list(
  data_version = 2L,
  source_object = basename(project_path),
  source_md5 = unname(tools::md5sum(project_path)),
  gene_map = basename(map_path),
  gene_map_md5 = unname(tools::md5sum(map_path)),
  n_cells = nrow(cells),
  feature_counts = vapply(feature_catalogs, nrow, integer(1)),
  matrices = lapply(specs, function(x) x[c("source", "units")]),
  group_fields = groupings,
  files = outputs
)
write_rds(manifest, file.path(data_dir, "manifest.rds"))
cat("Done:", paste(names(manifest$feature_counts), manifest$feature_counts,
                    collapse = ", "), "\n")
