#!/usr/bin/env Rscript

# Bundle true per-cell GeneScoreMatrix and PeakMatrix values for selected
# features. Each input is a plain-text file with one RAPDB ID or peak interval
# per line. Pass "-" to skip either matrix.
# Usage: Rscript data-raw/build_scatac_selected_cells.R PROJECT.rds GENES.txt PEAKS.txt

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript data-raw/build_scatac_selected_cells.R PROJECT.rds GENES.txt PEAKS.txt")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
project_path <- normalizePath(args[[1]], mustWork = TRUE)
gene_list_path <- if (identical(args[[2]], "-")) "-" else
  normalizePath(args[[2]], mustWork = TRUE)
peak_list_path <- if (identical(args[[3]], "-")) "-" else
  normalizePath(args[[3]], mustWork = TRUE)
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "matrices")

read_ids <- function(path) {
  if (identical(path, "-")) return(character())
  lines <- trimws(readLines(path, warn = FALSE))
  unique(lines[nzchar(lines) & !startsWith(lines, "#")])
}

suppressPackageStartupMessages(library(ArchR))
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject")) stop("Input is not an ArchRProject.")
cells <- readRDS(file.path(package_root, "inst", "extdata", "scatac", "cells.rds"))
stopifnot(identical(project$cellNames, cells$cell_id), !anyDuplicated(cells$cell_id))
setwd(dirname(project_path))
arrow_files <- getArrowFiles(project)
if (!all(file.exists(arrow_files))) stop("Missing Arrow files beside the project RDS.")

specs <- list(
  gene_scores = list(ids = read_ids(gene_list_path), source = "GeneScoreMatrix",
                     directory = "gene_score_cells", units = "NormCounts"),
  peak_counts = list(ids = read_ids(peak_list_path), source = "PeakMatrix",
                     directory = "peak_cells", units = "Counts")
)

for (key in names(specs)) {
  spec <- specs[[key]]
  if (!length(spec$ids)) next
  features <- readRDS(file.path(data_dir, paste0(key, "_features.rds")))
  catalog_ids <- if (identical(key, "gene_scores")) features$name else
    paste0(features$seqnames, ":", features$start, "-", features$end)
  feature_index <- match(spec$ids, catalog_ids)
  if (anyNA(feature_index)) {
    stop("Unknown ", key, " features: ",
         paste(spec$ids[is.na(feature_index)], collapse = ", "))
  }
  chromosomes <- as.character(features$seqnames[feature_index])
  values <- matrix(NA_real_, nrow = length(spec$ids), ncol = nrow(cells))
  for (arrow in arrow_files) {
    sample_name <- sub("\\.arrow$", "", basename(arrow))
    cell_index <- which(cells$sample == sample_name)
    if (!length(cell_index)) stop("No final-project cells for ", sample_name)
    for (chromosome in unique(chromosomes)) {
      cat("Extracting", key, "chromosome", chromosome, "from",
          basename(arrow), "for", length(cell_index), "cells\n")
      se <- getMatrixFromArrow(
        ArrowFile = arrow, useMatrix = spec$source,
        useSeqnames = chromosome, cellNames = cells$cell_id[cell_index],
        verbose = FALSE,
        logFile = file.path(tempdir(), paste0("RiceAtlas-", key, "-",
                                              chromosome, "-", sample_name, ".log"))
      )
      source_rows <- if (identical(key, "gene_scores")) {
        as.character(SummarizedExperiment::rowData(se)$name)
      } else {
        ranges <- as.data.frame(SummarizedExperiment::rowRanges(se))
        paste0(ranges$seqnames, ":", ranges$start, "-", ranges$end)
      }
      target <- which(chromosomes == chromosome)
      source_targets <- if (identical(key, "gene_scores"))
        features$symbol[feature_index[target]] else spec$ids[target]
      row_index <- match(source_targets, source_rows)
      column_index <- match(cells$cell_id[cell_index], colnames(se))
      if (anyNA(row_index) || anyNA(column_index) || ncol(se) != length(cell_index)) {
        stop("Feature or cell order mismatch in ", basename(arrow), " ", chromosome)
      }
      values[target, cell_index] <- as.matrix(
        SummarizedExperiment::assay(se)[row_index, column_index, drop = FALSE]
      )
      rm(se)
    }
    gc(verbose = FALSE)
  }
  if (anyNA(values) || any(!is.finite(values))) {
    stop("Missing or non-finite values in ", key)
  }
  summary <- readRDS(file.path(data_dir, paste0(key, "_by_celltype.rds")))
  for (i in seq_along(spec$ids)) {
    means <- vapply(colnames(summary$values), function(group)
      mean(values[i, cells$cell_type == group]), numeric(1))
    difference <- max(abs(means - as.numeric(summary$values[feature_index[[i]], ])))
    if (difference > 1e-5) {
      stop("Per-cell and group means differ for ", spec$ids[[i]], ": ", difference)
    }
  }
  output_dir <- file.path(data_dir, spec$directory)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file_names <- sprintf("feature_%05d.rds", seq_along(spec$ids))
  for (i in seq_along(spec$ids)) {
    target <- file.path(output_dir, file_names[[i]])
    temporary <- tempfile("feature-", tmpdir = output_dir)
    saveRDS(as.numeric(values[i, ]), temporary, compress = "gzip")
    if (!file.rename(temporary, target)) stop("Could not write ", target)
  }
  manifest <- list(
    data_version = 1L,
    source_object = basename(project_path),
    source_md5 = unname(tools::md5sum(project_path)),
    matrix = spec$source,
    units = spec$units,
    n_cells = nrow(cells),
    features = spec$ids,
    files = file_names,
    cell_ids_md5 = unname(tools::md5sum(file.path(package_root, "inst", "extdata", "scatac", "cells.rds")))
  )
  temporary <- tempfile("manifest-", tmpdir = output_dir)
  saveRDS(manifest, temporary)
  if (!file.rename(temporary, file.path(output_dir, "manifest.rds"))) {
    stop("Could not write ", output_dir, " manifest.")
  }
  cat("Done:", length(spec$ids), key, "features x", nrow(cells), "cells\n")
}
