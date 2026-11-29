#!/usr/bin/env Rscript

# Bundle true per-cell motif deviation z-scores for the ATAC feature t-SNE.
# Usage: Rscript data-raw/build_scatac_motif_cells.R ARCHR_PROJECT.rds

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript data-raw/build_scatac_motif_cells.R ARCHR_PROJECT.rds")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
project_path <- normalizePath(args[[1]], mustWork = TRUE)
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "matrices")
out_dir <- file.path(data_dir, "motif_cells")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(ArchR))
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject")) stop("Input is not an ArchRProject.")
cells <- readRDS(file.path(package_root, "inst", "extdata", "scatac", "cells.rds"))
features <- readRDS(file.path(data_dir, "motif_z_features.rds"))
stopifnot(identical(project$cellNames, cells$cell_id),
          !anyDuplicated(cells$cell_id), !anyDuplicated(features$name))

setwd(dirname(project_path))
arrow_files <- getArrowFiles(project)
if (!all(file.exists(arrow_files))) stop("Missing Arrow files beside the project RDS.")
values <- matrix(NA_real_, nrow = nrow(features), ncol = nrow(cells))
rownames(values) <- features$name
for (arrow in arrow_files) {
  sample_name <- sub("\\.arrow$", "", basename(arrow))
  index <- which(cells$sample == sample_name)
  if (!length(index)) stop("No final-project cells for ", sample_name)
  cat("Extracting motif z-scores from", basename(arrow), "for", length(index), "cells\n")
  se <- getMatrixFromArrow(
    ArrowFile = arrow, useMatrix = "TF-MotifMatrix", useSeqnames = "z",
    cellNames = cells$cell_id[index], verbose = FALSE,
    logFile = file.path(tempdir(), paste0("RiceAtlas-motif-", sample_name, ".log"))
  )
  row_index <- match(features$name, rownames(se))
  column_index <- match(cells$cell_id[index], colnames(se))
  if (anyNA(row_index) || anyNA(column_index) ||
      nrow(se) != nrow(features) || ncol(se) != length(index)) {
    stop("Motif or cell order does not match the bundled catalog in ", arrow)
  }
  values[, index] <- as.matrix(SummarizedExperiment::assay(se))[row_index, column_index]
  rm(se)
  gc(verbose = FALSE)
}
if (anyNA(values) || any(!is.finite(values))) stop("Motif matrix has missing or non-finite values.")

for (i in seq_len(nrow(values))) {
  target <- file.path(out_dir, sprintf("motif_%03d.rds", i))
  temporary <- tempfile("motif-", tmpdir = out_dir)
  saveRDS(as.numeric(values[i, ]), temporary, compress = "gzip")
  if (!file.rename(temporary, target)) stop("Could not write ", target)
}
manifest <- list(
  data_version = 1L,
  source_object = basename(project_path),
  source_md5 = unname(tools::md5sum(project_path)),
  matrix = "TF-MotifMatrix",
  units = "DeviationZScore",
  n_cells = nrow(cells),
  features = features$name,
  cell_ids_md5 = unname(tools::md5sum(file.path(package_root, "inst", "extdata", "scatac", "cells.rds")))
)
temporary <- tempfile("manifest-", tmpdir = out_dir)
saveRDS(manifest, temporary)
if (!file.rename(temporary, file.path(out_dir, "manifest.rds"))) {
  stop("Could not write motif manifest.")
}
cat("Done:", nrow(values), "motifs x", ncol(values), "cells;",
    round(sum(file.info(list.files(out_dir, full.names = TRUE))$size) / 1024^2, 1),
    "MiB\n")
