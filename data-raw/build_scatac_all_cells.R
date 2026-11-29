#!/usr/bin/env Rscript

# Bundle every final-project GeneScoreMatrix and PeakMatrix feature as sparse
# per-cell blocks. ArchR and Arrow files are build-time dependencies only.
# Usage: Rscript data-raw/build_scatac_all_cells.R PROJECT.rds [all|gene_scores|peak_counts] [all|CHROMOSOME]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 3L) {
  stop("Usage: Rscript data-raw/build_scatac_all_cells.R PROJECT.rds [all|gene_scores|peak_counts] [all|CHROMOSOME]")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
project_path <- normalizePath(args[[1]], mustWork = TRUE)
matrix_arg <- if (length(args) >= 2L) args[[2]] else "all"
chromosome_arg <- if (length(args) >= 3L) args[[3]] else "all"
if (!matrix_arg %in% c("all", "gene_scores", "peak_counts")) {
  stop("Matrix must be all, gene_scores, or peak_counts.")
}
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "matrices")
cells <- readRDS(file.path(package_root, "inst", "extdata", "scatac", "cells.rds"))
stopifnot(!anyDuplicated(cells$cell_id), !anyNA(cells$sample))
samples <- unique(cells$sample)
sample_indices <- lapply(samples, function(sample) which(cells$sample == sample))
combined_ids <- unlist(lapply(sample_indices, function(i) cells$cell_id[i]),
                       use.names = FALSE)
cell_order <- match(cells$cell_id, combined_ids)
stopifnot(length(combined_ids) == nrow(cells), !anyNA(cell_order),
          !anyDuplicated(combined_ids))

suppressPackageStartupMessages(library(ArchR))
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject") ||
    !setequal(project$cellNames, cells$cell_id)) {
  stop("Project cells do not match the bundled ATAC atlas.")
}
setwd(dirname(project_path))
if (!all(file.exists(paste0(samples, ".arrow")))) {
  stop("Missing Arrow files beside the project RDS.")
}

write_rds <- function(value, target) {
  temporary <- tempfile("build-", tmpdir = dirname(target))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(value, temporary, compress = "gzip")
  if (!file.rename(temporary, target)) stop("Could not write ", target)
}

specs <- list(
  gene_scores = list(source = "GeneScoreMatrix", directory = "gene_score_all_cells",
                     units = "NormCounts"),
  peak_counts = list(source = "PeakMatrix", directory = "peak_all_cells",
                     units = "Counts")
)
keys <- if (identical(matrix_arg, "all")) names(specs) else matrix_arg
block_size <- 256L

for (key in keys) {
  spec <- specs[[key]]
  features <- readRDS(file.path(data_dir, paste0(key, "_features.rds")))
  feature_ids <- if (identical(key, "gene_scores")) features$name else
    paste0(features$seqnames, ":", features$start, "-", features$end)
  source_ids <- if (identical(key, "gene_scores")) features$symbol else feature_ids
  stopifnot(!anyDuplicated(feature_ids), !anyDuplicated(source_ids))
  chromosomes <- unique(as.character(features$seqnames))
  selected <- if (identical(chromosome_arg, "all")) chromosomes else chromosome_arg
  if (!all(selected %in% chromosomes)) stop("Unknown chromosome: ", chromosome_arg)
  output_dir <- file.path(data_dir, spec$directory)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  for (chromosome in selected) {
    chr_index <- which(as.character(features$seqnames) == chromosome)
    chr_dir <- file.path(output_dir, paste0("chr_", chromosome))
    dir.create(chr_dir, recursive = TRUE, showWarnings = FALSE)
    chr_manifest_path <- file.path(chr_dir, "manifest.rds")
    if (file.exists(chr_manifest_path)) {
      old <- readRDS(chr_manifest_path)
      if (identical(old$features, feature_ids[chr_index]) &&
          identical(old$n_cells, nrow(cells)) &&
          all(file.exists(file.path(chr_dir, unique(old$files))))) {
        cat("Skipping completed", key, "chromosome", chromosome, "\n")
        next
      }
    }
    cat("Building", key, "chromosome", chromosome, "(", length(chr_index),
        "features )\n")
    parts <- vector("list", length(samples))
    for (sample_number in seq_along(samples)) {
      sample <- samples[[sample_number]]
      ids <- cells$cell_id[sample_indices[[sample_number]]]
      se <- getMatrixFromArrow(
        ArrowFile = paste0(sample, ".arrow"), useMatrix = spec$source,
        useSeqnames = chromosome, cellNames = ids, verbose = FALSE,
        logFile = file.path(tempdir(), paste0("RiceAtlas-all-", key, "-",
                                              chromosome, "-", sample, ".log"))
      )
      actual_ids <- if (identical(key, "gene_scores")) {
        as.character(SummarizedExperiment::rowData(se)$name)
      } else {
        ranges <- as.data.frame(SummarizedExperiment::rowRanges(se))
        paste0(ranges$seqnames, ":", ranges$start, "-", ranges$end)
      }
      row_order <- match(source_ids[chr_index], actual_ids)
      column_order <- match(ids, colnames(se))
      if (anyNA(row_order) || anyNA(column_order) ||
          nrow(se) != length(chr_index) || ncol(se) != length(ids)) {
        stop("Feature or cell mismatch in ", key, " chromosome ", chromosome,
             " sample ", sample)
      }
      parts[[sample_number]] <- methods::as(
        SummarizedExperiment::assay(se)[row_order, column_order, drop = FALSE],
        "dgCMatrix"
      )
      rm(se)
      cat("  ", sample, ":", length(ids), "cells,",
          length(parts[[sample_number]]@x), "nonzero values\n")
    }
    file_names <- character(length(chr_index))
    row_positions <- integer(length(chr_index))
    for (first in seq.int(1L, length(chr_index), by = block_size)) {
      last <- min(first + block_size - 1L, length(chr_index))
      block_rows <- first:last
      block <- do.call(cbind, lapply(parts, function(part)
        part[block_rows, , drop = FALSE]))
      stopifnot(inherits(block, "dgCMatrix"),
                identical(dim(block), c(length(block_rows), nrow(cells))))
      file_name <- sprintf("block_%05d.rds", (first - 1L) %/% block_size + 1L)
      write_rds(block, file.path(chr_dir, file_name))
      file_names[block_rows] <- file_name
      row_positions[block_rows] <- seq_along(block_rows)
      cat("  Wrote", file_name, "rows", first, "to", last, "\n")
      rm(block)
    }
    write_rds(list(
      data_version = 1L, matrix = spec$source, chromosome = chromosome,
      n_cells = nrow(cells), features = feature_ids[chr_index],
      files = file_names, rows = row_positions
    ), chr_manifest_path)
    rm(parts)
    gc(verbose = FALSE)
    cat("Finished", key, "chromosome", chromosome, "\n")
  }

  all_chr_manifests <- file.path(output_dir,
                                 paste0("chr_", chromosomes, "/manifest.rds"))
  if (all(file.exists(all_chr_manifests))) {
    manifest_parts <- lapply(all_chr_manifests, readRDS)
    all_features <- unlist(lapply(manifest_parts, `[[`, "features"), use.names = FALSE)
    if (!setequal(all_features, feature_ids) || anyDuplicated(all_features)) {
      stop("Chromosome manifests do not cover the entire ", key, " catalog.")
    }
    index <- match(feature_ids, all_features)
    all_files <- unlist(Map(function(chr, part)
      file.path(paste0("chr_", chr), part$files),
      chromosomes, manifest_parts), use.names = FALSE)
    all_rows <- unlist(lapply(manifest_parts, `[[`, "rows"), use.names = FALSE)
    write_rds(list(
      data_version = 1L, source_object = basename(project_path),
      matrix = spec$source, units = spec$units, n_cells = nrow(cells),
      features = feature_ids, files = all_files[index], rows = all_rows[index],
      cell_order = cell_order, block_size = block_size
    ), file.path(output_dir, "manifest.rds"))
    cat("COMPLETE", key, ":", length(feature_ids), "features x",
        nrow(cells), "cells;",
        round(sum(file.info(list.files(output_dir, recursive = TRUE,
                                       full.names = TRUE))$size) / 1024^3, 2),
        "GiB\n")
  }
}
