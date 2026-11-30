#!/usr/bin/env Rscript
# Embed conserved elements and five histone-mark interval sets in the package.
# Usage: Rscript data-raw/build_scatac_reference_tracks.R /path/to/NC_revision /path/to/Ref

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript data-raw/build_scatac_reference_tracks.R RDS_DIRECTORY BED_DIRECTORY")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
package_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "genome")
source_dir <- normalizePath(args[[1]], mustWork = TRUE)
bed_dir <- normalizePath(args[[2]], mustWork = TRUE)
genome_manifest <- readRDS(file.path(data_dir, "manifest.rds"))

tracks <- data.frame(
  key = c("conserved", "h3k23ac_leaf", "h3k36me3_seedling",
          "h3k4me2_seedling", "h4k12ac_seedling", "h4k16ac_leaf"),
  label = c("Conserved elements", "H3K23ac (leaf)", "H3K36me3 (seedling)",
            "H3K4me2 (seedling)", "H4K12ac (seedling)", "H4K16ac (leaf)"),
  color = c("#398474", "#CB784E", "#6782B5", "#AC6894", "#A58E46", "#B8595B"),
  source = c("Conserved_elements.rds", "H3K23ac_Osj_leaf_normal.rds",
             "H3K36me3_Osj_seedling_normal.rds",
             "H3K4me2_Osj_seedling_normal.rds",
             "H4K12ac_Osj_seedling_normal.rds",
             "H4K16ac_Osj_leaf_normal.rds"),
  original_bed = c(NA_character_,
                   "Histone modifications (HMs, ChIP-seq)_H3K23ac_Osj_leaf_normal.bed",
                   "Histone modifications (HMs, ChIP-seq)_H3K36me3_Osj_seedling_normal.bed",
                   "Histone modifications (HMs, ChIP-seq)_H3K4me2_Osj_seedling_normal.bed",
                   "Histone modifications (HMs, ChIP-seq)_H4K12ac_Osj_seedling_normal.bed",
                   "Histone modifications (HMs, ChIP-seq)_H4K16ac_Osj_leaf_normal.bed"),
  stringsAsFactors = FALSE
)

# The histone GRanges were assigned integer seqnames after lexical sorting:
# 1, 10, 11, 12, 2, ... , 9. Conserved elements already use true numbers.
histone_chr_map <- stats::setNames(sort(as.character(1:12)), as.character(1:12))
tracks$n_intervals <- integer(nrow(tracks))
tracks$source_md5 <- character(nrow(tracks))
tracks$original_bed_md5 <- character(nrow(tracks))
tracks$chromosome_labels_corrected <- logical(nrow(tracks))

for (i in seq_len(nrow(tracks))) {
  path <- file.path(source_dir, tracks$source[[i]])
  if (!file.exists(path)) stop("Missing source file: ", path)
  source <- readRDS(path)
  if (!methods::is(source, "GRanges")) stop("Expected GRanges in: ", path)

  raw_chr <- as.character(GenomicRanges::seqnames(source))
  rds_start <- as.integer(GenomicRanges::start(source))
  rds_end <- as.integer(GenomicRanges::end(source))
  metadata <- S4Vectors::mcols(source)
  if (i == 1L) {
    chr <- raw_chr
    start <- rds_start
    end <- rds_end
    feature_id <- as.character(metadata$V9)
  } else {
    bed_path <- file.path(bed_dir, tracks$original_bed[[i]])
    if (!file.exists(bed_path)) stop("Missing original BED: ", bed_path)
    bed <- utils::read.delim(bed_path, header = FALSE, quote = "",
                             comment.char = "", stringsAsFactors = FALSE)
    if (ncol(bed) < 4L || nrow(bed) != length(rds_start) ||
        any(!grepl("^Chr([1-9]|1[0-2])$", bed[[1]]))) {
      stop("Unexpected original BED format: ", bed_path)
    }
    chr <- sub("^Chr", "", bed[[1]])
    start <- as.integer(bed[[2]]) + 1L
    end <- as.integer(bed[[3]])
    feature_id <- as.character(bed[[4]])
    rds_chr_corrected <- unname(histone_chr_map[raw_chr])
    rds_id <- as.character(metadata$name)
    index <- match(feature_id, rds_id)
    if (anyNA(index) || anyDuplicated(feature_id) ||
        !identical(rds_chr_corrected[index], chr) ||
        !identical(rds_start[index], start) ||
        !identical(rds_end[index], end)) {
      stop("Original BED and corrected RDS coordinates disagree: ", bed_path)
    }
    tracks$original_bed_md5[[i]] <- unname(tools::md5sum(bed_path))
  }
  chr_length <- genome_manifest$chromosome_lengths[chr]
  if (anyNA(chr) || anyNA(start) || anyNA(end) || anyNA(chr_length) ||
      any(start < 1L | end < start | end > chr_length)) {
    stop("Intervals fall outside IRGSP-1.0 after chromosome mapping: ", path)
  }
  if (length(feature_id) != length(start) || anyNA(feature_id) ||
      any(!nzchar(feature_id))) {
    stop("Missing interval identifiers in: ", path)
  }
  intervals <- data.frame(chr = chr, start = start, end = end,
                          feature_id = feature_id,
                          stringsAsFactors = FALSE)
  intervals <- intervals[order(as.integer(chr), start, end), , drop = FALSE]
  rownames(intervals) <- NULL
  saveRDS(intervals,
          file.path(data_dir, paste0("annotation_", tracks$key[[i]], ".rds")),
          compress = "gzip")
  tracks$n_intervals[[i]] <- nrow(intervals)
  tracks$source_md5[[i]] <- unname(tools::md5sum(path))
  tracks$chromosome_labels_corrected[[i]] <- i != 1L
  cat(tracks$label[[i]], ": ", nrow(intervals), " intervals\n", sep = "")
}

saveRDS(list(genome_build = genome_manifest$genome_build, tracks = tracks),
        file.path(data_dir, "annotation_manifest.rds"))
cat("Embedded", sum(tracks$n_intervals), "reference intervals across six tracks.\n")
