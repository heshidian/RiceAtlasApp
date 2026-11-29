#!/usr/bin/env Rscript

# Export base-resolution pseudo-bulk coverage and annotations from an ArchR
# project. ArchR and HDF5 are needed only while building the package data.
# Usage: Rscript data-raw/build_scatac_genome.R ARCHR_PROJECT.rds LINK_TABLE.xlsx GENE_ID_MAP.rds PEAK_CLASS_TABLE.xlsx

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript data-raw/build_scatac_genome.R ARCHR_PROJECT.rds LINK_TABLE.xlsx GENE_ID_MAP.rds PEAK_CLASS_TABLE.xlsx")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
package_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "genome")
coverage_dir <- file.path(data_dir, "coverage")
dir.create(coverage_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ArchR)
  library(rhdf5)
  library(S4Vectors)
})
project_path <- normalizePath(args[[1]], mustWork = TRUE)
links_path <- normalizePath(args[[2]], mustWork = TRUE)
gene_map_path <- normalizePath(args[[3]], mustWork = TRUE)
peak_class_path <- normalizePath(args[[4]], mustWork = TRUE)
project <- readRDS(project_path)
if (!inherits(project, "ArchRProject")) stop("Input is not an ArchRProject.")

peaks_gr <- project@peakSet
peaks <- data.frame(
  chr = as.character(GenomicRanges::seqnames(peaks_gr)),
  start = as.integer(GenomicRanges::start(peaks_gr)),
  end = as.integer(GenomicRanges::end(peaks_gr)),
  type = as.character(S4Vectors::mcols(peaks_gr)$peakType),
  score = as.numeric(S4Vectors::mcols(peaks_gr)$score),
  stringsAsFactors = FALSE
)
if (anyNA(peaks[, c("chr", "start", "end", "type")]) ||
    anyDuplicated(paste(peaks$chr, peaks$start, peaks$end))) {
  stop("Peak annotation contains missing or duplicate intervals.")
}
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop("Install readxl to extract the supplementary peak tables.")
}
peak_classes <- as.data.frame(readxl::read_excel(
  peak_class_path, sheet = "Table S13", skip = 1L,
  col_types = c("text", "text", "numeric", "text", "text", "numeric",
                "numeric", "numeric", "text")
))
expected_columns <- c("Peak_ID", "NearestGene", "distTOGeneStart",
                      "GenomeRegion", "Chr", "Start", "End", "Width",
                      "PeakType")
if (!identical(names(peak_classes), expected_columns) ||
    anyNA(peak_classes[, c("Peak_ID", "GenomeRegion", "Chr", "Start",
                            "End", "PeakType")]) ||
    anyDuplicated(peak_classes$Peak_ID)) {
  stop("Unexpected or incomplete peak-class table.")
}
table_ids <- paste(peak_classes$Chr,
                   sprintf("%.0f", peak_classes$Start),
                   sprintf("%.0f", peak_classes$End), sep = "_")
peak_ids <- paste(peaks$chr, peaks$start, peaks$end, sep = "_")
class_index <- match(peak_classes$Peak_ID, peak_ids)
classes <- c("Gene-linked peaks", "Global constitutive peaks",
             "Lineage constitutive peaks", "Other peaks")
if (!identical(table_ids, peak_classes$Peak_ID) || anyNA(class_index) ||
    !setequal(unique(peak_classes$PeakType), classes) ||
    any(peak_classes$GenomeRegion != peaks$type[class_index])) {
  stop("Peak-class entries do not match the final ArchR peak set.")
}
peaks$peak_class <- rep("Other peaks", nrow(peaks))
peaks$peak_class[class_index] <- peak_classes$PeakType

genes_gr <- project@geneAnnotation$genes
genes <- data.frame(
  chr = as.character(GenomicRanges::seqnames(genes_gr)),
  start = as.integer(GenomicRanges::start(genes_gr)),
  end = as.integer(GenomicRanges::end(genes_gr)),
  strand = as.character(GenomicRanges::strand(genes_gr)),
  gene_id = as.character(S4Vectors::mcols(genes_gr)$gene_id),
  symbol = as.character(S4Vectors::mcols(genes_gr)$symbol),
  stringsAsFactors = FALSE
)
if (anyNA(genes[, c("chr", "start", "end", "gene_id")]) ||
    anyDuplicated(genes$gene_id)) {
  stop("Gene annotation contains missing or duplicate gene IDs.")
}

exons_gr <- project@geneAnnotation$exons
exons <- data.frame(
  chr = as.character(GenomicRanges::seqnames(exons_gr)),
  start = as.integer(GenomicRanges::start(exons_gr)),
  end = as.integer(GenomicRanges::end(exons_gr)),
  gene_id = as.character(S4Vectors::mcols(exons_gr)$gene_id),
  stringsAsFactors = FALSE
)
exons <- exons[exons$gene_id %in% genes$gene_id, , drop = FALSE]
saveRDS(peaks, file.path(data_dir, "peaks.rds"), compress = "gzip")
saveRDS(genes, file.path(data_dir, "genes.rds"), compress = "gzip")
saveRDS(exons, file.path(data_dir, "exons.rds"), compress = "gzip")

sheets <- c("positively corre", "negatively corre")
if (!all(sheets %in% readxl::excel_sheets(links_path))) {
  stop("The supplementary table must contain positive and negative sheets.")
}
links <- do.call(rbind, lapply(sheets, function(sheet) {
  table <- as.data.frame(readxl::read_excel(
    links_path, sheet = sheet, skip = 1L,
    col_types = c("text", "text", "numeric", "numeric")
  ))
  if (!identical(names(table), c("Gene", "Peak", "Correlation", "FDR"))) {
    stop("Unexpected peak–gene columns in sheet: ", sheet)
  }
  if (anyNA(table) || any(table$FDR < 0 | table$FDR > 1) ||
      any(if (sheet == "positively corre") table$Correlation <= 0 else
          table$Correlation >= 0)) {
    stop("Invalid peak–gene values in sheet: ", sheet)
  }
  table
}))
gene_map <- readRDS(gene_map_path)
if (!all(c("gene_id", "symbol") %in% names(gene_map)) ||
    anyDuplicated(gene_map$gene_id) || anyDuplicated(gene_map$symbol)) {
  stop("Gene ID map must have unique gene_id and symbol columns.")
}
source_genes <- links$Gene
needs_mapping <- !source_genes %in% genes$gene_id
links$Gene[needs_mapping] <- gene_map$gene_id[
  match(source_genes[needs_mapping], gene_map$symbol)
]
if (anyNA(links$Gene)) {
  stop("Some supplementary-table symbols have no RAPDB ID in the supplied map.")
}
if (anyDuplicated(paste(links$Peak, links$Gene, sep = "|"))) {
  stop("Supplementary peak–gene table contains duplicate pairs.")
}
peak_ids <- paste(peaks$chr, peaks$start, peaks$end, sep = "_")
peak_index <- match(links$Peak, peak_ids)
gene_index <- match(links$Gene, genes$gene_id)
if (anyNA(peak_index) || anyNA(gene_index)) {
  stop("Peak–gene links do not match the final ArchR peak and gene annotations.")
}
chromosomes <- as.character(1:12)
for (chr in chromosomes) {
  index <- which(peaks$chr[peak_index] == chr)
  compact <- data.frame(
    peak = as.integer(peak_index[index]),
    gene = as.integer(gene_index[index]),
    correlation = as.numeric(links$Correlation[index]),
    fdr = as.numeric(links$FDR[index]),
    stringsAsFactors = FALSE
  )
  saveRDS(compact, file.path(data_dir, paste0("links_chr", chr, ".rds")),
          compress = "gzip")
  cat("Links chr", chr, ":", nrow(compact), "\n")
}
rm(links, peak_index, gene_index)
gc()

coverage_metadata <- list()
chromosome_lengths <- setNames(rep(NA_integer_, length(chromosomes)), chromosomes)
for (group_by in c("Celltype", "TissuesSub")) {
  metadata <- as.data.frame(
    project@projectMetadata$GroupCoverages[[group_by]]$coverageMetadata
  )
  if (!all(c("Group", "File", "nCells", "nInsertions") %in% names(metadata))) {
    stop("Incomplete coverage metadata for ", group_by)
  }
  if (any(!file.exists(metadata$File))) {
    stop("Missing coverage files for ", group_by, ": ",
         paste(basename(metadata$File[!file.exists(metadata$File)]), collapse = ", "))
  }
  group_names <- sort(unique(metadata$Group))
  for (group_index in seq_along(group_names)) {
    group_name <- group_names[[group_index]]
    rows <- metadata[metadata$Group == group_name, , drop = FALSE]
    group_key <- paste0(if (group_by == "Celltype") "celltype" else "tissue",
                        "_", sprintf("%02d", group_index))
    coverage_metadata[[group_key]] <- data.frame(
      key = group_key,
      type = if (group_by == "Celltype") "Cell type" else "Tissue",
      label = group_name,
      n_replicates = nrow(rows),
      n_cells = sum(rows$nCells),
      n_insertions = sum(rows$nInsertions),
      stringsAsFactors = FALSE
    )
    for (chr in chromosomes) {
      output <- file.path(coverage_dir, paste0(group_key, "_chr", chr, ".rds"))
      if (file.exists(output)) {
        existing <- readRDS(output)
        chromosome_lengths[[chr]] <- sum(existing$lengths)
        next
      }
      total <- NULL
      for (path in rows$File) {
        h5_path <- paste0("Coverage/", chr, "/")
        lengths <- as.integer(rhdf5::h5read(path, paste0(h5_path, "Lengths")))
        values <- as.integer(rhdf5::h5read(path, paste0(h5_path, "Values")))
        coverage <- S4Vectors::Rle(values, lengths)
        if (is.null(total)) total <- coverage else total <- total + coverage
        rm(lengths, values, coverage)
      }
      output_data <- list(
        lengths = as.integer(S4Vectors::runLength(total)),
        values = as.integer(S4Vectors::runValue(total))
      )
      chr_length <- sum(output_data$lengths)
      if (!is.na(chromosome_lengths[[chr]]) &&
          chromosome_lengths[[chr]] != chr_length) {
        stop("Chromosome length differs between coverage groups: ", chr)
      }
      chromosome_lengths[[chr]] <- chr_length
      saveRDS(output_data, output, compress = "gzip")
      cat(group_key, "chr", chr, "runs", length(output_data$values),
          "size MiB", round(file.info(output)$size / 1024^2, 2), "\n")
      rm(total, output_data)
      gc(verbose = FALSE)
    }
  }
}
rhdf5::H5close()
groups <- do.call(rbind, coverage_metadata)
rownames(groups) <- NULL
manifest <- list(
  data_version = 2L,
  source_object = basename(project_path),
  source_md5 = unname(tools::md5sum(project_path)),
  links_source = basename(links_path),
  links_source_md5 = unname(tools::md5sum(links_path)),
  gene_map_source = basename(gene_map_path),
  gene_map_source_md5 = unname(tools::md5sum(gene_map_path)),
  peak_class_source = basename(peak_class_path),
  peak_class_source_md5 = unname(tools::md5sum(peak_class_path)),
  genome_build = "IRGSP-1.0",
  coverage_source = "ArchR GroupCoverages / insertion coverage",
  coverage_resolution_bp = 1L,
  normalization = "sum of replicate insertion counts / group insertions * 1e6",
  chromosome_lengths = chromosome_lengths,
  groups = groups,
  n_peaks = nrow(peaks),
  n_classified_peaks = nrow(peaks),
  n_peak_classes_in_table = nrow(peak_classes),
  n_peak_classes_default_other = nrow(peaks) - nrow(peak_classes),
  n_genes = nrow(genes),
  n_exons = nrow(exons),
  n_links = sum(vapply(chromosomes, function(chr)
    nrow(readRDS(file.path(data_dir, paste0("links_chr", chr, ".rds")))), integer(1)))
)
saveRDS(manifest, file.path(data_dir, "manifest.rds"))
cat("Done: base-resolution tracks for", nrow(groups), "groups;",
    manifest$n_peaks, "peaks;", manifest$n_genes, "genes;",
    manifest$n_links, "links\n")
