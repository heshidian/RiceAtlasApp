#!/usr/bin/env Rscript
# Embed Supplementary Table 16 SNP–trait associations in the app package.
# Usage: Rscript data-raw/build_scatac_snp.R 'Supplementary Table 16.xlsx'

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript data-raw/build_scatac_snp.R SNP_TABLE.xlsx")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
package_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."))
data_dir <- file.path(package_root, "inst", "extdata", "scatac", "genome")
source_path <- normalizePath(args[[1]], mustWork = TRUE)
if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl to build SNP data.")

source <- as.data.frame(readxl::read_excel(
  source_path, sheet = "Table S16", skip = 1L,
  col_types = c("text", "numeric", "numeric", "text", "numeric", "numeric",
                "text", "text", "text", "text", "text", "text")
))
expected <- c("SNP", "CHR", "BP", "TRAIT", "Negative_Log10P", "Chr_length",
              "SNP_CHR_BP", "REF", "ALT", "Database", "TRAIT_Renamed",
              "SNP_name_database")
if (!identical(names(source), expected) || !nrow(source)) {
  stop("Supplementary Table 16 has unexpected columns or no rows.")
}
genome_manifest <- readRDS(file.path(data_dir, "manifest.rds"))
chr <- as.character(source$CHR)
pos <- as.integer(source$BP)
chr_lengths <- genome_manifest$chromosome_lengths[chr]
if (anyNA(source[, setdiff(expected, "Negative_Log10P")]) ||
    anyNA(chr_lengths) || anyNA(pos) ||
    any(source$CHR != as.integer(source$CHR)) ||
    any(source$BP != pos) || any(pos < 1L | pos > chr_lengths) ||
    any(source$Chr_length != chr_lengths) ||
    !identical(source$SNP_CHR_BP, paste(chr, pos, sep = "_")) ||
    any(!source$REF %in% c("A", "C", "G", "T")) ||
    any(!source$ALT %in% c("A", "C", "G", "T")) ||
    any(source$REF == source$ALT) ||
    any(!is.na(source$Negative_Log10P) &
        (!is.finite(source$Negative_Log10P) | source$Negative_Log10P < 0)) ||
    anyDuplicated(source$SNP_name_database)) {
  stop("Supplementary Table 16 has invalid coordinates, alleles, scores, or IDs.")
}

snps <- data.frame(
  chr = chr,
  pos = pos,
  snp_id = source$SNP,
  ref = source$REF,
  alt = source$ALT,
  trait = source$TRAIT,
  trait_renamed = source$TRAIT_Renamed,
  database = source$Database,
  neg_log10p = source$Negative_Log10P,
  association_id = source$SNP_name_database,
  stringsAsFactors = FALSE
)
snps <- snps[order(as.integer(snps$chr), snps$pos, snps$association_id), ]
rownames(snps) <- NULL
saveRDS(snps, file.path(data_dir, "snps.rds"), compress = "gzip")
metadata <- list(
  source = basename(source_path),
  source_md5 = unname(tools::md5sum(source_path)),
  sheet = "Table S16",
  genome_build = genome_manifest$genome_build,
  n_associations = nrow(snps),
  n_unique_loci = length(unique(paste(snps$chr, snps$pos, sep = ":"))),
  n_missing_neg_log10p = sum(is.na(snps$neg_log10p))
)
saveRDS(metadata, file.path(data_dir, "snp_manifest.rds"))
cat("Embedded", metadata$n_associations, "SNP–trait associations at",
    metadata$n_unique_loci, "distinct loci;",
    metadata$n_missing_neg_log10p, "without P values.\n")
