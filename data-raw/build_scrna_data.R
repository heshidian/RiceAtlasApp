#!/usr/bin/env Rscript

# Build the installed snRNA-seq data from a final annotated Seurat object.
# Usage: Rscript data-raw/build_scrna_data.R SEURAT.rds GENE_ID_MAP.rds Colors.RData

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript data-raw/build_scrna_data.R SEURAT.rds GENE_ID_MAP.rds Colors.RData")
}

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg) != 1L) stop("Run this file with Rscript.")
script_path <- normalizePath(sub("^--file=", "", script_arg))
package_root <- normalizePath(file.path(dirname(script_path), ".."))
data_dir <- file.path(package_root, "inst", "extdata", "scrna")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))

seurat_path <- normalizePath(args[1], mustWork = TRUE)
map_path <- normalizePath(args[2], mustWork = TRUE)
colors_path <- normalizePath(args[3], mustWork = TRUE)
cat("Reading", basename(seurat_path), "\n")
atlas <- readRDS(seurat_path)
if (!inherits(atlas, "Seurat")) stop("Input is not a Seurat object.")
if (!"tsne" %in% Reductions(atlas)) stop("Final object has no tsne reduction.")
if (!"RNA" %in% Assays(atlas)) stop("Final object has no RNA assay.")

cell_meta <- atlas[[]]
needed <- c("Celltype", "tissues", "Batch", "nCount_RNA")
if (!all(needed %in% names(cell_meta))) {
  stop("Missing cell metadata: ", paste(setdiff(needed, names(cell_meta)), collapse = ", "))
}
cell_ids <- colnames(atlas)
embedding <- Embeddings(atlas[["tsne"]])
if (!identical(rownames(cell_meta), cell_ids) ||
    !identical(rownames(embedding), cell_ids) || ncol(embedding) < 2L) {
  stop("t-SNE coordinates or cell metadata do not align with the expression cells.")
}

cells <- data.frame(
  cell_id = cell_ids,
  tsne_1 = unname(embedding[, 1]),
  tsne_2 = unname(embedding[, 2]),
  cell_type = as.character(cell_meta$Celltype),
  tissue = as.character(cell_meta$tissues),
  sample = as.character(cell_meta$Batch),
  n_count = as.numeric(cell_meta$nCount_RNA),
  stringsAsFactors = FALSE
)
# Correct the tissue label used in the source object before bundling the atlas.
cells$tissue[cells$tissue == "Zygote"] <- "Pistil"
if (anyNA(cells) || any(!is.finite(cells$tsne_1)) ||
    any(!is.finite(cells$tsne_2)) || any(cells$n_count <= 0)) {
  stop("Cell metadata contain missing, non-finite, or non-positive values.")
}

counts <- LayerData(atlas[["RNA"]], layer = "counts")
normalized <- LayerData(atlas[["RNA"]], layer = "data")
if (!inherits(counts, "dgCMatrix") ||
    !identical(dim(counts), dim(normalized)) ||
    !identical(colnames(counts), cell_ids)) {
  stop("RNA counts and normalized expression layers are not aligned sparse matrices.")
}

# The app stores counts and reconstructs the Seurat log-normalized value on
# demand. Check that this is exactly the transformation used in this object.
set.seed(20261128)
check_rows <- sample.int(nrow(counts), min(200L, nrow(counts)))
check_cols <- sample.int(ncol(counts), min(200L, ncol(counts)))
observed <- as.matrix(normalized[check_rows, check_cols, drop = FALSE])
raw <- as.matrix(counts[check_rows, check_cols, drop = FALSE])
expected <- log1p(t(t(raw) / cells$n_count[check_cols]) * 10000)
if (max(abs(observed - expected)) > 1e-8) {
  stop("RNA data layer does not match log1p(count / nCount_RNA * 10000).")
}

gene_map <- readRDS(map_path)
if (!all(c("gene_id", "symbol") %in% names(gene_map)) ||
    anyDuplicated(gene_map$gene_id)) {
  stop("Gene map must have unique gene_id and symbol columns.")
}
gene_ids <- rownames(counts)
match_index <- match(gene_ids, gene_map$gene_id)
symbols <- as.character(gene_map$symbol[match_index])
symbols[is.na(symbols) | !nzchar(symbols)] <- gene_ids[is.na(symbols) | !nzchar(symbols)]
genes <- data.frame(gene_id = gene_ids, symbol = symbols, stringsAsFactors = FALSE)

color_env <- new.env(parent = emptyenv())
load(colors_path, envir = color_env)
if (!exists("RNA_celltype_color", envir = color_env, inherits = FALSE)) {
  stop("Colors file has no RNA_celltype_color object.")
}
if (!exists("tissue_color", envir = color_env, inherits = FALSE)) {
  stop("Colors file has no tissue_color object.")
}
source_colors <- color_env$RNA_celltype_color
normalize_type <- function(value) {
  gsub("[[:space:]]+", "", gsub("−", "-", value, fixed = TRUE))
}
cell_types <- sort(unique(cells$cell_type))
color_index <- match(normalize_type(cell_types), normalize_type(names(source_colors)))
if (anyNA(color_index) || anyDuplicated(normalize_type(names(source_colors)))) {
  stop("RNA_celltype_color does not map uniquely to all final Celltype labels.")
}
celltype_colors <- source_colors[color_index]
names(celltype_colors) <- cell_types
tissues <- sort(unique(cells$tissue))
source_tissue_colors <- color_env$tissue_color
names(source_tissue_colors)[names(source_tissue_colors) == "Zygote"] <- "Pistil"
if (anyDuplicated(names(source_tissue_colors))) {
  stop("Corrected tissue_color has duplicate tissue names.")
}
tissue_colors <- source_tissue_colors[tissues]
if (anyNA(tissue_colors) ||
    !all(grepl("^#[[:xdigit:]]{6}$", tissue_colors))) {
  stop("tissue_color does not map to every RNA tissue.")
}

block_size <- 500L
n_blocks <- ceiling(nrow(counts) / block_size)
saveRDS(cells, file.path(data_dir, "cells.rds"), compress = "gzip")
saveRDS(genes, file.path(data_dir, "genes.rds"), compress = "gzip")
saveRDS(celltype_colors, file.path(data_dir, "celltype_colors.rds"))
saveRDS(tissue_colors, file.path(data_dir, "tissue_colors.rds"))

for (block in seq_len(n_blocks)) {
  first <- (block - 1L) * block_size + 1L
  last <- min(block * block_size, nrow(counts))
  shard <- counts[first:last, , drop = FALSE]
  dimnames(shard) <- list(NULL, NULL)
  output <- file.path(data_dir, sprintf("counts_%03d.rds", block))
  saveRDS(shard, output, compress = "gzip")
  if (file.size(output) >= 50 * 1024^2) {
    stop("A count shard exceeds the 50 MiB target: ", basename(output))
  }
  if (block %% 10L == 0L || block == n_blocks) {
    cat("Wrote", block, "of", n_blocks, "expression shards\n")
  }
}

manifest <- list(
  data_version = 1L,
  source_object = basename(seurat_path),
  source_md5 = unname(tools::md5sum(seurat_path)),
  gene_map = basename(map_path),
  gene_map_md5 = unname(tools::md5sum(map_path)),
  color_source = basename(colors_path),
  color_source_md5 = unname(tools::md5sum(colors_path)),
  reduction = "tsne",
  n_cells = nrow(cells),
  n_genes = nrow(genes),
  n_unmapped_genes = sum(is.na(match_index)),
  n_cell_types = length(unique(cells$cell_type)),
  n_tissues = length(unique(cells$tissue)),
  block_size = block_size,
  n_blocks = n_blocks,
  expression = "log1p(count / nCount_RNA * 10000)"
)
saveRDS(manifest, file.path(data_dir, "manifest.rds"))
cat("Done:", manifest$n_cells, "cells,", manifest$n_genes, "genes;",
    round(sum(file.info(list.files(data_dir, full.names = TRUE))$size) / 1024^2),
    "MiB of app data\n")
