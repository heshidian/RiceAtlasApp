library(shiny)
library(Matrix)
library(plotly)

load_scrna_data <- function() {
  candidates <- c(
    file.path("..", "extdata", "scrna"),
    file.path("inst", "extdata", "scrna"),
    file.path("RiceAtlasApp", "inst", "extdata", "scrna"),
    system.file("extdata", "scrna", package = "RiceAtlasApp")
  )
  available <- candidates[file.exists(file.path(candidates, "manifest.rds"))]
  data_dir <- if (length(available)) available[[1]] else ""
  if (!nzchar(data_dir) || !file.exists(file.path(data_dir, "manifest.rds"))) {
    return(NULL)
  }
  manifest <- readRDS(file.path(data_dir, "manifest.rds"))
  cells <- readRDS(file.path(data_dir, "cells.rds"))
  genes <- readRDS(file.path(data_dir, "genes.rds"))
  colors <- readRDS(file.path(data_dir, "celltype_colors.rds"))
  tissue_colors <- readRDS(file.path(data_dir, "tissue_colors.rds"))
  cells$tissue[cells$tissue == "Zygote"] <- "Pistil"
  names(tissue_colors)[names(tissue_colors) == "Zygote"] <- "Pistil"
  stopifnot(nrow(cells) == manifest$n_cells, nrow(genes) == manifest$n_genes,
            setequal(names(colors), unique(cells$cell_type)),
            !anyDuplicated(names(tissue_colors)),
            setequal(names(tissue_colors), unique(cells$tissue)))
  list(dir = data_dir, manifest = manifest, cells = cells, genes = genes,
       colors = colors, tissue_colors = tissue_colors)
}

scrna <- load_scrna_data()

load_scatac_data <- function() {
  local_dir <- file.path("..", "extdata", "scatac")
  installed_dir <- system.file("extdata", "scatac", package = "RiceAtlasApp")
  data_dir <- if (file.exists(file.path(local_dir, "manifest.rds"))) {
    local_dir
  } else {
    installed_dir
  }
  if (!nzchar(data_dir) || !file.exists(file.path(data_dir, "manifest.rds"))) {
    return(NULL)
  }
  manifest <- readRDS(file.path(data_dir, "manifest.rds"))
  cells <- readRDS(file.path(data_dir, "cells.rds"))
  colors <- readRDS(file.path(data_dir, "celltype_colors.rds"))
  tissue_colors <- readRDS(file.path(data_dir, "tissue_colors.rds"))
  stopifnot(nrow(cells) == manifest$n_cells,
            setequal(names(colors), unique(cells$cell_type)),
            setequal(names(tissue_colors), unique(cells$tissue)))
  list(dir = data_dir, manifest = manifest, cells = cells,
       colors = colors, tissue_colors = tissue_colors)
}

scatac <- load_scatac_data()

load_scatac_genome <- function() {
  local_dir <- file.path("..", "extdata", "scatac", "genome")
  installed_dir <- system.file("extdata", "scatac", "genome",
                               package = "RiceAtlasApp")
  data_dir <- if (file.exists(file.path(local_dir, "manifest.rds")))
    local_dir else installed_dir
  if (!nzchar(data_dir) || !file.exists(file.path(data_dir, "manifest.rds")))
    return(NULL)
  data_dir <- normalizePath(data_dir, mustWork = TRUE)
  manifest <- readRDS(file.path(data_dir, "manifest.rds"))
  peaks <- readRDS(file.path(data_dir, "peaks.rds"))
  genes <- readRDS(file.path(data_dir, "genes.rds"))
  exons <- readRDS(file.path(data_dir, "exons.rds"))
  snps <- readRDS(file.path(data_dir, "snps.rds"))
  snp_manifest <- readRDS(file.path(data_dir, "snp_manifest.rds"))
  annotation_manifest <- readRDS(file.path(data_dir, "annotation_manifest.rds"))
  annotation_tracks <- annotation_manifest$tracks
  annotations <- stats::setNames(lapply(annotation_tracks$key, function(key) {
    readRDS(file.path(data_dir, paste0("annotation_", key, ".rds")))
  }), annotation_tracks$key)
  stopifnot(nrow(peaks) == manifest$n_peaks,
            "peak_class" %in% names(peaks),
            sum(!is.na(peaks$peak_class)) == manifest$n_classified_peaks,
            nrow(genes) == manifest$n_genes,
            nrow(exons) == manifest$n_exons,
            nrow(snps) == snp_manifest$n_associations,
            all(c("chr", "pos", "snp_id", "ref", "alt", "trait",
                  "trait_renamed", "database", "neg_log10p", "association_id") %in%
                names(snps)),
            all(snps$pos >= 1L &
                  snps$pos <= manifest$chromosome_lengths[snps$chr]),
            identical(snp_manifest$genome_build, manifest$genome_build),
            identical(annotation_manifest$genome_build, manifest$genome_build),
            length(annotations) == 6L,
            all(vapply(seq_along(annotations), function(i) {
              x <- annotations[[i]]
              nrow(x) == annotation_tracks$n_intervals[[i]] &&
                all(c("chr", "start", "end", "feature_id") %in% names(x)) &&
                all(x$start >= 1L & x$start <= x$end &
                      x$end <= manifest$chromosome_lengths[x$chr])
            }, logical(1))),
            manifest$coverage_resolution_bp == 1L)
  list(dir = data_dir, manifest = manifest, peaks = peaks,
       genes = genes, exons = exons, snps = snps,
       snp_manifest = snp_manifest,
       annotation_manifest = annotation_manifest,
       annotations = annotations)
}

scatac_genome <- load_scatac_genome()

zip_download_bundle <- function(destination, root, files) {
  zip::zipr(zipfile = destination, files = files, root = root,
            recurse = TRUE, compression_level = 0,
            include_directories = FALSE)
  if (!file.exists(destination) || file.info(destination)$size == 0)
    stop("The download archive could not be created.")
  invisible(destination)
}

peak_download_table <- function(genome, region) {
  peaks <- genome$peaks
  peaks <- peaks[peaks$chr == region$chr & peaks$end >= region$start &
                   peaks$start <= region$end, , drop = FALSE]
  peak_ids <- if (nrow(peaks))
    paste0(peaks$chr, ":", peaks$start, "-", peaks$end) else character()
  data.frame(
    peak_id = peak_ids,
    chromosome = peaks$chr, start = peaks$start, end = peaks$end,
    peak_class = ifelse(is.na(peaks$peak_class), "Other peaks", peaks$peak_class),
    genomic_region = peaks$type, peak_score = peaks$score,
    stringsAsFactors = FALSE
  )
}

snp_download_table <- function(genome, region) {
  snps <- genome$snps
  snps <- snps[snps$chr == region$chr & snps$pos >= region$start &
                 snps$pos <= region$end, , drop = FALSE]
  names(snps)[names(snps) == "neg_log10p"] <- "negative_log10_p"
  names(snps)[names(snps) == "pos"] <- "position"
  names(snps)[names(snps) == "chr"] <- "chromosome"
  snps
}

link_download_table <- function(genome, region) {
  links <- readRDS(file.path(genome$dir,
                             paste0("links_chr", region$chr, ".rds")))
  peaks <- genome$peaks[links$peak, , drop = FALSE]
  genes <- genome$genes[links$gene, , drop = FALSE]
  tss <- ifelse(genes$strand == "-", genes$end, genes$start)
  keep <- peaks$end >= region$start & peaks$start <= region$end &
    tss >= region$start & tss <= region$end
  if (!is.null(region$gene_id))
    keep <- keep & genes$gene_id == region$gene_id
  peaks <- peaks[keep, , drop = FALSE]
  genes <- genes[keep, , drop = FALSE]
  links <- links[keep, , drop = FALSE]
  peak_ids <- if (nrow(peaks))
    paste0(peaks$chr, ":", peaks$start, "-", peaks$end) else character()
  data.frame(
    peak_id = peak_ids,
    peak_class = ifelse(is.na(peaks$peak_class), "Other peaks", peaks$peak_class),
    gene_id = genes$gene_id, gene_symbol = genes$symbol,
    gene_chromosome = genes$chr, gene_start = genes$start,
    gene_end = genes$end, gene_strand = genes$strand,
    correlation = links$correlation, fdr = links$fdr,
    direction = ifelse(links$correlation >= 0, "positive", "negative"),
    stringsAsFactors = FALSE
  )
}

write_region_bigwig <- function(genome, region, group_key, destination) {
  group <- genome$manifest$groups[
    match(group_key, genome$manifest$groups$key), , drop = FALSE]
  stopifnot(nrow(group) == 1L, !is.na(group$key[[1]]))
  coverage <- readRDS(file.path(genome$dir, "coverage",
                                paste0(group_key, "_chr", region$chr, ".rds")))
  run_ends <- cumsum(as.double(coverage$lengths))
  run_starts <- run_ends - coverage$lengths + 1
  keep <- run_starts <= region$end & run_ends >= region$start
  ranges <- IRanges::IRanges(
    start = pmax(run_starts[keep], region$start),
    end = pmin(run_ends[keep], region$end)
  )
  track <- GenomicRanges::GRanges(
    seqnames = region$chr, ranges = ranges,
    score = as.numeric(coverage$values[keep]) * 1e6 /
      group$n_insertions[[1]]
  )
  GenomeInfoDb::seqinfo(track) <- GenomeInfoDb::Seqinfo(
    seqnames = region$chr,
    seqlengths = genome$manifest$chromosome_lengths[[region$chr]]
  )
  rtracklayer::export.bw(track, destination)
  invisible(destination)
}

peak_class_palette <- c(
  "Gene-linked peaks" = "#b45339",
  "Global constitutive peaks" = "#7a8f68",
  "Lineage constitutive peaks" = "#c99453",
  "Other peaks" = "#8e7d72"
)

find_genome_region <- function(query, flank = 250000L) {
  if (is.null(scatac_genome)) return(NULL)
  parsed <- parse_home_query(query)
  if (is.null(parsed)) return(NULL)
  if (identical(parsed$kind, "gene")) {
    index <- match(toupper(parsed$value),
                   toupper(scatac_genome$genes$gene_id))
    if (is.na(index)) index <- match(toupper(parsed$value),
                                     toupper(scatac_genome$genes$symbol))
    if (is.na(index)) return(NULL)
    gene <- scatac_genome$genes[index, , drop = FALSE]
    chromosome <- gene$chr[[1]]
    start <- max(1L, gene$start[[1]] - flank)
    end <- min(scatac_genome$manifest$chromosome_lengths[[chromosome]],
               gene$end[[1]] + flank)
    return(list(chr = chromosome, start = start, end = end,
                gene_id = gene$gene_id[[1]]))
  }
  parts <- strsplit(parsed$value, "[:-]")[[1]]
  chromosome <- parts[[1]]
  start <- as.integer(parts[[2]])
  end <- as.integer(parts[[3]])
  chr_length <- scatac_genome$manifest$chromosome_lengths[[chromosome]]
  if (is.null(chr_length) || !is.finite(start) || !is.finite(end) ||
      start < 1L || end > chr_length || end <= start) return(NULL)
  list(chr = chromosome, start = start, end = end, gene_id = NULL)
}

genome_coverage_bins <- function(coverage, start, end, n_bins = 1200L) {
  width <- max(1L, as.integer(ceiling((end - start + 1) / n_bins)))
  boundaries <- unique(c(seq.int(start - 1L, end, by = width), end))
  run_ends <- cumsum(as.double(coverage$lengths))
  run_totals <- cumsum(as.double(coverage$lengths) * coverage$values)
  completed <- findInterval(boundaries, run_ends)
  previous_end <- c(0, run_ends)[completed + 1L]
  previous_total <- c(0, run_totals)[completed + 1L]
  next_value <- coverage$values[pmin(completed + 1L, length(coverage$values))]
  cumulative <- previous_total + (boundaries - previous_end) * next_value
  data.frame(x = (head(boundaries, -1L) + tail(boundaries, -1L)) / 2,
             count = diff(cumulative),
             width = diff(boundaries))
}

genome_group_profiles <- function(genome, region, group_keys) {
  groups <- genome$manifest$groups
  groups <- groups[match(group_keys, groups$key, nomatch = 0L), , drop = FALSE]
  n_groups <- nrow(groups)
  profiles <- lapply(seq_len(n_groups), function(i) {
    path <- file.path(genome$dir, "coverage",
                      paste0(groups$key[[i]], "_chr", region$chr, ".rds"))
    coverage <- readRDS(path)
    bins <- genome_coverage_bins(coverage, region$start, region$end)
    bins$value <- bins$count / bins$width * 1e6 / groups$n_insertions[[i]]
    bins$group <- groups$key[[i]]
    bins$baseline <- n_groups - i + 3
    bins
  })
  max_signal <- max(c(0, unlist(lapply(profiles, `[[`, "value"))), na.rm = TRUE)
  if (max_signal <= 0) max_signal <- 1
  for (i in seq_along(profiles)) {
    profiles[[i]]$y <- profiles[[i]]$baseline +
      0.72 * profiles[[i]]$value / max_signal
  }
  profile_data <- if (length(profiles)) do.call(rbind, profiles) else
    data.frame(x = numeric(), count = numeric(), width = numeric(),
               value = numeric(), group = character(), baseline = numeric(),
               y = numeric())
  list(groups = groups, profiles = profile_data, max_signal = max_signal)
}

prepare_genome_plot_data <- function(genome, region, group_keys,
                                     show_peaks = TRUE, show_links = TRUE,
                                     coverage = NULL,
                                     annotation_keys = genome$annotation_manifest$tracks$key) {
  if (is.null(coverage))
    coverage <- genome_group_profiles(genome, region, group_keys)
  groups <- coverage$groups
  profile_data <- coverage$profiles
  max_signal <- coverage$max_signal

  peak_index <- which(genome$peaks$chr == region$chr &
                        genome$peaks$end >= region$start &
                        genome$peaks$start <= region$end)
  all_peak_count <- length(peak_index)
  all_peak_index <- peak_index
  if (length(peak_index) > 500L) {
    peak_index <- peak_index[order(genome$peaks$score[peak_index],
                                   decreasing = TRUE)[seq_len(500L)]]
  }
  peaks <- genome$peaks[peak_index, , drop = FALSE]
  peaks$index <- peak_index
  peaks$display_class <- ifelse(is.na(peaks$peak_class),
                                "Other peaks",
                                peaks$peak_class)
  peaks$hover_label <- paste0(
    "Peak: ", peaks$chr, ":", peaks$start, "-", peaks$end,
    "<br>Class: ", peaks$display_class,
    "<br>Genomic region: ", peaks$type
  )

  snps <- genome$snps[genome$snps$chr == region$chr &
                        genome$snps$pos >= region$start &
                        genome$snps$pos <= region$end, , drop = FALSE]
  all_snp_count <- nrow(snps)
  snps$hover_label <- paste0(
    "SNP: ", snps$snp_id,
    "<br>Position: ", snps$chr, ":", format(snps$pos, big.mark = ","),
    "<br>Alleles: ", snps$ref, " → ", snps$alt,
    "<br>Trait: ", snps$trait_renamed,
    ifelse(snps$trait == snps$trait_renamed, "",
           paste0("<br>Original trait: ", snps$trait)),
    "<br>Source: ", snps$database,
    "<br>−log10(P): ", ifelse(is.na(snps$neg_log10p), "Not reported",
                                 format(signif(snps$neg_log10p, 4), trim = TRUE))
  )

  annotation_info <- genome$annotation_manifest$tracks
  annotation_keys <- annotation_keys[annotation_keys %in% annotation_info$key]

  gene_index <- which(genome$genes$chr == region$chr &
                        genome$genes$end >= region$start &
                        genome$genes$start <= region$end)
  all_gene_count <- length(gene_index)
  all_gene_index <- gene_index
  if (length(gene_index) > 80L) {
    focus <- if (!is.null(region$gene_id)) {
      target <- match(region$gene_id, genome$genes$gene_id)
      if (is.na(target)) (region$start + region$end) / 2 else
        (genome$genes$start[[target]] + genome$genes$end[[target]]) / 2
    } else {
      (region$start + region$end) / 2
    }
    centers <- (genome$genes$start[gene_index] +
                  genome$genes$end[gene_index]) / 2
    gene_index <- gene_index[order(abs(centers - focus))[seq_len(80L)]]
  }
  genes <- genome$genes[gene_index, , drop = FALSE]
  genes$index <- gene_index
  genes$tss <- ifelse(genes$strand == "-", genes$end, genes$start)
  genes$display_label <- paste0(genes$gene_id, " (", genes$strand, ")")
  genes$visible_start <- pmax(genes$start, region$start)
  genes$visible_end <- pmin(genes$end, region$end)
  arrow_wing_width <- pmin(0.015 * (region$end - region$start),
                           0.33 * (genes$visible_end - genes$visible_start))
  genes$arrow_tip_x <- ifelse(genes$strand == "+",
                              genes$visible_end, genes$visible_start)
  genes$arrow_wing_x <- genes$arrow_tip_x +
    ifelse(genes$strand == "+", -arrow_wing_width, arrow_wing_width)
  if (nrow(genes)) {
    genes <- genes[order(genes$start), , drop = FALSE]
    genes$row <- seq_len(nrow(genes))
    genes$y <- 0.24 + (nrow(genes) - genes$row) * 0.33
    label_center <- (pmax(genes$start, region$start) +
                       pmin(genes$end, region$end)) / 2
    label_padding <- 0.06 * (region$end - region$start)
    genes$label_x <- pmin(pmax(label_center, region$start + label_padding),
                          region$end - label_padding)
  } else {
    genes$row <- integer()
    genes$y <- numeric()
    genes$label_x <- numeric()
  }
  gene_top <- if (nrow(genes)) max(genes$y) + 0.25 else 0.6
  link_base <- gene_top + 0.45
  peak_y <- gene_top + 1.5
  snp_base <- gene_top + 2.25
  snps$y <- snp_base + 0.07 +
    0.65 * pmin(ifelse(is.na(snps$neg_log10p), 0, snps$neg_log10p), 25) / 25
  annotation_y <- stats::setNames(
    snp_base + 1.15 + 0.64 * (rev(seq_along(annotation_keys)) - 1L),
    annotation_keys)
  annotation_rows <- lapply(annotation_keys, function(key) {
    intervals <- genome$annotations[[key]]
    intervals <- intervals[
      intervals$chr == region$chr & intervals$end >= region$start &
        intervals$start <= region$end, , drop = FALSE]
    original_count <- nrow(intervals)
    intervals$midpoint <- (pmax(intervals$start, region$start) +
                             pmin(intervals$end, region$end)) / 2
    intervals$display_count <- 1L
    if (nrow(intervals) > 2000L) {
      bin_width <- (region$end - region$start + 1) / 800
      bin <- pmin(799L, as.integer((intervals$midpoint - region$start) /
                                   bin_width))
      members <- split(seq_len(nrow(intervals)), bin)
      first <- vapply(members, `[[`, integer(1), 1L)
      counts <- lengths(members)
      starts <- vapply(members, function(index) min(intervals$start[index]),
                       integer(1))
      ends <- vapply(members, function(index) max(intervals$end[index]),
                     integer(1))
      intervals <- intervals[first, , drop = FALSE]
      intervals$start <- starts
      intervals$end <- ends
      intervals$display_count <- as.integer(counts)
      intervals$midpoint <- (starts + ends) / 2
    }
    intervals$track <- key
    intervals$y <- unname(annotation_y[[key]])
    label <- annotation_info$label[match(key, annotation_info$key)]
    intervals$hover_label <- paste0(
      label, ": ", intervals$chr, ":",
      format(intervals$start, big.mark = ","), "–",
      format(intervals$end, big.mark = ","),
      "<br>", ifelse(intervals$display_count == 1L,
                     paste0("Source interval: ", intervals$feature_id),
                     paste0("Display summary: ", intervals$display_count,
                            " source intervals")))
    list(data = intervals, count = original_count)
  })
  annotations <- if (length(annotation_rows))
    do.call(rbind, lapply(annotation_rows, `[[`, "data")) else
    data.frame(chr = character(), start = integer(), end = integer(),
               feature_id = character(), display_count = integer(),
               track = character(), y = numeric(),
               midpoint = numeric(), hover_label = character())
  coverage_low <- if (length(annotation_y)) max(annotation_y) + 0.9 else
    gene_top + 3.15
  profile_data$baseline <- profile_data$baseline + coverage_low - 3
  profile_data$y <- profile_data$y + coverage_low - 3
  exons <- genome$exons[
    genome$exons$chr == region$chr &
      genome$exons$end >= region$start &
      genome$exons$start <= region$end &
      genome$exons$gene_id %in% genes$gene_id,
    , drop = FALSE
  ]
  exons$y <- genes$y[match(exons$gene_id, genes$gene_id)]

  visible_links <- data.frame()
  all_link_count <- 0L
  if (isTRUE(show_links) && length(all_peak_index) &&
      length(all_gene_index)) {
    links <- readRDS(file.path(genome$dir,
                               paste0("links_chr", region$chr, ".rds")))
    all_gene_tss <- ifelse(genome$genes$strand[all_gene_index] == "-",
                           genome$genes$end[all_gene_index],
                           genome$genes$start[all_gene_index])
    all_visible_gene_index <- all_gene_index[
      all_gene_tss >= region$start & all_gene_tss <= region$end
    ]
    all_link_count <- sum(links$peak %in% all_peak_index &
                            links$gene %in% all_visible_gene_index)
    visible_gene_index <- genes$index[
      genes$tss >= region$start & genes$tss <= region$end
    ]
    keep <- links$peak %in% peaks$index &
      links$gene %in% visible_gene_index
    visible_links <- links[keep, , drop = FALSE]
    if (nrow(visible_links) > 80L) {
      rank <- order(abs(visible_links$correlation),
                    -visible_links$fdr, decreasing = TRUE)
      visible_links <- visible_links[rank[seq_len(80L)], , drop = FALSE]
    }
    if (nrow(visible_links)) {
      peak_rows <- match(visible_links$peak, peaks$index)
      gene_rows <- match(visible_links$gene, genes$index)
      visible_links$peak_x <- (peaks$start[peak_rows] + peaks$end[peak_rows]) / 2
      visible_links$peak_id <- paste0(peaks$chr[peak_rows], ":",
                                      peaks$start[peak_rows], "-",
                                      peaks$end[peak_rows])
      visible_links$gene_x <- genes$tss[gene_rows]
      visible_links$gene_id <- genes$gene_id[gene_rows]
      visible_links$direction <- ifelse(visible_links$correlation >= 0,
                                        "Positive link", "Negative link")
    }
  }
  arcs <- if (nrow(visible_links)) do.call(rbind, lapply(seq_len(nrow(visible_links)),
    function(i) {
      t <- seq(0, 1, length.out = 21L)
      data.frame(link = i,
                 x = visible_links$peak_x[[i]] +
                   (visible_links$gene_x[[i]] - visible_links$peak_x[[i]]) * t,
                 y = link_base + 0.54 * sin(pi * t),
                 direction = visible_links$direction[[i]])
    })) else data.frame(link = integer(), x = numeric(), y = numeric(),
                       direction = character())
  list(region = region, groups = groups, profiles = profile_data,
       max_signal = max_signal, peaks = peaks, all_peak_count = all_peak_count,
       snps = snps, all_snp_count = all_snp_count, snp_base = snp_base,
       annotations = annotations, annotation_y = annotation_y,
       all_annotation_count = sum(vapply(annotation_rows, `[[`, integer(1),
                                          "count")),
       annotation_info = annotation_info,
       genes = genes, all_gene_count = all_gene_count, exons = exons,
       links = visible_links, all_link_count = all_link_count, arcs = arcs,
       gene_top = gene_top, link_base = link_base, peak_y = peak_y,
       coverage_low = coverage_low,
       show_peaks = show_peaks, show_links = show_links)
}

genome_track_plot <- function(data, celltype_colors, tissue_colors) {
  n_groups <- nrow(data$groups)
  group_colors <- vapply(seq_len(n_groups), function(i) {
    group <- data$groups$label[[i]]
    color <- if (data$groups$type[[i]] == "Cell type")
      celltype_colors[[group]] else tissue_colors[[group]]
    if (is.null(color) || is.na(color)) "#9b6d4f" else color
  }, character(1))
  names(group_colors) <- data$groups$key
  colors <- c(group_colors, peak_class_palette,
              `Positive link` = "#b45339", `Negative link` = "#6d86a3")
  tick_values <- c(if (n_groups)
    n_groups - seq_len(n_groups) + data$coverage_low + 0.35 else numeric(),
    unname(data$annotation_y),
    data$snp_base + 0.38, data$peak_y,
    data$link_base + 0.25, data$gene_top / 2)
  tick_labels <- c(if (n_groups)
    paste0(data$groups$type, ": ", data$groups$label) else character(),
                   data$annotation_info$label[
                     match(names(data$annotation_y), data$annotation_info$key)],
                   "Trait-associated SNPs", "Peaks", "Peak–gene links", "Genes")
  plot <- ggplot2::ggplot() +
    ggplot2::scale_x_continuous(labels = function(x) format(x, big.mark = ",",
                                                         scientific = FALSE, trim = TRUE)) +
    ggplot2::scale_y_continuous(breaks = tick_values, labels = tick_labels) +
    ggplot2::coord_cartesian(xlim = c(data$region$start, data$region$end),
                             ylim = c(0, data$coverage_low + n_groups + 0.1),
                             expand = FALSE) +
    ggplot2::labs(x = paste0("Chromosome ", data$region$chr,
                              " · IRGSP-1.0 coordinate"), y = NULL,
                  subtitle = "1 bp insertion coverage · group CPM per base · same signal scale across tracks") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(color = "#51443e", size = 9),
                   axis.text.x = ggplot2::element_text(color = "#51443e"),
                   plot.margin = ggplot2::margin(16, 22, 16, 12),
                   legend.position = "bottom")
  if (nrow(data$profiles)) {
    plot <- plot +
      ggplot2::geom_hline(yintercept = unique(data$profiles$baseline),
                          color = "#e6d8cb", linewidth = 0.3) +
      ggplot2::geom_line(data = data$profiles,
                         ggplot2::aes(x = x, y = y, color = group,
                                      group = group),
                         linewidth = 0.5, show.legend = FALSE)
  }
  if (length(data$annotation_y)) {
    plot <- plot + ggplot2::geom_hline(yintercept = unname(data$annotation_y),
                                       color = "#eee2d7", linewidth = 0.25)
    for (key in names(data$annotation_y)) {
      intervals <- data$annotations[data$annotations$track == key, , drop = FALSE]
      if (!nrow(intervals)) next
      color <- data$annotation_info$color[
        match(key, data$annotation_info$key)]
      plot <- plot + suppressWarnings(ggplot2::geom_segment(
        data = intervals,
        ggplot2::aes(x = start, xend = end, y = y, yend = y,
                     text = hover_label),
        color = color, linewidth = 3, lineend = "butt",
        show.legend = FALSE))
      if (identical(key, "conserved")) {
        plot <- plot + suppressWarnings(ggplot2::geom_point(
          data = intervals,
          ggplot2::aes(x = midpoint, y = y, text = hover_label),
          color = color, size = 0.65, alpha = 0.8,
          show.legend = FALSE))
      }
    }
  }
  plot <- plot + ggplot2::geom_hline(yintercept = data$snp_base,
                                     color = "#e6d8cb", linewidth = 0.3)
  if (nrow(data$snps)) {
    plot <- plot + suppressWarnings(ggplot2::geom_point(
      data = data$snps,
      ggplot2::aes(x = pos, y = y, text = hover_label),
      color = "#7953a6", size = 1.5, alpha = 0.82,
      show.legend = FALSE))
  }
  if (isTRUE(data$show_peaks) && nrow(data$peaks)) {
    plot <- plot + suppressWarnings(ggplot2::geom_segment(
      data = data$peaks,
      ggplot2::aes(x = start, xend = end, y = data$peak_y, yend = data$peak_y,
                   color = display_class, text = hover_label),
      linewidth = 3.2, lineend = "butt"))
  }
  if (nrow(data$arcs)) {
    plot <- plot + ggplot2::geom_path(
      data = data$arcs,
      ggplot2::aes(x = x, y = y, group = link, color = direction),
      linewidth = 0.5, alpha = 0.65, show.legend = FALSE)
  }
  if (nrow(data$exons)) {
    plot <- plot + ggplot2::geom_segment(
      data = data$exons,
      ggplot2::aes(x = start, xend = end, y = y, yend = y),
      linewidth = 3, color = "#4b5553", lineend = "butt")
  }
  if (nrow(data$genes)) {
    plot <- plot + ggplot2::geom_segment(
      data = data$genes[data$genes$strand == "+", , drop = FALSE],
      ggplot2::aes(x = visible_start, xend = visible_end, y = y, yend = y),
      linewidth = 0.6, color = "#4b5553") +
      ggplot2::geom_segment(
        data = data$genes[data$genes$strand == "-", , drop = FALSE],
        ggplot2::aes(x = visible_end, xend = visible_start, y = y, yend = y),
        linewidth = 0.6, color = "#4b5553") +
      ggplot2::geom_segment(
        data = data$genes,
        ggplot2::aes(x = arrow_wing_x, xend = arrow_tip_x,
                     y = y + 0.055, yend = y),
        linewidth = 0.65, color = "#4b5553") +
      ggplot2::geom_segment(
        data = data$genes,
        ggplot2::aes(x = arrow_wing_x, xend = arrow_tip_x,
                     y = y - 0.055, yend = y),
        linewidth = 0.65, color = "#4b5553")
  }
  if (nrow(data$genes)) {
    plot <- plot + ggplot2::geom_text(
      data = data$genes,
      ggplot2::aes(x = label_x, y = y + 0.12,
                   label = display_label),
      size = 2.4, color = "#35413e", check_overlap = FALSE)
  }
  plot + ggplot2::scale_color_manual(
    values = colors, breaks = names(peak_class_palette),
    drop = FALSE, name = "Peak class") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 2, byrow = TRUE))
}

load_scatac_matrix_data <- function() {
  if (is.null(scatac)) return(NULL)
  data_dir <- file.path(scatac$dir, "matrices")
  manifest_path <- file.path(data_dir, "manifest.rds")
  if (!file.exists(manifest_path)) return(NULL)
  manifest <- readRDS(manifest_path)
  keys <- names(manifest$feature_counts)
  features <- stats::setNames(lapply(keys, function(key) {
    readRDS(file.path(data_dir, paste0(key, "_features.rds")))
  }), keys)
  stopifnot(manifest$n_cells == nrow(scatac$cells),
            all(vapply(keys, function(key) nrow(features[[key]]) ==
                         manifest$feature_counts[[key]], logical(1))))
  list(dir = data_dir, manifest = manifest, features = features)
}

scatac_matrices <- load_scatac_matrix_data()

find_atac_gene_score <- function(query) {
  if (is.null(scatac_matrices) || length(query) != 1L || is.na(query)) return(NULL)
  features <- scatac_matrices$features$gene_scores
  ids <- features$name
  index <- match(toupper(trimws(query)), toupper(ids))
  if (is.na(index) && "symbol" %in% names(features)) {
    index <- match(toupper(trimws(query)), toupper(features$symbol))
  }
  if (is.na(index)) NULL else ids[[index]]
}

atac_cell_value_path <- function(matrix_key, feature) {
  if (is.null(scatac_matrices) || length(feature) != 1L || is.na(feature)) {
    return(NULL)
  }
  directory <- switch(matrix_key,
                      gene_scores = "gene_score_cells",
                      motif_z = "motif_cells",
                      peak_counts = "peak_cells",
                      NULL)
  if (is.null(directory)) return(NULL)
  directory <- file.path(scatac_matrices$dir, directory)
  manifest_path <- file.path(directory, "manifest.rds")
  if (!file.exists(manifest_path)) return(NULL)
  manifest <- readRDS(manifest_path)
  index <- match(feature, manifest$features)
  if (is.na(index) || manifest$n_cells != nrow(scatac$cells)) return(NULL)
  file_name <- if (!is.null(manifest$files)) manifest$files[[index]] else
    sprintf("motif_%03d.rds", index)
  path <- file.path(directory, file_name)
  if (file.exists(path)) path else NULL
}

load_scatac_all_cells <- function() {
  if (is.null(scatac_matrices)) return(NULL)
  directories <- c(gene_scores = "gene_score_all_cells",
                   peak_counts = "peak_all_cells")
  lapply(directories, function(directory) {
    data_dir <- file.path(scatac_matrices$dir, directory)
    manifest_path <- file.path(data_dir, "manifest.rds")
    if (!file.exists(manifest_path)) return(NULL)
    manifest <- readRDS(manifest_path)
    stopifnot(manifest$n_cells == nrow(scatac$cells),
              length(manifest$features) == length(manifest$files),
              length(manifest$features) == length(manifest$rows),
              length(manifest$cell_order) == nrow(scatac$cells),
              !anyDuplicated(manifest$features))
    list(dir = data_dir, manifest = manifest)
  })
}

scatac_all_cells <- load_scatac_all_cells()

atac_all_cell_value_location <- function(matrix_key, feature) {
  if (is.null(scatac_all_cells) || length(matrix_key) != 1L ||
      is.na(matrix_key) || length(feature) != 1L || is.na(feature)) return(NULL)
  data <- scatac_all_cells[[matrix_key]]
  if (is.null(data)) return(NULL)
  index <- match(feature, data$manifest$features)
  if (is.na(index)) return(NULL)
  path <- file.path(data$dir, data$manifest$files[[index]])
  if (!file.exists(path)) return(NULL)
  list(path = path, row = data$manifest$rows[[index]],
       cell_order = data$manifest$cell_order)
}

read_atac_cell_values <- function(matrix_key, feature) {
  location <- atac_all_cell_value_location(matrix_key, feature)
  if (!is.null(location)) {
    block <- readRDS(location$path)
    return(as.numeric(block[location$row, location$cell_order]))
  }
  path <- atac_cell_value_path(matrix_key, feature)
  if (is.null(path)) return(NULL)
  readRDS(path)
}

atac_activity_colors <- function(values, matrix_key) {
  if (identical(matrix_key, "motif_z")) {
    upper <- max(abs(stats::quantile(values, c(0.01, 0.99), na.rm = TRUE)), 0.01)
    list(colors = c("#3f6784", "#f7f1e8", "#b75b3f"),
         limits = c(-upper, upper), label = "Motif z-score")
  } else {
    upper <- max(stats::quantile(values, 0.99, na.rm = TRUE), 0.01)
    list(colors = c("#f3eee7", "#dfaa79", "#a64d31"),
         limits = c(0, upper),
         label = if (identical(matrix_key, "gene_scores")) "Gene score" else
           "Peak insertions")
  }
}

find_rna_gene <- function(query) {
  if (is.null(scrna) || length(query) != 1L || is.na(query) ||
      !nzchar(trimws(query))) return(NULL)
  query <- toupper(trimws(query))
  gene_index <- match(query, toupper(scrna$genes$gene_id))
  if (is.na(gene_index)) {
    gene_index <- match(query, toupper(scrna$genes$symbol))
  }
  if (is.na(gene_index)) return(NULL)
  list(index = gene_index,
       gene_id = scrna$genes$gene_id[gene_index],
       symbol = scrna$genes$symbol[gene_index])
}

read_rna_expression <- function(gene_index) {
  block_size <- scrna$manifest$block_size
  block <- (gene_index - 1L) %/% block_size + 1L
  row <- (gene_index - 1L) %% block_size + 1L
  shard <- readRDS(file.path(scrna$dir, sprintf("counts_%03d.rds", block)))
  counts <- as.numeric(shard[row, ])
  log1p(counts / scrna$cells$n_count * 10000)
}

summarize_rna_groups <- function(data, group_column) {
  groups <- split(seq_len(nrow(data)), data[[group_column]])
  summary <- data.frame(
    group = names(groups),
    mean = vapply(groups, function(i) mean(data$expression[i]), numeric(1)),
    percent = vapply(groups, function(i) mean(data$expression[i] > 0) * 100, numeric(1)),
    stringsAsFactors = FALSE
  )
  summary[order(summary$mean, summary$group), , drop = FALSE]
}

rna_group_plot <- function(data, group_column, plot_type, colors) {
  summary <- summarize_rna_groups(data, group_column)
  group_levels <- summary$group
  group_name <- if (identical(group_column, "cell_type")) "Cell type" else "Tissue"
  theme <- ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(color = "#51443e"),
    axis.text.x = ggplot2::element_text(color = "#51443e"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.direction = "horizontal",
    plot.margin = ggplot2::margin(12, 14, 12, 8)
  )

  if (identical(plot_type, "dot")) {
    summary$group <- factor(summary$group, levels = group_levels)
    ggplot2::ggplot(summary, ggplot2::aes(x = mean, y = group)) +
      ggplot2::geom_point(ggplot2::aes(size = percent, color = mean)) +
      ggplot2::scale_size_continuous(name = "% expressing", limits = c(0, 100),
                                     range = c(1.8, 8)) +
      ggplot2::scale_color_gradientn(colors = colors, name = "Mean expression") +
      ggplot2::guides(color = ggplot2::guide_colorbar(direction = "horizontal", order = 1),
                      size = ggplot2::guide_legend(direction = "horizontal", nrow = 1,
                                                   order = 2)) +
      ggplot2::labs(x = "Mean log-normalized expression",
                    subtitle = paste("Each dot represents one", tolower(group_name))) +
      theme
  } else {
    data$group <- factor(data[[group_column]], levels = group_levels)
    ggplot2::ggplot(data, ggplot2::aes(x = expression, y = group)) +
      ggplot2::geom_violin(scale = "width", trim = TRUE,
                           fill = colors[[3]], color = "#76574a", linewidth = 0.25,
                           orientation = "y") +
      ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.2,
                            color = "#352b27") +
      ggplot2::labs(x = "Log-normalized expression",
                    subtitle = paste("Per-cell distribution by", tolower(group_name))) +
      theme
  }
}

atac_violin_plot <- function(data, group_column, palette, matrix_key) {
  groups <- split(data$value, data[[group_column]])
  means <- vapply(groups, mean, numeric(1))
  levels <- names(sort(means))
  data$group <- factor(data[[group_column]], levels = levels)
  unit_label <- switch(matrix_key,
                       gene_scores = "Gene score (NormCounts)",
                       motif_z = "Motif deviation z-score",
                       peak_counts = "Peak insertions per cell")
  group_label <- if (identical(group_column, "cell_type")) "cell type" else "tissue"
  ggplot2::ggplot(data, ggplot2::aes(x = value, y = group, fill = group)) +
    ggplot2::geom_vline(xintercept = 0, color = "#c9b8ab", linewidth = 0.3) +
    ggplot2::geom_violin(scale = "width", trim = TRUE,
                         color = "#76574a", linewidth = 0.25,
                         orientation = "y") +
    ggplot2::stat_summary(fun = stats::median, geom = "point", size = 1.2,
                          color = "#352b27") +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::labs(x = unit_label, y = NULL,
                  subtitle = paste("Per-cell distribution by", group_label,
                                   "·", format(nrow(data), big.mark = ","), "cells")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(color = "#51443e"),
                   axis.text.x = ggplot2::element_text(color = "#51443e"),
                   plot.margin = ggplot2::margin(12, 14, 12, 8))
}

aligned_rna_group_grob <- function(plot) {
  grob <- ggplot2::ggplotGrob(plot)
  axis_column <- unique(grob$layout$l[grob$layout$name == "axis-l"])
  if (length(axis_column) != 1L) stop("Could not locate the group-label column.")
  grob$widths[axis_column] <- grid::unit(2.1, "in")
  grob
}

empty_rna_group_grob <- function() {
  ggplot2::ggplotGrob(
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0,
                        label = "No cells match the selected filters.",
                        color = "#51443e", size = 4) +
      ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
      ggplot2::theme_void()
  )
}

atlas_tsne_export_plot <- function(cells, mode, palette, active_type = NULL,
                                 expression = NULL, colors = NULL, limits = NULL,
                                 legend_title = "Cell type",
                                 highlight_cells = NULL,
                                 expression_label = "Expression") {
  cells$cell_type <- factor(cells$cell_type, levels = names(palette))
  plot <- ggplot2::ggplot(cells, ggplot2::aes(x = tsne_1, y = tsne_2)) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "t-SNE 1", y = "t-SNE 2") +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      aspect.ratio = 1,
      legend.text = ggplot2::element_text(size = 8),
      legend.title = ggplot2::element_text(size = 9)
    )

  if (identical(mode, "expression")) {
    cells$display_expression <- pmin(pmax(expression, limits[[1]]), limits[[2]])
    if (!is.null(highlight_cells)) {
      stopifnot(is.logical(highlight_cells), length(highlight_cells) == nrow(cells),
                !anyNA(highlight_cells))
      background <- !highlight_cells
      plot <- plot +
        ggplot2::geom_point(data = cells[background, , drop = FALSE],
                            color = "#999999", size = 0.5, alpha = 0.58)
      cells <- cells[!background, , drop = FALSE]
    }
    if (!nrow(cells)) return(plot)
    plot +
      ggplot2::geom_point(data = cells,
                          mapping = ggplot2::aes(color = display_expression),
                          size = 0.5, alpha = if (is.null(highlight_cells)) 0.78 else 0.9) +
      ggplot2::scale_color_gradientn(colors = colors, limits = limits,
                                     name = expression_label)
  } else if (is.null(active_type)) {
    plot +
      ggplot2::geom_point(ggplot2::aes(color = cell_type), size = 0.5,
                          alpha = 0.72) +
      ggplot2::scale_color_manual(values = palette, name = legend_title) +
      ggplot2::guides(color = ggplot2::guide_legend(
        override.aes = list(size = 2.5, alpha = 1)))
  } else {
    background <- cells$cell_type != active_type
    plot +
      ggplot2::geom_point(data = cells[background, , drop = FALSE],
                          color = "#999999", size = 0.5, alpha = 0.58) +
      ggplot2::geom_point(data = cells[!background, , drop = FALSE],
                          mapping = ggplot2::aes(color = cell_type),
                          size = 0.5, alpha = 0.9) +
      ggplot2::scale_color_manual(values = palette[active_type], name = legend_title) +
      ggplot2::guides(color = ggplot2::guide_legend(
        override.aes = list(size = 2.5, alpha = 1)))
  }
}

plot_export_controls <- function(format_id, download_id, width_id, height_id,
                                 default_width, default_height) {
  tags$div(
    class = "plot-export-controls",
    numericInput(width_id, "Width (cm)", value = default_width,
                 min = 5, max = 60, step = 0.5, width = "92px"),
    numericInput(height_id, "Height (cm)", value = default_height,
                 min = 5, max = 60, step = 0.5, width = "92px"),
    selectInput(format_id, label = "Format",
                choices = c("PDF" = "pdf", "PNG" = "png", "JPG" = "jpg"),
                selected = "pdf", width = "82px"),
    downloadButton(download_id, "Download", class = "plot-download-button")
  )
}

plot_export_format <- function(value) {
  if (length(value) == 1L && !is.na(value) && value %in% c("pdf", "png", "jpg")) {
    value
  } else {
    "pdf"
  }
}

save_plot_export <- function(plot, file, format, width, height) {
  if (length(width) != 1L || length(height) != 1L ||
      !is.finite(width) || !is.finite(height) ||
      width < 5 || height < 5 || width > 60 || height > 60) {
    stop("Export width and height must each be between 5 and 60 cm.")
  }
  device <- switch(plot_export_format(format), pdf = "pdf", png = "png", jpg = "jpeg")
  ggplot2::ggsave(file, plot = plot, device = device, width = width,
                  height = height, units = "cm", dpi = 300, bg = "white")
}

page_intro <- function(eyebrow, title, description) {
  tags$div(
    class = "page-intro",
    tags$span(class = "eyebrow", eyebrow),
    tags$h1(title),
    if (!is.null(description) && nzchar(description)) tags$p(description)
  )
}

empty_view <- function(label, title, description, class_name = "") {
  tags$div(
    class = paste("empty-view", class_name),
    tags$span(class = "empty-marker", "◇"),
    tags$span(class = "eyebrow", label),
    tags$h3(title),
    tags$p(description)
  )
}

track_slot <- function(index, title, description, class_name = "") {
  tags$div(
    class = paste("track-slot", class_name),
    tags$div(class = "track-label", tags$span(class = "track-index", index), title),
    tags$div(class = "track-placeholder", description)
  )
}

parse_home_query <- function(value) {
  value <- trimws(value)
  if (grepl("^Os(0[1-9]|1[0-2])g[0-9]{7}$", value, ignore.case = TRUE)) {
    return(list(kind = "gene", value = value, label = value))
  }

  parts <- regmatches(
    value,
    regexec("^(?:chr)?(0?[1-9]|1[0-2]):([0-9,]+)-([0-9,]+)$", value,
            ignore.case = TRUE, perl = TRUE)
  )[[1]]
  if (length(parts) == 4L) {
    chromosome <- as.integer(parts[2])
    start <- as.numeric(gsub(",", "", parts[3], fixed = TRUE))
    end <- as.numeric(gsub(",", "", parts[4], fixed = TRUE))
    if (is.finite(start) && is.finite(end) && start >= 1 && end > start) {
      region <- paste0(chromosome, ":", sprintf("%.0f", start), "-", sprintf("%.0f", end))
      label <- paste0("Chr ", chromosome, ": ", format(start, big.mark = ",", scientific = FALSE),
                      "–", format(end, big.mark = ",", scientific = FALSE))
      return(list(kind = "region", value = region, label = label))
    }
  }
  NULL
}

home_result_card <- function(index, title, description, preview, state, button_id, button_label) {
  status <- switch(
    state,
    available = "Available",
    unavailable = "Not found in atlas",
    pending = "Data pending",
    not_applicable = "Gene ID needed"
  )
  tags$article(
    class = paste("result-card", paste0("is-", state)),
    tags$div(class = "result-card-top", tags$span(class = "card-index", index),
             tags$span(class = "result-status", status)),
    tags$h3(title),
    tags$p(description),
    tags$div(class = "result-preview", tags$span("◇"), preview),
    actionButton(
      button_id, button_label,
      class = if (identical(state, "available")) "btn-primary-app" else "btn-muted-app",
      disabled = if (identical(state, "available")) NULL else "disabled"
    )
  )
}

guide_screenshot <- function(file_name, alt_text) {
  path <- paste0("guide/", file_name)
  tags$figure(
    class = "guide-screenshot",
    tags$a(href = path, target = "_blank", rel = "noopener noreferrer",
           tags$img(src = path, alt = alt_text, loading = "lazy")),
    tags$figcaption("Click image to enlarge")
  )
}

ui <- navbarPage(
  title = tags$span(class = "app-brand", "RICE", tags$span("NUCLEUS ATLAS")),
  id = "page",
  collapsible = TRUE,
  header = tags$head(
    tags$meta(name = "viewport", content = "width=device-width, initial-scale=1"),
    tags$link(rel = "stylesheet", type = "text/css",
              href = paste0("style.css?v=", as.integer(file.info("www/style.css")$mtime))),
    tags$script(htmltools::HTML(
      "document.addEventListener('keydown', function (event) {
         if (event.target && event.target.id === 'home_query' && event.key === 'Enter') {
           event.preventDefault();
           document.getElementById('home_search').click();
         }
       });"
    ))
  ),

  tabPanel(
    title = "Home", value = "home",
    tags$main(
      class = "site-shell home-shell",
      tags$section(
        class = "hero",
        tags$div(
          class = "hero-copy",
          tags$span(class = "eyebrow", "RICE SINGLE-NUCLEUS ATLAS"),
          tags$h1("Explore expression and chromatin accessibility together."),
          tags$p(
            "A focused interface for examining cell identities, snRNA-seq gene expression,",
            " snATAC-seq accessible regions, peak annotations, and peak–gene links."
          ),
          tags$div(
            class = "home-search",
            textInput("home_query", "Search by RAPDB gene ID or genomic region",
                      placeholder = "Os12g0291100  or  1:100000-120000"),
            actionButton("home_search", "Search atlas", class = "btn-primary-app")
          )
        ),
        tags$div(
          class = "hero-figure",
          tags$img(
            src = "sampling-tissues.png",
            alt = "Rice sampling scheme with snRNA-seq and snATAC-seq atlas views"
          )
        )
      ),
      uiOutput("home_results"),
      tags$section(
        class = "home-note",
        tags$span(class = "eyebrow", "HOW TO EXPLORE"),
        tags$p("Search a RAPDB gene ID to compare expression and accessibility, or enter a genomic interval to inspect chromatin accessibility."),
        actionLink("home_guide", "Read the guide →")
      )
    )
  ),

  tabPanel(
    title = "snRNA-seq Atlas", value = "rna",
    tags$main(
      class = "site-shell workspace-shell",
      page_intro(
        "01 / TRANSCRIPTOME", "snRNA-seq Atlas",
        "Explore cell-type annotations and gene expression in a t-SNE view."
      ),
      tags$div(
        class = "workspace-grid",
        tags$aside(
          class = "control-panel",
          tags$div(class = "panel-heading", tags$h2("Explore"), tags$p("Choose a view and enter a gene.")),
          textInput("rna_gene", "Gene ID or symbol", placeholder = "Enter a gene to search"),
          conditionalPanel(
            "input.rna_color !== 'expression'",
            selectInput("rna_tsne_tissue", "Highlight tissue on t-SNE",
                        choices = c("All tissues" = "all"))
          ),
          radioButtons(
            "rna_color", "Color t-SNE by",
            choices = c("Cell type" = "celltype", "Tissue" = "tissue",
                        "Gene expression" = "expression"),
            selected = "celltype"
          ),
          tags$p(class = "small-label", "GENE EXPRESSION CELL FILTERS"),
          selectizeInput("rna_tissue", "Tissues", choices = NULL,
                         multiple = TRUE,
                         options = list(placeholder = "All tissues")),
          selectizeInput("rna_celltype_filter", "Cell types", choices = NULL,
                         multiple = TRUE,
                         options = list(placeholder = "All cell types")),
          tags$p(class = "small-label",
                 "Leave either filter empty for all. Multiple choices within a filter are combined; tissue and cell-type filters intersect. Click Update view to apply the gene and filters together."),
          actionButton("rna_search", "Update view", class = "btn-primary-app full-width"),
          tags$div(class = "panel-divider"),
          tags$p(class = "small-label", "CROSS-MODALITY"),
          actionButton("rna_to_atac", "View this gene in snATAC-seq →", class = "btn-text-app")
        ),
        tags$div(
          class = "primary-column",
          tags$section(
            class = "visual-panel expression-panel",
            tags$div(
              class = "visual-heading",
              tags$div(tags$span(class = "eyebrow", "GENE EXPRESSION"),
                       tags$h2("Expression across groups")),
              radioButtons("rna_group_plot_type", NULL,
                           choices = c("Violin plot" = "violin", "Dot plot" = "dot"),
                           selected = "violin", inline = TRUE)
            ),
            tags$p(class = "expression-plot-note",
                   "Plots use cells matching the tissue and cell-type filters. Dot size shows the percentage of expressing cells."),
            tags$div(
              class = "expression-plot-grid",
              tags$div(class = "expression-plot-card",
                       tags$div(class = "expression-card-heading",
                                tags$h3("By cell type"),
                                plot_export_controls("rna_celltype_export_format",
                                                     "rna_celltype_download",
                                                     "rna_celltype_export_width",
                                                     "rna_celltype_export_height", 23, 23)),
                       plotOutput("rna_celltype_group_plot", height = "560px")),
              tags$div(class = "expression-plot-card",
                       tags$div(class = "expression-card-heading",
                                tags$h3("By tissue"),
                                plot_export_controls("rna_tissue_export_format",
                                                     "rna_tissue_download",
                                                     "rna_tissue_export_width",
                                                     "rna_tissue_export_height", 23, 13)),
                       plotOutput("rna_tissue_group_plot", height = "560px"))
            )
          ),
          tags$section(
            class = "visual-panel tsne-panel",
            tags$div(
              class = "visual-heading",
              tags$div(tags$span(class = "eyebrow", "CELL MAP"), tags$h2("t-SNE")),
              tags$div(class = "plot-heading-actions",
                       tags$span(class = "view-status",
                                 textOutput("rna_data_status", inline = TRUE)),
                       plot_export_controls("rna_tsne_export_format", "rna_tsne_download",
                                            "rna_tsne_export_width", "rna_tsne_export_height",
                                            23, 20))
            ),
            conditionalPanel(
              "input.rna_color === 'expression'",
              tags$div(
                class = "expression-scale-controls rna-tsne-scale-controls",
                tags$p(class = "small-label", "EXPRESSION COLOR SCALE"),
                tags$div(
                  class = "rna-tsne-scale-grid",
                  tags$div(
                    class = "rna-tsne-palette-controls",
                    colourpicker::colourInput("rna_color_low", "Low", value = "#dedbd8"),
                    colourpicker::colourInput("rna_color_mid", "Middle", value = "#ebc49c"),
                    colourpicker::colourInput("rna_color_high", "High", value = "#a95136")
                  ),
                  tags$div(
                    class = "rna-tsne-range-controls",
                    radioButtons("rna_range_mode", "Color bar range",
                                 choices = c("Auto" = "auto", "Manual" = "manual"),
                                 selected = "auto", inline = TRUE),
                    conditionalPanel(
                      "input.rna_range_mode === 'manual'",
                      tags$div(
                        class = "expression-range-fields",
                        numericInput("rna_color_min", "Min", value = 0, min = 0, step = 0.1),
                        numericInput("rna_color_max", "Max", value = 4, min = 0, step = 0.1)
                      )
                    )
                  )
                )
              )
            ),
            uiOutput("rna_map"),
            tags$p(class = "tsne-highlight-status",
                   textOutput("rna_tsne_highlight_status", inline = TRUE))
          ),
          tags$div(
            class = "detail-grid",
            tags$section(
              class = "detail-panel",
              tags$span(class = "eyebrow", "SELECTION"),
              tags$h3("Cell details"),
              uiOutput("rna_cell_details")
            ),
            tags$section(
              class = "detail-panel",
              tags$span(class = "eyebrow", "EXPRESSION"),
              tags$h3("Expression by cell type"),
              uiOutput("rna_expression_summary")
            )
          )
        )
      )
    )
  ),

  tabPanel(
    title = "snATAC-seq Browser", value = "atac",
    tags$main(
      class = "site-shell workspace-shell",
      page_intro(
        "02 / CHROMATIN", "snATAC-seq Browser",
        "Inspect snATAC-seq cell annotations, then compare accessibility across tissues or cell types."
      ),
      tags$div(
        class = "workspace-grid atac-grid",
        tags$aside(
          class = "control-panel",
          tags$div(class = "panel-heading", tags$h2("Navigate"), tags$p("Search a gene or genomic interval.")),
          textInput("atac_locus", "Gene ID, symbol, or locus", placeholder = "e.g. gene or chromosome:start-end"),
          actionButton("atac_search", "Search gene or locus", class = "btn-primary-app full-width"),
          tags$div(class = "panel-divider"),
          tags$p(class = "small-label", "snATAC-seq CELL MAP"),
          selectInput("atac_tsne_tissue", "Highlight tissue on t-SNE",
                      choices = c("All tissues" = "all")),
          radioButtons("atac_tsne_color", "Color t-SNE by",
                       choices = c("Cell type" = "celltype", "Tissue" = "tissue"),
                       selected = "celltype"),
          tags$div(class = "panel-divider"),
          tags$p(class = "small-label", "CROSS-MODALITY"),
          actionButton("atac_to_rna", "View this gene in snRNA-seq →", class = "btn-text-app")
        ),
        tags$div(
          class = "primary-column",
          tags$section(
            class = "visual-panel atac-tsne-panel",
            tags$div(
              class = "visual-heading",
              tags$div(tags$span(class = "eyebrow", "snATAC-seq CELL MAP"), tags$h2("t-SNE")),
              tags$div(class = "plot-heading-actions",
                       tags$span(class = "view-status",
                                 textOutput("atac_data_status", inline = TRUE)),
                       plot_export_controls("atac_tsne_export_format", "atac_tsne_download",
                                            "atac_tsne_export_width", "atac_tsne_export_height",
                                            23, 20))
            ),
            uiOutput("atac_map"),
            tags$p(class = "tsne-highlight-status",
                   textOutput("atac_tsne_highlight_status", inline = TRUE)),
            tags$div(class = "atac-cell-details", uiOutput("atac_cell_details"))
          ),
          tags$section(
            class = "visual-panel atac-activity-panel",
            tags$div(
              class = "visual-heading",
              tags$div(tags$span(class = "eyebrow", "snATAC-seq MATRICES"),
                       tags$h2("Feature activity")),
              conditionalPanel(
                "input.atac_activity_view === 'tsne'",
                plot_export_controls("atac_activity_export_format",
                                     "atac_activity_download",
                                     "atac_activity_export_width",
                                     "atac_activity_export_height", 23, 20)
              )
            ),
            tags$p(class = "expression-plot-note",
                   "Search a gene, TF motif, or peak. Filter cells for the t-SNE and compare their distributions by cell type and tissue."),
            selectInput("atac_activity_matrix", "Data matrix",
                        choices = c("Gene score" = "gene_scores",
                                    "TF motif activity (z-score)" = "motif_z",
                                    "Peak accessibility" = "peak_counts")),
            selectizeInput("atac_activity_feature", "Gene ID, motif, or peak interval",
                           choices = NULL,
                           options = list(placeholder = "Type to search a feature")),
            tags$div(
              class = "atac-activity-settings",
              tags$div(
                class = "atac-filter-controls",
                tags$p(class = "small-label", "snATAC-seq FEATURE CELL FILTERS"),
                selectizeInput("atac_activity_tissue_filter", "Tissues",
                               choices = NULL, multiple = TRUE,
                               options = list(placeholder = "All tissues")),
                selectizeInput("atac_activity_celltype_filter", "Cell types",
                               choices = NULL, multiple = TRUE,
                               options = list(placeholder = "All cell types")),
                tags$p(class = "expression-plot-note",
                       "Leave a filter empty for all. Selections within a filter are combined; the two filters intersect. Click Apply filters to update both activity views."),
                actionButton("atac_apply_activity_filters", "Apply filters",
                             class = "btn-primary-app")
              ),
              conditionalPanel(
                "input.atac_activity_view === 'tsne'",
                tags$div(
                  class = "expression-scale-controls atac-scale-controls",
                  tags$p(class = "small-label", "snATAC-seq t-SNE COLOR SCALE"),
                  colourpicker::colourInput("atac_activity_color_low", "Low", value = "#f3eee7"),
                  colourpicker::colourInput("atac_activity_color_mid", "Middle", value = "#dfaa79"),
                  colourpicker::colourInput("atac_activity_color_high", "High", value = "#a64d31"),
                  radioButtons("atac_activity_range_mode", "Color bar range",
                               choices = c("Auto" = "auto", "Manual" = "manual"),
                               selected = "auto", inline = TRUE),
                  conditionalPanel(
                    "input.atac_activity_range_mode === 'manual'",
                    tags$div(
                      class = "expression-range-fields",
                      numericInput("atac_activity_color_min", "Min", value = 0, step = 0.1),
                      numericInput("atac_activity_color_max", "Max", value = 1, step = 0.1)
                    )
                  )
                )
              )
            ),
            radioButtons("atac_activity_view", "Display as",
                         choices = c("t-SNE" = "tsne", "Violin plots" = "violin"),
                         selected = "tsne", inline = TRUE),
            tags$p(class = "expression-plot-note",
                   textOutput("atac_activity_status", inline = TRUE)),
            conditionalPanel("input.atac_activity_view === 'tsne'",
                             plotly::plotlyOutput("atac_activity_tsne", height = "680px")),
            conditionalPanel(
              "input.atac_activity_view === 'violin'",
              tags$div(
                class = "expression-plot-grid",
                tags$div(class = "expression-plot-card",
                         tags$div(class = "expression-card-heading",
                                  tags$h3("By cell type"),
                                  plot_export_controls("atac_celltype_export_format",
                                                       "atac_celltype_download",
                                                       "atac_celltype_export_width",
                                                       "atac_celltype_export_height", 23, 23)),
                         plotOutput("atac_celltype_violin", height = "720px")),
                tags$div(class = "expression-plot-card",
                         tags$div(class = "expression-card-heading",
                                  tags$h3("By tissue"),
                                  plot_export_controls("atac_tissue_export_format",
                                                       "atac_tissue_download",
                                                       "atac_tissue_export_width",
                                                       "atac_tissue_export_height", 23, 13)),
                         plotOutput("atac_tissue_violin", height = "420px"))
              )
            )
          ),
          tags$section(
            class = "visual-panel genome-panel",
            tags$div(
              class = "visual-heading",
              tags$div(tags$span(class = "eyebrow", "GENOME VIEW"), tags$h2("Accessibility tracks")),
              plot_export_controls("atac_genome_export_format", "atac_genome_download",
                                   "atac_genome_export_width", "atac_genome_export_height",
                                   28, 45)
            ),
            tags$div(
              class = "genome-locus-search",
              textInput("atac_genome_locus", "Locus range",
                        placeholder = "e.g. 1:100000-120000"),
              actionButton("atac_genome_search", "Go to locus",
                           class = "btn-primary-app")
            ),
            tags$div(
              class = "genome-track-controls",
              tags$p(class = "small-label", "GENOME COVERAGE TRACKS"),
              tags$div(
                class = "genome-track-filter-grid",
                radioButtons("atac_track_grouping", "Group tracks by",
                             choices = c("Cell types" = "celltype", "Tissues" = "tissue"),
                             selected = "celltype", inline = TRUE),
                conditionalPanel(
                  "input.atac_track_grouping === 'celltype'",
                  selectizeInput("atac_track_celltypes", "Cell types",
                                 choices = NULL, multiple = TRUE,
                                 options = list(placeholder = "Select cell types"))
                ),
                conditionalPanel(
                  "input.atac_track_grouping === 'tissue'",
                  selectizeInput("atac_track_tissues", "Tissues",
                                 choices = NULL, multiple = TRUE,
                                 options = list(placeholder = "All tissues"))
                )
              ),
              tags$p(class = "expression-plot-note",
                     "Five cell types are shown by default for faster loading. Change the selection and click Apply filters; an empty selection shows every track in the chosen group."),
              selectizeInput("atac_annotation_tracks", "Reference annotation tracks",
                             choices = NULL, multiple = TRUE,
                             options = list(placeholder = "Select conserved or histone-mark tracks")),
              tags$p(class = "expression-plot-note",
                     "All six reference annotation tracks are shown by default. Clear the selection to hide them, then click Apply filters."),
              actionButton("atac_apply_track_filters", "Apply filters",
                           class = "btn-primary-app"),
              tags$div(class = "genome-track-layers",
                       checkboxInput("atac_show_peaks", "Show annotated peaks", value = TRUE),
                       checkboxInput("atac_show_links", "Show peak–gene links", value = TRUE))
            ),
            tags$div(
              class = "genome-ruler",
              textOutput("atac_genome_position", inline = TRUE),
              tags$span("Drag to zoom · double-click to reset")
            ),
            tags$p(class = "expression-plot-note",
                   "Base-resolution insertion coverage; values are normalized to insertions per million within each group. Wide views are summarized only for display."),
            tags$p(class = "expression-plot-note",
                   "Conserved elements and five histone-mark interval sets are shown by chromosome and genomic position. The SNP track shows trait-associated variants from Supplementary Table 16. SNP point height represents −log10(P), capped at 25 for display; hover for exact values and annotations."),
            uiOutput("atac_genome_plot_ui"),
            tags$p(class = "expression-plot-note",
                   textOutput("atac_genome_summary", inline = TRUE))
          ),
          tags$div(
            class = "detail-grid",
            tags$section(
              class = "detail-panel",
              tags$span(class = "eyebrow", "SELECTION"),
              tags$h3("Peak classification"),
              uiOutput("atac_genome_region_details"),
              selectizeInput("atac_peak_focus", "Inspect a peak",
                             choices = NULL,
                             options = list(placeholder = "Search an interval in this view")),
              uiOutput("atac_genome_peak_details")
            ),
            tags$section(
              class = "detail-panel",
              tags$span(class = "eyebrow", "ASSOCIATION"),
              tags$h3("Peak–gene pairs"),
              uiOutput("atac_genome_link_details")
            )
          )
        )
      )
    )
  ),

  tabPanel(
    title = "Downloads", value = "downloads",
    tags$main(
      class = "site-shell guide-shell",
      page_intro("DATA", "Download atlas data",
                 "Downloads follow the gene, feature, cell filters, tracks, and locus currently selected in the atlas."),
      tags$section(
        class = "download-grid",
        tags$article(
          class = "download-card",
          tags$span(class = "eyebrow", "snRNA-seq"),
          tags$h2("snRNA-seq gene expression and metadata"),
          tags$p("Export the current gene's raw counts and log-normalized expression for cells matching the applied snRNA-seq tissue and cell-type filters."),
          uiOutput("download_rna_selection"),
          downloadButton("download_rna_expression", "Download selected snRNA-seq expression (CSV)",
                         class = "btn-primary-app"),
          downloadButton("download_rna_metadata", "Download matching snRNA-seq metadata (CSV)",
                         class = "btn-primary-app"),
          actionLink("download_go_rna", "Choose a gene in snRNA-seq Atlas →")
        ),
        tags$article(
          class = "download-card",
          tags$span(class = "eyebrow", "snATAC-seq"),
          tags$h2("snATAC-seq feature activity and metadata"),
          tags$p("For snATAC-seq cells matching the applied filters, export the selected gene score, motif activity, or peak accessibility."),
          uiOutput("download_atac_selection"),
          downloadButton("download_atac_activity", "Download selected snATAC-seq activity (CSV)",
                         class = "btn-primary-app"),
          downloadButton("download_atac_metadata", "Download matching snATAC-seq metadata (CSV)",
                         class = "btn-primary-app"),
          actionLink("download_go_atac", "Choose a feature in snATAC-seq Browser →")
        ),
        tags$article(
          class = "download-card",
          tags$span(class = "eyebrow", "GENOME COVERAGE"),
          tags$h2("bigWig tracks"),
          tags$p("Export 1 bp bigWigs for the current locus and the cell-type or tissue tracks applied in Accessibility tracks. Scores are insertions per million per base (IRGSP-1.0)."),
          uiOutput("download_genome_selection"),
          downloadButton("download_bigwigs", "Download selected tracks (ZIP)",
                         class = "btn-primary-app"),
          actionLink("download_go_genome", "Choose tracks and locus in snATAC-seq Browser →")
        ),
        tags$article(
          class = "download-card",
          tags$span(class = "eyebrow", "GENOME ANNOTATIONS"),
          tags$h2("Peaks, links, and SNPs"),
          tags$p("Export peaks and SNP–trait associations in the current locus, plus its peak–gene links. After a gene search, the link file contains associations for that gene in the current window."),
          downloadButton("download_peaks", "Download peaks in current locus (TSV)",
                         class = "btn-primary-app"),
          downloadButton("download_links", "Download links in current locus (TSV)",
                         class = "btn-primary-app"),
          downloadButton("download_snps", "Download SNPs in current locus (TSV)",
                         class = "btn-primary-app")
        )
      )
    )
  ),

  tabPanel(
    title = "Guide", value = "guide",
    tags$main(
      class = "site-shell guide-shell",
      page_intro("REFERENCE", "How to use the atlas", NULL),
      tags$section(
        class = "guide-grid",
        tags$article(
          class = "guide-card",
          tags$span(class = "card-index", "01 / SEARCH THE ATLAS"),
          tags$h2("Start on the home page"),
          tags$p("Enter a RAPDB gene ID to open snRNA-seq gene expression or snATAC-seq gene score and nearby genome tracks. Enter a chromosome interval to open snATAC-seq genome tracks directly. Unavailable results appear as grey cards."),
          guide_screenshot("01-home.png", "Home page showing a RAPDB gene search and result cards")
        ),
        tags$article(
          class = "guide-card",
          tags$span(class = "card-index", "02 / snRNA-seq EXPRESSION"),
          tags$h2("Explore the snRNA-seq atlas"),
          tags$p("Color the t-SNE by cell type, tissue, or gene expression. Enter a gene and choose multiple tissues or cell types, then click Update view: matching cells remain colored and the others stay grey. The same applied filters update violin or dot plots above the t-SNE by cell type and tissue. Adjust the expression color scale inside the t-SNE panel and download plots at a chosen size."),
          guide_screenshot("02-snrna.png", "snRNA-seq atlas showing expression by cell type and tissue")
        ),
        tags$article(
          class = "guide-card",
          tags$span(class = "card-index", "03 / snATAC-seq ACTIVITY"),
          tags$h2("Explore snATAC-seq features"),
          tags$p("Use the snATAC-seq t-SNE cell map, then choose a RAPDB gene score, TF motif, or peak interval. View feature activity on t-SNE or as violin plots by cell type and tissue. Choose tissues and cell types, then click Apply filters to update both activity views. Adjust the t-SNE color scale and download plots at a chosen size."),
          guide_screenshot("03-snatac-activity.png", "snATAC-seq feature activity controls and gene score t-SNE")
        ),
        tags$article(
          class = "guide-card",
          tags$span(class = "card-index", "04 / GENOME TRACKS"),
          tags$h2("Inspect accessibility and annotations"),
          tags$p("Search a gene or locus in the snATAC-seq browser. Five cell-type coverage tracks appear by default; select others or switch to tissues, then click Apply filters. Six reference annotation tracks show conserved elements and five histone marks; select any combination in the same panel. Intervals are placed by chromosome and genomic position. Inspect peak classes, SNP–trait associations, gene IDs with strand direction, and peak–gene links. Drag to zoom or enter a precise locus."),
          guide_screenshot("04-genome-tracks.png", "snATAC-seq genome view showing conserved elements and five histone-mark tracks")
        ),
        tags$article(
          class = "guide-card",
          tags$span(class = "card-index", "05 / DOWNLOAD DATA"),
          tags$h2("Export current selections"),
          tags$p("The Downloads page exports the current gene and matching cells from the snRNA-seq atlas, the selected snATAC-seq feature and matching cells, and bigWigs for the applied tracks in the current genomic window. Peak annotations, peak–gene links, and SNP–trait associations are exported for that window."),
          guide_screenshot("05-downloads.png", "Downloads page showing expression, activity, bigWig, peak, link, and SNP exports")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  go_to <- function(page) updateNavbarPage(session, "page", selected = page)
  default_track_labels <- c("Cortex", "Epidermis",
                            "Inflorescence meristem (IM)", "Mesophyll (MO)",
                            "Phloem")
  default_celltype_track_keys <- if (is.null(scatac_genome)) character(0) else {
    available <- scatac_genome$manifest$groups
    available <- available[available$type == "Cell type", , drop = FALSE]
    preferred <- available$key[match(default_track_labels, available$label)]
    head(unique(c(preferred[!is.na(preferred)], available$key)), 5L)
  }
  default_annotation_keys <- if (is.null(scatac_genome)) character(0) else
    scatac_genome$annotation_manifest$tracks$key
  home_query_state <- reactiveVal(NULL)
  selected_rna_gene <- reactiveVal(NULL)
  highlighted_type <- reactiveVal(NULL)
  applied_rna_cell_filters <- reactiveVal(list(tissues = character(0),
                                                celltypes = character(0)))
  genome_region <- reactiveVal(NULL)
  applied_genome_track_filters <- reactiveVal(list(grouping = "celltype",
                                                   celltypes = default_celltype_track_keys,
                                                   tissues = character(0),
                                                   annotations = default_annotation_keys))

  output$download_rna_expression <- downloadHandler(
    filename = function() {
      gene <- req(selected_rna_gene())
      paste0("rice_scrna_", gene$gene_id, "_expression.csv")
    },
    content = function(file) {
      gene <- req(selected_rna_gene())
      index <- visible_rna_cells()
      block_size <- scrna$manifest$block_size
      block <- (gene$index - 1L) %/% block_size + 1L
      row <- (gene$index - 1L) %% block_size + 1L
      matrix <- readRDS(file.path(scrna$dir,
                                  sprintf("counts_%03d.rds", block)))
      counts <- as.numeric(matrix[row, index])
      cells <- scrna$cells[index, , drop = FALSE]
      values <- data.frame(
        gene_id = rep(gene$gene_id, length(index)),
        gene_symbol = rep(gene$symbol, length(index)),
        cell_id = cells$cell_id, cell_type = cells$cell_type,
        tissue = cells$tissue, sample = cells$sample,
        raw_count = counts,
        log_normalized_expression = log1p(counts / cells$n_count * 10000)
      )
      utils::write.csv(values, file, row.names = FALSE, na = "")
    },
    contentType = "text/csv"
  )

  output$download_rna_metadata <- downloadHandler(
    filename = function() "rice_scrna_selected_cell_metadata.csv",
    content = function(file) {
      req(!is.null(scrna))
      utils::write.csv(scrna$cells[visible_rna_cells(), , drop = FALSE],
                       file, row.names = FALSE, na = "")
    },
    contentType = "text/csv"
  )

  output$download_atac_activity <- downloadHandler(
    filename = function() {
      feature <- req(selected_atac_feature())
      label <- gsub("[^A-Za-z0-9_-]+", "_", feature)
      paste0("rice_scatac_", input$atac_activity_matrix, "_", label, ".csv")
    },
    content = function(file) {
      feature <- req(selected_atac_feature())
      values <- req(atac_activity_cell_values())
      index <- which(atac_activity_mask())
      cells <- scatac$cells[index, , drop = FALSE]
      data <- data.frame(
        matrix = rep(input$atac_activity_matrix, length(index)),
        feature = rep(feature, length(index)),
        cell_id = cells$cell_id, cell_type = cells$cell_type,
        tissue = cells$tissue, sample = cells$sample,
        value = values[index]
      )
      utils::write.csv(data, file, row.names = FALSE, na = "")
    },
    contentType = "text/csv"
  )

  output$download_atac_metadata <- downloadHandler(
    filename = function() "rice_scatac_selected_cell_metadata.csv",
    content = function(file) {
      req(!is.null(scatac))
      utils::write.csv(scatac$cells[atac_activity_mask(), , drop = FALSE],
                       file, row.names = FALSE, na = "")
    },
    contentType = "text/csv"
  )

  output$download_bigwigs <- downloadHandler(
    filename = function() {
      region <- req(genome_region())
      paste0("rice_scatac_tracks_chr", region$chr, "_",
             region$start, "_", region$end, ".zip")
    },
    content = function(file) {
      region <- req(genome_region())
      keys <- genome_track_keys()
      req(length(keys) > 0L)
      groups <- scatac_genome$manifest$groups[
        match(keys, scatac_genome$manifest$groups$key), , drop = FALSE]
      temporary <- tempfile("rice_bigwig_download_")
      dir.create(temporary)
      on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
      for (key in keys) {
        destination <- file.path(temporary, paste0(key, ".bw"))
        write_region_bigwig(scatac_genome, region, key, destination)
      }
      listing <- data.frame(
        file = paste0(keys, ".bw"),
        group_type = groups$type, group_label = groups$label,
        n_insertions = groups$n_insertions,
        score_unit = "insertions per million per base",
        genome_build = "IRGSP-1.0",
        chromosome = region$chr,
        start = region$start, end = region$end
      )
      utils::write.table(listing,
                         file.path(temporary, "bigwig_manifest.tsv"),
                         sep = "\t", quote = FALSE, row.names = FALSE)
      zip_download_bundle(file, temporary, list.files(temporary))
    },
    contentType = "application/zip"
  )

  output$download_peaks <- downloadHandler(
    filename = function() {
      region <- req(genome_region())
      paste0("rice_scatac_peaks_chr", region$chr, "_",
             region$start, "_", region$end, ".tsv")
    },
    content = function(file) {
      region <- req(genome_region())
      utils::write.table(peak_download_table(scatac_genome, region), file,
                         sep = "\t", quote = FALSE, row.names = FALSE,
                         na = "")
    },
    contentType = "text/tab-separated-values"
  )

  output$download_snps <- downloadHandler(
    filename = function() {
      region <- req(genome_region())
      paste0("rice_scatac_snps_chr", region$chr, "_",
             region$start, "_", region$end, ".tsv")
    },
    content = function(file) {
      region <- req(genome_region())
      utils::write.table(snp_download_table(scatac_genome, region), file,
                         sep = "\t", quote = FALSE, row.names = FALSE,
                         na = "")
    },
    contentType = "text/tab-separated-values"
  )

  output$download_links <- downloadHandler(
    filename = function() {
      region <- req(genome_region())
      paste0("rice_scatac_links_chr", region$chr, "_",
             region$start, "_", region$end, ".tsv")
    },
    content = function(file) {
      region <- req(genome_region())
      utils::write.table(link_download_table(scatac_genome, region), file,
                         sep = "\t", quote = FALSE, row.names = FALSE,
                         na = "")
    },
    contentType = "text/tab-separated-values"
  )

  observeEvent(input$download_go_rna, go_to("rna"))
  observeEvent(input$download_go_atac, go_to("atac"))
  observeEvent(input$download_go_genome, go_to("atac"))

  output$download_rna_selection <- renderUI({
    if (is.null(scrna)) return(tags$p("snRNA-seq data are unavailable."))
    gene <- selected_rna_gene()
    tags$p(class = "download-selection",
           if (is.null(gene)) "Choose a gene in snRNA-seq Atlas first." else
             paste("Gene:", gene$gene_id),
           " · ", format(length(visible_rna_cells()), big.mark = ","),
           " matching cells")
  })

  output$download_atac_selection <- renderUI({
    if (is.null(scatac)) return(tags$p("snATAC-seq data are unavailable."))
    feature <- if (is.null(input$atac_activity_matrix)) NULL else
      selected_atac_feature()
    tags$p(class = "download-selection",
           if (is.null(feature)) "Choose a feature in snATAC-seq Browser first." else
             paste("Feature:", feature),
           " · ", format(sum(atac_activity_mask()), big.mark = ","),
           " matching cells")
  })

  output$download_genome_selection <- renderUI({
    region <- genome_region()
    if (is.null(region))
      return(tags$p(class = "download-selection",
                    "Search a gene or locus in snATAC-seq Browser first."))
    tags$p(class = "download-selection",
           paste0("Chr ", region$chr, ":", region$start, "-", region$end),
           " · ", length(genome_track_keys()), " selected tracks")
  })

  if (!is.null(scatac_genome)) {
    groups <- scatac_genome$manifest$groups
    celltype_groups <- groups[groups$type == "Cell type", , drop = FALSE]
    tissue_groups <- groups[groups$type == "Tissue", , drop = FALSE]
    updateSelectizeInput(session, "atac_track_celltypes",
                         choices = stats::setNames(celltype_groups$key,
                                                   celltype_groups$label),
                         selected = default_celltype_track_keys, server = TRUE)
    updateSelectizeInput(session, "atac_track_tissues",
                         choices = stats::setNames(tissue_groups$key,
                                                   tissue_groups$label),
                         selected = character(0), server = TRUE)
    annotation_tracks <- scatac_genome$annotation_manifest$tracks
    updateSelectizeInput(session, "atac_annotation_tracks",
                         choices = stats::setNames(annotation_tracks$key,
                                                   annotation_tracks$label),
                         selected = default_annotation_keys, server = TRUE)
  }

  observeEvent(input$atac_apply_track_filters, {
    applied_genome_track_filters(list(
      grouping = input$atac_track_grouping,
      celltypes = input$atac_track_celltypes,
      tissues = input$atac_track_tissues,
      annotations = input$atac_annotation_tracks
    ))
  })

  genome_track_keys <- reactive({
    req(!is.null(scatac_genome))
    groups <- scatac_genome$manifest$groups
    filters <- applied_genome_track_filters()
    if (identical(filters$grouping, "tissue")) {
      available <- groups$key[groups$type == "Tissue"]
      selected <- filters$tissues
    } else {
      available <- groups$key[groups$type == "Cell type"]
      selected <- filters$celltypes
    }
    if (!length(selected)) available else available[available %in% selected]
  })

  output$atac_genome_plot_ui <- renderUI({
    n_tracks <- length(genome_track_keys())
    n_annotations <- length(applied_genome_track_filters()$annotations)
    region <- genome_region()
    n_genes <- if (is.null(region)) 0L else min(80L, sum(
      scatac_genome$genes$chr == region$chr &
        scatac_genome$genes$end >= region$start &
        scatac_genome$genes$start <= region$end
    ))
    height <- max(760L, 305L + 65L * n_tracks +
                    60L * n_annotations + 24L * n_genes)
    plotly::plotlyOutput("atac_genome_plot", height = paste0(height, "px"))
  })

  set_genome_query <- function(query, notify_missing = TRUE) {
    if (is.null(scatac_genome)) return(FALSE)
    region <- find_genome_region(query)
    if (is.null(region)) {
      if (notify_missing)
        showNotification("This gene or interval is outside the genome atlas.",
                         type = "warning", duration = 6)
      return(FALSE)
    }
    genome_region(region)
    TRUE
  }

  observeEvent(input$atac_genome_search, {
    query <- trimws(input$atac_genome_locus)
    parsed <- if (length(query) == 1L && nzchar(query))
      parse_home_query(query) else NULL
    if (is.null(parsed) || !identical(parsed$kind, "region") ||
        !set_genome_query(query, notify_missing = FALSE)) {
      showNotification("Enter a locus within chromosomes 1–12, such as 1:100000-120000.",
                       type = "warning", duration = 6)
      return()
    }
    updateTextInput(session, "atac_locus", value = parsed$value)
  })

  observeEvent(genome_region(), {
    region <- genome_region()
    req(region)
    updateTextInput(session, "atac_genome_locus",
                    value = paste0(region$chr, ":", region$start, "-", region$end))
  })

  genome_coverage_profiles <- reactive({
    region <- genome_region()
    req(!is.null(scatac_genome), region)
    keys <- genome_track_keys()
    genome_group_profiles(scatac_genome, region, keys)
  })

  genome_plot_data <- reactive({
    region <- genome_region()
    req(!is.null(scatac_genome), region)
    coverage <- genome_coverage_profiles()
    keys <- coverage$groups$key
    prepare_genome_plot_data(scatac_genome, region, keys,
                             isTRUE(input$atac_show_peaks),
                             isTRUE(input$atac_show_links),
                             coverage = coverage,
                             annotation_keys = applied_genome_track_filters()$annotations)
  })

  genome_plot <- reactive({
    data <- genome_plot_data()
    genome_track_plot(data, scatac$colors, scatac$tissue_colors)
  })

  output$atac_genome_plot <- plotly::renderPlotly({
    req(!is.null(scatac_genome))
    validate(need(!is.null(genome_region()),
                  "Search a RAPDB gene ID or chromosome interval to view its genome tracks."))
    widget <- plotly::ggplotly(genome_plot(), source = "genome",
                               tooltip = c("text", "x", "y"))
    widget <- plotly::event_register(widget, "plotly_relayout")
    plotly::config(widget, displaylogo = FALSE, scrollZoom = TRUE)
  })

  output$atac_genome_position <- renderText({
    region <- genome_region()
    if (is.null(region)) return("Search a gene or genomic interval above")
    paste0("Chr ", region$chr, ": ",
           format(region$start, big.mark = ","), "–",
           format(region$end, big.mark = ","), " · ",
           format(region$end - region$start + 1L, big.mark = ","), " bp")
  })

  output$atac_genome_summary <- renderText({
    data <- genome_plot_data()
    paste(nrow(data$groups), "coverage tracks ·",
          length(data$annotation_y), "reference annotation tracks ·",
          data$all_annotation_count, "annotation intervals",
          if (data$all_annotation_count > nrow(data$annotations))
            paste0("(summarized to ", nrow(data$annotations), " displayed segments)")
          else "", "·",
          data$all_snp_count, "SNP–trait associations ·",
          data$all_peak_count, "peaks", if (data$all_peak_count > nrow(data$peaks))
            paste0("(top ", nrow(data$peaks), " drawn)") else "", "·",
          data$all_gene_count, "genes",
          if (data$all_gene_count > nrow(data$genes))
            paste0("(nearest ", nrow(data$genes), " drawn)") else "", "·",
          data$all_link_count, "peak–gene links with endpoints in view",
          if (data$all_link_count > nrow(data$links))
            paste0("(top ", nrow(data$links), " drawn)") else "")
  })

  output$atac_genome_region_details <- renderUI({
    data <- genome_plot_data()
    class_counts <- table(factor(data$peaks$display_class,
                                 levels = names(peak_class_palette)))
    tags$div(
      tags$p(paste0("Chromosome ", data$region$chr, ": ",
                    format(data$region$start, big.mark = ","), "–",
                    format(data$region$end, big.mark = ","))),
      tags$p(paste(data$all_peak_count, "annotated peaks ·",
                   data$all_gene_count, "genes in this region")),
      if (nrow(data$peaks)) tags$div(
        class = "peak-class-counts",
        tags$p("Shown peaks by class:"),
        lapply(names(class_counts)[class_counts > 0L], function(class_name)
          tags$span(class = "peak-class-chip",
                    style = paste0("border-left-color: ",
                                   peak_class_palette[[class_name]], ";"),
                    paste0(class_name, ": ", class_counts[[class_name]])))
      )
    )
  })

  observeEvent(genome_region(), {
    region <- genome_region()
    req(region, !is.null(scatac_genome))
    peaks <- scatac_genome$peaks
    index <- which(peaks$chr == region$chr & peaks$end >= region$start &
                     peaks$start <= region$end)
    if (length(index) > 500L)
      index <- index[order(peaks$score[index], decreasing = TRUE)[seq_len(500L)]]
    classes <- ifelse(is.na(peaks$peak_class[index]),
                      "Other peaks", peaks$peak_class[index])
    labels <- paste0(peaks$chr[index], ":", peaks$start[index], "-",
                     peaks$end[index], " · ", classes)
    updateSelectizeInput(session, "atac_peak_focus",
                         choices = stats::setNames(as.character(index), labels),
                         selected = character(0), server = TRUE)
  })

  output$atac_genome_peak_details <- renderUI({
    region <- genome_region()
    req(region, !is.null(scatac_genome))
    index <- suppressWarnings(as.integer(input$atac_peak_focus))
    if (length(index) != 1L || is.na(index) || index < 1L ||
        index > nrow(scatac_genome$peaks)) {
      return(tags$p("Choose a peak above to inspect its classification."))
    }
    peak <- scatac_genome$peaks[index, , drop = FALSE]
    if (peak$chr != region$chr || peak$end < region$start ||
        peak$start > region$end) {
      return(tags$p("Choose a peak in the current region."))
    }
    class_name <- if (is.na(peak$peak_class))
      "Other peaks" else peak$peak_class
    tags$div(
      class = "peak-selection-details",
      tags$p(tags$strong(paste0(peak$chr, ":", peak$start, "-", peak$end))),
      tags$p("Peak class: ",
             tags$span(class = "peak-class-chip",
                       style = paste0("border-left-color: ",
                                      peak_class_palette[[class_name]], ";"),
                       class_name)),
      tags$p(paste("Genomic region:", peak$type))
    )
  })

  output$atac_genome_link_details <- renderUI({
    data <- genome_plot_data()
    if (!isTRUE(input$atac_show_links))
      return(tags$p("Turn on Show peak–gene links to inspect associations in the current window."))
    if (!data$all_link_count)
      return(tags$p("No peak–gene pairs have a peak overlapping the current window and a linked gene TSS inside it."))
    if (!nrow(data$links))
      return(tags$p(paste(data$all_link_count,
                          "pairs have a peak overlapping the current window and a linked gene TSS inside it, but none are among the displayed peaks and genes.")))
    link_order <- order(abs(data$links$correlation), decreasing = TRUE)
    displayed <- data$links[link_order, , drop = FALSE]
    tags$div(
      tags$p(paste0(data$all_link_count,
                    " peak–gene pairs have a peak overlapping the current window and a linked gene TSS inside it. All ",
                    nrow(displayed), " links drawn in the track are listed below by absolute correlation.")),
      tags$ol(class = "association-pairs",
              lapply(seq_len(nrow(displayed)), function(i)
        tags$li(tags$strong(displayed$gene_id[[i]]), " ↔ ",
                tags$code(displayed$peak_id[[i]]), " · r = ",
                sprintf("%.2f", displayed$correlation[[i]]),
                " · FDR = ", signif(displayed$fdr[[i]], 2))))
    )
  })

  output$atac_genome_download <- downloadHandler(
    filename = function() paste0("rice_atac_genome_",
                                 input$atac_genome_export_width, "x",
                                 input$atac_genome_export_height, ".",
                                 input$atac_genome_export_format),
    content = function(file) {
      save_plot_export(genome_plot(), file, input$atac_genome_export_format,
                       input$atac_genome_export_width,
                       input$atac_genome_export_height)
    }
  )

  observeEvent(suppressWarnings(plotly::event_data("plotly_relayout",
                                                  source = "genome")), {
    event <- suppressWarnings(plotly::event_data("plotly_relayout",
                                                   source = "genome"))
    region <- genome_region()
    req(region)
    left <- suppressWarnings(as.numeric(event[["xaxis.range[0]"]]))
    right <- suppressWarnings(as.numeric(event[["xaxis.range[1]"]]))
    if (length(left) != 1L || length(right) != 1L ||
        !is.finite(left) || !is.finite(right)) return()
    start <- max(1L, as.integer(floor(min(left, right))))
    end <- min(scatac_genome$manifest$chromosome_lengths[[region$chr]],
               as.integer(ceiling(max(left, right))))
    if (end <= start || (start == region$start && end == region$end)) return()
    genome_region(list(chr = region$chr, start = start, end = end,
                       gene_id = region$gene_id))
    updateTextInput(session, "atac_locus",
                    value = paste0(region$chr, ":", start, "-", end))
  }, ignoreInit = TRUE)

  rna_group_palette <- reactive({
    req(!is.null(scrna))
    if (identical(input$rna_color, "tissue")) scrna$tissue_colors else scrna$colors
  })

  rna_tsne_selected_tissue <- reactive({
    tissue <- input$rna_tsne_tissue
    if (is.null(scrna) || is.null(tissue) || tissue == "all" ||
        !tissue %in% names(scrna$tissue_colors)) NULL else tissue
  })

  rna_active_group <- reactive({
    if (identical(input$rna_color, "expression")) {
      NULL
    } else if (identical(input$rna_color, "tissue") &&
               !is.null(rna_tsne_selected_tissue())) {
      rna_tsne_selected_tissue()
    } else {
      highlighted_type()
    }
  })

  if (!is.null(scrna)) {
    tissues <- sort(unique(scrna$cells$tissue))
    updateSelectizeInput(session, "rna_tissue",
                         choices = stats::setNames(tissues, tissues),
                         selected = character(0))
    cell_types <- names(scrna$colors)
    updateSelectizeInput(session, "rna_celltype_filter",
                         choices = stats::setNames(cell_types, cell_types),
                         selected = character(0))
    updateSelectInput(session, "rna_tsne_tissue",
                      choices = c("All tissues" = "all", stats::setNames(tissues, tissues)))

    for (mode in c("celltype", "tissue")) {
      groups <- if (mode == "tissue") names(scrna$tissue_colors) else names(scrna$colors)
      for (i in seq_along(groups)) {
        local({
          button_mode <- mode
          button_id <- if (mode == "tissue") sprintf("rna_tissue_%02d", i) else
            sprintf("rna_type_%02d", i)
          group <- groups[[i]]
          observeEvent(input[[button_id]], {
            next_group <- if (identical(rna_active_group(), group)) NULL else group
            highlighted_type(next_group)
            if (button_mode == "tissue") {
              updateSelectInput(session, "rna_tsne_tissue",
                                selected = if (is.null(next_group)) "all" else next_group)
            }
          })
        })
      }
    }
  }

  observeEvent(input$rna_show_all, {
    highlighted_type(NULL)
    updateSelectInput(session, "rna_tsne_tissue", selected = "all")
  })
  observeEvent(input$rna_color, {
    if (identical(input$rna_color, "tissue") &&
        !is.null(input$rna_tsne_tissue) && input$rna_tsne_tissue != "all") {
      highlighted_type(input$rna_tsne_tissue)
    } else {
      highlighted_type(NULL)
      if (!identical(input$rna_color, "tissue"))
        updateSelectInput(session, "rna_tsne_tissue", selected = "all")
    }
  }, ignoreInit = TRUE)
  observeEvent(input$rna_tsne_tissue, {
    if (is.null(input$rna_tsne_tissue) || input$rna_tsne_tissue == "all") {
      if (identical(input$rna_color, "tissue")) highlighted_type(NULL)
    } else if (!identical(input$rna_color, "expression")) {
      highlighted_type(input$rna_tsne_tissue)
      if (identical(input$rna_color, "celltype"))
        updateRadioButtons(session, "rna_color", selected = "tissue")
    }
  }, ignoreInit = TRUE)

  output$rna_group_legend <- renderUI({
    req(!is.null(scrna))
    is_tissue <- identical(input$rna_color, "tissue")
    palette <- rna_group_palette()
    active <- rna_active_group()
    tags$div(
      class = "rna-legend-list",
      lapply(seq_along(palette), function(i) {
        group <- names(palette)[i]
        actionButton(
          if (is_tissue) sprintf("rna_tissue_%02d", i) else sprintf("rna_type_%02d", i),
          label = tags$span(
            tags$span(class = "rna-legend-dot",
                      style = paste0("background-color: ", palette[[i]], ";")),
            tags$span(group)
          ),
          class = paste("rna-legend-item", if (identical(active, group)) "is-active"),
          `aria-pressed` = if (identical(active, group)) "true" else "false"
        )
      })
    )
  })

  output$rna_data_status <- renderText({
    if (is.null(scrna)) "Awaiting final atlas data" else
      paste(format(scrna$manifest$n_cells, big.mark = ","), "cells ·",
            scrna$manifest$n_cell_types, "cell types")
  })

  output$rna_map <- renderUI({
    if (is.null(scrna)) {
      empty_view("t-SNE VIEW", "Cell map will appear here",
                 "Final cell coordinates and annotations have not been connected.",
                 "tsne-empty")
    } else {
      tags$div(
        class = if (!identical(input$rna_color, "expression"))
          "rna-plot-layout has-celltype-legend" else "rna-plot-layout",
        tags$div(class = "rna-plot-square",
                 plotly::plotlyOutput("rna_tsne", width = "100%", height = "100%")),
        if (!identical(input$rna_color, "expression")) {
          tags$aside(
            class = "rna-legend-panel",
            tags$div(class = "rna-legend-heading",
                     tags$span(class = "eyebrow",
                               if (identical(input$rna_color, "tissue")) "TISSUES" else "CELL TYPES"),
                     actionLink("rna_show_all", "Show all")),
            uiOutput("rna_group_legend")
          )
        }
      )
    }
  })

  output$rna_tsne_highlight_status <- renderText({
    req(!is.null(scrna))
    index <- seq_len(nrow(scrna$cells))
    total <- length(index)
    if (identical(input$rna_color, "expression")) {
      mask <- rna_expression_highlight_mask()
      if (is.null(mask))
        return(paste(format(total, big.mark = ","), "cells shown"))
      selected <- sum(mask)
      return(paste(format(total, big.mark = ","), "cells shown ·",
                   format(selected, big.mark = ","), "matching cells colored by expression ·",
                   format(total - selected, big.mark = ","), "other cells in gray"))
    }
    active <- rna_active_group()
    if (is.null(active)) {
      return(paste(format(total, big.mark = ","), "cells shown"))
    }
    groups <- if (identical(input$rna_color, "tissue")) scrna$cells$tissue[index] else
      scrna$cells$cell_type[index]
    selected <- sum(groups == active)
    paste(format(total, big.mark = ","), "cells shown ·",
          format(selected, big.mark = ","), active, "highlighted ·",
          format(total - selected, big.mark = ","), "other cells in gray")
  })

  visible_rna_cells <- reactive({
    req(!is.null(scrna))
    filters <- applied_rna_cell_filters()
    selected <- rep(TRUE, nrow(scrna$cells))
    if (length(filters$tissues))
      selected <- selected & scrna$cells$tissue %in% filters$tissues
    if (length(filters$celltypes))
      selected <- selected & scrna$cells$cell_type %in% filters$celltypes
    which(selected)
  })

  rna_expression_highlight_mask <- reactive({
    filters <- applied_rna_cell_filters()
    if (!length(filters$tissues) && !length(filters$celltypes))
      return(NULL)
    mask <- rep(FALSE, nrow(scrna$cells))
    mask[visible_rna_cells()] <- TRUE
    mask
  })

  rna_expression <- reactive({
    gene <- selected_rna_gene()
    req(gene)
    read_rna_expression(gene$index)
  })

  rna_expression_palette <- reactive({
    defaults <- c("#dedbd8", "#ebc49c", "#a95136")
    chosen <- list(input$rna_color_low, input$rna_color_mid, input$rna_color_high)
    vapply(seq_along(defaults), function(i) {
      if (length(chosen[[i]]) == 1L && nzchar(chosen[[i]])) chosen[[i]] else defaults[[i]]
    }, character(1))
  })

  rna_expression_limits <- reactive({
    if (identical(input$rna_range_mode, "manual")) {
      lower <- input$rna_color_min
      upper <- input$rna_color_max
      validate(need(length(lower) == 1L && length(upper) == 1L &&
                      is.finite(lower) && is.finite(upper) && lower < upper,
                    "Color bar maximum must be greater than minimum."))
      c(lower, upper)
    } else {
      c(0, max(0.01, rna_expression()))
    }
  })

  rna_group_data <- reactive({
    req(selected_rna_gene())
    index <- visible_rna_cells()
    cells <- scrna$cells[index, , drop = FALSE]
    data.frame(cell_type = cells$cell_type, tissue = cells$tissue,
               expression = rna_expression()[index], stringsAsFactors = FALSE)
  })

  observeEvent(input$rna_range_mode, {
    if (!identical(input$rna_range_mode, "manual") ||
        is.null(selected_rna_gene())) return()
    upper <- max(0.01, max(rna_expression()))
    updateNumericInput(session, "rna_color_max", value = signif(upper, 3))
  })

  output$rna_tsne <- plotly::renderPlotly({
    req(!is.null(scrna))
    index <- seq_len(nrow(scrna$cells))
    cells <- scrna$cells[index, , drop = FALSE]
    mode <- input$rna_color

    if (identical(mode, "expression")) {
      gene <- selected_rna_gene()
      validate(need(!is.null(gene), "Enter a gene and click Show on t-SNE."))
      expression <- rna_expression()[index]
      colors <- rna_expression_palette()
      limits <- rna_expression_limits()
      hover <- paste0(cells$cell_id, "<br>", cells$cell_type,
                      " · ", cells$tissue, "<br>Expression: ", signif(expression, 3))
      highlight <- rna_expression_highlight_mask()
      background <- if (is.null(highlight)) rep(FALSE, nrow(cells)) else !highlight
      if (any(background)) {
        plot <- plotly::plot_ly(
          x = cells$tsne_1[background], y = cells$tsne_2[background],
          type = "scattergl", mode = "markers", source = "rna_tsne",
          customdata = cells$cell_id[background], text = hover[background],
          hoverinfo = "text", showlegend = FALSE,
          marker = list(size = 3, opacity = 0.58, color = "#999999")
        )
        if (any(!background)) {
          plot <- plotly::add_trace(
            plot, x = cells$tsne_1[!background], y = cells$tsne_2[!background],
            type = "scattergl", mode = "markers", inherit = FALSE,
            customdata = cells$cell_id[!background], text = hover[!background],
            hoverinfo = "text", showlegend = FALSE,
            marker = list(size = 3, opacity = 0.9, color = expression[!background],
                          colorscale = list(c(0, colors[[1]]), c(0.5, colors[[2]]),
                                            c(1, colors[[3]])),
                          cmin = limits[[1]], cmax = limits[[2]], showscale = TRUE,
                          colorbar = list(title = "Expression"))
          )
        }
      } else {
        plot <- plotly::plot_ly(
          x = cells$tsne_1, y = cells$tsne_2,
          type = "scattergl", mode = "markers", source = "rna_tsne",
          customdata = cells$cell_id, text = hover, hoverinfo = "text",
          marker = list(size = 3, opacity = 0.78, color = expression,
                        colorscale = list(c(0, colors[[1]]), c(0.5, colors[[2]]),
                                          c(1, colors[[3]])),
                        cmin = limits[[1]], cmax = limits[[2]], showscale = TRUE,
                        colorbar = list(title = "Expression"))
        )
      }
    } else {
      is_tissue <- identical(mode, "tissue")
      palette <- rna_group_palette()
      groups <- if (is_tissue) cells$tissue else cells$cell_type
      active_type <- rna_active_group()
      if (!is.null(active_type) && !active_type %in% names(palette)) active_type <- NULL
      hover <- paste0(cells$cell_id, "<br>", cells$cell_type, " · ", cells$tissue)
      if (is.null(active_type)) {
        plot <- plotly::plot_ly(source = "rna_tsne")
        for (group in names(palette)) {
          selected <- which(groups == group)
          if (!length(selected)) next
          plot <- plotly::add_trace(
            plot, x = cells$tsne_1[selected], y = cells$tsne_2[selected],
            type = "scattergl", mode = "markers", inherit = FALSE,
            customdata = cells$cell_id[selected], text = hover[selected],
            hoverinfo = "text", showlegend = FALSE,
            marker = list(size = 3, opacity = 0.72,
                          color = unname(palette[[group]]))
          )
        }
      } else {
        background <- groups != active_type
        plot <- plotly::plot_ly(
          x = cells$tsne_1[background], y = cells$tsne_2[background],
          type = "scattergl", mode = "markers", source = "rna_tsne",
          customdata = cells$cell_id[background], text = hover[background],
          hoverinfo = "text", showlegend = FALSE,
          marker = list(size = 3, opacity = 0.58, color = "#999999")
        )
        plot <- plotly::add_trace(
          plot, x = cells$tsne_1[!background], y = cells$tsne_2[!background],
          type = "scattergl", mode = "markers", inherit = FALSE,
          customdata = cells$cell_id[!background], text = hover[!background],
          hoverinfo = "text", showlegend = FALSE,
          marker = list(size = 3, opacity = 0.9, color = unname(palette[[active_type]]))
        )
      }
    }

    plotly::layout(
      plot,
      xaxis = list(title = "t-SNE 1", showgrid = FALSE, zeroline = FALSE),
      yaxis = list(title = "t-SNE 2", showgrid = FALSE, zeroline = FALSE,
                   scaleanchor = "x", scaleratio = 1),
      showlegend = FALSE,
      margin = list(l = 55, r = 25, t = 20, b = 60),
      hovermode = "closest"
    )
  })

  rna_tsne_download_plot <- reactive({
    req(!is.null(scrna))
    index <- seq_len(nrow(scrna$cells))
    cells <- scrna$cells[index, , drop = FALSE]
    if (identical(input$rna_color, "expression")) {
      req(selected_rna_gene())
      atlas_tsne_export_plot(cells, "expression", scrna$colors,
                            expression = rna_expression()[index],
                            colors = rna_expression_palette(),
                            limits = rna_expression_limits(),
                            highlight_cells = rna_expression_highlight_mask())
    } else {
      is_tissue <- identical(input$rna_color, "tissue")
      if (is_tissue) cells$cell_type <- cells$tissue
      palette <- rna_group_palette()
      active <- rna_active_group()
      if (!is.null(active) && !active %in% names(palette)) active <- NULL
      atlas_tsne_export_plot(cells, "celltype", palette,
                             active_type = active,
                             legend_title = if (is_tissue) "Tissue" else "Cell type")
    }
  })

  rna_celltype_plot <- reactive({
    req(selected_rna_gene())
    if (!nrow(rna_group_data())) return(empty_rna_group_grob())
    aligned_rna_group_grob(
      rna_group_plot(rna_group_data(), "cell_type", input$rna_group_plot_type,
                     rna_expression_palette()))
  })

  rna_tissue_plot <- reactive({
    req(selected_rna_gene())
    if (!nrow(rna_group_data())) return(empty_rna_group_grob())
    aligned_rna_group_grob(
      rna_group_plot(rna_group_data(), "tissue", input$rna_group_plot_type,
                     rna_expression_palette()))
  })

  output$rna_celltype_group_plot <- renderPlot({
    validate(need(!is.null(selected_rna_gene()),
                  "Search a gene to view its expression by cell type."))
    grid::grid.draw(rna_celltype_plot())
  }, res = 110)

  output$rna_tissue_group_plot <- renderPlot({
    validate(need(!is.null(selected_rna_gene()),
                  "Search a gene to view its expression by tissue."))
    grid::grid.draw(rna_tissue_plot())
  }, res = 110)

  download_name <- function(section, format) {
    format <- plot_export_format(format)
    gene <- selected_rna_gene()
    label <- if (identical(section, "tsne") &&
                 !identical(input$rna_color, "expression")) {
      if (identical(input$rna_color, "tissue")) "tissues" else "celltypes"
    } else if (is.null(gene)) {
      "annotations"
    } else {
      gene$gene_id
    }
    filters <- if (identical(section, "tsne") &&
                   !identical(input$rna_color, "expression")) {
      if (identical(input$rna_color, "tissue") &&
          !is.null(rna_active_group())) paste0("highlight_", rna_active_group()) else
        "all_cells"
    } else {
      filter_label <- function(values, singular, plural) {
        if (!length(values)) paste0("all_", plural) else if (length(values) == 1L)
          paste0(singular, "_", values) else paste0(length(values), "_", plural)
      }
      applied <- applied_rna_cell_filters()
      c(filter_label(applied$tissues, "tissue", "tissues"),
        filter_label(applied$celltypes, "celltype", "celltypes"))
    }
    parts <- c("rice_atlas", section, label, filters)
    paste0(paste(gsub("[^A-Za-z0-9]+", "_", parts), collapse = "_"), ".", format)
  }

  output$rna_tsne_download <- downloadHandler(
    filename = function() download_name("tsne", input$rna_tsne_export_format),
    content = function(file) {
      save_plot_export(rna_tsne_download_plot(), file,
                       input$rna_tsne_export_format,
                       input$rna_tsne_export_width, input$rna_tsne_export_height)
    }
  )

  output$rna_celltype_download <- downloadHandler(
    filename = function() download_name("celltype_expression", input$rna_celltype_export_format),
    content = function(file) {
      save_plot_export(rna_celltype_plot(), file,
                       input$rna_celltype_export_format,
                       input$rna_celltype_export_width, input$rna_celltype_export_height)
    }
  )

  output$rna_tissue_download <- downloadHandler(
    filename = function() download_name("tissue_expression", input$rna_tissue_export_format),
    content = function(file) {
      save_plot_export(rna_tissue_plot(), file,
                       input$rna_tissue_export_format,
                       input$rna_tissue_export_width, input$rna_tissue_export_height)
    }
  )

  highlighted_atac_group <- reactiveVal(NULL)
  atac_active_group <- reactive({
    if (identical(input$atac_tsne_color, "tissue") &&
        !is.null(input$atac_tsne_tissue) && input$atac_tsne_tissue != "all") {
      input$atac_tsne_tissue
    } else {
      highlighted_atac_group()
    }
  })
  if (!is.null(scatac)) {
    tissues <- names(scatac$tissue_colors)
    updateSelectInput(session, "atac_tsne_tissue",
                      choices = c("All tissues" = "all", stats::setNames(tissues, tissues)))
    updateSelectizeInput(session, "atac_activity_tissue_filter",
                         choices = stats::setNames(tissues, tissues),
                         selected = character(0))
    cell_types <- names(scatac$colors)
    updateSelectizeInput(session, "atac_activity_celltype_filter",
                         choices = stats::setNames(cell_types, cell_types),
                         selected = character(0))
    for (mode in c("celltype", "tissue")) {
      group_names <- if (mode == "celltype") names(scatac$colors) else
        names(scatac$tissue_colors)
      for (i in seq_along(group_names)) {
        local({
          button_mode <- mode
          button_id <- sprintf("atac_%s_%02d", mode, i)
          group_name <- group_names[[i]]
          observeEvent(input[[button_id]], {
            next_group <- if (identical(atac_active_group(), group_name))
              NULL else group_name
            highlighted_atac_group(next_group)
            if (button_mode == "tissue") {
              updateSelectInput(session, "atac_tsne_tissue",
                                selected = if (is.null(next_group)) "all" else next_group)
            }
          })
        })
      }
    }
  }
  observeEvent(input$atac_show_all, {
    highlighted_atac_group(NULL)
    updateSelectInput(session, "atac_tsne_tissue", selected = "all")
  })
  observeEvent(input$atac_tsne_color, {
    if (identical(input$atac_tsne_color, "tissue") &&
        !is.null(input$atac_tsne_tissue) && input$atac_tsne_tissue != "all") {
      highlighted_atac_group(input$atac_tsne_tissue)
    } else {
      highlighted_atac_group(NULL)
      if (!identical(input$atac_tsne_color, "tissue"))
        updateSelectInput(session, "atac_tsne_tissue", selected = "all")
    }
  }, ignoreInit = TRUE)
  observeEvent(input$atac_tsne_tissue, {
    if (is.null(input$atac_tsne_tissue) || input$atac_tsne_tissue == "all") {
      if (identical(input$atac_tsne_color, "tissue")) highlighted_atac_group(NULL)
    } else {
      highlighted_atac_group(input$atac_tsne_tissue)
      updateRadioButtons(session, "atac_tsne_color", selected = "tissue")
    }
  }, ignoreInit = TRUE)

  atac_palette <- reactive({
    req(!is.null(scatac))
    if (identical(input$atac_tsne_color, "tissue")) scatac$tissue_colors else
      scatac$colors
  })

  visible_atac_cells <- reactive({
    req(!is.null(scatac))
    seq_len(nrow(scatac$cells))
  })

  output$atac_data_status <- renderText({
    if (is.null(scatac)) "snATAC-seq cell map pending" else
      paste(format(scatac$manifest$n_cells, big.mark = ","), "cells ·",
            scatac$manifest$n_cell_types, "cell types")
  })

  atac_activity_ids <- reactive({
    req(!is.null(scatac_matrices))
    key <- req(input$atac_activity_matrix)
    features <- scatac_matrices$features[[key]]
    req(features)
    if (identical(key, "peak_counts")) {
      paste0(features$seqnames, ":", features$start, "-", features$end)
    } else {
      features$name
    }
  })

  atac_pending_feature <- reactiveVal(NULL)
  atac_activity_choices <- reactive({
    ids <- atac_activity_ids()
    labels <- ids
    if (identical(input$atac_activity_matrix, "gene_scores")) {
      symbols <- scatac_matrices$features$gene_scores$symbol
      if (!is.null(symbols)) {
        alias <- !is.na(symbols) & symbols != ids
        labels[alias] <- paste0(ids[alias], " · ", symbols[alias])
      }
    }
    stats::setNames(ids, labels)
  })

  observeEvent(atac_activity_choices(), {
    ids <- atac_activity_ids()
    requested <- atac_pending_feature()
    selected <- if (!is.null(requested) && requested %in% ids) requested else
      character(0)
    updateSelectizeInput(session, "atac_activity_feature",
                         choices = atac_activity_choices(),
                         selected = selected, server = TRUE)
  })

  selected_atac_feature <- reactive({
    ids <- atac_activity_ids()
    requested <- atac_pending_feature()
    if (!is.null(requested) && requested %in% ids) return(requested)
    feature <- input$atac_activity_feature
    if (length(feature) == 1L && !is.na(feature) && feature %in% ids)
      feature else NULL
  })

  applied_atac_activity_filters <- reactiveVal(list(tissues = character(0),
                                                   celltypes = character(0)))
  observeEvent(input$atac_apply_activity_filters, {
    applied_atac_activity_filters(list(
      tissues = input$atac_activity_tissue_filter,
      celltypes = input$atac_activity_celltype_filter
    ))
  })

  atac_activity_mask <- reactive({
    req(!is.null(scatac))
    filters <- applied_atac_activity_filters()
    selected <- rep(TRUE, nrow(scatac$cells))
    if (length(filters$tissues)) {
      selected <- selected & scatac$cells$tissue %in%
        filters$tissues
    }
    if (length(filters$celltypes)) {
      selected <- selected & scatac$cells$cell_type %in%
        filters$celltypes
    }
    selected
  })

  atac_activity_highlight <- reactive({
    filters <- applied_atac_activity_filters()
    if (!length(filters$tissues) && !length(filters$celltypes))
      NULL else atac_activity_mask()
  })

  atac_activity_palette <- reactive({
    defaults <- if (identical(input$atac_activity_matrix, "motif_z"))
      c("#3f6784", "#f7f1e8", "#b75b3f") else
      c("#f3eee7", "#dfaa79", "#a64d31")
    chosen <- list(input$atac_activity_color_low,
                   input$atac_activity_color_mid,
                   input$atac_activity_color_high)
    vapply(seq_along(defaults), function(i) {
      if (length(chosen[[i]]) == 1L && nzchar(chosen[[i]]))
        chosen[[i]] else defaults[[i]]
    }, character(1))
  })

  atac_activity_limits <- reactive({
    if (identical(input$atac_activity_range_mode, "manual")) {
      lower <- input$atac_activity_color_min
      upper <- input$atac_activity_color_max
      validate(need(length(lower) == 1L && length(upper) == 1L &&
                      is.finite(lower) && is.finite(upper) && lower < upper,
                    "Color bar maximum must be greater than minimum."))
      c(lower, upper)
    } else {
      atac_activity_colors(atac_activity_cell_values(),
                           input$atac_activity_matrix)$limits
    }
  })

  observeEvent(input$atac_activity_feature, {
    if (identical(input$atac_activity_feature, atac_pending_feature())) {
      atac_pending_feature(NULL)
    }
    has_full <- !is.null(atac_all_cell_value_location(
      input$atac_activity_matrix, input$atac_activity_feature))
    has_example <- !is.null(atac_cell_value_path(
      input$atac_activity_matrix, input$atac_activity_feature))
    if (has_full || has_example) {
      updateRadioButtons(session, "atac_activity_view", selected = "tsne")
    }
  })

  atac_activity_cell_values <- reactive({
    values <- read_atac_cell_values(input$atac_activity_matrix,
                                    selected_atac_feature())
    if (is.null(values)) return(NULL)
    if (!is.numeric(values) || length(values) != nrow(scatac$cells) ||
        anyNA(values) || any(!is.finite(values))) {
      stop("Invalid per-cell snATAC-seq values for ", selected_atac_feature())
    }
    values
  })

  observeEvent(input$atac_activity_matrix, {
    colors <- if (identical(input$atac_activity_matrix, "motif_z"))
      c("#3f6784", "#f7f1e8", "#b75b3f") else
      c("#f3eee7", "#dfaa79", "#a64d31")
    colourpicker::updateColourInput(session, "atac_activity_color_low",
                                    value = colors[[1]])
    colourpicker::updateColourInput(session, "atac_activity_color_mid",
                                    value = colors[[2]])
    colourpicker::updateColourInput(session, "atac_activity_color_high",
                                    value = colors[[3]])
  }, ignoreInit = TRUE)

  observeEvent(list(input$atac_activity_range_mode, selected_atac_feature(),
                    input$atac_activity_matrix), {
    if (!identical(input$atac_activity_range_mode, "manual") ||
        is.null(selected_atac_feature())) return()
    limits <- atac_activity_colors(atac_activity_cell_values(),
                                   input$atac_activity_matrix)$limits
    updateNumericInput(session, "atac_activity_color_min",
                       value = signif(limits[[1]], 3))
    updateNumericInput(session, "atac_activity_color_max",
                       value = signif(limits[[2]], 3))
  }, ignoreInit = TRUE)

  atac_activity_tsne_plot <- reactive({
    values <- atac_activity_cell_values()
    validate(need(!is.null(values),
                  "Choose a gene, TF motif, or peak interval to view its activity."))
    label <- atac_activity_colors(values, input$atac_activity_matrix)$label
    atlas_tsne_export_plot(
      scatac$cells, "expression", scatac$colors,
      expression = values, colors = atac_activity_palette(),
      limits = atac_activity_limits(),
      highlight_cells = atac_activity_highlight(),
      expression_label = label
    ) + ggplot2::labs(title = selected_atac_feature())
  })

  output$atac_activity_tsne <- plotly::renderPlotly({
    values <- atac_activity_cell_values()
    validate(need(!is.null(values),
                  "Choose a gene, TF motif, or peak interval to view its activity."))
    cells <- scatac$cells
    colors <- atac_activity_palette()
    limits <- atac_activity_limits()
    label <- atac_activity_colors(values, input$atac_activity_matrix)$label
    mask <- atac_activity_mask()
    background <- if (is.null(atac_activity_highlight()))
      rep(FALSE, nrow(cells)) else !mask
    hover <- paste0(cells$cell_id, "<br>", cells$cell_type, " · ",
                    cells$tissue, "<br>", label, ": ", signif(values, 3))
    if (any(background)) {
      plot <- plotly::plot_ly(
        x = cells$tsne_1[background], y = cells$tsne_2[background],
        type = "scattergl", mode = "markers", text = hover[background],
        hoverinfo = "text", showlegend = FALSE,
        marker = list(size = 3, opacity = 0.58, color = "#999999")
      )
    } else {
      plot <- plotly::plot_ly()
    }
    selected <- which(!background)
    if (length(selected)) {
      selected <- selected[order(values[selected])]
      plot <- plotly::add_trace(
        plot, x = cells$tsne_1[selected], y = cells$tsne_2[selected],
        type = "scattergl", mode = "markers", inherit = FALSE,
        text = hover[selected], hoverinfo = "text", showlegend = FALSE,
        marker = list(size = 3,
                      opacity = if (any(background)) 0.9 else 0.78,
                      color = values[selected],
                      colorscale = list(c(0, colors[[1]]),
                                        c(0.5, colors[[2]]),
                                        c(1, colors[[3]])),
                      cmin = limits[[1]], cmax = limits[[2]],
                      showscale = TRUE, colorbar = list(title = label))
      )
    }
    plotly::layout(
      plot,
      xaxis = list(title = "t-SNE 1", showgrid = FALSE, zeroline = FALSE),
      yaxis = list(title = "t-SNE 2", showgrid = FALSE, zeroline = FALSE,
                   scaleanchor = "x", scaleratio = 1),
      margin = list(l = 55, r = 90, t = 20, b = 60),
      hovermode = "closest"
    )
  })

  atac_activity_group_data <- reactive({
    values <- atac_activity_cell_values()
    validate(need(!is.null(values),
                  "Choose a gene, TF motif, or peak interval to view its activity."))
    index <- which(atac_activity_mask())
    cells <- scatac$cells[index, , drop = FALSE]
    data.frame(cell_type = cells$cell_type, tissue = cells$tissue,
               value = values[index], stringsAsFactors = FALSE)
  })

  atac_celltype_violin_plot <- reactive({
    data <- atac_activity_group_data()
    if (!nrow(data)) return(empty_rna_group_grob())
    aligned_rna_group_grob(
      atac_violin_plot(data, "cell_type", scatac$colors,
                       input$atac_activity_matrix))
  })

  atac_tissue_violin_plot <- reactive({
    data <- atac_activity_group_data()
    if (!nrow(data)) return(empty_rna_group_grob())
    aligned_rna_group_grob(
      atac_violin_plot(data, "tissue", scatac$tissue_colors,
                       input$atac_activity_matrix))
  })

  output$atac_activity_status <- renderText({
    if (is.null(scatac_matrices)) return("snATAC-seq matrix summaries are being prepared.")
    key <- input$atac_activity_matrix
    if (is.null(key)) return("")
    count <- scatac_matrices$manifest$feature_counts[[key]]
    label <- switch(key, gene_scores = "genes", motif_z = "motifs",
                    peak_counts = "peaks")
    selected <- sum(atac_activity_mask())
    paste(format(count, big.mark = ","), label, "in the catalog ·",
          format(selected, big.mark = ","), "of",
          format(nrow(scatac$cells), big.mark = ","), "cells selected")
  })

  output$atac_celltype_violin <- renderPlot({
    grid::grid.draw(atac_celltype_violin_plot())
  }, res = 110)

  output$atac_tissue_violin <- renderPlot({
    grid::grid.draw(atac_tissue_violin_plot())
  }, res = 110)

  atac_activity_download_name <- function(view, format) {
    filter_label <- function(values, singular, plural) {
      if (!length(values)) paste0("all_", plural) else if (length(values) == 1L)
        paste0(singular, "_", values) else paste0(length(values), "_", plural)
    }
    applied <- applied_atac_activity_filters()
    parts <- c("rice_atlas_atac", input$atac_activity_matrix,
               selected_atac_feature(), view,
               filter_label(applied$tissues, "tissue", "tissues"),
               filter_label(applied$celltypes,
                            "celltype", "celltypes"))
    paste0(paste(gsub("[^A-Za-z0-9]+", "_", parts), collapse = "_"),
           ".", plot_export_format(format))
  }

  output$atac_activity_download <- downloadHandler(
    filename = function() atac_activity_download_name(
      "tsne", input$atac_activity_export_format),
    content = function(file) {
      save_plot_export(atac_activity_tsne_plot(), file,
                       input$atac_activity_export_format,
                       input$atac_activity_export_width,
                       input$atac_activity_export_height)
    }
  )

  output$atac_celltype_download <- downloadHandler(
    filename = function() atac_activity_download_name(
      "celltype_violin", input$atac_celltype_export_format),
    content = function(file) {
      save_plot_export(atac_celltype_violin_plot(), file,
                       input$atac_celltype_export_format,
                       input$atac_celltype_export_width,
                       input$atac_celltype_export_height)
    }
  )

  output$atac_tissue_download <- downloadHandler(
    filename = function() atac_activity_download_name(
      "tissue_violin", input$atac_tissue_export_format),
    content = function(file) {
      save_plot_export(atac_tissue_violin_plot(), file,
                       input$atac_tissue_export_format,
                       input$atac_tissue_export_width,
                       input$atac_tissue_export_height)
    }
  )

  output$atac_legend <- renderUI({
    req(!is.null(scatac))
    palette <- atac_palette()
    mode <- if (identical(input$atac_tsne_color, "tissue")) "tissue" else "celltype"
    active <- atac_active_group()
    tags$div(
      class = "rna-legend-list",
      lapply(seq_along(palette), function(i) {
        group <- names(palette)[[i]]
        actionButton(
          sprintf("atac_%s_%02d", mode, i),
          label = tags$span(
            tags$span(class = "rna-legend-dot",
                      style = paste0("background-color: ", palette[[i]], ";")),
            tags$span(group)
          ),
          class = paste("rna-legend-item", if (identical(active, group)) "is-active"),
          `aria-pressed` = if (identical(active, group)) "true" else "false"
        )
      })
    )
  })

  output$atac_map <- renderUI({
    if (is.null(scatac)) {
      empty_view("snATAC-seq t-SNE", "Cell map will appear here",
                 "The annotated snATAC-seq cells have not been connected.", "tsne-empty")
    } else {
      tags$div(
        class = "rna-plot-layout has-celltype-legend",
        tags$div(class = "rna-plot-square",
                 plotly::plotlyOutput("atac_tsne", width = "100%", height = "100%")),
        tags$aside(
          class = "rna-legend-panel",
          tags$div(class = "rna-legend-heading",
                   tags$span(class = "eyebrow",
                             if (identical(input$atac_tsne_color, "tissue")) "TISSUES" else "CELL TYPES"),
                   actionLink("atac_show_all", "Show all")),
          uiOutput("atac_legend")
        )
      )
    }
  })

  output$atac_tsne_highlight_status <- renderText({
    req(!is.null(scatac))
    index <- visible_atac_cells()
    total <- length(index)
    active <- atac_active_group()
    if (is.null(active)) {
      return(paste(format(total, big.mark = ","), "cells shown"))
    }
    groups <- if (identical(input$atac_tsne_color, "tissue"))
      scatac$cells$tissue[index] else scatac$cells$cell_type[index]
    selected <- sum(groups == active)
    paste(format(total, big.mark = ","), "cells shown ·",
          format(selected, big.mark = ","), active, "highlighted ·",
          format(total - selected, big.mark = ","), "other cells in gray")
  })

  output$atac_tsne <- plotly::renderPlotly({
    req(!is.null(scatac))
    cells <- scatac$cells[visible_atac_cells(), , drop = FALSE]
    palette <- atac_palette()
    groups <- if (identical(input$atac_tsne_color, "tissue")) cells$tissue else
      cells$cell_type
    active <- atac_active_group()
    if (!is.null(active) && !active %in% names(palette)) active <- NULL
    hover <- paste0(cells$cell_id, "<br>", cells$cell_type, " · ",
                    cells$tissue, "<br>Sample: ", cells$sample)
    if (is.null(active)) {
      plot <- plotly::plot_ly(source = "atac_tsne")
      for (group in names(palette)) {
        selected <- which(groups == group)
        if (!length(selected)) next
        plot <- plotly::add_trace(
          plot, x = cells$tsne_1[selected], y = cells$tsne_2[selected],
          type = "scattergl", mode = "markers", inherit = FALSE,
          customdata = cells$cell_id[selected], text = hover[selected],
          hoverinfo = "text", showlegend = FALSE,
          marker = list(size = 3, opacity = 0.72, color = unname(palette[[group]]))
        )
      }
    } else {
      background <- groups != active
      plot <- plotly::plot_ly(
        x = cells$tsne_1[background], y = cells$tsne_2[background],
        type = "scattergl", mode = "markers", source = "atac_tsne",
        customdata = cells$cell_id[background], text = hover[background],
        hoverinfo = "text", showlegend = FALSE,
        marker = list(size = 3, opacity = 0.58, color = "#999999")
      )
      plot <- plotly::add_trace(
        plot, x = cells$tsne_1[!background], y = cells$tsne_2[!background],
        type = "scattergl", mode = "markers", inherit = FALSE,
        customdata = cells$cell_id[!background], text = hover[!background],
        hoverinfo = "text", showlegend = FALSE,
        marker = list(size = 3, opacity = 0.9, color = unname(palette[[active]]))
      )
    }
    plotly::layout(
      plot,
      xaxis = list(title = "t-SNE 1", showgrid = FALSE, zeroline = FALSE),
      yaxis = list(title = "t-SNE 2", showgrid = FALSE, zeroline = FALSE,
                   scaleanchor = "x", scaleratio = 1),
      showlegend = FALSE,
      margin = list(l = 55, r = 25, t = 20, b = 60),
      hovermode = "closest"
    )
  })

  output$atac_cell_details <- renderUI({
    if (is.null(scatac)) return(NULL)
    click <- suppressWarnings(plotly::event_data("plotly_click", source = "atac_tsne"))
    if (is.null(click) || is.null(click$customdata)) {
      return(tags$p("Click a cell in the snATAC-seq t-SNE to inspect its annotation and sample."))
    }
    cell_index <- match(as.character(click$customdata[[1]]), scatac$cells$cell_id)
    if (is.na(cell_index)) return(NULL)
    cell <- scatac$cells[cell_index, ]
    tags$dl(class = "cell-details",
            tags$dt("Cell ID"), tags$dd(cell$cell_id),
            tags$dt("Cell type"), tags$dd(cell$cell_type),
            tags$dt("Tissue"), tags$dd(cell$tissue),
            tags$dt("Sample"), tags$dd(cell$sample))
  })

  atac_tsne_download_plot <- reactive({
    req(!is.null(scatac))
    cells <- scatac$cells[visible_atac_cells(), , drop = FALSE]
    is_tissue <- identical(input$atac_tsne_color, "tissue")
    if (is_tissue) cells$cell_type <- cells$tissue
    palette <- atac_palette()
    active <- atac_active_group()
    if (!is.null(active) && !active %in% names(palette)) active <- NULL
    atlas_tsne_export_plot(cells, "celltype", palette,
                           active_type = active,
                           legend_title = if (is_tissue) "Tissue" else "Cell type")
  })

  output$atac_tsne_download <- downloadHandler(
    filename = function() {
      format <- plot_export_format(input$atac_tsne_export_format)
      group <- if (identical(input$atac_tsne_color, "tissue")) "tissues" else "celltypes"
      tissue <- if (identical(input$atac_tsne_color, "tissue") &&
                    !is.null(atac_active_group()))
        paste0("highlight_", atac_active_group()) else "all_tissues"
      paste0("rice_atlas_atac_tsne_", group, "_", tissue, ".", format)
    },
    content = function(file) {
      save_plot_export(atac_tsne_download_plot(), file,
                       input$atac_tsne_export_format,
                       input$atac_tsne_export_width,
                       input$atac_tsne_export_height)
    }
  )

  output$rna_cell_details <- renderUI({
    if (is.null(scrna)) return(tags$p("Cell annotations will appear here."))
    click <- suppressWarnings(plotly::event_data("plotly_click", source = "rna_tsne"))
    if (is.null(click) || is.null(click$customdata)) {
      return(tags$p("Click a cell in the t-SNE view to inspect its annotation and sample."))
    }
    cell_index <- match(as.character(click$customdata[1]), scrna$cells$cell_id)
    if (is.na(cell_index)) return(tags$p("Select a cell to see its details."))
    cell <- scrna$cells[cell_index, ]
    tags$dl(
      class = "cell-details",
      tags$dt("Cell ID"), tags$dd(cell$cell_id),
      tags$dt("Cell type"), tags$dd(cell$cell_type),
      tags$dt("Tissue"), tags$dd(cell$tissue),
      tags$dt("Sample"), tags$dd(cell$sample)
    )
  })

  output$rna_expression_summary <- renderUI({
    if (is.null(scrna)) return(tags$p("Gene-expression summaries will appear here."))
    gene <- selected_rna_gene()
    if (is.null(gene)) return(tags$p("Search a gene to compare its expression across cell types."))
    index <- visible_rna_cells()
    if (!length(index))
      return(tags$p("No cells match the selected tissue and cell-type filters."))
    cells <- scrna$cells[index, , drop = FALSE]
    expression <- rna_expression()[index]
    groups <- split(seq_along(index), cells$cell_type)
    summary <- data.frame(
      cell_type = names(groups),
      mean = vapply(groups, function(i) mean(expression[i]), numeric(1)),
      percent = vapply(groups, function(i) mean(expression[i] > 0) * 100, numeric(1))
    )
    summary <- head(summary[order(-summary$mean), ], 12L)
    tags$div(
      tags$p(class = "summary-gene", paste(gene$gene_id, "· top cell types")),
      tags$table(
        class = "rna-summary-table",
        tags$thead(tags$tr(tags$th("Cell type"), tags$th("Mean"), tags$th("% cells"))),
        tags$tbody(lapply(seq_len(nrow(summary)), function(i) {
          tags$tr(tags$td(summary$cell_type[i]),
                  tags$td(sprintf("%.2f", summary$mean[i])),
                  tags$td(sprintf("%.1f", summary$percent[i])))
        }))
      )
    )
  })

  observeEvent(input$home_guide, go_to("guide"))

  observeEvent(input$home_search, {
    query <- parse_home_query(input$home_query)
    if (is.null(query)) {
      home_query_state(NULL)
      showNotification("Enter a RAPDB ID such as Os12g0291100, or a region such as 1:100000-120000.",
                       type = "warning", duration = 6)
      return()
    }
    home_query_state(query)
  })

  output$home_results <- renderUI({
    query <- home_query_state()
    req(query)

    gene_query <- identical(query$kind, "gene")
    rna_state <- if (!gene_query) {
      "not_applicable"
    } else if (is.null(scrna)) {
      "pending"
    } else if (is.null(find_rna_gene(query$value))) {
      "unavailable"
    } else {
      "available"
    }
    atac_state <- if (!gene_query) {
      if (is.null(scatac_genome)) "pending" else if
        (is.null(find_genome_region(query$value))) "unavailable" else "available"
    } else if (!is.null(find_atac_gene_score(query$value)) ||
               !is.null(find_genome_region(query$value))) {
      "available"
    } else if (is.null(scatac_matrices) && is.null(scatac_genome)) {
      "pending"
    } else {
      "unavailable"
    }
    rna_description <- switch(
      rna_state,
      available = "View this gene's expression across cells and cell types on the t-SNE map.",
      unavailable = "This gene ID is not present in the snRNA-seq expression matrix.",
      pending = "The snRNA-seq atlas will show this gene when final data are connected.",
      not_applicable = "Expression on a t-SNE view requires a RAPDB gene ID."
    )
    atac_description <- switch(
      atac_state,
      available = if (gene_query)
        "View gene score, chromatin accessibility, and nearby trait-associated SNPs." else
        "View chromatin accessibility, peaks, trait-associated SNPs, and nearby genes.",
      unavailable = if (gene_query)
        "This gene ID is not present in the snATAC-seq atlas." else
        "This interval is outside the snATAC-seq reference chromosomes.",
      pending = if (gene_query)
        "The snATAC-seq gene score will appear when matrix data are connected." else
        "Genome coverage, peaks, and links for this interval are being connected."
    )
    tags$section(
      class = "home-results",
      tags$div(
        class = "results-heading",
        tags$div(tags$span(class = "eyebrow", "ATLAS SEARCH"),
                 tags$h2(paste("Results for", query$label))),
        tags$span(class = "results-hint", "Cards become active when matching data are available")
      ),
      tags$div(
        class = "home-grid result-grid",
        home_result_card("01 / TRANSCRIPTOME", "snRNA-seq expression", rna_description,
                         "t-SNE and cell-type expression", rna_state,
                         "home_result_rna", "Open snRNA-seq Atlas"),
        home_result_card("02 / CHROMATIN",
                         if (gene_query) "snATAC-seq gene score" else "snATAC-seq accessibility",
                         atac_description,
                         if (identical(atac_state, "available"))
                           "1 bp coverage, peaks, SNPs, and peak–gene links" else
                         "Coverage, peaks, and peak–gene links", atac_state,
                         "home_result_atac", "Open snATAC-seq Browser")
      )
    )
  })

  observeEvent(input$home_result_rna, {
    query <- home_query_state()
    req(query, identical(query$kind, "gene"))
    gene <- find_rna_gene(query$value)
    req(gene)
    selected_rna_gene(gene)
    updateTextInput(session, "rna_gene", value = gene$gene_id)
    updateRadioButtons(session, "rna_color", selected = "expression")
    go_to("rna")
  })
  open_atac_gene_score <- function(feature) {
    updateTextInput(session, "atac_locus", value = feature)
    set_genome_query(feature, notify_missing = FALSE)
    if (!identical(input$atac_activity_matrix, "gene_scores") ||
        !identical(input$atac_activity_feature, feature)) {
      atac_pending_feature(feature)
    }
    if (identical(input$atac_activity_matrix, "gene_scores")) {
      updateSelectizeInput(session, "atac_activity_feature",
                           choices = atac_activity_choices(),
                           selected = feature, server = TRUE)
    } else {
      updateSelectInput(session, "atac_activity_matrix", selected = "gene_scores")
    }
    updateRadioButtons(session, "atac_activity_view", selected = "tsne")
    go_to("atac")
  }
  observeEvent(input$home_result_atac, {
    query <- home_query_state()
    req(query)
    if (identical(query$kind, "region")) {
      req(set_genome_query(query$value))
      updateTextInput(session, "atac_locus", value = query$value)
      go_to("atac")
    } else {
      feature <- find_atac_gene_score(query$value)
      if (!is.null(feature)) {
        open_atac_gene_score(feature)
      } else {
        req(set_genome_query(query$value))
        updateTextInput(session, "atac_locus", value = query$value)
        go_to("atac")
      }
    }
  })

  observeEvent(input$rna_to_atac, {
    query <- trimws(input$rna_gene)
    feature <- find_atac_gene_score(query)
    if (is.null(feature)) {
      updateTextInput(session, "atac_locus", value = query)
      go_to("atac")
    } else {
      open_atac_gene_score(feature)
    }
  })
  observeEvent(input$atac_to_rna, {
    updateTextInput(session, "rna_gene", value = trimws(input$atac_locus))
    go_to("rna")
  })

  observeEvent(input$rna_search, {
    query <- if (length(input$rna_gene) == 1L) trimws(input$rna_gene) else ""
    if (nzchar(query)) {
      gene <- find_rna_gene(query)
      if (is.null(gene)) {
        showNotification("This gene is not present in the snRNA-seq expression matrix.",
                         type = "warning", duration = 6)
        return()
      }
      selected_rna_gene(gene)
      updateRadioButtons(session, "rna_color", selected = "expression")
    }
    applied_rna_cell_filters(list(tissues = input$rna_tissue,
                                  celltypes = input$rna_celltype_filter))
  })

  observeEvent(input$atac_search, {
    query_text <- trimws(input$atac_locus)
    set_genome_query(query_text, notify_missing = FALSE)
    feature <- find_atac_gene_score(query_text)
    if (is.null(feature)) {
      query <- parse_home_query(query_text)
      if (is.null(query) || is.null(find_genome_region(query_text))) {
        showNotification("Search a RAPDB gene ID or interval within chromosomes 1–12.",
                         type = "warning", duration = 6)
      }
    } else {
      open_atac_gene_score(feature)
    }
  })
}

shinyApp(ui, server)
