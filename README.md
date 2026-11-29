# Rice Cell Atlas

An R package for exploring rice single-cell RNA and ATAC results. The scRNA
page contains the final annotated cells, t-SNE coordinates, and expression
data. The scATAC page contains an annotated t-SNE cell map and grouped gene
score, TF motif, and peak activity views. The genome browser contains
base-resolution ATAC insertion coverage, annotated peaks, peak–gene links,
and gene models with strand direction.

## Install and launch

Install from the package source directory with R 4.5.2 and the packages listed
in `DESCRIPTION` available:

```r
install.packages(c("shiny", "Matrix", "plotly", "ggplot2", "colourpicker", "zip"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GenomicRanges", "GenomeInfoDb", "IRanges", "rtracklayer"))
```

```r
install.packages(".", repos = NULL, type = "source")
RiceAtlasApp::run_app()
```

From the parent directory, build a distributable source archive with:

```sh
R CMD build RiceAtlasApp
R CMD INSTALL RiceAtlasApp_0.0.1.tar.gz
```

The source archive includes the bundled RNA, ATAC, and genome-track data.
Readers can install it without the original Seurat or ArchR objects. The
archive is several gigabytes, so allow sufficient disk space for building
and installation. After changing package code or bundled data, reinstall the
package and restart the running Shiny process.

## scRNA data

The bundled scRNA data were extracted from `all_data_annotated_V2.rds` using
the `tsne` reduction, `Celltype` and `tissues` annotations, and the `RNA`
assay. The app contains 112,702 cells and 37,748 genes. Counts are stored in
500-gene sparse shards and displayed as the object's exact log-normalized
values: `log1p(count / nCount_RNA * 10000)`. The transformation was checked
against the source object's `RNA` data layer. Gene symbols come from
`gene_id_map.rds`; 412 source genes have no entry in that map and retain their
RAPDB ID as the display name. Cell-type colors are taken from
`RNA_celltype_color` in `Colors.RData` and matched to the final `Celltype`
labels. The RNA tissue annotation and palette use **Pistil** for 4,186 cells;
the build script corrects the older source label when rebuilding the package.
The t-SNE plotting area is square. Color by cell type or tissue, then
click a legend item to highlight that group over all remaining cells in gray.
In annotation modes, the **Highlight tissue on t-SNE** menu provides the same
single-tissue highlight. Click a legend item again, choose **Show all**, or
select **All tissues** to restore the full palette. The caption below the map
reports the total and highlighted cell counts.

For a searched gene, the expression view offers three editable colors and an
automatic or manual t-SNE color-bar range. The **Tissues** and **Cell types**
filters both allow multiple selections. An empty filter includes all groups;
multiple choices within a filter are combined, and the two filters intersect.
Enter a gene and choose the filters, then click **Update view** to apply them
together. The same button can update the filters for the current gene.
The expression t-SNE keeps every cell visible: matching cells retain their
expression colors, and the others appear in gray beneath them. The two plots
beneath the t-SNE use only matching cells and show expression by cell type and
by tissue. Switch both between violin plots
(per-cell log-normalized expression) and dot plots (mean log-normalized
expression on the horizontal axis, with dot size showing the percentage of
cells with nonzero counts). The dot-plot color
range scales to group means independently of the t-SNE color-bar range.
The group plots use the full panel width and reserve the same space for group
labels, so the plotting regions stay aligned across cell types, tissues,
violin plots, and dot plots. Dot-plot legends sit below the plotting region.
Each current plot has its own download control for PDF, PNG, or JPG; raster
files are saved at 300 dpi. Group-plot downloads reflect the selected gene,
tissue and cell-type filters, plot type, and colors; t-SNE downloads reflect
the current highlight or expression colors and color-bar range. Each plot has separate
width and height inputs in centimeters (5–60 cm), which determine the saved
file size without changing the on-screen plot.

To rebuild the bundled data from the final inputs, run from the package
directory in an R environment with Seurat and Matrix installed:

```sh
Rscript data-raw/build_scrna_data.R /path/to/all_data_annotated_V2.rds /path/to/gene_id_map.rds /path/to/Colors.RData
```

The source paths are used by the build script only; the installed app reads
its bundled `inst/extdata/scrna` files.

## scATAC cell map

The bundled ATAC cell map was extracted from `2.proj_pass_filter_annotated.rds`.
It contains 91,109 cells, the `TSNE_withBatchEffect` embedding, `Celltype`,
`TissuesSub`, and sample IDs. The 22 cell-type colors come from
`ATAC_celltype_color` in `Colors.RData`; the six tissue colors come from its
`tissue_color` vector. The app bundles only these extracted coordinates and
annotations, so exploring the ATAC t-SNE does not require ArchR or the source
project at runtime. Users can color by cell type or tissue, highlight either
group over all remaining cells in gray, inspect a clicked cell, and download
the current map as PDF, PNG, or JPG with their chosen dimensions. The
**Highlight tissue on t-SNE** menu highlights a tissue without filtering cells.
The caption below the map confirms the total and highlighted cell counts.

The **Feature activity** panel reads the ArchR `GeneScoreMatrix`,
`TF-MotifMatrix`, and `PeakMatrix`. Gene searches use RAPDB IDs; the original
GeneScoreMatrix symbols remain in the feature catalog for traceability and
can be used as search aliases. TF motifs keep their source names and peaks use exact intervals, such as
`1:1411-1911`. The **t-SNE** view colors the same 91,109 cells by true
per-cell values for every catalog feature. Tissue and cell-type filters accept
multiple selections and intersect. Click **Apply filters** after selecting
groups; nonmatching cells remain visible in gray.
The **Violin plots** view shows distributions for the matching cells, with
separate plots by cell type and tissue. Users can choose three t-SNE colors and
set the color-bar minimum and maximum manually. The source values are
normalized gene score (`NormCounts`), motif deviation z-score, or peak insertion
count. The package bundles 37,849 RAPDB
gene scores, 263 motif z-scores, and 132,008 peak counts across the final
91,109 cells. Each t-SNE and violin plot has PDF, PNG, and JPG downloads with
chosen dimensions. The
per-cell gene and peak matrices are stored as small compressed sparse blocks
so the installed app can read one feature without loading the full matrix.
The per-cell activity matrices total approximately 3.2 GiB. Genome-track
data add further compressed files; the installed app reads them directly.

To rebuild the matrix summaries from the final project and its Arrow files,
run from the package directory in an R environment with ArchR installed:

```sh
Rscript data-raw/build_scatac_matrix_summaries.R /path/to/2.proj_pass_filter_annotated.rds /path/to/gene_id_map.rds
Rscript data-raw/build_scatac_motif_cells.R /path/to/2.proj_pass_filter_annotated.rds
Rscript data-raw/build_scatac_all_cells.R /path/to/2.proj_pass_filter_annotated.rds all all
```

The Arrow files must be present beside the project RDS when running the build
scripts. The installed app reads only `inst/extdata/scatac/matrices` and does
not need ArchR or Arrow files at runtime.

To rebuild these data, run from the package directory in an R environment with
ArchR installed:

```sh
Rscript data-raw/build_scatac_data.R /path/to/2.proj_pass_filter_annotated.rds /path/to/Colors.RData
```

## scATAC genome browser

The genome browser uses the final ArchR project's `GroupCoverages` for
`Celltype` and `TissuesSub`. Replicate pseudo-bulk coverage is combined within
each group and stored as exact 1 bp run-length encoded insertion counts for
chromosomes 1–12. The app reads only the selected group and chromosome. For
plotting a wide region, it averages the exact base-resolution signal into at
most 1,200 display bins; a view of 1,200 bp or less plots one point per base.
The displayed unit is group insertions per million per base. Track colors
reuse the ATAC cell-type and tissue palettes.

The peak set contributes 132,008 genomic intervals and their ArchR genomic
region labels (Promoter, Distal, Exonic, Intronic). The four peak classes shown
in the track come from `Supplementary Table 13.xlsx`: Gene-linked, Global
constitutive, Lineage constitutive, and Other peaks. Its 130,310 peak IDs all
match the final peak set; the 1,698 final peaks absent from that table are
assigned to **Other peaks** as specified by the atlas authors. Users can inspect
the class of an individual peak in the panel. Gene bodies and exons come from
the same ArchR project's gene annotation. The peak–gene track uses both positive and negative association
sheets in `Supplementary Table 11(1).xlsx`. Gene symbols in that spreadsheet
are uniquely converted to RAPDB IDs with `gene_id_map.rds`. Every imported
pair is checked against the final peak set and gene annotation. For readability,
the plot draws up to 500 peaks by peak score, 80 genes, and the 80 strongest
links whose endpoints fall in the current view; the panel reports the full
counts and the display limits. The genome build is IRGSP-1.0.

Search with a RAPDB ID or an interval such as `1:100000-120000` on Home or
the scATAC page. The **Accessibility tracks** panel also has a locus-range
search box for jumping directly to an interval; it updates to the current
coordinates after a search or zoom. The genome view initially shows all 22 cell-type tracks;
switch to **Tissues** to show all six tissue tracks. The filter in each mode
can narrow the displayed tracks, and an empty filter restores every track in
that mode. The group controls and peak/link toggles are in the **Accessibility
tracks** panel. Click **Apply filters** after selecting tracks. Gene models are
stacked in separate rows with their RAPDB IDs and strand direction beside
them. The **Association** panel lists all drawn gene–peak pairs with the peak
interval, correlation, and FDR; it counts pairs whose peak overlaps the current
window and whose linked gene TSS lies inside it. Toggle peaks and links, and
drag the plot to zoom. The view reloads from
its 1 bp stored signal after zooming. Export the current view as PDF, PNG, or
JPG with chosen dimensions.

To rebuild the genome-track files from the final project and supplementary
spreadsheet, run from the package directory in an R environment with ArchR,
rhdf5, S4Vectors, and readxl installed:

```sh
Rscript data-raw/build_scatac_genome.R /path/to/2.proj_pass_filter_annotated.rds "/path/to/Supplementary Table 11(1).xlsx" /path/to/gene_id_map.rds "/path/to/Supplementary Table 13.xlsx"
```

The build script reads the original GroupCoverages HDF5 files. The installed
package uses only `inst/extdata/scatac/genome` and does not need ArchR, HDF5,
Arrow, or the source spreadsheet at runtime.

## User guide

See [docs/user-guide.md](docs/user-guide.md) for a concise guide to the app.

For GitHub repository setup and staged data pushes, see
[docs/github-publishing.md](docs/github-publishing.md).

## Data downloads

The app's **Downloads** page exports the current scRNA gene and matching cell
metadata, or the current scATAC feature and matching cell metadata. It can
generate bigWigs for the applied cell-type or tissue tracks in the current
genomic window. Peak annotations and peak–gene links are also exported for
that window. bigWigs are generated from the bundled 1 bp coverage files when
requested, so they do not duplicate the coverage data in the package.

## License

The package and bundled data are released under the
[MIT License](LICENSE.md). The maintainer can be contacted at
`he_shidian@163.com`.
