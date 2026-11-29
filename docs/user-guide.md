# Rice Cell Atlas user guide

## Start the app

Install the package from its source directory and launch it with
`RiceAtlasApp::run_app()`. The installed package contains all data needed at
runtime; ArchR, Seurat, Arrow files, and the original analysis objects are not
required.

## Search the atlas

Enter a RAPDB gene ID such as `Os01g0100400` on Home. The result cards open the
scRNA and scATAC views when the gene is present. Enter a genomic interval such
as `1:100000-120000` to open the scATAC genome view; the RNA card is inactive
for interval searches.

## Explore scRNA expression

The scRNA t-SNE can be colored by cell type, tissue, or a gene's expression.
Click a group in the legend to highlight its cells while keeping other cells
visible in gray. For gene expression, enter a RAPDB ID or gene symbol, select
any tissues and cell types, then click **Update view**. An empty filter includes
all groups. Selections within a filter are combined, and the tissue and cell
type filters intersect. Matching cells are colored by expression; other cells
remain in gray. Violin or dot plots below the map summarize only the matching
cells. The expression color scale and export size can be adjusted.

## Explore scATAC activity

The scATAC cell map uses the `TSNE_withBatchEffect` embedding. In **Feature
activity**, choose a RAPDB gene score, TF motif, or peak interval. Activity is
shown on a t-SNE map or as violin plots by cell type and tissue. Select any
tissues and cell types, then click **Apply filters** to update both activity
views. Nonmatching cells remain visible in gray on t-SNE. The color scale and
export size can be adjusted.

## Inspect accessibility tracks

Search for a gene or interval in the scATAC browser, or enter a locus in the
**Accessibility tracks** panel. The panel initially shows all 22 cell type
coverage tracks. Choose **Tissues** to use the six tissue tracks. Select tracks
and click **Apply filters**; an empty selection shows every track in the chosen
group. Peak and peak–gene link layers can be toggled separately. Drag to zoom
and double click to reset the view.

Coverage is stored at 1 bp resolution and normalized to insertions per
million within each group. Peaks use the four classes from Supplementary Table
13; peaks absent from that table are assigned **Other peaks**. Gene models
show RAPDB IDs and strand arrows. The **Association** panel reports pairs
whose peak overlaps the current window and whose linked gene TSS lies inside
it. It lists every link drawn in the track, with its gene ID, peak interval,
correlation, and FDR. For display, a window can draw up to 500 peaks, 80 genes,
and 80 links.

Plots can be downloaded as PDF, PNG, or JPG with custom width and height.

## Download selected data

The **Downloads** page uses the selections already made in the atlas. For
scRNA, it exports the current gene's raw counts and log-normalized expression
for cells matching the applied tissue and cell-type filters, plus a matching
cell metadata CSV. The expression formula is
`log1p(raw_count / cells$n_count * 10000)`.

For scATAC, it exports the selected gene score, TF motif, or peak values and
metadata for cells matching the applied Feature activity filters. The bigWig
ZIP contains the applied cell-type or tissue tracks for the current genomic
window, at 1 bp resolution and in group CPM units. The peak annotation TSV
contains peaks overlapping that window. The peak–gene TSV contains links whose
peak overlaps the window and whose gene TSS lies inside it; after a gene
search, it contains only links for that gene. Select a gene, feature, tracks,
or locus in the atlas before using these downloads.
