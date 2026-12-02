# Rice Single-Nucleus Atlas user guide

## Start the app

Install the package from its source directory and launch it with
`RiceAtlasApp::run_app()`. The installed package contains all data needed at
runtime; ArchR, Seurat, Arrow files, and the original analysis objects are not
required.

## Search the atlas

Enter a RAPDB gene ID such as `Os12g0291100` on Home. The result cards open the
snRNA-seq and snATAC-seq views when the gene is present. Enter a genomic
interval such as `1:100000-120000` to open the snATAC-seq genome view; the
snRNA-seq card is inactive for interval searches.

## Explore snRNA-seq expression

The snRNA-seq t-SNE can be colored by cell type, tissue, or a gene's expression.
Click a group in the legend to highlight its cells while keeping other cells
visible in gray. For gene expression, enter a RAPDB ID or gene symbol, select
any tissues and cell types, then click **Update view**. An empty filter includes
all groups. Selections within a filter are combined, and the tissue and cell
type filters intersect. Matching cells are colored by expression; other cells
remain in gray. Violin or dot plots above the map summarize only the matching
cells. The expression color scale is inside the t-SNE panel, and export size
can be adjusted.

## Explore snATAC-seq activity

The snATAC-seq cell map uses the `TSNE_withBatchEffect` embedding. In **Feature
activity**, choose a RAPDB gene score, TF motif, or peak interval. Activity is
shown on a t-SNE map or as violin plots by cell type and tissue. Select any
tissues and cell types, then click **Apply filters** to update both activity
views. Nonmatching cells remain visible in gray on t-SNE. The color scale and
export size can be adjusted.

## Inspect accessibility tracks

Search for a gene or interval in the snATAC-seq browser, or enter a locus in the
**Accessibility tracks** panel. The panel initially shows five cell-type
coverage tracks for faster loading: Cortex, Epidermis, Inflorescence meristem
(IM), Mesophyll (MO), and Phloem. Choose **Tissues** to use the six tissue
tracks. Select tracks and click **Apply filters**; an empty selection shows
every track in the chosen group. Peak and peak–gene link layers can be toggled
separately. Drag to zoom and double click to reset the view.

Six reference annotation tracks are shown by default: conserved elements,
H3K23ac from leaf, H3K36me3 from seedling, H3K4me2 from seedling, H4K12ac
from seedling, and H4K16ac from leaf. Choose any combination in **Reference
annotation tracks** and click **Apply filters**; an empty selection hides these
six tracks. Intervals are positioned by their chromosome and genomic start and
end coordinates. The five histone tracks use the original BED chromosome
labels and 0-based BED starts converted to 1-based inclusive positions. The
conserved-element track uses the 1-based coordinates in its source RDS.
When a wide locus contains more than 2,000 intervals from one track, the plot
groups them into position-based display bins to keep the browser responsive.
The summary reports the original interval count; enter a narrower locus to
inspect individual intervals.

Coverage is stored at 1 bp resolution and normalized to insertions per
million within each group. Peaks use the four classes from Supplementary Table
13; peaks absent from that table are assigned **Other peaks**. Gene models
show RAPDB IDs and strand arrows. The SNP track shows trait-associated variants
from Supplementary Table 16. Each point is one SNP–trait association at its
genomic position. Point height shows −log10(P), capped at 25 for display;
hover for the exact value, trait, source database, and REF/ALT alleles. Four
records without a reported P value are drawn near the track baseline. The
**Association** panel reports peak–gene pairs
whose peak overlaps the current window and whose linked gene TSS lies inside
it. It lists every link drawn in the track, with its gene ID, peak interval,
correlation, and FDR. For display, a window can draw up to 500 peaks, 80 genes,
and 80 links.

Plots can be downloaded as PDF, PNG, or JPG with custom width and height.

## Download selected data

The **Downloads** page uses the selections already made in the atlas. For
snRNA-seq, it exports the current gene's raw counts and log-normalized expression
for cells matching the applied tissue and cell-type filters, plus a matching
cell metadata CSV. The expression formula is
`log1p(raw_count / cells$n_count * 10000)`.

For snATAC-seq, it exports the selected gene score, TF motif, or peak values and
metadata for cells matching the applied Feature activity filters. The bigWig
ZIP contains the applied cell-type or tissue tracks for the current genomic
window, at 1 bp resolution and in group CPM units. The peak annotation TSV
contains peaks overlapping that window. The peak–gene TSV contains links whose
peak overlaps the window and whose gene TSS lies inside it; after a gene
search, it contains only links for that gene. The SNP TSV contains all
SNP–trait association records in the current locus, including records with no
reported P value. Select a gene, feature, tracks, or locus in the atlas before
using these downloads.
