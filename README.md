# RiceAtlasApp

RiceAtlasApp is an R Shiny package for exploring a rice single-cell RNA-seq and ATAC-seq atlas. It provides t-SNE maps, gene expression and chromatin activity views, genome tracks, peak annotations, peak–gene links, and downloads of selected data.

![RiceAtlasApp home page](docs/images/home.png)

## Install

Clone the repository in a terminal:

```sh
git clone https://github.com/heshidian/RiceAtlasApp.git
```

Install the required R packages in R:

```r
install.packages(c("shiny", "Matrix", "plotly", "ggplot2", "colourpicker", "zip", "BiocManager"))
BiocManager::install(c("GenomicRanges", "GenomeInfoDb", "IRanges", "rtracklayer"),
                     ask = FALSE, update = FALSE)
```

Install RiceAtlasApp from the directory containing the clone:

```sh
R CMD INSTALL RiceAtlasApp
```

## Run

```r
RiceAtlasApp::run_app()
```
