# RiceAtlasApp

RiceAtlasApp is an R Shiny package for exploring rice single-nucleus RNA-seq (snRNA-seq) and single-nucleus ATAC-seq (snATAC-seq) atlases. It provides t-SNE maps, gene expression and chromatin activity views, genome tracks with conserved elements, five histone marks, and trait-associated SNPs, peak annotations, peak–gene links, and downloads of selected data.

![RiceAtlasApp home page](docs/images/home.png)

## Install and run

On Windows, macOS, or Linux, run the following in the R or RStudio Console:

```r
install.packages(c("BiocManager", "remotes", "shiny", "Matrix", "plotly",
                   "ggplot2", "colourpicker", "zip"))
BiocManager::install(c("GenomicRanges", "GenomeInfoDb", "IRanges", "rtracklayer"),
                     ask = FALSE, update = FALSE)
remotes::install_github("heshidian/RiceAtlasApp", dependencies = FALSE,
                        build = FALSE, upgrade = "never", force = TRUE)
RiceAtlasApp::run_app()
```

The repository includes approximately 3.8 GB of atlas data, so installation
requires a substantial download and free disk space. If a dependency needs to
be compiled from source on Windows, install the matching
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) version first.
