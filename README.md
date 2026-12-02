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

If `install_github()` fails to download the package on Windows, open the
[GitHub repository](https://github.com/heshidian/RiceAtlasApp), select
**Code > Download ZIP**, and extract the archive to a folder with an English
path. For example, if the extracted folder is `C:/RPackages/RiceAtlasApp-main`,
run the following in the R or RStudio Console:

```r
remotes::install_local("C:/RPackages/RiceAtlasApp-main",
                       dependencies = FALSE, build = FALSE,
                       upgrade = "never", force = TRUE)
RiceAtlasApp::run_app()
```

Replace `C:/RPackages/RiceAtlasApp-main` with the actual path to the extracted
folder on your computer.

The repository includes approximately 3.8 GB of atlas data, so installation
requires a substantial download and free disk space. If a dependency needs to
be compiled from source on Windows, install the matching
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) version first.

## App pages

### snRNA-seq Atlas

![snRNA-seq expression across cell types and tissues](inst/app/www/guide/02-snrna.png)

### snATAC-seq Browser: feature activity

![snATAC-seq feature activity](inst/app/www/guide/03-snatac-activity.png)

### snATAC-seq Browser: genome tracks

![Chromatin accessibility, reference annotations, and SNP tracks](inst/app/www/guide/04-genome-tracks.png)

### Downloads

![Downloads page](inst/app/www/guide/05-downloads.png)

### Guide

![Guide page](docs/images/guide.png)
