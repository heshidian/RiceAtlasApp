# Publish RiceAtlasApp on GitHub

The package source contains about 3.8 GiB of bundled data across 1,419 files.
The largest file is about 22 MB, below GitHub's 100 MB limit for a regular Git
object. GitHub enforces a 2 GB limit per push, so the initial repository must
be pushed in several batches. Do not commit the 3.8 GB source tarball: a single
file of that size is too large for regular Git and for one GitHub Release
asset.

## Prepare the repository

Create an empty public repository named `RiceAtlasApp` on GitHub. Leave its
README, license, and `.gitignore` options unchecked because those files are
already in this package source. Then, from the `RiceAtlasApp` directory:

```sh
git init -b main
git remote add origin https://github.com/heshidian/RiceAtlasApp.git
git add .gitignore .Rbuildignore DESCRIPTION LICENSE LICENSE.md NAMESPACE README.md R man docs data-raw inst/app inst/extdata/scrna inst/extdata/scatac/genome
git add -- inst/extdata/scatac ':(exclude)inst/extdata/scatac/matrices/gene_score_all_cells' ':(exclude)inst/extdata/scatac/matrices/peak_all_cells'
git commit -m "Add app, metadata, RNA atlas, and genome tracks"
git push -u origin main
git add inst/extdata/scatac/matrices/gene_score_all_cells
git commit -m "Add full ATAC gene scores"
git push
git add inst/extdata/scatac/matrices/peak_all_cells
git commit -m "Add full ATAC peak matrix"
git push
git tag -a v0.0.1 -m "Rice Cell Atlas 0.0.1"
git push origin v0.0.1
```

Configure Git's user name and email if Git asks for them. Confirm
that each push completes before starting the next. If a push exceeds the 2 GB
limit, split that batch into chromosome directories and push each one
separately.

## Reader installation

Readers should clone the final repository, install the dependencies listed in
the README, and install the package from the source directory:

```sh
git clone --depth 1 https://github.com/heshidian/RiceAtlasApp.git
R CMD INSTALL RiceAtlasApp
```

Then launch the app from R with `RiceAtlasApp::run_app()`.
