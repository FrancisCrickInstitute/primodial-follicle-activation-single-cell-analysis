## Install the R packages used by workflows A and B into a user library, inside the apptainer image.
## Usage (from the repo root):
##   export R_LIBS_USER=/path/to/R/library/R-4.5 ; mkdir -p "$R_LIBS_USER"
##   apptainer exec --bind /path/to/data r450.python310.ubuntu.22.04.v3.sif Rscript env/install_r_packages.R
## Versions used for the validation runs (docs/validation/): Seurat 5.5.0, SeuratObject 5.4.0, uwot 0.2.4,
## Matrix 1.7.3, ggplot2 4.0.3, ggrepel 0.9.8, dplyr 1.2.1, tidyr 1.3.2, readr 2.1.5, readxl 1.4.5,
## tibble 3.3.1, stringr 1.6.0, scales 1.4.0, future 1.70.0, knitr 1.51, rmarkdown 2.31, patchwork 1.3.2,
## cowplot 1.2.0, circlize 0.4.18, DESeq2 1.48.2, ComplexHeatmap 2.24.1 (Bioconductor 3.21).
lib <- Sys.getenv("R_LIBS_USER"); stopifnot(nzchar(lib)); dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("Seurat", "SeuratObject", "uwot", "Matrix", "ggplot2", "ggrepel", "dplyr", "tidyr", "readr", "readxl",
          "tibble", "stringr", "scales", "future", "knitr", "rmarkdown", "patchwork", "cowplot", "circlize")
bioc <- c("DESeq2", "ComplexHeatmap")
install.packages(setdiff(cran, rownames(installed.packages())), lib = lib)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
BiocManager::install(setdiff(bioc, rownames(installed.packages())), version = "3.21", lib = lib, ask = FALSE, update = FALSE)
v <- sapply(c(cran, bioc), function(p) as.character(packageVersion(p, lib.loc = c(lib, .libPaths()))))
print(data.frame(package = names(v), version = v), row.names = FALSE)
