if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

cran_pkgs <- c(
  "Seurat", 
  "dplyr", 
  "ggplot2", 
  "ggrepel",
  "tidyverse", 
  "symphony", 
  "ggpubr",
  "patchwork", 
  "grid", 
  "data.table"
)

bioc_pkgs <- c(
  "biomaRt", 
  "AUCell"
)

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg)
  }
}
