#!/usr/bin/env Rscript

cran_packages <- c(
  "BiocManager",
  "remotes",
  "dplyr",
  "tidyr",
  "data.table",
  "ggplot2",
  "patchwork",
  "ggrepel",
  "ggforce",
  "igraph",
  "RColorBrewer",
  "circlize",
  "ggpubr",
  "forestploter",
  "readr",
  "R.utils",
  "Matrix",
  "Seurat",
  "harmony",
  "plotly",
  "ggalluvial",
  "ggsci",
  "coloc",
  "CMplot"
)

bioc_packages <- c(
  "VariantAnnotation",
  "AUCell",
  "SingleR",
  "celldex",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "enrichplot",
  "ComplexHeatmap",
  "Nebulosa"
)

github_packages <- c(
  "MRCIEU/TwoSampleMR",
  "MRCIEU/ieugwasr",
  "MRCIEU/gwasglue",
  "MRCIEU/gwasvcf",
  "boxiangliu/locuscomparer",
  "cailab-tamu/scTenifoldNet",
  "cailab-tamu/scTenifoldKnk",
  "jinworks/CellChat"
)

install_if_missing <- function(package, installer) {
  if (!requireNamespace(package, quietly = TRUE)) {
    installer()
  }
}

for (package in cran_packages) {
  install_if_missing(package, function() install.packages(package))
}

for (package in bioc_packages) {
  install_if_missing(
    package,
    function() BiocManager::install(package, ask = FALSE, update = FALSE)
  )
}

for (package in github_packages) {
  package_name <- sub("^.*/", "", package)
  install_if_missing(
    package_name,
    function() remotes::install_github(package, upgrade = "never")
  )
}
