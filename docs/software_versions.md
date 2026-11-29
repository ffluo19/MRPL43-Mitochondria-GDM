# Software Versions

The manuscript methods report the following primary versions:

| Software | Version |
| --- | --- |
| R | 4.4.3 |
| SMR | 1.3.1 |
| TwoSampleMR | 0.6.29 |
| coloc | 5.2.3 |
| Seurat | 5.2.1 |
| Harmony | 1.2.4 or later |
| SingleR | 2.8.0 |
| CellChat | 1.6.1 |
| AUCell | 1.28.0 |
| Nebulosa | 1.16.0 |
| scTenifoldKnk | 1.0.2 |
| scTenifoldNet | 1.3 |
| clusterProfiler | 4.14.6 |
| ggplot2 | 3.5.2 |
| dplyr | 1.1.4 |

Bioconductor package versions should be matched to the Bioconductor release
compatible with the selected R version. `environment/install_dependencies.R`
provides installation commands; it does not pin a complete lockfile because the
workflow spans CRAN, Bioconductor, and GitHub packages.

Every long-running analysis script writes or can write an R `sessionInfo()` file
so that the exact environment used for a rerun can be retained alongside its
results.
