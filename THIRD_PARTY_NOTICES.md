# Third-Party Notices

This repository uses or calls the following third-party software and resources:

- R and CRAN packages
- Bioconductor packages, including `VariantAnnotation`, `AUCell`,
  `clusterProfiler`, `SingleR`, and `celldex`
- `TwoSampleMR`, `ieugwasr`, `gwasglue`, and `gwasvcf`
- CellChat and its bundled signaling databases
- scTenifoldNet and scTenifoldKnk
- SMR 1.3.1
- PLINK and the 1000 Genomes EUR reference panel
- FinnGen, IEU OpenGWAS, GEO, MitoCarta3.0, and the AstraZeneca PheWAS Portal

These components retain their original licenses and terms of use. They are not
relicensed by this project.

`code/08_virtual_perturbation/scTenifoldOE.R` implements the overexpression
workflow used in this study by adapting the public scTenifoldNet and
scTenifoldKnk workflow. Users should also cite the original scTenifoldNet and
scTenifoldKnk publications and comply with their upstream licenses.
