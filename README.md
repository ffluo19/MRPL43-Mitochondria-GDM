# MRPL43 in Gestational Diabetes Mellitus

Analysis code for:

> Mechanistic Study of the Mitochondrial-Related Gene MRPL43 in Gestational
> Diabetes Mellitus: Based on Genetic Evidence and Virtual Gene Perturbation

This repository contains the R and command-line workflows used for SMR,
colocalization, two-sample Mendelian randomization, PheWAS visualization,
single-cell annotation, CellChat analysis, AUCell scoring, virtual gene
perturbation, and functional enrichment.

## Repository layout

| Directory | Analysis |
| --- | --- |
| `code/01_smr/` | FinnGen R12 formatting, SMR/HEIDI, filtering, Manhattan and circos plots |
| `code/02_colocalization/` | eQTL-GDM colocalization with `coloc` |
| `code/03_two_sample_mr/` | Instrument extraction, forward MR, forest plot, reverse MR |
| `code/04_phewas/` | Visualization of AstraZeneca PheWAS Portal exports |
| `code/05_cell_annotation/` | GSE212309 quality control, clustering, Harmony, SingleR annotation |
| `code/06_cellchat/` | CellChat comparison between GDM and control samples |
| `code/07_aucell/` | MitoCarta3.0 AUCell scoring and group comparisons |
| `code/08_virtual_perturbation/` | MRPL43 knockout, overexpression, and GO/KEGG enrichment |
| `data/manifests/` | Small public FinnGen manifest used to retrieve sample sizes |
| `docs/` | Data sources, software versions, and PLOS availability statements |

## Data sources

The study used public or controlled-access summary-level data. Raw input files
are not redistributed in this repository. See
[`docs/data_sources.md`](docs/data_sources.md) for accessions, URLs, expected
file names, and the source of each input.

Principal datasets:

- FinnGen Release 12 `finngen_R12_GEST_DIABETES` (18,581 cases; 263,483 controls)
- IEU OpenGWAS cis-eQTL data, including `eqtl-a-ENSG00000055950` for MRPL43
- GEO accession `GSE212309` single-cell RNA sequencing
- MitoCarta3.0 mitochondrial-related gene set
- AstraZeneca PheWAS Portal exports for MRPL43

No new human participant data were generated. The single-cell data were obtained
from GEO under the source dataset's terms of use.

## Software

The analyses were performed with R 4.4.3 and the package versions reported in
[`docs/software_versions.md`](docs/software_versions.md). SMR 1.3.1, PLINK, and
the 1000 Genomes EUR reference panel are external dependencies and are not
bundled.

Run each module from a directory containing that module's input files, or set
the environment variables documented in the scripts. For example:

```bash
cd code/03_two_sample_mr
Rscript 01_prepare_exposure_data.R
Rscript 02_run_two_sample_mr.R
Rscript 03_plot_forest.R
```

For the single-cell workflow:

```bash
export SCRNA_DATA_DIR=/path/to/GSE212309/10x_samples
cd code/05_cell_annotation
Rscript cell_annotation.R

cd ../06_cellchat
SEURAT_OBJECT=../05_cell_annotation/seurat_obj.rds Rscript cellchat_analysis.R

cd ../07_aucell
SEURAT_OBJECT=../05_cell_annotation/seurat_obj.rds \
MITO_GENE_SET=/path/to/Mito-RGs.csv \
Rscript aucell_scoring.R

cd ../08_virtual_perturbation
SEURAT_OBJECT=../05_cell_annotation/seurat_obj.rds \
Rscript 01_virtual_knockout.R
SEURAT_OBJECT=../05_cell_annotation/seurat_obj.rds \
Rscript 02_virtual_overexpression.R
Rscript 03_enrichment_analysis.R
```

On Windows PowerShell, set environment variables with `$env:NAME = "value"`.

## Outputs

Scripts write intermediate and final tables, figures, and `sessionInfo()` files
to their working directories. Output files are intentionally excluded from Git
to keep the repository focused on source code.

## Data and code availability

All code required to reproduce the analyses is available in this repository and
is archived on Zenodo. The exact statements for the manuscript are maintained in
[`docs/code_availability_statements.md`](docs/code_availability_statements.md).

The DOI of the archived release will be added to this README and the manuscript
statement when the Zenodo record is published.

## License

The code is released under the GNU General Public License v3.0 only
(`GPL-3.0-only`). Third-party software and packages retain their original
licenses; see [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

## Citation

Please cite the associated manuscript and the Zenodo software release. Citation
metadata are provided in [`CITATION.cff`](CITATION.cff).

## Contact

Please use the GitHub issue tracker for questions about running the code.
