# Data Sources

## FinnGen gestational diabetes GWAS

- Dataset: `finngen_R12_GEST_DIABETES`
- Release: FinnGen R12
- Cases: 18,581
- Controls: 263,483
- URL: https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_GEST_DIABETES.gz
- Manifest: https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_manifest.tsv
- Local expected filename: `finngen_R12_GEST_DIABETES.gz`

The manifest row used by the code is retained at
`data/manifests/finngen_R12_manifest.tsv`.

## IEU OpenGWAS cis-eQTL data

- Portal: https://opengwas.io/
- MRPL33: `eqtl-a-ENSG00000243147`
- MRPL43: `eqtl-a-ENSG00000055950`
- SUPV3L1: `eqtl-a-ENSG00000156502`
- TWNK: `eqtl-a-ENSG00000107815`
- Expected VCF filenames: `<dataset-id>.vcf.gz`

For example, the MRPL43 file is `eqtl-a-ENSG00000055950.vcf.gz`. Access and
authentication requirements may change; users should follow the current
OpenGWAS download instructions.

## Single-cell transcriptomics

- GEO accession: `GSE212309`
- URL: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212309
- Samples used in the manuscript: 3 GDM cases and 4 controls
- Expected input format: one 10x Genomics sample directory per biological sample

The sample directory names should identify GDM samples so that the annotation
script can construct the `group` field.

## Mitochondrial-related genes

- Resource: MitoCarta3.0
- Resource page: https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways
- Used in the manuscript: 1,136 mitochondrial-related genes
- Expected AUCell input: a single-column CSV named `Mito-RGs.csv`

## PheWAS

- Portal: https://azphewas.com/
- Gene queried: MRPL43
- Significance threshold used in the manuscript: `P < 2e-9`
- Expected input files:
  - `MRPL43_binary_*_PheWAS_Portal.csv`
  - `MRPL43_cont_*_PheWAS_Portal.csv`

The PheWAS Portal export interface may change. The visualization script expects
the column names used by the downloaded portal export.

## External reference data and tools

- SMR 1.3.1: https://yanglab.westlake.edu.cn/software/smr/
- PLINK: https://www.cog-genomics.org/plink/
- 1000 Genomes EUR PLINK reference panel used by SMR and two-sample MR

The SMR executable, PLINK executable, 1000 Genomes reference panel, and
single-cell matrices are not included in this repository.
