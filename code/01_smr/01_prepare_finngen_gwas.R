#!/usr/bin/env Rscript

# Convert the FinnGen R12 GDM summary statistics to the SMR .ma format.
# Usage:
#   Rscript 01_prepare_finngen_gwas.R [input_file] [manifest_file] [output_file]

library(dplyr)
library(tidyr)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
inputFile <- if (length(args) >= 1) args[[1]] else
  Sys.getenv("FINNGEN_GWAS", "finngen_R12_GEST_DIABETES.gz")
finnAnnFile <- if (length(args) >= 2) args[[2]] else
  Sys.getenv("FINNGEN_MANIFEST", "finngen_R12_manifest.tsv")
outputFile <- if (length(args) >= 3) args[[3]] else "outcome.ma"

if (!file.exists(inputFile)) {
  stop("FinnGen GWAS file not found: ", inputFile, call. = FALSE)
}
if (!file.exists(finnAnnFile)) {
  stop("FinnGen manifest not found: ", finnAnnFile, call. = FALSE)
}

# Read the annotation file and obtain the sample size
finn_info <- fread(finnAnnFile, data.table=F)
trait_row <- finn_info[grepl(inputFile, finn_info$path_https),]
sampleSize <- trait_row$num_cases + trait_row$num_controls

# Read the outcome data file
rt=data.table::fread(inputFile, header=T, sep="\t", check.names=F)

# Extract information from the input file
data=rename(rt,
            SNP=rsids,
            A1=alt,
            A2=ref,
            freq=af_alt,
            b=beta,
            se=sebeta,
            p=pval)
data=select(data, SNP, A1, A2, freq, b, se, p)

# Remove duplicate SNPs
data <-data %>% as_tibble() %>% separate_rows(SNP, sep = ",")
data=data[data$SNP!="",]
outTab=data[!duplicated(data$SNP),]

# Add the sample size to the data
outTab$n=sampleSize
# Output the result file
write.table(outTab, file = outputFile, sep = "\t", quote = FALSE, row.names = FALSE)

