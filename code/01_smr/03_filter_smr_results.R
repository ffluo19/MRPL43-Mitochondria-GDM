#!/usr/bin/env Rscript

# Usage:
#   Rscript 03_filter_smr_results.R [SMR.result.symbol.txt] [SMR.filter.csv]

args <- commandArgs(trailingOnly = TRUE)
pvalFilter <- 0.05
heidiFilter <- 0.05
fdrFilter <- 0.05
smrFile <- if (length(args) >= 1) args[[1]] else "SMR.result.symbol.txt"
outputFile <- if (length(args) >= 2) args[[2]] else "SMR.filter.csv"

if (!file.exists(smrFile)) {
    stop("SMR result file not found: ", smrFile, call. = FALSE)
}

rt <- read.table(smrFile, header = TRUE, sep = "\t", check.names = FALSE)
data <- na.omit(rt)

# Benjamini-Hochberg FDR across all complete SMR tests.
data$FDR <- p.adjust(data$p_SMR, method = "BH")

outTab <- data[
    (data$p_SMR < pvalFilter) &
    (data$p_HEIDI > heidiFilter) &
    (data$FDR < fdrFilter),
]

outTab <- outTab[order(outTab$p_SMR), ]

write.csv(outTab, file = outputFile, row.names = FALSE)
