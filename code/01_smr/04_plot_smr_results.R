
#!/usr/bin/env Rscript

# Usage:
#   Rscript 04_plot_smr_results.R [SMR.result.symbol.txt] [SMR.filter.csv]

library(dplyr)
library(tidyr)
library(CMplot)

args <- commandArgs(trailingOnly = TRUE)
inputFile <- if (length(args) >= 1) args[[1]] else "SMR.result.symbol.txt"
geneFile <- if (length(args) >= 2) args[[2]] else "SMR.filter.csv"

if (!file.exists(inputFile)) {
  stop("SMR result file not found: ", inputFile, call. = FALSE)
}
if (!file.exists(geneFile)) {
  stop("Filtered SMR file not found: ", geneFile, call. = FALSE)
}

# Read the SMR result file
rt=read.table(inputFile, header=T, sep="\t", check.names=F)
rt=na.omit(rt)
rt=rt[rt$p_HEIDI>0.05,]

# Read the gene list file and extract genes to highlight
geneRT=read.csv(geneFile, header=T, sep=",", check.names=F)
geneName=as.vector(geneRT[,"Gene"])
showName=geneName
if(length(geneName)>100){showName=showName[1:100]}

# Prepare data for the Manhattan plot
data=rt[,c("Gene","ProbeChr","Probe_bp","p_SMR")]
colnames(data)=c("Gene","chr","bp","pvalue")

# Draw the Manhattan plot
CMplot(data,  plot.type="m",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=showName, highlight.text=showName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=15, height=8.5, verbose=TRUE)

CMplot(data,
       
       plot.type = "m",
       
       threshold=max(geneRT$p_SMR),# Threshold setting; Bonferroni correction = 0.01/nrow(Pmap), typically 1/total SNPs
       
       threshold.col=c('grey','black'),# Threshold line colors; make sure they correspond
       
       threshold.lty = c(1,2),# Threshold line types (7 = solid, 5 = dashed)
       
       threshold.lwd = c(1,1),# Threshold line widths; diagonal line width can also be adjusted (2 works best)
       
       amplify = T,# Enlarge significant SNP points
       
       signal.cex = c(1,1),# Size of significant SNP points; 2 or 3 is recommended
       
       signal.pch = c(20,20),# Shape of significant SNP points; 16 and 19 are circles
       
       signal.col =c("red","orange"),# Color of significant SNP points
       
       chr.den.col=c("darkgreen","yellow","red"))# Add SNP density; remove the final argument to omit it

# Draw the circos plot
CMplot(data,  plot.type="c",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=7, height=7, verbose=TRUE)




