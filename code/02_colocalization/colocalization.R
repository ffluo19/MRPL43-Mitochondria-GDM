#!/usr/bin/env Rscript

# Colocalization of FinnGen R12 GDM GWAS signals with IEU OpenGWAS eQTLs.
# Place this script, IEU.refer.txt, the FinnGen manifest, the GDM GWAS file,
# and the downloaded *.vcf.gz eQTL files in the same working directory.

library(dplyr)
library(data.table)
library(coloc)
library(VariantAnnotation)
library(gwasglue)
library(locuscomparer)

# Input files
drugFile <- Sys.getenv("IEU_REFERENCE", "IEU.refer.txt")
outcomeFile <- Sys.getenv("FINNGEN_GWAS", "finngen_R12_GEST_DIABETES.gz")
finnAnnFile <- Sys.getenv("FINNGEN_MANIFEST", "finngen_R12_manifest.tsv")

for (input_file in c(drugFile, outcomeFile, finnAnnFile)) {
  if (!file.exists(input_file)) {
    stop("Input file not found: ", input_file, call. = FALSE)
  }
}

# Read the reference file from the IEU database
drugRT=read.table(drugFile, header=T, sep="\t", check.names=F)
row.names(drugRT)=drugRT[,"id"]

# Get all files ending in vcf.gz in the directory (gene data)
allVcf=list.files(pattern="*.vcf.gz$")

# Read the outcome data file
data0=data.table::fread(outcomeFile, header=T, sep="\t", check.names=F)
finn_info <- fread(finnAnnFile, data.table=F)
trait_row <- finn_info[grepl(outcomeFile, finn_info$path_https),]
data0$ncase.outcome <- trait_row$num_cases
data0$ncontrol.outcome <- trait_row$num_controls
data0$samplesize.outcome <- trait_row$num_cases + trait_row$num_controls

# Extract outcome data
data1 <- data0 %>% dplyr::select("rsids","#chrom","pos","alt","ref",
                                 "af_alt","beta","sebeta","pval","samplesize.outcome","ncase.outcome")
colnames(data1) <- c('SNP','chrom',"pos",'effect_allele','other_allele',
                     "eaf","beta","se","P","samplesize","number_cases")
data2 <- as.data.frame(data1)
data2$varbeta <- data2$se^2
data2$MAF <- ifelse(data2$eaf<0.5,data2$eaf,1-data2$eaf)
data3 <- subset(data2, !duplicated(SNP))
data3$s <- data3$number_cases/data3$samplesize
data3$z = data3$beta/data3$se
GWASdataAll <- data3 %>% na.omit()


# Loop over VCF files (gene data)
outTab=data.frame()
for(eqtlFile in allVcf){
  possibleError=tryCatch({
    # Obtain gene position information
    eqtlID=gsub(".vcf.gz", "", eqtlFile)
    geneChr=drugRT[eqtlID, "Chr"]
    geneStart=drugRT[eqtlID, "Start"]
    geneEnd=drugRT[eqtlID, "End"]
    geneName=drugRT[eqtlID, "Symbol"]
    
    # Read the gene data file
    vcfRT <- readVcf(eqtlFile)
    data1=gwasvcf_to_TwoSampleMR(vcf=vcfRT, type="exposure")
    
    # Select exposure data
    data2 <- data1 %>% dplyr::select("SNP","chr.exposure","pos.exposure","effect_allele.exposure",
                                     "other_allele.exposure", "eaf.exposure","beta.exposure",
                                     "se.exposure", "pval.exposure", "samplesize.exposure")
    colnames(data2) <- c("SNP","chrom","Pos","effect_allele","other_allele",
                         "MAF","beta","se","P","samplesize")
    # Prepare data required for colocalization
    data3 <- as.data.frame(data2)
    data3$varbeta <- data3$se^2
    data3$z = data3$beta/data3$se
    data3 <- subset(data3, !duplicated(SNP))
    geneData <- data3 %>% filter(chrom==geneChr, Pos>geneStart-100000, Pos<geneEnd+100000) %>% na.omit()
    lead <- geneData %>% dplyr::arrange(P)
    leadPos <- lead$Pos[1]
    QTLdata <-  geneData %>% filter(Pos>leadPos-50000,Pos<leadPos+50000) %>% na.omit()
    
    # Colocalization analysis
    sameSNP <- intersect(QTLdata$SNP, GWASdataAll$SNP)
    QTLdata <- QTLdata[QTLdata$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
    GWASdata <- GWASdataAll[GWASdataAll$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
    coloc_data <- list(dataset1=list(snp=QTLdata$SNP,beta=QTLdata$beta,varbeta=QTLdata$varbeta,
                                     N=QTLdata$samplesize,MAF=QTLdata$MAF,z = QTLdata$z,
                                     pvalues=QTLdata$P,type="quant"), 
                       dataset2=list(snp=GWASdata$SNP,beta=GWASdata$beta,varbeta=GWASdata$varbeta,
                                     N=GWASdata$samplesize,MAF=GWASdata$MAF,z = GWASdata$z,
                                     pvalues=GWASdata$P,type="cc"))
    result <- coloc.abf(dataset1=coloc_data$dataset1, dataset2=coloc_data$dataset2)
    # Save colocalization analysis results
    result$results %>% dplyr::arrange(desc(SNP.PP.H4))
    outTab=rbind(outTab, data.frame(ID=eqtlID,
                                    Symbol=geneName,
                                    PP.H0=result$summary[2],
                                    PP.H1=result$summary[3],
                                    PP.H2=result$summary[4],
                                    PP.H3=result$summary[5],
                                    PP.H4=result$summary[6]))
    
    # Plot the figure
    GWAS_fn <- GWASdata[,c('SNP','P')] %>% dplyr::rename(rsid = SNP, pval = P)
    eQTL_fn <- QTLdata[,c('SNP','P')] %>% dplyr::rename(rsid = SNP, pval = P)
    pdf(file=paste0(eqtlID, "." , geneName, ".pdf"), width=8, height=6)
    print(locuscompare(in_fn1 = GWAS_fn, 
                       in_fn2 = eQTL_fn,
                       snp = NULL,
                       title1 = 'GWAS', 
                       title2 = 'eQTL'))
    dev.off()
  },error=function(e) e)
  if(inherits(possibleError, "error")){next}
}
# Output colocalization analysis results
write.csv(outTab, file="coloc.result.csv", row.names=F)
