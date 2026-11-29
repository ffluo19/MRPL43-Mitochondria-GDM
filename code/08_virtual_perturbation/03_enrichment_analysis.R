#install.packages("colorspace")
#install.packages("stringi")
#install.packages("ggplot2")
#install.packages("circlize")
#install.packages("RColorBrewer")
#install.packages("ggpubr")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("org.Hs.eg.db")
#BiocManager::install("DOSE")
#BiocManager::install("clusterProfiler")
#BiocManager::install("enrichplot")
#BiocManager::install("ComplexHeatmap")


# Load required packages
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(circlize)
library(RColorBrewer)
library(dplyr)
library("ggpubr")
library(ComplexHeatmap)

pvalueFilter=0.05      # P-value filter threshold
p.adjustFilter=1       # Adjusted P-value filter threshold

rt=read.table("sigDiff_OE_MRPL43.txt", header=T, sep="\t", check.names=F)        # Read the differential analysis result file

# Extract differential gene names and convert gene names to gene IDs
genes=unique(as.vector(rt[,1]))
entrezIDs=mget(genes, org.Hs.egSYMBOL2EG, ifnotfound=NA)
entrezIDs=as.character(entrezIDs)
gene=entrezIDs[entrezIDs!="NA"]        # Remove genes with an NA gene ID
gene=gsub("c\\(\"(\\d+)\".*", "\\1", gene)
entrez_to_symbol <- setNames(names(entrezIDs), as.character(entrezIDs))

# GO enrichment analysis
kk=enrichGO(gene=gene, OrgDb=org.Hs.eg.db, pvalueCutoff=1, qvalueCutoff=1, ont="all", readable=T)
GO=as.data.frame(kk)
GO=GO[(GO$pvalue<pvalueFilter & GO$p.adjust<p.adjustFilter),]
# Output significantly enriched results
write.table(GO, file="GO.txt", sep="\t", quote=F, row.names = F)

# KEGG enrichment analysis
options(timeout = 600)
kk <- enrichKEGG(gene=gene, organism="hsa", pvalueCutoff=1, qvalueCutoff=1)
KEGG=as.data.frame(kk)
KEGG$geneID=as.character(vapply(
  strsplit(KEGG$geneID, "/"),
  function(ids) paste(unname(entrez_to_symbol[ids]), collapse="/"),
  character(1)
))
KEGG=na.omit(KEGG)
KEGG=KEGG[(KEGG$pvalue<pvalueFilter & KEGG$p.adjust<p.adjustFilter),]
# Save significantly enriched results
write.table(KEGG, file="KEGG.txt", sep="\t", quote=F, row.names = F)


##################### Draw bar chart #####################
KEGG=KEGG[,-c(1,2)]
KEGG=cbind(ONTOLOGY="KEGG", KEGG)
GK=rbind(GO, KEGG)
GK$ONTOLOGY=factor(GK$ONTOLOGY, levels=c("BP","CC", "MF","KEGG"))

# Select the top 5 most significantly enriched terms in each group for visualization
data_selected <- GK %>% arrange(ONTOLOGY, pvalue) %>% group_by(ONTOLOGY) %>% slice_head(n=5) %>% ungroup()
data_selected$log10p <- -log10(data_selected$pvalue)
data_selected <- data_selected %>% arrange(ONTOLOGY, desc(log10p)) %>% 
  mutate(Description = factor(Description, levels = rev(unique(Description))))

# Define plot colors
ontology_colors=c("BP"="#E178A8","CC"="#A0E070","MF"="#B5E1FF","KEGG"="#FFB143")

# Draw rectangles marking the groups on the left
group_positions <- data_selected %>%group_by(ONTOLOGY) %>% summarise(
  y_start = min(as.numeric(Description)), y_end = max(as.numeric(Description)),
  .groups = 'drop') %>%
  mutate(y_start = y_start - 0.4, y_end = y_end + 0.4)

# Draw the bar chart with labels inside the bars starting from 0
p <- ggplot(data_selected, aes(x = log10p, y = Description, fill = ONTOLOGY)) +
  geom_col(width = 0.8) +
  geom_rect(data = group_positions,
            aes(xmin = -max(data_selected$log10p)*0.15, xmax = -max(data_selected$log10p)*0.07, ymin = y_start, ymax = y_end,fill = ONTOLOGY),
            inherit.aes = FALSE, alpha = 0.8) +
  # Add group labels to the plot
  geom_text(data = group_positions,
            aes(x = -max(data_selected$log10p)*0.11, y = (y_start + y_end)/2, label = ONTOLOGY, fill = ONTOLOGY),
            inherit.aes = FALSE, size = 4, fontface = "bold", color = "black") +
  # Display function and pathway names in the bar chart
  geom_text(aes(label = Description, x = 0.05), hjust = 0, size = 3.5, 
            color = "black", fontface = "plain") + 
  scale_fill_manual(values = ontology_colors, name = "Ontology") + 
  # Set the x-axis range and adjust the left margin
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.05)),limits = c(-max(data_selected$log10p)*0.2, NA)) + 
  labs(title = "Enrichment Analysis", x = "-log10(pvalue)", y = "") +
  theme_void(base_size = 12) +  
  theme(axis.title.x = element_text(size = 12),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "right",legend.title = element_text(size = 11),
        legend.text = element_text(size = 10),
        plot.margin = margin(t = 10, r = 10, b = 10, l = 30, unit = "pt"),
        axis.line.x = element_line(color = "black", size = 0.3),
        axis.ticks.x = element_line(color = "black"),axis.text.x = element_text(size = 10) )
# Output the plot
pdf(file="barplot.pdf", width = 7.5, height = 6)
print(p)
dev.off()
