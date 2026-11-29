#install.packages("grid")
#install.packages("readr")
#install.packages("forestploter")

# Load required packages
library(grid)
library(readr)
library(forestploter)

# Read the Mendelian randomization analysis results
data=read.csv("table.MRresult_eqtl-a-ENSG00000055950.csv", header=T, sep=",", check.names=F)
# Read the gene list file
geneRT=read.table("interGenes.List.txt", header=F, sep="\t", check.names=F)
data=data[data$exposure %in% as.vector(geneRT[,1]),]
lineVec=cumsum(c(1,table(data[,c('exposure','outcome')])))

# Prepare the data
data$' ' <- paste(rep(" ", 5), collapse = " ")
data$'OR(95% CI)'=ifelse(is.na(data$or), "", sprintf("%.3f (%.3f to %.3f)", data$or, data$or_lci95, data$or_uci95))
data$pval = ifelse(data$pval<0.001, "<0.001", sprintf("%.3f", data$pval))
data$exposure = ifelse(is.na(data$exposure), "", data$exposure)
data$nsnp = ifelse(is.na(data$nsnp), "", data$nsnp)
data2=data[,c('exposure','outcome')]
data[duplicated(data2),]$exposure=""
data[duplicated(data2),]$outcome=""

# Set plot parameters
tm <- forest_theme(base_size = 16,   # Overall plot size
                   # Confidence interval shape, line type, width, color, and end-cap height
                   ci_pch = 15, ci_lty = 1, ci_lwd = 1.5, ci_col = "black", 
                   ci_fill="#339900FF",ci_Theight = 0.2, 
                   # Reference line shape, width, and color
                   refline_gp = gpar(lty = "dashed", lwd = 1, col = "grey20"),
                   # X-axis tick label font size
                   xaxis_gp = gpar(fontsize = 16, lwd = 1, cex = 1),
                   # Footnote size and color
                   footnote_gp = gpar(fontsize=16, cex = 0.6, col = "blue"))

# Draw the plot
plot <- forestploter::forest(data[, c("exposure","outcome","nsnp","method","pval"," ","OR(95% CI)")],
                             est = data$or,
                             lower = data$or_lci95,
                             upper = data$or_uci95,
                             ci_column = 6,          # Column containing confidence intervals
                             ref_line = 1,           # Reference line position
                             xlim = c(0.5, 1.5),    # X-axis range
                             ticks_at = c(0.5, 1, 1.5),    # X-axis ticks
                             theme = tm,            # Plot parameters
)

# Set confidence interval colors in the plot
boxcolor = c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC0000","#7E6148")
boxcolor = boxcolor[as.numeric(as.factor(data$method))]
for(i in 1:nrow(data)){
  plot <- edit_plot(plot, col=6,row = i, which = "ci", gp = gpar(fill = boxcolor[i],fontsize=25)) # Change the column containing the boxes
}

# Set the p-value font
pos_bold_pval = which(as.numeric(gsub('<',"",data$pval))<0.05)
if(length(pos_bold_pval)>0){
  for(i in pos_bold_pval){
    plot <- edit_plot(plot, col=5,row = i, which = "text", gp = gpar(fontface="bold"))  # Change the column containing p-values
  }
}

# Add line segments to the plot
plot <- add_border(plot, part = "header", row =1,where = "top",gp = gpar(lwd =2))
plot <- add_border(plot, part = "header", row = lineVec, gp = gpar(lwd =1))
# Set the font size and center the text
plot <- edit_plot(plot, col=1:ncol(data),row = 1:nrow(data), which = "text", gp = gpar(fontsize=12))
plot <- edit_plot(plot, col = 1:ncol(data), which = "text",hjust = unit(0.5, "npc"),part="header",
                  x = unit(0.5, "npc"))
plot <- edit_plot(plot, col = 1:ncol(data), which = "text",hjust = unit(0.5, "npc"),
                  x = unit(0.5, "npc"))

# Output the plot
pdf(file="forest.pdf", width=12, height=6)
print(plot)
dev.off()
