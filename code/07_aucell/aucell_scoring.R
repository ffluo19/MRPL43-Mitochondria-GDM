#-------------------
# 1. Load required packages
#-------------------
library(AUCell)
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(AnnotationDbi)  # Used for gene name conversion
library(org.Hs.eg.db)   # Human gene annotation database (adjust for species)

seurat_rds <- Sys.getenv("SEURAT_OBJECT", "seurat_obj.rds")
if (!file.exists(seurat_rds)) {
  stop("Annotated Seurat object not found: ", seurat_rds, call. = FALSE)
}
seurat_obj <- readRDS(seurat_rds)
if (!"SingleR_labels" %in% colnames(seurat_obj@meta.data)) {
  stop("The Seurat object must contain SingleR_labels.", call. = FALSE)
}
if (!"group" %in% colnames(seurat_obj@meta.data)) {
  stop("The Seurat object must contain a group column (NC/GDM).", call. = FALSE)
}

#-------------------
# 2. Read and process the gene set (single-column format)
#-------------------
# Read the CSV gene set (assuming no header row and that the entire column contains gene symbols)
gene_set_file <- Sys.getenv("MITO_GENE_SET", "Mito-RGs.csv")
if (!file.exists(gene_set_file)) {
  stop("Mitochondrial gene set not found: ", gene_set_file, call. = FALSE)
}
gene_sets_data <- read.csv(
  gene_set_file,
  header = FALSE,          # No header row
  stringsAsFactors = FALSE
)

# Convert the entire column into one gene set (assuming all genes belong to the same pathway)
gene_list <- as.character(gene_sets_data$V1)  # V1 is the default column name
geneSets <- list(CUSTOM_GENE_SET = gene_list)  # Wrap in a list

# View basic gene set information
cat("Gene set contains ", length(gene_list), " genes\n")
cat("First 10 genes:\n")
print(head(gene_list, 10))

#-------------------
# 3. Extract the single-cell expression matrix
#-------------------
# Obtain the expression matrix from the Seurat object
expr_matrix <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")  # Normalized data

# View the gene name format in the expression matrix
cat("Example gene names in expression matrix:\n")
print(head(rownames(expr_matrix)))

#-------------------
# 4. Gene symbol matching check and conversion
#-------------------
# Check the match between the gene set and expression matrix
matched_genes <- intersect(rownames(expr_matrix), gene_list)
cat("Gene match rate: ", length(matched_genes), "/", length(gene_list), 
    " (", round(length(matched_genes)/length(gene_list)*100, 2), "%)\n", sep="")

# If the match rate is below 50%, try converting gene names
if(length(matched_genes) / length(gene_list) < 0.5) {
  cat("Warning: gene match rate is too low; attempting to convert gene name format...\n")
  
  # Try converting ENSEMBL IDs or ENTREZ IDs to gene symbols
  tryCatch({
    # First infer the gene name type in the expression matrix (automatic format detection)
    if(all(grepl("^ENS", rownames(expr_matrix)))) {
      keytype <- "ENSEMBL"  # ENSEMBL ID format
    } else if(all(grepl("^[0-9]+$", rownames(expr_matrix)))) {
      keytype <- "ENTREZID"  # Numeric-only identifiers are likely ENTREZ IDs
    } else {
      keytype <- "SYMBOL"   # Try gene symbols by default
    }
    
    # Convert gene names
    mapped_symbols <- mapIds(
      org.Hs.eg.db,  # Select the correct annotation package for the species
      keys = rownames(expr_matrix),
      column = "SYMBOL",
      keytype = keytype,
      multiVals = "first"
    )
    
    # Replace gene names in the expression matrix
    original_genes <- rownames(expr_matrix)
    rownames(expr_matrix) <- ifelse(is.na(mapped_symbols), original_genes, mapped_symbols)
    
    # Recheck the match
    matched_genes <- intersect(rownames(expr_matrix), gene_list)
    cat("Match rate after gene name conversion: ", length(matched_genes), "/", length(gene_list), 
        " (", round(length(matched_genes)/length(gene_list)*100, 2), "%)\n", sep="")
    
  }, error = function(e) {
    cat("Gene name conversion failed: ", e$message, "\n")
    cat("Continuing with original gene names...\n")
  })
}

#-------------------
# 5. Filter and build a valid gene set
#-------------------
# Filter the gene set to retain only genes present in the expression matrix
filtered_geneSets <- lapply(geneSets, function(genes) {
  intersect(genes, rownames(expr_matrix))
})

# Check the size of the filtered gene set
filtered_size <- length(filtered_geneSets[[1]])
cat("Filtered gene set size: ", filtered_size, " genes\n")

# Warn if too few genes remain after filtering
if(filtered_size < 5) {
  warning("The filtered gene set contains fewer than 5 genes; analysis results may be unreliable")
}

#-------------------
# 6. Run AUCell analysis
#-------------------
# Create output directory
dir.create("AUCell_results", showWarnings = FALSE)

# Build the cell-gene ranking matrix
cells_rankings <- AUCell_buildRankings(
  expr_matrix,
  nCores = 1,  # Set to 1 to allow subsequent plotting
  plotStats = T
)

# Calculate AUC values
cells_AUC <- AUCell_calcAUC(
  geneSets = filtered_geneSets,
  rankings = cells_rankings,
  nCores = 1,
  aucMaxRank = nrow(cells_rankings) * 0.1  # Consider the top 10% of genes
)


#-------------------
# 7. Determine thresholds and visualize
#-------------------
# Generate threshold histograms (displayed directly in RStudio)
# Change the gene set name in cells_AUC from CUSTOM_GENE_SET to Mito-RGs
names(cells_AUC) <- "Mito-RGs"

# Run the threshold exploration plotting code
cells_assignment <- AUCell_exploreThresholds(
  cells_AUC,
  plotHist = TRUE,
  assign = TRUE,
  nCores = 1
)


# Load required packages
library(ggplot2)
library(dplyr)
library(ggrepel)  

# Correctly extract AUC as a numeric vector (prevents errors when writing the matrix to metadata)
seurat_obj$AUC_score <- as.numeric(getAUC(cells_AUC)[1, ]) 

# Build the data frame (UMAP coordinate columns named UMAP_1 and UMAP_2)
umap_df <- data.frame(
  UMAP_1 = Embeddings(seurat_obj, "umap")[, 1],
  UMAP_2 = Embeddings(seurat_obj, "umap")[, 2],
  AUC = seurat_obj$AUC_score,
  CellType = seurat_obj$SingleR_labels
)
# Extract the columns required for plotting and remove duplicates
plot_data <- umap_df %>% 
  dplyr::select(UMAP_1, UMAP_2, AUC, CellType) %>% 
  distinct()

# Find label positions for each cell type (median coordinates for each cell type)
label_data <- plot_data %>% 
  group_by(CellType) %>% 
  summarise(
    UMAP_1 = median(UMAP_1, na.rm = TRUE), 
    UMAP_2 = median(UMAP_2, na.rm = TRUE),
    .groups = "drop"
  )

# Sort data by ascending AUC: draw low scores first and high scores on top to avoid occlusion
plot_data <- plot_data %>% arrange(AUC)

# Plot UMAP with a gradient: low AUC="#367db0" (blue), high AUC="#3d9f3c" (green)
plot_B <- ggplot() +
  geom_point(
    data = plot_data, 
    aes(x = UMAP_1, y = UMAP_2, color = AUC), 
    size = 0.3 
  ) +
  # Continuous color gradient: blue to green
  scale_color_gradient(
    low = "#9dc7dd",
    high = "#3d9f3c",
    limits = c(min(plot_data$AUC, na.rm = TRUE), max(plot_data$AUC, na.rm = TRUE)), 
    oob = scales::squish,
    name = "AUC" 
  ) +
  # Cell type labels
  geom_label_repel(
    data = label_data, 
    aes(x = UMAP_1, y = UMAP_2, label = CellType), 
    size = 3.5, 
    fontface = "bold",
    box.padding = unit(0.5, "lines"), 
    point.padding = unit(0.3, "lines"), 
    segment.color = "grey50", 
    segment.size = 0.3, 
    force = 1, 
    max.overlaps = Inf, 
    fill = alpha("white", 0.7),
    label.size = 0.2, 
    label.padding = unit(0.2, "lines") 
  ) +
  labs(
    title = "Mito-RGs AUC Score Distribution",
    x = "UMAP 1", 
    y = "UMAP 2"
  ) +
  theme_bw() + 
  theme(
    panel.grid = element_blank(), # Remove grid lines
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1), # Black border
    
    plot.title = element_text(hjust = 0, size = 16, face = "bold"), # Left-align title
    axis.title = element_text(size = 14), 
    axis.text = element_text(size = 12), 
    legend.title = element_text(size = 14), 
    legend.text = element_text(size = 12)
  )

print(plot_B)
# Save the plot
ggsave("AUCell_results/UMAP_AUC.pdf", plot_B, width = 8, height = 6)


#==================== Additional code (appended after your original code) ====================
# Custom cell type colors
cell_colors <- c(
  "#DD3F4E",  # Bright red
  "#FFBF00",  # Orange-yellow
  "#019477",  # Dark green
  "#40B5AD",  # Teal
  "#6495ED",  # Bright blue
  "#BF40BF",  # Bright purple
  "#CF9FFF",  # Light violet
  "#953553",  # Dark red-brown
  "#FA8072",  # Bright red-orange
  "#FFD580"   # Light yellow
)

# Build the plotting data frame (containing CellType, group, and AUC)
violin_df <- data.frame(
  CellType = seurat_obj$SingleR_labels,
  group = seurat_obj$group,
  AUC = seurat_obj$AUC_score
) %>% na.omit()

#-------- Figure 1: violin plot of AUC ~ CellType, no points, mitochondrial title, all text in black --------
p_violin <- ggplot(violin_df, aes(x = CellType, y = AUC, fill = CellType)) +
  geom_violin(scale = "width", trim = TRUE, alpha = 0.8) +
  scale_fill_manual(values = cell_colors) +
  labs(title = "Mito-RGs AUC score distribution across cell types",
       x = "Cell Type", y = "AUC") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth =1),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, colour = "black"),
    axis.text.y = element_text(size =12, colour = "black"),
    axis.title = element_text(size=14, colour = "black"),
    plot.title = element_text(hjust =0.5, size=16, face="bold", colour = "black"),
    legend.position = "none"
  )
print(p_violin)
ggsave("AUCell_results/Mitochondrial_AUC_violin_celltype.pdf", p_violin, width = 10, height = 6)

#-------- Figure 2: box plot comparing NC vs GDM for each cell type, group colors, significance markers, mitochondrial title --------
group_colors <- c("NC"="#9dc7dd", "GDM"="#9ed17b")
# First calculate statistics for significance markers
stat_res <- violin_df %>%
  group_by(CellType) %>%
  group_modify(~{
    auc_nc <- .x$AUC[.x$group == "NC"]
    auc_gdm <- .x$AUC[.x$group == "GDM"]
    if(length(auc_nc)>=3 & length(auc_gdm)>=3){
      wt <- wilcox.test(auc_gdm, auc_nc)
      data.frame(
        n_NC = length(auc_nc),
        n_GDM = length(auc_gdm),
        median_NC = median(auc_nc),
        median_GDM = median(auc_gdm),
        p_value = wt$p.value
      )
    }else{
      data.frame(
        n_NC = length(auc_nc),
        n_GDM = length(auc_gdm),
        median_NC = median(auc_nc),
        median_GDM = median(auc_gdm),
        p_value = NA
      )
    }
  }) %>% ungroup()
stat_res$p_adj <- p.adjust(stat_res$p_value, method = "fdr")

# Define the significance label function
get_sig_label <- function(p){
  if(is.na(p)) return("ns")
  if(p < 0.001) return("***")
  else if(p <0.01) return("**")
  else if(p <0.05) return("*")
  else return("ns")
}
stat_res$sig_label <- sapply(stat_res$p_adj, get_sig_label)

# Calculate the maximum y-axis height for each cell type to position significance lines
sig_pos <- violin_df %>%
  group_by(CellType) %>%
  summarise(y_max = max(AUC, na.rm = TRUE)*1.03, .groups="drop")
sig_data <- merge(stat_res, sig_pos, by="CellType")

p_box <- ggplot(violin_df, aes(x = CellType, y = AUC, fill = group)) +
  geom_boxplot(width = 0.6, outlier.size = 0.2, alpha = 0.8) +
  scale_fill_manual(values = group_colors) +
  # Significance line and text
  geom_segment(data = sig_data, aes(x = as.numeric(CellType)-0.25, xend = as.numeric(CellType)+0.25, y=y_max, yend=y_max), colour="black", linewidth=0.4, inherit.aes=F) +
  geom_text(data = sig_data, aes(x = CellType, y=y_max*1.01, label = sig_label), colour="black", size=4, inherit.aes=F) +
  labs(title = "Mito-RGs AUC score: NC vs GDM per cell type",
       x = "Cell Type", y = "AUC") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth =1),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, colour = "black"),
    axis.text.y = element_text(size =12, colour = "black"),
    axis.title = element_text(size=14, colour = "black"),
    plot.title = element_text(hjust =0.5, size=16, face="bold", colour = "black"),
    legend.title = element_text(size=12, colour = "black"),
    legend.text = element_text(size=11, colour = "black")
  )
print(p_box)
ggsave("AUCell_results/Mitochondrial_AUC_boxplot_NC_GDM.pdf", p_box, width = 11, height = 6)

#-------- Export statistical results and raw data --------
write.csv(stat_res, "AUCell_results/Mitochondrial_AUC_NC_GDM_wilcoxon_stats.csv", row.names = FALSE)
cat("Statistical results saved to AUCell_results/Mitochondrial_AUC_NC_GDM_wilcoxon_stats.csv\n")

write.csv(violin_df, "AUCell_results/Mitochondrial_AUC_raw_celltype_group.csv", row.names = TRUE)
cat("Raw AUC data table saved to AUCell_results/Mitochondrial_AUC_raw_celltype_group.csv\n")
#==================== End of additional code ====================
