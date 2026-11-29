#!/usr/bin/env Rscript

# Cell clustering and annotation for GSE212309.
# Set SCRNA_DATA_DIR to a directory containing one 10x Genomics sample folder
# per sample. Sample folder names are used as sample IDs and may contain GDM.

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)
library(patchwork)
library(harmony)  # Load Harmony for batch effect correction
library(SingleR)  # Load SingleR for automatic cell type annotation
library(celldex)  # Load celldex for reference datasets
library(tidyverse)
library(ggalluvial)
library(ggsci)


#------Data reading method------(fully automated)
# Get all folder names under the data path as sample names
data_path <- Sys.getenv("SCRNA_DATA_DIR")
if (!nzchar(data_path) || !dir.exists(data_path)) {
  stop(
    "Set SCRNA_DATA_DIR to the directory containing the GSE212309 10x sample folders.",
    call. = FALSE
  )
}
sample_names <- list.dirs(data_path, full.names = FALSE, recursive = FALSE)
if (length(sample_names) == 0L) {
  stop("No sample subdirectories were found in SCRNA_DATA_DIR.", call. = FALSE)
}

# Initialize an empty list to store a Seurat object for each sample
seurat_objects <- list()

# Loop to read data from each sample
for (sample_name in sample_names) {
  sample_data <- Read10X(data.dir = file.path(data_path, sample_name))
  seurat_objects[[sample_name]] <- CreateSeuratObject(counts = sample_data, project = sample_name, min.cells = 3, min.features = 200)
}

# Merge datasets
seurat_obj <- merge(seurat_objects[[sample_names[1]]], y = seurat_objects[2:length(sample_names)], 
                    add.cell.ids = sample_names)

#----- Quality control (QC) and select cells for downstream analysis-----
# Calculate the percentage of mitochondrial genes
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# Automatically generate case_when conditions
conditions <- sapply(sample_names, function(name) {
  paste0("grepl(\"", name, "\", colnames(seurat_obj)) ~ \"", name, "\"")
})
conditions <- paste(conditions, collapse = ", ")
conditions <- paste0(conditions, ", TRUE ~ NA_character_")

# Build and evaluate the case_when expression
case_when_expr <- parse(text = paste0("seurat_obj$batch <- case_when(", conditions, ")"))
eval(case_when_expr)
seurat_obj$group <- ifelse(
  grepl("GDM", seurat_obj$batch, ignore.case = TRUE),
  "GDM",
  "NC"
)
#----------------------------------------


# Visualize quality control metrics (violin plots)
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Visualize relationships between features (scatter plots)
plot1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Filter cells
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
seurat_obj

# Visualize quality control metrics again (violin plots)
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Visualize relationships between features again (scatter plots)
plot1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Normalize data
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

# Identify highly variable features (feature selection)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)


# Reduce the number of highly variable genes
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 1000)

# Find the top 10 highly variable genes
top10 <- head(VariableFeatures(seurat_obj), 10)

# Plot highly variable features (with and without labels)
plot1 <- VariableFeaturePlot(seurat_obj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2
# Scale only the highly variable genes
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))

# Run PCA dimensionality reduction using irlba
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), 
                     npcs = 30, approx = TRUE, reduction.name = "pca")


# View and visualize PCA results
print(seurat_obj[["pca"]], dims = 1:5, nfeatures = 5)

# Visualize PCA
VizDimLoadings(seurat_obj, dims = 1:2, reduction = "pca")
DimPlot(seurat_obj, reduction = "pca") + NoLegend()
DimHeatmap(seurat_obj, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(seurat_obj, dims = 1:15, cells = 500, balanced = TRUE)

# Determine the dataset dimensions
ElbowPlot(seurat_obj)

# Determine dimensions from the elbow plot (**adjust based on actual results**)
dims_to_use <- 1:17

# Use Harmony for batch effect correction (with the dims.use argument)
seurat_obj <- RunHarmony(seurat_obj, "batch", dims.use = dims_to_use)

# Cluster cells
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = dims_to_use)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

# Generate a color palette for the observed samples
library(RColorBrewer)
sample_colors <- colorRampPalette(brewer.pal(12, "Paired"))(
  length(unique(seurat_obj$batch))
)
names(sample_colors) <- levels(factor(seurat_obj$batch))

# A. Combined plot with sample and cluster information
p1 <- DimPlot(seurat_obj, reduction = "tsne", group.by = "batch", pt.size = 0.8, cols = sample_colors) +
  ggtitle("By Sample") +
  theme(legend.position = "right")
p2 <- DimPlot(seurat_obj, reduction = "tsne", group.by = "seurat_clusters", pt.size = 0.8) +
  ggtitle("By Cluster") +
  theme(legend.position = "right")
p1 
p2
# B. Interactive t-SNE plot (requires the plotly package)
# if (!requireNamespace("plotly", quietly = TRUE)) install.packages("plotly")
library(plotly)
tsne_data <- Embeddings(seurat_obj, reduction = "tsne")
cell_meta <- seurat_obj@meta.data
tsne_df <- data.frame(
  TSNE_1 = tsne_data[,1],
  TSNE_2 = tsne_data[,2],
  Sample = cell_meta$batch,
  Cluster = Idents(seurat_obj)
)

plot_ly(tsne_df, x = ~TSNE_1, y = ~TSNE_2, color = ~Sample, 
        type = "scatter", mode = "markers", 
        marker = list(size = 5, opacity = 0.8)) %>%
  layout(title = "Interactive t-SNE by Sample",
         xaxis = list(title = "t-SNE 1"),
         yaxis = list(title = "t-SNE 2"))


# Nonlinear dimensionality reduction (UMAP/tSNE)
# Run UMAP
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = dims_to_use)

# Visualize UMAP
DimPlot(seurat_obj, reduction = "umap")
DimPlot(seurat_obj, reduction = "umap", label = TRUE, pt.size = 0.5, label.size = 5)

# Run tSNE
seurat_obj <- RunTSNE(seurat_obj, reduction = "harmony", dims = dims_to_use)

# Visualize tSNE
DimPlot(seurat_obj, reduction = "tsne")
DimPlot(seurat_obj, reduction = "tsne", label = TRUE, pt.size = 0.5, label.size = 5)
saveRDS(seurat_obj,"seurat_obj211.rds")
# Join data layers
seurat_obj <- JoinLayers(seurat_obj)
saveRDS(seurat_obj,"seurat_obj214.rds")
save.image("alldata.Rdata")
saveRDS(seurat_obj, "seurat_obj.rds")

# Automatic cell type annotation -----------------------------------------------------------

# 1. Load the human reference dataset
ref <- celldex::HumanPrimaryCellAtlasData()

# 2. Extract the normalized expression matrix (logcounts)
expr_data <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")

# 3. Run SingleR for automatic annotation
cell_annotations <- SingleR(
  test = expr_data,         # Test dataset
  ref = ref,                # Reference dataset
  labels = ref$label.main,  # Use main labels
  clusters = seurat_obj@active.ident  # Annotate by cluster
)

# 4. Add annotation results to the metadata
seurat_obj$SingleR_labels <- cell_annotations$labels[match(seurat_obj@active.ident, rownames(cell_annotations))]

# 5. Visualize annotation results
DimPlot(seurat_obj, 
        reduction = "tsne",
        group.by = "SingleR_labels",
        label = TRUE,
        pt.size = 0.5,
        label.size = 4) +
  ggtitle("SingleR Cell Type Annotations") +
  theme(plot.title = element_text(hjust = 0.5))

# Output the annotation result for each cluster
cluster_annotations <- data.frame(Cluster = levels(seurat_obj@active.ident),
                                  Annotation = NA)
for (i in seq_along(levels(seurat_obj@active.ident))) {
  cluster <- levels(seurat_obj@active.ident)[i]
  cluster_cells <- WhichCells(seurat_obj, idents = cluster)
  cluster_labels <- seurat_obj$SingleR_labels[cluster_cells]
  most_common_label <- names(which.max(table(cluster_labels)))
  cluster_annotations$Annotation[i] <- most_common_label
}
print(cluster_annotations)

#---- Cell proportion visualization ----
# Extract sample information and cell type annotations
meta_data <- seurat_obj@meta.data
meta_data$cell_type <- seurat_obj$SingleR_labels  # Assume SingleR annotation is complete and stored in SingleR_labels
meta_data$sample <- seurat_obj$batch

# Calculate the proportion of each cell type in every sample
cell_type_proportions <- meta_data %>%
  group_by(sample, cell_type) %>%
  summarise(count = n()) %>%
  group_by(sample) %>%
  mutate(ratio = count / sum(count))

# Multiple color options for reference
distinct_colors <- c("#F4C2C2", "#C2F4C2", "#C2C2F4", "#FFFFCC", "#FFCCFF", "#CCFFFF", "#FFE5CC", "#E5CCFF", "#CCFFE5", "#FFCC99", "#99FFCC", "#CC99FF")
distinct_colors <- c("#A0522D", "#228B22", "#4169E1", "#DAA520", "#8B008B", "#008B8B", "#FF6347", "#32CD32", "#1E90FF", "#FFD700", "#BA55D3", "#00BFFF")
distinct_colors <- c("#FF0000", "#00FF00", "#0000FF", "#FFFF00", "#FF00FF", "#00FFFF", "#FFA500", "#800080", "#008000", "#FFC0CB", "#808000", "#008080")

distinct_colors <- c(
  "#FF6B6B",  # Fluorescent red (stands out on dark backgrounds)
  "#4ECDC4",  # Teal (clear on dark backgrounds)
  "#45B7D1",  # Bright blue (modern)
  "#96CEB4",  # Mint (soft contrast)
  "#FFEEAD",  # Cream yellow (warm accent)
  "#D4A5A5"   # Rose gray (elegant balance)
)
distinct_colors <-c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", 
  "#FFFF33", "#A65628", "#F781BF", "#999999", "#66C2A5",
  "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F",
  # ... Add 8 more colors here ...
  "#E5C494", "#B3B3B3", "#8DD3C7", "#FFFFB3", "#BEBADA", 
  "#FB8072", "#80B1D3", "#FDB462"
)
# Visualize the proportion of each cell type in every sample
ggplot(cell_type_proportions, aes(x = sample, y = ratio, fill = cell_type)) +
  geom_bar(stat = "identity") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Sample", y = "Ratio", fill = "Cell Type") +
  theme_minimal() +
  # Add theme() here to add a border
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  scale_fill_manual(values = distinct_colors)
