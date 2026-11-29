# ==============================================================================

library(scTenifoldNet)
library(scTenifoldKnk)
library(Seurat)
library(ggplot2)
library(dplyr)
library(igraph)
library(ggrepel)

set.seed(12345)

message("Loading Seurat object...")
pbmc_full <- readRDS("seurat_obj.rds")

disease_samples <- grep("GDM", unique(pbmc_full$batch), value = TRUE)

if (length(disease_samples) == 0) {
  stop("Error: no GDM samples found")
}

pbmc <- subset(pbmc_full, subset = batch %in% disease_samples)
message(paste0("Disease group filtering complete; remaining cells: ", ncol(pbmc)))

# ==================== 2. Extract, rebuild, and JoinLayers ====================
message("Extracting and reconstructing expression matrix...")

count_layers <- Layers(pbmc, search = "counts")

seu_list <- lapply(count_layers, function(l) {
  mat <- LayerData(pbmc, layer = l)
  if (ncol(mat) > 0) {
    return(CreateSeuratObject(counts = mat))
  } else {
    return(NULL)
  }
})

seu_list <- Filter(Negate(is.null), seu_list)

if (length(seu_list) > 1) {
  merged_seu <- merge(x = seu_list[[1]], y = seu_list[2:length(seu_list)])
  merged_seu <- JoinLayers(merged_seu)
} else {
  merged_seu <- seu_list[[1]]
}

countMat <- LayerData(merged_seu, layer = "counts")
valid_cells <- intersect(colnames(pbmc), colnames(countMat))
countMat <- countMat[, valid_cells]

message(paste0(
  "Matrix merge successful. Dimensions: ",
  nrow(countMat), " genes x ",
  ncol(countMat), " cells"
))

# ==================== 3. Find highly variable genes ====================
message("Finding highly variable genes...")

merged_seu <- FindVariableFeatures(
  merged_seu,
  selection.method = "vst",
  nfeatures = 5000
)

hvgs <- VariableFeatures(merged_seu)
pbmc <- merged_seu

# ==================== 4. Virtual overexpression (single gene, no loop) ====================
target_gene <- "MRPL43"   # Change the target gene here
message(paste0(
  "\n================= Processing gene: ",
  target_gene,
  " ================="
))

if (!target_gene %in% rownames(countMat)) {
  stop(paste0("Error: gene ", target_gene, " is not in the expression matrix"))
}

# Fix: include all MT- genes from the full matrix to avoid dimensionality reduction errors in scQC()
mt_genes_all <- grep("^MT-", rownames(countMat), ignore.case = TRUE, value = TRUE)
data <- countMat[unique(c(target_gene, hvgs, mt_genes_all)), , drop = FALSE]

result <- scTenifoldKnk(
  countMatrix = data,
  gKO = target_gene,          # Gene to knock out in the current iteration
  qc = TRUE,                  # Whether to perform QC
  qc_mtThreshold = 0.1,       # Mitochondrial threshold
  qc_minLSize = 500,          # Library size threshold (total genes detected per cell)
  nc_nNet = 10,               # Number of subnetworks
  nc_nCells = 500             # Number of cells randomly sampled per network
)

# Differential analysis results
df <- result$diffRegulation
df <- df[df$gene != target_gene, ]
outTab <- df[df$p.adj < 0.05, ]
write.table(outTab, file = paste0("sigDiff_KO_", target_gene, ".txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ============================================================
# Bar chart
# ============================================================
df_plot <- df %>%
  filter(
    is.finite(FC),
    !is.na(gene)
  )

top_genes <- df_plot %>%
  arrange(desc(FC)) %>%
  slice_head(n = 20)

top_genes$gene <- factor(
  top_genes$gene,
  levels = top_genes$gene[order(top_genes$FC)]
)

p1 <- ggplot(
  top_genes,
  aes(x = gene, y = FC, fill = FC)
) +
  geom_col(
    color = "black",
    linewidth = 0.35,
    width = 0.75
  ) +
  coord_flip() +
  scale_fill_gradientn(
    colours = c("#DCEAF7", "#76ACD5", "#2166AC"),
    name = "FC"
  ) +
  labs(
    title = paste0(
      "Top 20 Differentially Regulated Genes (knockout of ",
      target_gene, ")"
    ),
    x = "Gene",
    y = "Regulatory Shift (FC)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 12
    ),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black"),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    legend.title = element_text(face = "bold"),
    legend.key = element_blank()
  )

ggsave(
  filename = paste0("barplot_KO_", target_gene, ".pdf"),
  plot = p1,
  width = 7,
  height = 6
)

# ============================================================
# Volcano plot
# ============================================================
df$plot_padj <- pmax(df$p.adj, 1e-300)
df$log_p.adj <- -log10(df$plot_padj)

df$significant <- ifelse(
  !is.na(df$p.adj) & df$p.adj < 0.05,
  "Significant",
  "Not significant"
)

label_genes <- df %>%
  filter(
    !is.na(p.adj),
    p.adj < 0.05,
    is.finite(Z),
    is.finite(log_p.adj)
  ) %>%
  arrange(p.adj) %>%
  slice_head(n = 20)

p2 <- ggplot(
  df,
  aes(x = Z, y = log_p.adj)
) +
  
  geom_point(
    data = subset(df, significant == "Not significant"),
    shape = 21,
    fill = "grey85",
    color = "black",
    stroke = 0.2,
    alpha = 0.75,
    size = 1.8
  ) +
  
  geom_point(
    data = subset(df, significant == "Significant"),
    aes(fill = Z),
    shape = 21,
    color = "black",
    stroke = 0.2,
    alpha = 0.9,
    size = 2
  ) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#3d9f3c",
    midpoint = 0,
    name = "Z-score",
    na.value = "grey85"
  ) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "black",
    linewidth = 0.45
  ) +
  
  geom_text_repel(
    data = label_genes,
    aes(label = gene),
    size = 3,
    color = "black",
    box.padding = 0.45,
    point.padding = 0.25,
    max.overlaps = Inf,
    min.segment.length = 0,
    segment.color = "grey40",
    segment.linewidth = 0.3
  ) +
  
  labs(
    title = paste0(
      "Volcano Plot (knockout of ", target_gene, ")"
    ),
    x = "Z-score",
    y = expression(-log[10]("p.adj"))
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 12
    ),
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black"),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    legend.title = element_text(face = "bold"),
    legend.key = element_blank()
  )

ggsave(
  filename = paste0("vol_KO_", target_gene, ".pdf"),
  plot = p2,
  width = 7,
  height = 6
)

# ============================================================
# Pie chart
# ============================================================
sig_df <- df %>%
  dplyr::filter(!is.na(significant)) %>%
  dplyr::count(significant, name = "count") %>%
  dplyr::mutate(
    percentage = paste0(
      round(count / sum(count) * 100, 1),
      "%"
    )
  )

if (nrow(sig_df) > 0) {
  
  p3 <- ggplot(sig_df, aes(x = "", y = count, fill = significant)) +
    geom_col(
      width = 1,
      aes(colour = significant),
      linewidth = 0.4
    ) +
    scale_fill_manual(
      values = c(
        "Not significant" = "grey80",
        "Significant"     = "#B2182B"
      )
    ) +
    scale_colour_manual(
      values = c(
        "Not significant" = "black",
        "Significant"     = NA
      ),
      guide = "none"
    ) +
    coord_polar(theta = "y") +
    geom_text(
      aes(label = percentage),
      position = position_stack(vjust = 0.5),
      hjust = -0.15,
      size = 4
    ) +
    labs(
      title = paste0(
        "Proportion of Differentially Regulated Genes (knockout of ",
        target_gene, ")"
      ),
      fill = NULL
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right"
    )
  
  ggsave(
    paste0("pie_KO_", target_gene, ".pdf"),
    plot = p3,
    width = 7,
    height = 6
  )
}    
