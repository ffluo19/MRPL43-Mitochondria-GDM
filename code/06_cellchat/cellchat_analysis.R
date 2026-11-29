
#=========================
library(CellChat)
library(ggplot2)
library(patchwork)
library(future)
library(Seurat)

# Set a random seed for reproducibility and enable parallel processing
set.seed(12345)
plan("multisession", workers = 4) # Windows: multisession; Mac/Linux: multicore

seurat_rds <- Sys.getenv("SEURAT_OBJECT", "seurat_obj.rds")
if (!file.exists(seurat_rds)) {
  stop("Annotated Seurat object not found: ", seurat_rds, call. = FALSE)
}
seurat_obj <- readRDS(seurat_rds)
if (!"SingleR_labels" %in% colnames(seurat_obj@meta.data)) {
  stop("The Seurat object must contain SingleR_labels.", call. = FALSE)
}

# --------------------------
# [Important fix] Create a new group column
# Assign NC and GDM based on orig.ident; adjust the condition to match your sample names
# Example logic: samples whose orig.ident contains "GDM" are labeled GDM; all others are labeled NC
# --------------------------
seurat_obj$group <- ifelse(grepl("GDM", seurat_obj$orig.ident), "GDM", "NC")
# Check whether grouping succeeded
table(seurat_obj$group, seurat_obj$orig.ident)

# --------------------------
# 1. Load the CellChat database (human, secreted signaling subset)
# --------------------------
CellChatDB <- CellChatDB.human
# Use only secreted signaling; to use the full database, comment out the next line and set CellChatDB.use <- CellChatDB
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
data(PPI.human)

# --------------------------
# 2. Split the Seurat object into NC / GDM
# --------------------------
seurat.nc <- subset(seurat_obj, subset = group == "NC")
seurat.gdm <- subset(seurat_obj, subset = group == "GDM")

# ========== Build the NC group CellChat object ==========
data.input.nc <- GetAssayData(seurat.nc, assay = "RNA", layer = "data")
meta.nc <- seurat.nc@meta.data[, "SingleR_labels", drop = FALSE]
# Verify barcode and row-name matching to prevent cell information mismatch
stopifnot(identical(rownames(meta.nc), colnames(data.input.nc)))

cellchat.nc <- createCellChat(object = data.input.nc, meta = meta.nc, group.by = "SingleR_labels")
cellchat.nc@DB <- CellChatDB.use
cellchat.nc <- subsetData(cellchat.nc)
cellchat.nc <- identifyOverExpressedGenes(cellchat.nc)
cellchat.nc <- identifyOverExpressedInteractions(cellchat.nc)
cellchat.nc <- projectData(cellchat.nc, PPI.human)
# raw.use = FALSE: use data smoothed by the project projection (paired with projectData)
options(future.globals.maxSize = 2000 * 1024^2) # Set an upper limit of 2000 MB (2 GB)
plan("multisession", workers = 4)
cellchat.nc <- computeCommunProb(cellchat.nc, raw.use = FALSE, population.size = TRUE)
cellchat.nc <- filterCommunication(cellchat.nc, min.cells = 10)
cellchat.nc <- computeCommunProbPathway(cellchat.nc)
cellchat.nc <- aggregateNet(cellchat.nc)

# ========== Build the GDM group CellChat object ==========
data.input.gdm <- GetAssayData(seurat.gdm, assay = "RNA", layer = "data")
meta.gdm <- seurat.gdm@meta.data[, "SingleR_labels", drop = FALSE]
stopifnot(identical(rownames(meta.gdm), colnames(data.input.gdm)))

cellchat.gdm <- createCellChat(object = data.input.gdm, meta = meta.gdm, group.by = "SingleR_labels")
cellchat.gdm@DB <- CellChatDB.use
cellchat.gdm <- subsetData(cellchat.gdm)
cellchat.gdm <- identifyOverExpressedGenes(cellchat.gdm)
cellchat.gdm <- identifyOverExpressedInteractions(cellchat.gdm)
cellchat.gdm <- projectData(cellchat.gdm, PPI.human)
cellchat.gdm <- computeCommunProb(cellchat.gdm, raw.use = FALSE, population.size = TRUE)
cellchat.gdm <- filterCommunication(cellchat.gdm, min.cells = 10)
cellchat.gdm <- computeCommunProbPathway(cellchat.gdm)
cellchat.gdm <- aggregateNet(cellchat.gdm)

# --------------------------
# 3. Merge the two CellChat objects for between-group comparison
# --------------------------
object.list <- list(NC = cellchat.nc, GDM = cellchat.gdm)

## [Optional, but important] If cell annotation labels differ between groups, uncomment liftCellChat to unify them
# union_labels <- union(levels(cellchat.nc@idents), levels(cellchat.gdm@idents))
# object.list <- lapply(object.list, function(x) liftCellChat(x, new = union_labels))

cellchat <- mergeCellChat(object.list, add.names = names(object.list))

# Save RDS files to avoid rerunning time-consuming analyses
saveRDS(cellchat.nc, "cellchat_NC.rds")
saveRDS(cellchat.gdm, "cellchat_GDM.rds")
saveRDS(cellchat, "cellchat_merged_NC_GDM.rds")

# ---------- 0. Preparation: confirm cell labels and unify colors ----------
# All cell types
all_cells <- levels(cellchat.nc@idents)

# Verify that both groups have identical idents (if not, enable the commented liftCellChat block above)
stopifnot(setequal(all_cells, levels(cellchat.gdm@idents)))

# Output directory (for CSV files only)
dir.create("CellChat_all_cells_downstream", showWarnings = FALSE)
setwd("CellChat_all_cells_downstream")

# Unify colors (using NC ident order to keep colors consistent across plots)
cell_colors <- setNames(
  scales::hue_pal()(length(all_cells)),
  all_cells
)

# ============================================================
# A. Circular network plot: combined NC + GDM, showing bidirectional communication among all cell types
# ============================================================
# Add the two group matrices to represent the combined communication network
net_count_total  <- cellchat.nc@net$count + cellchat.gdm@net$count
net_weight_total <- cellchat.nc@net$weight + cellchat.gdm@net$weight

# Plot (RStudio display: set 1 row and 2 columns, and adjust margins)
par(mfrow = c(1, 2), xpd = TRUE, mar = c(2, 2, 3, 2))

# Figure 1: number of interactions among all cells (NC + GDM)
netVisual_circle(
  net_count_total,
  weight.scale = TRUE,
  label.edge   = FALSE,
  color.use    = cell_colors,
  vertex.label.cex   = 1.0,
  vertex.label.color = "black",
  title.name   = "Number of interactions"
)

# Figure 2: interaction strength among all cells (NC + GDM)
netVisual_circle(
  net_weight_total,
  weight.scale = TRUE,
  label.edge   = FALSE,
  color.use    = cell_colors,
  vertex.label.cex   = 1.0,
  vertex.label.color = "black",
  title.name   = "Interaction strength"
)

# Restore the default plotting layout
par(mfrow = c(1, 1))

# ---------- Export CSV for section A: combined matrix for all cells ----------
write.csv(as.data.frame(net_count_total),
          "A_Combined_all_cells_count.csv", row.names = TRUE)
write.csv(as.data.frame(net_weight_total),
          "A_Combined_all_cells_weight.csv", row.names = TRUE)

# ============================================================
# B. Heatmaps of differences in intercellular communication count and strength (GDM relative to NC), global
# ============================================================
# ---- B1. Global differential heatmaps (all cell types, showing the overall pattern) ----
gg_b1 <- netVisual_heatmap(cellchat, comparison = c(1, 2), measure = "count")
gg_b2 <- netVisual_heatmap(cellchat, comparison = c(1, 2), measure = "weight")
print(gg_b1 + gg_b2)

# ---------- Export CSV for section B: differential matrices ----------
net_count_NC   <- cellchat@net$count[[1]]
net_count_GDM  <- cellchat@net$count[[2]]
net_weight_NC  <- cellchat@net$weight[[1]]
net_weight_GDM <- cellchat@net$weight[[2]]

diff_count  <- net_count_GDM  - net_count_NC
diff_weight <- net_weight_GDM - net_weight_NC

write.csv(as.data.frame(diff_count),
          "B_diff_count_GDM_minus_NC_full.csv", row.names = TRUE)
write.csv(as.data.frame(diff_weight),
          "B_diff_weight_GDM_minus_NC_full.csv", row.names = TRUE)

# ============================================================
# C. Relative information flow of signaling pathways (custom colors), global
# ============================================================
# Define colors
color_nc  <- "#9dc7dd"  # Light blue
color_gdm <- "#9ed17b"  # Light green

# Global information flow: no source/target restriction, i.e., the total pathway strength emitted by all cells
# Note: global outgoing and incoming are equivalent across all cells,
#     so one "Total information flow (all cell types)" plot is sufficient.
gg_c <- rankNet(
  cellchat, mode = "comparison", comparison = c(1, 2),
  measure = "weight", stacked = FALSE, do.stat = TRUE
) +
  ggtitle("Total information flow") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12)) +
  scale_fill_manual(values = c("NC" = color_nc, "GDM" = color_gdm))
print(gg_c)

# ---------- Export CSV for section C: global information flow ----------
gg_info_global <- rankNet(
  cellchat, mode = "comparison", comparison = c(1, 2),
  measure = "weight", do.stat = TRUE, return.data = TRUE
)
write.csv(gg_info_global$data,
          "C_informationFlow_all_cells_global.csv", row.names = FALSE)

library(ggplot2)
library(ggrepel)
library(ggforce) # Used to draw red boxes (geom_mark_rect)

library(ggplot2)
library(ggrepel)

# ============================================================
# D. Cell communication role scatter plot (Outgoing vs Incoming), without red boxes
# ============================================================

# 1. Extract outgoing/incoming data from a CellChat object
extract_scatter_data <- function(object, group_name) {
  net_weight <- object@net$weight
  net_count  <- object@net$count
  
  data.frame(
    Cell     = rownames(net_weight),
    Group    = group_name,
    Outgoing = rowSums(net_weight),  # Outgoing signal strength
    Incoming = colSums(net_weight),  # Incoming signal strength
    Count    = rowSums(net_count)    # Point size mapping (total outgoing and incoming communications)
  )
}

# 2. Extract and combine NC and GDM data
df_nc  <- extract_scatter_data(cellchat.nc, "NC")
df_gdm <- extract_scatter_data(cellchat.gdm, "GDM")
df_all <- rbind(df_nc, df_gdm)

# (Optional) Uncomment the next line to display facet titles as CTRL and STIM
# df_all$Group <- factor(df_all$Group, levels = c("NC", "GDM"), labels = c("CTRL", "STIM"))

# 3. Plot with ggplot2 (no red boxes)
p_scatter <- ggplot(df_all, aes(x = Outgoing, y = Incoming, color = Cell)) +
  # Draw points with size mapped to Count and alpha controlling transparency
  geom_point(aes(size = Count), alpha = 0.8) +
  
  # Add text labels for cells and use ggrepel to prevent overlap
  geom_text_repel(aes(label = Cell), 
                  size = 3, 
                  max.overlaps = 50, 
                  show.legend = FALSE,
                  box.padding = 0.5,    # Distance between labels and points
                  point.padding = 0.3) +
  
  # Facets (CTRL vs STIM); scales = "free" allows different axis scales for the two groups
  facet_wrap(~ Group, scales = "free") +
  
  # Use the unified cell_colors defined above
  scale_color_manual(values = cell_colors) +
  
  # Limit the point size range to avoid points that are too large or too small
  scale_size_continuous(range = c(2, 8)) +
  
  # Set axis labels and theme
  labs(
    x = "Outgoing interaction strength",
    y = "Incoming interaction strength",
    size = "Count"
  ) +
  theme_bw() +
  theme(
    strip.text = element_text(size = 14, face = "bold"), # Facet title font
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 12),
    panel.grid.minor = element_blank(), # Remove minor grid lines for a cleaner plot
    legend.position = "right"
  )

# Display the plot
print(p_scatter)

# Save the plot (width 10, height 7, PNG at 300 dpi for publication)
ggsave("D_SignalingRole_Scatter_NoBox.pdf", plot = p_scatter, width = 10, height = 7)
ggsave("D_SignalingRole_Scatter_NoBox.png", plot = p_scatter, width = 10, height = 7, dpi = 300)

# Export the underlying scatter plot data for later redrawing in software such as GraphPad
write.csv(df_all, "D_SignalingRole_scatter_data.csv", row.names = FALSE)
