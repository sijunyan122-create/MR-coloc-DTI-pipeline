# Cell type markers compiled by predecessors
# https://www.jianshu.com/p/15dddefc7038
# https://www.jianshu.com/p/3b28efe61a8f

# Note: a gene may have multiple names
# e.g., CD45 is stored as PTPRC
# Look up on GeneCards: https://www.genecards.org/

#### Main principle: hierarchical annotation ####
# Load packages
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(dplyr)


# Load dimensionality-reduced Seurat object
sc_data = readRDS("GSE243292_RAW/Seurat_DimensionalityReduction_harmony_AD_obj_40_0.5.rds")

# Check cell counts per cluster
table(sc_data@meta.data$seurat_clusters)

#### Level 1 annotation: broad lineages ####
# Annotation depends on tissue type; this example uses brain tissue


# 2. Flatten list and deduplicate
major_markers_flat <- unique(unlist(major_markers))
# Check if genes exist in the data
valid_major <- major_markers_flat[major_markers_flat %in% rownames(sc_data)]

# Step 1 dot plot
p_major <- DotPlot(sc_data, features = valid_major, group.by = "seurat_clusters") +
  RotatedAxis() +
  scale_color_gradientn(colours = c("white", "#FFE4B5", "#FF4500", "#8B0000")) + # white-yellow-orange-dark red
  labs(title = "Step 1: Broad Lineage Markers", y = "Clusters", x = "Markers")
print(p_major)

# Step 1 feature plot
pp <- FeaturePlot(sc_data, features = valid_major, ncol = 3)
pp

#### First annotation (blank) ####
sc_data$celltype.1st <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "0",
                               "1" = "1",
                               "2" = "2",
                               "3" = "3",
                               "4" = "4",
                               "5" = "5",
                               "6" = "6",
                               "7" = "7",
                               "8" = "8",
                               "9" = "9",
                               "10" = "10",
                               "11" = "11",
                               "12" = "12",
                               "13" = "13",
                               "14" = "14",
                               "15" = "15"
)

#### First annotation (completed) ####
sc_data$celltype.1st <- recode(sc_data@meta.data$seurat_clusters,
                                  "0" = "Oligodendrocytes",
                                  "1" = "Astrocytes",
                                  "2" = "Excitatory",
                                  "3" = "Excitatory",
                                  "4" = "OPC",
                                  "5" = "Inhibitory",
                                  "6" = "Microglia",
                                  "7" = "Inhibitory",
                                  "8" = "Excitatory",
                                  "9" = "Excitatory",
                                  "10" = "Inhibitory",
                                  "11" = "Excitatory",
                                  "12" = "Excitatory",
                                  "13" = "Pericytes",
                                  "14" = "Endothelial",
                                  "15" = "Inhibitory"
)

# Check cell counts per cell type
table(sc_data@meta.data$celltype.1st)

# Visualize first annotation results
p = DimPlot(sc_data, reduction = "umap", label = T,group.by = "seurat_clusters")
p1 = DimPlot(sc_data, reduction = "umap", label = T,group.by = "celltype.1st")
p|p1

#### Level 2 annotation: subtypes ####
sub_markers <- list(
  # --- Glial Cells ---
  # Astrocytes
  Astrocytes = c("AQP4", "GFAP", "ALDH1L1", "SLC1A2"),
  # Oligodendrocytes - myelination
  Oligodendrocytes = c("MOG", "MBP", "PLP1"),
  # OPCs
  OPC = c("PDGFRA", "CSPG4", "OLIG1"), # CSPG4 is NG2
  # Microglia - brain immune cells
  Microglia = c("AIF1", "CX3CR1", "C1QA", "HEXB", "CSF1R"), # AIF1 is Iba1
  # --- Neurons ---
  # Pan-neuronal
  # Pan_Neuronal = c("RBFOX3", "SYT1", "SNAP25"), # RBFOX3 is NeuN
  # Excitatory / Glutamatergic
  Excitatory = c("SLC17A7", "CAMK2A", "SATB2"), # SLC17A7 is VGLUT1
  # Inhibitory / GABAergic
  Inhibitory = c("GAD1", "GAD2", "SLC32A1", "PVALB", "SST"), # SLC32A1 is VGAT
  # --- Other structural cells ---
  # Ependymal cells - ventricular
  # Ependymal = c("FOXJ1", "DNAH5"),
  # Pericytes
  Pericytes = c("PDGFRB", "ACTA2", "RGS5"),
  # Endothelial/Vascular
  Endothelial = c("PECAM1", "CLDN5", "VWF") # CD31, blood-brain barrier tight junction protein
)

# Flatten list and deduplicate
sub_markers_flat <- unique(unlist(sub_markers))
# Check if genes exist in the data
valid_sub <- sub_markers_flat[sub_markers_flat %in% rownames(sc_data)]
# Step 2 dot plot
p_sub <- DotPlot(sc_data, features = valid_sub, group.by = "seurat_clusters") +
  RotatedAxis() +
  scale_color_gradientn(colours = c("white", "#FFE4B5", "#FF4500", "#8B0000")) +
  labs(title = "Step 2: AD Specific Subtypes", y = "Clusters", x = "Markers") +
  theme(axis.text.x = element_text(size = 9)) # Smaller font to prevent overlap
print(p_sub)

#### Second annotation (completed) ####
sc_data$celltype.2nd <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "Oligodendrocytes",
                               "1" = "Astrocytes",
                               "2" = "Excitatory",
                               "3" = "Excitatory",
                               "4" = "OPC",
                               "5" = "Inhibitory",
                               "6" = "Microglia",
                               "7" = "Inhibitory",
                               "8" = "Excitatory",
                               "9" = "Excitatory",
                               "10" = "Inhibitory",
                               "11" = "Excitatory",
                               "12" = "Excitatory",
                               "13" = "Pericytes",
                               "14" = "Endothelial",
                               "15" = "Inhibitory"
)

#### Second annotation (simplified based on biology) ####
sc_data$celltype.2nd <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "Oligodendrocytes",
                               "1" = "Oligodendrocytes",
                               "2" = "Astrocytes",
                               "3" = "Microglia",
                               "4" = "Neural_Lineage",
                               "5" = "Excitatory",
                               "6" = "Inhibitory",
                               "7" = "Inhibitory",
                               "8" = "Excitatory",
                               "9" = "Excitatory",
                               "10" = "Inhibitory",
                               "11" = "Excitatory",
                               "12" = "Astrocytes",
                               "13" = "Microglia",
                               "14" = "Immune",
                               "15" = "Excitatory",
                               "16" = "Inhibitory",
                               "17" = "Oligodendrocytes",
                               "18" = "Excitatory",
                               "19" = "Excitatory",
                               "20" = "Pericytes",
                               "21" = "Endothelial",
                               "22" = "Excitatory",
                               "23" = "Inhibitory",
                               "24" = "Immune/Neural_Lineage/Astrocytes",
                               "25" = "Excitatory",
                               "26" = "Immune/Oligodendrocytes/Microglia",
                               "27" = "Immune/Neural_Lineage/Microglia",
)

# Check cell counts per cell type
table(sc_data@meta.data$celltype.2nd)

# Visualize annotation results
p2 = DimPlot(sc_data, reduction = "umap", label = T,group.by = "celltype.2nd")
p|p1|p2
# p2

#### FindAllMarkers ####
# Seurat provides two main DE analysis functions:
# FindMarkers(): directed comparison between two cell groups
# FindAllMarkers(): automatic DE across all clusters
# Runtime scales with cell and cluster count; generally slow

# This package accelerates wilcox; optional install
# devtools::install_github('immunogenomics/presto')

# Find marker genes for each identity in current assay
DefaultAssay(sc_data)
# DefaultAssay(sc_data) = "SCT"
Idents(sc_data) <- "condition"
table(Idents(sc_data))
# Idents(sc_data) <- "seurat_clusters"

saveRDS(sc_data,"GSE243292_RAW/Seurat_annotated.rds")


# DE analysis code
sc_data <-readRDS("GSE243292_RAW/Seurat_annotated.rds")

gene1 <- c("RIN3","BIN1","PICALM","CR1","JAZF1","GALNT6","SLC4A8","KNOP1","RABEP1","TP53INP1","LLGL1","TRAF3")

celltypes <- unique(sc_data$celltype.1st)

deg_list <- list()

for(ct in celltypes){

  sub <- subset(sc_data, celltype.1st == ct)

  Idents(sub) <- "condition"

  deg <- FindMarkers(
    sub,
    ident.1 = "Alzheimer's Disease",
    ident.2 = "Normal",
    logfc.threshold = 0,
    min.pct = 0,
    features = gene1
  )

  deg_list[[ct]] <- deg
}

#write.csv(sc_data.markers,file="Markers_logfc0.25.csv")

# Read pre-processed marker file
sc_data.markers <- read.csv("Markers_logfc0.25.csv",header = TRUE)
rownames(sc_data.markers) <- sc_data.markers[,1]
sc_data.markers = sc_data.markers[,-1]

# Filter top genes per cluster by log2FC
top10 <- sc_data.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

# Heatmap of top genes
DoHeatmap(sc_data, features = top10$gene) + NoLegend()

# Format top genes
top10_formatted <- top10 %>%
  group_by(cluster) %>%
  summarise(gene_list = paste(gene, collapse = ",")) %>%
  ungroup()
write.csv(top10_formatted,file="Markers_top.csv")

# --- Plotting ---
# 1. Load required packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# 2. Load fully annotated Seurat object
sc_data <-readRDS("GSE243292_RAW/Seurat_annotated.rds")

# 3. Define 12 candidate pathogenic genes of interest
target_genes <- c("RIN3", "BIN1", "PICALM", "CR1", "JAZF1", "GALNT6",
                  "SLC4A8", "KNOP1", "RABEP1", "TP53INP1", "LLGL1", "TRAF3")

# For robustness, check if all genes exist in the matrix
valid_genes <- target_genes[target_genes %in% rownames(sc_data)]
valid_genes
# ==========================================
# 0. Define unified theme: remove axis lines, ticks, and labels
# ==========================================
clean_umap_theme <- theme(
  axis.line = element_blank(),   # Remove axis lines
  axis.text = element_blank(),   # Remove axis numbers
  axis.ticks = element_blank()   # Remove axis tick marks
)

# ==========================================
# 1. Variables 1 & 2: Modify DimPlot (add clean theme, rename X/Y axes)
# ==========================================
p_condition <- DimPlot(sc_data, reduction = "umap", group.by = "condition",
                       label = TRUE, label.size = 4, repel = TRUE) +
  ggtitle(NULL) +
  labs(x = "UMAP 1", y = "UMAP 2") + # Override default UMAP_1 label
  clean_umap_theme

p_cluster <- DimPlot(sc_data, reduction = "umap", group.by = "SCT_snn_res.0.2",
                     label = TRUE, label.size = 4, repel = TRUE) +
  ggtitle(NULL) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  clean_umap_theme

p_celltype <- DimPlot(sc_data, reduction = "umap", group.by = "celltype.1st",
                      label = TRUE, label.size = 4, repel = TRUE) +
  ggtitle(NULL) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  clean_umap_theme

# ==========================================
# 2. Variable 3: Refine FeaturePlot for 12 genes
# ==========================================
# Key: set combine = FALSE to return a list of plots for individual modification
plot_list <- FeaturePlot(sc_data, features = valid_genes, reduction = "umap", combine = FALSE)

for(i in 1:length(plot_list)) {
  # Rename axes and apply clean theme to each plot
  plot_list[[i]] <- plot_list[[i]] +
    labs(x = "UMAP 1", y = "UMAP 2") +
    clean_umap_theme

  # Remove legend from first 11 plots, keep only the 12th
  if(i < length(plot_list)) {
    plot_list[[i]] <- plot_list[[i]] + theme(legend.position = "none")
  } else {
    # Set legend title to "Expression" to avoid showing gene name
    plot_list[[i]] <- plot_list[[i]] + labs(color = "Expression")
  }
}

# Use wrap_plots to arrange in 2 rows x 6 columns
# Use guides = "collect" to gather the single legend to the right
p_feature <- wrap_plots(plot_list, ncol = 6) + plot_layout(guides = "collect")

# Wrap as single element to prevent tag_levels labeling errors
p_feature_wrapped <- wrap_elements(panel = p_feature)

# ==========================================
# 3. Variable 4: Dot plot (keep axes as-is)
# ==========================================
p_dot <- DotPlot(sc_data, features = valid_genes, group.by = "celltype.1st") +
  RotatedAxis() +
  scale_color_gradientn(colours = c("white", "#FFE4B5", "#FF4500", "#8B0000")) +
  ggtitle(NULL) +
  labs(y = "Cell Types", x = "Genes")

# ==========================================
# 4. Final layout and save
# ==========================================
top_row <- p_condition | p_cluster | p_celltype | p_dot

final_plot <- top_row / p_feature_wrapped +
  plot_annotation(tag_levels = 'A') +
  plot_layout(heights = c(1, 2)) &
  theme(plot.tag = element_text(size = 52, face = "bold", family = "Times New Roman"))

ggsave("Combined_Plots_Panel.pdf", final_plot, width = 28, height = 16)
ggsave("Combined_Plots_Panel.png", final_plot, width = 28, height = 16, dpi = 600)




#### Third annotation (refined) ####
sc_data$celltype.3rd <- recode(sc_data@meta.data$seurat_clusters,
                               "0" = "Oligodendrocytes",
                               "1" = "Oligodendrocytes",
                               "2" = "Astrocytes",
                               "3" = "Microglia",
                               "4" = "Neural_Lineage",
                               "5" = "Excitatory",
                               "6" = "Inhibitory",
                               "7" = "Inhibitory",
                               "8" = "Excitatory",
                               "9" = "Excitatory",
                               "10" = "Inhibitory",
                               "11" = "Excitatory",
                               "12" = "Astrocytes",
                               "13" = "Microglia",
                               "14" = "Immune",
                               "15" = "Excitatory",
                               "16" = "Inhibitory",
                               "17" = "Oligodendrocytes",
                               "18" = "Excitatory",
                               "19" = "Excitatory",
                               "20" = "Pericytes",
                               "21" = "Endothelial",
                               "22" = "Excitatory",
                               "23" = "Inhibitory",
                               "24" = "Immune/Neural_Lineage/Astrocytes",
                               "25" = "Excitatory",
                               "26" = "Immune/Oligodendrocytes/Microglia",
                               "27" = "Immune/Neural_Lineage/Microglia",
)

# Check cell counts per cell type
table(sc_data@meta.data$celltype.3rd)

# Visualize annotation results
p3 = DimPlot(sc_data, reduction = "umap", label = T,group.by = "celltype.3rd")
(p|p1) / (p2|p3)

# Save results
saveRDS(sc_data,"Seurat_celltype.rds")




#### Subpopulation extraction ####
# Parameters
# Cell type column name
celltype_col <- "celltype.3rd"
# Target cell type
target_celltype <- "Excitatory"

# Subset Seurat object
sc_data.sub <- sc_data[, sc_data@meta.data[[celltype_col]] %in% target_celltype]

# Save results
saveRDS(sc_data.sub,"Seurat_celltype_Excitatory.rds")

#### Subtype annotation demo ####
# Workflow: re-normalize -> dimensionality reduction -> Harmony -> cell type annotation

# Load packages
library(harmony)

# Normalize
sc_data.sub = sc_data.sub %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData()

# PCA
sc_data.sub <- RunPCA(sc_data.sub)
pcs = 1:30

# Harmony
sc_data.sub <- RunHarmony(object = sc_data.sub,
                          group.by.vars = "orig.ident",   # Batch variable
                          reduction = "pca",              # Correct based on PCA results
                          dims = pcs,                     # Use selected PCs
                          assay.use="RNA",                # Specify assay
                          plot_convergence = TRUE,        # Show convergence curve
                          max.iter = 20,                  # Maximum iterations
                          reduction.save = "harmony"      # Save as "harmony"
)

# UMAP and t-SNE
sc_data.sub <- FindNeighbors(sc_data.sub,
                             reduction = "harmony",
                             dims = pcs) %>%
  FindClusters(resolution = 0.1) %>%
  RunUMAP(reduction = "harmony",
          dims = pcs) %>%
  RunTSNE(dims = pcs,
          reduction = "harmony")

DimPlot(sc_data.sub, reduction = "umap", label = T)
DimPlot(sc_data.sub, reduction = "umap", label = F, group.by = "orig.ident")
DimPlot(sc_data.sub, reduction = "tsne", label = T)
DimPlot(sc_data.sub, reduction = "tsne", label = F, group.by = "orig.ident")

# Save results
saveRDS(sc_data.sub,"Seurat_celltype_Excitatory_harmony_30_0.1.rds")
