# --- Seurat pipeline: data loading, QC, normalization, and dimensionality reduction ---
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
#### 1. 10x format ####
# List all sample files in the data directory
samples <- list.files("GSE125527_RAW")
samples <- samples[2:9]

# Create empty list
seurat_list <- list()
# Read data and create Seurat objects
# Filter: cells with <200 genes and genes expressed in <3 cells
for (sample in samples) {

  # Read 10x data
  seurat_data <- Read10X(data.dir = file.path("GSE125527_RAW", sample))

  # Create Seurat object
  seurat_obj <- CreateSeuratObject(
    counts = seurat_data,   # Raw expression matrix
    project = sample,       # Project name for metadata source tracking
    min.features = 200,     # Cell threshold
    min.cells = 3           # Gene threshold
  )

  # Save to list
  seurat_list[[sample]] <- seurat_obj
  # Append to list
  seurat_list <- append(seurat_list, seurat_obj)
}

# Merge multiple Seurat objects
seurat_combined <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "GSE125527_RAW"
)

# Merge layers
sc_data = JoinLayers(seurat_combined)
# Save Seurat object
saveRDS(sc_data, file = "GSE125527_RAW/Seurat_combined.rds")


#### 2. H5 format #####
# Example using GSE291575

# Set working directory to data folder
setwd("./data/")

# List all .h5 files in the current directory
samples_h5=list.files(pattern = "\\.h5$")
samples_h5

# Read and create Seurat objects sequentially
sceList = lapply(samples_h5, function(x){
  a=Read10X_h5(x)
  p=str_split(x,'_',simplify = T)[,1]
  sce <- CreateSeuratObject(a,
                            project = p ,
                            min.features = 200,
                            min.cells = 3)
})

# Get GSM IDs for samples
folders = substr(samples_h5,1,10)
folders

# Merge using merge function
sce.big <- merge(sceList[[1]],
                 y = sceList[-1],
                 add.cell.ids = folders)

# Merge layers
sc_data = JoinLayers(sce.big)

# Save Seurat object
saveRDS(sc_data, file = "Seurat_combined_h5.rds")

#### 3. h5ad format ####
library(Seurat)
library(Matrix)
library(SeuratDisk)
library(stringr)
library(reticulate)
# Load anndata after confirming the above step works
library(anndata)

# Read h5ad file
adata <- read_h5ad("GSE243292_ADsnRNAseq_GEO.h5ad")



# 1. Extract expression matrix (AnnData X is typically Cell x Gene; Seurat needs Gene x Cell)
# Use t() to transpose
counts <- t(adata$X)

# 2. Set row names (gene names) and column names (cell names)
rownames(counts) <- adata$var_names
colnames(counts) <- adata$obs_names

# 3. Extract metadata
metadata <- as.data.frame(adata$obs)

# 4. Create Seurat object
# If X is normalized, place in data slot; if raw counts, place in counts slot
# GSE243292 typically provides Counts
sce <- CreateSeuratObject(counts = counts, meta.data = metadata)

# 5. Verify
print(sce)
head(sce@meta.data)

dir.create("GSE243292_RAW", showWarnings = FALSE)

saveRDS(sce, file = "GSE243292_RAW/Seurat_combined_tsv.rds")
#### 4. TSV format ####
library(Seurat)
library(data.table)
# Get sample file names
#cellname=list.files(pattern = '.txt')
#cellname
raw_dir <- "GSE125527_RAW/GSE125527_RAW"

counts <- list.files(
  raw_dir <- "GSE125527_RAW/GSE125527_RAW",
  pattern = '\\.tsv\\.gz$'
)
# Exclude files containing BCR or TCR
counts <- counts[!grepl("BCR|TCR", counts, ignore.case = TRUE)]
counts
# Get sample names
folders = substr(counts,1,10)
folders

# Read data and create Seurat objects
sceList = list()
for (i in 1:length(counts)) {
  # Read in
  abc456 = as.data.frame(fread(file.path(raw_dir, counts[i])))
  abc456 <- t(abc456)
  # Convert gene column to row names
  colnames(abc456) <- abc456[1,]
  abc456 <- abc456[-1,]
  # Set column names (cell names)
  #colnames(abc456) = abc123[,1]
  # Create Seurat object
  sce <- CreateSeuratObject(abc456,project = folders[i],min.features = 400, min.cells = 3)
  # Add to list
  sceList[i] = sce
}

# Merge using merge function
sce.big <- merge(sceList[[1]],
                 y = sceList[-1],
                 add.cell.ids = folders)

# Merge layers
sc_data = JoinLayers(sce.big)

# Save Seurat object
saveRDS(sc_data, file = "GSE125527_RAW/Seurat_combined_tsv.rds")
# --- QC ---
# Load packages
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)

# Load the integrated Seurat object
sc_data <- readRDS("GSE243292_RAW/Seurat_combined_tsv.rds")

# Check sample sources
table(sc_data@meta.data$orig.ident)


# Mitochondrial gene percentage
# High percentage may indicate cell death or damage
# Mitochondrial genes typically start with "MT-" (human) or "mt-" (mouse)
sc_data[["percent.mt"]] <- PercentageFeatureSet(sc_data, pattern = "^MT-")


# QC visualization
# Check correlations
FeatureScatter(sc_data, "nCount_RNA", "percent.mt", group.by = "orig.ident")
FeatureScatter(sc_data, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident")

# Pre-QC violin plots
theme.set2 = theme(axis.title.x=element_blank())
plot.features = c("nFeature_RNA", "nCount_RNA", "percent.mt")
group = "orig.ident"
plots = list()
for(i in c(1:length(plot.features))){
  plots[[i]] = VlnPlot(sc_data, group.by=group, pt.size = 0,
                       features = plot.features[i]) + theme.set2 + NoLegend()}
violin <- wrap_plots(plots = plots, nrow=2)
violin

# Save figure
# ggsave("data_violin_before_qc.pdf", plot = violin, width = 14, height = 8)
dim(sc_data)

# Check data distribution
# Feature
quantile(sc_data$nFeature_RNA, seq(0.01, 0.1, 0.01))
quantile(sc_data$nFeature_RNA, seq(0.9, 1, 0.01))
# Count
quantile(sc_data$nCount_RNA, seq(0.01, 0.1, 0.01))
quantile(sc_data$nCount_RNA, seq(0.9, 1, 0.01))
# Mitochondrial percentage
quantile(sc_data$percent.mt, seq(0.8, 0.9, 0.01))


# Set QC thresholds
# Feature
minGene=400
# Doublet detection can be attempted depending on the dataset
# Doublet removal is optional
# Count
minUMI=200
# Mitochondrial percentage
pctMT=10


# Thresholds vary across studies; refer to the original dataset's standards

# Apply QC filtering
sc_data <- subset(sc_data, subset = nFeature_RNA > minGene &
                    nCount_RNA > minUMI & percent.mt < pctMT)

# Post-QC violin plots (verify filtering)
plots = list()
for(i in seq_along(plot.features)){
  plots[[i]] = VlnPlot(sc_data, group.by=group, pt.size = 0,
                       features = plot.features[i]) + theme.set2 + NoLegend()}
violin <- wrap_plots(plots = plots, nrow=2)
violin

# Save figure
# ggsave("data_violin_after_qc.pdf", plot = violin, width = 14, height = 8)
dim(sc_data)

# Save QC-filtered Seurat object
saveRDS(sc_data,"GSE243292_RAW/Seurat_qc.rds")
# --- Cell cycle scoring and SCT normalization ---
# Load packages
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(glmGamPoi) # Speed up SCTransform
sc_data = readRDS("GSE243292_RAW/Seurat_qc.rds")

# Map sample information
# Create mapping
sample_condition <- c(
  "1" = "Normal", "2" = "Normal",
  "3" = "Pathology Aging", "4" = "Pathology Aging", "5" = "Pathology Aging",
  "6" = "Pathology Aging", "7" = "Pathology Aging",
  "8" = "Alzheimer's Disease", "9" = "Alzheimer's Disease", "10" = "Alzheimer's Disease",
  "11" = "Alzheimer's Disease", "12" = "Alzheimer's Disease", "13" = "Alzheimer's Disease",
  "14" = "Alzheimer's Disease", "15" = "Alzheimer's Disease"
)

# Create condition column
sc_data$condition <- ifelse(sc_data$sampleID %in% c(1,2), "Normal",
                            ifelse(sc_data$sampleID %in% 3:7, "Pathology Aging",
                                   "Alzheimer's Disease"))

sc_data <- subset(sc_data, condition %in% c("Normal", "Alzheimer's Disease"))
sc_data$condition <- factor(sc_data$condition, levels = c("Normal", "Alzheimer's Disease"))
table(sc_data$condition)
# Get G2M phase genes and match to data
g2m_genes <- cc.genes$g2m.genes
g2m_genes <- CaseMatch(search=g2m_genes, match=rownames(sc_data))

# Get S phase genes and match to data
s_genes <- cc.genes$s.genes
s_genes <- CaseMatch(search=s_genes, match=rownames(sc_data))
# 1. Normalize
# CellCycleScoring uses the data slot, so NormalizeData is sufficient
sc_data = NormalizeData(sc_data, normalization.method = "LogNormalize", scale.factor = 10000) # Normalize UMI counts

# 2. Cell cycle phase scoring
sc_data <- CellCycleScoring(sc_data,
                            g2m.features=g2m_genes,
                            s.features=s_genes)

# 3. SCTransform (normalize and regress out cell cycle)
options(future.globals.maxSize = Inf)
sc_data <- SCTransform(
  sc_data,
  vars.to.regress = c("percent.mt", "S.Score", "G2M.Score"),
  verbose = FALSE
)
# Save normalized results after cell cycle regression
saveRDS(sc_data,"GSE243292_RAW/Seurat_SCT.rds")
# --- PCA + Harmony batch correction + UMAP + Clustering ---
library(Seurat)
library(data.table)
library(stringr)
library(tibble)
library(ggplot2)
library(patchwork)
library(clustree)
library(harmony) # Common batch correction method

sc_data = readRDS("GSE243292_RAW/Seurat_SCT.rds")
# Set random seed (batch correction and UMAP/tSNE)
set.seed(1234)
# List all assays in the object
print(sc_data@assays)

# Check and set the active assay
DefaultAssay(sc_data)
DefaultAssay(sc_data) = "SCT"
# Return current cell identity groups
# Useful for downstream plotting
table(Idents(sc_data))

###### PCA ######
sc_data <- RunPCA(sc_data) # Required step

# Visualize first two PCA dimensions (PC1 vs PC2)
# Used to check sample/population separation or batch effects
DimPlot(object = sc_data, reduction = "pca",group.by = "sampleID")

# Plot top genes for each PC
# Shows genes with highest contribution to each principal component
VizDimLoadings(object = sc_data, dims = 1:6, reduction = "pca",nfeatures = 20)

# Plot heatmap of cells/genes for each PC
DimHeatmap(sc_data, dims = 1:6, cells = 500, balanced = TRUE)
dev.off()

# Plot standard deviation / variance contribution for first 50 PCs
ElbowPlot(sc_data, ndims = 50)

# Calculate percentage and cumulative percentage for each PC
pct <- sc_data [["pca"]]@stdev / sum( sc_data [["pca"]]@stdev) * 100
cumu <- cumsum(pct)
cumu

# Select appropriate PCs
# Typically 20-40 PCs
# Number of PCs at 80%/90% cumulative contribution
pcs = 1:42 # Required step

######## Harmony ########
sc_data <- RunHarmony(object = sc_data,
                      group.by.vars = "sampleID",   # Batch variable
                      reduction = "pca",            # Correct based on PCA results
                      dims = pcs,                   # Use selected PCs
                      assay.use="SCT",              # Specify assay
                      plot_convergence = TRUE,      # Show convergence curve
                      max.iter = 20,                # Maximum iterations
                      reduction.save = "harmony"    # Save results as "harmony"
)
print(sc_data[["harmony"]]) # Check Harmony results
names(sc_data@reductions) # Check dimensionality reduction results

# Visualize before/after batch correction
p1 <- DimPlot(sc_data, reduction = "pca", group.by = "sampleID") +
  ggtitle("PCA Before Harmony")
p2 <- DimPlot(sc_data, reduction = "harmony", group.by = "sampleID") +
  ggtitle("Harmony Embedding")
p3 <- p1 + p2
p3

#### Cell Clustering ####
# Select appropriate resolution
# Compute kNN graph based on specified PCs
sc_data <- FindNeighbors(sc_data, reduction="harmony", dims = pcs) # Using harmony data

# Run resolutions from 0.1 to 2
seq = seq(0.1,2,by=0.1)
for (res in seq){
  sc_data = FindClusters(sc_data, resolution = res)
}

# Plot clustering tree
p1 = clustree(sc_data,prefix = "SCT_snn_res.")+coord_flip()
p = p1+plot_layout(widths = c(3,1))
p

#### Nonlinear dimensionality reduction (UMAP/tSNE) ####
# Dimensionality reduction and clustering
sc_data <- FindNeighbors(sc_data,
                         reduction = "harmony", # Using harmony data
                         dims = pcs) %>%
  FindClusters(resolution = 0.2) # Select resolution as needed

sc_data <- RunUMAP(sc_data,
                   reduction = "harmony", # Using harmony data
                   dims = pcs) %>%
  RunTSNE(dims = pcs,
          # check_duplicates = FALSE, # Add if duplicates cause errors
          reduction = "harmony") # Using harmony data

# Visualization
DimPlot(sc_data, reduction = "umap", label = T)

DimPlot(sc_data, reduction = "umap", label = F, group.by = "final_celltype")

DimPlot(sc_data, reduction = "umap", label = F, group.by = "condition")

DimPlot(sc_data, reduction = "tsne", label = T)

DimPlot(sc_data, reduction = "tsne", label = F, group.by = "final_celltype")

DimPlot(sc_data, reduction = "tsne", label = F, group.by = "condition")
dev.off()

# Save results
saveRDS(sc_data,"GSE243292_RAW/Seurat_DimensionalityReduction_harmony_AD_obj_40_0.5.rds")


# Load required packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(scales)

# --- 1. Statistics: cell counts and proportions ---
cell_prop <- sc_data@meta.data %>%
  # Count by group and cell type
  count(condition, final_celltype, name = "cell_count") %>%
  # Calculate proportion within each group
  group_by(condition) %>%
  mutate(proportion = cell_count / sum(cell_count)) %>%
  ungroup()

# --- 2. Publication-quality color palette (7 cell types, fixed colors) ---
cell_colors <- c(
  "Ex" = "#E64B35",   # Excitatory neurons - red
  "In" = "#4DBBD5",   # Inhibitory neurons - blue
  "Oli" = "#00A087",  # Oligodendrocytes - green
  "Opc" = "#F39B7F",  # OPCs - orange
  "Ast" = "#8491B4",  # Astrocytes - purple
  "Mic" = "#cf5e4e",  # Microglia - teal
  "End" = "#f1af3a"   # Endothelial cells - magenta
)

# --- 3. Donut charts (HC/AD, publication format) ---
p <- ggplot(cell_prop, aes(x = 2, y = proportion, fill = final_celltype)) +
  # Draw donut bars
  geom_col(stat = "identity", color = "white", linewidth = 0.5) +
  # Convert to polar coordinates = donut chart
  coord_polar(theta = "y", start = 0) +
  # Set inner radius (ring width)
  xlim(0.5, 2.5) +
  # Facet by HC and AD
  facet_wrap(~condition, ncol = 2) +
  # Custom color palette
  scale_fill_manual(values = cell_colors, name = "Cell Type") +
  # Percentage labels
  geom_text(aes(label = percent(proportion, accuracy = 1)),
            position = position_stack(vjust = 0.5),
            size = 3.5, fontface = "bold", color = "white") +
  # Publication theme (minimal, no redundant elements)
  theme_minimal() +
  theme(
    text = element_text(size = 12),
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  )


# Output figure (high resolution, publication-ready)
print(p)
ggsave("MR_AD_Results/figures/CellType_Proportion_HC_AD.pdf", p, width = 10, height = 5, dpi = 300)
ggsave("MR_AD_Results/figures/CellType_Proportion_HC_AD.png", p, width = 10, height = 5, dpi = 300)
