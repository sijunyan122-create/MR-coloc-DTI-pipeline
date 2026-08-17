library(Seurat)
sc_data <- readRDS("GSE243292_RAW/Seurat_annotated.rds")
golden_coloc_hits <- read.csv("MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.7.csv")
# Build mapping table
gene_map <- data.frame(
  symbol = c("RIN3", "BIN1", "PICALM", "CR1", "JAZF1", "GALNT6", "SLC4A8",
             "KNOP1", "RABEP1", "TP53INP1", "LLGL1", "TRAF3"),
  ensg = c("ENSG00000100599", "ENSG00000136717", "ENSG00000073921", "ENSG00000203710",
           "ENSG00000153814", "ENSG00000139629", "ENSG00000050438", "ENSG00000103550",
           "ENSG00000029725", "ENSG00000164938", "ENSG00000131899", "ENSG00000131323")
)

# Check which ID type sc_data uses
target_genes <- gene_map$symbol  # If using Symbol
if(!any(target_genes %in% rownames(sc_data))) {
  target_genes <- gene_map$ensg  # If using ENSG
}
golden_coloc_hits <- merge(golden_coloc_hits, gene_map, by.x = "gene", by.y = "ensg", all.x = TRUE)


# Batch rename cell types in golden_coloc_hits to align with sc_data
golden_coloc_hits$cell_type <- gsub("Inhibitory.neurons", "Inhibitory", golden_coloc_hits$cell_type)
golden_coloc_hits$cell_type <- gsub("OPCs...COPs", "OPC", golden_coloc_hits$cell_type)

# Verify alignment (should return TRUE)
all(unique(golden_coloc_hits$cell_type) %in% unique(sc_data$celltype.1st))
# Ensure correct Assay is used (SCT recommended if SCTransform was applied)
# DefaultAssay(sc_data) <- "SCT"

target_results <- list()
unique_celltypes <- unique(golden_coloc_hits$cell_type)
library(MAST)
for(ct in unique_celltypes){

  # 1. Safety check: does this cell type exist in single-cell data
  if (!(ct %in% unique(sc_data$celltype.1st))) {
    cat("Skipping", ct, "- no matching name in sc_data\n")
    next
  }

  # 2. Subset
  sub <- subset(sc_data, celltype.1st == ct)

  # 3. Check Condition (AD vs Normal) completeness
  if (length(unique(sub$condition)) < 2) {
    cat("Skipping", ct, "- incomplete sample groups\n")
    next
  }

  # 4. Get ENSG IDs for this cell type
  # Note: extract ENSG ('gene' column) since single-cell rownames are typically ENSG
  target_genes <- golden_coloc_hits$symbol[golden_coloc_hits$cell_type == ct]

  # 5. Filter out IDs not present in expression matrix
  valid_genes <- intersect(target_genes, rownames(sub))

  if(length(valid_genes) > 0){
    cat("Analyzing:", ct, "| gene count:", length(valid_genes), "\n")

    Idents(sub) <- "condition"

    deg <- tryCatch({
      # Try MAST first
      FindMarkers(sub, ident.1 = "Alzheimer's Disease", ident.2 = "Normal",
                  features = valid_genes, logfc.threshold = 0, min.pct = 0,
                  test.use = "MAST")
    }, error = function(e) {
      # If MAST fails, switch to wilcox
      message("MAST failed, switching to wilcox: ", ct)
      FindMarkers(sub, ident.1 = "Alzheimer's Disease", ident.2 = "Normal",
                  features = valid_genes, logfc.threshold = 0, min.pct = 0,
                  test.use = "wilcox")
    })

    if(!is.null(deg) && nrow(deg) > 0){
      # Format results: add ENSG, Symbol, and cell type info
      deg$gene <- rownames(deg)
      deg$causal_cell_type <- ct
      target_results[[ct]] <- deg
    }
  } else {
    cat("Error: skipping", ct, "- target ENSG not detected in single-cell data\n")
  }
}

# Merge final results
if(length(target_results) > 0){
  final_targeted_deg <- do.call(rbind, target_results)
  rownames(final_targeted_deg) <- NULL # Reset row names
  print("Analysis complete!")
}
