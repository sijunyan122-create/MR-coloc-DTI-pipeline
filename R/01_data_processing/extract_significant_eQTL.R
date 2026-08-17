# Extract all eQTL entries for MR-significant genes from raw data

library(dplyr)
library(vroom)

# 1. Path configuration
sig_file_path <- "MR_AD_Results/MR_AD_significant_union.csv"
bryois_dir <- "bryois_merged_results/"
output_dir <- "MR_AD_Results/Significant_eQTL_Raw/"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# 2. Read significant union results
sig_union <- read.csv(sig_file_path, stringsAsFactors = FALSE)

# Extract cell type list to query
target_cells <- unique(sig_union$cell_type)

cat("Extracting raw eQTL data for significant genes...\n")

# 3. Process each cell type
for (cell in target_cells) {
  cat("\nProcessing cell type:", cell, "\n")

  # Get all significant gene names for this cell type
  # Note: the 'exposure' column contains gene names
  sig_genes <- sig_union %>%
    filter(cell_type == cell) %>%
    pull(exposure) %>%
    unique()

  if (length(sig_genes) == 0) {
    cat("  - No significant genes for this cell type, skipping.\n")
    next
  }

  # Construct raw eQTL file path
  raw_file_path <- file.path(bryois_dir, cell, paste0(cell, "_clean_full_eQTL.csv.gz"))

  if (!file.exists(raw_file_path)) {
    cat("  - Warning: raw file not found", raw_file_path, "\n")
    next
  }

  # Use vroom for fast reading of large files
  cat("  - Reading raw data and filtering", length(sig_genes), "genes...\n")

  # Filter: keep only rows where gene is in sig_genes
  raw_data <- vroom(raw_file_path, show_col_types = FALSE) %>%
    filter(gene %in% sig_genes)

  # 4. Save results
  if (nrow(raw_data) > 0) {
    out_name <- file.path(output_dir, paste0(cell, "_significant_genes_eQTL.csv.gz"))
    vroom_write(raw_data, out_name)
    cat("  - Extraction complete! Results saved to:", out_name, " (", nrow(raw_data), " rows)\n")
  } else {
    cat("  - Warning: no matching gene data found in raw file.\n")
  }

  # Release memory
  rm(raw_data)
  gc()
}

cat("\nAll cell type extraction tasks complete!\n")
