# Bryois 2022 sc-eQTL data: decompress, merge, and format for MR analysis
library(data.table)
library(dplyr)

# 1. Decompress files
#zip_file <- "sceQTL.zip"
data_dir <- "bryois_sceQTL_data"
#cat("Step 1: Decompressing archive...\n")
#system(paste("unzip", zip_file, "-d", data_dir))

# 2. Set output directory
output_dir <- "bryois_merged_results"
if (!dir.exists(output_dir)) dir.create(output_dir)

# 3. Read SNP dictionary (must contain snp_id, chr, pos, a1, a2)
# Required for MR harmonization
cat("Step 2: Loading SNP position and allele dictionary...\n")
snp_info <- fread(file.path(data_dir, "sceQTL", "snp_pos.txt"),
                  header = TRUE,
                  select = c("SNP", "chr", "pos_hg19", "effect_allele", "other_allele"))

setnames(snp_info, "pos_hg19", "pos")
snp_info[, chr := as.numeric(gsub("chr", "", chr))]

cell_types <- c("Astrocytes", "Endothelial.cells", "Excitatory.neurons",
                "Inhibitory.neurons", "Microglia", "Oligodendrocytes", "OPCs...COPs","Pericytes")
# --- 2. Process cell types and create directories ---
for (ct in cell_types) {
  cat("\n--------------------------------------------\n")
  cat("Processing cell type:", ct, "\n")

  # Create directory for each cell type
  ct_output_dir <- file.path(output_dir, ct)
  if (!dir.exists(ct_output_dir)) dir.create(ct_output_dir, recursive = TRUE)

  all_chrs_list <- list()

  for (i in 1:22) {
    file_path <- file.path(data_dir, "sceQTL", paste0(ct, ".", i, ".gz"))

    if (file.exists(file_path)) {
      cat("  -> Loading Chr", i, "\n")

      # Read raw data
      tmp_eqtl <- fread(file_path)

      # A. Rename V columns
      setnames(tmp_eqtl,
               old = c("V1", "V2", "V4", "V5"),
               new = c("Gene_id", "SNP_id", "pval", "beta"))

      # B. Keep ENSG ID only
      tmp_eqtl[, Gene_id := sub(".*_", "", Gene_id)]

      # C. Merge with SNP dictionary
      tmp_merged <- merge(tmp_eqtl, snp_info, by.x = "SNP_id", by.y = "SNP")

      # D. Calculate standard error (SE)
      tmp_merged[, se := abs(beta / qnorm(pval / 2))]
      tmp_merged <- tmp_merged[is.finite(se)]

      all_chrs_list[[i]] <- tmp_merged
    }
  }

  # Combine and save to cell-type directory
  if (length(all_chrs_list) > 0) {
    cat("  -> Combining and saving...\n")
    ct_combined <- rbindlist(all_chrs_list)

    # Format final columns
    final_data <- ct_combined %>%
      dplyr::rename(SNP = SNP_id, gene = Gene_id, pos = pos_hg19) %>%
      dplyr::select(SNP, gene, chr, pos, beta, se, pval, effect_allele, other_allele)

    # Save to cell-type directory
    out_file_path <- file.path(ct_output_dir, paste0(ct, "_full_eQTL.csv.gz"))
    fwrite(final_data, out_file_path)
    cat("  Done! Data saved to:", out_file_path, "\n")
  }
}
