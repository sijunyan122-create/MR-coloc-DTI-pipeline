# 1. Load required packages
library(TwoSampleMR)
library(dplyr)
library(vroom)
library(tidyverse)
library(VariantAnnotation)
library(gwasvcf)
library(gwasglue)
library(data.table)
library(GenomicRanges)
library(rtracklayer)
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")

# Cognition & disease progression
exposure_path1 <- "Endophenotype/AAOS_GRCh37.tsv"
exposure_path2 <- "Endophenotype/cognitive_impairment.tsv"
exposure_path17 <- "Endophenotype/Neuroticism_score.vcf"
exposure_path18 <- "Endophenotype/Fluid_intelligence_score.vcf"
exposure_path28 <- "Endophenotype/ADNI_DPS_GWAS_AmyHippoEduCovar_NewUnrelated.assoc.linear"
exposure_path29 <- "Endophenotype/Intelligence_score.tsv"
exposure_path30 <- "Endophenotype/Memory_performance.tsv"
exposure_path31 <- "Endophenotype/Excutive_function.tsv"
# Biomarkers
exposure_path3 <- "Endophenotype/sTREM.tsv"
exposure_path4 <- "Endophenotype/TAU_GRCh37.tsv.tsv"
exposure_path5 <- "Endophenotype/NEFL_GRCh37.tsv"
exposure_path6 <- "Endophenotype/CSF_Abeta42_GRCh38.tsv"
exposure_path7 <- "Endophenotype/pTau_GRCh38.tsv"
exposure_path8 <- "Endophenotype/plasma_Abeta_1-40.txt"
exposure_path9 <- "Endophenotype/plasma_Abeta_1-40_1-42_ratioGRCh37.txt"
exposure_path10 <- "Endophenotype/plasma_Abeta_1-42.txt"
# Neuroimaging
exposure_path11 <- "Endophenotype/cortical_thickness.tsv"
exposure_path12 <- "Endophenotype/caudate_nucleus_volume.tsv"
exposure_path13 <- "Endophenotype/white_matter_hyperintensity.tsv"
exposure_path14 <- "Endophenotype/white_matter_integrity.txt"
exposure_path15 <- "Endophenotype/left_hippocampal_body.vcf"
exposure_path16 <- "Endophenotype/right_hippocampal_body.vcf"
exposure_path19 <- "Endophenotype/FC_global.fc.gmean_EUR_sumstats.txt"
exposure_path20 <- "Endophenotype/SC_global.sc.fa_EUR_sumstats.txt"
exposure_path21 <- "Endophenotype/Structural_connectivity.txt"
exposure_path22 <- "Endophenotype/Function_connectivity.txt"
exposure_path23 <- "Endophenotype/Cerebral_amyloid_deposition.linear"
# Aging-related phenotypes
exposure_path27 <- "Endophenotype/telomeric_length_GRCh38.tsv"
exposure_path32 <- "Endophenotype/GrimAge_EUR_summary_statistics.tsv"
exposure_path33 <- "Endophenotype/PhenoAge_EUR_summary_statistics.tsv"


# --- 1. Auto-detect and standardize column names ---
standardize_columns <- function(df) {
  cols <- colnames(df)
  
  # Define matching patterns (case-insensitive)
  chr_pattern <- "^chr$|^chrom$|^chromosome$|^seqnames$|^CHR$|^Chromosome$"
  pos_pattern <- "^pos$|^position$|^bp$|^base_pair$|^base_pair_location$|^BP$|^POS$"
  
  # Find matching columns
  target_chr <- cols[grepl(chr_pattern, cols, ignore.case = TRUE)][1]
  target_pos <- cols[grepl(pos_pattern, cols, ignore.case = TRUE)][1]
  
  if (is.na(target_chr) || is.na(target_pos)) {
    return(NULL) # Return NULL if core columns not found, triggering skip logic
  }
  
  # Rename to standard column names
  df <- df %>%
    dplyr::rename(
      chromosome = all_of(target_chr),
      base_pair_location = all_of(target_pos)
    )
  
  # Ensure chromosome is numeric/string (remove "chr" prefix)
  df$chromosome <- gsub("chr", "", as.character(df$chromosome), ignore.case = TRUE)
  
  return(df)
}

# --- 2. Watershed method to detect GRCh37 vs GRCh38 ---
check_build_version <- function(df) {
  message("  Validating genome build via chromosome boundary checks...")
  
  # Ensure coordinate column is numeric
  pos_vector <- as.numeric(df$base_pair_location)
  chr_vector  <- as.character(df$chromosome)
  
  # Criterion 1: Chromosome 22 length
  # GRCh37 chr22 max: 51,304,566 | GRCh38 chr22 max: 50,818,468
  chr22_pos <- pos_vector[chr_vector == "22"]
  if (length(chr22_pos) > 0) {
    if (max(chr22_pos, na.rm = TRUE) > 51304566) return("GRCh38")
  }
  
  # Criterion 2: Chromosome 20 length
  # GRCh37 chr20 max: 63,025,520 | GRCh38 chr20 max: 64,444,167
  chr20_pos <- pos_vector[chr_vector == "20"]
  if (length(chr20_pos) > 0) {
    if (max(chr20_pos, na.rm = TRUE) > 63025520) return("GRCh38")
  }
  
  # Criterion 3: Chromosome 1 length
  # GRCh37 chr1 max: 249,250,621 | GRCh38 chr1 max: 248,956,422
  chr1_pos <- pos_vector[chr_vector == "1"]
  if (length(chr1_pos) > 0) {
    if (max(chr1_pos, na.rm = TRUE) > 248956422) return("GRCh37")
  }
  
  # Criterion 4: Overall coordinate offset (fallback)
  if (max(pos_vector, na.rm = TRUE) > 249250621) {
    return("GRCh38")
  }
  
  # Default to GRCh37
  return("GRCh37")
}

# --- 3. Liftover conversion function ---
lift_38_to_19 <- function(df, chain_file) {
  message("  -> Performing Liftover: GRCh38 => hg19")
  
  # Ensure chromosome column has "chr" prefix (required by chain file)
  df$chromosome <- paste0("chr", gsub("chr", "", df$chromosome, ignore.case = TRUE))
  
  gr <- makeGRangesFromDataFrame(df, 
                                 keep.extra.columns = TRUE, 
                                 ignore.strand = TRUE,
                                 seqnames.field = "chromosome",
                                 start.field = "base_pair_location",
                                 end.field = "base_pair_location")
  
  # Convert
  gr_19 <- liftOver(gr, chain_file)
  gr_19 <- unlist(gr_19)
  
  # Convert back to DF and clean up
  df_19 <- as.data.frame(gr_19) %>%
    dplyr::rename(chromosome = seqnames, base_pair_location = start) %>%
    dplyr::select(-end, -width, -strand)
  
  # Remove "chr" prefix
  df_19$chromosome <- gsub("chr", "", df_19$chromosome)
  
  return(df_19)
}

# --- 4. Build detection + conversion handler ---
auto_process_gwas_data <- function(df, chain) {
  
  # 1. Fuzzy match and rename columns
  df_std <- standardize_columns(df)
  
  if (is.null(df_std)) {
    message("  [Skip] Unable to auto-detect chromosome or base_pair coordinate columns.")
    return(df)
  }
  
  # 2. Detect build version via watershed method
  build_version <- check_build_version(df_std)
  message(paste("  -> Detected:", build_version))
  
  # 3. Conversion logic
  if (build_version == "GRCh38") {
    # Perform Liftover (column names already standardized)
    df_final <- lift_38_to_19(df_std, chain)
    message(paste("  -> Liftover complete. Original rows:", nrow(df_std), "after:", nrow(df_final)))
    return(df_final)
  } else {
    message("  -> Detected as GRCh37, no coordinate conversion needed.")
    return(df_std) # Return renamed GRCh37 data
  }
}

# --- Build detection main function ---
chain <- import.chain("hg38ToHg19.over.chain")

# --- Define named list of all paths ---
path_list <- list(
  AAOS = "Endophenotype/AAOS_GRCh37.tsv",
  Cognitive_Impairment = "Endophenotype/cognitive_impairment.tsv",
  sTREM2 = "Endophenotype/sTREM.tsv",
  CSF_TAU = "Endophenotype/TAU_GRCh37.tsv.tsv",
  NEFL = "Endophenotype/NEFL_GRCh37.tsv",
  CSF_Abeta42 = "Endophenotype/CSF_Abeta42_GRCh38.tsv",
  CSF_pTau = "Endophenotype/pTau_GRCh38.tsv",
  Plasma_Abeta40 = "Endophenotype/plasma_Abeta_1-40.txt",
  Plasma_Abeta_Ratio = "Endophenotype/plasma_Abeta_1-40_1-42_ratioGRCh37.txt",
  Plasma_Abeta42 = "Endophenotype/plasma_Abeta_1-42.txt",
  Cortical_Thickness = "Endophenotype/cortical_thickness.tsv",
  Caudate_Volume = "Endophenotype/caudate_nucleus_volume.tsv",
  WM_Hyperintensity = "Endophenotype/white_matter_hyperintensity.tsv",
  WM_Integrity = "Endophenotype/white_matter_integrity.txt",
  FC_Global_Mean = "Endophenotype/FC_global.fc.gmean_EUR_sumstats.txt",
  SC_Global_FA = "Endophenotype/SC_global.sc.fa_EUR_sumstats.txt",
  Structural_Conn = "Endophenotype/Structural_connectivity.txt",
  Functional_Conn = "Endophenotype/Function_connectivity.txt",
  Cerebral_Amyloid = "Endophenotype/Cerebral_amyloid_deposition.linear", # Requires read_table
  Telomere_Length = "Endophenotype/telomeric_length_GRCh38.tsv",
  Disease_Progression = "Endophenotype/ADNI_DPS_GWAS_AmyHippoEduCovar_NewUnrelated.assoc.linear", # Requires read_table
  Intelligence = "Endophenotype/Intelligence_score.tsv",
  Memory_Performance = "Endophenotype/Memory_performance.tsv",
  Executive_Function = "Endophenotype/Excutive_function.tsv",
  GrimAge = "Endophenotype/GrimAge_EUR_summary_statistics.tsv",
  PhenoAge = "Endophenotype/PhenoAge_EUR_summary_statistics.tsv",
  GFAP = "Endophenotype/GFAP_protein",
  Alpha_Synuclein = "Endophenotype/alpha_synuclein",
  Vascular_brain_injury = "Endophenotype/Vascular_brain_injury.tsv"
)

# Set to specific trait for debugging; use full list for production
path_list <- list(
  CSF_pTau = "Endophenotype/pTau_GRCh38.tsv"
)
# List to store processed data
processed_exposure_list <- list()

# --- Start processing loop ---
for (trait_name in names(path_list)) {
  path <- path_list[[trait_name]]
  message(paste("\n>>> Processing:", trait_name))
  
  # 1. Determine read method based on file extension or name
  if (grepl("\\.linear$|ADNI_DPS", path)) {
    df_raw <- read_table(path, show_col_types = FALSE)
  } else {
    df_raw <- vroom(path, show_col_types = FALSE)
  }
  
  # 2. Call auto-processing function (standardize columns -> detect build -> Liftover)
  df_processed <- auto_process_gwas_data(df_raw, chain)
  
  # 3. Store in results list
  processed_exposure_list[[trait_name]] <- df_processed
}

message("\nAll data processing complete! Use processed_exposure_list[['AAOS']] to access data.")




# --- Add rsID column function ---
# Load packages
library(readr)
library(GenomicRanges)
library(SNPlocs.Hsapiens.dbSNP144.GRCh37)
library(GenomeInfoDb)

finalize_snp_ids <- function(df, trait_name) {
  message(paste0("\n>>> Processing SNP identifiers for [", trait_name, "]..."))
  
  # Get current column names
  current_cols <- colnames(df)
  
  # Step 1: Scan each column for rsID format
  is_rs_col <- sapply(df, function(col) {
    # Check first 1000 non-empty rows
    sample_data <- as.character(head(na.omit(col), 1000))
    if (length(sample_data) == 0) return(FALSE)
    # If 50%+ of data matches rsID format
    sum(grepl("^rs[0-9]+", sample_data)) > (length(sample_data) * 0.5)
  })
  
  rs_col_names <- names(is_rs_col)[is_rs_col]
  
  if (length(rs_col_names) > 0) {
    target_col <- rs_col_names[1]
    message("  -> Detected rsID column: '", target_col, "'")
    
    # Rename to SNP, handle naming conflicts
    if ("SNP" %in% current_cols && target_col != "SNP") {
      df <- df %>% dplyr::rename(SNP_raw = SNP)
    }
    df <- df %>% dplyr::rename(SNP = all_of(target_col))
    return(df)
  }
  
  # 2. Coordinate-based lookup
  message("  -> [Info] No rsID column found, starting coordinate lookup (dbSNP144.GRCh37)...")
  
  # Normalize chromosome format to numeric/string (1, 2, ..., X)
  clean_chr <- gsub("chr", "", as.character(df$chromosome), ignore.case = TRUE)
  clean_chr <- gsub("ch", "", clean_chr, ignore.case = TRUE) # Prevent double prefix
  
  # Build GRanges
  query_gr <- GRanges(
    seqnames = clean_chr,
    ranges = IRanges(start = as.numeric(df$base_pair_location), width = 1)
  )
  
  # Sync naming style to database style
  target_db <- SNPlocs.Hsapiens.dbSNP144.GRCh37
  seqlevelsStyle(query_gr) <- seqlevelsStyle(target_db) 
  
  # Execute query
  snps <- snpsByOverlaps(target_db, query_gr)
  
  if (length(snps) == 0) {
    warning("  !! Lookup returned empty, verify coordinates are GRCh37 (hg19).")
    df$SNP <- NA
    return(df)
  }
  
  snps_df <- as.data.frame(snps) %>%
    dplyr::select(seqnames, pos, RefSNP_id) %>%
    dplyr::mutate(seqnames = as.character(seqnames))
  
  # Merge back to original data
  df_with_snp <- df %>%
    mutate(
      tmp_chr = as.character(clean_chr), 
      tmp_pos = as.numeric(base_pair_location)
    ) %>%
    left_join(snps_df, by = c("tmp_chr" = "seqnames", "tmp_pos" = "pos")) %>%
    mutate(SNP = RefSNP_id) %>%
    dplyr::select(-tmp_chr, -tmp_pos, -RefSNP_id)
  
  # Report match rate
  match_rate <- sum(!is.na(df_with_snp$SNP)) / nrow(df_with_snp) * 100
  message(paste0("  -> Lookup complete. Match rate: ", round(match_rate, 2), "%"))
  
  return(df_with_snp)
}

# --- Main loop: add rsID to all datasets ---
for (i in seq_along(processed_exposure_list)) {
  trait_name <- names(processed_exposure_list)[i]
  
  # tryCatch prevents one file from crashing the entire loop
  processed_exposure_list[[i]] <- tryCatch({
    finalize_snp_ids(processed_exposure_list[[i]], trait_name)
  }, error = function(e) {
    message(paste("  !! Processing failed:", trait_name, "-", e$message))
    return(processed_exposure_list[[i]]) # Return original data on failure
  })
}

message("\nAll SNP columns processed.")

# --- Save ---
# Ensure output directory exists
output_dir <- "AD_Results/"
if(!dir.exists(output_dir)) dir.create(output_dir)

message("\n>>> Saving RDS files to: ", output_dir)

# Iterate and save
for (trait_name in names(processed_exposure_list)) {
  
  # Build full file path
  file_path <- file.path(output_dir, paste0(trait_name, "_cleaned.rds"))
  
  # Save
  tryCatch({
    saveRDS(processed_exposure_list[[trait_name]], file = file_path)
    message("  [OK] Saved: ", trait_name, " -> ", file_path)
  }, error = function(e) {
    message("  [FAIL] Error saving ", trait_name, ": ", e$message)
  })
}

message("\nAll data saved successfully. Use readRDS() to reload individual datasets.")
