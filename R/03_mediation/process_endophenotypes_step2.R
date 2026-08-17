# ==============================================================================
# Causal association analysis: endophenotypes and AD risk
# Functions: coordinate conversion, local clumping, APOE sensitivity, bidirectional MR
# ==============================================================================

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


outcome_path1  <- "out_gwas/ieu-b-2.vcf"  # AD GWAS VCF
outcome_path3  <- "out_gwas/ebi-a-GCST90027158.vcf.gz"  # AD GWAS VCF
outcome_path4  <- "out_gwas/ad_GCST90449058.tsv"

outcome_dat1 <- readVcf(outcome_path1)
outcome_dat1 <- gwasvcf_to_TwoSampleMR(vcf = outcome_dat1, type = "outcome")

outcome_dat3 <- readVcf(outcome_path3)
outcome_dat3 <- gwasvcf_to_TwoSampleMR(vcf = outcome_dat3, type = "outcome")

outcome_dat4 <- readVcf(outcome_path4)
outcome_dat4 <- gwasvcf_to_TwoSampleMR(vcf = outcome_dat4, type = "outcome")

plink_path    <- "plink_path/plink"       # PLINK executable path
eur_bfile     <- "EUR/EUR"                # 1000G European reference panel path
output_dir    <- "AD_Results/"

if(!dir.exists(output_dir)) dir.create(output_dir)

# --- 1. Standard text/table files (TSV, TXT, Linear) ---

exposure_dat1  <- vroom(exposure_path1, show_col_types = FALSE)
exposure_dat2  <- vroom(exposure_path2, show_col_types = FALSE)
exposure_dat3  <- vroom(exposure_path3, show_col_types = FALSE)
exposure_dat4  <- vroom(exposure_path4, show_col_types = FALSE)
exposure_dat5  <- vroom(exposure_path5, show_col_types = FALSE)
exposure_dat6  <- vroom(exposure_path6, show_col_types = FALSE)
exposure_dat7  <- vroom(exposure_path7, show_col_types = FALSE)
exposure_dat8  <- vroom(exposure_path8, show_col_types = FALSE)
exposure_dat9  <- vroom(exposure_path9, show_col_types = FALSE)
exposure_dat10 <- vroom(exposure_path10, show_col_types = FALSE)
exposure_dat11 <- vroom(exposure_path11, show_col_types = FALSE)
exposure_dat12 <- vroom(exposure_path12, show_col_types = FALSE)
exposure_dat13 <- vroom(exposure_path13, show_col_types = FALSE)
exposure_dat14 <- vroom(exposure_path14, show_col_types = FALSE)

# Neuroimaging (Connectivity & Amyloid)
exposure_dat19 <- vroom(exposure_path19, show_col_types = FALSE)
exposure_dat20 <- vroom(exposure_path20, show_col_types = FALSE)
exposure_dat21 <- vroom(exposure_path21, show_col_types = FALSE)
exposure_dat22 <- vroom(exposure_path22, show_col_types = FALSE)
exposure_dat23 <- read_table(exposure_path23, show_col_types = FALSE)

# Aging-related & Additional Cognition
exposure_dat27 <- vroom(exposure_path27, show_col_types = FALSE)
exposure_dat28 <- read_table(exposure_path28, show_col_types = FALSE)
exposure_dat29 <- vroom(exposure_path29, show_col_types = FALSE)
exposure_dat30 <- vroom(exposure_path30, show_col_types = FALSE)
exposure_dat31 <- vroom(exposure_path31, show_col_types = FALSE)
exposure_dat32 <- vroom(exposure_path32, show_col_types = FALSE)
exposure_dat33 <- vroom(exposure_path33, show_col_types = FALSE)




# install.packages(c("httr", "jsonlite"))
library(vroom)
library(dplyr)
library(rtracklayer)
library(GenomicRanges)
library(httr)
library(jsonlite)

# Prepare output directory
dir.create("Endophenotype_mr_exposure", showWarnings = FALSE)

# --- 1. Prepare Liftover tools ---
chain <- import.chain("hg38ToHg19.over.chain")

# --- 2. Build version detection function (Ensembl API based) ---
# Requires columns: SNP, base_pair_location, chromosome
check_build_version <- function(df) {
  # 1. Filter rows with valid rsID and non-missing coordinates
  valid_snps <- df %>%
    filter(grepl("^rs", SNP), !is.na(base_pair_location), !is.na(chromosome))
  
  # 2. Randomly sample 5 SNPs for validation
  set.seed(123)
  sample_snps <- valid_snps %>% sample_n(min(5, nrow(valid_snps)))
  
  match_count_38 <- 0
  
  # 3. Query Ensembl for each SNP (default is GRCh38)
  message("  Validating 5 SNPs via Ensembl API...")
  
  for (i in 1:nrow(sample_snps)) {
    rsid <- sample_snps$SNP[i]
    my_chr <- as.character(sample_snps$chromosome[i])
    my_pos <- as.numeric(sample_snps$base_pair_location[i])
    
    # Build API request (query rsID position in GRCh38)
    url <- paste0("https://rest.ensembl.org/variation/human/", rsid, "?content-type=application/json")
    response <- GET(url)
    
    if (status_code(response) == 200) {
      data <- fromJSON(content(response, "text", encoding = "UTF-8"))
      mappings <- data$mappings
      
      # Find primary assembly mapping
      target <- mappings %>% 
        filter(location != "" & assembly_name == "GRCh38")
      
      if (nrow(target) > 0) {
        # Check if chromosome and position match (allow 1bp difference for 0-based vs 1-based)
        api_chr <- as.character(target$seq_region_name[1])
        api_start <- target$start[1]
        
        # Normalize chromosome notation (1 vs chr1)
        my_chr_clean <- gsub("chr", "", my_chr, ignore.case = TRUE)
        api_chr_clean <- gsub("chr", "", api_chr, ignore.case = TRUE)
        
        if (my_chr_clean == api_chr_clean && abs(my_pos - api_start) <= 1) {
          match_count_38 <- match_count_38 + 1
        }
      }
    }
    # Brief pause to avoid API rate limits
    Sys.sleep(0.1)
  }
  
  # 4. Decision logic
  # If 3+ out of 5 match GRCh38, classify as GRCh38
  if (match_count_38 >= 3) {
    return("GRCh38")
  } else {
    return("GRCh37") # Default to GRCh37 if not GRCh38
  }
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
  # 1. Check required columns exist
  required_cols <- c("chromosome", "base_pair_location")
  if (!all(required_cols %in% colnames(df))) {
    message("  [Skip] Data missing chromosome or base_pair_location column, cannot validate or convert.")
    return(df)
  }
  
  # 2. Detect build version
  build_version <- check_build_version(df)
  message(paste("  -> Detected genome build:", build_version))
  
  # 3. Convert based on detection result
  if (build_version == "GRCh38") {
    df_final <- lift_38_to_19(df, chain)
    message(paste("  -> Liftover complete. Original rows:", nrow(df), "after:", nrow(df_final)))
    return(df_final)
  } else {
    message("  -> Already GRCh37 or older build, no conversion needed.")
    return(df)
  }
}

# --- 5. Add rsID column function ---
library(dplyr)
library(GenomicRanges)
library(SNPlocs.Hsapiens.dbSNP144.GRCh37)

assign_rsid_based_on_pos <- function(df, dataset_name) {
  
  message(paste0("\n>>> Processing dataset: ", dataset_name))
  
  current_cols <- colnames(df)
  
  # 1. Auto-detect column with rsID format
  is_rs_col <- sapply(df, function(col) {
    sample_data <- as.character(na.omit(head(col, 1000)))
    if (length(sample_data) == 0) return(FALSE)
    # Check if at least 50% of non-empty samples start with "rs"
    sum(grepl("^rs[0-9]+", sample_data)) > (length(sample_data) * 0.5)
  })
  
  rs_col_names <- names(is_rs_col)[is_rs_col]
  
  if (length(rs_col_names) > 0) {
    target_col <- rs_col_names[1] # Take first matching column
    message("  -> Detected rsID column: ", target_col)
    
    # Rename to SNP if not already; keep as-is if already named SNP
    if (target_col != "SNP") {
      # If existing SNP column doesn't contain rsID, rename it to avoid conflict
      if ("SNP" %in% current_cols) {
        df <- df %>% dplyr::rename(SNP_original = SNP)
      }
      df <- df %>% dplyr::rename(SNP = all_of(target_col))
      message("  -> Renamed '", target_col, "' to 'SNP'")
    } else {
      message("  -> Standard 'SNP' column already exists with correct format")
    }
    
    # rsID found, return directly and skip coordinate lookup
    return(df)
  }
  
  # 2. No rsID column found: coordinate-based lookup (GRCh37)
  message("  -> [Warning] No rsID column found, starting coordinate-based dbSNP144 lookup...")
  
  chr_candidates <- c("chromosome", "chrom", "chr", "CHR", "seqnames")
  pos_candidates <- c("base_pair_location", "base_pair", "bp", "pos", "position", "BP", "POS", "start")
  
  found_chr <- current_cols[tolower(current_cols) %in% tolower(chr_candidates)][1]
  found_pos <- current_cols[tolower(current_cols) %in% tolower(pos_candidates)][1]
  
  if (is.na(found_chr) | is.na(found_pos)) {
    message("  !! Error: Cannot identify coordinate columns, skipping rsID assignment")
    return(df)
  }
  
  # Build query
  temp_df <- df %>%
    dplyr::select(chrom = all_of(found_chr), start = all_of(found_pos)) %>%
    dplyr::mutate(
      end = start,
      chrom = paste0("chr", gsub("chr|ch", "", chrom, ignore.case = TRUE))
    )
  
  gr_query <- makeGRangesFromDataFrame(temp_df)
  
  # Query dbSNP
  found_snps <- snpsByOverlaps(SNPlocs.Hsapiens.dbSNP144.GRCh37, gr_query, minoverlap = 1)
  found_df <- as.data.frame(found_snps) %>%
    dplyr::select(seqnames, pos, RefSNP_id) %>%
    dplyr::rename(temp_join_chrom = seqnames, temp_join_pos = pos)
  
  # Merge
  df <- df %>%
    dplyr::mutate(
      temp_join_chrom = paste0("ch", gsub("chr|ch", "", .data[[found_chr]], ignore.case = TRUE)),
      temp_join_pos = as.numeric(.data[[found_pos]])
    )
  
  df_final <- left_join(df, found_df, by = c("temp_join_chrom", "temp_join_pos")) %>%
    dplyr::rename(SNP = RefSNP_id) %>%
    dplyr::select(-temp_join_chrom, -temp_join_pos)
  
  return(df_final)
}


# --- 6. Main processing loop ---
raw_data_list <- list(
  exposure_dat1,  exposure_dat2,  exposure_dat3,  exposure_dat4,
  exposure_dat5,  exposure_dat6,  exposure_dat7,  exposure_dat8,
  exposure_dat9,  exposure_dat10, exposure_dat11, exposure_dat12,
  exposure_dat13, exposure_dat14, exposure_dat19, exposure_dat20,
  exposure_dat21, exposure_dat22, exposure_dat23, exposure_dat27, 
  exposure_dat28, exposure_dat29, exposure_dat30, exposure_dat31, 
  exposure_dat32, exposure_dat33
)

trait_names <- c(
  "AAOS",                     # path1: Age at Onset
  "Cognitive_Impairment",     # path2: Cognitive impairment
  "sTREM2",                   # path3: Immune marker
  "CSF_TAU",                  # path4: CSF Tau
  "NEFL",                     # path5: Neurofilament light chain
  "CSF_Abeta42",              # path6: CSF Abeta42
  "CSF_pTau",                 # path7: CSF pTau
  "Plasma_Abeta40",           # path8: Plasma Abeta40
  "Plasma_Abeta_Ratio",       # path9: Plasma Abeta ratio
  "Plasma_Abeta42",           # path10: Plasma Abeta42
  "Cortical_Thickness",       # path11: Cortical thickness
  "Caudate_Volume",           # path12: Caudate nucleus volume
  "WM_Hyperintensity",        # path13: White matter hyperintensity
  "WM_Integrity",             # path14: White matter integrity
  "FC_Global_Mean",           # path19: Functional connectivity (Global Mean)
  "SC_Global_FA",             # path20: Structural connectivity (Global FA)
  "Structural_Conn",          # path21: Structural connectivity (General)
  "Functional_Conn",          # path22: Functional connectivity (General)
  "Cerebral_Amyloid",         # path23: Cerebral amyloid deposition
  "Telomere_Length",          # path27: Telomere length
  "Disease_Progression",      # path28: ADNI DPS (disease progression score)
  "Intelligence",             # path29: Intelligence score
  "Memory_Performance",       # path30: Memory performance
  "Executive_Function",       # path31: Executive function
  "GrimAge",                  # path32: Epigenetic clock GrimAge
  "PhenoAge"                  # path33: Epigenetic clock PhenoAge
)


# --- 7. Loop to process endophenotype data ---
finalize_exposure_data <- function(df, trait_name, chain_file) {
  message("\n", paste0(rep("-", 40), collapse = ""))
  message(">>> Processing trait: ", trait_name)
  
  # A. Build detection and Liftover (38 -> 37)
  df <- auto_process_gwas_data(df, chain_file)
  
  # B. Assign rsID and ensure SNP column exists
  df <- assign_rsid_based_on_pos(df, trait_name)
  
  # C. Strict filter: keep only rows starting with "rs", remove missing values
  before_filter <- nrow(df)
  df_final <- df %>%
    filter(!is.na(SNP)) %>%
    filter(grepl("^rs", SNP))
  
  after_filter <- nrow(df_final)
  message("  -> Filtered non-rsID rows: before ", before_filter, " rows, after ", after_filter, " rows")
  
  # D. Save cleaned intermediate file
  saveRDS(df_final, paste0("AD_Results/", trait_name, "_cleaned.rds"))
  
  return(df_final)
}



final_results <- list()

for (i in 1:length(raw_data_list)) {
  trait_name <- trait_names[i]
  raw_data <- raw_data_list[[i]]
  
  # tryCatch ensures loop continues even if one trait fails
  final_results[[trait_name]] <- tryCatch({
    finalize_exposure_data(raw_data, trait_name, chain)
  }, error = function(e) {
    message("  !! Error processing [", trait_name, "]: ", e$message)
    return(NULL)
  })
}

# 3. Check processing results summary
summary_info <- data.frame(
  Trait = names(final_results),
  Success = !sapply(final_results, is.null),
  Rows = sapply(final_results, function(x) if(is.null(x)) 0 else nrow(x))
)
print(summary_info)
