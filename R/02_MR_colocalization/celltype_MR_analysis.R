library(TwoSampleMR)
library(dplyr)
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")
library(vroom)
library(VariantAnnotation)
library(gwasvcf)
library(gwasglue)
library(tidyverse)
# --- Outcome data processing ---
outcome_dat1 <- readRDS("out_gwas/AD_ieu_b_2.rds")
outcome_dat3 <- readRDS("out_gwas/AD_GCST90027158.rds")
outcome_dat4 <- readRDS("out_gwas/AD_GCST90449058.rds")

# ======================
outcome_list <- list(
  AD_1 = outcome_dat1,
  AD_3 = outcome_dat3,
  AD_4 = outcome_dat4
)
# --- 1. Configuration ---
bryois_dir <- "bryois_merged_results/"
plink_path <- "plink_path/plink"
eur_bfile  <- "EUR/EUR"
output_root <- "MR_Results_Bryois/"

# Sample size per cell type (Donor N)
donor_N_map <- list(
  "Astrocytes"         = 189, 
  "Endothelial.cells"  = 160, 
  "Excitatory.neurons" = 187,
  "Inhibitory.neurons" = 178, 
  "Microglia"          = 187, 
  "Oligodendrocytes"   = 192,
  "OPCs...COPs"        = 170, 
  "Pericytes"          = 144
)

cell_types <- names(donor_N_map)
if (!dir.exists(output_root)) dir.create(output_root, recursive = TRUE)


# --- Core processing loop ---
outcome_sample_sizes <- c(
  "AD_1" = 63926,
  "AD_4" = 455258,
  "AD_3" = 487511
)

# --- 2. Harmonise loop ---
for (cell in cell_types) {
  if(cell %in% c("Astrocytes", "Endothelial.cells", "Excitatory.neurons")){
    cat("\nSkipping completed cell type:", cell, "\n")
    next
  }
    
  cat("\n###########################################\n")
  cat("Processing cell type:", cell, "\n")
  
  current_cell_dir <- file.path(bryois_dir, cell)
  file_path <- file.path(current_cell_dir, paste0(cell, "_clean_full_eQTL.csv.gz"))
  if (!file.exists(file_path)) next
  
  # Read and filter
  exp_raw <- vroom::vroom(file_path, show_col_types = FALSE)
  exp_filtered <- exp_raw %>% 
    dplyr::filter(pval < 5e-8) %>%
    dplyr::mutate(f_stat = (beta^2) / (se^2)) %>%
    dplyr::filter(f_stat >= 10)
  
  if (nrow(exp_filtered) == 0) next
  
  exposure_all <- format_data(
    dat = as.data.frame(exp_filtered), type = "exposure",
    snp_col = "SNP", beta_col = "beta", se_col = "se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "pval", phenotype_col = "gene"
  )
  
  # Save exposure object
  saveRDS(exposure_all, file = file.path(current_cell_dir, "mr_exposure_obj.rds"))
  
  gene_list <- unique(exposure_all$exposure)
  harmonised_data_by_outcome <- list() # Temporary storage for current cell results
  
  for (gene in gene_list) {
    # Clumping
    gene_exp <- exposure_all %>% dplyr::filter(exposure == gene)
    exp_clumped_ids <- tryCatch({
      ld_clump(tibble(rsid = gene_exp$SNP, pval = gene_exp$pval.exposure),
               plink_bin = plink_path, bfile = eur_bfile, clump_r2 = 0.01, clump_kb = 10000)
    }, error = function(e) return(NULL))
    
    if (is.null(exp_clumped_ids) || nrow(exp_clumped_ids) == 0) next
    exposure_final <- gene_exp %>% dplyr::filter(SNP %in% exp_clumped_ids$rsid)
    
    # Outcome nested loop
    for (out_id in names(outcome_list)) {
      dat_h <- harmonise_data(exposure_final, outcome_list[[out_id]], action = 1)
      if (nrow(dat_h) == 0) next
      
      # Inject sample size
      dat_h$samplesize.exposure <- donor_N_map[[cell]]
      n_out <- outcome_sample_sizes[out_id]
      dat_h$samplesize.outcome <- if(!is.na(n_out)) n_out else 100000
      
      # Store data
      harmonised_data_by_outcome[[out_id]][[gene]] <- dat_h
    }
  }
  
  # Save merged RDS by outcome
  for (out_id in names(harmonised_data_by_outcome)) {
    final_dat_h <- dplyr::bind_rows(harmonised_data_by_outcome[[out_id]])
    saveRDS(final_dat_h, file = file.path(current_cell_dir, paste0("mr_data_", out_id, ".rds")))
    cat("Saved outcome:", out_id, "\n")
  }
}

# --- 3. Results summary and MR calculation ---
library(conflicted)
library(dplyr)
library(purrr)

conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("slice", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("count", "dplyr")
conflict_prefer("mutate", "dplyr")

all_mr_results_list <- list()

for (cell in cell_types) {
  current_cell_dir <- file.path(bryois_dir, cell)
  
  for (out_id in names(outcome_list)) {
    rds_file <- file.path(current_cell_dir, paste0("mr_data_", out_id, ".rds"))
    if (!file.exists(rds_file)) next
    
    dat_h_all <- readRDS(rds_file)
    gene_list_in_file <- unique(dat_h_all$exposure)
    
    for (gene in gene_list_in_file) {
      dat_h <- dat_h_all %>% dplyr::filter(exposure == gene)
      
      # Explicitly initialize as numeric NA
      h_p <- as.numeric(NA)
      p_p <- as.numeric(NA)
      
      tryCatch({
        # MR analysis
        mr_res <- mr(dat_h, method_list = c("mr_ivw", "mr_wald_ratio"))
        if (nrow(mr_res) == 0) next
        
        # Heterogeneity test (requires nsnp >= 2)
        if (nrow(dat_h) >= 2) {
          hetero <- tryCatch(
            mr_heterogeneity(dat_h, method_list = "mr_ivw"),
            error = function(e) NULL
          )
          if (!is.null(hetero) && nrow(hetero) > 0) {
            # Ensure numeric type
            h_p <- as.numeric(hetero$Q_pval[1])
          }
        }
        
        # Pleiotropy test (requires nsnp >= 3)
        if (nrow(dat_h) >= 3) {
          pleio <- tryCatch(
            mr_pleiotropy_test(dat_h), 
            error = function(e) NULL
          )
          if(!is.null(pleio) && nrow(pleio) > 0) {
            p_p <- as.numeric(pleio$pval)
          }
        }
        
        # 4. Steiger R2 calculation (directionality test)
        # Calculate variance explained (R2) for exposure and outcome
        r2_exp <- sum(dat_h$beta.exposure^2 / (dat_h$beta.exposure^2 + dat_h$samplesize.exposure * dat_h$se.exposure^2), na.rm=TRUE)
        r2_out <- sum(dat_h$beta.outcome^2 / (dat_h$beta.outcome^2 + dat_h$samplesize.outcome * dat_h$se.outcome^2), na.rm=TRUE)
        
        # 5. Integrate results
        res_with_stats <- mr_res %>%
          generate_odds_ratios() %>%
          mutate(
            cell_type = cell,
            outcome_name = out_id,
            gene = gene,
            nsnp = nrow(dat_h),
            hetero_pval = h_p,  # numeric
            pleio_pval = p_p,   # numeric
            steiger_correct = (r2_exp > r2_out)
          )
        
        all_mr_results_list[[paste0(cell, "_", gene, "_", out_id)]] <- res_with_stats
        
      }, error = function(e) {
        message(paste("Error in processing gene:", gene, "in cell:", cell, "-", e$message))
      })
    }
  }
}
# --- 4. Export final report ---
all_res_df <- bind_rows(all_mr_results_list) %>%
  distinct(exposure, outcome, method, cell_type, .keep_all = TRUE) %>%
  group_by(outcome_name) %>%
  mutate(fdr = p.adjust(pval, method = "BH")) %>%
  ungroup()

write.csv(all_res_df, "MR_AD_Results/MR_AD_Full_Results_Final.csv", row.names = FALSE)
all_res_df <- read.csv("MR_AD_Results/MR_AD_Full_Results_Final.csv")
# Filter high-confidence results
golden_hits <- all_res_df %>%
  filter(fdr < 0.05 & steiger_correct == TRUE) %>%
  filter(is.na(hetero_pval) | hetero_pval > 0.05) %>%
  filter(is.na(pleio_pval) | pleio_pval > 0.05)

write.csv(golden_hits, "MR_AD_Results/MR_AD_Golden_Hits_Filtered.csv", row.names = FALSE)
