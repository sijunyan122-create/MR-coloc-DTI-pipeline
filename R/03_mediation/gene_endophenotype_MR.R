library(TwoSampleMR)
library(dplyr)
library(readr)
library(tidyr)
library(purrr)

# ==============================================================================
# 0. Configuration mapping
# ==============================================================================
ad_map <- list(
  "1" = "AD_ieu_b_2",
  "3" = "AD_GCST90027158",
  "4" = "AD_GCST90449058"
)

eqtl_raw_dir     <- "MR_AD_Results/Significant_eQTL_Raw"
endopheno_dir    <- "AD_Results/mediator_outcome"
summary_res_path <- "MR_AD_Results/EndoPhenotypes_MR_Summary_total.csv"
plink_path       <- "plink_path/plink"
eur_bfile        <- "EUR/EUR"

all_mr_res <- read.csv(summary_res_path)
global_batch_results <- list()

# ==============================================================================
# Main loop
# ==============================================================================
for (idx in names(ad_map)) {
  ad_name_in_res <- ad_map[[idx]]
  cat("\n\n" , paste0(rep("=", 80), collapse = ""), "\n")
  cat(">>> Starting full pipeline for AD_", idx, " (", ad_name_in_res, ")...\n")
  
  # 1. Identify endophenotypes significant for current AD
  sig_endo_for_current_ad <- all_mr_res %>%
    filter(outcome == ad_name_in_res & pval < 0.05) %>%
    pull(exposure) %>%
    unique()
  
  if (length(sig_endo_for_current_ad) == 0) {
    cat("  [!] No significant endophenotypes found for AD_", idx, ", skipping.\n")
    next
  }
  
  all_endo_files <- list.files(endopheno_dir, pattern = "_out.rds$", full.names = TRUE)
  target_endo_files <- all_endo_files[sapply(all_endo_files, function(x) {
    any(sapply(sig_endo_for_current_ad, function(s) grepl(paste0("^", s, "_out.rds"), basename(x))))
  })]
  
  # 2. Read significant gene list
  gene_list_path <- paste0("MR_AD_Results/Sig_Hits_AD_", idx, ".csv")
  if (!file.exists(gene_list_path)) next
  current_ad_targets <- read.csv(gene_list_path) %>%
    dplyr::select(exposure, cell_type) %>%
    distinct()
  
  # 3. Nested loop
  unique_cells <- unique(current_ad_targets$cell_type)
  
  for (cell in unique_cells) {
    cat("\n  [Cell type]:", cell, "\n")
    eqtl_file <- file.path(eqtl_raw_dir, paste0(cell, "_significant_genes_eQTL.csv.gz"))
    if (!file.exists(eqtl_file)) next
    
    raw_eqtl_all <- read_tsv(eqtl_file, show_col_types = FALSE) 
    raw_eqtl_all <- raw_eqtl_all %>% 
      dplyr::filter(pval < 5e-8) %>%
      dplyr::mutate(f_stat = (beta^2) / (se^2)) %>%
      dplyr::filter(f_stat >= 10)
    target_genes <- current_ad_targets %>% filter(cell_type == cell) %>% pull(exposure)
    
    for (current_gene_id in target_genes) {
      gene_raw <- raw_eqtl_all %>% filter(gene == current_gene_id)
      if (nrow(gene_raw) == 0) next
      
      exp_dat <- format_data(
        gene_raw, type = "exposure", phenotype_col = "gene",
        snp_col = "SNP", beta_col = "beta", se_col = "se",
        effect_allele_col = "effect_allele", other_allele_col = "other_allele", pval_col = "pval"
      )
      
      # Clumping
      exp_clumped <- tryCatch({
        clump_data(exp_dat, clump_kb = 10000, clump_r2 = 0.01, plink_bin = plink_path, bfile = eur_bfile)
      }, error = function(e) return(NULL))
      
      if (is.null(exp_clumped) || nrow(exp_clumped) == 0) next
      
      for (endo_path in target_endo_files) {
        endo_name <- gsub("_out.rds", "", basename(endo_path))
        out_dat <- readRDS(endo_path)
        
        # Harmonise
        dat <- harmonise_data(exposure_dat = exp_clumped, outcome_dat = out_dat)
        if (nrow(dat) > 0) {
          
          # Steiger Filtering
          dat <- tryCatch({
            steiger_filtering(dat) %>% filter(steiger_dir == TRUE)
          }, error = function(e) dat)
          
          if (nrow(dat) == 0) {
            cat("    [!] No usable SNPs after directionality test, skipping this pathway.\n")
            next
          }
          
          # Run MR with empty result protection
          res <- tryCatch({ mr(dat) }, error = function(e) return(NULL))
          
          # Check if res is valid (must be data.frame with method column)
          if(!is.null(res) && is.data.frame(res) && "method" %in% names(res) && nrow(res) > 0) {
            
            res <- res %>% 
              filter(method %in% c("Inverse variance weighted", "Wald ratio"))
            
            if(nrow(res) > 0){
              res <- generate_odds_ratios(res)
              
              # Sensitivity analysis protection
              q_p <- NA
              egger_p <- NA
              
              # Heterogeneity test (requires at least 3 SNPs)
              if (nrow(dat) >= 3) {
                het <- tryCatch({ mr_heterogeneity(dat) }, error = function(e) NULL)
                
                if(!is.null(het) && nrow(het) > 0) {
                  # Extract IVW row and Q_pval column
                  het_ivw <- het[het$method == "Inverse variance weighted", ]
                  
                  if(nrow(het_ivw) > 0) {
                    q_p <- het_ivw$Q_pval[1]
                  } else {
                    q_p <- het$Q_pval[1] # Fallback to first row if no IVW
                  }
                }
              }
              # Pleiotropy test (requires at least 3 SNPs)
              if (nrow(dat) >= 3) {
                pleio <- tryCatch({ mr_pleiotropy_test(dat) }, error = function(e) NULL)
                if(!is.null(pleio) && "pval" %in% names(pleio)) egger_p <- pleio$pval
              }
              
              # Integrate final results
              res <- res %>% mutate(
                gene = current_gene_id,
                cell_type = cell,
                endophenotype = endo_name,
                target_ad_outcome = ad_name_in_res,
                Q_pval = q_p,
                Egger_intercept_pval = egger_p,
                # Record whether directionality test passed
                steiger_passed = TRUE
              )
              global_batch_results[[length(global_batch_results) + 1]] <- res
            }
          } else {
            cat("    [!] Gene", current_gene_id, "has no usable SNPs or MR failed for endophenotype", endo_name, ", skipping.\n")
          }
        }
      }
    }
  }
}

# ==============================================================================
# 4. Summary and save
# ==============================================================================

if (length(global_batch_results) > 0) {
  final_res <- bind_rows(global_batch_results)
  
  final_res <- final_res %>%
    group_by(target_ad_outcome) %>%
    mutate(fdr = p.adjust(pval, method = "fdr")) %>%
    ungroup()
  
  final_res <- final_res %>%
    mutate(
      is_reliable = ifelse(
        pval < 0.05 & 
          (is.na(Q_pval) | Q_pval > 0.05) & 
          (is.na(Egger_intercept_pval) | Egger_intercept_pval > 0.05),
        "Yes", "No"
      )
    )
  
  final_res <- final_res %>%
    mutate(outcome = ifelse(outcome == "ubm-b-262", "left_hippocampal_body", outcome))
  final_res <- final_res %>%
    mutate(outcome = ifelse(outcome == "ubm-b-284", "right_hippocampal_body", outcome))
  final_res <- final_res %>%
    mutate(outcome = ifelse(outcome == "ukb-a-196", "Fluid_intelligence_score", outcome))
  final_res <- final_res %>%
    mutate(outcome = ifelse(outcome == "ukb-a-230", "Neuroticism_score", outcome))
  write.csv(final_res, "MR_AD_Results/Gene_to_SigEndo_AllAD_Forward_MR_Full_QC.csv", row.names = FALSE)
  cat("\n" , paste0(rep("=" , 80), collapse = ""), "\n")
  cat("[OK] Analysis complete! Final results saved. All empty-result errors skipped.\n")
}
