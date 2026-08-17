# 1. Preprocess outcome data
library(TwoSampleMR)
library(VariantAnnotation)
library(gwasvcf)
library(gwasglue)
library(dplyr)
library(tidyr)

# --- 1. Read 3 AD outcome datasets ---
outcome_dat1 <- readRDS("out_gwas/AD_ieu_b_2.rds")
outcome_dat3 <- readRDS("out_gwas/AD_GCST90027158.rds")
outcome_dat4 <- readRDS("out_gwas/AD_GCST90449058.rds")
# Integrate outcome list
outcome_list <- list(
  "AD_1" = outcome_dat1,
  "AD_3" = outcome_dat3,
  "AD_4" = outcome_dat4
)

# Define sample sizes for each outcome
outcome_sample_sizes <- c(
  "AD_1" = 63926,
  "AD_4" = 455258,
  "AD_3" = 487511
)

outcome_names <- names(outcome_list)
# --- 2. Batch MR analysis ---
# Get all exposure file paths
exp_files <- list.files("AD_Results/mediator_exposure", pattern = "_exp_final.rds$", full.names = TRUE)

# Initialize result storage objects
mr_results_list <- list()
hetero_list <- list()
pleio_list <- list()
steiger_list <- list()

cat("\n>>> Starting batch MR analysis...\n")

for (exp_path in exp_files) {
  
  trait_name <- gsub("_exp_final.rds", "", basename(exp_path))
  cat("\n", paste0(rep("-", 50), collapse = ""), "\n")
  cat("Analyzing endophenotype:", trait_name, "\n")
  
  exp_dat <- readRDS(exp_path)
  
  for (j in 1:length(outcome_list)) {
    
    out_dat <- outcome_list[[j]]
    out_name <- outcome_names[j]
    
    # 1. Harmonise
    dat <- tryCatch({
      harmonise_data(exposure_dat = exp_dat, outcome_dat = out_dat)
    }, error = function(e) return(NULL))
    

    # Core protection: ensure dat exists and has SNPs
    if (!is.null(dat) && nrow(dat) > 0) {
      # 1. Add sample size
      n_out <- outcome_sample_sizes[out_name]
      dat$samplesize.outcome <- if(!is.na(n_out)) as.numeric(n_out) else 100000
      # 2. MR analysis
      res <- tryCatch({ mr(dat) }, error=function(e) return(NULL))
      
      if (!is.null(res) && nrow(res) > 0) {
        ivw_res <- res %>% filter(method %in% c("Inverse variance weighted", "Wald ratio"))
        
        # Only assign if filtered results still exist
        if (!is.null(ivw_res) && nrow(ivw_res) > 0) {
          final_res <- generate_odds_ratios(ivw_res)
          
          if (nrow(final_res) > 0) {
            final_res$exposure_name <- trait_name
            final_res$outcome_name <- out_name
            mr_results_list[[length(mr_results_list)+1]] <- final_res
            cat("  [OK]", out_name, "MR success (SNP:", final_res$nsnp[1], ")\n")
          }
        }
      }
      
      # 3. Sensitivity analysis (only when SNP > 2)
      if (nrow(dat) > 2) {
        # Heterogeneity
        hetero <- tryCatch({ mr_heterogeneity(dat) }, error=function(e) return(NULL))
        if (!is.null(hetero) && nrow(hetero) > 0) { # nrow > 0 protection
          hetero$exposure_name <- trait_name
          hetero$outcome_name <- out_name
          hetero_list[[length(hetero_list)+1]] <- hetero
        }
        
        # Pleiotropy
        pleio <- tryCatch({ mr_pleiotropy_test(dat) }, error=function(e) return(NULL))
        if (!is.null(pleio) && nrow(pleio) > 0) { # nrow > 0 protection
          pleio$exposure_name <- trait_name
          pleio$outcome_name <- out_name
          pleio_list[[length(pleio_list)+1]] <- pleio
        }
      }
      
      # 4. Manual Steiger directionality test
      # Ensure exposure sample size column exists; use median from exp_dat if missing
      if(!"samplesize.exposure" %in% names(dat)) {
        dat$samplesize.exposure <- median(exp_dat$samplesize.exposure, na.rm = TRUE)
      }
      
      steiger_calc <- tryCatch({
        # Calculate R2
        r2_exp <- sum(dat$beta.exposure^2 / (dat$beta.exposure^2 + dat$samplesize.exposure * dat$se.exposure^2), na.rm=TRUE)
        r2_out <- sum(dat$beta.outcome^2 / (dat$beta.outcome^2 + n_out * dat$se.outcome^2), na.rm=TRUE)
        
        # Build result frame
        data.frame(
          exposure_name = trait_name,
          outcome_name = out_name,
          r2_exposure = r2_exp,
          r2_outcome = r2_out,
          steiger_dir = r2_exp > r2_out, # TRUE means correct direction (Exp -> Out)
          nsnp = nrow(dat)
        )
      }, error = function(e) return(NULL))
      
      if (!is.null(steiger_calc)) {
        steiger_list[[length(steiger_list)+1]] <- steiger_calc
      }
      
    } else {
      cat("  [!] ", out_name, ": No usable SNPs after harmonisation\n")
    }
  }
}
# --- 3. Merge all results ---
all_mr_res <- bind_rows(mr_results_list)
all_hetero <- bind_rows(hetero_list)
all_pleio <- bind_rows(pleio_list)
all_steiger <- bind_rows(steiger_list)

# --- 4. Merge results for filtering ---
merged_results <- all_mr_res %>%
  left_join(
    all_hetero %>%
      filter(method == "Inverse variance weighted") %>%
      select(exposure_name, outcome_name, Q_pval),
    by = c("exposure_name", "outcome_name")
  ) %>%
  left_join(
    all_pleio %>%
      select(exposure_name, outcome_name, pval_pleio = pval), 
    by = c("exposure_name", "outcome_name")
  ) %>%
  left_join(
    all_steiger %>%
      select(exposure_name, outcome_name, steiger_dir, r2_exposure, r2_outcome),
    by = c("exposure_name", "outcome_name")
  )

# --- 5. Filter fully supported results ---
merged_results <- merged_results %>%
  mutate(exposure_name = ifelse(exposure_name == "ubm-b-262", "left_hippocampal_body", exposure_name))
merged_results <- merged_results %>%
  mutate(exposure_name = ifelse(exposure_name == "ubm-b-284", "right_hippocampal_body", exposure_name))
merged_results <- merged_results %>%
  mutate(exposure_name = ifelse(exposure_name == "ukb-a-196", "Fluid_intelligence_score", exposure_name))
merged_results <- merged_results %>%
  mutate(exposure_name = ifelse(exposure_name == "ukb-a-230", "Neuroticism_score", exposure_name))

final_supported <- merged_results %>%
  filter(
    pval < 0.05,
    steiger_dir == TRUE,        
    (is.na(pval_pleio) | pval_pleio > 0.05),
    (is.na(Q_pval) | Q_pval > 0.05)
  )

write.csv(merged_results,
          "MR_AD_Results/MR_Endo_nonfilter_results.csv",
          row.names = FALSE)

write.csv(final_supported,
          "MR_AD_Results/MR_Endo_results.csv",
          row.names = FALSE)

cat("\n>>> Analysis complete\n")
