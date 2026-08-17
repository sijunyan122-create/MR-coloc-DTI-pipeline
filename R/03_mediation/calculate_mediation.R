library(dplyr)
library(tidyr)

# 1. Load data
# A: Gene -> Endophenotype (results from previous step)
res_a <- read.csv("MR_AD_Results/Gene_to_SigEndo_AllAD_Forward_MR_Full_QC.csv") %>%
      filter(pval <= 0.05)

# B: Endophenotype -> AD (previous summary results)
res_b <- read.csv("MR_AD_Results/MR_Endo_nonfilter_results.csv")%>%
  filter(pval <= 0.05)

# C: Gene -> AD (total effect data, including Beta for AD_1, AD_3, AD_4)
res_total_raw <- read.csv("MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.7.csv", check.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Preprocess data for merging
# ------------------------------------------------------------------------------

# Process res_b: unify column names
res_b_clean <- res_b %>%
  select(endophenotype = exposure, 
         target_ad_outcome = outcome, 
         beta_b = b, se_b = se, pval_b = pval)

# Process res_total: extract directly, no pivot_longer needed
# outcome column already contains values like "AD_GCST90027158"
res_total_clean <- res_total_raw %>%
  select(gene, 
         cell_type, 
         target_ad_outcome = outcome,
         beta_total = b,
         PPH4_AD_1, PPH4_AD_3, PPH4_AD_4) # Keep colocalization info for reference

# ------------------------------------------------------------------------------
# 3. Triple join
# ------------------------------------------------------------------------------
mediation_tab <- res_a %>%
  rename(beta_a = b, se_a = se, pval_a = pval) %>%
  # 1. Merge endophenotype -> AD effect (Step B)
  inner_join(res_b_clean, by = c("endophenotype", "target_ad_outcome")) %>%
  # 2. Merge gene -> AD total effect (Step C)
  inner_join(res_total_clean, by = c("gene", "cell_type", "target_ad_outcome"))

# ------------------------------------------------------------------------------
# 4. Calculate mediation metrics
# ------------------------------------------------------------------------------
final_mediation <- mediation_tab %>%
  mutate(
    # 1. Indirect effect (Beta_a * Beta_b)
    beta_indirect = beta_a * beta_b,
    
    # 2. Mediation proportion (Indirect / Total)
    mediation_prop = (beta_indirect / beta_total) * 100,
    
    # 3. Determine consistency and effect direction
    pathway_direction = ifelse(beta_total > 0, "Increase Risk", "Protective"),
    
    # Verify whether mediation strengthens total effect (Consistency)
    # Same sign = consistent/complementary, opposite sign = competitive/interfering
    is_consistent = ifelse(sign(beta_indirect) == sign(beta_total), "Consistent", "Competitive")
  ) %>%
  # Filter extreme proportions from near-zero total effects (optional)
  filter(abs(mediation_prop) < 500) %>% 
  arrange(desc(abs(beta_indirect))) # Sort by indirect effect strength

# 5. Save results
write.csv(final_mediation, "MR_AD_Results/Final_Mediation_Analysis_Results.csv", row.names = FALSE)

cat("\n[OK] Mediation analysis complete!\n")
cat("Results include mediation proportion and effect consistency, saved to: MR_AD_Results/Final_Mediation_Analysis_Results.csv\n")
