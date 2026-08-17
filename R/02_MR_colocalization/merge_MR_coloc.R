# Load required packages
library(dplyr)

# 1. Read two result files
x <- read.csv("MR_AD_Results/Coloc_Advanced/Coloc_Summary_Wide.csv")  # Colocalization results
y <- read.csv("MR_AD_Results/MR_AD_Golden_Hits_Filtered.csv")          # MR results

# 2. Core merge: match by gene + cell type (keep shared key results)
final_result <- inner_join(
  x %>% select(gene, cell_type, PPH4_AD_1, PPH4_AD_3, PPH4_AD_4),  # Colocalization key columns
  y %>% select(gene, cell_type, outcome, b, se, pval, fdr, nsnp, or, or_lci95, or_uci95),  # MR key columns
  by = c("gene", "cell_type")  # Merge keys
) %>%
  arrange(gene, outcome)  # Sort by gene + outcome

# 3. View merged key results
cat("Merge complete, total", nrow(final_result), "rows\n")
head(final_result, 10)

# 1. Filter: keep rows where any PPH4 > 0.8
# Use if_any with starts_with to check all PPH4 columns simultaneously
golden_coloc_hits <- final_result %>%
  filter(
    if_any(starts_with("PPH4"), ~ . > 0.8)
  ) %>%
  # Also apply MR significance filter
  filter(fdr < 0.05) %>% 
  # Sort by most significant colocalization probability
  arrange(desc(pmax(PPH4_AD_1, PPH4_AD_3, PPH4_AD_4, na.rm = TRUE)))

# 2. Count remaining results
cat("Filtering complete:\n")
cat("Original rows:", nrow(final_result), "\n")
cat("High-confidence colocalization rows (PPH4 > 0.8):", nrow(golden_coloc_hits), "\n")
cat("Unique genes:", length(unique(golden_coloc_hits$gene)), "\n")

# 3. View first few rows
head(golden_coloc_hits)

# 4. Save high-confidence results table
write.csv(
  golden_coloc_hits,
  "MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.8.csv",
  row.names = FALSE,
  na = ""
)


# 5. Save final summary table
write.csv(
  final_result,
  "MR_AD_Results/MR_Coloc_Combined_Results_March10.csv",
  row.names = FALSE,
  na = ""  # Display NA as empty for cleaner table
)



# Define target outcome list
target_outcomes <- c("AD_1", "AD_3", "AD_4")

for (out in target_outcomes) {
  
  # 1. Filter data for the corresponding outcome
  df_sub <- golden_coloc_hits %>%
    filter(outcome_name == out)
  
  if (nrow(df_sub) == 0) {
    cat("Skipping: outcome", out, "has no significant results.\n")
    next
  }
  
  # 2. Select and rename columns to match Sig_Hits format
  # Add AD_x_ prefix to b, or, pval columns
  df_formatted <- df_sub %>%
    select(
      exposure,
      cell_type,
      !!paste0(out, "_b") := b,
      !!paste0(out, "_or") := or,
      !!paste0(out, "_or_lci95") := or_lci95,
      !!paste0(out, "_or_uci95") := or_uci95,
      !!paste0(out, "_pval") := pval,
      !!paste0(out, "_fdr_by_outcome") := fdr
    ) %>%
    # Sort by significance
    arrange(desc(abs(!!sym(paste0(out, "_b")))))
  
  # 3. Save file
  file_name <- paste0("MR_AD_Results/Sig_Hits_", out, ".csv")
  write.csv(df_formatted, file_name, row.names = FALSE)
  
  cat("[OK] Successfully saved:", file_name, " (", nrow(df_formatted), "rows)\n")
}
