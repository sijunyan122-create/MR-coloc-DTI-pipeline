library(dplyr)
library(tidyr)
library(ieugwasr)
library(TwoSampleMR)
library(ggplot2)
library(purrr)
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")
conflicted::conflict_prefer("distinct", "dplyr")
conflicted::conflict_prefer("pull", "dplyr")
golden_coloc_hits <- read.csv("MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.7.csv")

# Define file paths and corresponding cell types
file_info <- tibble(
  path = c(
    "bryois_merged_results/Microglia/mr_data_AD_1.rds",
    "bryois_merged_results/Microglia/mr_data_AD_3.rds",
    "bryois_merged_results/Microglia/mr_data_AD_4.rds",
    "bryois_merged_results/Oligodendrocytes/mr_data_AD_1.rds",
    "bryois_merged_results/Oligodendrocytes/mr_data_AD_3.rds",
    "bryois_merged_results/Oligodendrocytes/mr_data_AD_4.rds",
    "bryois_merged_results/OPCs...COPs/mr_data_AD_1.rds",
    "bryois_merged_results/OPCs...COPs/mr_data_AD_3.rds",
    "bryois_merged_results/OPCs...COPs/mr_data_AD_4.rds",
    "bryois_merged_results/Inhibitory.neurons/mr_data_AD_1.rds",
    "bryois_merged_results/Inhibitory.neurons/mr_data_AD_3.rds",
    "bryois_merged_results/Inhibitory.neurons/mr_data_AD_4.rds"
  )
) %>%
  mutate(cell_type = basename(dirname(path)))

# Outcome mapping
outcome_map <- c(
  "AD_ieu_b_2"      = "AD_1",
  "AD_GCST90027158" = "AD_3",
  "AD_GCST90449058" = "AD_4"
)

# Initialize list
snp_list <- list()

# Iterate over each row of golden_coloc_hits
for (i in 1:nrow(golden_coloc_hits)) {
  row <- golden_coloc_hits[i, ]
  gene <- row$gene
  cell <- row$cell_type
  outcome_id <- row$outcome

  # Map outcome suffix
  ad_suffix <- outcome_map[outcome_id]
  if (is.na(ad_suffix)) {
    warning("Unknown outcome ID: ", outcome_id, " skipping row ", i)
    next
  }

  # Find matching file
  file_row <- file_info[file_info$cell_type == cell &
                          grepl(paste0("mr_data_", ad_suffix, "\\.rds$"), file_info$path), ]
  if (nrow(file_row) == 0) {
    warning("File not found: cell_type = ", cell, ", suffix = ", ad_suffix, " skipping row ", i)
    next
  }

  file_path <- file_row$path[1]
  mr_data <- readRDS(file_path)

  # Filter SNPs for target gene
  gene_snps <- mr_data[mr_data$exposure == gene, ]
  if (nrow(gene_snps) == 0) {
    warning("Gene not found in file: ", gene, " skipping row ", i)
    next
  }

  # Add identifier info
  gene_snps$gene <- gene
  gene_snps$cell_type <- cell
  gene_snps$outcome <- outcome_id
  gene_snps$ad_suffix <- ad_suffix

  # Keep only required columns
  keep_cols <- c("SNP", "gene", "cell_type", "outcome")
  gene_snps <- gene_snps[, keep_cols, drop = FALSE]

  # Store in list
  snp_list[[length(snp_list) + 1]] <- gene_snps
}

# Merge all results
all_snps <- bind_rows(snp_list)

head(all_snps)
gene_snps <- all_snps %>%
  distinct(SNP, gene, cell_type, .keep_all = TRUE)
write.csv(gene_snps, "MR_AD_Results/gene_data_with_significant_rsid.csv")

# --- Extract exposure data for PheWAS ---

# 1. Set base path
base_path <- "bryois_merged_results/"

# 2. Read and filter local exposure data
all_exposure_data <- list()

# Process by cell_type for efficiency
unique_cell_types <- unique(gene_snps$cell_type)

for (ct in unique_cell_types) {
  file_path <- paste0(base_path, ct, "/mr_exposure_obj.rds")

  if (file.exists(file_path)) {
    message("Processing cell type: ", ct)
    temp_exp <- readRDS(file_path)

    targets <- gene_snps %>% filter(cell_type == ct)

    # Match SNP and gene ID (column name in RDS is 'exposure')
    filtered_exp <- temp_exp %>%
      filter(SNP %in% targets$SNP & exposure %in% targets$gene) %>%
      mutate(cell_type = ct)

    all_exposure_data[[ct]] <- filtered_exp
  } else {
    warning("File not found: ", file_path)
  }
}

# Merge all extracted exposure data
combined_exp_dat <- bind_rows(all_exposure_data)
message("Exposure data extraction complete. Total SNP-gene records: ", nrow(combined_exp_dat))
write.csv(combined_exp_dat, "MR_AD_Results/exposure_data_with_significant_rsid.csv")

# --- Extract PheWAS outcome data from IEU OpenGWAS ---

# Set OPENGWAS_JWT environment variable before running: Sys.setenv("OPENGWAS_JWT" = "your_token")
ieugwasr::set_jwt(Sys.getenv("OPENGWAS_JWT"))

# 1. Define SNPs for 12 causal genes
target_snps <- unique(gene_snps$SNP)
cat("Total unique SNPs:", length(target_snps), "\n")
options(timeout = 1000)

# 2. Get OpenGWAS info list
gwas_list <- gwasinfo()
saveRDS(gwas_list, "MR_AD_Results/Phewas_data/gwas_all_list.rds")

gwas_list <- readRDS("MR_AD_Results/Phewas_data/gwas_all_list.rds")

# Filter high-quality phenotype set (UK Biobank or FinnGen)
# Filter for large sample size (ncase > 1000)
target_outcomes <- gwas_list %>%
  filter(ncase > 1000) %>%
  filter(grepl("ukb-b", id) | grepl("finn-b", id)) %>%
  pull(id)

message(paste("Number of phenotypes to query:", length(target_outcomes)))

# 3. Increase global timeout
options(timeout = 1000)

# 4. Split phenotype IDs into chunks of 200
chunk_size <- 200
outcome_chunks <- split(target_outcomes, ceiling(seq_along(target_outcomes) / chunk_size))

# 5. Create empty list for results; save periodically
all_phewas_results <- list()
save_path <- "MR_AD_Results/Phewas_data/Phewas_outcome.rds"

message("Starting batch extraction. Total chunks: ", length(outcome_chunks))

for (i in seq_along(outcome_chunks)) {
  message(paste0("Processing chunk ", i, " / ", length(outcome_chunks)))

  # Use tryCatch to prevent single batch failure from crashing the loop
  result <- tryCatch({
    extract_outcome_data(
      snps = target_snps,
      outcomes = outcome_chunks[[i]],
      proxies = TRUE
    )
  }, error = function(e) {
    message(paste0("Chunk ", i, " extraction failed: ", e$message))
    return(NULL)
  })

  if (!is.null(result)) {
    all_phewas_results[[i]] <- result
    saveRDS(all_phewas_results, save_path)
    message(paste0("Chunk ", i, " saved. Current total rows: ",
                   sum(sapply(all_phewas_results, function(x) if(!is.null(x)) nrow(x) else 0))))
  }

  # Sleep 2 seconds to avoid rate limiting
  Sys.sleep(2)
}

# 4. Merge all data
phewas_data <- bind_rows(all_phewas_results)
saveRDS(phewas_data, "MR_AD_Results/Phewas_data/Phewas_outcome_final_ukb_finn.rds")
message("All data extracted and merged.")
#phewas_data <- readRDS("MR_AD_Results/Phewas_data/Phewas_outcome_final.rds")
phewas_data <- readRDS("MR_AD_Results/Phewas_data/Phewas_outcome_final_ukb_finn.rds")

table(phewas_data$outcome)

message("Outcome query complete")

# --- MR Analysis ---

mr_results_list <- list()

# 1. Define whitelist for relaxed action
relaxed_targets <- list(
  c("ENSG00000103550", "Inhibitory.neurons"),
  c("ENSG00000153814", "Microglia")
)

# Get unique gene-cell type combinations from exposure data
unique_targets <- combined_exp_dat %>%
  select(exposure, cell_type) %>%
  distinct()

# 2. Begin loop
for (i in 1:nrow(unique_targets)) {
  curr_gene <- unique_targets$exposure[i]
  curr_ct <- unique_targets$cell_type[i]

  # Check if current combination is in whitelist
  is_relaxed <- any(sapply(relaxed_targets, function(x) x[1] == curr_gene && x[2] == curr_ct))
  curr_action <- if (is_relaxed) 1 else 2

  message("Analyzing: ", curr_gene, " (", curr_ct, ") | Action = ", curr_action)

  # Extract exposure rows for current gene
  sub_exp <- combined_exp_dat %>% filter(exposure == curr_gene & cell_type == curr_ct)

  # 3. Match with PheWAS outcome data and harmonise
  dat <- harmonise_data(
    exposure_dat = sub_exp,
    outcome_dat = phewas_data,
    action = curr_action
  )

  # If in whitelist, force mr_keep = TRUE to ensure Wald Ratio runs
  if (is_relaxed && nrow(dat) > 0) {
    dat$mr_keep <- TRUE
  }

  # 4. Run MR analysis
  if (nrow(dat) > 0) {
    res <- tryCatch({
      mr(dat, method_list = c("mr_wald_ratio", "mr_ivw"))
    }, error = function(e) { return(NULL) })

    if (!is.null(res) && nrow(res) > 0) {
      res$cell_type <- curr_ct
      mr_results_list[[paste0(curr_gene, "_", curr_ct)]] <- res
    } else {
      message("Gene ", curr_gene, " (", curr_ct, ") MR complete but no valid results")
    }
  } else {
    message("Gene ", curr_gene, " (", curr_ct, ") no SNPs after harmonisation")
  }
}

# 5. Merge final results
final_phewas_mr <- bind_rows(mr_results_list)

# Calculate FDR-adjusted P values
final_phewas_mr <- final_phewas_mr %>%
  group_by(exposure) %>%
  mutate(fdr = p.adjust(pval, method = "fdr")) %>%
  arrange(pval)

write.csv(final_phewas_mr, "MR_AD_Results/Final_Target_PheWAS_MR.csv")
message("Final PheWAS MR results saved")

final_phewas_mr <- read.csv("MR_AD_Results/Final_Target_PheWAS_MR.csv")

# --- Filter significant phenotypes ---

phewas_sig <- final_phewas_mr %>%
  # FDR-corrected significance
  filter(fdr < 0.05) %>%
  # Bonferroni correction (uncomment for strictest threshold)
  # filter(pval < 0.05 / length(target_outcomes)) %>%
  filter(abs(b) >= 0.01)

nrow(phewas_sig)

unique(phewas_sig$exposure)

# Load required packages
library(dplyr)
library(stringr)
library(ggplot2)
library(forcats)

# 1. Preprocess data
phe_processed <- phewas_sig %>%
  # Remove noise items
  filter(!str_detect(outcome, "Qualifications|stopped smoking|None of the above|KELA_REIMBURSEMENT|sexually transmitted")) %>%
  # Clean outcome text: remove ID suffix, fix special characters
  mutate(outcome_clean = str_split(outcome, " \\|\\| ") %>% sapply("[", 1),
         outcome_clean = str_replace_all(outcome_clean, "<c3><95>", "'")) %>%
  # Clinical categorization
  mutate(category = case_when(
    str_detect(outcome_clean, "(?i)arthritis|spondylitis|Still disease|connective tissue|Musculoskeletal|Gout|joint|Gonarthrosis|gonarthrosis|arthropathies|Spondylopathies") ~ "Immune & Musculoskeletal",
    str_detect(outcome_clean, "(?i)Alzheimer|Dementia|Depression|mental|nervous system") ~ "Neuropsychiatric",
    str_detect(outcome_clean, "(?i)diabetes|retinopathy|insulin") ~ "Metabolic & Endocrine",
    str_detect(outcome_clean, "(?i)hypertension|Hypertensive diseases|cardiovascular|vascular|heart|Blood pressure") ~ "Cardiovascular",
    str_detect(outcome_clean, "(?i)iridocyclitis|retinal|choroid|iris|Lichen planus|Dermatitis|eczema") ~ "Ophthalmo & Derm",
    TRUE ~ "Other Clinical"
  )) %>%
  # Calculate 95% CI
  mutate(low_ci = b - 1.96 * se,
         up_ci = b + 1.96 * se)

write.csv(phe_processed, "MR_AD_Results/Phewas_MR.csv")
