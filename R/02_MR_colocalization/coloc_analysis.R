library(dplyr)
library(vroom)
library(data.table)
library(coloc)
library(susieR)
library(TwoSampleMR)
library(tidyr)
library(conflicted)
conflict_prefer("intersect", "base")
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("slice", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("mutate", "dplyr")
# ========================== 1. Configuration and parameters ==========================
# Path configuration
bryois_dir  <- "bryois_merged_results/"
plink_path  <- "plink_path/plink"
eur_bfile   <- "EUR/EUR"
output_root <- "MR_AD_Results/Coloc_Advanced/"
tss_file    <- "refTSS_GRCh37_with_annotation.txt" 

# Target brain cell types
cell_types  <- c("Astrocytes", "Endothelial.cells", "Excitatory.neurons", 
                 "Inhibitory.neurons", "Microglia", "Oligodendrocytes", 
                 "OPCs...COPs", "Pericytes")

# Outcome GWAS configuration (with case/control sample sizes)
outcome_info <- list(
  AD_1 = list(ncase = 21982,  ncontrol = 41944,  path = "out_gwas/AD_ieu_b_2.rds"),
  AD_3 = list(ncase = 401577, ncontrol = 85934,  path = "out_gwas/AD_GCST90027158.rds"),
  AD_4 = list(ncase = 383378, ncontrol = 71880,  path = "out_gwas/AD_GCST90449058.rds")
)
outcome_ids <- names(outcome_info)

# Sample sizes per cell type (144-192 based on literature)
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

# Initialize directories and data
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
tss_df <- fread(tss_file)

message("Preloading outcome GWAS summary data...")
outcome_full_data <- lapply(outcome_info, function(x) readRDS(x$path))

# ========================== 2. Core analysis loop ==========================
all_coloc_results <- list()

for (cell in cell_types) {
  
  message("\n====== Processing cell type: ", cell, " ======")
  
  eqtl_path <- file.path(bryois_dir, cell, paste0(cell, "_clean_full_eQTL.csv.gz"))
  if (!file.exists(eqtl_path)) next
  
  eqtl_full <- vroom(eqtl_path, show_col_types = FALSE)
  
  ld_dir <- file.path(output_root, "LD_temp", cell)
  dir.create(ld_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (out_id in names(outcome_info)) {
    
    message(">> Outcome: ", out_id)
    
    gwas_full <- outcome_full_data[[out_id]]
    mr_path <- file.path(bryois_dir, cell, paste0("mr_data_", out_id, ".rds"))
    if (!file.exists(mr_path)) next
    
    dat_harm <- readRDS(mr_path)
    
    s_param <- with(outcome_info[[out_id]],
                    ncase / (ncase + ncontrol))
    
    # MR significant genes
    sig_genes <- mr(dat_harm) %>%
      mutate(FDR = p.adjust(pval, "BH")) %>%
      filter(FDR < 0.05) %>%
      pull(exposure) %>% unique()
    
    if (length(sig_genes) == 0) next
    
    for (gene in sig_genes) {
      gene_mr_data <- dat_harm %>% filter(exposure == !!gene)
      n_indep_snps <- nrow(gene_mr_data)
      
      message(paste0("   - Gene: ", gene, " | independent IVs: ", n_indep_snps))
      
      gene_tss <- tss_df %>%
        filter(ensembl_gene_id == gene) %>% slice(1)
      
      if (nrow(gene_tss) == 0) next
      
      df_e <- eqtl_full %>%
        filter(
          gene == !!gene,
          pos >= gene_tss$start - 5e5,
          pos <= gene_tss$start + 5e5
        )
      
      if (nrow(df_e) == 0) next
      
      df_g <- gwas_full %>%
        filter(SNP %in% df_e$SNP) %>%
        distinct(SNP, .keep_all = TRUE)
      
      common_snps <- intersect(df_e$SNP, df_g$SNP)
      if (length(common_snps) == 0) next
      
      df_e <- df_e %>% filter(SNP %in% common_snps) %>% arrange(match(SNP, common_snps))
      df_g <- df_g %>% filter(SNP %in% common_snps) %>% arrange(match(SNP, common_snps))
      
      d1 <- list(
        snp = df_e$SNP,
        beta = df_e$beta,
        varbeta = df_e$se^2,
        type = "quant",
        N = donor_N_map[cell],
        sdY = 1
      )
      
      d2 <- list(
        snp = df_g$SNP,
        beta = df_g$beta.outcome,
        varbeta = df_g$se.outcome^2,
        type = "cc",
        N = outcome_info[[out_id]]$ncase + outcome_info[[out_id]]$ncontrol,
        s = s_param
      )
      
      res_row <- NULL
      if (n_indep_snps == 1) {
        
        res <- coloc.abf(d1, d2)
        res_row <- as.data.frame(t(res$summary))
        res_row$method <- "ABF_single_SNP"
        
      } else {
        message("     Multiple signals detected, attempting SuSiE fine-mapping...")
        
        snp_file <- file.path(ld_dir, paste0(gene, ".snps"))
        writeLines(common_snps, snp_file)
        
        ld_prefix <- file.path(ld_dir, gene)
        # Keep allele order for stability
        system2(plink_path, c(
          "--bfile", eur_bfile,
          "--extract", snp_file,
          "--r square",
          "--out", ld_prefix
        ), stdout = FALSE, stderr = FALSE)
        
        ld_file <- paste0(ld_prefix, ".ld")
        ld_id_file <- paste0(ld_prefix, ".ld.id") # Actual SNP order from PLINK output
        
        if (file.exists(ld_file) && file.exists(ld_id_file)) {
          
          # 1. Get the actual SNP list processed by PLINK
          actual_snps <- fread(ld_id_file, header = FALSE)$V2
          
          # 2. Re-filter df_e and df_g to match LD matrix exactly
          df_e_sub <- df_e %>% filter(SNP %in% actual_snps) %>% arrange(match(SNP, actual_snps))
          df_g_sub <- df_g %>% filter(SNP %in% actual_snps) %>% arrange(match(SNP, actual_snps))
          
          # 3. Read and name LD matrix
          R <- as.matrix(fread(ld_file))
          colnames(R) <- rownames(R) <- actual_snps
          
          # 4. Run SuSiE
          # Error handling for individual genes
          res_susie <- tryCatch({
            s1 <- susie_rss(
              bhat = df_e_sub$beta, 
              shat = df_e_sub$se, 
              R = R, n = donor_N_map[[cell]], L = 5
            )
            s2 <- susie_rss(
              bhat = df_g_sub$beta.outcome, 
              shat = df_g_sub$se.outcome, 
              R = R, n = outcome_info[[out_id]]$ncase + outcome_info[[out_id]]$ncontrol, L = 5
            )
            coloc.susie(s1, s2)
          }, error = function(e) {
            message("      SuSiE failed: ", e$message)
            return(NULL)
          })
          
          if (!is.null(res_susie$summary)) {
            res_row <- res_susie$summary %>%
              as.data.frame() %>%
              slice_max(PP.H4, n = 1, with_ties = FALSE)
            res_row$method <- "SuSiE"
          }
          
        } 
      }
      if (!is.null(res_row)) {
        res_row$gene <- gene
        res_row$cell_type <- cell
        res_row$outcome <- out_id
        all_coloc_results[[paste(cell, gene, out_id, sep = "_")]] <- res_row
      }
    }
  }
  
  rm(eqtl_full); gc()
}

final_df <- bind_rows(all_coloc_results)

write.csv(final_df,
          file.path(output_root, "Coloc_Total_Long.csv"),
          row.names = FALSE)

final_wide <- final_df %>%
  select(gene, cell_type, outcome, PP.H4.abf) %>%
  pivot_wider(
    id_cols = c(gene, cell_type),
    names_from = outcome,
    values_from = PP.H4.abf,
    names_prefix = "PPH4_"
  )

write.csv(final_wide,
          file.path(output_root, "Coloc_Summary_Wide.csv"),
          row.names = FALSE)

message("Coloc + SuSiE analysis complete")
