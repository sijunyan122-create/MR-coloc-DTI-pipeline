# Plot colocalization regional association plots for 12 MR-significant + colocalization-significant genes.
# Reads Golden Hits, selects best outcome per gene-cell type, extracts LD, and draws LocusCompare + regional plots.

# 0. Load dependencies
library(dplyr)
library(vroom)
library(data.table)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(locuscomparer)
library(conflicted)

conflict_prefer("intersect", "base")
conflict_prefer("select", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("slice", "dplyr")
conflict_prefer("rename", "dplyr")
conflict_prefer("mutate", "dplyr")

# 1. Path configuration
bryois_dir    <- "bryois_merged_results/"
plink_path    <- "plink_path/plink"
eur_bfile     <- "EUR/EUR"
output_root   <- "MR_AD_Results/Coloc_Advanced/"
tss_file      <- "refTSS_GRCh37_with_annotation.txt"
golden_file   <- "MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.7.csv"
coloc_long_file <- file.path(output_root, "Coloc_Total_Long.csv")
fig_dir       <- file.path(output_root, "LocusCompare_Figures/")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Outcome GWAS configuration
outcome_info <- list(
  AD_1 = list(ncase = 21982,  ncontrol = 41944,  path = "out_gwas/AD_ieu_b_2.rds"),
  AD_3 = list(ncase = 401577, ncontrol = 85934,  path = "out_gwas/AD_GCST90027158.rds"),
  AD_4 = list(ncase = 383378, ncontrol = 71880,  path = "out_gwas/AD_GCST90449058.rds")
)

# Helper function: detect p-value column name
detect_pval_col <- function(df, candidates) {
  for (col in candidates) {
    if (col %in% colnames(df)) return(col)
  }
  stop("Cannot find p-value column. Available columns: ", paste(colnames(df), collapse = ", "))
}

# 2. Read Golden Hits, extract 12 gene x cell_type combinations
golden <- read.csv(golden_file, stringsAsFactors = FALSE)

cat("========== Golden Hits Info ==========\n")
cat("Total rows (including multiple outcomes):", nrow(golden), "\n")
cat("Unique gene x cell_type combinations:", nrow(golden %>% distinct(gene, cell_type)), "\n")
cat("Columns:", paste(colnames(golden), collapse = ", "), "\n\n")

# Select outcome with highest PPH4 for each gene x cell_type
golden_unique <- golden %>%
  mutate(max_pph4 = pmax(PPH4_AD_1, PPH4_AD_3, PPH4_AD_4, na.rm = TRUE)) %>%
  group_by(gene, cell_type) %>%
  slice_max(max_pph4, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    best_outcome = case_when(
      !is.na(PPH4_AD_1) & PPH4_AD_1 == max_pph4 ~ "AD_1",
      !is.na(PPH4_AD_3) & PPH4_AD_3 == max_pph4 ~ "AD_3",
      !is.na(PPH4_AD_4) & PPH4_AD_4 == max_pph4 ~ "AD_4",
      TRUE ~ "AD_1"
    ),
    pph4_val = round(max_pph4, 3)
  ) %>%
  select(gene, cell_type, best_outcome, pph4_val,
         PPH4_AD_1, PPH4_AD_3, PPH4_AD_4,
         outcome, b, se, pval, fdr) %>%
  arrange(desc(pph4_val))

cat("========== 12 gene-cell type combinations to plot ==========\n")
print(golden_unique %>% select(gene, cell_type, best_outcome, pph4_val))
cat("========================================\n\n")

# 3. Cross-validation: get method and nsnps from Coloc_Total_Long.csv
if (file.exists(coloc_long_file)) {
  coloc_long <- fread(coloc_long_file)

  h4_col <- if ("PP.H4.abf" %in% colnames(coloc_long)) "PP.H4.abf" else "PP.H4"

  coloc_verify <- coloc_long %>%
    select(gene, cell_type, outcome, method, nsnps, !!h4_col) %>%
    rename(pph4_long = !!h4_col)

  golden_unique <- golden_unique %>%
    left_join(
      coloc_verify %>%
        rename(outcome_coloc = outcome) %>%
        filter(outcome_coloc == "AD_1" | outcome_coloc == "AD_3" | outcome_coloc == "AD_4"),
      by = c("gene", "cell_type", "best_outcome" = "outcome_coloc")
    )

  cat("Cross-validation complete: matched method and nsnps\n")
  if ("method" %in% colnames(golden_unique)) {
    cat("Method distribution:\n")
    print(table(golden_unique$method, useNA = "ifany"))
  }
  cat("\n")
} else {
  cat("Warning: Coloc_Total_Long.csv not found, skipping cross-validation\n\n")
}

# 4. Preload TSS and GWAS data
tss_df <- fread(tss_file)

cat("Preloading outcome GWAS data...\n")
outcome_full_data <- lapply(outcome_info, function(x) readRDS(x$path))

# Detect GWAS p-value column name (once)
gwas_pval_col <- detect_pval_col(
  outcome_full_data[[1]],
  candidates = c("pval.outcome", "pval", "P", "p")
)
cat("GWAS p-value column:", gwas_pval_col, "\n")

# 5. Main plotting loop (grouped by cell type, eQTL read once)

genes_by_cell <- golden_unique %>%
  group_by(cell_type) %>%
  summarise(
    genes = list(cur_data()),
    n_genes = n(),
    .groups = "drop"
  )

cat("Grouped by cell type:\n")
for (i in 1:nrow(genes_by_cell)) {
  cat(sprintf("  %s: %d genes\n", genes_by_cell$cell_type[i], genes_by_cell$n_genes[i]))
}
cat("\n")

plot_count <- 0

for (ci in 1:nrow(genes_by_cell)) {

  cell     <- genes_by_cell$cell_type[ci]
  gene_list <- genes_by_cell$genes[[ci]]

  cat(sprintf("\n########## Cell type: %s (%d genes) ##########\n", cell, nrow(gene_list)))

  # 5.1 Read eQTL file for this cell type (once)
  eqtl_path <- file.path(bryois_dir, cell, paste0(cell, "_clean_full_eQTL.csv.gz"))
  if (!file.exists(eqtl_path)) {
    cat("  Warning: eQTL file not found:", eqtl_path, "\n")
    next
  }

  eqtl_full <- vroom(eqtl_path, show_col_types = FALSE)

  # Detect eQTL p-value column name
  eqtl_pval_col <- detect_pval_col(
    eqtl_full,
    candidates = c("pval", "P", "p", "pvalue", "p.value")
  )
  cat("  eQTL p-value column:", eqtl_pval_col, "\n")

  # 5.2 Iterate over each gene in this cell type
  for (gi in 1:nrow(gene_list)) {

    gene     <- gene_list$gene[gi]
    out_id   <- gene_list$best_outcome[gi]
    pph4_val <- gene_list$pph4_val[gi]

    plot_count <- plot_count + 1

    cat(sprintf("\n  [%d/%d] Gene: %s | Outcome: %s | PP.H4: %.3f\n",
                plot_count, nrow(golden_unique), gene, out_id, pph4_val))

    # 5.2.1 Get gene TSS position
    gene_tss <- tss_df %>%
      filter(ensembl_gene_id == gene) %>%
      slice(1)

    if (nrow(gene_tss) == 0) {
      cat("    Warning: Gene not found in TSS file:", gene, "\n")
      next
    }

    # 5.2.2 Extract eQTL data in TSS +/- 500kb region
    df_e <- eqtl_full %>%
      filter(
        gene == !!gene,
        pos >= gene_tss$start - 5e5,
        pos <= gene_tss$start + 5e5
      )

    if (nrow(df_e) == 0) {
      cat("    Warning: No SNPs in eQTL region for this gene\n")
      next
    }

    # Standardize p-value column name to pval
    if (eqtl_pval_col != "pval") {
      df_e <- df_e %>% rename(pval = !!eqtl_pval_col)
    }

    # 5.2.3 Extract matching SNPs from GWAS
    gwas_full <- outcome_full_data[[out_id]]

    df_g <- gwas_full %>%
      filter(SNP %in% df_e$SNP) %>%
      distinct(SNP, .keep_all = TRUE)

    common_snps <- intersect(df_e$SNP, df_g$SNP)
    if (length(common_snps) < 3) {
      cat("    Warning: Too few common SNPs (< 3), skipping\n")
      next
    }

    df_e <- df_e %>%
      filter(SNP %in% common_snps) %>%
      arrange(match(SNP, common_snps))

    df_g <- df_g %>%
      filter(SNP %in% common_snps) %>%
      arrange(match(SNP, common_snps))

    cat("    Common SNPs:", length(common_snps), "\n")

    # Standardize GWAS p-value column name to pval.outcome
    if (gwas_pval_col != "pval.outcome") {
      df_g <- df_g %>% rename(pval.outcome = !!gwas_pval_col)
    }

    # 5.2.4 Load precomputed LD file from coloc_MR.R
    ld_dir <- file.path(output_root, "LD_temp", cell)
    ld_file    <- file.path(ld_dir, paste0(gene, ".ld"))
    ld_id_file <- file.path(ld_dir, paste0(gene, ".ld.id"))
    snp_list_file <- file.path(ld_dir, paste0(gene, ".snps"))

    if (!file.exists(ld_file)) {
      cat("    Error: .ld file not found:", ld_file, "\n")
      next
    }

    # Read LD matrix
    R_mat <- as.matrix(fread(ld_file))
    mat_n <- ncol(R_mat)

    # Get SNP order: prefer .ld.id, otherwise infer from EUR .bim
    if (file.exists(ld_id_file)) {
      actual_snps <- fread(ld_id_file, header = FALSE)$V2
    } else {
      submitted_snps <- readLines(snp_list_file)
      submitted_snps <- trimws(submitted_snps)
      submitted_snps <- submitted_snps[submitted_snps != ""]

      bim_file <- paste0(eur_bfile, ".bim")
      if (!file.exists(bim_file)) {
        cat("    Error: EUR .bim file not found:", bim_file, "\n")
        next
      }
      bim_df <- fread(bim_file, header = FALSE)
      actual_snps <- bim_df$V2[bim_df$V2 %in% submitted_snps]

      cat("    Submitted SNPs:", length(submitted_snps),
          "| In reference panel:", length(actual_snps),
          "| LD matrix dim:", mat_n, "\n")
    }

    # Verify dimension match
    if (mat_n != length(actual_snps)) {
      cat("    Error: LD matrix dimension (", mat_n, ") does not match reference panel SNP count (", length(actual_snps), ")\n")
      next
    }

    colnames(R_mat) <- rownames(R_mat) <- actual_snps

    # Re-filter df_e and df_g to match LD matrix exactly
    df_e <- df_e %>% filter(SNP %in% actual_snps) %>% arrange(match(SNP, actual_snps))
    df_g <- df_g %>% filter(SNP %in% actual_snps) %>% arrange(match(SNP, actual_snps))

    # Lead SNP: SNP with smallest eQTL p-value
    lead_snp <- df_e$SNP[which.min(df_e$pval)]

    r2_vec <- R_mat[lead_snp, ]^2
    ld_df <- data.frame(
      SNP = colnames(R_mat),
      r2  = r2_vec,
      stringsAsFactors = FALSE
    )
    ld_for_locuscompare <- data.frame(
      SNP_A = lead_snp,
      SNP_B = colnames(R_mat),
      R2    = r2_vec,
      stringsAsFactors = FALSE
    )

    cat("    Lead SNP:", lead_snp, "| LD r2 range:",
        sprintf("%.3f - %.3f\n", min(ld_df$r2, na.rm = TRUE), max(ld_df$r2, na.rm = TRUE)))

    # 5.2.5 Plot LocusCompare scatter plot
    # Call locuscomparer internal functions directly (avoids RMySQL dependency)
    d1 <- read_metal(data.frame(rsid = df_e$SNP, pval = df_e$pval, stringsAsFactors = FALSE))
    d2 <- read_metal(data.frame(rsid = df_g$SNP, pval = df_g$pval.outcome, stringsAsFactors = FALSE))

    merged <- merge(d1, d2, by = "rsid", suffixes = c("1", "2"), all = FALSE)

    snp <- get_lead_snp(merged, snp = lead_snp)

    color <- assign_color(rsid = merged$rsid, snp = snp, ld = ld_for_locuscompare)

    merged$label <- ifelse(merged$rsid == snp, merged$rsid, "")

    shape <- ifelse(merged$rsid == snp, 23, 21)
    names(shape) <- merged$rsid
    size <- ifelse(merged$rsid == snp, 3, 2)
    names(size) <- merged$rsid

    p_locuscompare <- make_scatterplot(
      merged,
      title1 = paste0("eQTL (", cell, ")"),
      title2 = paste0("AD GWAS (", out_id, ")"),
      color = color,
      shape = shape,
      size = size,
      legend = TRUE,
      legend_position = "topright"
    )

    lc_pdf <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_LocusCompare.pdf"))
    lc_png <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_LocusCompare.png"))

    ggsave(lc_pdf, plot = p_locuscompare, width = 7, height = 6, dpi = 300)
    ggsave(lc_png, plot = p_locuscompare, width = 7, height = 6, dpi = 300, units = "in")
    cat("    [OK] LocusCompare:", basename(lc_png), "\n")

    # 5.2.7 Regional Association Plot
    regional_data <- inner_join(
      df_e %>% select(SNP, pos, pval) %>% rename(P_eQTL = pval),
      df_g %>% select(SNP, pval.outcome) %>% rename(P_GWAS = pval.outcome),
      by = "SNP"
    ) %>%
      left_join(ld_df, by = "SNP") %>%
      mutate(
        neglog10_p_eQTL = -log10(P_eQTL),
        neglog10_p_GWAS = -log10(P_GWAS),
        r2_bin = cut(r2, breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, Inf),
                     labels = c("0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"))
      )

    regional_data$r2_bin[is.na(regional_data$r2_bin)] <- "0-0.2"

    ld_colors <- c("0-0.2" = "#3366CC", "0.2-0.4" = "#6699CC",
                   "0.4-0.6" = "#CC9966", "0.6-0.8" = "#CC6633",
                   "0.8-1.0" = "#CC3333")

    # Top panel: GWAS signal
    p_gwas <- ggplot(regional_data, aes(x = pos, y = neglog10_p_GWAS, color = r2_bin)) +
      geom_point(size = 1.2, alpha = 0.8) +
      scale_color_manual(values = ld_colors) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey50", linewidth = 0.4) +
      labs(x = "", y = expression(-log[10](italic(P)~"AD GWAS"))) +
      ggtitle(paste0(gene, " | ", cell, " | ", out_id,
                     " | PP.H4 = ", pph4_val)) +
      theme_bw() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 10, face = "bold"),
        axis.title = element_text(size = 9),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "none"
      )

    # Bottom panel: eQTL signal
    p_eqtl <- ggplot(regional_data, aes(x = pos, y = neglog10_p_eQTL, color = r2_bin)) +
      geom_point(size = 1.2, alpha = 0.8) +
      scale_color_manual(values = ld_colors, name = expression(r^2)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey50", linewidth = 0.4) +
      labs(x = "Chromosome position (bp)", y = expression(-log[10](italic(P)~"eQTL"))) +
      theme_bw() +
      theme(
        axis.title = element_text(size = 9),
        legend.position = "right",
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 7)
      )

    # Annotate lead SNP
    lead_row <- regional_data %>% filter(SNP == lead_snp)
    if (nrow(lead_row) > 0) {
      p_gwas <- p_gwas +
        geom_point(data = lead_row, aes(x = pos, y = neglog10_p_GWAS),
                   color = "black", size = 2.5, shape = 21, stroke = 1) +
        geom_text_repel(data = lead_row, aes(label = lead_snp),
                        size = 2.5, color = "black", nudge_y = 1)
      p_eqtl <- p_eqtl +
        geom_point(data = lead_row, aes(x = pos, y = neglog10_p_eQTL),
                   color = "black", size = 2.5, shape = 21, stroke = 1)
    }

    p_regional <- p_gwas / p_eqtl + plot_layout(guides = "collect")

    reg_pdf <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_Regional.pdf"))
    reg_png <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_Regional.png"))

    ggsave(reg_pdf, plot = p_regional, width = 7, height = 5, dpi = 300)
    ggsave(reg_png, plot = p_regional, width = 7, height = 5, dpi = 300, units = "in")
    cat("    [OK] Regional plot:", basename(reg_png), "\n")

    # 5.2.8 Combined panel (LocusCompare + Regional)
    p_combined <- p_locuscompare + p_regional +
      plot_layout(widths = c(1, 1.2), guides = "collect") +
      plot_annotation(
        title = paste0(gene, " - ", cell, " - ", out_id,
                       " - PP.H4 = ", pph4_val),
        theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
      )

    comb_pdf <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_Combined.pdf"))
    comb_png <- file.path(fig_dir, paste0(gene, "_", cell, "_", out_id, "_Combined.png"))

    ggsave(comb_pdf, plot = p_combined, width = 14, height = 6, dpi = 300)
    ggsave(comb_png, plot = p_combined, width = 14, height = 6, dpi = 300, units = "in")
    cat("    [OK] Combined panel:", basename(comb_png), "\n")
  }

  # Release eQTL memory for this cell type
  rm(eqtl_full); gc()
  cat(sprintf("\n  >> %s processing complete, memory released\n", cell))
}

# 6. Summary output
cat("\n")
cat("========================================\n")
cat("All done! Plotted", plot_count, "gene colocalization figures\n")
cat("Output directory:", fig_dir, "\n")
cat("========================================\n")

# Save summary table
summary_file <- file.path(fig_dir, "LocusCompare_Summary.csv")
write.csv(golden_unique, summary_file, row.names = FALSE)
cat("Summary table saved:", summary_file, "\n")
