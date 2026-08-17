mr_ad_sig_res <- read.csv("MR_AD_Results/MR_AD_Golden_Hits_Filtered.csv")
golden_coloc_hits <- read.csv("MR_AD_Results/MR_Coloc_Golden_Hits_PPH4_0.7.csv")
mr_Endo_res <- read.csv("MR_AD_Results/MR_Endo_nonfilter_results.csv")
final_phewas_mr <- read.csv("MR_AD_Results/Final_Target_PheWAS_MR.csv")

# --- Figure 1: Heatmap ---

library(ComplexHeatmap)
library(dplyr)
library(tidyr)
library(circlize)
library(conflicted)
library(biomaRt)
conflicts_prefer(dplyr::first)

mart <- useMart(
  "ensembl",
  dataset = "hsapiens_gene_ensembl"
)
genes <- unique(mr_ad_sig_res$exposure)

gene_anno <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = genes,
  mart = mart
)

mr_ad_sig_res <- mr_ad_sig_res %>%
  left_join(
    gene_anno,
    by = c("exposure" = "ensembl_gene_id")
  )

mr_ad_sig_res[9,22] <- "CTD-2054N24.2"
mr_ad_sig_res[59,22] <- "RP11-72L22.1"
mr_ad_sig_res[61,22] <- "RP11-156P1.2"

# 1. Preprocess data (filter and sort)
plot_dat <- mr_ad_sig_res %>%
  mutate(
    column_id = paste(hgnc_symbol, cell_type, sep = "_"),
    log_fdr = -log10(fdr),
    direction = ifelse(b > 0, "+", "-")
  ) %>%
  arrange(cell_type, hgnc_symbol)

# 2. Build matrix
mat_fdr <- plot_dat %>%
  select(column_id, outcome, log_fdr) %>%
  pivot_wider(names_from = column_id, values_from = log_fdr) %>%
  column_to_rownames("outcome") %>%
  as.matrix()

mat_fdr[is.na(mat_fdr)] <- 0

mat_dir <- plot_dat %>%
  select(column_id, outcome, direction) %>%
  pivot_wider(names_from = column_id, values_from = direction) %>%
  column_to_rownames("outcome") %>%
  as.matrix()
mat_dir[is.na(mat_dir)] <- ""

# 3. Cell type color bar (replaces dendrogram)
col_info <- data.frame(column_id = colnames(mat_fdr)) %>%
  left_join(plot_dat %>% select(column_id, hgnc_symbol, cell_type) %>% distinct(), by = "column_id")

col_split <- col_info$cell_type
unique_types <- unique(col_split)
type_colors <- setNames(RColorBrewer::brewer.pal(max(3, length(unique_types)), "Set3")[1:length(unique_types)], unique_types)

top_anno <- HeatmapAnnotation(
  CellType = col_split,
  col = list(CellType = type_colors),
  show_annotation_name = FALSE,
  simple_anno_size = unit(0.4, "cm")
)

# 4. Plot
col_fun = colorRamp2(c(0, 1.3, 5, 10), c("#F5F5F5", "#FEE0D2", "#FB6A4A", "#CB181D"))

ht <- Heatmap(mat_fdr,
              name = "-log10(FDR)",
              col = col_fun,
              top_annotation = top_anno,
              column_split = col_split,
              column_labels = col_info$hgnc_symbol,

              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_order = c("AD_ieu_b_2", "AD_GCST90027158", "AD_GCST90449058"),

              rect_gp = gpar(col = "white", lwd = 1),

              cell_fun = function(j, i, x, y, width, height, fill) {
                val <- mat_fdr[i, j]
                if(val > 1.3) { # FDR < 0.05

                  stars <- case_when(
                    val > 3    ~ "\n*\n*\n*",
                    val > 2    ~ "*\n*",
                    val > 1.3  ~ "*",
                    TRUE       ~ ""
                  )

                  txt_col <- "black"

                  grid.text(mat_dir[i, j], x, y + unit(3.5, "mm"),
                            gp = gpar(fontsize = 13,
                                      fontface = "bold",
                                      col = txt_col))

                  grid.text(stars, x, y - unit(1, "mm"),
                            gp = gpar(fontsize = 10,
                                      fontface = "bold",
                                      col = txt_col,
                                      lineheight = 0.6))
                }
              },

              column_title = NULL,
              row_title = "AD Outcomes",
              column_names_gp = gpar(fontsize = 8, fontface = "italic"),
              column_names_rot = 90,
              column_gap = unit(1, "mm"),

              heatmap_legend_param = list(
                title = expression(-log[10](FDR)),
                title_gp = gpar(fontsize = 10, fontface = "bold"),
                labels_gp = gpar(fontsize = 8),
                grid_height = unit(1, "cm")
              ),

              border = TRUE,
              border_gp = gpar(col = "black", lwd = 0.5)
)

draw(ht, merge_legend = TRUE)

# --- Figure 2: Forest plot ---

library(forestploter)
library(dplyr)

# 1. Convert ID to Symbol
gene_map <- data.frame(
  symbol = c(
    "RIN3","BIN1","PICALM","CR1","JAZF1","GALNT6","SLC4A8","KNOP1","RABEP1","TP53INP1","LLGL1","TRAF3"
  ),
  ensg = c(
    "ENSG00000100599","ENSG00000136717","ENSG00000073921","ENSG00000203710","ENSG00000153814","ENSG00000139629","ENSG00000050438","ENSG00000103550","ENSG00000029725","ENSG00000164938","ENSG00000131899","ENSG00000131323"
  ),
  stringsAsFactors = FALSE
)

golden_coloc_hits_symbol <- golden_coloc_hits %>%
  left_join(gene_map, by = c("gene" = "ensg")) %>%
  mutate(gene_display = ifelse(!is.na(symbol), symbol, gene)) %>%
  mutate(cell_type = case_when(
    cell_type == "OPCs...COPs" ~ "OPCs",
    TRUE ~ cell_type
  )) %>%
  arrange(cell_type, gene_display)

# 2. Prepare forest plot data
plot_df <- golden_coloc_hits_symbol %>%
  mutate(
    stars = case_when(
      fdr < 0.001 ~ "***",
      fdr < 0.01  ~ "**",
      fdr < 0.05  ~ "*",
      TRUE ~ ""
    ),
    fdr_label = paste0(formatC(fdr, format = "e", digits = 2), " ", stars),

    ci_text = sprintf("%.2f (%.2f - %.2f)", or, or_lci95, or_uci95),

    # Extract corresponding PP.H4 value based on outcome
    PP.H4_val = case_when(
      outcome == "AD_ieu_b_2"       ~ PPH4_AD_1,
      outcome == "AD_GCST90027158"  ~ PPH4_AD_3,
      outcome == "AD_GCST90449058"  ~ PPH4_AD_4,
      TRUE ~ NA_real_
    ),
    PP.H4_label = sprintf("%.3f", PP.H4_val),

    `OR (95% CI)` = paste(rep(" ", 25), collapse = " ")
  )

# Build final table (replace Outcome with PP.H4)
res_df <- plot_df %>%
  select(
    Gene = gene_display,
    `Cell Type` = cell_type,
    SNP = nsnp,
    `OR (95% CI)`,
    `Odd Ratio` = ci_text,
    `FDR` = fdr_label,
    `PP.H4` = PP.H4_label
  )

# 3. Forest plot rendering
tm <- forest_theme(
  base_size = 10,
  ci_pch = 15,
  ci_col = "#C0392B",
  ci_fill = "#E74C3C",
  ci_alpha = 0.8,
  ci_lty = "solid",
  ci_lwd = 1.5,
  ci_Theight = 0.2,
  refline_gp = gpar(lwd = 1.2, lty = "dashed", col = "grey20"),
  core = list(
    bg_params = list(fill = c("white", "#f9f9f9"))
  ),
  header_gp = gpar(fontface = "bold", cex = 1.1)
)

# ci_column = 4 corresponds to `OR (95% CI)` position in res_df
p <- forest(res_df,
            est = plot_df$or,
            low = plot_df$or_lci95,
            upper = plot_df$or_uci95,
            ci_column = 4,
            ref_line = 1,
            xlim = c(min(plot_df$or_lci95, 0.5) * 0.9, max(plot_df$or_uci95, 1.5) * 1.1),
            theme = tm)

print(p)
ggsave(
  filename = "forest_plot.pdf",
  plot = p,
  width = 12,
  height = 8,
  dpi = 600,
  device = "pdf",
  limitsize = FALSE
)

# --- Figure 3: Heatmap (Endophenotypes) ---

library(ComplexHeatmap)
library(dplyr)
library(tidyr)
library(circlize)
library(forcats)

# 1.1 Category mapping
endo_categories <- c(
  # Biomarker
  "Alpha_Synuclein" = "Biomarker", "CSF_Abeta42" = "Biomarker", "CSF_pTau" = "Biomarker",
  "CSF_TAU" = "Biomarker", "GFAP" = "Biomarker", "NEFL" = "Biomarker",
  "Plasma_Abeta_Ratio" = "Biomarker", "Plasma_Abeta40" = "Biomarker",
  "Plasma_Abeta42" = "Biomarker", "sTREM2" = "Biomarker",
  "Cerebral_amyloid_deposition" = "Biomarker",

  # Imaging
  "Caudate_Volume" = "Imaging", "Cortical_Thickness" = "Imaging", "FC_Global_Mean" = "Imaging",
  "Functional_Conn" = "Imaging", "left_hippocampal_body" = "Imaging",
  "right_hippocampal_body" = "Imaging", "SC_Global_FA" = "Imaging",
  "Structural_Conn" = "Imaging", "Vascular_brain_injury" = "Imaging",
  "WM_Hyperintensity" = "Imaging", "WM_Integrity" = "Imaging",

  # Aging
  "GrimAge" = "Aging", "PhenoAge" = "Aging", "Telomere_Length" = "Aging",

  # Cognitive
  "Executive_Function" = "Cognitive", "Fluid_intelligence_score" = "Cognitive",
  "Intelligence" = "Cognitive", "Memory_Performance" = "Cognitive", "Neuroticism_score" = "Cognitive",
  "Disease_progression" = "Cognitive",
  "AAOS" = "Cognitive",
  "cognitive_impairment" = "Cognitive"
)

# 1.2 Data preprocessing: fill in missing exposures
all_outcomes <- unique(mr_Endo_res$outcome)

missing_exposures <- data.frame(
  exposure_name = c("Cerebral_amyloid_deposition",
                    "Disease_progression",
                    "AAOS",
                    "cognitive_impairment")
) %>%
  crossing(outcome = all_outcomes) %>%
  mutate(
    pval = NA, b = NA, Q_pval = NA, pval_pleio = NA, steiger_dir = NA,
    robust = "No IVs"
  )

plot_dat <- mr_Endo_res %>%
  distinct(exposure_name, outcome, .keep_all = TRUE) %>%
  mutate(
    q_pass = is.na(Q_pval) | Q_pval > 0.05,
    pleio_pass = is.na(pval_pleio) | pval_pleio > 0.05,
    steiger_pass = is.na(steiger_dir) | steiger_dir == TRUE,
    robust = ifelse(q_pass & pleio_pass & steiger_pass, "Pass", "Fail/Warning")
  ) %>%
  bind_rows(missing_exposures) %>%
  mutate(
    category = endo_categories[exposure_name],
    log_p = ifelse(is.na(pval), 0, -log10(pval)),
    direction = case_when(
      is.na(b) ~ "",
      b > 0 ~ "+",
      b < 0 ~ "-"
    )
  ) %>%
  mutate(robust = factor(robust, levels = c("Pass", "Fail/Warning", "No IVs"))) %>%
  arrange(category, robust, pval)

# 1.3 Build matrices
# P-value matrix
mat_p <- plot_dat %>%
  select(exposure_name, outcome, log_p) %>%
  pivot_wider(names_from = exposure_name, values_from = log_p) %>%
  filter(!is.na(outcome)) %>%
  column_to_rownames("outcome") %>%
  as.matrix()

# Direction matrix
mat_dir <- plot_dat %>%
  select(exposure_name, outcome, direction) %>%
  pivot_wider(names_from = exposure_name, values_from = direction) %>%
  filter(!is.na(outcome)) %>%
  column_to_rownames("outcome") %>%
  as.matrix()

# Fill NA in matrices
mat_p[is.na(mat_p)] <- 0
mat_dir[is.na(mat_dir)] <- ""

# Ensure annotation order matches matrix columns
current_columns <- colnames(mat_p)
col_categories <- endo_categories[current_columns]
col_robust <- plot_dat %>%
  filter(exposure_name %in% current_columns) %>%
  distinct(exposure_name, .keep_all = TRUE) %>%
  slice(match(current_columns, exposure_name)) %>%
  pull(robust)

# Define colors
cat_cols <- c("Biomarker" = "#637b31", "Imaging" = "#BEBADA", "Aging" = "#f1af3a", "Cognitive" = "#a82203")
robust_cols <- c("Pass" = "#8DD3C7", "Fail/Warning" = "#FB8072", "No IVs" = "#3fb1e3")

top_anno <- HeatmapAnnotation(
  Category = col_categories,
  Sensitivity = col_robust,
  col = list(Category = cat_cols, Sensitivity = robust_cols),
  show_annotation_name = TRUE,
  annotation_name_side = "left",
  simple_anno_size = unit(0.5, "cm")
)

# Final plot
ht <- Heatmap(mat_p,
              name = "-log10(P)",
              col = col_fun,
              top_annotation = top_anno,
              column_split = col_categories,
              column_title_gp = gpar(fontsize = 12, fontface = "bold"),
              column_gap = unit(2, "mm"),
              cluster_rows = FALSE,
              cluster_columns = FALSE,
              row_names_side = "left",
              column_names_gp = gpar(fontsize = 9),

              cell_fun = function(j, i, x, y, width, height, fill) {
                val <- mat_p[i, j]
                if(val > 1.3) { # FDR < 0.05

                  stars <- case_when(
                    val > 3    ~ "\n*\n*\n*",
                    val > 2    ~ "*\n*",
                    val > 1.3  ~ "*",
                    TRUE       ~ ""
                  )

                  txt_col <- "black"

                  grid.text(mat_dir[i, j], x, y + unit(3.5, "mm"),
                            gp = gpar(fontsize = 13,
                                      fontface = "bold",
                                      col = txt_col))

                  grid.text(stars, x, y - unit(1, "mm"),
                            gp = gpar(fontsize = 10,
                                      fontface = "bold",
                                      col = txt_col,
                                      lineheight = 0.6))
                }
              },
              rect_gp = gpar(col = "white", lwd = 0.8),
              border = TRUE)

draw(ht, merge_legend = TRUE)

# --- Figure 4: Manhattan plot ---

library(dplyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(scales)
conflicts_prefer(base::intersect)

# 1. Deep cleaning and noise removal
plot_data_clean <- final_phewas_mr %>%
  mutate(
    gene_cell = paste(exposure, cell_type, sep = "\n"),
    log10_fdr = -log10(fdr)
  ) %>%
  # Keep clinically relevant items
  dplyr::filter(
    str_detect(outcome, "(?i)|illness|disease|Treatment|Blood|pain|cancer|level|count|volume|pressure|Diabetes|Infarction|Atrial|arthritis|spondylitis|Still disease|connective tissue|Musculoskeletal|Gout|joint|Gonarthrosis|gonarthrosis|arthropathies|Spondylopathies|Alzheimer|Dementia|Depression|mental|nervous system|diabetes|retinopathy|insulin|hypertension|Hypertensive diseases|cardiovascular|vascular|heart|Blood pressure|iridocyclitis|retinal|choroid|iris|Lichen planus|Dermatitis|eczema|Alzheimer's disease")
  ) %>%
  # Remove administrative, geographic, lifestyle noise
  dplyr::filter(
    !str_detect(outcome, "(?i)PCT|Non-cancer|feelings|self_report|medication|GP was registered|speciality of consultant|Destinations|Source of admission|Grandchild|related to participant|spread used on bread|yogurt eaten|Ready meals|DIY|A levels|equivalent|Qualifications|doctor|drug|income|employment|job|diet|smoking|alcohol|injury|accident|transport|None of the above|social|reason|stopped smoking|KELA_REIMBURSEMENT|sexually transmitted|status|years|household|townsend|location|born in|Place of birth|Wheeze|lichen planus|ICD10|insulin|Never eat eggs, dairy, wheat, sugar: Wheat products|Mouth/teeth dental problems: Dentures|Interstitial lung disease endpoints|Risk taking|Presence of cardiac and vascular implants and grafts|Operation code|Methods|test|smoked|Mouth/teeth dental problems|Never")
  ) %>%
  # Remove purely procedural/record items
  dplyr::filter(
    !str_detect(outcome, "(?i)Operative procedures|note contents|completed|Why stopped|Former alcohol|Blood sample #")
  )


# 2. Clinical phenotype categorization and name simplification
plot_data_categorized <- plot_data_clean %>%
  mutate(
    clean_outcome = str_trim(str_split(outcome, " \\|\\| ") %>% sapply("[", 1)),

    trait_category = case_when(
      # 1. Neurological/Psychiatric
      str_detect(clean_outcome, "(?i)alzheimer|dementia|parkinson|stroke|brain|neuropathy|schizophrenia|depress|anxiety|bipolar|nerve|cognitive|sclerosis|migraine|mental|sleep|insomnia|nervous system") ~ "Neurological/Psychiatric",
      # 2. Cardiovascular
      str_detect(clean_outcome, "(?i)heart|cardio|coronary|artery|blood pressure|hypertension|atrial|vein|vascular|ischemic|angina|infarction|Hypertensive diseases") ~ "Cardiovascular",
      # 3. Immune/Inflammatory
      str_detect(clean_outcome, "(?i)immune|asthma|arthritis|lupus|crohn|colitis|psoriasis|autoimmune|allergy|rheumatoid|cellulitis|Still disease|connective tissue") ~ "Immune/Inflammatory",
      # 4. Metabolic/Endocrine
      str_detect(clean_outcome, "(?i)diabetes|obesity|lipid|cholesterol|thyroid|metabolic|glucose|bmi|weight|insulin|metabolism") ~ "Metabolic/Endocrine",
      # 5. Musculoskeletal
      str_detect(clean_outcome, "(?i)bone|muscle|spine|joint|fracture|osteoporosis|arthrosis|gout|back pain|spondylitis|Musculoskeletal|Gonarthrosis|gonarthrosis|arthropathies|Spondylopathies") ~ "Musculoskeletal",
      # 6. Ophthalmic/Dermatological
      str_detect(clean_outcome, "(?i)iridocyclitis|retinal|choroid|iris|Lichen planus|Dermatitis|eczema|retinopathy|eye|vision|skin") ~ "Ophthalmic/Dermatological",
      # 7. Cancer/Neoplasm
      str_detect(clean_outcome, "(?i)cancer|tumor|neoplasm|leukemia|lymphoma|melanoma|carcinoma") ~ "Cancer/Neoplasm",
      # 8. Gastrointestinal
      str_detect(clean_outcome, "(?i)liver|gastric|bowel|digestive|stomach|intestine|ulcer|hepatic|anal|colon") ~ "Gastrointestinal",
      # 9. Respiratory
      str_detect(clean_outcome, "(?i)lung|pulmonary|respiratory|copd|pneumonia|bronchitis|sputum") ~ "Respiratory",
      # 10. Genitourinary
      str_detect(clean_outcome, "(?i)kidney|renal|urinary|bladder|prostate|menstruation|uter|ovary|hysterectomy") ~ "Genitourinary",
      # 11. Infectious
      str_detect(clean_outcome, "(?i)infection|viral|bacterial|covid|sepsis|candidiasis") ~ "Infectious",
      # Fallback
      TRUE ~ "Other/Unclassified"
    )
  )

# 3. Core plotting: even distribution and jitter
global_y_max <- quantile(plot_data_categorized$log10_fdr, 0.999, na.rm = TRUE)
y_axis_upper_limit <-  4

# Process each significant gene-cell type pair
my_colors <- c(
  "Neurological/Psychiatric"   = "#8DD3C7",
  "Cardiovascular"             = "#BBE3DC",
  "Immune/Inflammatory"        = "#F57F72",
  "Metabolic/Endocrine"        = "#F5B5AD",
  "Ophthalmic/Dermatological"  = "#BEBCDF",
  "Cancer/Neoplasm"            = "#C4D9E9",
  "Musculoskeletal"            = "#edafda",
  "Gastrointestinal"           = "#FFE2Ce",
  "Respiratory"                = "#bcbd22",
  "Genitourinary"              = "#17becf",
  "Infectious"                 = "#003f5c",
  "Other/Unclassified"         = "#d3d3d3"
)

unique_groups <- c("ENSG00000136717\nMicroglia","ENSG00000153814\nMicroglia","ENSG00000131323\nInhibitory.neurons","ENSG00000164938\nMicroglia")
for (current_group in unique_groups) {

  # A. Filter data
  group_df <- plot_data_categorized %>%
    dplyr::filter(gene_cell == current_group) %>%
    mutate(
      direction_shape = ifelse(b > 0, 24, 25)
    )

  # B. Coordinate calculation
  category_width <- 200
  plot_ready <- group_df %>%
    arrange(trait_category, clean_outcome) %>%
    group_by(trait_category) %>%
    mutate(local_index = runif(n(), min = 0, max = category_width)) %>%
    ungroup() %>%
    mutate(
      trait_category = factor(trait_category, levels = names(my_colors)),
      group_id = as.numeric(trait_category),
      x_pos = local_index + (group_id - 1) * category_width
    )

  axis_data <- plot_ready %>%
    group_by(trait_category) %>%
    summarize(center = mean(x_pos), .groups = "drop")

  # C. Prepare labels
  label_df <- plot_ready %>%
    dplyr::filter(fdr < 0.05)

  # D. Core plot
  p <- ggplot(plot_ready, aes(x = x_pos, y = log10_fdr)) +
    geom_hline(yintercept = -log10(0.05), color = "red", linetype = "dashed", linewidth = 0.5) +

    geom_point(aes(
      fill = trait_category,
      color = trait_category,
      shape = direction_shape,
      size = abs(b),
      alpha = ifelse(fdr < 0.05, 1, 0.7)
    ), stroke = 0.2) +

    scale_shape_identity() +
    scale_size_continuous(range = c(0.8, 3.5)) +
    scale_alpha_identity() +
    scale_fill_manual(values = my_colors) +
    scale_color_manual(values = my_colors) +

    geom_text_repel(
      data = label_df,
      aes(label = clean_outcome),
      size = 3.0, fontface = "bold", color = "black",
      box.padding = 1.2, point.padding = 0.4,
      max.overlaps = Inf,
      segment.alpha = 0.4, bg.color = "white", bg.r = 0.1
    ) +

    scale_x_continuous(breaks = axis_data$center, labels = axis_data$trait_category, expand = c(0, 0)) +

    # E. Unified Y axis: values > 4 clustered at top
    scale_y_continuous(
      limits = c(0, 4.2),
      oob = scales::squish,
      breaks = c(0, 1, 1.3, 2, 3, 4),
      expand = expansion(mult = c(0, 0.05))
    ) +

    theme_classic() +
    labs(
      title = paste("PheWAS:", str_replace(current_group, "\n", " - ")),
      subtitle = "Triangles up (b > 0), Triangles down (b < 0) | Size mapped to abs(beta) | Values > 4 clustered at top",
      y = expression(-log[10](FDR)), x = NULL
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9, face = "bold"),
      legend.position = "none",
      panel.grid.major.y = element_line(color = "grey96", linewidth = 0.3)
    )

  # F. Save
  file_name <- paste0("MR_AD_Results/figures/Manhattan_Plots/",
                      str_replace_all(current_group, "\n|/", "_"), "_Standardized_Shapes.pdf")

  ggsave(file_name, p, width = 16, height = 8, device = cairo_pdf)
}

# --- Figure 5: Circos chord diagram ---

library(circlize)
library(dplyr)
library(ComplexHeatmap)
library(RColorBrewer)

# 1. Data preprocessing
conflicts_prefer(dplyr::first)

mart <- useMart(
  "ensembl",
  dataset = "hsapiens_gene_ensembl"
)
genes <- unique(mr_ad_sig_res$exposure)

gene_anno <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = genes,
  mart = mart
)

mr_ad_sig_res <- mr_ad_sig_res %>%
  left_join(
    gene_anno,
    by = c("exposure" = "ensembl_gene_id")
  )

mr_ad_sig_res[9,22] <- "CTD-2054N24.2"
mr_ad_sig_res[59,22] <- "RP11-72L22.1"
mr_ad_sig_res[61,22] <- "RP11-156P1.2"

# Assign stack level for each cell type per gene per outcome
plot_data_stacked <- mr_ad_sig_res %>%
  filter(!is.na(fdr)) %>%
  arrange(outcome_name, hgnc_symbol, cell_type) %>%
  group_by(outcome_name, hgnc_symbol) %>%
  mutate(stack_id = row_number()) %>%
  ungroup()

# Determine x positions for unique genes per outcome
gene_layout <- plot_data_stacked %>%
  distinct(outcome_name, hgnc_symbol) %>%
  group_by(outcome_name) %>%
  mutate(x_pos = row_number()) %>%
  ungroup()

# Merge coordinate info
plot_data_final <- plot_data_stacked %>%
  left_join(gene_layout, by = c("outcome_name", "hgnc_symbol"))

# Calculate max stack level for Y axis range
max_stack <- max(plot_data_final$stack_id)

# 2. Color definitions
fluo_yellow <- "#F1B656"
outcomes <- unique(plot_data_final$outcome_name)
col_outcome <- setNames(brewer.pal(min(length(outcomes), 8), "Set1"), outcomes)
cell_types <- unique(plot_data_final$cell_type)
col_cell <- setNames(colorRampPalette(brewer.pal(8, "Set3"))(length(cell_types)), cell_types)

# 3. Plot environment setup
circos.clear()
circos.par(
  gap.after = c(rep(5, length(outcomes)-1), 25),
  start.degree = 90,
  cell.padding = c(0, 0, 0, 0),
  track.margin = c(0.01, 0.01)
)
circos.initialize(factors = gene_layout$outcome_name, x = gene_layout$x_pos)

# 4. Draw tracks (outside to inside)
# Track 1 (outermost): gene names
circos.track(
  factors = gene_layout$outcome_name,
  x = gene_layout$x_pos,
  ylim = c(0, 1),
  panel.fun = function(x, y) {
    sector = CELL_META$sector.index
    sub_genes = gene_layout[gene_layout$outcome_name == sector, ]
    circos.text(
      sub_genes$x_pos - 0.5, 0.2,
      sub_genes$hgnc_symbol,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.6,
      font = 3
    )
  },
  track.height = 0.15,
  bg.border = NA
)

# Track 2 (middle): stacked cell type blocks
circos.track(
  factors = plot_data_final$outcome_name,
  x = plot_data_final$x_pos,
  ylim = c(0, max_stack),
  panel.fun = function(x, y) {
    sector = CELL_META$sector.index
    df = plot_data_final[plot_data_final$outcome_name == sector, ]
    for(i in seq_len(nrow(df))) {
      circos.rect(
        df$x_pos[i] - 0.85, df$stack_id[i] - 1,
        df$x_pos[i] - 0.15, df$stack_id[i],
        col = col_cell[df$cell_type[i]],
        border = "white", lwd = 0.3
      )
    }
  },
  track.height = 0.2,
  bg.border = NA
)

# Track 3 (inner): outcome color arc
circos.track(
  factors = gene_layout$outcome_name,
  ylim = c(0, 1),
  panel.fun = function(x, y) {
                circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1,
                col = col_outcome[CELL_META$sector.index], border = NA)
  },
  track.height = 0.02, bg.border = NA
)

# 5. Draw connecting links (shared genes across outcomes)
shared_genes <- plot_data_final %>%
  group_by(hgnc_symbol) %>%
  filter(n_distinct(outcome_name) > 1) %>%
  pull(hgnc_symbol) %>% unique()


for(g in shared_genes) {
  link_df <- gene_layout %>%
    filter(hgnc_symbol == g) %>%
    distinct(outcome_name, hgnc_symbol, .keep_all = TRUE)

  if(nrow(link_df) < 2) next

  combos <- combn(nrow(link_df), 2)
  for(i in 1:ncol(combos)) {
    idx1 <- combos[1, i]; idx2 <- combos[2, i]

    p1_center <- link_df$x_pos[idx1] - 0.5
    p2_center <- link_df$x_pos[idx2] - 0.5

    width_val <- 0.2

    circos.link(
      sector.index1 = link_df$outcome_name[idx1],
      point1 = c(p1_center - width_val, p1_center + width_val),
      sector.index2 = link_df$outcome_name[idx2],
      point2 = c(p2_center - width_val, p2_center + width_val),
      col = adjustcolor(fluo_yellow, alpha.f = 0.3),
      border = adjustcolor(fluo_yellow, alpha.f = 0.5),
      lwd = 0.5,
      h = 0.35,
      rou = 0.6
    )
  }
}

# 6. Add legend
lgd_cell = Legend(title = "Cell Type", at = names(col_cell),
                  legend_gp = gpar(fill = col_cell), ncol = 1)
lgd_outcome = Legend(title = "Outcome (Ring Color)", at = names(col_outcome),
                     legend_gp = gpar(fill = col_outcome))

draw(packLegend(lgd_cell, lgd_outcome), x = unit(0.95, "npc"), y = unit(0.5, "npc"), just = "right")

# --- Figure 6: SNP effect bubble plot ---

# 1. Load dependencies
library(dplyr)
library(vroom)
library(ggplot2)
library(tidyr)

# 2. Configuration and mapping dictionary
bryois_dir <- "bryois_merged_results/"

# 8 target brain cell types
cell_types <- c("Astrocytes", "Endothelial.cells", "Excitatory.neurons",
                "Inhibitory.neurons", "Microglia", "Oligodendrocytes",
                "OPCs...COPs", "Pericytes")

# 14 independent causal pairs from forest plot
target_pairs <- data.frame(
  Gene = c("KNOP1", "TRAF3",
           "BIN1", "JAZF1", "PICALM", "RABEP1", "RIN3", "TP53INP1",
           "KNOP1",
           "CR1", "GALNT6", "KNOP1", "LLGL1", "SLC4A8"),
  Target_SNP = c("rs8063310", "rs7158166",
                 "rs6733839", "rs4722758", "rs561655", "rs75367124", "rs12590654", "rs13255935",
                 "rs112324736",
                 "rs4562624", "rs3782473", "rs4780822", "rs67826234", "rs213238"),
  Causal_CellType = c("Inhibitory.neurons", "Inhibitory.neurons",
                      "Microglia", "Microglia", "Microglia", "Microglia", "Microglia", "Microglia",
                      "OPCs...COPs",
                      "Oligodendrocytes", "Oligodendrocytes", "Oligodendrocytes", "Oligodendrocytes", "Oligodendrocytes")
)

# Ensembl ID mapping
gene_map <- data.frame(
  symbol = c("RIN3","BIN1","PICALM","CR1","JAZF1","GALNT6",
             "SLC4A8","KNOP1","RABEP1","TP53INP1","LLGL1","TRAF3"),
  ensg = c("ENSG00000100599","ENSG00000136717","ENSG00000073921",
           "ENSG00000203710","ENSG00000153814","ENSG00000139629",
           "ENSG00000050438","ENSG00000103550","ENSG00000029725",
           "ENSG00000164938","ENSG00000131899","ENSG00000131323"),
  stringsAsFactors = FALSE
)

# 3. Translate Gene Symbol to Ensembl ID
cat("\n>>> Performing Gene ID conversion...\n")

target_pairs <- target_pairs %>%
  left_join(gene_map, by = c("Gene" = "symbol")) %>%
  filter(!is.na(ensg))

cat("    Conversion complete. Ensembl IDs attached to all target pairs.\n")

# 4. Cross-cell-type eQTL query loop
cross_cell_results <- data.frame()

for (ct in cell_types) {
  cat(">>> Querying cell type:", ct, "...\n")

  eqtl_path <- file.path(bryois_dir, ct, paste0(ct, "_clean_full_eQTL.csv.gz"))

  if (!file.exists(eqtl_path)) {
    cat("    !! File not found, skipping:", eqtl_path, "\n")
    next
  }

  # Read eQTL summary data for current cell type
  eqtl_data <- vroom(eqtl_path, show_col_types = FALSE)

  # Iterate over causal pairs identified in forest plot
  for (i in 1:nrow(target_pairs)) {
    sym  <- target_pairs$Gene[i]
    ensg <- target_pairs$ensg[i]
    s    <- target_pairs$Target_SNP[i]
    c_causal <- target_pairs$Causal_CellType[i]

    # Match eQTL data using Ensembl ID
    hit <- eqtl_data %>% filter(gene == ensg & SNP == s)

    if (nrow(hit) > 0) {
      temp <- data.frame(
        Gene = sym,
        Ensembl_ID = ensg,
        SNP = s,
        Causal_CellType = c_causal,
        Tested_CellType = ct,
        Beta = hit$beta[1],
        SE = hit$se[1],
        Pval = hit$pval[1]
      )
      cross_cell_results <- bind_rows(cross_cell_results, temp)
    }
  }
}

# 5. Post-processing and cell-type specificity bubble plot
cat("\n>>> Data extraction complete, generating cell-type specificity bubble plot...\n")

# Calculate -log10(P), tag target cell type
plot_df <- cross_cell_results %>%
  mutate(
    log10P = -log10(Pval),
    log10P = ifelse(log10P > 20, 20, log10P), # Truncate extreme P values
    Pair_Label = paste0(Gene, " (", SNP, ")"),
    Is_Target = ifelse(Tested_CellType == Causal_CellType, "*", "")
  )

# Sort Y axis to group genes by causal cell type
plot_df$Pair_Label <- factor(plot_df$Pair_Label,
                             levels = unique(plot_df$Pair_Label[order(plot_df$Causal_CellType)]))

# Draw bubble plot
p_bubble <- ggplot(plot_df, aes(x = Tested_CellType, y = Pair_Label)) +
  geom_point(aes(size = log10P, color = Beta)) +
  geom_text(aes(label = Is_Target), color = "black", size = 6, vjust = 0.5, hjust = 0.5) +
  scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = "eQTL Beta") +
  scale_size_continuous(range = c(1, 8), name = bquote(-log[10](P))) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "italic"),
    panel.grid.major = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  ) +
  labs(
    x = "Tested Cell Type (sc-eQTL)",
    y = "Gene & Lead SNP",
    title = "Cell-Type Specificity of Colocalized AD Signals"
  )

print(p_bubble)
ggsave("MR_AD_results/figures/CellType_Specificity_Bubble.pdf", plot = p_bubble, width = 10, height = 8, dpi = 600)

write.csv(cross_cell_results, "Cross_CellType_eQTL_Results.csv", row.names = FALSE)
cat("Done. Specificity data table and bubble plot saved.\n")
