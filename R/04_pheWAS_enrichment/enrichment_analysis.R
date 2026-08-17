# Install required packages
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE"))

# Load packages
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

gene_list <- c("RIN3", "BIN1", "PICALM", "CR1", "JAZF1", "GALNT6",
               "SLC4A8", "KNOP1", "RABEP1", "TP53INP1", "LLGL1", "TRAF3")

gene_map <- data.frame(
  symbol = c(
    "RIN3","BIN1","PICALM","CR1","JAZF1","GALNT6","SLC4A8","KNOP1","RABEP1","TP53INP1","LLGL1","TRAF3"
  ),
  ensg = c(
    "ENSG00000100599","ENSG00000136717","ENSG00000073921","ENSG00000203710","ENSG00000153814","ENSG00000139629","ENSG00000050438","ENSG00000103550","ENSG00000029725","ENSG00000164938","ENSG00000131899","ENSG00000131323"
  ),
  stringsAsFactors = FALSE
)

egene <- gene_map[,1]
mr_genes <- egene

# Gene ID conversion (Symbol -> ENTREZID)
gene_entrez <- bitr(mr_genes, fromType = "SYMBOL",
                    toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# GO enrichment
go_res <- enrichGO(gene = gene_entrez$ENTREZID,
                  OrgDb = org.Hs.eg.db,
                  ont = "ALL",
                  pAdjustMethod = "BH",
                  pvalueCutoff = 0.05,
                  qvalueCutoff = 0.05,
                  readable = TRUE)

head(go_res)

# Bar plot
barplot(go_res,
        split = "ONTOLOGY") +
  facet_grid(ONTOLOGY ~ ., scales = "free") +
  ggtitle("GO Enrichment Barplot") +
  theme(plot.title = element_text(hjust = 0.5))

barplot(go_res,
        showCategory = 10,
        x = "GeneRatio",
        split = "ONTOLOGY") +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  ggtitle("GO Enrichment Barplot") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.y = element_text(size = 9),
    strip.text.y = element_text(angle = 0, face = "bold"),
    panel.spacing = unit(0.5, "lines")
  ) +
  scale_fill_gradient(low = "blue", high = "lightblue")


library(org.Hs.eg.db)
library(AnnotationDbi)

# Extract background genes for first GO term
go_id <- go_res$ID[1]

bg_genes <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = go_id,
  keytype = "GOALL",
  columns = "SYMBOL"
)

bg_genes <- bg_genes %>%
  filter(EVIDENCEALL %in% c("IDA", "TAS")) %>%
  distinct(SYMBOL, .keep_all = TRUE)

# KEGG enrichment
kk <- enrichKEGG(gene = gene_entrez$ENTREZID,
                 organism = "hsa",
                 pAdjustMethod = "BH",
                 pvalueCutoff = 0.05)

head(kk)

# Dot plot
dotplot(kk, showCategory=15) +
  ggtitle("KEGG Pathway Enrichment") +
  theme(plot.title = element_text(hjust = 0.5))

# Reactome enrichment
library(ReactomePA)
reactome <- enrichPathway(gene = gene_entrez$ENTREZID,
                          organism = "human",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          readable = TRUE)

head(as.data.frame(go_res))
head(as.data.frame(kk))
head(as.data.frame(reactome))

# Visualization
if (nrow(go_res) > 0) dotplot(go_res, showCategory = 10)
if (nrow(kk) > 0) dotplot(kk, showCategory = 10)
