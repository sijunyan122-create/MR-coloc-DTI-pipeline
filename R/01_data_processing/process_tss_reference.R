BiocManager::install(c("rtracklayer", "GenomicRanges"))
library(data.table)
library(rtracklayer)
library(GenomicRanges)

anno <- fread("./data/reference/refTSS_v4.1_human_hg38_annotation.txt")
head(anno)
bed <- fread("./data/reference/refTSS_v4.1_human_coordinate.hg38.bed.txt")
head(bed)
# Merge the two files
tss_merged <- merge(
  bed,
  anno,
  by = "refTSS_ID",
  all.x = TRUE
)
head(tss_merged)

gr38 <- GRanges(
  seqnames = tss_merged$chromosome,
  ranges   = IRanges(
    start = tss_merged$start + 1,  # BED to GRanges (+1)
    end   = tss_merged$end
  ),
  strand = tss_merged$strand,
  refTSS_ID = tss_merged$refTSS_ID
)


chain_file <- "./data/reference/hg38ToHg19.over.chain"

chain <- import.chain(chain_file)

gr37_list <- liftOver(gr38, chain)
## Keep only successfully mapped entries
gr37 <- unlist(gr37_list)

## Convert back to data.frame
tss_37 <- data.frame(
  refTSS_ID = mcols(gr37)$refTSS_ID,
  chromosome = as.character(seqnames(gr37)),
  start = start(gr37) - 1,   # GRanges to BED (-1)
  end   = end(gr37),
  strand = as.character(strand(gr37))
)
final_tss <- merge(
  tss_37,
  tss_merged[, !c("chromosome", "start", "end", "strand")],
  by = "refTSS_ID",
  all.x = TRUE
)

head(final_tss)



ensembl37 <- useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl",
  GRCh = 37
)
## Extract unique gene symbols
genes <- final_tss %>%
  dplyr::filter(!is.na(Gene_symbol), Gene_symbol != "") %>%
  dplyr::pull(Gene_symbol) %>%
  unique()
gene_map <- getBM(
  attributes = c(
    "hgnc_symbol",
    "ensembl_gene_id",
    "gene_biotype",
    "chromosome_name",
    "start_position",
    "end_position"
  ),
  filters = "hgnc_symbol",
  values  = genes,
  mart    = ensembl37
)
# Merge back to final_tss
final_tss2 <- final_tss %>%
  dplyr::left_join(
    gene_map,
    by = c("Gene_symbol" = "hgnc_symbol")
  )

final_tss3 <- final_tss2 %>% filter(!is.na(chromosome_name) &  chromosome_name != "HG1308_PATCH")
fwrite(
  final_tss3,
  file = "./data/reference/refTSS_GRCh37_with_annotation.txt",
  sep = "\t"
)
