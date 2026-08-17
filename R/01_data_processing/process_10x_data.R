untar("GSE243292_ADsnRNAseq_GEO.h5ad.gz", exdir = "GSE243292_ADsnRNAseq_GEO.h5ad.gz/GSE243292_ADsnRNAseq")

library(R.utils)
gunzip("GSE243292_ADsnRNAseq_GEO.h5ad.gz", overwrite = TRUE, remove = FALSE)

# Raw data directory
raw_dir <- "GSE243292_ADsnRNAseq_GEO.h5ad"

# List all files
files <- list.files(raw_dir, full.names = FALSE)

# Iterate through files
for (file in files) {

  # Process only gz files
  if (!grepl("\\.gz$", file)) next

  # Full file path
  file_path <- file.path(raw_dir, file)

  # Determine file type
  if (grepl("barcodes.tsv.gz$", file)) {
    file_type <- "barcodes.tsv.gz"
  } else if (grepl("features.tsv.gz$", file)) {
    file_type <- "features.tsv.gz"
  } else if (grepl("matrix.mtx.gz$", file)) {
    file_type <- "matrix.mtx.gz"
  } else {
    next
  }

  # Extract sample name (strip suffix)
  sample_name <- sub("_(barcodes.tsv.gz|features.tsv.gz|matrix.mtx.gz)$", "", file)

  # Sample folder (parent directory)
  parent_dir <- dirname(raw_dir)
  sample_folder <- file.path(parent_dir, sample_name)

  # Create if not exists
  if (!dir.exists(sample_folder)) {
    dir.create(sample_folder)
  }

  # Destination path
  dest_path <- file.path(sample_folder, file_type)

  # Copy file (preserve original)
  file.copy(file_path, dest_path, overwrite = TRUE)

  cat("Copied:", file, "->", dest_path, "\n")
}

cat("File organization complete! (originals preserved)\n")
