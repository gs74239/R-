#!/usr/bin/env Rscript
################################################################################
#
# Module 0: GSE240688 Data Download and Preparation
# PCOS Granulosa Cell Single-cell RNA-seq
#
# Dataset Information:
# - GEO ID: GSE240688
# - Type: Single-cell RNA-seq
# - Tissue: Human granulosa cells
# - Samples: 3 PCOS vs 3 Control
# - Platform: Likely 10X Genomics or similar
# - Publication: Journal of Ovarian Research, 2024
# - Reference: Integrative metaprogram analysis reveals transcriptional 
#              dysregulation of oxidative stress response in PCOS
#
################################################################################

cat("\n")
cat("================================================================================\n")
cat("GSE240688 PCOS Single-cell Data Download\n")
cat("================================================================================\n\n")

# Load required packages
if (!requireNamespace("GEOquery", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  BiocManager::install("GEOquery")
}

library(GEOquery)

# Create directory
dir.create("data/GSE240688", showWarnings = FALSE, recursive = TRUE)

################################################################################
# Step 1: Download GEO metadata
################################################################################

cat("[Step 1/4] Downloading GEO metadata...\n")

tryCatch({
  # Get GSE series
  gse <- getGEO("GSE240688", GSEMatrix = TRUE, getGPL = FALSE)
  
  cat("  ✓ Metadata downloaded successfully\n\n")
  
  # Save metadata
  saveRDS(gse, "data/GSE240688/GSE240688_metadata.rds")
  
  # Extract sample information
  if (length(gse) > 0) {
    pdata <- pData(gse[[1]])
    write.csv(pdata, "data/GSE240688/sample_info.csv", row.names = FALSE)
    
    cat("Sample Information:\n")
    cat("  Total samples:", nrow(pdata), "\n")
    print(head(pdata[, 1:3]))
    cat("\n")
  }
  
}, error = function(e) {
  cat("  Note: GSE240688 may be very recent or have restricted access\n")
  cat("  Error:", conditionMessage(e), "\n\n")
})

################################################################################
# Step 2: Download supplementary files
################################################################################

cat("[Step 2/4] Downloading supplementary files...\n")

tryCatch({
  
  # Download supplementary files
  suppl <- getGEOSuppFiles("GSE240688", 
                           baseDir = "data",
                           makeDirectory = TRUE,
                           fetch_files = TRUE)
  
  cat("  ✓ Supplementary files downloaded\n\n")
  
  # List downloaded files
  files <- list.files("data/GSE240688", recursive = TRUE, full.names = TRUE)
  cat("Downloaded files:\n")
  for (f in files) {
    cat("  -", basename(f), "\n")
  }
  cat("\n")
  
}, error = function(e) {
  cat("  ⚠ Could not download supplementary files automatically\n")
  cat("  Error:", conditionMessage(e), "\n\n")
  
  cat("  MANUAL DOWNLOAD REQUIRED:\n")
  cat("  ----------------------------------------\n")
  cat("  1. Visit: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240688\n")
  cat("  2. Scroll to 'Supplementary file' section\n")
  cat("  3. Download all files to: data/GSE240688/\n")
  cat("  4. Expected files:\n")
  cat("     - GSE240688_RAW.tar (raw data)\n")
  cat("     - GSE240688_*_matrix.mtx.gz (count matrix)\n")
  cat("     - GSE240688_*_barcodes.tsv.gz (cell barcodes)\n")
  cat("     - GSE240688_*_features.tsv.gz (gene names)\n")
  cat("     OR\n")
  cat("     - GSE240688_*.h5 (HDF5 format)\n")
  cat("     OR\n")
  cat("     - GSE240688_*.rds (Seurat object)\n\n")
})

################################################################################
# Step 3: Check and extract files
################################################################################

cat("[Step 3/4] Checking file formats...\n")

files <- list.files("data/GSE240688", full.names = TRUE, recursive = TRUE)

# Identify file types
has_mtx <- any(grepl("\\.mtx", files, ignore.case = TRUE))
has_h5 <- any(grepl("\\.h5$", files, ignore.case = TRUE))
has_rds <- any(grepl("\\.rds$", files, ignore.case = TRUE))
has_tar <- any(grepl("\\.tar$", files, ignore.case = TRUE))
has_gz <- any(grepl("\\.gz$", files, ignore.case = TRUE))

cat("\nFile format detected:\n")
cat("  10X MTX format (.mtx):", ifelse(has_mtx, "✓ Yes", "✗ No"), "\n")
cat("  HDF5 format (.h5):", ifelse(has_h5, "✓ Yes", "✗ No"), "\n")
cat("  R object (.rds):", ifelse(has_rds, "✓ Yes", "✗ No"), "\n")
cat("  TAR archive (.tar):", ifelse(has_tar, "✓ Yes", "✗ No"), "\n")
cat("  Compressed (.gz):", ifelse(has_gz, "✓ Yes", "✗ No"), "\n\n")

# Extract tar if needed
if (has_tar) {
  cat("Extracting TAR archive...\n")
  tar_file <- files[grepl("\\.tar$", files)][1]
  untar(tar_file, exdir = "data/GSE240688/")
  cat("  ✓ Files extracted\n\n")
  
  # Update file list
  files <- list.files("data/GSE240688", full.names = TRUE, recursive = TRUE)
}

# Decompress gz files if needed
gz_files <- files[grepl("\\.gz$", files)]
if (length(gz_files) > 0 && !has_mtx) {
  cat("Decompressing files...\n")
  for (gz_file in gz_files) {
    R.utils::gunzip(gz_file, remove = FALSE, overwrite = TRUE)
  }
  cat("  ✓ Files decompressed\n\n")
}

################################################################################
# Step 4: Verify data structure
################################################################################

cat("[Step 4/4] Verifying data structure...\n")

# Re-check files
files <- list.files("data/GSE240688", full.names = TRUE, recursive = TRUE)

# Look for 10X format
mtx_files <- files[grepl("matrix\\.mtx", files, ignore.case = TRUE)]
barcode_files <- files[grepl("barcodes\\.tsv", files, ignore.case = TRUE)]
feature_files <- files[grepl("features\\.tsv|genes\\.tsv", files, ignore.case = TRUE)]

if (length(mtx_files) > 0 && length(barcode_files) > 0 && length(feature_files) > 0) {
  cat("\n✓ 10X Genomics format detected:\n")
  cat("  Matrix:", basename(mtx_files[1]), "\n")
  cat("  Barcodes:", basename(barcode_files[1]), "\n")
  cat("  Features:", basename(feature_files[1]), "\n\n")
  
  cat("Data is ready for analysis!\n")
  cat("Proceed to Module 1: Data Loading and QC\n\n")
  
} else if (length(files[grepl("\\.h5$", files)]) > 0) {
  h5_file <- files[grepl("\\.h5$", files)][1]
  cat("\n✓ HDF5 format detected:\n")
  cat("  File:", basename(h5_file), "\n\n")
  
  cat("Data is ready for analysis!\n")
  cat("Proceed to Module 1: Data Loading and QC\n\n")
  
} else if (length(files[grepl("\\.rds$", files)]) > 0) {
  rds_file <- files[grepl("\\.rds$", files)][1]
  cat("\n✓ Seurat object detected:\n")
  cat("  File:", basename(rds_file), "\n\n")
  
  cat("Data is ready for analysis!\n")
  cat("Proceed to Module 1: Data Loading and QC\n\n")
  
} else {
  cat("\n⚠ Could not identify standard single-cell format\n\n")
  cat("Available files:\n")
  for (f in files) {
    cat("  -", basename(f), "\n")
  }
  cat("\n")
  
  cat("NEXT STEPS:\n")
  cat("1. Check file formats manually\n")
  cat("2. If data is not available, consider alternative:\n")
  cat("   - PRJNA600740 (SRA database)\n")
  cat("   - Contact authors for data access\n")
  cat("   - Use pre-processed data from publication\n\n")
}

################################################################################
# Create data structure summary
################################################################################

summary_info <- data.frame(
  Item = c(
    "GEO ID",
    "Dataset Type",
    "Tissue",
    "Platform",
    "Expected Samples",
    "Publication",
    "Download Status",
    "Data Format",
    "Ready for Analysis"
  ),
  Value = c(
    "GSE240688",
    "Single-cell RNA-seq",
    "Human granulosa cells",
    "10X Genomics (likely)",
    "3 PCOS + 3 Control",
    "J Ovarian Res, 2024",
    ifelse(length(files) > 0, "Success", "Manual required"),
    ifelse(has_mtx, "10X MTX", 
           ifelse(has_h5, "HDF5",
                  ifelse(has_rds, "Seurat RDS", "Unknown"))),
    ifelse(has_mtx || has_h5 || has_rds, "Yes", "Check required")
  )
)

write.csv(summary_info, "data/GSE240688/download_summary.csv", row.names = FALSE)

cat("================================================================================\n")
cat("DOWNLOAD SUMMARY\n")
cat("================================================================================\n\n")

print(summary_info)

cat("\n================================================================================\n")
cat("IMPORTANT NOTES\n")
cat("================================================================================\n\n")

cat("1. If automatic download failed:\n")
cat("   - Dataset may be very recent (2024)\n")
cat("   - May require manual download from GEO\n")
cat("   - Check publication supplementary materials\n\n")

cat("2. Alternative data sources:\n")
cat("   - PRJNA600740: SRA database (single-cell)\n")
cat("   - Author contact: Check publication for data availability\n")
cat("   - Processed data: May be in supplementary files\n\n")

cat("3. Next steps:\n")
cat("   - If data downloaded: Run Module 1\n")
cat("   - If manual download needed: Follow instructions above\n")
cat("   - If data unavailable: Consider PRJNA600740 or contact authors\n\n")

cat("Download script completed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("================================================================================\n")