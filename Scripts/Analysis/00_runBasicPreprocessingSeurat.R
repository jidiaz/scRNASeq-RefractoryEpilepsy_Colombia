#!/usr/bin/env Rscript

library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)
library(ggplot2)
library(patchwork)
library(dplyr)

setwd("~/RE-Project/")

# Sample paths
sample_paths <- c(
  RE010_frontal = "010_frontal/filtered_feature_bc_matrix/",
  RE010_parietal = "010_parietal/filtered_feature_bc_matrix/",
  RE018 = "018/filtered_feature_bc_matrix/",
  RE020 = "020/filtered_feature_bc_matrix/",
  RE024 = "024/filtered_feature_bc_matrix/",
  RE025 = "025/filtered_feature_bc_matrix/"
)

output_dir <- "Output/RE_preprocessing"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Save basic QC plots
save_qc_plots <- function(obj, folder, name) {
  p1 <- VlnPlot(
    obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3,
    pt.size = 0
  )

  ggsave(
    file.path(folder, paste0(name, "_QC.png")),
    p1,
    width = 12,
    height = 6,
    dpi = 600
  )

  p2 <- FeatureScatter(obj, "nCount_RNA", "percent.mt")
  p3 <- FeatureScatter(obj, "nCount_RNA", "nFeature_RNA")

  ggsave(
    file.path(folder, paste0(name, "_scatter.png")),
    p2 + p3,
    width = 12,
    height = 6,
    dpi = 600
  )
}

# Process one sample
process_sample <- function(path, sample_name) {

  cat("\nProcessing:", sample_name, "\n")

  sample_dir <- file.path(output_dir, sample_name)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  # Read count matrix
  counts <- Read10X(path)

  if (is.list(counts)) {
    counts <- counts[["Gene Expression"]]
  }

  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_name,
    min.cells = 0,
    min.features = 0
  )

  obj$sample <- sample_name
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

  # Summary before filtering
  pre_summary <- data.frame(
    sample = sample_name,
    stage = "Pre-QC",
    cells = ncol(obj),
    genes = nrow(obj),
    median_counts = median(obj$nCount_RNA),
    median_features = median(obj$nFeature_RNA),
    median_percent_mt = median(obj$percent.mt)
  )

  save_qc_plots(obj, sample_dir, "01_PreQC")

  # Filter low-quality cells
  obj <- subset(
    obj,
    subset = nFeature_RNA > 100 &
      nFeature_RNA < 10000 &
      percent.mt < 5
  )

  cat("Cells after QC:", ncol(obj), "\n")

  # Detect doublets
  set.seed(123)

  sce <- as.SingleCellExperiment(obj)
  sce <- scDblFinder(sce)

  obj$scDblFinder.score <- sce$scDblFinder.score
  obj$scDblFinder.class <- sce$scDblFinder.class

  doublet_results <- data.frame(
    cell = colnames(obj),
    score = obj$scDblFinder.score,
    class = obj$scDblFinder.class
  )

  write.table(
    doublet_results,
    file.path(sample_dir, "02_scDblFinder_results.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  n_doublets <- sum(obj$scDblFinder.class == "doublet")

  obj <- subset(
    obj,
    subset = scDblFinder.class == "singlet"
  )

  cat("Doublets removed:", n_doublets, "\n")
  cat("Final cells:", ncol(obj), "\n")

  save_qc_plots(obj, sample_dir, "03_PostQC")

  # Normalize data and find variable genes
  obj <- NormalizeData(
    obj,
    verbose = FALSE
  )

  obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )

  variable_genes <- data.frame(
    gene = VariableFeatures(obj)
  )

  write.table(
    variable_genes,
    file.path(sample_dir, "04_variable_genes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  p4 <- VariableFeaturePlot(obj)

  top10 <- head(
    VariableFeatures(obj),
    10
  )

  p5 <- LabelPoints(
    p4,
    points = top10,
    repel = TRUE
  )

  ggsave(
    file.path(sample_dir, "04_variable_genes.png"),
    p5,
    width = 8,
    height = 6,
    dpi = 600
  )

  # Final summary
  post_summary <- data.frame(
    sample = sample_name,
    stage = "Post-QC",
    cells = ncol(obj),
    genes = nrow(obj),
    median_counts = median(obj$nCount_RNA),
    median_features = median(obj$nFeature_RNA),
    median_percent_mt = median(obj$percent.mt),
    predicted_doublets = n_doublets
  )

  qc_summary <- bind_rows(
    pre_summary,
    post_summary
  )

  write.table(
    qc_summary,
    file.path(sample_dir, "00_QC_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  saveRDS(
    obj,
    file.path(
      sample_dir,
      paste0(sample_name, "_processed.rds")
    )
  )

  return(obj)
}

# Process all samples
processed_samples <- list()

for (sample_name in names(sample_paths)) {

  processed_samples[[sample_name]] <- process_sample(
    sample_paths[[sample_name]],
    sample_name
  )
}

# Save all processed objects
saveRDS(
  processed_samples,
  file.path(
    output_dir,
    "RE_processed_datasets.rds"
  )
)

# Combine QC summaries
summary_files <- file.path(
  output_dir,
  names(sample_paths),
  "00_QC_summary.tsv"
)

combined_summary <- bind_rows(
  lapply(
    summary_files,
    read.delim
  )
)

write.table(
  combined_summary,
  file.path(
    output_dir,
    "Combined_QC_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(combined_summary)