#!/usr/bin/env Rscript


library(Seurat)
library(SeuratObject)
library(SingleCellExperiment)
library(scDblFinder)
library(SummarizedExperiment)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)

# ==============================================================================
# Project configuration
# ==============================================================================

setwd("~/RE-Project/")

re_input_directories <- c(
  RE010_frontal = "010_frontal/filtered_feature_bc_matrix/",
  RE010_parietal = "010_parietal/filtered_feature_bc_matrix/",
  RE018 = "018/filtered_feature_bc_matrix/",
  RE020 = "020/filtered_feature_bc_matrix/",
  RE024 = "024/filtered_feature_bc_matrix/",
  RE025 = "025/filtered_feature_bc_matrix/"
)

preprocessing_output_root <- "Output/RE_preprocessing"

read_10x_seurat <- function(path, sample_name) {
  if (!dir.exists(path)) {
    stop("10X input directory not found for ", sample_name, ": ", path)
  }

  counts <- Read10X(path)

  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      stop(
        "Read10X returned multiple feature types, but 'Gene Expression' ",
        "was not found for sample: ", sample_name
      )
    }
  }

  CreateSeuratObject(
    counts = counts,
    project = sample_name,
    min.cells = 0,
    min.features = 0
  )
}


# ==============================================================================
# Helper functions
# ==============================================================================

# Retrieve a Seurat assay layer while maintaining compatibility with Seurat v5
get_assay_layer <- function(
    seurat_object,
    assay = "RNA",
    layer = "counts"
) {
  LayerData(
    object = seurat_object,
    assay = assay,
    layer = layer
  )
}

# Extract a random sample of non-zero values from a sparse matrix
sample_nonzero_values <- function(
    expression_matrix,
    maximum_values = 1000000,
    seed = 123
) {
  if (inherits(expression_matrix, "sparseMatrix")) {
    nonzero_values <- expression_matrix@x
  } else {
    nonzero_values <- expression_matrix[
      expression_matrix != 0
    ]
  }

  if (length(nonzero_values) == 0) {
    return(numeric(0))
  }

  set.seed(seed)

  number_to_sample <- min(
    length(nonzero_values),
    maximum_values
  )

  sample(
    nonzero_values,
    size = number_to_sample,
    replace = FALSE
  )
}

# Print a summary of the QC metrics
print_qc_summary <- function(
    seurat_object,
    sample_name,
    stage
) {
  cat("\n")
  cat("============================================================\n")
  cat("Sample:", sample_name, "\n")
  cat("Stage:", stage, "\n")
  cat("Cells:", ncol(seurat_object), "\n")
  cat("Genes:", nrow(seurat_object), "\n")

  cat(
    "Median nCount_RNA:",
    median(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Mean nCount_RNA:",
    mean(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Median nFeature_RNA:",
    median(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    "\n"
  )

  cat(
    "Mean nFeature_RNA:",
    mean(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    "\n"
  )

  if ("percent.mt" %in% colnames(seurat_object@meta.data)) {
    cat(
      "Median percent.mt:",
      median(
        seurat_object$percent.mt,
        na.rm = TRUE
      ),
      "\n"
    )

    cat(
      "Mean percent.mt:",
      mean(
        seurat_object$percent.mt,
        na.rm = TRUE
      ),
      "\n"
    )
  }

  cat("============================================================\n")
}

# Save QC violin and scatter plots
save_qc_plots <- function(
    seurat_object,
    sample_name,
    output_directory,
    file_prefix,
    point_size = 0
) {
  violin_plot <- VlnPlot(
    object = seurat_object,
    features = c(
      "nFeature_RNA",
      "nCount_RNA",
      "percent.mt"
    ),
    ncol = 3,
    pt.size = point_size
  )

  ggsave(
    filename = file.path(
      output_directory,
      paste0(file_prefix, "_QC.png")
    ),
    plot = violin_plot,
    width = 12,
    height = 6,
    dpi = 600
  )

  count_mito_plot <- FeatureScatter(
    object = seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "percent.mt"
  ) +
    theme(
      legend.position = "none"
    )

  count_feature_plot <- FeatureScatter(
    object = seurat_object,
    feature1 = "nCount_RNA",
    feature2 = "nFeature_RNA"
  ) +
    theme(
      legend.position = "none"
    )

  scatter_plot <- count_mito_plot + count_feature_plot

  ggsave(
    filename = file.path(
      output_directory,
      paste0(file_prefix, "_FeatureScatter.png")
    ),
    plot = scatter_plot,
    width = 12,
    height = 6,
    dpi = 600
  )
}

# ==============================================================================
# Function for QC, doublet detection, normalization, and HVG selection
# ==============================================================================

process_re_sample <- function(
    seurat_object,
    sample_name,
    output_root = "Output",
    minimum_features = 100,
    maximum_features = 10000,
    maximum_percent_mt = 5,
    minimum_counts = NULL,
    maximum_counts = NULL,
    number_variable_features = 2000,
    normalization_scale_factor = 10000,
    random_seed = 123,
    histogram_sample_size = 1000000
) {
  sample_output_directory <- file.path(
    output_root,
    sample_name
  )

  dir.create(
    sample_output_directory,
    recursive = TRUE,
    showWarnings = FALSE
  )

  DefaultAssay(seurat_object) <- "RNA"

  # Store the sample identity explicitly
  seurat_object$sample <- sample_name
  seurat_object$orig.ident <- sample_name

  # ---------------------------------------------------------------------------
  # Calculate mitochondrial percentage
  # ---------------------------------------------------------------------------

  mitochondrial_genes <- grep(
    pattern = "^MT-",
    x = rownames(seurat_object),
    value = TRUE
  )

  if (length(mitochondrial_genes) == 0) {
    warning(
      "No genes matching '^MT-' were found in sample ",
      sample_name,
      ". The gene identifiers may be Ensembl IDs or use a different format."
    )

    seurat_object$percent.mt <- 0
  } else {
    message(
      sample_name,
      ": ",
      length(mitochondrial_genes),
      " mitochondrial genes were identified."
    )

    seurat_object[["percent.mt"]] <- PercentageFeatureSet(
      object = seurat_object,
      features = mitochondrial_genes
    )
  }

  # ---------------------------------------------------------------------------
  # Save pre-QC summary and plots
  # ---------------------------------------------------------------------------

  print_qc_summary(
    seurat_object = seurat_object,
    sample_name = sample_name,
    stage = "Before QC filtering"
  )

  pre_qc_summary <- data.frame(
    sample = sample_name,
    stage = "Pre-QC",
    cells = ncol(seurat_object),
    genes = nrow(seurat_object),
    median_nCount_RNA = median(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    mean_nCount_RNA = mean(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    median_nFeature_RNA = median(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    mean_nFeature_RNA = mean(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    median_percent_mt = median(
      seurat_object$percent.mt,
      na.rm = TRUE
    ),
    mean_percent_mt = mean(
      seurat_object$percent.mt,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )

  save_qc_plots(
    seurat_object = seurat_object,
    sample_name = sample_name,
    output_directory = sample_output_directory,
    file_prefix = "01_PreQC",
    point_size = 0
  )

  # ---------------------------------------------------------------------------
  # Apply cell-level QC filtering
  # ---------------------------------------------------------------------------

  cells_before_qc <- ncol(seurat_object)

  keep_cells <- (
    seurat_object$nFeature_RNA > minimum_features &
      seurat_object$nFeature_RNA < maximum_features &
      seurat_object$percent.mt < maximum_percent_mt
  )

  if (!is.null(minimum_counts)) {
    keep_cells <- (
      keep_cells &
        seurat_object$nCount_RNA > minimum_counts
    )
  }

  if (!is.null(maximum_counts)) {
    keep_cells <- (
      keep_cells &
        seurat_object$nCount_RNA < maximum_counts
    )
  }

  keep_cells[is.na(keep_cells)] <- FALSE

  seurat_object <- subset(
    x = seurat_object,
    cells = colnames(seurat_object)[keep_cells]
  )

  cells_after_qc <- ncol(seurat_object)

  message(
    sample_name,
    ": ",
    cells_before_qc - cells_after_qc,
    " cells were removed by QC filtering."
  )

  if (cells_after_qc == 0) {
    stop(
      "No cells remained after QC filtering for sample: ",
      sample_name
    )
  }

  print_qc_summary(
    seurat_object = seurat_object,
    sample_name = sample_name,
    stage = "After QC filtering"
  )

  # ---------------------------------------------------------------------------
  # Detect doublets with scDblFinder
  # ---------------------------------------------------------------------------

  set.seed(random_seed)

  single_cell_experiment <- as.SingleCellExperiment(
    seurat_object,
    assay = "RNA"
  )

  single_cell_experiment <- scDblFinder(
    single_cell_experiment
  )

  doublet_results <- data.frame(
    cell = colnames(single_cell_experiment),
    scDblFinder.score = colData(
      single_cell_experiment
    )$scDblFinder.score,
    scDblFinder.class = colData(
      single_cell_experiment
    )$scDblFinder.class,
    stringsAsFactors = FALSE
  )

  rownames(doublet_results) <- doublet_results$cell

  # Confirm that the cells are in exactly the same order
  stopifnot(
    identical(
      rownames(doublet_results),
      colnames(seurat_object)
    )
  )

  seurat_object$scDblFinder.score <-
    doublet_results$scDblFinder.score

  seurat_object$scDblFinder.class <-
    doublet_results$scDblFinder.class

  write.table(
    x = doublet_results,
    file = file.path(
      sample_output_directory,
      "02_scDblFinder_results.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = TRUE,
    row.names = FALSE
  )

  doublet_classification_counts <- table(
    doublet_results$scDblFinder.class
  )

  write.table(
    x = as.data.frame(doublet_classification_counts),
    file = file.path(
      sample_output_directory,
      "02_scDblFinder_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = TRUE,
    row.names = FALSE
  )

  singlet_cells <- rownames(doublet_results)[
    doublet_results$scDblFinder.class == "singlet"
  ]

  cells_before_doublet_filtering <- ncol(seurat_object)

  seurat_object <- subset(
    x = seurat_object,
    cells = singlet_cells
  )

  cells_after_doublet_filtering <- ncol(seurat_object)

  message(
    sample_name,
    ": ",
    cells_before_doublet_filtering -
      cells_after_doublet_filtering,
    " predicted doublets were removed."
  )

  if (cells_after_doublet_filtering == 0) {
    stop(
      "No singlets remained after doublet removal for sample: ",
      sample_name
    )
  }

  print_qc_summary(
    seurat_object = seurat_object,
    sample_name = sample_name,
    stage = "After doublet removal"
  )

  # ---------------------------------------------------------------------------
  # Save post-QC plots
  # ---------------------------------------------------------------------------

  save_qc_plots(
    seurat_object = seurat_object,
    sample_name = sample_name,
    output_directory = sample_output_directory,
    file_prefix = "03_PostQC",
    point_size = 0
  )

  # ---------------------------------------------------------------------------
  # Normalize expression data
  # ---------------------------------------------------------------------------

  seurat_object <- NormalizeData(
    object = seurat_object,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = normalization_scale_factor,
    verbose = FALSE
  )

  # ---------------------------------------------------------------------------
  # Plot expression distributions
  # ---------------------------------------------------------------------------

  raw_count_matrix <- get_assay_layer(
    seurat_object = seurat_object,
    assay = "RNA",
    layer = "counts"
  )

  normalized_matrix <- get_assay_layer(
    seurat_object = seurat_object,
    assay = "RNA",
    layer = "data"
  )

  raw_expression_values <- sample_nonzero_values(
    expression_matrix = raw_count_matrix,
    maximum_values = histogram_sample_size,
    seed = random_seed
  )

  normalized_expression_values <- sample_nonzero_values(
    expression_matrix = normalized_matrix,
    maximum_values = histogram_sample_size,
    seed = random_seed
  )

  png(
    filename = file.path(
      sample_output_directory,
      "04_Expression_distributions.png"
    ),
    width = 6000,
    height = 3000,
    res = 600
  )

  par(
    mfrow = c(1, 2),
    mar = c(5, 4, 4, 2) + 0.1
  )

  hist(
    raw_expression_values,
    breaks = 100,
    main = "Raw non-zero expression",
    xlab = "Raw count"
  )

  hist(
    normalized_expression_values,
    breaks = 100,
    main = "Log-normalized non-zero expression",
    xlab = "Log-normalized expression"
  )

  dev.off()

  # ---------------------------------------------------------------------------
  # Identify highly variable features
  # ---------------------------------------------------------------------------

  seurat_object <- FindVariableFeatures(
    object = seurat_object,
    assay = "RNA",
    selection.method = "vst",
    nfeatures = number_variable_features,
    verbose = FALSE
  )

  top_variable_features <- head(
    VariableFeatures(seurat_object),
    10
  )

  variable_feature_plot <- VariableFeaturePlot(
    seurat_object
  )

  labeled_variable_feature_plot <- LabelPoints(
    plot = variable_feature_plot,
    points = top_variable_features,
    repel = TRUE
  )

  combined_variable_feature_plot <-
    variable_feature_plot +
    labeled_variable_feature_plot

  ggsave(
    filename = file.path(
      sample_output_directory,
      "05_Variable_features.png"
    ),
    plot = combined_variable_feature_plot,
    width = 12,
    height = 6,
    dpi = 600
  )

  write.table(
    x = data.frame(
      gene = VariableFeatures(seurat_object),
      rank = seq_along(
        VariableFeatures(seurat_object)
      )
    ),
    file = file.path(
      sample_output_directory,
      "05_Variable_features.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = TRUE,
    row.names = FALSE
  )

  # ---------------------------------------------------------------------------
  # Save the final QC summary
  # ---------------------------------------------------------------------------

  post_qc_summary <- data.frame(
    sample = sample_name,
    stage = "Post-QC and doublet removal",
    cells = ncol(seurat_object),
    genes = nrow(seurat_object),
    median_nCount_RNA = median(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    mean_nCount_RNA = mean(
      seurat_object$nCount_RNA,
      na.rm = TRUE
    ),
    median_nFeature_RNA = median(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    mean_nFeature_RNA = mean(
      seurat_object$nFeature_RNA,
      na.rm = TRUE
    ),
    median_percent_mt = median(
      seurat_object$percent.mt,
      na.rm = TRUE
    ),
    mean_percent_mt = mean(
      seurat_object$percent.mt,
      na.rm = TRUE
    ),
    predicted_doublets = (
      cells_before_doublet_filtering -
        cells_after_doublet_filtering
    ),
    stringsAsFactors = FALSE
  )

  qc_summary <- bind_rows(
    pre_qc_summary,
    post_qc_summary
  )

  write.table(
    x = qc_summary,
    file = file.path(
      sample_output_directory,
      "00_QC_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = TRUE,
    row.names = FALSE
  )

  # Remove temporary objects
  rm(
    single_cell_experiment,
    raw_count_matrix,
    normalized_matrix,
    raw_expression_values,
    normalized_expression_values
  )

  gc()

  return(seurat_object)
}

# ==============================================================================
# Read the raw RE samples
# ==============================================================================

re_datasets <- lapply(
  names(re_input_directories),
  function(sample_name) {
    message("Reading raw RE sample: ", sample_name)
    read_10x_seurat(
      path = re_input_directories[[sample_name]],
      sample_name = sample_name
    )
  }
)

names(re_datasets) <- names(re_input_directories)

# ==============================================================================
# Process each RE sample independently
# ==============================================================================

processed_re_datasets <- lapply(
  names(re_datasets),
  function(sample_name) {
    process_re_sample(
      seurat_object = re_datasets[[sample_name]],
      sample_name = sample_name,
      output_root = preprocessing_output_root,
      minimum_features = 100,
      maximum_features = 10000,
      maximum_percent_mt = 5,
      minimum_counts = NULL,
      maximum_counts = NULL,
      number_variable_features = 2000,
      normalization_scale_factor = 10000,
      random_seed = 123,
      histogram_sample_size = 1000000
    )
  }
)

names(processed_re_datasets) <- names(re_datasets)

# ==============================================================================
# Restore each processed sample as an individual object
# ==============================================================================

list2env(
  processed_re_datasets,
  envir = .GlobalEnv
)

# ==============================================================================
# Save processed objects
# ==============================================================================

dir.create(
  file.path(preprocessing_output_root, "Processed_objects"),
  recursive = TRUE,
  showWarnings = FALSE
)

for (sample_name in names(processed_re_datasets)) {
  saveRDS(
    object = processed_re_datasets[[sample_name]],
    file = file.path(
      file.path(preprocessing_output_root, "Processed_objects"),
      paste0(
        sample_name,
        "_processed.rds"
      )
    )
  )
}

saveRDS(
  object = processed_re_datasets,
  file = file.path(preprocessing_output_root, "Processed_objects", "RE_processed_datasets.rds")
)

# ==============================================================================
# Create a combined preprocessing summary
# ==============================================================================

qc_summary_files <- file.path(
  preprocessing_output_root,
  names(processed_re_datasets),
  "00_QC_summary.tsv"
)

combined_qc_summary <- bind_rows(
  lapply(
    qc_summary_files,
    function(summary_file) {
      read.delim(
        summary_file,
        stringsAsFactors = FALSE
      )
    }
  )
)

write.table(
  x = combined_qc_summary,
  file = file.path(preprocessing_output_root, "Combined_QC_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = TRUE,
  row.names = FALSE
)

print(combined_qc_summary)