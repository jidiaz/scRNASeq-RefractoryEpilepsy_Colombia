#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(sva)
  library(data.table)
  library(ggplot2)
})

# ==============================================================================
# Exploratory ComBat-seq correction for glial pseudobulk counts
# ==============================================================================
#
# Input:
#   A combined raw pseudobulk count matrix produced by the previous pipeline step.
#
# Output:
#   - Raw count matrix after basic validation
#   - ComBat-seq exploratory corrected count matrix
#   - Metadata inferred from column names
#   - PCA coordinates and variance explained
#   - Four PCA figures:
#       1. Before correction, colored by biological group
#       2. After correction, colored by biological group
#       3. Before correction, colored by cell type
#       4. After correction, colored by cell type
#
# IMPORTANT:
#   In the current design, RE status is inferred from sample names beginning
#   with "RE". Consequently, Dataset and Group are perfectly confounded:
#   all RE samples belong to the RE dataset and all controls belong to the
#   external control dataset. The corrected matrix produced here is intended
#   for exploratory assessment of batch structure. It should not automatically
#   replace raw counts in differential-expression testing.
# ==============================================================================

# ==============================================================================
# User configuration
# ==============================================================================

default_input_file <- "DEA-RECellTypes/Output/Pseudobulk/Glia/glia_combined_pseudobulk_counts.tsv"
default_output_directory <- "DEA-RECellTypes/Output/ComBatSeq/Glia"
default_output_prefix <- "glia"

expected_cell_types <- c("Astrocytes", "Microglial.cells", "Oligodendrocytes", "OPC")

# Cell-type aliases allow the script to recognize either the exact annotation
# label or the simplified labels used in output matrices.
cell_type_aliases <- list(
  Astrocytes = c("Astrocytes", "astrocytes"),
  Microglial.cells = c(
    "Microglial.cells",
    "microglial.cells",
    "microglial"
  ),
  Oligodendrocytes = c(
    "Oligodendrocytes",
    "oligodendrocytes"
  ),
  OPC = c("OPC", "opc")
)

# ==============================================================================
# Command-line arguments
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1) {
  args[1]
} else {
  default_input_file
}

output_directory <- if (length(args) >= 2) {
  args[2]
} else {
  default_output_directory
}

output_prefix <- if (length(args) >= 3) {
  args[3]
} else {
  default_output_prefix
}

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

output_base <- file.path(
  output_directory,
  output_prefix
)

# ==============================================================================
# Helper functions
# ==============================================================================

read_pseudobulk_matrix <- function(filename) {
  if (!file.exists(filename)) {
    stop(
      "Pseudobulk matrix not found: ",
      filename
    )
  }

  extension <- tolower(
    tools::file_ext(filename)
  )

  if (extension == "csv") {
    count_table <- fread(
      filename,
      data.table = FALSE,
      check.names = FALSE
    )
  } else {
    count_table <- fread(
      filename,
      sep = "\t",
      data.table = FALSE,
      check.names = FALSE
    )
  }

  if (!"Gene" %in% colnames(count_table)) {
    stop(
      "The pseudobulk matrix must contain a column named 'Gene'."
    )
  }

  genes <- trimws(
    as.character(count_table$Gene)
  )

  if (
    anyNA(genes) ||
      any(genes == "")
  ) {
    stop(
      "Missing or empty gene identifiers were detected."
    )
  }

  if (anyDuplicated(genes)) {
    duplicated_genes <- unique(
      genes[duplicated(genes)]
    )

    stop(
      "Duplicated gene identifiers were detected. Examples: ",
      paste(
        head(duplicated_genes, 10),
        collapse = ", "
      )
    )
  }

  count_table$Gene <- NULL

  count_matrix <- as.matrix(
    count_table
  )

  rownames(count_matrix) <- genes

  if (!is.numeric(count_matrix)) {
    stop(
      "The pseudobulk matrix contains non-numeric values."
    )
  }

  if (anyNA(count_matrix)) {
    stop(
      "The pseudobulk matrix contains missing values."
    )
  }

  if (any(count_matrix < 0)) {
    stop(
      "The pseudobulk matrix contains negative values."
    )
  }

  if (
    any(
      abs(
        count_matrix -
          round(count_matrix)
      ) > 1e-8
    )
  ) {
    stop(
      "ComBat_seq requires raw integer counts, but non-integer values were found."
    )
  }

  count_matrix <- round(
    count_matrix
  )

  storage.mode(count_matrix) <- "integer"

  if (is.null(colnames(count_matrix))) {
    stop(
      "The pseudobulk matrix does not contain sample-column names."
    )
  }

  if (anyDuplicated(colnames(count_matrix))) {
    stop(
      "Duplicated pseudobulk sample columns were detected."
    )
  }

  count_matrix
}

extract_sample_and_cell_type <- function(column_names) {
  recognized_suffixes <- unique(
    unlist(
      cell_type_aliases,
      use.names = FALSE
    )
  )

  recognized_suffixes <- recognized_suffixes[
    order(
      nchar(recognized_suffixes),
      decreasing = TRUE
    )
  ]

  parsed_records <- lapply(
    column_names,
    function(column_name) {
      matching_suffix <- recognized_suffixes[
        vapply(
          recognized_suffixes,
          function(suffix) {
            endsWith(
              tolower(column_name),
              paste0(
                "-",
                tolower(suffix)
              )
            )
          },
          logical(1)
        )
      ]

      if (length(matching_suffix) == 0) {
        stop(
          "Could not identify the cell-type suffix in column: ",
          column_name,
          ". Expected one of: ",
          paste(
            recognized_suffixes,
            collapse = ", "
          )
        )
      }

      matched_alias <- matching_suffix[1]

      sample_name <- substr(
        column_name,
        1,
        nchar(column_name) -
          nchar(matched_alias) -
          1
      )

      canonical_cell_type <- names(
        cell_type_aliases
      )[
        vapply(
          cell_type_aliases,
          function(aliases) {
            tolower(matched_alias) %in%
              tolower(aliases)
          },
          logical(1)
        )
      ][1]

      data.frame(
        SampleCellType = column_name,
        Sample = sample_name,
        CellType = canonical_cell_type,
        stringsAsFactors = FALSE
      )
    }
  )

  do.call(
    rbind,
    parsed_records
  )
}

create_metadata <- function(column_names) {
  metadata <- extract_sample_and_cell_type(
    column_names
  )

  metadata$Group <- ifelse(
    grepl(
      "^RE",
      metadata$Sample,
      ignore.case = TRUE
    ),
    "RE",
    "Control"
  )

  metadata$Dataset <- ifelse(
    metadata$Group == "RE",
    "RE_dataset",
    "HCA_SCNNC_control"
  )

  # Dataset is used as the known batch variable.
  metadata$Batch <- metadata$Dataset

  metadata$Group <- factor(
    metadata$Group,
    levels = c(
      "Control",
      "RE"
    )
  )

  metadata$Dataset <- factor(
    metadata$Dataset
  )

  metadata$Batch <- factor(
    metadata$Batch
  )

  metadata$CellType <- factor(
    metadata$CellType,
    levels = expected_cell_types
  )

  rownames(metadata) <- metadata$SampleCellType

  metadata
}

write_count_matrix <- function(
    count_matrix,
    filename
) {
  output_table <- data.frame(
    Gene = rownames(count_matrix),
    as.data.frame(
      count_matrix,
      check.names = FALSE
    ),
    check.names = FALSE
  )

  write.table(
    output_table,
    filename,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

calculate_pca <- function(
    count_matrix,
    metadata,
    stage_label
) {
  log_counts <- log2(
    count_matrix + 1
  )

  gene_variance <- apply(
    log_counts,
    1,
    var
  )

  retained_genes <- is.finite(
    gene_variance
  ) &
    gene_variance > 0

  log_counts <- log_counts[
    retained_genes,
    ,
    drop = FALSE
  ]

  if (nrow(log_counts) < 2) {
    stop(
      "Fewer than two variable genes remained for PCA."
    )
  }

  pca <- prcomp(
    t(log_counts),
    center = TRUE,
    scale. = FALSE
  )

  variance_explained <- (
    pca$sdev^2 /
      sum(pca$sdev^2)
  ) * 100

  pca_coordinates <- data.frame(
    SampleCellType = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Sample = metadata$Sample,
    Group = metadata$Group,
    Dataset = metadata$Dataset,
    Batch = metadata$Batch,
    CellType = metadata$CellType,
    Stage = stage_label,
    stringsAsFactors = FALSE
  )

  list(
    pca = pca,
    coordinates = pca_coordinates,
    variance_explained = variance_explained,
    variable_genes = rownames(log_counts)
  )
}

save_pca_plot <- function(
    pca_result,
    color_variable,
    filename,
    title
) {
  plot_data <- pca_result$coordinates

  if (!color_variable %in% colnames(plot_data)) {
    stop(
      "PCA color variable not found: ",
      color_variable
    )
  }

  pca_plot <- ggplot(
    plot_data,
    aes(
      x = PC1,
      y = PC2,
      color = .data[[color_variable]]
    )
  ) +
    geom_point(
      size = 3,
      alpha = 0.9
    ) +
    labs(
      title = title,
      x = sprintf(
        "PC1 (%.2f%%)",
        pca_result$variance_explained[1]
      ),
      y = sprintf(
        "PC2 (%.2f%%)",
        pca_result$variance_explained[2]
      ),
      color = color_variable
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(
        hjust = 0.5
      ),
      legend.position = "right"
    )

  ggsave(
    filename = filename,
    plot = pca_plot,
    width = 9,
    height = 7,
    dpi = 300
  )

  invisible(
    pca_plot
  )
}

# ==============================================================================
# Read and validate pseudobulk counts
# ==============================================================================

message(
  "Reading pseudobulk matrix: ",
  input_file
)

raw_counts <- read_pseudobulk_matrix(
  input_file
)

metadata <- create_metadata(
  colnames(raw_counts)
)

if (!identical(
  rownames(metadata),
  colnames(raw_counts)
)) {
  stop(
    "Metadata rows and pseudobulk matrix columns are not identically ordered."
  )
}

unexpected_cell_types <- setdiff(
  unique(as.character(metadata$CellType)),
  expected_cell_types
)

if (length(unexpected_cell_types) > 0) {
  stop(
    "Unexpected cell types were detected: ",
    paste(
      unexpected_cell_types,
      collapse = ", "
    )
  )
}

# Remove genes with no counts in any pseudobulk sample.
nonzero_genes <- rowSums(
  raw_counts
) > 0

message(
  sum(nonzero_genes),
  " of ",
  nrow(raw_counts),
  " genes have at least one count."
)

raw_counts <- raw_counts[
  nonzero_genes,
  ,
  drop = FALSE
]

# ==============================================================================
# Design diagnostics
# ==============================================================================

message(
  "\nSamples represented by biological group:"
)

print(
  unique(
    metadata[
      ,
      c(
        "Sample",
        "Group",
        "Dataset"
      )
    ]
  )
)

message(
  "\nPseudobulk columns by group and cell type:"
)

print(
  table(
    metadata$Group,
    metadata$CellType
  )
)

message(
  "\nPseudobulk columns by batch and group:"
)

batch_group_table <- table(
  metadata$Batch,
  metadata$Group
)

print(
  batch_group_table
)

perfect_confounding <- (
  all(
    rowSums(
      batch_group_table > 0
    ) == 1
  ) &&
    all(
      colSums(
        batch_group_table > 0
      ) == 1
    )
)

diagnostic_table <- data.frame(
  NumberOfGenes = nrow(raw_counts),
  NumberOfPseudobulkColumns = ncol(raw_counts),
  NumberOfUniqueSamples = length(unique(metadata$Sample)),
  NumberOfBatches = nlevels(metadata$Batch),
  NumberOfGroups = nlevels(metadata$Group),
  NumberOfCellTypes = nlevels(metadata$CellType),
  BatchGroupPerfectlyConfounded = perfect_confounding,
  stringsAsFactors = FALSE
)

write.table(
  diagnostic_table,
  paste0(
    output_base,
    "_design_diagnostics.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  metadata,
  paste0(
    output_base,
    "_metadata.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (perfect_confounding) {
  warning(
    paste0(
      "Batch and biological group are perfectly confounded. ",
      "ComBat_seq cannot independently estimate a dataset effect and an RE effect. ",
      "The corrected matrix will be generated only as an exploratory diagnostic, ",
      "using CellType as the preserved biological group. Do not use it as the ",
      "primary matrix for differential-expression inference without resolving ",
      "this design limitation."
    )
  )
}

# ==============================================================================
# PCA before correction
# ==============================================================================

message(
  "\nCalculating PCA before ComBat-seq..."
)

pca_before <- calculate_pca(
  count_matrix = raw_counts,
  metadata = metadata,
  stage_label = "Before_ComBatSeq"
)

write.table(
  pca_before$coordinates,
  paste0(
    output_base,
    "_PCA_before_coordinates.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    PrincipalComponent = paste0(
      "PC",
      seq_along(
        pca_before$variance_explained
      )
    ),
    VarianceExplainedPercent =
      pca_before$variance_explained
  ),
  paste0(
    output_base,
    "_PCA_before_variance.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

save_pca_plot(
  pca_result = pca_before,
  color_variable = "Group",
  filename = paste0(
    output_base,
    "_PCA_before_by_group.png"
  ),
  title = "Glia: PCA before ComBat-seq by group"
)

save_pca_plot(
  pca_result = pca_before,
  color_variable = "CellType",
  filename = paste0(
    output_base,
    "_PCA_before_by_cell_type.png"
  ),
  title = "Glia: PCA before ComBat-seq by cell type"
)

# ==============================================================================
# Exploratory ComBat-seq correction
# ==============================================================================

message(
  "\nRunning exploratory ComBat_seq correction..."
)

# Because Dataset and RE/Control status are perfectly confounded in the current
# design, Group cannot be included as an independently estimable biological
# covariate. CellType is supplied as the preserved biological group so that
# major differences among cell types are not intentionally removed.
#
# This produces an exploratory batch-adjusted matrix for PCA assessment.
combat_counts <- ComBat_seq(
  counts = raw_counts,
  batch = metadata$Batch,
  group = metadata$CellType,
  full_mod = TRUE
)

combat_counts <- as.matrix(
  combat_counts
)

storage.mode(combat_counts) <- "integer"

if (!identical(
  rownames(combat_counts),
  rownames(raw_counts)
)) {
  stop(
    "Gene order changed unexpectedly after ComBat_seq."
  )
}

if (!identical(
  colnames(combat_counts),
  colnames(raw_counts)
)) {
  stop(
    "Pseudobulk column order changed unexpectedly after ComBat_seq."
  )
}

# ==============================================================================
# PCA after correction
# ==============================================================================

message(
  "\nCalculating PCA after ComBat-seq..."
)

pca_after <- calculate_pca(
  count_matrix = combat_counts,
  metadata = metadata,
  stage_label = "After_ComBatSeq"
)

write.table(
  pca_after$coordinates,
  paste0(
    output_base,
    "_PCA_after_coordinates.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  data.frame(
    PrincipalComponent = paste0(
      "PC",
      seq_along(
        pca_after$variance_explained
      )
    ),
    VarianceExplainedPercent =
      pca_after$variance_explained
  ),
  paste0(
    output_base,
    "_PCA_after_variance.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

save_pca_plot(
  pca_result = pca_after,
  color_variable = "Group",
  filename = paste0(
    output_base,
    "_PCA_after_by_group.png"
  ),
  title = "Glia: PCA after ComBat-seq by group"
)

save_pca_plot(
  pca_result = pca_after,
  color_variable = "CellType",
  filename = paste0(
    output_base,
    "_PCA_after_by_cell_type.png"
  ),
  title = "Glia: PCA after ComBat-seq by cell type"
)

# ==============================================================================
# Export count matrices and R objects
# ==============================================================================

write_count_matrix(
  count_matrix = raw_counts,
  filename = paste0(
    output_base,
    "_raw_pseudobulk_counts.tsv"
  )
)

write_count_matrix(
  count_matrix = combat_counts,
  filename = paste0(
    output_base,
    "_ComBatSeq_corrected_counts.tsv"
  )
)

saveRDS(
  object = list(
    raw_counts = raw_counts,
    combat_counts = combat_counts,
    metadata = metadata,
    design_diagnostics = diagnostic_table,
    pca_before = pca_before,
    pca_after = pca_after
  ),
  file = paste0(
    output_base,
    "_ComBatSeq_results.rds"
  )
)

message(
  "\nCompleted: ",
  "Glia"
)

message(
  "Corrected matrix: ",
  paste0(
    output_base,
    "_ComBatSeq_corrected_counts.tsv"
  )
)
