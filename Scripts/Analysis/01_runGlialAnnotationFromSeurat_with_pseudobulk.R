#!/usr/bin/env Rscript

library(Seurat)
library(dplyr)
library(Matrix)

# Helper functions


# Retrieve the raw count matrix
get_counts <- function(seurat_object) {
  GetAssayData(
    object = seurat_object,
    assay = "RNA",
    layer = "counts"
  )
}

# Standardize cell barcodes
normalize_cell_ids <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^one_", "", x)
  x
}

# Read a 10X matrix and create a Seurat object without filtering genes
create_seurat_object <- function(path, project_name) {

  counts <- Read10X(path)

  # If Read10X returns multiple feature types, retain Gene Expression
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      stop(
        "Read10X returned multiple matrices, but the 'Gene Expression' ",
        "matrix was not found for project: ",
        project_name
      )
    }
  }

  CreateSeuratObject(
    counts = counts,
    project = project_name,
    min.cells = 0,
    min.features = 0
  )
}


# ==============================================================================
# Read processed RE objects from step 00 and the glial control dataset
# ==============================================================================

processed_re_file <- "Output/RE_preprocessing/Processed_objects/RE_processed_datasets.rds"

if (!file.exists(processed_re_file)) {
  stop(
    "Processed RE objects were not found: ", processed_re_file,
    "\\nRun 00_runBasicPreprocessingSeurat.R first."
  )
}

processed_re_datasets <- readRDS(processed_re_file)

required_re_samples <- c(
  "RE010_frontal",
  "RE010_parietal",
  "RE018",
  "RE020",
  "RE024",
  "RE025"
)

missing_re_samples <- setdiff(
  required_re_samples,
  names(processed_re_datasets)
)

if (length(missing_re_samples) > 0) {
  stop(
    "The processed RE RDS is missing: ",
    paste(missing_re_samples, collapse = ", ")
  )
}

seurat_objects <- processed_re_datasets[required_re_samples]

seurat_objects[["SCNNC"]] <- create_seurat_object(
  "DEA-RECellTypes/Control/Input/SCNNC/",
  "SCNNC"
)

# Read cell annotations


cells_df <- read.csv(
  "DEA-RECellTypes/Control/HCA_RE_CrossNonNeuronsFullHPA.csv",
  sep = ",",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c("cell", "Matrix", "Type")
missing_columns <- setdiff(required_columns, colnames(cells_df))

if (length(missing_columns) > 0) {
  stop(
    "The following required columns are missing from the annotation file: ",
    paste(missing_columns, collapse = ", ")
  )
}

cells_df$cell <- normalize_cell_ids(cells_df$cell)
cells_df$Matrix <- trimws(as.character(cells_df$Matrix))
cells_df$Type <- trimws(as.character(cells_df$Type))

# Remove rows with missing cell or matrix identifiers
cells_df <- cells_df[
  !is.na(cells_df$cell) &
    cells_df$cell != "" &
    !is.na(cells_df$Matrix) &
    cells_df$Matrix != "",
]


# Split the HCA submatrices contained in the SCNNC object


submatrices_SCNNC <- c(
  "H18.30.001",
  "H18.30.002",
  "H19.30.001",
  "H19.30.002",
  "H19.30.004"
)

scnnc_counts <- get_counts(seurat_objects[["SCNNC"]])

# Standardize SCNNC cell barcodes
colnames(scnnc_counts) <- normalize_cell_ids(colnames(scnnc_counts))

for (submatrix_name in submatrices_SCNNC) {

  requested_cells <- cells_df |>
    filter(Matrix == submatrix_name) |>
    pull(cell) |>
    unique()

  valid_cells <- intersect(
    requested_cells,
    colnames(scnnc_counts)
  )

  missing_cells <- setdiff(
    requested_cells,
    colnames(scnnc_counts)
  )

  message(
    submatrix_name,
    ": ",
    length(valid_cells),
    " of ",
    length(requested_cells),
    " requested cells were found."
  )

  if (length(missing_cells) > 0) {
    message(
      "  Cells not found: ",
      length(missing_cells)
    )
  }

  if (length(valid_cells) == 0) {
    warning(
      "No valid cells were found for submatrix: ",
      submatrix_name
    )
    next
  }

  sub_counts <- scnnc_counts[
    ,
    valid_cells,
    drop = FALSE
  ]

  seurat_objects[[submatrix_name]] <- CreateSeuratObject(
    counts = sub_counts,
    project = submatrix_name,
    min.cells = 0,
    min.features = 0
  )
}

# The complete SCNNC object is no longer required
seurat_objects[["SCNNC"]] <- NULL


# Define the matrices to be included in the combined object


matrix_names <- c(
  "H18.30.001",
  "H18.30.002",
  "H19.30.001",
  "H19.30.002",
  "H19.30.004",
  "RE010_frontal",
  "RE010_parietal",
  "RE018",
  "RE020",
  "RE024",
  "RE025"
)

missing_objects <- setdiff(
  matrix_names,
  names(seurat_objects)
)

if (length(missing_objects) > 0) {
  stop(
    "The following matrices could not be created or loaded: ",
    paste(missing_objects, collapse = ", ")
  )
}


# Filter each matrix using the cell barcodes in the annotation file

filtered_matrices <- list()
cell_metadata <- list()

for (matrix_name in matrix_names) {

  seurat_object <- seurat_objects[[matrix_name]]
  counts <- get_counts(seurat_object)

  original_barcodes <- colnames(counts)
  normalized_barcodes <- normalize_cell_ids(original_barcodes)

  if (anyDuplicated(normalized_barcodes)) {
    stop(
      "Duplicated normalized barcodes were detected in matrix: ",
      matrix_name
    )
  }

  # Map normalized barcodes to the original matrix column names
  barcode_lookup <- setNames(
    original_barcodes,
    normalized_barcodes
  )

  requested_cells <- cells_df |>
    filter(Matrix == matrix_name) |>
    pull(cell) |>
    unique()

  valid_normalized_cells <- intersect(
    requested_cells,
    normalized_barcodes
  )

  missing_cells <- setdiff(
    requested_cells,
    normalized_barcodes
  )

  message(
    matrix_name,
    ": ",
    length(valid_normalized_cells),
    " of ",
    length(requested_cells),
    " requested cells were retained."
  )

  if (length(missing_cells) > 0) {
    message(
      "  Cells not found: ",
      length(missing_cells)
    )
  }

  if (length(valid_normalized_cells) == 0) {
    warning(
      "No valid cells were found for matrix: ",
      matrix_name
    )
    next
  }

  valid_original_cells <- unname(
    barcode_lookup[valid_normalized_cells]
  )

  specific_counts <- counts[
    ,
    valid_original_cells,
    drop = FALSE
  ]

  # Create unique cell identifiers
  new_cell_ids <- paste(
    valid_normalized_cells,
    matrix_name,
    sep = "_"
  )

  colnames(specific_counts) <- new_cell_ids

  filtered_matrices[[matrix_name]] <- specific_counts

  cell_metadata[[matrix_name]] <- data.frame(
    cell_id = new_cell_ids,
    barcode = valid_normalized_cells,
    orig.ident = matrix_name,
    stringsAsFactors = FALSE
  )
}

if (length(filtered_matrices) == 0) {
  stop("No matrices remained after cell filtering.")
}

missing_filtered_matrices <- setdiff(
  matrix_names,
  names(filtered_matrices)
)

if (length(missing_filtered_matrices) > 0) {
  stop(
    "The following matrices contained no valid cells after filtering: ",
    paste(missing_filtered_matrices, collapse = ", ")
  )
}


# Identify common genes and combine the matrices


gene_counts_per_matrix <- sapply(
  filtered_matrices,
  nrow
)

print(gene_counts_per_matrix)

common_genes <- Reduce(
  intersect,
  lapply(filtered_matrices, rownames)
)

message(
  "Number of genes shared across all matrices: ",
  length(common_genes)
)

if (length(common_genes) == 0) {
  stop(
    "No common genes were found across all matrices. ",
    "Check whether the datasets use compatible gene identifiers and ",
    "genome annotation versions."
  )
}

filtered_matrices <- lapply(
  filtered_matrices,
  function(matrix) {
    matrix[common_genes, , drop = FALSE]
  }
)

combined_counts <- do.call(
  cbind,
  filtered_matrices
)

metadata_df <- do.call(
  rbind,
  cell_metadata
)

rownames(metadata_df) <- metadata_df$cell_id

# Match metadata order to the count matrix columns
metadata_df <- metadata_df[
  colnames(combined_counts),
  ,
  drop = FALSE
]


# Add cell-type annotations


cells_df$cell_key <- paste(
  cells_df$cell,
  cells_df$Matrix,
  sep = "_"
)

duplicated_keys <- unique(
  cells_df$cell_key[duplicated(cells_df$cell_key)]
)

if (length(duplicated_keys) > 0) {
  warning(
    length(duplicated_keys),
    " duplicated cell-matrix identifiers were detected in the annotation file."
  )
}

# Retain one annotation per cell-matrix combination
annotation_df <- cells_df[
  !duplicated(cells_df$cell_key),
  c("cell_key", "Type")
]

type_index <- match(
  metadata_df$cell_id,
  annotation_df$cell_key
)

metadata_df$Type <- annotation_df$Type[type_index]
metadata_df$Type[is.na(metadata_df$Type)] <- "Unknown"

# Define the desired sample order
metadata_df$orig.ident <- factor(
  metadata_df$orig.ident,
  levels = matrix_names
)


# Create the final Seurat object


nonneurons_seurat <- CreateSeuratObject(
  counts = combined_counts,
  meta.data = metadata_df,
  project = "NonNeurons",
  min.cells = 0,
  min.features = 0
)


# Validate the combined object


message(
  "Total number of cells: ",
  ncol(nonneurons_seurat)
)

message(
  "Total number of genes: ",
  nrow(nonneurons_seurat)
)

message(
  "Cells with an unknown cell type: ",
  sum(nonneurons_seurat$Type == "Unknown")
)

print(
  table(
    nonneurons_seurat$orig.ident,
    useNA = "ifany"
  )
)

print(
  table(
    nonneurons_seurat$Type,
    useNA = "ifany"
  )
)

# Confirm that all cell identifiers are unique
stopifnot(
  !anyDuplicated(colnames(nonneurons_seurat))
)

# Confirm that metadata and count matrix cell identifiers match
stopifnot(
  identical(
    rownames(nonneurons_seurat@meta.data),
    colnames(nonneurons_seurat)
  )
)



# ==============================================================================
# Generate one combined raw pseudobulk matrix
# ==============================================================================

create_combined_pseudobulk <- function(
    seurat_object,
    expected_cell_types,
    cell_type_labels,
    sample_order,
    output_directory,
    output_filename,
    summary_filename
) {
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  raw_counts <- get_counts(seurat_object)
  metadata <- seurat_object@meta.data

  stopifnot(
    identical(rownames(metadata), colnames(raw_counts))
  )

  metadata$orig.ident <- as.character(metadata$orig.ident)
  metadata$Type <- as.character(metadata$Type)

  output_gene_names <- gsub("\\.", "-", rownames(raw_counts))

  if (anyDuplicated(output_gene_names)) {
    stop("Gene-name standardization generated duplicated identifiers.")
  }

  pseudobulk_blocks <- list()
  cell_summary <- list()

  for (cell_type in expected_cell_types) {
    output_label <- unname(cell_type_labels[[cell_type]])

    represented_samples <- sample_order[
      vapply(
        sample_order,
        function(sample_name) {
          any(
            metadata$orig.ident == sample_name &
              metadata$Type == cell_type
          )
        },
        logical(1)
      )
    ]

    if (length(represented_samples) == 0) {
      stop("No samples contained cells annotated as: ", cell_type)
    }

    missing_samples <- setdiff(sample_order, represented_samples)
    if (length(missing_samples) > 0) {
      warning(
        "Samples without ", cell_type, ": ",
        paste(missing_samples, collapse = ", ")
      )
    }

    block <- vapply(
      represented_samples,
      function(sample_name) {
        selected_cells <- rownames(metadata)[
          metadata$orig.ident == sample_name &
            metadata$Type == cell_type
        ]

        Matrix::rowSums(
          raw_counts[, selected_cells, drop = FALSE]
        )
      },
      numeric(nrow(raw_counts))
    )

    if (is.null(dim(block))) {
      block <- matrix(block, ncol = 1)
    }

    rownames(block) <- rownames(raw_counts)
    colnames(block) <- paste(
      represented_samples,
      output_label,
      sep = "-"
    )
    storage.mode(block) <- "integer"

    pseudobulk_blocks[[cell_type]] <- block

    cell_summary[[cell_type]] <- data.frame(
      Sample = represented_samples,
      CellType = cell_type,
      OutputLabel = output_label,
      NumberOfCells = vapply(
        represented_samples,
        function(sample_name) {
          sum(
            metadata$orig.ident == sample_name &
              metadata$Type == cell_type
          )
        },
        integer(1)
      ),
      stringsAsFactors = FALSE
    )
  }

  combined_pseudobulk <- do.call(cbind, pseudobulk_blocks)

  stopifnot(
    identical(rownames(combined_pseudobulk), rownames(raw_counts))
  )

  output_table <- data.frame(
    Gene = output_gene_names,
    combined_pseudobulk,
    check.names = FALSE
  )

  write.table(
    output_table,
    file = file.path(output_directory, output_filename),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  write.table(
    do.call(rbind, cell_summary),
    file = file.path(output_directory, summary_filename),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  saveRDS(
    combined_pseudobulk,
    file = file.path(
      output_directory,
      sub("\\.tsv$", ".rds", output_filename)
    )
  )

  message(
    "Combined glial pseudobulk written with ",
    nrow(combined_pseudobulk), " genes and ",
    ncol(combined_pseudobulk), " sample-cell-type columns."
  )

  invisible(combined_pseudobulk)
}

expected_glial_types <- c(
  "Astrocytes",
  "Microglial.cells",
  "Oligodendrocytes",
  "OPC"
)

glial_output_labels <- c(
  "Astrocytes" = "astrocytes",
  "Microglial.cells" = "microglial",
  "Oligodendrocytes" = "oligodendrocytes",
  "OPC" = "opc"
)

glial_pseudobulk_matrix <- create_combined_pseudobulk(
  seurat_object = nonneurons_seurat,
  expected_cell_types = expected_glial_types,
  cell_type_labels = glial_output_labels,
  sample_order = matrix_names,
  output_directory = "DEA-RECellTypes/Output/Pseudobulk/Glia",
  output_filename = "glia_combined_pseudobulk_counts.tsv",
  summary_filename = "glia_pseudobulk_cell_numbers.tsv"
)

saveRDS(
  nonneurons_seurat,
  "DEA-RECellTypes/Output/Pseudobulk/Glia/glia_annotated_seurat.rds"
)

gc()
