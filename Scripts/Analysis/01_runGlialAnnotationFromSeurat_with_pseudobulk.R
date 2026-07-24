#!/usr/bin/env Rscript

library(Seurat)
library(dplyr)
library(Matrix)

# Input files
processed_file <- "Output/RE_preprocessing/RE_processed_datasets.rds"
control_path <- "DEA-RECellTypes/Control/Input/SCNNC/"
annotation_file <- "DEA-RECellTypes/Control/HCA_RE_CrossNonNeuronsFullHPA.csv"

# Output folder
output_dir <- "DEA-RECellTypes/Output/Pseudobulk/Glia"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Samples included in the analysis
re_samples <- c("RE010_frontal","RE010_parietal","RE018","RE020","RE024","RE025")

control_samples <- c("H18.30.001","H18.30.002","H19.30.001","H19.30.002","H19.30.004")

sample_order <- c(control_samples, re_samples)

# Read processed RE samples
seurat_list <- readRDS(processed_file)
seurat_list <- seurat_list[re_samples]

# Read the control matrix
control_counts <- Read10X(control_path)

if (is.list(control_counts)) {
  control_counts <- control_counts[["Gene Expression"]]
}

# Read cell annotations
cells <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cells$cell <- trimws(cells$cell)
cells$cell <- sub("^one_", "", cells$cell)
cells$Matrix <- trimws(cells$Matrix)
cells$Type <- trimws(cells$Type)

# Standardize control barcodes
colnames(control_counts) <- sub(
  "^one_",
  "",
  colnames(control_counts)
)

# Create one Seurat object for each control sample
for (sample_name in control_samples) {

  selected_cells <- cells |>
    filter(Matrix == sample_name) |>
    pull(cell) |>
    unique()

  selected_cells <- intersect(
    selected_cells,
    colnames(control_counts)
  )

  sample_counts <- control_counts[
    ,
    selected_cells,
    drop = FALSE
  ]

  seurat_list[[sample_name]] <- CreateSeuratObject(
    counts = sample_counts,
    project = sample_name,
    min.cells = 0,
    min.features = 0
  )
}

# Keep only annotated cells from each sample
count_list <- list()
metadata_list <- list()

for (sample_name in sample_order) {

  obj <- seurat_list[[sample_name]]

  counts <- GetAssayData(
    obj,
    assay = "RNA",
    layer = "counts"
  )

  original_barcodes <- colnames(counts)
  clean_barcodes <- sub("^one_", "", original_barcodes)

  selected_cells <- cells |>
    filter(Matrix == sample_name) |>
    pull(cell) |>
    unique()

  keep <- clean_barcodes %in% selected_cells

  counts <- counts[
    ,
    keep,
    drop = FALSE
  ]

  clean_barcodes <- clean_barcodes[keep]

  new_names <- paste(
    clean_barcodes,
    sample_name,
    sep = "_"
  )

  colnames(counts) <- new_names

  count_list[[sample_name]] <- counts

  metadata_list[[sample_name]] <- data.frame(
    cell_id = new_names,
    barcode = clean_barcodes,
    orig.ident = sample_name,
    stringsAsFactors = FALSE
  )

  cat(
    sample_name,
    ":",
    ncol(counts),
    "cells retained\n"
  )
}

# Keep genes shared by all samples
common_genes <- Reduce(
  intersect,
  lapply(count_list, rownames)
)

count_list <- lapply(
  count_list,
  function(x) x[common_genes, , drop = FALSE]
)

# Combine all count matrices
combined_counts <- do.call(
  cbind,
  count_list
)

metadata <- do.call(
  rbind,
  metadata_list
)

rownames(metadata) <- metadata$cell_id
metadata <- metadata[colnames(combined_counts), ]

# Add cell-type annotations
cells$cell_id <- paste(
  cells$cell,
  cells$Matrix,
  sep = "_"
)

annotation <- cells[
  !duplicated(cells$cell_id),
  c("cell_id", "Type")
]

metadata$Type <- annotation$Type[
  match(metadata$cell_id, annotation$cell_id)
]

metadata$Type[is.na(metadata$Type)] <- "Unknown"

metadata$orig.ident <- factor(
  metadata$orig.ident,
  levels = sample_order
)

# Create the combined Seurat object
nonneurons_seurat <- CreateSeuratObject(
  counts = combined_counts,
  meta.data = metadata,
  project = "NonNeurons",
  min.cells = 0,
  min.features = 0
)

cat(
  "\nCombined object:",
  nrow(nonneurons_seurat),
  "genes and",
  ncol(nonneurons_seurat),
  "cells\n"
)

print(table(nonneurons_seurat$orig.ident))
print(table(nonneurons_seurat$Type))

# Glial cell types used for pseudobulk
glial_types <- c("Astrocytes","Microglial.cells","Oligodendrocytes","OPC")

glial_labels <- c("Astrocytes" = "astrocytes","Microglial.cells" = "microglial","Oligodendrocytes" = "oligodendrocytes","OPC" = "opc")

raw_counts <- GetAssayData(
  nonneurons_seurat,
  assay = "RNA",
  layer = "counts"
)

meta <- nonneurons_seurat@meta.data

# Create pseudobulk counts
pseudobulk_list <- list()
cell_numbers <- list()

for (cell_type in glial_types) {

  sample_counts <- list()
  sample_summary <- list()

  for (sample_name in sample_order) {

    selected_cells <- rownames(meta)[
      meta$orig.ident == sample_name &
        meta$Type == cell_type
    ]

    if (length(selected_cells) == 0) {
      next
    }

    sample_counts[[sample_name]] <- Matrix::rowSums(
      raw_counts[
        ,
        selected_cells,
        drop = FALSE
      ]
    )

    sample_summary[[sample_name]] <- data.frame(
      Sample = sample_name,
      CellType = cell_type,
      OutputLabel = glial_labels[cell_type],
      NumberOfCells = length(selected_cells)
    )
  }

  block <- do.call(
    cbind,
    sample_counts
  )

  colnames(block) <- paste(
    names(sample_counts),
    glial_labels[cell_type],
    sep = "-"
  )

  pseudobulk_list[[cell_type]] <- block
  cell_numbers[[cell_type]] <- do.call(
    rbind,
    sample_summary
  )
}

# Combine pseudobulk matrices
glial_pseudobulk <- do.call(
  cbind,
  pseudobulk_list
)

gene_names <- gsub(
  "\\.",
  "-",
  rownames(glial_pseudobulk)
)

output_table <- data.frame(Gene = gene_names,glial_pseudobulk,check.names = FALSE)

write.table(output_table,file.path(output_dir,"glia_combined_pseudobulk_counts.tsv"),
  sep = "\t",quote = FALSE,row.names = FALSE)

write.table(
  do.call(rbind, cell_numbers),
  file.path(
    output_dir,
    "glia_pseudobulk_cell_numbers.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(glial_pseudobulk,file.path(output_dir,"glia_combined_pseudobulk_counts.rds"))

saveRDS(nonneurons_seurat,file.path(output_dir,"glia_annotated_seurat.rds"))

cat("\nPseudobulk matrix:",nrow(glial_pseudobulk),"genes and",ncol(glial_pseudobulk),"columns\n")

gc()