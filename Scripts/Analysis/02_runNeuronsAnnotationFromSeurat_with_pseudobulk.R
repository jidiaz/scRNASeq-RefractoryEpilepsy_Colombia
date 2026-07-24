#!/usr/bin/env Rscript

library(Seurat)
library(Matrix)
library(dplyr)

setwd("~/RE-Project/")

# Input files
annotation_file <- "TLEPaper/TLE_RE_CrossNeuronsFullHPA.csv"
processed_re_file <- "Output/RE_preprocessing/RE_processed_datasets.rds"
tle_file <- "TLEPaper/Input/count_matrices.rds"

# Output folder
output_dir <- "TLEPaper/Output/Pseudobulk/Neurons"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Sample names
re_samples <- c("RE010_frontal","RE010_parietal","RE018","RE020","RE024","RE025")

tle_samples <- c("Biopsy","c_p1","c_p3","c_p4","GTS217_2","GTS219","GTS233","CTR215","CTR240","ep_p1","ep_p2","ep_p3","HB26","HB52","HB53","HB56","HB65")

sample_order <- c(
  tle_samples,
  re_samples
)

# Read neuronal annotations
neurons <- read.csv(
  annotation_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

neurons$cell <- trimws(neurons$cell)
neurons$cell <- sub("^one_", "", neurons$cell)
neurons$Matrix <- trimws(neurons$Matrix)
neurons$Type <- trimws(neurons$Type)

# Remove incomplete rows
neurons <- neurons[
  !is.na(neurons$cell) &
    neurons$cell != "" &
    !is.na(neurons$Matrix) &
    neurons$Matrix != "",
]

# Read processed RE objects
re_objects <- readRDS(processed_re_file)
re_objects <- re_objects[re_samples]

# Read TLE count matrices
tle_counts <- readRDS(tle_file)
tle_counts <- tle_counts[tle_samples]

# Store filtered matrices and metadata
count_list <- list()
metadata_list <- list()

# Filter RE samples
for (sample_name in re_samples) {

  obj <- re_objects[[sample_name]]

  counts <- GetAssayData(obj,assay = "RNA",layer = "counts")

  original_barcodes <- colnames(counts)
  clean_barcodes <- sub("^one_", "", original_barcodes)

  selected_cells <- neurons |>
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

  new_names <- paste(clean_barcodes,sample_name,sep = "_")

  colnames(counts) <- new_names

  count_list[[sample_name]] <- counts

  metadata_list[[sample_name]] <- data.frame(
    cell_id = new_names,
    barcode = clean_barcodes,
    orig.ident = sample_name,
    stringsAsFactors = FALSE
  )

  cat(sample_name,":",ncol(counts),"neuronal cells retained\n")
}

rm(re_objects)
gc()

# Filter TLE samples
for (sample_name in tle_samples) {

  counts <- tle_counts[[sample_name]]

  original_barcodes <- colnames(counts)
  clean_barcodes <- sub("^one_", "", original_barcodes)

  selected_cells <- neurons |>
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

  new_names <- paste(clean_barcodes,sample_name,sep = "_")

  colnames(counts) <- new_names

  count_list[[sample_name]] <- counts

  metadata_list[[sample_name]] <- data.frame(
    cell_id = new_names,
    barcode = clean_barcodes,
    orig.ident = sample_name,
    stringsAsFactors = FALSE
  )

  cat(sample_name,":",ncol(counts),"neuronal cells retained\n")
}

rm(tle_counts)
gc()

# Reorder samples
count_list <- count_list[sample_order]
metadata_list <- metadata_list[sample_order]

# Keep genes shared by all samples
common_genes <- Reduce(
  intersect,
  lapply(count_list, rownames)
)

cat(
  "\nCommon genes:",
  length(common_genes),
  "\n"
)

count_list <- lapply(
  count_list,
  function(x) {
    x[
      common_genes,
      ,
      drop = FALSE
    ]
  }
)

# Combine count matrices
neurons_combined <- do.call(
  cbind,
  count_list
)

# Combine metadata
metadata <- do.call(
  rbind,
  metadata_list
)

rownames(metadata) <- metadata$cell_id
metadata <- metadata[colnames(neurons_combined), ]

# Add neuronal annotations
neurons$cell_id <- paste(
  neurons$cell,
  neurons$Matrix,
  sep = "_"
)

annotation <- neurons[
  !duplicated(neurons$cell_id),
  c("cell_id", "Type")
]

metadata$Type <- annotation$Type[
  match(metadata$cell_id, annotation$cell_id)
]

metadata$Type[
  is.na(metadata$Type) |
    metadata$Type == ""
] <- "Unknown"

metadata$orig.ident <- factor(
  metadata$orig.ident,
  levels = sample_order
)

# Create the combined Seurat object
neurons_seurat <- CreateSeuratObject(
  counts = neurons_combined,
  meta.data = metadata,
  project = "Neurons",
  min.cells = 0,
  min.features = 0
)

cat(
  "\nCombined neuronal object:",
  nrow(neurons_seurat),
  "genes and",
  ncol(neurons_seurat),
  "cells\n"
)

print(table(neurons_seurat$orig.ident))
print(table(neurons_seurat$Type))

# Cell types used for pseudobulk
neuronal_types <- c(
  "Excitatory.neurons",
  "Inhibitory.neurons"
)

raw_counts <- GetAssayData(
  neurons_seurat,
  assay = "RNA",
  layer = "counts"
)

meta <- neurons_seurat@meta.data

# Create pseudobulk counts
pseudobulk_list <- list()
cell_numbers <- list()

for (cell_type in neuronal_types) {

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
      NumberOfCells = length(selected_cells),
      stringsAsFactors = FALSE
    )
  }

  block <- do.call(
    cbind,
    sample_counts
  )

  colnames(block) <- paste(
    names(sample_counts),
    cell_type,
    sep = "-"
  )

  pseudobulk_list[[cell_type]] <- block

  cell_numbers[[cell_type]] <- do.call(
    rbind,
    sample_summary
  )
}

# Combine pseudobulk matrices
neuronal_pseudobulk <- do.call(
  cbind,
  pseudobulk_list
)

gene_names <- gsub(
  "\\.",
  "-",
  rownames(neuronal_pseudobulk)
)

output_table <- data.frame(Gene = gene_names,neuronal_pseudobulk,check.names = FALSE)

# Save pseudobulk counts
write.table(
  output_table,
  file.path(output_dir,"neurons_combined_pseudobulk_counts.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save cell numbers
write.table(
  do.call(rbind, cell_numbers),
  file.path(output_dir,"neurons_pseudobulk_cell_numbers.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save R objects
saveRDS(neuronal_pseudobulk,file.path(output_dir,"neurons_combined_pseudobulk_counts.rds"))

saveRDS(neurons_seurat,file.path(output_dir,"neurons_annotated_seurat.rds"))

cat("\nPseudobulk matrix:",nrow(neuronal_pseudobulk),"genes and",ncol(neuronal_pseudobulk),"columns\n")

gc()