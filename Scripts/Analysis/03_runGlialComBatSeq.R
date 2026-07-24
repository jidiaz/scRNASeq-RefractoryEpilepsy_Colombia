#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(sva)
  library(data.table)
  library(ggplot2)
})

# Input and output
input_file <- "DEA-RECellTypes/Output/Pseudobulk/Glia/glia_combined_pseudobulk_counts.tsv"
output_dir <- "DEA-RECellTypes/Output/ComBatSeq/Glia"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read counts
counts <- fread(
  input_file,
  data.table = FALSE,
  check.names = FALSE
)

genes <- counts$Gene
counts$Gene <- NULL

counts <- as.matrix(counts)
rownames(counts) <- genes
storage.mode(counts) <- "integer"

# Parse sample names and cell types
columns <- colnames(counts)

sample <- sub(
  "-(Astrocytes|Microglial.cells|Oligodendrocytes|OPC)$",
  "",
  columns,
  ignore.case = TRUE
)

cell_type <- ifelse(
  grepl(
    "-Astrocytes$",
    columns,
    ignore.case = TRUE
  ),
  "Astrocytes",
  ifelse(
    grepl(
      "-Microglial.cells$",
      columns,
      ignore.case = TRUE
    ),
    "Microglial.cells",
    ifelse(
      grepl(
        "-Oligodendrocytes$",
        columns,
        ignore.case = TRUE
      ),
      "Oligodendrocytes",
      "OPC"
    )
  )
)

group <- ifelse(
  grepl("^RE", sample),
  "RE",
  "Control"
)

batch <- ifelse(
  group == "RE",
  "RE_dataset",
  "HCA_SCNNC_control"
)

metadata <- data.frame(
  SampleCellType = columns,
  Sample = sample,
  CellType = cell_type,
  Group = group,
  Batch = batch,
  stringsAsFactors = FALSE
)

rownames(metadata) <- metadata$SampleCellType

print(table(metadata$Group, metadata$CellType))
print(table(metadata$Batch, metadata$Group))

# Remove genes with zero counts
counts <- counts[
  rowSums(counts) > 0,
  ,
  drop = FALSE
]

# Run PCA
run_pca <- function(count_matrix) {

  log_counts <- log2(count_matrix + 1)

  keep <- apply(
    log_counts,
    1,
    var
  ) > 0

  prcomp(
    t(log_counts[keep, , drop = FALSE]),
    center = TRUE,
    scale. = FALSE
  )
}

# Save PCA plots
save_pca <- function(pca, stage) {

  variance <- (pca$sdev^2 /sum(pca$sdev^2)) * 100

  plot_data <- data.frame(PC1 = pca$x[, 1],PC2 = pca$x[, 2],Group = metadata$Group,CellType = metadata$CellType)

  p1 <- ggplot(plot_data,aes(x = PC1,y = PC2,color = Group)) +
    geom_point(size = 3) +
    labs(title = paste("Glia:", stage, "by group"),x = paste0("PC1 (", round(variance[1], 2), "%)"),y = paste0("PC2 (", round(variance[2], 2), "%)")) +
    theme_bw()

  ggsave(file.path(output_dir,paste0("PCA_", stage, "_group.png")),p1,width = 8,height = 6,dpi = 300)

  p2 <- ggplot(plot_data,aes(x = PC1,y = PC2,color = CellType)) +
    geom_point(size = 3) +
    labs(title = paste("Glia:", stage, "by cell type"),x = paste0("PC1 (", round(variance[1], 2), "%)"),y = paste0("PC2 (", round(variance[2], 2), "%)")) +
    theme_bw()

  ggsave(file.path(output_dir,paste0("PCA_", stage, "_celltype.png")),p2,width = 8,height = 6,dpi = 300)

  return(plot_data)
}

# PCA before correction
pca_before <- run_pca(counts)
pca_before_data <- save_pca(pca_before,"before")

# Run ComBat-seq
combat_counts <- ComBat_seq(
  counts = counts,
  batch = metadata$Batch,
  group = metadata$CellType,
  full_mod = TRUE
)

combat_counts <- as.matrix(combat_counts)
storage.mode(combat_counts) <- "integer"

# PCA after correction
pca_after <- run_pca(combat_counts)
pca_after_data <- save_pca(pca_after,"after")

# Save metadata
write.table(metadata,
  file.path(output_dir,"glia_metadata.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save PCA coordinates
write.table(pca_before_data,
  file.path(output_dir,"glia_PCA_before_coordinates.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

write.table(pca_after_data,
  file.path(output_dir,"glia_PCA_after_coordinates.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save raw counts
raw_output <- data.frame(Gene = rownames(counts),counts,check.names = FALSE)

write.table(raw_output,
  file.path(output_dir,"glia_raw_pseudobulk_counts.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save corrected counts
combat_output <- data.frame(Gene = rownames(combat_counts),combat_counts,check.names = FALSE)

write.table(combat_output,
  file.path(output_dir,"glia_ComBatSeq_corrected_counts.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

# Save R objects
saveRDS(list(raw_counts = counts,combat_counts = combat_counts,metadata = metadata,pca_before = pca_before,pca_after = pca_after),
  file.path(output_dir,"glia_ComBatSeq_results.rds"))

cat("\nFinished:",nrow(combat_counts),"genes and",ncol(combat_counts),"pseudobulk samples\n")
