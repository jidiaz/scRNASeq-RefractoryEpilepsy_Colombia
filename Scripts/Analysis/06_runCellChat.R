#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(CellChat)
  library(patchwork)
  library(Matrix)
})

# Analysis parameters
NBOOT <- 1000
SEED_USE <- 1
MIN_CELLS <- 10
FDR_THRESHOLD <- 0.05
USE_POPULATION_SIZE <- TRUE
USE_RAW_EXPRESSION <- FALSE

# Input and output
annotation_file <- "cellchat/RE_FullHPA.csv"
output_dir <- "cellchat/Output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sample_paths <- list(
  RE010_frontal = "010_frontal/filtered_feature_bc_matrix/",
  RE010_parietal = "010_parietal/filtered_feature_bc_matrix/",
  RE018 = "018/filtered_feature_bc_matrix/",
  RE020 = "020/filtered_feature_bc_matrix/",
  RE024 = "024/filtered_feature_bc_matrix/",
  RE025 = "025/filtered_feature_bc_matrix/"
)

# Read cell annotations
annot <- read.delim(
  annotation_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

colnames(annot) <- c(
  "Matrix",
  "cell",
  "Type"
)

# Load one sample
load_sample <- function(sample_name, matrix_path) {

  cat("Loading:", sample_name, "\n")

  counts <- Read10X(
    data.dir = matrix_path
  )

  obj <- CreateSeuratObject(
    counts = counts,
    project = sample_name
  )

  annot_sample <- annot |>
    filter(Matrix == sample_name) |>
    distinct(
      cell,
      .keep_all = TRUE
    )

  cells_to_keep <- intersect(
    colnames(obj),
    annot_sample$cell
  )

  obj <- subset(
    obj,
    cells = cells_to_keep
  )

  rownames(annot_sample) <- annot_sample$cell

  obj$sample <- sample_name
  obj$samples <- sample_name
  obj$replicate_id <- sample_name

  obj$celltype <- annot_sample[
    colnames(obj),
    "Type"
  ]

  obj$patient <- ifelse(
    grepl("^RE010", sample_name),
    "RE010",
    sample_name
  )

  obj$region <- case_when(
    sample_name == "RE010_frontal" ~ "frontal",
    sample_name == "RE010_parietal" ~ "parietal",
    TRUE ~ NA_character_
  )

  obj
}

# Load all samples
obj_list <- lapply(
  names(sample_paths),
  function(sample_name) {
    load_sample(
      sample_name,
      sample_paths[[sample_name]]
    )
  }
)

names(obj_list) <- names(sample_paths)

# Merge samples
RE_all <- merge(
  x = obj_list[[1]],
  y = obj_list[-1],
  add.cell.ids = names(obj_list),
  project = "RE_all"
)

RE_all$samples <- RE_all$replicate_id

cat("\nCells per sample\n")
print(table(RE_all$sample))

cat("\nCells per cell type\n")
print(table(RE_all$celltype))

# Normalize data
DefaultAssay(RE_all) <- "RNA"

RE_all <- NormalizeData(RE_all,normalization.method = "LogNormalize",scale.factor = 10000)

RE_all <- JoinLayers(RE_all,assay = "RNA")

saveRDS(RE_all,file.path(output_dir,"RE_all_annotated_for_CellChat.rds"))

# CellChat smoothData requires a base matrix
PPI_human_dense <- as.matrix(PPI.human)

storage.mode(PPI_human_dense) <- "numeric"

# Adjust CellChat p-values
adjust_cellchat_pvalues <- function(cellchat_object) {

  raw_pvalues <- cellchat_object@net$pval

  adjusted_pvalues <- array(
    NA_real_,
    dim = dim(raw_pvalues),
    dimnames = dimnames(raw_pvalues)
  )

  valid <- is.finite(raw_pvalues)

  adjusted_pvalues[valid] <- p.adjust(
    raw_pvalues[valid],
    method = "BH"
  )

  cellchat_object@net$pval_raw <- raw_pvalues
  cellchat_object@net$pval <- adjusted_pvalues

  cat("Significant interactions before BH:",sum(raw_pvalues < FDR_THRESHOLD,na.rm = TRUE),"\n")

  cat("Significant interactions after BH:",sum(adjusted_pvalues < FDR_THRESHOLD,na.rm = TRUE),"\n")

  cellchat_object
}

# Run CellChat
run_cellchat <- function(seurat_object,object_name) {

  cat("\nRunning CellChat:",object_name,"\n")

  seurat_object$samples <- object_name

  cellchat <- createCellChat(object = seurat_object,group.by = "celltype")

  cellchat@DB <- CellChatDB.human

  cellchat <- subsetData(cellchat)

  cellchat <- identifyOverExpressedGenes(cellchat)

  cellchat <- identifyOverExpressedInteractions(cellchat)

  cat("Candidate ligand-receptor interactions:",nrow(cellchat@LR$LRsig),"\n")

  cellchat <- smoothData(cellchat,adj = PPI_human_dense)

  cellchat <- computeCommunProb(cellchat,type = "triMean",raw.use = USE_RAW_EXPRESSION,population.size = USE_POPULATION_SIZE,nboot = NBOOT,seed.use = SEED_USE,Kh = 0.5,n = 1)

  cellchat <- adjust_cellchat_pvalues(cellchat)

  cellchat <- filterCommunication(cellchat,min.cells = MIN_CELLS)

  cellchat <- computeCommunProbPathway(cellchat,thresh = FDR_THRESHOLD)

  cellchat <- aggregateNet(cellchat,thresh = FDR_THRESHOLD)

  cellchat
}

# Global CellChat analysis
cellchat_RE <- run_cellchat(
  RE_all,
  "RE_global"
)

saveRDS(cellchat_RE,file.path(output_dir,"CellChat_RE_global.rds"))

# CellChat analysis by replicate
RE_split <- SplitObject(
  RE_all,
  split.by = "replicate_id"
)

cellchat_list <- lapply(
  names(RE_split),
  function(sample_name) {

    run_cellchat(
      RE_split[[sample_name]],
      sample_name
    )
  }
)

names(cellchat_list) <- names(RE_split)

saveRDS(cellchat_list,file.path(output_dir,"CellChat_RE_by_replicate.rds"))

# Merge replicate-level CellChat objects
cellchat_merged <- mergeCellChat(cellchat_list,add.names = names(cellchat_list)

saveRDS(cellchat_merged,file.path(output_dir,"CellChat_RE_merged_replicates.rds"))

cat("\nCellChat analysis completed\n")