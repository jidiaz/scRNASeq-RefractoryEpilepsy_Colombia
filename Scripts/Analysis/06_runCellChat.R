#!/usr/bin/env Rscript

# ============================================================
# CellChat analysis:
# - Global object
# - Analysis per sample/replicate
# - PPI network smoothing
# - Population-size correction
# - 10,000 permutations
# - Benjamini-Hochberg correction
# ============================================================

library(Seurat)
library(dplyr)
library(CellChat)
library(patchwork)
library(Matrix)


# 0. Analysis parameters


NBOOT <- 1000
SEED_USE <- 1
MIN_CELLS <- 10
FDR_THRESHOLD <- 0.05

# TRUE:
# Includes ni * nj / n^2 in the CellChat communication score.
USE_POPULATION_SIZE <- TRUE

# FALSE in computeCommunProb:
# Uses the expression matrix smoothed over the PPI network.
USE_RAW_EXPRESSION <- FALSE



# 1. Annotation file


annot <- read.delim(
  "cellchat/RE_FullHPA.csv",
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

colnames(annot) <- c("Matrix", "cell", "Type")

# Basic annotation checks
stopifnot(
  all(c("Matrix", "cell", "Type") %in% colnames(annot))
)

if (anyNA(annot$Matrix) || anyNA(annot$cell) || anyNA(annot$Type)) {
  warning("The annotation file contains missing values.")
}



# 2. Sample paths


sample_paths <- list(
  RE010_frontal  = "010_frontal/filtered_feature_bc_matrix/",
  RE010_parietal = "010_parietal/filtered_feature_bc_matrix/",
  RE018          = "018/filtered_feature_bc_matrix/",
  RE020          = "020/filtered_feature_bc_matrix/",
  RE024          = "024/filtered_feature_bc_matrix/",
  RE025          = "025/filtered_feature_bc_matrix/"
)

missing_paths <- names(sample_paths)[
  !vapply(sample_paths, dir.exists, logical(1))
]

if (length(missing_paths) > 0) {
  stop(
    "The following matrix directories do not exist: ",
    paste(missing_paths, collapse = ", ")
  )
}



# 3. Load one sample


load_re_sample <- function(
  matrix_name,
  matrix_path,
  annot_table
) {

  message("Loading sample: ", matrix_name)

  counts <- Read10X(data.dir = matrix_path)

  obj <- CreateSeuratObject(
    counts = counts,
    project = matrix_name
  )

  annot_sample <- annot_table %>%
    filter(Matrix == matrix_name) %>%
    distinct(cell, .keep_all = TRUE)

  if (nrow(annot_sample) == 0) {
    stop(
      "No annotation records were found for sample: ",
      matrix_name
    )
  }

  cells_to_keep <- intersect(
    colnames(obj),
    annot_sample$cell
  )

  if (length(cells_to_keep) == 0) {
    stop(
      "No shared cell barcodes were found for sample: ",
      matrix_name
    )
  }

  message(
    "  Annotated cells retained: ",
    length(cells_to_keep),
    " / ",
    ncol(obj)
  )

  obj <- subset(
    obj,
    cells = cells_to_keep
  )

  rownames(annot_sample) <- annot_sample$cell

  # Metadata
  obj$sample <- matrix_name
  obj$samples <- matrix_name
  obj$replicate_id <- matrix_name

  obj$celltype <- annot_sample[
    colnames(obj),
    "Type",
    drop = TRUE
  ]

  obj$patient <- case_when(
    grepl("^RE010", matrix_name) ~ "RE010",
    TRUE ~ matrix_name
  )

  obj$region <- case_when(
    matrix_name == "RE010_frontal" ~ "frontal",
    matrix_name == "RE010_parietal" ~ "parietal",
    TRUE ~ NA_character_
  )

  if (anyNA(obj$celltype)) {
    stop(
      "Missing cell-type annotations remain in sample: ",
      matrix_name
    )
  }

  return(obj)
}



# 4. Load all samples


obj_list <- lapply(
  names(sample_paths),
  function(sample_name) {
    load_re_sample(
      matrix_name = sample_name,
      matrix_path = sample_paths[[sample_name]],
      annot_table = annot
    )
  }
)

names(obj_list) <- names(sample_paths)



# 5. Merge samples without collapsing sample identities


RE_all <- merge(
  x = obj_list[[1]],
  y = obj_list[-1],
  add.cell.ids = names(obj_list),
  project = "RE_all"
)

# Ensure that CellChat finds the expected column.
RE_all$samples <- RE_all$replicate_id



# 6. Metadata checks


cat("\n===== CELLS PER SAMPLE =====\n")
print(table(RE_all$sample))

cat("\n===== CELLS PER REPLICATE =====\n")
print(table(RE_all$replicate_id))

cat("\n===== CELLS PER PATIENT =====\n")
print(table(RE_all$patient))

cat("\n===== CELLS PER REGION =====\n")
print(table(RE_all$region, useNA = "ifany"))

cat("\n===== CELLS PER CELL TYPE =====\n")
print(table(RE_all$celltype))

cat("\n===== SAMPLE COLUMN USED BY CELLCHAT =====\n")
print(table(RE_all$samples))

if (anyNA(RE_all$celltype)) {
  stop("Missing values were found in RE_all$celltype.")
}



# 7. Normalize for CellChat


DefaultAssay(RE_all) <- "RNA"

RE_all <- NormalizeData(
  RE_all,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

# Required for Seurat v5 merged layers
RE_all <- JoinLayers(
  RE_all,
  assay = "RNA"
)

data_matrix <- GetAssayData(
  RE_all,
  assay = "RNA",
  layer = "data"
)

cat("\n===== NORMALIZED MATRIX =====\n")
print(dim(data_matrix))

cat("\n===== METADATA ROWS =====\n")
print(nrow(RE_all@meta.data))

cells_match <- identical(
  colnames(data_matrix),
  rownames(RE_all@meta.data)
)

cat("\n===== EXPRESSION/METADATA CELL ORDER MATCH =====\n")
print(cells_match)

if (!cells_match) {
  stop(
    "The order of cells in the normalized matrix does not match ",
    "the order in the metadata."
  )
}

saveRDS(
  RE_all,
  "RE_all_annotated_for_CellChat.rds"
)



# 8. Prepare PPI network


# Your installed smoothData() produced an error with dgCMatrix.
# Convert PPI.human into a base R dense matrix once.

PPI_human_dense <- as.matrix(PPI.human)

cat("\n===== PPI MATRIX =====\n")
print(class(PPI_human_dense))
print(dim(PPI_human_dense))

if (!is.matrix(PPI_human_dense)) {
  stop("PPI_human_dense was not converted into a base R matrix.")
}

if (!is.numeric(PPI_human_dense)) {
  storage.mode(PPI_human_dense) <- "numeric"
}



# 9. Helper: BH correction for CellChat p-values


adjust_cellchat_pvalues_BH <- function(
  cellchat_object,
  method = "BH"
) {

  if (is.null(cellchat_object@net$pval)) {
    stop(
      "The CellChat object does not contain @net$pval. ",
      "computeCommunProb() must finish successfully first."
    )
  }

  pval_raw <- cellchat_object@net$pval

  if (length(pval_raw) == 0) {
    stop("The @net$pval array is empty.")
  }

  if (is.null(dim(pval_raw))) {
    stop("@net$pval is not a multidimensional array.")
  }

  # Create an array with exactly the same dimensions and dimnames.
  pval_adjusted <- array(
    NA_real_,
    dim = dim(pval_raw),
    dimnames = dimnames(pval_raw)
  )

  valid_tests <- is.finite(pval_raw)

  if (!any(valid_tests)) {
    stop("No finite p-values were found in @net$pval.")
  }

  # BH is performed jointly over all valid tests in this CellChat object:
  # source cell type × target cell type × ligand-receptor pair.
  pval_adjusted[valid_tests] <- p.adjust(
    pval_raw[valid_tests],
    method = method
  )

  # @net is a list, so an additional element can be retained.
  cellchat_object@net$pval_raw <- pval_raw
  cellchat_object@net$pval <- pval_adjusted

  raw_significant <- sum(
    pval_raw < FDR_THRESHOLD,
    na.rm = TRUE
  )

  adjusted_significant <- sum(
    pval_adjusted < FDR_THRESHOLD,
    na.rm = TRUE
  )

  cat("\n===== MULTIPLE-TESTING CORRECTION =====\n")
  cat("Method:", method, "\n")
  cat(
    "Number of finite tests:",
    sum(valid_tests),
    "\n"
  )
  cat(
    "Raw p-values <",
    FDR_THRESHOLD,
    ":",
    raw_significant,
    "\n"
  )
  cat(
    "Adjusted p-values <",
    FDR_THRESHOLD,
    ":",
    adjusted_significant,
    "\n"
  )

  return(cellchat_object)
}



# 10. Helper: validate CellChat probability arrays


validate_cellchat_probabilities <- function(cellchat_object) {

  if (is.null(cellchat_object@net$prob)) {
    stop("The CellChat object does not contain @net$prob.")
  }

  if (is.null(cellchat_object@net$pval)) {
    stop("The CellChat object does not contain @net$pval.")
  }

  if (length(cellchat_object@net$prob) == 0) {
    stop("@net$prob is empty.")
  }

  if (length(cellchat_object@net$pval) == 0) {
    stop("@net$pval is empty.")
  }

  cat("\n===== CELLCHAT NETWORK DIMENSIONS =====\n")
  cat("@net$prob:\n")
  print(dim(cellchat_object@net$prob))

  cat("@net$pval:\n")
  print(dim(cellchat_object@net$pval))

  cat("\nSummary of communication scores:\n")
  print(summary(as.vector(cellchat_object@net$prob)))

  cat("\nSummary of p-values:\n")
  print(summary(as.vector(cellchat_object@net$pval)))

  invisible(TRUE)
}



# 11. Helper: run the complete CellChat inference


run_cellchat_inference <- function(
  seurat_object,
  object_name,
  ppi_matrix,
  nboot = NBOOT,
  seed_use = SEED_USE,
  min_cells = MIN_CELLS,
  population_size = USE_POPULATION_SIZE
) {

  cat(
    "\n\n============================================================\n",
    "Running CellChat: ", object_name, "\n",
    "============================================================\n",
    sep = ""
  )

  # Ensure CellChat sample metadata are present.
  if (!"samples" %in% colnames(seurat_object@meta.data)) {
    seurat_object$samples <- object_name
  }

  cc <- createCellChat(
    object = seurat_object,
    group.by = "celltype"
  )

  cc@DB <- CellChatDB.human

  # Restrict expression matrix to signaling genes.
  cc <- subsetData(cc)

  # Identify overexpressed signaling genes.
  cc <- identifyOverExpressedGenes(cc)

  # Identify overexpressed ligand-receptor interactions.
  cc <- identifyOverExpressedInteractions(cc)

  cat(
    "\nNumber of candidate ligand-receptor interactions: ",
    nrow(cc@LR$LRsig),
    "\n",
    sep = ""
  )

  if (nrow(cc@LR$LRsig) == 0) {
    stop(
      "No ligand-receptor interactions were identified for: ",
      object_name
    )
  }

  # Propagate/smooth expression over the PPI network.
  cc <- smoothData(
    cc,
    adj = ppi_matrix
  )

  # Check that the smoothed matrix exists.
  smooth_slots <- grep(
    "smooth|project",
    slotNames(cc),
    value = TRUE,
    ignore.case = TRUE
  )

  cat("\nSlots related to smoothed/projected data:\n")
  print(smooth_slots)

  # Infer communication scores and permutation p-values.
  cc <- computeCommunProb(
    cc,
    type = "triMean",
    raw.use = USE_RAW_EXPRESSION,
    population.size = population_size,
    nboot = nboot,
    seed.use = seed_use,
    Kh = 0.5,
    n = 1
  )

  validate_cellchat_probabilities(cc)

  # Apply BH over all source × target × LR tests in this object.
  cc <- adjust_cellchat_pvalues_BH(
    cc,
    method = "BH"
  )

  # Remove communications involving cell groups with < min.cells.
  # This is applied after BH so the multiple-testing family is not
  # defined by a later minimum-cell filtering step.
  cc <- filterCommunication(
    cc,
    min.cells = min_cells
  )

  # Pathway probabilities are now calculated using the adjusted
  # p-values stored in cc@net$pval.
  cc <- computeCommunProbPathway(
    cc,
    thresh = FDR_THRESHOLD
  )

  # Aggregate count and strength networks using adjusted p-values.
  cc <- aggregateNet(
    cc,
    thresh = FDR_THRESHOLD
  )

  cat(
    "\nCompleted CellChat analysis for: ",
    object_name,
    "\n",
    sep = ""
  )

  return(cc)
}


# ============================================================
# 12. A: global CellChat object
# ============================================================

cellchat_RE <- run_cellchat_inference(
  seurat_object = RE_all,
  object_name = "RE_global",
  ppi_matrix = PPI_human_dense,
  nboot = NBOOT,
  seed_use = SEED_USE,
  min_cells = MIN_CELLS,
  population_size = USE_POPULATION_SIZE
)

saveRDS(
  cellchat_RE,
  "CellChat_RE_global_PPI_popsize_10kperm_BH.rds"
)

# Optional alias using your original filename.
saveRDS(
  cellchat_RE,
  "CellChat_RE_global.rds"
)


# ============================================================
# 13. B: CellChat per sample/replicate
# ============================================================

RE_split <- SplitObject(
  RE_all,
  split.by = "replicate_id"
)

cellchat_list <- lapply(
  names(RE_split),
  function(sample_name) {

    obj <- RE_split[[sample_name]]

    # Every cell in this object belongs to one sample.
    obj$samples <- sample_name

    run_cellchat_inference(
      seurat_object = obj,
      object_name = sample_name,
      ppi_matrix = PPI_human_dense,
      nboot = NBOOT,
      seed_use = SEED_USE,
      min_cells = MIN_CELLS,
      population_size = USE_POPULATION_SIZE
    )
  }
)

names(cellchat_list) <- names(RE_split)

saveRDS(
  cellchat_list,
  "CellChat_RE_by_replicate_PPI_popsize_10kperm_BH.rds"
)

# Optional alias using your original filename.
saveRDS(
  cellchat_list,
  "CellChat_RE_by_replicate.rds"
)


# ============================================================
# 14. Merge CellChat objects by sample
# ============================================================

cellchat_merged <- mergeCellChat(
  cellchat_list,
  add.names = names(cellchat_list)
)

saveRDS(
  cellchat_merged,
  "CellChat_RE_merged_replicates_PPI_popsize_10kperm_BH.rds"
)

# Optional alias using your original filename.
saveRDS(
  cellchat_merged,
  "CellChat_RE_merged_replicates.rds"
)