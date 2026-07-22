#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tibble)
  library(data.table)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(enrichplot)
  library(msigdbr)
  library(fgsea)
})

# ==============================================================================
# Cell-type-specific differential expression with DESeq2
# ==============================================================================
#
# Usage:
#   Rscript 05_runCellTypeDESeq2.R \
#     <count_matrix.tsv/csv> \
#     <metadata.tsv> \
#     <output_directory> \
#     [analysis_name]
#
# Examples:
#
# Glia, raw pseudobulk counts:
#   Rscript 05_runCellTypeDESeq2.R \
#     DEA-RECellTypes/Output/Pseudobulk/Glia/glia_combined_pseudobulk_counts.tsv \
#     glialMetadata.tsv \
#     DEA-RECellTypes/Output/DESeq2/Glia_raw \
#     Glia_raw
#
# Glia, exploratory ComBat-seq counts:
#   Rscript 05_runCellTypeDESeq2.R \
#     DEA-RECellTypes/Output/ComBatSeq/Glia/glia_ComBatSeq_corrected_counts.tsv \
#     glialMetadata.tsv \
#     DEA-RECellTypes/Output/DESeq2/Glia_ComBatSeq \
#     Glia_ComBatSeq
#
# Neurons:
#   Rscript 05_runCellTypeDESeq2.R \
#     TLEPaper/Output/Pseudobulk/Neurons/neurons_combined_pseudobulk_counts.tsv \
#     NeuronsMetadata.tsv \
#     TLEPaper/Output/DESeq2/Neurons_raw \
#     Neurons_raw
#
# Main contrasts:
#   Glia:    R vs H
#   Neurons: NR vs Control, R vs Control, and R vs NR
#
# Each contrast is fitted independently within each cell type.
# LFC shrinkage uses apeglm on the requested coefficient.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop(
    paste0(
      "Usage:\n",
      "Rscript 05_runCellTypeDESeq2.R ",
      "<count_matrix.tsv/csv> <metadata.tsv> <output_directory> ",
      "[analysis_name]"
    )
  )
}

count_file <- args[1]
metadata_file <- args[2]
output_directory <- args[3]

analysis_name <- if (length(args) >= 4) {
  args[4]
} else {
  tools::file_path_sans_ext(
    basename(count_file)
  )
}

# Statistical thresholds
alpha_threshold <- 0.05
lfc_threshold <- 1
minimum_count <- 10
minimum_samples_with_count <- 2
top_labels_volcano <- 15
show_categories <- 20

set.seed(123)

dir.create(
  output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

# ==============================================================================
# Input functions
# ==============================================================================

read_count_matrix <- function(filename) {
  if (!file.exists(filename)) {
    stop("Count matrix not found: ", filename)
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
      "The count matrix must contain a first column named 'Gene'."
    )
  }

  genes <- trimws(
    as.character(count_table$Gene)
  )

  if (
    anyNA(genes) ||
      any(genes == "")
  ) {
    stop("Missing or empty gene identifiers were detected.")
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
    stop("The count matrix contains non-numeric values.")
  }

  if (anyNA(count_matrix)) {
    stop("The count matrix contains missing values.")
  }

  if (any(count_matrix < 0)) {
    stop("The count matrix contains negative values.")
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
      "DESeq2 requires integer counts. Non-integer values were detected."
    )
  }

  count_matrix <- round(
    count_matrix
  )

  storage.mode(count_matrix) <- "integer"

  if (anyDuplicated(colnames(count_matrix))) {
    stop("Duplicated count-matrix columns were detected.")
  }

  count_matrix
}

read_metadata <- function(filename) {
  if (!file.exists(filename)) {
    stop("Metadata file not found: ", filename)
  }

  metadata <- fread(
    filename,
    sep = "\t",
    data.table = FALSE,
    check.names = FALSE,
    fill = TRUE
  )

  required_columns <- c(
    "Sample",
    "Group",
    "CellType"
  )

  missing_columns <- setdiff(
    required_columns,
    colnames(metadata)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Missing metadata columns: ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }

  # Ignore residual or unnamed columns in the supplied metadata files.
  metadata <- metadata[
    ,
    required_columns,
    drop = FALSE
  ]

  metadata$Sample <- trimws(
    as.character(metadata$Sample)
  )

  metadata$Group <- trimws(
    as.character(metadata$Group)
  )

  metadata$CellType <- trimws(
    as.character(metadata$CellType)
  )

  metadata <- metadata[
    !is.na(metadata$Sample) &
      metadata$Sample != "" &
      !is.na(metadata$Group) &
      metadata$Group != "" &
      !is.na(metadata$CellType) &
      metadata$CellType != "",
    ,
    drop = FALSE
  ]

  if (anyDuplicated(metadata$Sample)) {
    duplicated_samples <- unique(
      metadata$Sample[
        duplicated(metadata$Sample)
      ]
    )

    stop(
      "Duplicated samples were detected in metadata: ",
      paste(
        head(duplicated_samples, 10),
        collapse = ", "
      )
    )
  }

  rownames(metadata) <- metadata$Sample

  metadata
}

# ==============================================================================
# Plot functions
# ==============================================================================

make_volcano <- function(
    result_table,
    filename,
    title,
    lfc_cutoff = 1,
    padj_cutoff = 0.05,
    top_n = 15
) {
  plot_df <- result_table |>
    filter(
      !is.na(padj),
      is.finite(log2FoldChange)
    ) |>
    mutate(
      negLog10Padj = -log10(
        pmax(
          padj,
          .Machine$double.xmin
        )
      ),
      Status = case_when(
        padj < padj_cutoff &
          log2FoldChange >= lfc_cutoff ~ "Upregulated",
        padj < padj_cutoff &
          log2FoldChange <= -lfc_cutoff ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )

  labels_df <- plot_df |>
    filter(Status != "Not significant") |>
    arrange(padj, desc(abs(log2FoldChange))) |>
    slice_head(n = top_n)

  volcano_plot <- ggplot(
    plot_df,
    aes(
      x = log2FoldChange,
      y = negLog10Padj,
      color = Status
    )
  ) +
    geom_point(
      alpha = 0.65,
      size = 1
    ) +
    geom_vline(
      xintercept = c(
        -lfc_cutoff,
        lfc_cutoff
      ),
      linetype = "dashed"
    ) +
    geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed"
    ) +
    scale_color_manual(
      values = c(
        "Downregulated" = "#2166AC",
        "Not significant" = "grey70",
        "Upregulated" = "#B2182B"
      ),
      breaks = c(
        "Upregulated",
        "Downregulated",
        "Not significant"
      )
    ) +
    labs(
      title = title,
      x = "Shrunken log2 fold change",
      y = "-log10 adjusted p-value",
      color = NULL
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(
        hjust = 0.5
      )
    )

  if (nrow(labels_df) > 0) {
    volcano_plot <- volcano_plot +
      geom_text_repel(
        data = labels_df,
        aes(label = Gene),
        color = "black",
        size = 3,
        max.overlaps = Inf,
        box.padding = 0.4,
        point.padding = 0.2,
        show.legend = FALSE
      )
  }

  ggsave(
    filename = filename,
    plot = volcano_plot,
    width = 9,
    height = 7,
    dpi = 300
  )

  invisible(volcano_plot)
}

make_ma_plot <- function(
    result_object,
    filename,
    title,
    lfc_cutoff = 1
) {
  png(
    filename = filename,
    width = 2400,
    height = 1800,
    res = 300
  )

  plotMA(
    result_object,
    alpha = alpha_threshold,
    ylim = c(-10, 10),
    main = title
  )

  abline(
    h = c(
      -lfc_cutoff,
      lfc_cutoff
    ),
    col = "dodgerblue",
    lwd = 2,
    lty = 2
  )

  dev.off()
}

save_dotplot <- function(
    enrichment_object,
    filename,
    title,
    show_category = 20
) {
  enrichment_df <- as.data.frame(
    enrichment_object
  )

  if (nrow(enrichment_df) == 0) {
    return(invisible(NULL))
  }

  enrichment_plot <- dotplot(
    enrichment_object,
    showCategory = min(
      show_category,
      nrow(enrichment_df)
    )
  ) +
    ggtitle(title) +
    theme(
      plot.title = element_text(
        hjust = 0.5
      )
    )

  ggsave(
    filename = filename,
    plot = enrichment_plot,
    width = 10,
    height = 8,
    dpi = 300
  )

  invisible(enrichment_plot)
}

# ==============================================================================
# Gene annotation and enrichment functions
# ==============================================================================

annotate_result_table <- function(result_table) {
  annotation_columns <- c(
    "SYMBOL",
    "ENTREZID",
    "ENSEMBL",
    "GENENAME"
  )

  annotation <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(result_table$Gene),
    keytype = "SYMBOL",
    columns = annotation_columns
  )

  annotation <- annotation |>
    filter(!is.na(SYMBOL)) |>
    group_by(SYMBOL) |>
    summarise(
      ENTREZID = paste(
        unique(na.omit(ENTREZID)),
        collapse = ";"
      ),
      ENSEMBL = paste(
        unique(na.omit(ENSEMBL)),
        collapse = ";"
      ),
      GENENAME = paste(
        unique(na.omit(GENENAME)),
        collapse = ";"
      ),
      .groups = "drop"
    )

  result_table |>
    left_join(
      annotation,
      by = c("Gene" = "SYMBOL")
    )
}

get_hallmark_gene_sets <- function() {
  hallmark_table <- tryCatch(
    msigdbr(
      species = "Homo sapiens",
      collection = "H"
    ),
    error = function(error_condition) {
      msigdbr(
        species = "Homo sapiens",
        category = "H"
      )
    }
  )

  gene_column <- if (
    "gene_symbol" %in% colnames(hallmark_table)
  ) {
    "gene_symbol"
  } else {
    "human_gene_symbol"
  }

  pathway_column <- if (
    "gs_name" %in% colnames(hallmark_table)
  ) {
    "gs_name"
  } else {
    stop(
      "The MSigDB table does not contain a gs_name column."
    )
  }

  term2gene <- hallmark_table |>
    select(
      all_of(pathway_column),
      all_of(gene_column)
    ) |>
    distinct()

  colnames(term2gene) <- c(
    "term",
    "gene"
  )

  pathway_list <- split(
    term2gene$gene,
    term2gene$term
  )

  list(
    term2gene = term2gene,
    pathways = pathway_list
  )
}

run_overrepresentation <- function(
    genes,
    direction,
    contrast_directory,
    hallmark_sets
) {
  direction_directory <- file.path(
    contrast_directory,
    direction
  )

  dir.create(
    direction_directory,
    recursive = TRUE,
    showWarnings = FALSE
  )

  gene_table <- data.frame(
    Gene = unique(genes),
    stringsAsFactors = FALSE
  )

  write.table(
    gene_table,
    file.path(
      direction_directory,
      paste0(
        direction,
        "_significant_genes.tsv"
      )
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  if (length(unique(genes)) == 0) {
    message(
      "No ",
      direction,
      " genes passed the selected thresholds."
    )

    return(
      invisible(NULL)
    )
  }

  message(
    "Running ",
    direction,
    " functional enrichment for ",
    length(unique(genes)),
    " genes."
  )

  # GO enrichment
  ego <- tryCatch(
    enrichGO(
      gene = unique(genes),
      OrgDb = org.Hs.eg.db,
      keyType = "SYMBOL",
      ont = "ALL",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05,
      readable = TRUE
    ),
    error = function(error_condition) {
      warning(
        "GO enrichment failed: ",
        conditionMessage(error_condition)
      )
      NULL
    }
  )

  if (!is.null(ego)) {
    write.table(
      as.data.frame(ego),
      file.path(
        direction_directory,
        paste0(
          direction,
          "_GO_enrichment.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    save_dotplot(
      ego,
      file.path(
        direction_directory,
        paste0(
          direction,
          "_GO_enrichment.png"
        )
      ),
      paste(
        direction,
        "GO enrichment"
      ),
      show_categories
    )
  }

  # SYMBOL to ENTREZ conversion
  entrez_table <- tryCatch(
    bitr(
      unique(genes),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    ),
    error = function(error_condition) {
      warning(
        "Gene-symbol to Entrez conversion failed: ",
        conditionMessage(error_condition)
      )
      data.frame()
    }
  )

  write.table(
    entrez_table,
    file.path(
      direction_directory,
      paste0(
        direction,
        "_SYMBOL_to_ENTREZID.tsv"
      )
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # KEGG enrichment
  if (
    nrow(entrez_table) > 0
  ) {
    ekegg <- tryCatch(
      enrichKEGG(
        gene = unique(entrez_table$ENTREZID),
        organism = "hsa",
        keyType = "kegg",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05
      ),
      error = function(error_condition) {
        warning(
          "KEGG enrichment failed: ",
          conditionMessage(error_condition)
        )
        NULL
      }
    )

    if (!is.null(ekegg)) {
      write.table(
        as.data.frame(ekegg),
        file.path(
          direction_directory,
          paste0(
            direction,
            "_KEGG_enrichment.tsv"
          )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )

      save_dotplot(
        ekegg,
        file.path(
          direction_directory,
          paste0(
            direction,
            "_KEGG_enrichment.png"
          )
        ),
        paste(
          direction,
          "KEGG enrichment"
        ),
        show_categories
      )
    }
  }

  # Hallmark overrepresentation
  hallmark_ora <- tryCatch(
    enricher(
      gene = unique(genes),
      TERM2GENE = hallmark_sets$term2gene,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.05
    ),
    error = function(error_condition) {
      warning(
        "Hallmark enrichment failed: ",
        conditionMessage(error_condition)
      )
      NULL
    }
  )

  if (!is.null(hallmark_ora)) {
    write.table(
      as.data.frame(hallmark_ora),
      file.path(
        direction_directory,
        paste0(
          direction,
          "_Hallmark_enrichment.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    save_dotplot(
      hallmark_ora,
      file.path(
        direction_directory,
        paste0(
          direction,
          "_Hallmark_enrichment.png"
        )
      ),
      paste(
        direction,
        "MSigDB Hallmark enrichment"
      ),
      show_categories
    )
  }

  invisible(
    list(
      GO = ego,
      KEGG = if (exists("ekegg")) ekegg else NULL,
      Hallmark = hallmark_ora
    )
  )
}

run_fgsea_analysis <- function(
    result_table,
    contrast_directory,
    hallmark_sets
) {
  ranked_table <- result_table |>
    filter(
      !is.na(log2FoldChange),
      is.finite(log2FoldChange)
    ) |>
    select(
      Gene,
      log2FoldChange
    ) |>
    group_by(Gene) |>
    summarise(
      log2FoldChange = mean(log2FoldChange),
      .groups = "drop"
    ) |>
    arrange(desc(log2FoldChange))

  ranked_genes <- ranked_table$log2FoldChange
  names(ranked_genes) <- ranked_table$Gene

  ranked_genes <- sort(
    ranked_genes,
    decreasing = TRUE
  )

  write.table(
    ranked_table,
    file.path(
      contrast_directory,
      "GSEA_ranked_gene_list.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  fgsea_result <- tryCatch(
    fgsea(
      pathways = hallmark_sets$pathways,
      stats = ranked_genes,
      minSize = 15,
      maxSize = 500,
      eps = 0
    ),
    error = function(error_condition) {
      warning(
        "FGSEA failed: ",
        conditionMessage(error_condition)
      )
      NULL
    }
  )

  if (is.null(fgsea_result)) {
    return(invisible(NULL))
  }

  fgsea_table <- as.data.frame(
    fgsea_result
  ) |>
    arrange(padj, desc(abs(NES)))

  if (
    "leadingEdge" %in% colnames(fgsea_table)
  ) {
    fgsea_table$leadingEdge <- vapply(
      fgsea_table$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }

  write.table(
    fgsea_table,
    file.path(
      contrast_directory,
      "GSEA_Hallmark_all.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  for (direction in c(
    "Upregulated",
    "Downregulated"
  )) {
    if (direction == "Upregulated") {
      direction_table <- fgsea_table |>
        filter(NES > 0)
    } else {
      direction_table <- fgsea_table |>
        filter(NES < 0)
    }

    direction_table <- direction_table |>
      arrange(padj, desc(abs(NES)))

    write.table(
      direction_table,
      file.path(
        contrast_directory,
        paste0(
          "GSEA_Hallmark_",
          direction,
          ".tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    plot_table <- direction_table |>
      filter(!is.na(padj)) |>
      slice_head(n = show_categories)

    if (nrow(plot_table) > 0) {
      gsea_plot <- ggplot(
        plot_table,
        aes(
          x = reorder(pathway, NES),
          y = NES,
          fill = -log10(
            pmax(
              padj,
              .Machine$double.xmin
            )
          )
        )
      ) +
        geom_col() +
        coord_flip() +
        labs(
          title = paste(
            direction,
            "Hallmark GSEA"
          ),
          x = "Pathway",
          y = "Normalized enrichment score",
          fill = "-log10 adjusted p-value"
        ) +
        theme_bw()

      ggsave(
        filename = file.path(
          contrast_directory,
          paste0(
            "GSEA_Hallmark_",
            direction,
            ".png"
          )
        ),
        plot = gsea_plot,
        width = 10,
        height = 8,
        dpi = 300
      )
    }
  }

  invisible(fgsea_table)
}

# ==============================================================================
# Determine contrasts from metadata
# ==============================================================================

determine_contrasts <- function(metadata) {
  groups <- unique(
    metadata$Group
  )

  if (
    all(c("H", "R") %in% groups)
  ) {
    return(
      data.frame(
        Numerator = "R",
        Denominator = "H",
        stringsAsFactors = FALSE
      )
    )
  }

  if (
    all(
      c(
        "Control",
        "NR",
        "R"
      ) %in% groups
    )
  ) {
    return(
      data.frame(
        Numerator = c(
          "NR",
          "R",
          "R"
        ),
        Denominator = c(
          "Control",
          "Control",
          "NR"
        ),
        stringsAsFactors = FALSE
      )
    )
  }

  if (length(groups) == 2) {
    return(
      data.frame(
        Numerator = groups[2],
        Denominator = groups[1],
        stringsAsFactors = FALSE
      )
    )
  }

  stop(
    "The script could not infer the required contrasts from groups: ",
    paste(
      groups,
      collapse = ", "
    )
  )
}

# ==============================================================================
# Read and align input data
# ==============================================================================

count_matrix <- read_count_matrix(
  count_file
)

metadata <- read_metadata(
  metadata_file
)

missing_from_metadata <- setdiff(
  colnames(count_matrix),
  metadata$Sample
)

missing_from_counts <- setdiff(
  metadata$Sample,
  colnames(count_matrix)
)

if (
  length(missing_from_metadata) > 0 ||
    length(missing_from_counts) > 0
) {
  stop(
    paste0(
      "Count-matrix columns and metadata samples do not match.\n",
      "Missing from metadata: ",
      ifelse(
        length(missing_from_metadata) == 0,
        "None",
        paste(
          missing_from_metadata,
          collapse = ", "
        )
      ),
      "\nMissing from count matrix: ",
      ifelse(
        length(missing_from_counts) == 0,
        "None",
        paste(
          missing_from_counts,
          collapse = ", "
        )
      )
    )
  )
}

metadata <- metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(metadata),
    colnames(count_matrix)
  )
)

write.table(
  metadata,
  file.path(
    output_directory,
    paste0(
      analysis_name,
      "_metadata_used.tsv"
    )
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

sample_summary <- metadata |>
  count(
    CellType,
    Group,
    name = "NumberOfPseudobulkSamples"
  )

write.table(
  sample_summary,
  file.path(
    output_directory,
    paste0(
      analysis_name,
      "_sample_summary.tsv"
    )
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(sample_summary)

contrasts <- determine_contrasts(
  metadata
)

write.table(
  contrasts,
  file.path(
    output_directory,
    paste0(
      analysis_name,
      "_contrasts.tsv"
    )
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

hallmark_sets <- get_hallmark_gene_sets()

# ==============================================================================
# Run DESeq2 independently for each cell type and contrast
# ==============================================================================

all_result_summaries <- list()
all_deseq_objects <- list()

cell_types <- unique(
  metadata$CellType
)

for (cell_type in cell_types) {
  safe_cell_type <- gsub(
    "[^A-Za-z0-9._-]",
    "_",
    cell_type
  )

  cell_type_directory <- file.path(
    output_directory,
    safe_cell_type
  )

  dir.create(
    cell_type_directory,
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (contrast_index in seq_len(nrow(contrasts))) {
    numerator <- contrasts$Numerator[contrast_index]
    denominator <- contrasts$Denominator[contrast_index]

    selected_samples <- rownames(metadata)[
      metadata$CellType == cell_type &
        metadata$Group %in% c(
          numerator,
          denominator
        )
    ]

    selected_metadata <- metadata[
      selected_samples,
      ,
      drop = FALSE
    ]

    group_counts <- table(
      selected_metadata$Group
    )

    if (
      !all(
        c(
          numerator,
          denominator
        ) %in% names(group_counts)
      )
    ) {
      warning(
        "Skipping ",
        cell_type,
        " ",
        numerator,
        " vs ",
        denominator,
        ": one group is absent."
      )
      next
    }

    if (
      any(
        group_counts[
          c(
            numerator,
            denominator
          )
        ] < 2
      )
    ) {
      warning(
        "Skipping ",
        cell_type,
        " ",
        numerator,
        " vs ",
        denominator,
        ": fewer than two pseudobulk replicates in one group."
      )
      next
    }

    selected_counts <- count_matrix[
      ,
      selected_samples,
      drop = FALSE
    ]

    # Keep genes with at least minimum_count reads in at least
    # minimum_samples_with_count pseudobulk samples.
    keep_genes <- rowSums(
      selected_counts >= minimum_count
    ) >= minimum_samples_with_count

    selected_counts <- selected_counts[
      keep_genes,
      ,
      drop = FALSE
    ]

    if (nrow(selected_counts) == 0) {
      warning(
        "No genes passed filtering for ",
        cell_type,
        " ",
        numerator,
        " vs ",
        denominator
      )
      next
    }

    selected_metadata$Group <- factor(
      selected_metadata$Group,
      levels = c(
        denominator,
        numerator
      )
    )

    contrast_name <- paste0(
      numerator,
      "_vs_",
      denominator
    )

    contrast_directory <- file.path(
      cell_type_directory,
      contrast_name
    )

    dir.create(
      contrast_directory,
      recursive = TRUE,
      showWarnings = FALSE
    )

    message(
      "\n============================================================"
    )
    message(
      "Cell type: ",
      cell_type
    )
    message(
      "Contrast: ",
      numerator,
      " vs ",
      denominator
    )
    message(
      "Genes after filtering: ",
      nrow(selected_counts)
    )
    message(
      "Samples: ",
      paste(
        names(group_counts),
        group_counts,
        sep = "=",
        collapse = ", "
      )
    )
    message(
      "============================================================"
    )

    dds <- DESeqDataSetFromMatrix(
      countData = selected_counts,
      colData = selected_metadata,
      design = ~ Group
    )

    dds <- DESeq(
      dds,
      quiet = TRUE
    )

    coefficient_names <- resultsNames(
      dds
    )

    expected_coefficient <- paste0(
      "Group_",
      make.names(numerator),
      "_vs_",
      make.names(denominator)
    )

    coefficient_name <- coefficient_names[
      coefficient_names == expected_coefficient
    ]

    if (length(coefficient_name) != 1) {
      non_intercept_coefficients <- setdiff(
        coefficient_names,
        "Intercept"
      )

      if (length(non_intercept_coefficients) != 1) {
        stop(
          "Could not uniquely identify the DESeq2 coefficient for ",
          contrast_name,
          ". Available coefficients: ",
          paste(
            coefficient_names,
            collapse = ", "
          )
        )
      }

      coefficient_name <- non_intercept_coefficients
    }

    raw_result <- results(
      dds,
      name = coefficient_name,
      alpha = alpha_threshold
    )

    # apeglm is the recommended heavy-tailed prior shrinker for coefficients.
    shrunken_result <- lfcShrink(
      dds = dds,
      coef = coefficient_name,
      type = "apeglm"
    )

    result_table <- as.data.frame(
      shrunken_result
    ) |>
      rownames_to_column("Gene") |>
      mutate(
        Direction = case_when(
          !is.na(padj) &
            padj < alpha_threshold &
            log2FoldChange >= lfc_threshold ~ "Upregulated",
          !is.na(padj) &
            padj < alpha_threshold &
            log2FoldChange <= -lfc_threshold ~ "Downregulated",
          TRUE ~ "Not significant"
        )
      ) |>
      arrange(
        is.na(padj),
        padj,
        desc(abs(log2FoldChange))
      )

    # Keep the unshrunken LFC and test statistics for transparency.
    raw_result_table <- as.data.frame(
      raw_result
    ) |>
      rownames_to_column("Gene") |>
      select(
        Gene,
        raw_log2FoldChange = log2FoldChange,
        raw_lfcSE = lfcSE,
        raw_stat = stat,
        raw_pvalue = pvalue,
        raw_padj = padj
      )

    result_table <- result_table |>
      left_join(
        raw_result_table,
        by = "Gene"
      )

    annotated_result <- annotate_result_table(
      result_table
    )

    write.table(
      annotated_result,
      file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_DESeq2_apeglm_results.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    normalized_counts <- counts(
      dds,
      normalized = TRUE
    )

    write.table(
      data.frame(
        Gene = rownames(normalized_counts),
        normalized_counts,
        check.names = FALSE
      ),
      file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_normalized_counts.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    make_ma_plot(
      result_object = shrunken_result,
      filename = file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_MA_apeglm.png"
        )
      ),
      title = paste(
        cell_type,
        numerator,
        "vs",
        denominator
      ),
      lfc_cutoff = lfc_threshold
    )

    make_volcano(
      result_table = result_table,
      filename = file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_Volcano_apeglm.png"
        )
      ),
      title = paste(
        cell_type,
        numerator,
        "vs",
        denominator
      ),
      lfc_cutoff = lfc_threshold,
      padj_cutoff = alpha_threshold,
      top_n = top_labels_volcano
    )

    upregulated_genes <- result_table |>
      filter(Direction == "Upregulated") |>
      pull(Gene)

    downregulated_genes <- result_table |>
      filter(Direction == "Downregulated") |>
      pull(Gene)

    enrichment_up <- run_overrepresentation(
      genes = upregulated_genes,
      direction = "Upregulated",
      contrast_directory = contrast_directory,
      hallmark_sets = hallmark_sets
    )

    enrichment_down <- run_overrepresentation(
      genes = downregulated_genes,
      direction = "Downregulated",
      contrast_directory = contrast_directory,
      hallmark_sets = hallmark_sets
    )

    fgsea_result <- run_fgsea_analysis(
      result_table = result_table,
      contrast_directory = contrast_directory,
      hallmark_sets = hallmark_sets
    )

    result_summary <- data.frame(
      Analysis = analysis_name,
      CellType = cell_type,
      Numerator = numerator,
      Denominator = denominator,
      NumberOfSamplesNumerator =
        unname(group_counts[numerator]),
      NumberOfSamplesDenominator =
        unname(group_counts[denominator]),
      GenesTested = nrow(result_table),
      SignificantUpregulated =
        sum(
          result_table$Direction == "Upregulated"
        ),
      SignificantDownregulated =
        sum(
          result_table$Direction == "Downregulated"
        ),
      SignificantAnyDirection =
        sum(
          result_table$Direction != "Not significant"
        ),
      Alpha = alpha_threshold,
      AbsoluteLFCThreshold = lfc_threshold,
      stringsAsFactors = FALSE
    )

    write.table(
      result_summary,
      file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_summary.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    result_key <- paste(
      safe_cell_type,
      contrast_name,
      sep = "__"
    )

    all_result_summaries[[result_key]] <- result_summary

    all_deseq_objects[[result_key]] <- list(
      dds = dds,
      raw_result = raw_result,
      shrunken_result = shrunken_result,
      annotated_result = annotated_result,
      enrichment_up = enrichment_up,
      enrichment_down = enrichment_down,
      fgsea = fgsea_result
    )

    saveRDS(
      all_deseq_objects[[result_key]],
      file.path(
        contrast_directory,
        paste0(
          safe_cell_type,
          "_",
          contrast_name,
          "_DESeq2_results.rds"
        )
      )
    )
  }
}

# ==============================================================================
# Combined summaries
# ==============================================================================

if (length(all_result_summaries) > 0) {
  combined_summary <- bind_rows(
    all_result_summaries
  )

  write.table(
    combined_summary,
    file.path(
      output_directory,
      paste0(
        analysis_name,
        "_all_contrasts_summary.tsv"
      )
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

saveRDS(
  all_deseq_objects,
  file.path(
    output_directory,
    paste0(
      analysis_name,
      "_all_DESeq2_results.rds"
    )
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    output_directory,
    paste0(
      analysis_name,
      "_sessionInfo.txt"
    )
  )
)

message(
  "\nDifferential-expression analysis completed successfully."
)
message(
  "Output directory: ",
  output_directory
)
