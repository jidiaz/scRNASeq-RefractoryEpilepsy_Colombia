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

# Command-line arguments
args <- commandArgs(trailingOnly = TRUE)

count_file <- args[1]
metadata_file <- args[2]
output_dir <- args[3]

analysis_name <- ifelse(
  length(args) >= 4,
  args[4],
  tools::file_path_sans_ext(basename(count_file))
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Thresholds
alpha <- 0.05
lfc_cutoff <- 1
minimum_count <- 10
minimum_samples <- 2
top_labels <- 15
show_categories <- 20

set.seed(123)

# Read count matrix
count_table <- fread(
  count_file,
  data.table = FALSE,
  check.names = FALSE
)

genes <- count_table$Gene
count_table$Gene <- NULL

count_matrix <- as.matrix(count_table)
rownames(count_matrix) <- genes
storage.mode(count_matrix) <- "integer"

# Read metadata
metadata <- fread(
  metadata_file,
  sep = "\t",
  data.table = FALSE,
  check.names = FALSE
)

metadata <- metadata[
  ,
  c("Sample", "Group", "CellType")
]

rownames(metadata) <- metadata$Sample

# Match metadata to count columns
metadata <- metadata[
  colnames(count_matrix),
  ,
  drop = FALSE
]

metadata$Group <- as.character(metadata$Group)
metadata$CellType <- as.character(metadata$CellType)

# Save metadata and sample summary
write.table(metadata,file.path(output_dir,paste0(analysis_name, "_metadata_used.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

sample_summary <- metadata |>
  count(
    CellType,
    Group,
    name = "NumberOfPseudobulkSamples"
  )

write.table(sample_summary,file.path(output_dir,paste0(analysis_name, "_sample_summary.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

print(sample_summary)

# Determine contrasts
groups <- unique(metadata$Group)

if (all(c("H", "R") %in% groups)) {

  contrasts <- data.frame(
    Numerator = "R",
    Denominator = "H"
  )

} else if (all(c("Control", "NR", "R") %in% groups)) {

  contrasts <- data.frame(
    Numerator = c("NR", "R", "R"),
    Denominator = c("Control", "Control", "NR")
  )

} else {

  contrasts <- data.frame(
    Numerator = groups[2],
    Denominator = groups[1]
  )
}

write.table(contrasts,file.path(output_dir,paste0(analysis_name, "_contrasts.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

# Hallmark gene sets
hallmark_table <- msigdbr(
  species = "Homo sapiens",
  collection = "H"
)

hallmark_term2gene <- hallmark_table |>
  select(
    gs_name,
    gene_symbol
  ) |>
  distinct()

colnames(hallmark_term2gene) <- c(
  "term",
  "gene"
)

hallmark_pathways <- split(
  hallmark_term2gene$gene,
  hallmark_term2gene$term
)

# Annotate genes
annotate_results <- function(result_table) {

  annotation <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = unique(result_table$Gene),
    keytype = "SYMBOL",
    columns = c(
      "ENTREZID",
      "ENSEMBL",
      "GENENAME"
    )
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

# Volcano plot
make_volcano <- function(
    result_table,
    filename,
    title
) {

  plot_data <- result_table |>
    filter(
      !is.na(padj),
      is.finite(log2FoldChange)
    ) |>
    mutate(
      negLog10Padj = -log10(padj),
      Status = case_when(
        padj < alpha &
          log2FoldChange >= lfc_cutoff ~ "Upregulated",
        padj < alpha &
          log2FoldChange <= -lfc_cutoff ~ "Downregulated",
        TRUE ~ "Not significant"
      )
    )

  labels <- plot_data |>
    filter(Status != "Not significant") |>
    arrange(
      padj,
      desc(abs(log2FoldChange))
    ) |>
    slice_head(n = top_labels)

  p <- ggplot(plot_data,aes(x = log2FoldChange,y = negLog10Padj,color = Status)) +
    geom_point(alpha = 0.65,size = 1) +geom_vline(xintercept = c(-lfc_cutoff,lfc_cutoff),linetype = "dashed") +
    geom_hline(yintercept = -log10(alpha),linetype = "dashed") +
    scale_color_manual(values = c("Downregulated" = "#2166AC","Not significant" = "grey70","Upregulated" = "#B2182B")) +
    labs(title = title,x = "Shrunken log2 fold change",y = "-log10 adjusted p-value",color = NULL) +
    theme_bw()

  if (nrow(labels) > 0) {

    p <- p +
      geom_text_repel(
        data = labels,
        aes(label = Gene),
        color = "black",
        size = 3,
        max.overlaps = Inf,
        show.legend = FALSE
      )
  }

  ggsave(filename,p,width = 9,height = 7,dpi = 300)
}

# MA plot
make_ma_plot <- function(
    result_object,
    filename,
    title
) {

  png(filename,width = 2400,height = 1800,res = 300)

  plotMA(result_object,alpha = alpha,ylim = c(-10, 10),main = title)

  abline(h = c(-lfc_cutoff,lfc_cutoff),lty = 2)

  dev.off()
}

# Save enrichment table and dotplot
save_enrichment <- function(
    enrichment,
    filename,
    plot_filename,
    title
) {

  result <- as.data.frame(enrichment)

  write.table(result,filename,sep = "\t",quote = FALSE,row.names = FALSE)

  if (nrow(result) > 0) {

    p <- dotplot(enrichment,showCategory = min(show_categories,nrow(result))) +
      ggtitle(title)

    ggsave(plot_filename,p,width = 10,height = 8,dpi = 300)
  }
}

# Run enrichment for one direction
run_enrichment <- function(
    genes,
    direction,
    contrast_dir
) {

  direction_dir <- file.path(
    contrast_dir,
    direction
  )

  dir.create(
    direction_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  genes <- unique(genes)

  write.table(data.frame(Gene = genes),file.path(direction_dir,paste0(direction, "_significant_genes.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

  if (length(genes) == 0) {
    return(NULL)
  }

  # GO
  go_result <- enrichGO(
    gene = genes,
    OrgDb = org.Hs.eg.db,
    keyType = "SYMBOL",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = alpha,
    qvalueCutoff = alpha,
    readable = TRUE
  )

  save_enrichment(go_result,
    file.path(direction_dir,
      paste0(direction, "_GO_enrichment.tsv")),
    file.path(direction_dir,paste0(direction, "_GO_enrichment.png")),
    paste(direction, "GO enrichment"))

  # KEGG
  entrez <- bitr(
    genes,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )

  write.table(
    entrez,
    file.path(
      direction_dir, paste0(direction, "_SYMBOL_to_ENTREZID.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  if (nrow(entrez) > 0) {

    kegg_result <- enrichKEGG(
      gene = unique(entrez$ENTREZID),
      organism = "hsa",
      pAdjustMethod = "BH",
      pvalueCutoff = alpha,
      qvalueCutoff = alpha
    )

    save_enrichment(
      kegg_result,
      file.path(
        direction_dir,paste0(direction, "_KEGG_enrichment.tsv")
      ),
      file.path(
        direction_dir, paste0(direction, "_KEGG_enrichment.png")
      ),
      paste(direction, "KEGG enrichment")
    )
  }

  # Hallmark ORA
  hallmark_result <- enricher(
    gene = genes,
    TERM2GENE = hallmark_term2gene,
    pAdjustMethod = "BH",
    pvalueCutoff = alpha,
    qvalueCutoff = alpha
  )

  save_enrichment(
    hallmark_result,
    file.path(
      direction_dir,
      paste0(direction, "_Hallmark_enrichment.tsv")
    ),
    file.path(
      direction_dir,
      paste0(direction, "_Hallmark_enrichment.png")
    ),
    paste(direction, "Hallmark enrichment")
  )

  list(
    GO = go_result,
    KEGG = if (exists("kegg_result")) kegg_result else NULL,
    Hallmark = hallmark_result
  )
}

# Run Hallmark GSEA
run_gsea <- function(
    result_table,
    contrast_dir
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

  write.table(ranked_table,file.path(contrast_dir,"GSEA_ranked_gene_list.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

  gsea_result <- fgsea(
    pathways = hallmark_pathways,
    stats = ranked_genes,
    minSize = 15,
    maxSize = 500,
    eps = 0
  )

  gsea_table <- as.data.frame(gsea_result) |>
    arrange(
      padj,
      desc(abs(NES))
    )

  if ("leadingEdge" %in% colnames(gsea_table)) {

    gsea_table$leadingEdge <- vapply(
      gsea_table$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }

  write.table(gsea_table,file.path(contrast_dir,"GSEA_Hallmark_all.tsv"),sep = "\t",quote = FALSE,row.names = FALSE)

  for (direction in c(
    "Upregulated",
    "Downregulated"
  )) {

    if (direction == "Upregulated") {

      direction_table <- gsea_table |>
        filter(NES > 0)

    } else {

      direction_table <- gsea_table |>
        filter(NES < 0)
    }

    write.table(direction_table,file.path(contrast_dir,paste0("GSEA_Hallmark_",direction,".tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

    plot_table <- direction_table |>
      filter(!is.na(padj)) |>
      slice_head(n = show_categories)

    if (nrow(plot_table) > 0) {

      p <- ggplot(plot_table,aes(x = reorder(pathway, NES),y = NES,fill = -log10(padj))) +
        geom_col() + coord_flip() +
        labs(title = paste(direction,"Hallmark GSEA"),x = "Pathway",y = "Normalized enrichment score",fill = "-log10 adjusted p-value") +
        theme_bw()

      ggsave(file.path(contrast_dir,paste0("GSEA_Hallmark_",direction,".png")),p,width = 10,height = 8,dpi = 300)
    }
  }

  gsea_table
}

# Run DESeq2 for each cell type and contrast
all_summaries <- list()
all_results <- list()

for (cell_type in unique(metadata$CellType)) {

  safe_cell_type <- gsub(
    "[^A-Za-z0-9._-]",
    "_",
    cell_type
  )

  cell_type_dir <- file.path(
    output_dir,
    safe_cell_type
  )

  dir.create(
    cell_type_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  for (i in seq_len(nrow(contrasts))) {

    numerator <- contrasts$Numerator[i]
    denominator <- contrasts$Denominator[i]

    selected_samples <- rownames(metadata)[
      metadata$CellType == cell_type & metadata$Group %in% c(numerator,denominator)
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
      !all(c(numerator,denominator) %in% names(group_counts))
    ) {
      next
    }

    if (
      any(group_counts[c(numerator,denominator)] < 2)
    ) {
      next
    }

    selected_counts <- count_matrix[
      ,
      selected_samples,
      drop = FALSE
    ]

    keep_genes <- rowSums(
      selected_counts >= minimum_count
    ) >= minimum_samples

    selected_counts <- selected_counts[
      keep_genes,
      ,
      drop = FALSE
    ]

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

    contrast_dir <- file.path(
      cell_type_dir,
      contrast_name
    )

    dir.create(
      contrast_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    cat("\nCell type:",cell_type,"\nContrast:",contrast_name,"\nGenes:",nrow(selected_counts),"\n")

    dds <- DESeqDataSetFromMatrix(
      countData = selected_counts,
      colData = selected_metadata,
      design = ~ Group
    )

    dds <- DESeq(
      dds,
      quiet = TRUE
    )

    coefficient <- resultsNames(dds)[2]

    raw_result <- results(
      dds,
      name = coefficient,
      alpha = alpha
    )

    shrunken_result <- lfcShrink(
      dds,
      coef = coefficient,
      type = "apeglm"
    )

    result_table <- as.data.frame(
      shrunken_result
    ) |>
      rownames_to_column("Gene") |>
      mutate(
        Direction = case_when(
          !is.na(padj) &
            padj < alpha &
            log2FoldChange >= lfc_cutoff ~ "Upregulated",
          !is.na(padj) &
            padj < alpha &
            log2FoldChange <= -lfc_cutoff ~ "Downregulated",
          TRUE ~ "Not significant"
        )
      )

    raw_table <- as.data.frame(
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
        raw_table,
        by = "Gene"
      ) |>
      arrange(
        is.na(padj),
        padj,
        desc(abs(log2FoldChange))
      )

    annotated_result <- annotate_results(
      result_table
    )

    result_file <- file.path(
      contrast_dir,
      paste0(
        safe_cell_type,
        "_",
        contrast_name,
        "_DESeq2_apeglm_results.tsv"
      )
    )

    write.table(annotated_result,result_file,sep = "\t",quote = FALSE,row.names = FALSE)

    normalized_counts <- counts(
      dds,
      normalized = TRUE
    )

    write.table(data.frame(Gene = rownames(normalized_counts),normalized_counts,
        check.names = FALSE),file.path(contrast_dir,paste0(safe_cell_type,"_",contrast_name,"_normalized_counts.tsv")),
    sep = "\t",quote = FALSE,row.names = FALSE)

    make_ma_plot(shrunken_result,
      file.path(contrast_dir,paste0(safe_cell_type,"_",contrast_name,"_MA_apeglm.png")),paste(cell_type,numerator,"vs",denominator))

    make_volcano(result_table,
      file.path(contrast_dir,paste0(safe_cell_type,"_",contrast_name,"_Volcano_apeglm.png")),paste(cell_type,numerator,"vs",denominator))

    up_genes <- result_table |>
      filter(Direction == "Upregulated") |>
      pull(Gene)

    down_genes <- result_table |>
      filter(Direction == "Downregulated") |>
      pull(Gene)

    enrichment_up <- run_enrichment(
      up_genes,
      "Upregulated",
      contrast_dir
    )

    enrichment_down <- run_enrichment(
      down_genes,
      "Downregulated",
      contrast_dir
    )

    gsea_result <- run_gsea(
      result_table,
      contrast_dir
    )

    summary_table <- data.frame(
      Analysis = analysis_name,
      CellType = cell_type,
      Numerator = numerator,
      Denominator = denominator,
      NumberOfSamplesNumerator = unname(
        group_counts[numerator]
      ),
      NumberOfSamplesDenominator = unname(
        group_counts[denominator]
      ),
      GenesTested = nrow(result_table),
      SignificantUpregulated = sum(
        result_table$Direction == "Upregulated"
      ),
      SignificantDownregulated = sum(
        result_table$Direction == "Downregulated"
      ),
      SignificantAnyDirection = sum(
        result_table$Direction != "Not significant"
      ),
      Alpha = alpha,
      AbsoluteLFCThreshold = lfc_cutoff
    )

    write.table(summary_table,
      file.path(contrast_dir,paste0(safe_cell_type,"_",contrast_name,"_summary.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)

    result_key <- paste(
      safe_cell_type,
      contrast_name,
      sep = "__"
    )

    all_summaries[[result_key]] <- summary_table

    all_results[[result_key]] <- list(
      dds = dds,
      raw_result = raw_result,
      shrunken_result = shrunken_result,
      annotated_result = annotated_result,
      enrichment_up = enrichment_up,
      enrichment_down = enrichment_down,
      fgsea = gsea_result
    )

    saveRDS(all_results[[result_key]],
      file.path(contrast_dir,paste0(safe_cell_type,"_",contrast_name,"_DESeq2_results.rds")))
  }
}

# Save combined results
if (length(all_summaries) > 0) {

  combined_summary <- bind_rows(
    all_summaries
  )

  write.table(combined_summary,
    file.path(output_dir,paste0(analysis_name,"_all_contrasts_summary.tsv")),sep = "\t",quote = FALSE,row.names = FALSE)
}

saveRDS(all_results,
  file.path(output_dir,paste0(analysis_name,"_all_DESeq2_results.rds")))

cat("\nDifferential-expression analysis completed\n")
