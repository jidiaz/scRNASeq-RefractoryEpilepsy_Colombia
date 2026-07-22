library(dplyr)

# ============================================================
# 1. Leer resultados
# ============================================================

data_exc <- read.csv(
  "Total_lncRNA_exc_DEA.csv",
  header = TRUE,
  sep = ","
)

data_inh <- read.csv(
  "Total_lncRNA_inh_DEA.csv",
  header = TRUE,
  sep = ","
)

# ============================================================
# 2. Función para filtrar lncRNAs diferencialmente expresados
# ============================================================

filter_lncRNAs <- function(results_table) {

  results_table %>%
    mutate(
      direction = case_when(
        log2FoldChange > 0 ~ "Upregulated",
        log2FoldChange < 0 ~ "Downregulated",
        TRUE ~ "No change"
      ),
      control_detection = case_when(
        is.na(TotalCountPfisterer2020) ~ "Unknown",
        TotalCountPfisterer2020 == 0 ~ "Not detected in controls",
        TotalCountPfisterer2020 > 0 ~ "Detected in controls"
      )
    ) %>%
    filter(
      Type == "lncRNA",
      !is.na(padj),
      padj < 0.01,
      abs(log2FoldChange) > 1
    )
}

# ============================================================
# 3. Listas completas de DE lncRNAs
# ============================================================

exc_lnc_de <- filter_lncRNAs(data_exc)
inh_lnc_de <- filter_lncRNAs(data_inh)

# Resumen por tipo celular y dirección
summary_all <- bind_rows(
  exc_lnc_de %>%
    mutate(cell_type = "Excitatory neurons"),
  inh_lnc_de %>%
    mutate(cell_type = "Inhibitory neurons")
) %>%
  count(cell_type, direction, name = "n_lncRNAs")

print(summary_all)

# ============================================================
# 4. Compartidos y específicos
# ============================================================

exc_genes <- unique(exc_lnc_de$gene)
inh_genes <- unique(inh_lnc_de$gene)

shared_lncRNAs <- intersect(exc_genes, inh_genes)
exc_specific <- setdiff(exc_genes, inh_genes)
inh_specific <- setdiff(inh_genes, exc_genes)

summary_overlap <- data.frame(
  category = c(
    "Shared",
    "Excitatory-specific",
    "Inhibitory-specific"
  ),
  n = c(
    length(shared_lncRNAs),
    length(exc_specific),
    length(inh_specific)
  )
)

print(summary_overlap)

# ============================================================
# 5. Comparación de dirección en los lncRNAs compartidos
# ============================================================

shared_comparison <- inner_join(
  exc_lnc_de %>%
    select(
      gene,
      baseMean_excitatory = baseMean,
      log2FC_excitatory = log2FoldChange,
      padj_excitatory = padj,
      TotalCount_control_excitatory = TotalCountPfisterer2020
    ),
  inh_lnc_de %>%
    select(
      gene,
      baseMean_inhibitory = baseMean,
      log2FC_inhibitory = log2FoldChange,
      padj_inhibitory = padj,
      TotalCount_control_inhibitory = TotalCountPfisterer2020
    ),
  by = "gene"
) %>%
  mutate(
    pattern = case_when(
      log2FC_excitatory > 0 &
        log2FC_inhibitory > 0 ~ "Upregulated in both",

      log2FC_excitatory < 0 &
        log2FC_inhibitory < 0 ~ "Downregulated in both",

      TRUE ~ "Opposite regulation"
    )
  )

summary_patterns <- shared_comparison %>%
  count(pattern, name = "n_lncRNAs")

print(summary_patterns)

# ============================================================
# 6. Subconjunto detectado en ambos grupos
# ============================================================

exc_lnc_detected_both <- exc_lnc_de %>%
  filter(
    baseMean > 10,
    TotalCountPfisterer2020 > 10
  )

inh_lnc_detected_both <- inh_lnc_de %>%
  filter(
    baseMean > 10,
    TotalCountPfisterer2020 > 10
  )

summary_detected_both <- bind_rows(
  exc_lnc_detected_both %>%
    mutate(cell_type = "Excitatory neurons"),
  inh_lnc_detected_both %>%
    mutate(cell_type = "Inhibitory neurons")
) %>%
  count(cell_type, direction, name = "n_lncRNAs")

print(summary_detected_both)

# ============================================================
# 7. Compartidos y específicos en el subconjunto conservador
# ============================================================

exc_genes_detected_both <- unique(exc_lnc_detected_both$gene)
inh_genes_detected_both <- unique(inh_lnc_detected_both$gene)

shared_lncRNAs_detected_both <- intersect(
  exc_genes_detected_both,
  inh_genes_detected_both
)

exc_specific_detected_both <- setdiff(
  exc_genes_detected_both,
  inh_genes_detected_both
)

inh_specific_detected_both <- setdiff(
  inh_genes_detected_both,
  exc_genes_detected_both
)

summary_overlap_detected_both <- data.frame(
  category = c(
    "Shared",
    "Excitatory-specific",
    "Inhibitory-specific"
  ),
  n = c(
    length(shared_lncRNAs_detected_both),
    length(exc_specific_detected_both),
    length(inh_specific_detected_both)
  )
)

print(summary_overlap_detected_both)

# ============================================================
# 8. Comparación de compartidos en el subconjunto conservador
# ============================================================

shared_comparison_detected_both <- inner_join(
  exc_lnc_detected_both %>%
    select(
      gene,
      baseMean_excitatory = baseMean,
      log2FC_excitatory = log2FoldChange,
      padj_excitatory = padj,
      TotalCount_control_excitatory = TotalCountPfisterer2020
    ),
  inh_lnc_detected_both %>%
    select(
      gene,
      baseMean_inhibitory = baseMean,
      log2FC_inhibitory = log2FoldChange,
      padj_inhibitory = padj,
      TotalCount_control_inhibitory = TotalCountPfisterer2020
    ),
  by = "gene"
) %>%
  mutate(
    pattern = case_when(
      log2FC_excitatory > 0 &
        log2FC_inhibitory > 0 ~ "Upregulated in both",

      log2FC_excitatory < 0 &
        log2FC_inhibitory < 0 ~ "Downregulated in both",

      TRUE ~ "Opposite regulation"
    )
  )

# ============================================================
# 9. Exportar archivos
# ============================================================

write.csv(
  exc_lnc_de,
  "Excitatory_DE_lncRNAs.csv",
  row.names = FALSE
)

write.csv(
  inh_lnc_de,
  "Inhibitory_DE_lncRNAs.csv",
  row.names = FALSE
)

write.csv(
  summary_all,
  "Summary_DE_lncRNAs_by_cell_type.csv",
  row.names = FALSE
)

write.csv(
  summary_overlap,
  "Summary_lncRNA_overlap.csv",
  row.names = FALSE
)

write.csv(
  shared_comparison,
  "Shared_DE_lncRNAs_exc_vs_inh.csv",
  row.names = FALSE
)

write.csv(
  exc_lnc_detected_both,
  "Excitatory_DE_lncRNAs_detected_in_both_groups.csv",
  row.names = FALSE
)

write.csv(
  inh_lnc_detected_both,
  "Inhibitory_DE_lncRNAs_detected_in_both_groups.csv",
  row.names = FALSE
)

write.csv(
  summary_detected_both,
  "Summary_DE_lncRNAs_detected_in_both_groups.csv",
  row.names = FALSE
)

write.csv(
  summary_overlap_detected_both,
  "Summary_lncRNA_overlap_detected_in_both_groups.csv",
  row.names = FALSE
)

write.csv(
  shared_comparison_detected_both,
  "Shared_DE_lncRNAs_detected_in_both_groups.csv",
  row.names = FALSE
)