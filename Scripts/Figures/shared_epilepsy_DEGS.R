library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(svglite)

# =========================
# Input files
# =========================

glial <- read.delim(
  "/home/jorge-diaz/Desktop/DEG_EpilepsyPerCategory_glial.csv",
  sep = ",",
  header = TRUE,
  check.names = FALSE
)

neuronal <- read.delim(
  "/home/jorge-diaz/Desktop/DEG_EpilepsyPerCategory_neurons.csv",
  sep = ",",
  header = TRUE,
  check.names = FALSE
)

colnames(glial)[1] <- "Gene"
colnames(neuronal)[1] <- "Gene"

# =========================
# Merge shared genes
# =========================

shared_genes <- intersect(glial$Gene, neuronal$Gene)

merged <- neuronal %>%
  filter(Gene %in% shared_genes) %>%
  select(
    Gene,
    log2FC_excitatory,
    log2FC_inhibitory,
    Epilepsy_class_neuronal = Category
  ) %>%
  inner_join(
    glial %>%
      filter(Gene %in% shared_genes) %>%
      select(
        Gene,
        log2FC_astrocytes,
        log2FC_microglial,
        log2FC_oligo,
        log2FC_opc,
        Epilepsy_class_glial = Category
      ),
    by = "Gene"
  ) %>%
  mutate(
    Epilepsy_class = Epilepsy_class_neuronal,
    Class_match = Epilepsy_class_neuronal == Epilepsy_class_glial
  )

if (!all(merged$Class_match)) {
  warning("Some genes have different epilepsy classes between neuronal and glial tables.")
}

# =========================
# Matrix
# =========================

mat <- merged %>%
  select(
    Gene,
    Excitatory = log2FC_excitatory,
    Inhibitory = log2FC_inhibitory,
    Astrocytes = log2FC_astrocytes,
    Microglia = log2FC_microglial,
    Oligodendrocytes = log2FC_oligo,
    OPC = log2FC_opc
  ) %>%
  column_to_rownames("Gene") %>%
  as.matrix()

mat[mat == 0] <- NA

# =========================
# Neuronal-glial pattern
# =========================

get_pattern <- function(x) {
  neuronal_vals <- x[c("Excitatory", "Inhibitory")]
  glial_vals <- x[c("Astrocytes", "Microglia", "Oligodendrocytes", "OPC")]
  
  neuronal_vals <- neuronal_vals[!is.na(neuronal_vals)]
  glial_vals <- glial_vals[!is.na(glial_vals)]
  
  if (length(neuronal_vals) == 0 | length(glial_vals) == 0) {
    return("Mixed / compartment-specific")
  }
  
  n_sign <- unique(sign(neuronal_vals))
  g_sign <- unique(sign(glial_vals))
  
  if (length(n_sign) == 1 && length(g_sign) == 1 && n_sign == g_sign) {
    if (n_sign == 1) return("Consistent up")
    if (n_sign == -1) return("Consistent down")
  }
  
  if (length(n_sign) == 1 && length(g_sign) == 1 && n_sign != g_sign) {
    return("Opposite")
  }
  
  return("Mixed / compartment-specific")
}

pattern <- apply(mat, 1, get_pattern)

row_annot_df <- merged %>%
  select(Gene, Epilepsy_class) %>%
  mutate(
    Epilepsy_class = as.character(Epilepsy_class),
    `Neuronal-glial pattern` = pattern[Gene]
  ) %>%
  column_to_rownames("Gene")

# =========================
# Gene order
# =========================

gene_order <- row_annot_df %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  arrange(
    as.numeric(Epilepsy_class),
    factor(
      `Neuronal-glial pattern`,
      levels = c(
        "Consistent up",
        "Consistent down",
        "Opposite",
        "Mixed / compartment-specific"
      )
    ),
    Gene
  ) %>%
  pull(Gene)

mat <- mat[gene_order, ]
row_annot_df <- row_annot_df[gene_order, , drop = FALSE]

# =========================
# Colors
# =========================

log2fc_col <- colorRamp2(
  c(-5, 0, 5),
  c("#2166AC", "white", "#B2182B")
)

epilepsy_class_colors <- c(
  "1" = "#C51B4A",
  "2" = "#008B8B",
  "3" = "#F28E1C",
  "4" = "#6A3D9A"
)

pattern_colors <- c(
  "Consistent up" = "#2C9F45",
  "Consistent down" = "#E68600",
  "Opposite" = "#6A00A8",
  "Mixed / compartment-specific" = "#7F7F7F"
)

# =========================
# Annotations
# =========================

left_ha <- rowAnnotation(
  `Epilepsy gene class` = row_annot_df$Epilepsy_class,
  `Neuronal-glial pattern` = row_annot_df$`Neuronal-glial pattern`,
  col = list(
    `Epilepsy gene class` = epilepsy_class_colors,
    `Neuronal-glial pattern` = pattern_colors
  ),
  annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
  annotation_legend_param = list(
    `Epilepsy gene class` = list(
      title = "Epilepsy gene class\n(Zhang et al., 2024)",
      at = c("1", "2", "3", "4"),
      labels = c(
        "1: Core epilepsy symptom",
        "2: Developmental disorder\nwith epilepsy",
        "3: Systemic disorder\nwith epilepsy",
        "4: Candidate epilepsy-\nassociated gene"
      )
    ),
    `Neuronal-glial pattern` = list(
      title = "Neuronal-glial pattern",
      at = c(
        "Consistent up",
        "Consistent down",
        "Opposite",
        "Mixed / compartment-specific"
      ),
      labels = c(
        "Consistent up",
        "Consistent down",
        "Opposite",
        "Mixed / compartment-specific"
      )
    )
  )
)

# =========================
# Heatmap
# =========================

ht <- Heatmap(
  mat,
  name = "log2FC",
  col = log2fc_col,
  na_col = "grey85",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  left_annotation = left_ha,
  
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 8, fontface = "italic"),
  
  column_names_gp = gpar(fontsize = 9, fontface = "bold"),
  
  column_split = factor(
    c("Neurons", "Neurons", "Glia", "Glia", "Glia", "Glia"),
    levels = c("Neurons", "Glia")
  ),
  
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_title = c("Neurons", "Glia"),
  
  heatmap_legend_param = list(
    title = "log2FC\n(RE vs Controls)",
    at = c(-5, 0, 5),
    labels = c("-5", "0", "5")
  ),
  
  rect_gp = gpar(col = "white", lwd = 0.7)
)

# =========================
# Output
# =========================

out_png <- "/home/jorge-diaz/Desktop/shared_epilepsy_DEGs_heatmap.png"
out_svg <- "/home/jorge-diaz/Desktop/shared_epilepsy_DEGs_heatmap.svg"

png(out_png, width = 3300, height = 3000, res = 300)
draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  padding = unit(c(8, 8, 8, 8), "mm")
)
grid.text(
  "Grey indicates that the gene was not detected as differentially expressed in that cell type.",
  x = unit(0.52, "npc"),
  y = unit(0.015, "npc"),
  gp = gpar(fontsize = 9)
)
dev.off()

svglite(out_svg, width = 11, height = 10)
draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  padding = unit(c(8, 8, 8, 8), "mm")
)
grid.text(
  "Grey indicates that the gene was not detected as differentially expressed in that cell type.",
  x = unit(0.52, "npc"),
  y = unit(0.015, "npc"),
  gp = gpar(fontsize = 9)
)
dev.off()

message("Saved: ", out_png)
message("Saved: ", out_svg)