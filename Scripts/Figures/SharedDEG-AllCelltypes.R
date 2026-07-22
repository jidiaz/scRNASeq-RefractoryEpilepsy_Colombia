library(dplyr)
library(tidyr)
library(tibble)
library(pheatmap)
library(reshape2)

df <- read.table("~/Desktop/DeSeqDuitama/shared-specific.csv", header = TRUE, sep = ",")
df <- df %>% mutate(Category = paste(CellType, Expression, sep = "_"))

# Lista de genes por categoría
genes_by_category <- df %>%group_by(Category) %>%
  summarise(Genes = list(unique(gene))) %>% deframe()

# Crear la matriz de coincidencias vacía
categories <- names(genes_by_category)
n <- length(categories)
overlap_matrix <- matrix(0, nrow = n, ncol = n, dimnames = list(categories, categories))

for (i in seq_along(categories)) {
  genes_i <- genes_by_category[[i]]
  for (j in seq_along(categories)) {
    genes_j <- genes_by_category[[j]]
    overlap <- length(intersect(genes_i, genes_j))
    total_genes_i <- length(genes_i)
    overlap_matrix[i, j] <- (overlap / total_genes_i) * 100
  }
}

# Convertir a formato largo
overlap_df <- melt(overlap_matrix, varnames = c("Category1", "Category2"), value.name = "SharedGenes")
#heatmap(overlap_matrix, scale = "none",margins = c(9.8,9.8))

# Total de genes por grupo (ya lo tienes)
total_genes <- sapply(genes_by_category, length)

# Genes exclusivos por grupo
exclusive_genes <- sapply(names(genes_by_category), function(cat) {
  other_cats <- setdiff(names(genes_by_category), cat)
  current_genes <- genes_by_category[[cat]]
  other_genes <- unique(unlist(genes_by_category[other_cats]))
  length(setdiff(current_genes, other_genes))
})

# Crear data frame de anotaciones
row_annotation <- data.frame(
  TotalGenes = total_genes,
  ExclusiveGenes = exclusive_genes
)

# Asegurar que los nombres de fila coincidan con los de la matriz
rownames(row_annotation) <- names(genes_by_category)

# Visualizar el heatmap con anotaciones
pheatmap(overlap_matrix,
         cluster_rows = TRUE, cluster_cols = TRUE,
         display_numbers = TRUE, number_format = "%.1f",
         main = "Percentage of shared DEGs",
         fontsize_row = 8, fontsize_col = 8,
         annotation_row = row_annotation
)