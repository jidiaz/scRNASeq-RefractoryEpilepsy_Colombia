library(ggplot2)
library(tidyr)
library(dplyr)

#final_table <- read.csv("~/Desktop/scExpression/Neurons/DEG_EpilepsyPerCategory_neurons.csv", sep=',', header=TRUE)
final_table <- read.csv("~/Desktop/scExpression/Glial/DEG_EpilepsyPerCategory_glial.csv", sep=',', header=TRUE)

# Transformar formato largo
final_table_long <- final_table %>%
  pivot_longer(
    cols = starts_with("log2FC_"), 
    names_to = "Cell_Type", 
    values_to = "log2FC"
  ) %>%
  mutate(
    log2FC = replace_na(log2FC, 0),
    Cell_Type = recode(Cell_Type, 
                       "log2FC_excitatory" = "Excitatory.neurons",
                       "log2FC_inhibitory" = "Inhibitory.neurons",
                       "log2FC_astrocytes" = "Astrocytes",
                       "log2FC_microglial" = "Microglial.cells",
                       "log2FC_oligo" = "Oligodendrocytes",
                       "log2FC_opc" = "OPC"
    )
  )

# Seleccionar top 60 genes por categoría
top_genes <- final_table_long %>%
  group_by(Category, X) %>%
  summarise(mean_abs_log2FC = mean(abs(log2FC), na.rm = TRUE), .groups = "drop") %>%
  group_by(Category) %>%
  slice_max(order_by = mean_abs_log2FC, n = 60) %>%
  ungroup()

# Filtrar solo top 60
final_filt <- final_table_long %>%
  semi_join(top_genes, by = c("Category", "X"))

# Reordenar genes
gene_order <- final_filt %>%
  group_by(X) %>%
  summarise(mean_log2FC = mean(log2FC, na.rm = TRUE)) %>%
  arrange(mean_log2FC) %>%
  pull(X)

final_filt$X <- factor(final_filt$X, levels = gene_order)

# Colores
cell_colors <- c(
  "Excitatory.neurons" = "#1e78b3",
  "Inhibitory.neurons" = "#ff3f3f",
  "Astrocytes" = "#00858a",
  "Microglial.cells" = "#683a99",
  "OPC" = "#ffa300",
  "Oligodendrocytes" = "#339e2b"
)

# Plot
p <- ggplot(final_filt, aes(x = log2FC, y = X, fill = Cell_Type)) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.7) + 
  theme_bw() +
  labs(
    x = "Log2FoldChange",
    y = "Genes (Top 60 por categoría)"
  ) +
  theme(
    axis.text.y = element_text(size = 7),
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = cell_colors) +
  facet_wrap(~ Category, scales = "free_y", nrow = 1)

p

# Guardado con mayor altura
ggsave("DEG_glial_barplot_top60.png",
       plot = p,
       width = 14,
       height = 10,
       dpi = 300)
