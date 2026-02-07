library(ggplot2)
library(tidyr)
library(dplyr)

final_table <- read.csv("~/Desktop/scExpression/Neurons/DEG_EpilepsyPerCategory_neurons.csv", sep=',', header=T)

# Transformar los datos al formato largo y reemplazar NA por 0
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

# Ordenar los genes por promedio de log2FC
gene_order <- final_table_long %>%
  group_by(X) %>%
  summarise(mean_log2FC = mean(log2FC, na.rm = TRUE)) %>%
  arrange(mean_log2FC) %>%
  pull(X)

final_table_long$X <- factor(final_table_long$X, levels = gene_order)

# Nuevos colores
cell_colors <- c(
  "Excitatory.neurons" = "#1e78b3",
  "Inhibitory.neurons" = "#ff3f3f",
  "Astrocytes" = "#00858a",
  "Microglial.cells" = "#683a99",
  "OPC" = "#ffa300",
  "Oligodendrocytes" = "#339e2b"
)

# Crear gráfico
ggplot(final_table_long, aes(x = log2FC, y = X, fill = Cell_Type)) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.7) + 
  theme_bw() +
  labs(
    x = "Log2FoldChange",
    y = "Genes"
  ) +
  theme(
    axis.text.y = element_text(size = 8),
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "bottom"
  ) +
  scale_fill_manual(values = cell_colors) +
  facet_wrap(~ Category, scales = "free_y", nrow = 1)