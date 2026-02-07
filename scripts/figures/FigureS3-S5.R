library(ggplot2)
library(dplyr)
library(scales)
library(viridis)

# Número de términos por CellType × ONTOLOGY
n_terms <- 10

# Leer datos
#df <- read.csv("~/Desktop/scExpression/EnrichmentUpGO.csv", sep = ",")
df <- read.csv("~/Desktop/scExpression/EnrichmentDownGO.csv", sep = ",")

# Transformación y limpieza
df <- df %>%
  mutate(
    p.adjust   = as.numeric(p.adjust),
    RichFactor = as.numeric(RichFactor),
    Count      = as.numeric(Count),
    log10_padj = -log10(p.adjust)
  )

# Filtrar top n_terms por CellType × ONTOLOGY
df_top <- df %>%
  filter(p.adjust <= 0.05) %>%
  group_by(CellType, ONTOLOGY) %>%
  arrange(p.adjust) %>%
  slice_head(n = n_terms) %>%
  ungroup()

# Orden CellType
df_top$CellType <- factor(df_top$CellType, levels = c(
  "Exc. neurons", "Inh. neurons", "Astrocytes", "Microglial", "Oligo", "Opc"
))

# Orden global de descripciones
order_desc <- df_top %>%
  arrange(RichFactor) %>%
  pull(Description) %>%
  unique()

df_top$Description <- factor(df_top$Description, levels = order_desc)

# Orden ontología
df_top$ONTOLOGY <- factor(df_top$ONTOLOGY, levels = c("BP", "CC", "MF"))

# Separar neuronas y glía
df_neurons <- df_top %>% filter(CellType %in% c("Exc. neurons", "Inh. neurons"))
df_glia    <- df_top %>% filter(CellType %in% c("Astrocytes", "Microglial", "Oligo", "Opc"))

# Gráfico neuronas
p_neurons <- ggplot(df_neurons, aes(x = RichFactor, y = Description,
                                    size = Count, color = log10_padj)) +
  geom_point(alpha = 0.9) +
  facet_grid(ONTOLOGY ~ CellType, scales = "free_y", space = "free_y") +
  scale_color_viridis_c(option = "plasma", name = "-log10(p.adjust)") +
  scale_size(range = c(2, 8)) +
  labs(
    title = "Top GO Terms – Neurons (p.adjust ≤ 0.05)",
    x = "Rich Factor",
    y = "GO Term"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 10),   # ← AUMENTADO
    panel.spacing = unit(1.3, "lines"),
    panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.6)
  )

# Gráfico glía
p_glia <- ggplot(df_glia, aes(x = RichFactor, y = Description,
                              size = Count, color = log10_padj)) +
  geom_point(alpha = 0.9) +
  facet_grid(ONTOLOGY ~ CellType, scales = "free_y", space = "free_y") +
  scale_color_viridis_c(option = "plasma", name = "-log10(p.adjust)") +
  scale_size(range = c(2, 8)) +
  labs(
    title = "Top GO Terms – Glial and Other Cells (p.adjust ≤ 0.05)",
    x = "Rich Factor",
    y = "GO Term"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 10),   # ← AUMENTADO
    panel.spacing = unit(1.3, "lines"),
    panel.border = element_rect(color = "grey60", fill = NA, linewidth = 0.6)
  )

print(p_neurons)
print(p_glia)

# Guardado opcional
ggsave("GO_bubble_neurons_top10_bigFont.png", p_neurons, width = 10, height = 8, dpi = 300)
ggsave("GO_bubble_glia_top10_bigFont.png",    p_glia,    width = 12, height = 10, dpi = 300)
