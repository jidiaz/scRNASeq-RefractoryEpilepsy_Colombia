library(ggplot2)
library(tidyr)
library(dplyr)

# Datos originales
datos <- data.frame(
  CellType = c("Excitatory.neurons", "Inhibitory.neurons", "Astrocytes", 
               "Microglial.cells", "OPC", "Oligodendrocytes", "Others"),
  P010F = c(1342, 644, 1167, 454, 482, 250, 33),
  P010P = c(983, 435, 755, 579, 458, 817, 27),
  P018  = c(692, 682, 906, 941, 500, 182, 140),
  P020  = c(506, 296, 762, 950, 539, 1994, 74),
  P024  = c(1519, 1320, 604, 1000, 647, 2161, 30),
  P025  = c(467, 222, 82, 452, 213, 2552, 30)
)

# Mapeo región por muestra
region_map <- data.frame(
  Sample = c("P010F","P010P","P018","P020","P024","P025"),
  Region = c("Frontal","Parietal","Frontal","Fronto-temporal","NR","Fronto-central"),
  stringsAsFactors = FALSE
)

# Colores
colores <- c(
  "Excitatory.neurons" = "#1e78b3",
  "Inhibitory.neurons" = "#ff3f3f",
  "Astrocytes"        = "#00858a",
  "Microglial.cells"  = "#683a99",
  "OPC"               = "#ffa300",
  "Oligodendrocytes"  = "#339e2b",
  "Others"            = "#999999"
)

# Transformación y proporciones
datos_largos <- datos %>%
  pivot_longer(-CellType, names_to = "Sample", values_to = "Valor") %>%
  left_join(region_map, by = "Sample") %>%
  group_by(Sample) %>%
  mutate(Proporcion = Valor / sum(Valor)) %>%
  ungroup() %>%
  mutate(SampleLabel = paste0(Region, "\n", Sample))

# Asegurar orden manual de las muestras (según orden de entrada)
orden_muestras <- datos_largos %>%
  distinct(Sample, SampleLabel) %>%
  left_join(region_map, by = "Sample") %>%
  arrange(factor(Region, levels = c("Frontal", "Parietal", "Fronto-temporal", "Fronto-central", "NR"))) %>%
  pull(SampleLabel)

# Aplicar orden al eje x
datos_largos$SampleLabel <- factor(datos_largos$SampleLabel, levels = orden_muestras)

# Gráfico
ggplot(datos_largos, aes(x = SampleLabel, y = Proporcion, fill = CellType)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = colores) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_minimal() +
  labs(
    fill = "Cell Type"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 13),
    axis.text.y = element_text(size = 13),
    axis.title.y = element_text(size = 15),
    axis.title.x = element_text(size = 15),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 13)
  )
