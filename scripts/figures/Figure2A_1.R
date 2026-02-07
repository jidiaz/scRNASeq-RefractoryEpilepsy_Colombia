library(ggplot2)
library(reshape2)
library(dplyr)

# Definir los datos
cell_types <- c("Excitatory.neurons", "Inhibitory.neurons")
samples <- c("Biopsy", "c_p1", "c_p3", "c_p4", "CTR215", "CTR240", "GTS217_2", "GTS219", "GTS233", 
             "ep_p1", "ep_p2", "ep_p3", "HB26", "HB52", "HB53", "HB56", "HB65", 
             "P010F", "P010P", "P018", "P020", "P024", "P025")

data_matrix <- matrix(c(
  6480, 2231, 1118, 1560, 6634, 5527, 4100, 1957, 5923, 4783, 2348, 3348, 784, 1179, 4193, 3864, 3928, 1342, 983, 692, 506, 1519, 467,  # Excitatory neurons
  2703, 1775, 1997, 953, 3973, 2670, 2354, 1872, 1248, 4682, 2938, 2310, 559, 757, 1913, 1901, 1916, 644, 435, 682, 296, 1320, 222   # Inhibitory neurons
), nrow=2, byrow=TRUE, dimnames=list(cell_types, samples))



# Convertir la matriz a formato largo
df_long <- melt(data_matrix, varnames = c("Cell Type", "Sample"), value.name = "Count")

# Definir grupos de muestras
control_samples <- c("Biopsy", "c_p1", "c_p3", "c_p4", "CTR215", "CTR240", "GTS217_2", "GTS219", "GTS233")
tle_samples <- c("ep_p1", "ep_p2", "ep_p3", "HB26", "HB52", "HB53", "HB56", "HB65")
re_samples <- c("P010F", "P010P", "P018", "P020", "P024", "P025")

df_long <- df_long %>%
  mutate(Group = case_when(
    Sample %in% control_samples ~ "Control",
    Sample %in% tle_samples ~ "Non RE",
    Sample %in% re_samples ~ "RE"
  ))

# Mantener el orden de las muestras
df_long$Sample <- factor(df_long$Sample, levels = c(control_samples, tle_samples, re_samples))

# Calcular el total por muestra
df_long <- df_long %>%
  group_by(Sample) %>%
  mutate(Total = sum(Count)) %>%
  ungroup()

# Calcular el porcentaje de cada tipo celular
df_long <- df_long %>%
  mutate(Percentage = Count / Total)
write.csv(df_long,"~/Desktop/2A.csv")
# Definir colores para los tipos celulares
cell_colors <- c(
  "Excitatory.neurons" = "#1e78b3",
  "Inhibitory.neurons" = "#ff3f3f"
)

# Definir colores para los grupos
group_colors <- c(
  "Control" = "#2ca02c",
  "TLE-affected" = "#ff7f0e",
  "RE" = "#d62728"
)

# Crear gráfico con barras acumuladas y colores diferenciados por tipo celular
ggplot(df_long, aes(x = Sample, y = Percentage, fill = `Cell Type`)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = cell_colors) +
  theme_minimal() +
  labs(fill = "Cell Type", color = "Sample Group") +
  facet_wrap(~ Group, scales = "free_x") +  # Separar por grupo manteniendo el orden
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 14),  # Ajustar etiquetas del eje X
    axis.text.y = element_text(size = 14),  # Ajustar etiquetas del eje Y
    axis.title.x = element_text(size = 16),  # Tamaño del título en X
    axis.title.y = element_text(size = 16),  # Tamaño del título en Y
    plot.title = element_text(size = 18, face = "bold"),  # Título más visible
    legend.title = element_text(size = 14),  # Título de la leyenda
    legend.text = element_text(size = 12)  # Texto de la leyenda
  )
