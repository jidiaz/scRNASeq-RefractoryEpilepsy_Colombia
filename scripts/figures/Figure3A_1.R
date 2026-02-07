library(ggplot2)
library(reshape2)
library(dplyr)

# Define the data
cell_types <- c("Astrocytes", "Microglial.cells", "Oligodendrocytes", "OPC")
samples <- c("H18.30.001", "H18.30.002", "H19.30.001", "H19.30.002", "H19.30.004", "P010F", "P010P", "P018", "P020", "P024", "P025")
data_matrix <- matrix(c(
  725, 7668, 6013, 6787, 1661, 1167, 755, 906, 762, 604, 82,  # Astrocytes
  80, 2492, 4361, 4037, 382, 454, 579, 941, 950, 1000, 452,    # Microglial cells
  2370, 10540, 19505, 10408, 1526, 250, 817, 182, 1994, 2161, 2552,  # Oligodendrocytes
  210, 3508, 4277, 4565, 803, 482, 458, 500, 539, 647, 213      # OPC
), nrow=4, byrow=TRUE, dimnames=list(cell_types, samples))

# Convert matrix to long-format data frame
df_long <- melt(data_matrix, varnames = c("Cell Type", "Sample"), value.name = "Count")

# Calculate the total count per sample
df_long <- df_long %>%
  group_by(Sample) %>%
  mutate(Total = sum(Count)) %>%
  ungroup()

# Calculate the percentage composition (0 to 1)
df_long <- df_long %>%
  mutate(Percentage = Count / Total)

# Add a new column to differentiate SCNNC and RE
df_long <- df_long %>%
  mutate(Group = ifelse(Sample %in% c("H18.30.001", "H18.30.002", "H19.30.001", "H19.30.002", "H19.30.004"), "SCNNC", "RE"))

# Ensure Sample column maintains the original order
sample_order <- c("H18.30.001", "H18.30.002", "H19.30.001", "H19.30.002", "H19.30.004", "P010F", "P010P", "P018", "P020", "P024", "P025")
df_long$Sample <- factor(df_long$Sample, levels = sample_order)

# Define a custom color palette for specific cell types
cell_colors <- c(
  "Astrocytes" = "#00858a",
  "Microglial.cells" = "#683a99",
  "OPC" = "#ffa300",
  "Oligodendrocytes" = "#339e2b"
)

# Create cumulative bar plot with percentage composition and group differentiation
ggplot(df_long, aes(x = Sample, y = Percentage, fill = `Cell Type`)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = cell_colors) +
  theme_minimal() +
  labs(title = "Percentage Composition of Cell Types Across Samples", 
       x = "Sample", 
       y = "Percentage", 
       fill = "Cell Type") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # Larger x-axis labels
    axis.text.y = element_text(size = 14),  # Larger y-axis labels
    axis.title.x = element_text(size = 16),  # Larger x-axis title
    axis.title.y = element_text(size = 16),  # Larger y-axis title
    plot.title = element_text(size = 18, face = "bold"),  # Larger title
    legend.title = element_text(size = 14),  # Larger legend title
    legend.text = element_text(size = 12),  # Larger legend text
    strip.text = element_text(size = 16)  # Larger facet label text
  ) +
  facet_wrap(~ Group)  # Separate SCNNC and RE groups into different facets


