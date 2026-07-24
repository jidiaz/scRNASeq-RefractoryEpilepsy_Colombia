library(ggplot2)
library(RColorBrewer)
library(ggrepel)
library(dplyr)

############### Reading tsne

# Load the t-SNE data
tsne_data <- read.csv(
  "tsne_coordinates_metadata_combined.csv",
  check.names = FALSE
)

# Remove duplicate rows
tsne_data <- tsne_data %>% distinct()

# Convert 'sample' to factor
tsne_data$sample <- as.factor(tsne_data$sample)

# ----- Contrasting palette No Yellow -----
# Extended Okabe-Ito, color-blind-friendly
donor_levels <- levels(tsne_data$sample)

okabe_ito <- c(
  "#0072B2", # blue
  "#D55E00", # vermillion
  "#009E73", # bluish green
  "#CC79A7", # reddish purple
  "#E69F00", # orange
  "#56B4E9", # sky blue
  "#000000"  # black
)


donor_colors <- okabe_ito[seq_along(donor_levels)]
names(donor_colors) <- donor_levels

# Plot t-SNE per Donor (sample)
ggplot(tsne_data, aes(x = tSNE_1, y = tSNE_2, colour = sample)) +
  geom_point(size = 1.5) +  
  scale_color_manual(values = donor_colors, name = "Donor") +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.position = "bottom"
  )
