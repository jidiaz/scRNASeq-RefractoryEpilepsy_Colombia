library(ggplot2)
library(data.table)

# -------------------------
# Orden de donors (para la leyenda)
# -------------------------
donor_levels_neurons <- c(
  "Biopsy","c_p1","c_p3","c_p4",
  "GTS217_2","GTS219","GTS233","CTR215","CTR240",
  "ep_p1","ep_p2","ep_p3",
  "HB26","HB52","HB53","HB56","HB65",
  "P010","P018","P020","P024","P025"
)

# Paleta contrastante para muchos donors
contrast_palette <- function(n) {
  h <- seq(0, 360, length.out = n + 1)[1:n]
  grDevices::hcl(h = h, c = 100, l = 55)
}

# Tema común
theme_tsne_axes <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position   = "right",
      legend.title      = element_text(face = "bold"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      plot.margin       = margin(5, 5, 5, 5)
    )
}

# -------------------------
# Carga común del CSV
# -------------------------
load_tsne_neurons <- function(filepath) {
  df <- fread(filepath)
  
  required <- c("tSNE1", "tSNE2", "Type", "Group", "Donor")
  missing  <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop("Faltan columnas en el dataset: ", paste(missing, collapse = ", "))
  }
  
  # Orden de factores
  df[, Group := factor(
    Group,
    levels = c("Control", "Non-Resistant Epilepsy", "RE")  # RE = Refractory Epilepsy
  )]
  
  df[, Donor := factor(Donor, levels = donor_levels_neurons)]
  
  return(df)
}

# -------------------------
# 1) Plot por Type (tu función original extendida)
# -------------------------
plot_tsne_by_type <- function(filepath) {
  df <- load_tsne_neurons(filepath)
  
  colores <- c(
    "Excitatory.neurons" = "#1e78b3",
    "Inhibitory.neurons" = "#ff3f3f"
  )
  
  if (!"Type" %in% colnames(df)) {
    stop("La columna 'Type' no está en el dataset.")
  }
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Type)) +
    geom_point(alpha = 1, size = 1.5) +
    scale_color_manual(values = colores) +
    theme_tsne_axes() +
    labs(
      x = "tSNE1",
      y = "tSNE2",
      color = "Type"
    )
}

# -------------------------
# 2) Plot por Group
# -------------------------
plot_tsne_by_group <- function(filepath) {
  df <- load_tsne_neurons(filepath)
  
  group_cols <- c(
    "Control"               = "#0072B2",
    "Non-Resistant Epilepsy"= "#009E73",
    "RE"                    = "#E69F00"   # Refractory Epilepsy
  )
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Group)) +
    geom_point(alpha = 1, size = 1.5) +
    scale_color_manual(values = group_cols, drop = TRUE) +
    theme_tsne_axes() +
    labs(
      x = "tSNE1",
      y = "tSNE2",
      color = "Group"
    )
}

# -------------------------
# 3) Plot por Donor
# -------------------------
plot_tsne_by_donor <- function(filepath) {
  df <- load_tsne_neurons(filepath)
  
  present_donors <- na.omit(unique(df$Donor))
  cols <- contrast_palette(length(present_donors))
  names(cols) <- present_donors
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Donor)) +
    geom_point(alpha = 1, size = 1.2) +
    scale_color_manual(values = cols, drop = TRUE) +
    theme_tsne_axes() +
    labs(
      x = "tSNE1",
      y = "tSNE2",
      color = "Donor"
    )
}

# -------------------------
# Ejemplo de uso
# -------------------------
filepath <- "/home/jorge-diaz/Desktop/tsnellCellsMerged/tSNE_Neurons_coordinates.csv"

p_type  <- plot_tsne_by_type(filepath)
p_group <- plot_tsne_by_group(filepath)
p_donor <- plot_tsne_by_donor(filepath)

print(p_type)
print(p_group)
print(p_donor)
