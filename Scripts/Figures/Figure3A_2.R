# ============================================================
# t-SNE (Glial cells) CON ejes tSNE_1 y tSNE_2:
#   - Por Donor (leyenda en orden dado, colores muy contrastantes)
#   - Por Group (3 colores contrastantes)
#   - Por Type (glial) con paleta específica
# ============================================================

library(ggplot2)
library(data.table)

# ---------- Paleta contrastante para N categorías ----------
contrast_palette <- function(n) {
  # Hue espaciado uniformemente (0–360), alta cromaticidad y luminancia media
  h <- seq(0, 360, length.out = n + 1)[1:n]
  grDevices::hcl(h = h, c = 100, l = 55)
}

# ---------- Orden de DONOR para gliales (solo se mostrarán los presentes) ----------
donor_levels_glia <- c(
  "H18.30.001","H18.30.002","H19.30.001","H19.30.002","H19.30.004",
  "RE010_frontal","RE010_parietal","RE018","RE020","RE024","RE025"
)

# ---------- Tema para t-SNE: con ejes y sin título ----------
theme_tsne_axes <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position    = "right",
      legend.title       = element_text(face = "bold"),
      legend.background  = element_blank(),
      legend.key         = element_blank(),
      plot.margin        = margin(5, 5, 5, 5)
    )
}

# ---------- Plot por Donor (leyenda ordenada + colores contrastantes) ----------
plot_glia_tsne_by_donor <- function(filepath, point_size = 1.3, point_alpha = 0.8) {
  df <- fread(filepath)
  setnames(df, trimws(names(df)))  # limpia espacios en encabezados
  
  # Ahora exigimos tSNE_1 y tSNE_2
  required <- c("tSNE1", "tSNE2", "Donor")
  miss <- setdiff(required, names(df))
  if (length(miss) > 0) stop("Faltan columnas en el dataset: ", paste(miss, collapse = ", "))
  
  # Orden de leyenda según donor_levels_glia; SOLO mostrar los que existan en el dataset
  present <- intersect(donor_levels_glia, unique(df$Donor))
  df[["Donor"]] <- factor(df[["Donor"]], levels = donor_levels_glia)
  
  # Colores altamente contrastantes para los donors presentes
  cols <- contrast_palette(length(present))
  names(cols) <- present
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Donor)) +
    geom_point(alpha = point_alpha, size = point_size) +
    scale_color_manual(values = cols, drop = TRUE) +  # drop=TRUE oculta niveles ausentes
    coord_equal() +
    theme_tsne_axes() +
    labs(
      title = NULL,
      x = "tSNE_1",
      y = "tSNE_2",
      color = "Donor"
    )
}

# ---------- Plot por Group (3 colores contrastantes) ----------
plot_glia_tsne_by_group <- function(filepath, point_size = 1.3, point_alpha = 0.8) {
  df <- fread(filepath)
  setnames(df, trimws(names(df)))
  
  required <- c("tSNE1", "tSNE2", "Group")
  miss <- setdiff(required, names(df))
  if (length(miss) > 0) stop("Faltan columnas en el dataset: ", paste(miss, collapse = ", "))
  
  # Paleta Okabe-Ito (daltónico-segura y contrastante)
  base_group_cols <- c("#0072B2", "#E69F00", "#009E73")
  groups <- levels(factor(df$Group))
  cols <- setNames(base_group_cols[seq_along(groups)], groups)
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Group)) +
    geom_point(alpha = point_alpha, size = point_size) +
    scale_color_manual(values = cols) +
    coord_equal() +
    theme_tsne_axes() +
    labs(
      title = NULL,
      x = "tSNE_1",
      y = "tSNE_2",
      color = "Group"
    )
}

# ---------- Plot por Type (glial) con paleta específica ----------
plot_glia_tsne_by_type <- function(filepath, point_size = 1.3, point_alpha = 0.8) {
  df <- fread(filepath)
  setnames(df, trimws(names(df)))
  
  required <- c("tSNE1", "tSNE2", "Type")
  miss <- setdiff(required, names(df))
  if (length(miss) > 0) stop("Faltan columnas en el dataset: ", paste(miss, collapse = ", "))
  
  # Paleta para células gliales (según tu especificación)
  colores_glia <- c(
    "Astrocytes"        = "#00858a",
    "Microglial.cells"  = "#683a99",
    "OPC"               = "#ffa300",
    "Oligodendrocytes"  = "#339e2b"
  )
  df[["Type"]] <- factor(df[["Type"]], levels = names(colores_glia))
  
  ggplot(df, aes(x = tSNE1, y = tSNE2, color = Type)) +
    geom_point(alpha = point_alpha, size = point_size) +
    scale_color_manual(values = colores_glia, drop = TRUE) +
    coord_equal() +
    theme_tsne_axes() +
    labs(
      title = NULL,
      x = "tSNE_1",
      y = "tSNE_2",
      color = "Type"
    )
}

# -------------------------
# Ejemplos de uso (ajusta tu ruta)
# -------------------------
filepath_glia <- "/home/jorge-diaz/Desktop/tsnellCellsMerged/Glial_tSNE_filtered_coordinates.csv"

p_glia_donor <- plot_glia_tsne_by_donor(filepath_glia)
p_glia_group <- plot_glia_tsne_by_group(filepath_glia)
p_glia_type  <- plot_glia_tsne_by_type(filepath_glia)

print(p_glia_donor)
print(p_glia_group)
print(p_glia_type)
