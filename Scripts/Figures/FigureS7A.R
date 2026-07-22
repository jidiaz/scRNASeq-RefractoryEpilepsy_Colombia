library(ggplot2)
library(tidyr)
library(dplyr)
library(readr)

# Datos
data <- data.frame(
  SizeRange = c("1-10", "10-50","50-100", "100-1000", "1000-10000", 
                "10000-100000"),
  Del_Het = c(96970, 7408, 2453, 3626, 744, 34),
  Del_Hom = c(111771, 7127, 1135, 1818, 206, 10),
  Ins_Het = c(93585, 5059, 2732, 4435, 881, 16),
  Ins_Hom = c(119646, 6080, 1286, 3105, 563, 23),
  Inv_Het = c(0, 0, 0, 13, 14, 0),
  Inv_Hom = c(0, 0, 0, 5, 4, 0)
)

# Transformar a largo
data_long <- data %>%
  pivot_longer(
    cols = -SizeRange,
    names_to = c("Type", "Zygosity"),
    names_sep = "_",
    values_to = "Count"
  ) %>%
  mutate(
    Type = recode(Type, Del = "Deletions", Ins = "Insertions", Inv = "Inversions"),
    Zygosity = recode(Zygosity, Het = "Heterozygous", Hom = "Homozygous")
  )

# Definir niveles y expandir
all_ranges <- c("1-10", "10-50",
                "50-100", "100-1000", "1000-10000", "10000-100000")
all_types <- c("Deletions", "Insertions", "Inversions")
all_zygosities <- c("Heterozygous", "Homozygous")

complete_data <- expand.grid(
  SizeRange = all_ranges,
  Type = all_types,
  Zygosity = all_zygosities,
  stringsAsFactors = FALSE
) %>%
  left_join(data_long, by = c("SizeRange", "Type", "Zygosity")) %>%
  mutate(
    Count = ifelse(is.na(Count), 0, Count),
    SizeRange = factor(SizeRange, levels = all_ranges),
    Type = factor(Type, levels = all_types),
    Zygosity = factor(Zygosity, levels = all_zygosities)
  )

# Graficar sin alpha
ggplot(complete_data, aes(x = SizeRange, y = Count, fill = Zygosity)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +
  facet_wrap(~Type) +
  scale_y_log10() +
  labs(x = "Size Range (bp)",
       y = "Count (log10 scale)") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  scale_fill_manual(values = c("Heterozygous" = "#1f77b4", "Homozygous" = "#ff7f0e"))
