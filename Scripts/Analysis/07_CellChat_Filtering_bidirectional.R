library(CellChat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)
library(pheatmap)
library(tibble)

# =========================
# 1. Load CellChat objects
# =========================

cellchat_RE <- readRDS("CellChat_RE_global.rds")
cellchat_list <- readRDS("CellChat_RE_by_replicate.rds")

# =========================
# 2. Output folders
# =========================

outdir <- "CellChat_RE_core_results_v4_bidirectional"

dir.create(outdir, showWarnings = FALSE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE)
dir.create(file.path(outdir, "plots"), showWarnings = FALSE)

# =========================
# 3. Cell-type names
# =========================

glia <- c(
  "Astrocytes",
  "Microglial.cells",
  "Oligodendrocytes",
  "OPC"
)

neurons <- c(
  "Excitatory.neurons",
  "Inhibitory.neurons"
)

celltype_order <- c(
  "Astrocytes",
  "Microglial.cells",
  "Oligodendrocytes",
  "OPC",
  "Excitatory.neurons",
  "Inhibitory.neurons"
)

print(sort(unique(as.character(cellchat_RE@idents))))

# =========================
# 4. Functional groups
# =========================

functional_groups <- list(

  Synaptic_adhesion_and_organization = c(
    "NRXN", "ADGRL", "ADGRB", "CADM", "NCAM", "L1CAM",
    "CNTN", "NECTIN", "NGL", "PTPR", "PTPRM",
    "CDH", "CDH1", "CLDN", "JAM", "NEGR", "PCDH"
  ),

  Axon_guidance_and_neuron_glia_signaling = c(
    "NRG", "PTN", "FGF", "EPHA", "EPHB",
    "SEMA3", "SEMA4", "SEMA5", "SEMA6",
    "SLIT", "Netrin", "UNC5", "FLRT", "RELN"
  ),

  ECM_and_tissue_remodeling = c(
    "COLLAGEN", "LAMININ", "TENASCIN", "FN1",
    "CSPG4", "AGRN", "THBS", "MAG", "MPZ"
  ),

  Immune_and_inflammatory_signaling = c(
    "COMPLEMENT", "CX3C", "CSF", "TGFb", "SPP1",
    "CD45", "MHC-I", "MHC-II", "PECAM1", "PECAM2", "VISTA"
  ),

  Neurotransmission_and_neuromodulation = c(
    "GABA-A", "GABA-B", "Glutamate",
    "CCK", "SOMATOSTATIN", "TAC",
    "2-AG", "Prostaglandin", "DHEA", "DHEAS"
  ),

  Trophic_and_growth_factor_signaling = c(
    "IGF", "HGF", "EGF", "PDGF", "GDF",
    "BMP", "ANGPT", "ANGPTL", "WNT", "ncWNT"
  )
)

detected_pathways <- cellchat_RE@netP$pathways

group_table_raw <- bind_rows(
  lapply(names(functional_groups), function(group_name) {
    tibble(
      functional_group = group_name,
      pathway_name = intersect(functional_groups[[group_name]], detected_pathways)
    )
  })
)

# Resolve duplicated pathway assignments
group_priority <- c(
  "Synaptic_adhesion_and_organization",
  "Axon_guidance_and_neuron_glia_signaling",
  "ECM_and_tissue_remodeling",
  "Immune_and_inflammatory_signaling",
  "Neurotransmission_and_neuromodulation",
  "Trophic_and_growth_factor_signaling"
)

duplicated_pathways <- group_table_raw %>%
  count(pathway_name) %>%
  filter(n > 1)

write.csv(
  duplicated_pathways,
  file.path(outdir, "tables", "duplicated_pathway_functional_group_assignments.csv"),
  row.names = FALSE
)

group_table <- group_table_raw %>%
  mutate(functional_group = factor(functional_group, levels = group_priority)) %>%
  arrange(pathway_name, functional_group) %>%
  group_by(pathway_name) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(functional_group = as.character(functional_group))

write.csv(
  group_table_raw,
  file.path(outdir, "tables", "functional_groups_detected_pathways_raw.csv"),
  row.names = FALSE
)

write.csv(
  group_table,
  file.path(outdir, "tables", "functional_groups_detected_pathways_unique.csv"),
  row.names = FALSE
)

# =========================
# 5. Helper: classify direction
# =========================

classify_direction <- function(df) {
  df %>%
    left_join(group_table, by = "pathway_name") %>%
    mutate(
      functional_group = ifelse(
        is.na(functional_group),
        "Other_detected_pathways",
        functional_group
      ),
      direction_class = case_when(
        source %in% glia & target %in% neurons ~ "Glia-to-neuron",
        source %in% neurons & target %in% glia ~ "Neuron-to-glia",
        source %in% glia & target %in% glia ~ "Glia-to-glia",
        source %in% neurons & target %in% neurons ~ "Neuron-to-neuron",
        TRUE ~ "Other"
      )
    )
}

# =========================
# 6. Global interactions
# =========================

df_global_raw <- subsetCommunication(cellchat_RE, thresh = 0.05)
df_global <- classify_direction(df_global_raw)

write.csv(
  df_global,
  file.path(outdir, "tables", "all_interactions_global_classified.csv"),
  row.names = FALSE
)

# =========================
# 7. Replicate interactions
# =========================

df_replicates_raw <- bind_rows(
  lapply(names(cellchat_list), function(rep_name) {
    df <- subsetCommunication(cellchat_list[[rep_name]], thresh = 0.05)
    df$replicate <- rep_name
    df
  })
)

df_replicates <- classify_direction(df_replicates_raw)

write.csv(
  df_replicates,
  file.path(outdir, "tables", "all_interactions_by_replicate_classified.csv"),
  row.names = FALSE
)

n_reps <- length(cellchat_list)

# ============================================================
# Q1. Cell-type communication strength
# ============================================================

celltype_pair_summary <- df_global %>%
  group_by(source, target) %>%
  summarise(
    n_interactions = n(),
    total_prob = sum(prob, na.rm = TRUE),
    mean_prob = mean(prob, na.rm = TRUE),
    median_prob = median(prob, na.rm = TRUE),
    max_prob = max(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_prob))

write.csv(
  celltype_pair_summary,
  file.path(outdir, "tables", "Q1_celltype_pair_communication_strength.csv"),
  row.names = FALSE
)

sender_summary <- df_global %>%
  group_by(source) %>%
  summarise(
    n_interactions = n(),
    total_outgoing_prob = sum(prob, na.rm = TRUE),
    mean_outgoing_prob = mean(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_outgoing_prob))

receiver_summary <- df_global %>%
  group_by(target) %>%
  summarise(
    n_interactions = n(),
    total_incoming_prob = sum(prob, na.rm = TRUE),
    mean_incoming_prob = mean(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_incoming_prob))

write.csv(
  sender_summary,
  file.path(outdir, "tables", "Q1_sender_strength_summary.csv"),
  row.names = FALSE
)

write.csv(
  receiver_summary,
  file.path(outdir, "tables", "Q1_receiver_strength_summary.csv"),
  row.names = FALSE
)

pair_mat <- celltype_pair_summary %>%
  select(source, target, total_prob) %>%
  complete(
    source = celltype_order,
    target = celltype_order,
    fill = list(total_prob = 0)
  ) %>%
  pivot_wider(names_from = target, values_from = total_prob) %>%
  column_to_rownames("source") %>%
  as.matrix()

pair_mat <- pair_mat[celltype_order, celltype_order]

png(
  file.path(outdir, "plots", "Q1_celltype_to_celltype_total_strength_heatmap.png"),
  width = 2600,
  height = 2400,
  res = 300
)

pheatmap(
  pair_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("white", "#deebf7", "#9ecae1", "#3182bd", "#08519c"))(100),
  main = "Total inferred communication strength between cell types",
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = "white"
)

dev.off()

svglite(
  file.path(outdir, "plots", "Q1_celltype_to_celltype_total_strength_heatmap.svg"),
  width = 8,
  height = 7
)

pheatmap(
  pair_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("white", "#deebf7", "#9ecae1", "#3182bd", "#08519c"))(100),
  main = "Total inferred communication strength between cell types",
  fontsize_row = 10,
  fontsize_col = 10,
  border_color = "white"
)

dev.off()

# ============================================================
# Q2. Pathway and functional group strength
# ============================================================

functional_group_strength <- df_global %>%
  group_by(functional_group, direction_class) %>%
  summarise(
    n_interactions = n(),
    total_prob = sum(prob, na.rm = TRUE),
    mean_prob = mean(prob, na.rm = TRUE),
    median_prob = median(prob, na.rm = TRUE),
    max_prob = max(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_prob))

write.csv(
  functional_group_strength,
  file.path(outdir, "tables", "Q2_functional_group_strength_by_direction.csv"),
  row.names = FALSE
)

pathway_strength <- df_global %>%
  group_by(functional_group, pathway_name) %>%
  summarise(
    n_interactions = n(),
    total_prob = sum(prob, na.rm = TRUE),
    mean_prob = mean(prob, na.rm = TRUE),
    median_prob = median(prob, na.rm = TRUE),
    max_prob = max(prob, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(total_prob))

write.csv(
  pathway_strength,
  file.path(outdir, "tables", "Q2_pathway_strength_summary.csv"),
  row.names = FALSE
)

top_pathways <- pathway_strength %>%
  slice_max(total_prob, n = 20) %>%
  mutate(pathway_name = factor(pathway_name, levels = rev(pathway_name)))

p_top_pathways <- ggplot(
  top_pathways,
  aes(x = pathway_name, y = total_prob, fill = functional_group)
) +
  geom_col(color = "black", linewidth = 0.2) +
  coord_flip() +
  theme_classic(base_size = 11) +
  labs(
    x = "Signaling pathway",
    y = "Total communication probability",
    fill = "Functional group",
    title = "Top inferred signaling pathways in refractory epilepsy"
  )

ggsave(
  file.path(outdir, "plots", "Q2_top_pathways_by_total_strength.png"),
  p_top_pathways,
  width = 9,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(outdir, "plots", "Q2_top_pathways_by_total_strength.svg"),
  p_top_pathways,
  width = 9,
  height = 7
)

# ============================================================
# Q3. Recurrent bidirectional neuron-glia interactions
#     Includes BOTH glia-to-neuron and neuron-to-glia
# ============================================================

neuron_glia_directions <- c(
  "Glia-to-neuron",
  "Neuron-to-glia"
)

neuron_glia_replicates <- df_replicates %>%
  filter(direction_class %in% neuron_glia_directions) %>%
  mutate(
    interaction_id = paste(
      source,
      target,
      ligand,
      receptor,
      pathway_name,
      sep = "|"
    ),
    interaction_label = paste0(
      ligand, "–", receptor, " (", pathway_name, ")
",
      source, " → ", target
    )
  )

neuron_glia_global <- df_global %>%
  filter(direction_class %in% neuron_glia_directions) %>%
  mutate(
    interaction_id = paste(
      source,
      target,
      ligand,
      receptor,
      pathway_name,
      sep = "|"
    ),
    interaction_label = paste0(
      ligand, "–", receptor, " (", pathway_name, ")
",
      source, " → ", target
    )
  )

if (nrow(neuron_glia_replicates) == 0) {
  stop(
    "No glia-to-neuron or neuron-to-glia interactions passed the selected threshold."
  )
}

# Metadata for every interaction observed in at least one sample
interaction_metadata <- neuron_glia_replicates %>%
  distinct(
    interaction_id,
    source,
    target,
    ligand,
    receptor,
    pathway_name,
    functional_group,
    direction_class,
    interaction_label
  )

# Complete interaction × sample grid.
# An interaction absent from a sample is assigned strength 0 for the
# across-all-samples mean, but is not counted as detected.
interaction_sample_grid <- tidyr::crossing(
  interaction_id = interaction_metadata$interaction_id,
  replicate = names(cellchat_list)
) %>%
  left_join(
    neuron_glia_replicates %>%
      select(interaction_id, replicate, prob, pval),
    by = c("interaction_id", "replicate")
  ) %>%
  mutate(
    detected = !is.na(prob),
    prob_all_samples = replace_na(prob, 0)
  )

replicate_interaction_summary <- interaction_sample_grid %>%
  group_by(interaction_id) %>%
  summarise(
    n_replicates = sum(detected),
    recurrence_fraction = n_replicates / n_reps,
    mean_prob_all_samples = mean(prob_all_samples),
    median_prob_all_samples = median(prob_all_samples),
    mean_prob_when_detected = ifelse(
      n_replicates > 0,
      mean(prob[detected], na.rm = TRUE),
      NA_real_
    ),
    median_prob_when_detected = ifelse(
      n_replicates > 0,
      median(prob[detected], na.rm = TRUE),
      NA_real_
    ),
    min_prob_when_detected = ifelse(
      n_replicates > 0,
      min(prob[detected], na.rm = TRUE),
      NA_real_
    ),
    max_prob_when_detected = ifelse(
      n_replicates > 0,
      max(prob[detected], na.rm = TRUE),
      NA_real_
    ),
    sd_prob_when_detected = ifelse(
      n_replicates > 1,
      sd(prob[detected], na.rm = TRUE),
      NA_real_
    ),
    max_padj_BH_when_detected = ifelse(
      n_replicates > 0,
      max(pval[detected], na.rm = TRUE),
      NA_real_
    ),
    .groups = "drop"
  )

global_interaction_summary <- neuron_glia_global %>%
  group_by(interaction_id) %>%
  summarise(
    global_prob = mean(prob, na.rm = TRUE),
    global_padj_BH = min(pval, na.rm = TRUE),
    .groups = "drop"
  )

neuron_glia_ranked <- interaction_metadata %>%
  left_join(
    replicate_interaction_summary,
    by = "interaction_id"
  ) %>%
  left_join(
    global_interaction_summary,
    by = "interaction_id"
  ) %>%
  mutate(
    global_prob = replace_na(global_prob, 0),
    global_padj_BH = replace_na(global_padj_BH, NA_real_),
    robustness_score = recurrence_fraction * mean_prob_when_detected
  ) %>%
  arrange(
    desc(n_replicates),
    desc(mean_prob_all_samples),
    desc(global_prob)
  )

write.csv(
  neuron_glia_ranked,
  file.path(
    outdir,
    "tables",
    "Q3_bidirectional_neuron_glia_ranked_by_recurrence_and_strength.csv"
  ),
  row.names = FALSE
)

# Direction-specific output tables
write.csv(
  neuron_glia_ranked %>%
    filter(direction_class == "Glia-to-neuron"),
  file.path(
    outdir,
    "tables",
    "Q3_glia_to_neuron_ranked_by_recurrence_and_strength.csv"
  ),
  row.names = FALSE
)

write.csv(
  neuron_glia_ranked %>%
    filter(direction_class == "Neuron-to-glia"),
  file.path(
    outdir,
    "tables",
    "Q3_neuron_to_glia_ranked_by_recurrence_and_strength.csv"
  ),
  row.names = FALSE
)

# Combined top interactions
top_ng <- neuron_glia_ranked %>%
  slice_head(n = 25) %>%
  arrange(mean_prob_all_samples) %>%
  mutate(
    interaction_label = factor(
      interaction_label,
      levels = interaction_label
    )
  )

p_ng_rank <- ggplot(
  top_ng,
  aes(
    x = interaction_label,
    y = mean_prob_all_samples,
    fill = direction_class
  )
) +
  geom_col(color = "black", linewidth = 0.2) +
  geom_text(
    aes(label = paste0(n_replicates, "/", n_reps)),
    hjust = -0.15,
    size = 3.2
  ) +
  coord_flip() +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.18))
  ) +
  theme_classic(base_size = 10) +
  labs(
    x = NULL,
    y = "Mean communication strength across all RE samples",
    fill = "Direction",
    title = "Top recurrent bidirectional neuron–glia interactions",
    subtitle = paste0(
      "Ranking: recurrence, mean strength across all ",
      n_reps,
      " samples, then global strength"
    )
  )

ggsave(
  file.path(
    outdir,
    "plots",
    "Q3_top_bidirectional_neuron_glia_interactions.png"
  ),
  p_ng_rank,
  width = 12,
  height = 9,
  dpi = 300
)

ggsave(
  file.path(
    outdir,
    "plots",
    "Q3_top_bidirectional_neuron_glia_interactions.svg"
  ),
  p_ng_rank,
  width = 12,
  height = 9
)

# Separate plots for each direction
for (direction_name in neuron_glia_directions) {

  top_direction <- neuron_glia_ranked %>%
    filter(direction_class == direction_name) %>%
    slice_head(n = 25) %>%
    arrange(mean_prob_all_samples) %>%
    mutate(
      interaction_label = factor(
        interaction_label,
        levels = interaction_label
      )
    )

  if (nrow(top_direction) == 0) {
    next
  }

  p_direction <- ggplot(
    top_direction,
    aes(
      x = interaction_label,
      y = mean_prob_all_samples,
      fill = functional_group
    )
  ) +
    geom_col(color = "black", linewidth = 0.2) +
    geom_text(
      aes(label = paste0(n_replicates, "/", n_reps)),
      hjust = -0.15,
      size = 3.2
    ) +
    coord_flip() +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.18))
    ) +
    theme_classic(base_size = 10) +
    labs(
      x = NULL,
      y = "Mean communication strength across all RE samples",
      fill = "Functional group",
      title = paste("Top recurrent", direction_name, "interactions")
    )

  direction_stub <- gsub(
    "-",
    "_",
    tolower(direction_name)
  )

  ggsave(
    file.path(
      outdir,
      "plots",
      paste0("Q3_top_", direction_stub, "_interactions.png")
    ),
    p_direction,
    width = 12,
    height = 9,
    dpi = 300
  )

  ggsave(
    file.path(
      outdir,
      "plots",
      paste0("Q3_top_", direction_stub, "_interactions.svg")
    ),
    p_direction,
    width = 12,
    height = 9
  )
}

# ============================================================
# Q4. Recurrence of pathways and top bidirectional interactions
# ============================================================

# Recurrence across all communication directions
pathway_recurrence <- df_replicates %>%
  distinct(replicate, functional_group, pathway_name) %>%
  group_by(functional_group, pathway_name) %>%
  summarise(
    n_replicates = n_distinct(replicate),
    recurrence_fraction = n_replicates / n_reps,
    .groups = "drop"
  ) %>%
  arrange(desc(n_replicates), functional_group, pathway_name)

write.csv(
  pathway_recurrence,
  file.path(
    outdir,
    "tables",
    "Q4_pathway_recurrence_all_directions.csv"
  ),
  row.names = FALSE
)

# Direction-specific recurrence for glia↔neuron pathways
pathway_recurrence_neuron_glia <- neuron_glia_replicates %>%
  distinct(
    replicate,
    functional_group,
    pathway_name,
    direction_class
  ) %>%
  group_by(
    functional_group,
    pathway_name,
    direction_class
  ) %>%
  summarise(
    n_replicates = n_distinct(replicate),
    recurrence_fraction = n_replicates / n_reps,
    .groups = "drop"
  ) %>%
  arrange(
    direction_class,
    desc(n_replicates),
    functional_group,
    pathway_name
  )

write.csv(
  pathway_recurrence_neuron_glia,
  file.path(
    outdir,
    "tables",
    "Q4_pathway_recurrence_bidirectional_neuron_glia.csv"
  ),
  row.names = FALSE
)

top_recurrent_pathways <- pathway_recurrence_neuron_glia %>%
  filter(functional_group != "Other_detected_pathways")

if (nrow(top_recurrent_pathways) > 0) {

  p_pathway_recurrence <- ggplot(
    top_recurrent_pathways,
    aes(
      x = reorder(pathway_name, n_replicates),
      y = n_replicates,
      fill = functional_group
    )
  ) +
    geom_col(color = "black", linewidth = 0.2) +
    facet_wrap(
      ~ direction_class,
      scales = "free_y"
    ) +
    coord_flip() +
    scale_y_continuous(
      breaks = seq_len(n_reps),
      limits = c(0, n_reps)
    ) +
    theme_classic(base_size = 10) +
    labs(
      x = "Pathway",
      y = "Number of RE samples",
      fill = "Functional group",
      title = "Recurrence of bidirectional neuron–glia pathways",
      subtitle = "Glia-to-neuron and neuron-to-glia are shown separately"
    )

  ggsave(
    file.path(
      outdir,
      "plots",
      "Q4_pathway_recurrence_bidirectional_neuron_glia.png"
    ),
    p_pathway_recurrence,
    width = 13,
    height = 8,
    dpi = 300
  )

  ggsave(
    file.path(
      outdir,
      "plots",
      "Q4_pathway_recurrence_bidirectional_neuron_glia.svg"
    ),
    p_pathway_recurrence,
    width = 13,
    height = 8
  )
}

# Recurrence matrix for the top bidirectional neuron-glia interactions
top_interactions <- neuron_glia_ranked %>%
  slice_head(n = 25) %>%
  pull(interaction_id)

top_label_order <- neuron_glia_ranked %>%
  filter(interaction_id %in% top_interactions) %>%
  arrange(
    desc(n_replicates),
    desc(mean_prob_all_samples),
    desc(global_prob)
  ) %>%
  pull(interaction_label)

recurrence_matrix_df <- interaction_sample_grid %>%
  filter(interaction_id %in% top_interactions) %>%
  left_join(
    neuron_glia_ranked %>%
      select(
        interaction_id,
        interaction_label,
        direction_class
      ),
    by = "interaction_id"
  )

recurrence_mat <- recurrence_matrix_df %>%
  select(
    interaction_label,
    replicate,
    prob_all_samples
  ) %>%
  pivot_wider(
    names_from = replicate,
    values_from = prob_all_samples,
    values_fill = 0
  ) %>%
  column_to_rownames("interaction_label") %>%
  as.matrix()

recurrence_mat <- recurrence_mat[
  top_label_order,
  names(cellchat_list),
  drop = FALSE
]

png(
  file.path(
    outdir,
    "plots",
    "Q4_top_bidirectional_neuron_glia_recurrence_matrix.png"
  ),
  width = 3400,
  height = 3200,
  res = 300
)

pheatmap(
  recurrence_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colorRampPalette(
    c("grey95", "#fee8c8", "#fdbb84", "#e34a33")
  )(100),
  main = "Top bidirectional neuron–glia interactions across RE samples",
  fontsize_row = 6.2,
  fontsize_col = 9,
  border_color = "white"
)

dev.off()

svglite(
  file.path(
    outdir,
    "plots",
    "Q4_top_bidirectional_neuron_glia_recurrence_matrix.svg"
  ),
  width = 12,
  height = 11
)

pheatmap(
  recurrence_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  color = colorRampPalette(
    c("grey95", "#fee8c8", "#fdbb84", "#e34a33")
  )(100),
  main = "Top bidirectional neuron–glia interactions across RE samples",
  fontsize_row = 6.2,
  fontsize_col = 9,
  border_color = "white"
)

dev.off()

# =========================
# Console summaries
# =========================

cat("\n===== Q1 Top celltype pairs =====\n")
print(head(celltype_pair_summary, 10))

cat("\n===== Q2 Top pathways =====\n")
print(head(pathway_strength, 20))

cat("\n===== Q3 Top bidirectional neuron-glia interactions ranked by recurrence and strength =====\n")
print(head(neuron_glia_ranked, 20))

cat("\n===== Q4 Recurrent pathways =====\n")
print(head(pathway_recurrence, 30))

# =========================
# Save session info
# =========================

sink(file.path(outdir, "sessionInfo.txt"))
sessionInfo()
sink()

