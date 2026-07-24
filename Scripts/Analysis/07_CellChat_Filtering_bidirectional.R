suppressPackageStartupMessages({
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(svglite)
  library(pheatmap)
  library(tibble)
})

# Input and output
cellchat_RE <- readRDS(
  "cellchat/Output/CellChat_RE_global.rds"
)

cellchat_list <- readRDS(
  "cellchat/Output/CellChat_RE_by_replicate.rds"
)

output_dir <- "cellchat/Output/CellChat_RE_bidirectional_results"

dir.create(
  file.path(output_dir, "tables"),
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(output_dir, "plots"),
  recursive = TRUE,
  showWarnings = FALSE
)

# Cell types
glia <- c("Astrocytes","Microglial.cells","Oligodendrocytes","OPC")

neurons <- c("Excitatory.neurons","Inhibitory.neurons")

celltype_order <- c(
  glia,
  neurons
)

# Functional pathway groups
functional_groups <- list(

  Synaptic_adhesion_and_organization = c(
    "NRXN", "ADGRL", "ADGRB", "CADM", "NCAM",
    "L1CAM", "CNTN", "NECTIN", "NGL", "PTPR",
    "PTPRM", "CDH", "CDH1", "CLDN", "JAM",
    "NEGR", "PCDH"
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
    "CD45", "MHC-I", "MHC-II", "PECAM1",
    "PECAM2", "VISTA"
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

# Match detected pathways with functional groups
detected_pathways <- cellchat_RE@netP$pathways

group_table <- bind_rows(
  lapply(
    names(functional_groups),
    function(group_name) {

      data.frame(
        functional_group = group_name,
        pathway_name = intersect(
          functional_groups[[group_name]],
          detected_pathways
        )
      )
    }
  )
) |>
  distinct(
    pathway_name,
    .keep_all = TRUE
  )

write.csv(group_table,file.path(output_dir,"tables","functional_groups_detected_pathways.csv"),row.names = FALSE)

# Add direction and functional group
classify_interactions <- function(interactions) {

  interactions |>
    left_join(
      group_table,
      by = "pathway_name"
    ) |>
    mutate(
      functional_group = ifelse(
        is.na(functional_group),
        "Other_detected_pathways",
        functional_group
      ),
      direction_class = case_when(
        source %in% glia &
          target %in% neurons ~ "Glia-to-neuron",
        source %in% neurons &
          target %in% glia ~ "Neuron-to-glia",
        source %in% glia &
          target %in% glia ~ "Glia-to-glia",
        source %in% neurons &
          target %in% neurons ~ "Neuron-to-neuron",
        TRUE ~ "Other"
      )
    )
}

# Global interactions
global_interactions <- subsetCommunication(
  cellchat_RE,
  thresh = 0.05
) |>
  classify_interactions()

write.csv(
  global_interactions,
  file.path(
    output_dir,
    "tables",
    "all_interactions_global_classified.csv"
  ),
  row.names = FALSE
)

# Interactions by replicate
replicate_interactions <- bind_rows(
  lapply(
    names(cellchat_list),
    function(replicate_name) {

      interactions <- subsetCommunication(
        cellchat_list[[replicate_name]],
        thresh = 0.05
      )

      interactions$replicate <- replicate_name

      interactions
    }
  )
) |>
  classify_interactions()

write.csv(replicate_interactions,file.path(output_dir,"tables","all_interactions_by_replicate_classified.csv"),row.names = FALSE)

number_of_replicates <- length(
  cellchat_list
)

# Q1: Communication strength between cell types
celltype_pair_summary <- global_interactions |>
  group_by(
    source,
    target
  ) |>
  summarise(
    n_interactions = n(),
    total_prob = sum(
      prob,
      na.rm = TRUE
    ),
    mean_prob = mean(
      prob,
      na.rm = TRUE
    ),
    median_prob = median(
      prob,
      na.rm = TRUE
    ),
    max_prob = max(
      prob,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  arrange(
    desc(total_prob)
  )

write.csv(celltype_pair_summary,file.path(output_dir,"tables","Q1_celltype_pair_communication_strength.csv"),row.names = FALSE)

sender_summary <- global_interactions |>
  group_by(source) |>
  summarise(
    n_interactions = n(),
    total_outgoing_prob = sum(
      prob,
      na.rm = TRUE
    ),
    mean_outgoing_prob = mean(
      prob,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  arrange(
    desc(total_outgoing_prob)
  )

receiver_summary <- global_interactions |>
  group_by(target) |>
  summarise(
    n_interactions = n(),
    total_incoming_prob = sum(
      prob,
      na.rm = TRUE
    ),
    mean_incoming_prob = mean(
      prob,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  arrange(
    desc(total_incoming_prob)
  )

write.csv(sender_summary,file.path(output_dir,"tables","Q1_sender_strength_summary.csv"),row.names = FALSE)

write.csv(receiver_summary,file.path(output_dir,"tables","Q1_receiver_strength_summary.csv"),row.names = FALSE)

pair_matrix <- celltype_pair_summary |>
  select(
    source,
    target,
    total_prob
  ) |>
  complete(
    source = celltype_order,
    target = celltype_order,
    fill = list(total_prob = 0)
  ) |>
  pivot_wider(
    names_from = target,
    values_from = total_prob
  ) |>
  column_to_rownames("source") |>
  as.matrix()

pair_matrix <- pair_matrix[
  celltype_order,
  celltype_order
]

png(file.path(output_dir,"plots","Q1_celltype_to_celltype_total_strength_heatmap.png"),width = 2600,height = 2400,res = 300)

pheatmap(
  pair_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Total inferred communication strength between cell types"
)

dev.off()

# Q2: Pathway and functional group strength
functional_group_strength <- global_interactions |>
  group_by(
    functional_group,
    direction_class
  ) |>
  summarise(
    n_interactions = n(),
    total_prob = sum(
      prob,
      na.rm = TRUE
    ),
    mean_prob = mean(
      prob,
      na.rm = TRUE
    ),
    median_prob = median(
      prob,
      na.rm = TRUE
    ),
    max_prob = max(
      prob,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  arrange(
    desc(total_prob)
  )

write.csv(functional_group_strength,file.path(output_dir,"tables","Q2_functional_group_strength_by_direction.csv"),row.names = FALSE)

pathway_strength <- global_interactions |>
  group_by(
    functional_group,
    pathway_name
  ) |>
  summarise(
    n_interactions = n(),
    total_prob = sum(
      prob,
      na.rm = TRUE
    ),
    mean_prob = mean(
      prob,
      na.rm = TRUE
    ),
    median_prob = median(
      prob,
      na.rm = TRUE
    ),
    max_prob = max(
      prob,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) |>
  arrange(
    desc(total_prob)
  )

write.csv(pathway_strength,file.path(output_dir,"tables","Q2_pathway_strength_summary.csv"),row.names = FALSE)

top_pathways <- pathway_strength |>
  slice_max(
    total_prob,
    n = 20
  ) |>
  mutate(
    pathway_name = factor(
      pathway_name,
      levels = rev(pathway_name)
    )
  )

p_top_pathways <- ggplot(top_pathways,aes(x = pathway_name,y = total_prob,fill = functional_group)) +
  geom_col() +  coord_flip() +  theme_classic() +
  labs(x = "Signaling pathway",y = "Total communication probability",fill = "Functional group",title = "Top inferred signaling pathways")

ggsave(file.path(output_dir,"plots","Q2_top_pathways_by_total_strength.png"),p_top_pathways,width = 9,height = 7,dpi = 300)

# Q3: Recurrent bidirectional neuron-glia interactions
neuron_glia_directions <- c(
  "Glia-to-neuron",
  "Neuron-to-glia"
)

neuron_glia_replicates <- replicate_interactions |>
  filter(
    direction_class %in% neuron_glia_directions
  ) |>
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
      ligand,
      "–",
      receptor,
      " (",
      pathway_name,
      ")\n",
      source,
      " → ",
      target
    )
  )

neuron_glia_global <- global_interactions |>
  filter(
    direction_class %in% neuron_glia_directions
  ) |>
  mutate(
    interaction_id = paste(
      source,
      target,
      ligand,
      receptor,
      pathway_name,
      sep = "|"
    )
  )

interaction_metadata <- neuron_glia_replicates |>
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

interaction_sample_grid <- crossing(
  interaction_id = interaction_metadata$interaction_id,
  replicate = names(cellchat_list)
) |>
  left_join(
    neuron_glia_replicates |>
      select(
        interaction_id,
        replicate,
        prob,
        pval
      ),
    by = c(
      "interaction_id",
      "replicate"
    )
  ) |>
  mutate(
    detected = !is.na(prob),
    prob_all_samples = replace_na(
      prob,
      0
    )
  )

replicate_summary <- interaction_sample_grid |>
  group_by(interaction_id) |>
  summarise(
    n_replicates = sum(detected),
    recurrence_fraction =
      n_replicates /
      number_of_replicates,
    mean_prob_all_samples = mean(
      prob_all_samples
    ),
    median_prob_all_samples = median(
      prob_all_samples
    ),
    mean_prob_when_detected = mean(
      prob[detected],
      na.rm = TRUE
    ),
    median_prob_when_detected = median(
      prob[detected],
      na.rm = TRUE
    ),
    max_prob_when_detected = max(
      prob[detected],
      na.rm = TRUE
    ),
    max_padj_BH_when_detected = max(
      pval[detected],
      na.rm = TRUE
    ),
    .groups = "drop"
  )

global_summary <- neuron_glia_global |>
  group_by(interaction_id) |>
  summarise(
    global_prob = mean(
      prob,
      na.rm = TRUE
    ),
    global_padj_BH = min(
      pval,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

neuron_glia_ranked <- interaction_metadata |>
  left_join(
    replicate_summary,
    by = "interaction_id"
  ) |>
  left_join(
    global_summary,
    by = "interaction_id"
  ) |>
  mutate(
    global_prob = replace_na(
      global_prob,
      0
    ),
    robustness_score =
      recurrence_fraction *
      mean_prob_when_detected
  ) |>
  arrange(
    desc(n_replicates),
    desc(mean_prob_all_samples),
    desc(global_prob)
  )

write.csv(neuron_glia_ranked,file.path(output_dir,"tables","Q3_bidirectional_neuron_glia_ranked.csv"),row.names = FALSE)

write.csv(neuron_glia_ranked |> filter(direction_class == "Glia-to-neuron"),file.path(output_dir,"tables","Q3_glia_to_neuron_ranked.csv"),row.names = FALSE)

write.csv(neuron_glia_ranked |> filter(direction_class == "Neuron-to-glia"),file.path(output_dir,"tables","Q3_neuron_to_glia_ranked.csv"),row.names = FALSE)

top_interactions <- neuron_glia_ranked |>
  slice_head(n = 25) |>
  arrange(
    mean_prob_all_samples
  ) |>
  mutate(
    interaction_label = factor(
      interaction_label,
      levels = interaction_label
    )
  )

p_top_interactions <- ggplot(top_interactions,aes(x = interaction_label,y = mean_prob_all_samples,fill = direction_class)) +
  geom_col() +
  geom_text(aes(label = paste0(n_replicates,"/",number_of_replicates)),hjust = -0.15,size = 3) +
  coord_flip() + scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  theme_classic() +
  labs(x = NULL,y = "Mean communication strength across samples",fill = "Direction",title = "Top recurrent bidirectional neuron-glia interactions")

ggsave(file.path(output_dir,"plots","Q3_top_bidirectional_neuron_glia_interactions.png"),p_top_interactions,width = 12,height = 9,dpi = 300)

# Q4: Pathway recurrence
pathway_recurrence <- replicate_interactions |>
  distinct(
    replicate,
    functional_group,
    pathway_name
  ) |>
  group_by(
    functional_group,
    pathway_name
  ) |>
  summarise(
    n_replicates = n_distinct(
      replicate
    ),
    recurrence_fraction =
      n_replicates /
      number_of_replicates,
    .groups = "drop"
  ) |>
  arrange(
    desc(n_replicates)
  )

write.csv(pathway_recurrence,file.path(output_dir,"tables","Q4_pathway_recurrence_all_directions.csv"),row.names = FALSE)

pathway_recurrence_neuron_glia <-
  neuron_glia_replicates |>
  distinct(
    replicate,
    functional_group,
    pathway_name,
    direction_class
  ) |>
  group_by(
    functional_group,
    pathway_name,
    direction_class
  ) |>
  summarise(
    n_replicates = n_distinct(
      replicate
    ),
    recurrence_fraction =
      n_replicates /
      number_of_replicates,
    .groups = "drop"
  ) |>
  arrange(
    direction_class,
    desc(n_replicates)
  )

write.csv(pathway_recurrence_neuron_glia,file.path(output_dir,"tables","Q4_pathway_recurrence_bidirectional_neuron_glia.csv"),row.names = FALSE)

plot_pathway_recurrence <-
  pathway_recurrence_neuron_glia |>
  filter(
    functional_group !=
      "Other_detected_pathways"
  )

if (nrow(plot_pathway_recurrence) > 0) {

  p_recurrence <- ggplot(
    plot_pathway_recurrence,
    aes(
      x = reorder(
        pathway_name,
        n_replicates
      ),
      y = n_replicates,
      fill = functional_group
    )
  ) +
    geom_col() +
    facet_wrap(
      ~ direction_class,
      scales = "free_y"
    ) +
    coord_flip() +
    theme_classic() +
    labs(
      x = "Pathway",
      y = "Number of samples",
      fill = "Functional group",
      title = "Recurrence of bidirectional neuron-glia pathways"
    )

  ggsave(file.path(output_dir,"plots","Q4_pathway_recurrence_bidirectional_neuron_glia.png"),p_recurrence,width = 13,height = 8,dpi = 300)
}

# Recurrence matrix for top interactions
top_ids <- neuron_glia_ranked |>
  slice_head(n = 25) |>
  pull(interaction_id)

top_labels <- neuron_glia_ranked |>
  filter(
    interaction_id %in% top_ids
  ) |>
  arrange(
    desc(n_replicates),
    desc(mean_prob_all_samples),
    desc(global_prob)
  ) |>
  pull(interaction_label)

recurrence_matrix <- interaction_sample_grid |>
  filter(
    interaction_id %in% top_ids
  ) |>
  left_join(
    neuron_glia_ranked |>
      select(
        interaction_id,
        interaction_label
      ),
    by = "interaction_id"
  ) |>
  select(
    interaction_label,
    replicate,
    prob_all_samples
  ) |>
  pivot_wider(
    names_from = replicate,
    values_from = prob_all_samples,
    values_fill = 0
  ) |>
  column_to_rownames(
    "interaction_label"
  ) |>
  as.matrix()

recurrence_matrix <- recurrence_matrix[
  top_labels,
  names(cellchat_list),
  drop = FALSE
]

png(
  file.path(
    output_dir,
    "plots",
    "Q4_top_bidirectional_neuron_glia_recurrence_matrix.png"
  ),
  width = 3400,
  height = 3200,
  res = 300
)

pheatmap(
  recurrence_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Top bidirectional neuron-glia interactions across samples",
  fontsize_row = 6,
  fontsize_col = 9
)

dev.off()

# Save R objects and session information
saveRDS(
  list(
    global_interactions = global_interactions,
    replicate_interactions = replicate_interactions,
    celltype_pair_summary = celltype_pair_summary,
    pathway_strength = pathway_strength,
    neuron_glia_ranked = neuron_glia_ranked,
    pathway_recurrence = pathway_recurrence,
    pathway_recurrence_neuron_glia =
      pathway_recurrence_neuron_glia
  ),
  file.path(
    output_dir,
    "CellChat_bidirectional_results.rds"
  )
)

cat("\nCellChat filtering and ranking completed\n")
