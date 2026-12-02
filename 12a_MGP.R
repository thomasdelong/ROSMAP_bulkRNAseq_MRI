library(tidyverse)
library(edgeR)
library(markerGeneProfile)
library(yaml)

env <- read_yaml(here::here("01_environment.yml"))
scratch_path <- env$paths$scratch
code_path <- env$paths$code
out_dir <- paste0(scratch_path, "/processed_data/mgp/")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tissues <- c("dlpfc", "tc", "fc", "pcc", "hcn")
neuronal_classes <- c("GABAergic", "Glutamatergic")

## markers, selected as in 11
seaad_markers <- read.csv(paste0(code_path, "/data/seaad_class_markers.csv")) %>%
  rename('class' = 'cluster') %>%
  filter(p_val_adj == 0 & avg_log2FC > 3 & pct.1 > 0.5) %>%
  group_by(gene) %>%
  slice_max(pct.1) %>%
  slice_max(avg_log2FC) %>%
  ungroup()
marker_groups <- list(neuron = seaad_markers$gene[seaad_markers$class %in% neuronal_classes],
                      nonneuron = seaad_markers$gene[!seaad_markers$class %in% neuronal_classes])
print(table(seaad_markers$class))

#make ensembl map with gprofiler if it doesn't exist
map_file <- paste0(scratch_path, "/processed_data/ensembl_symbol_map.csv")
get_symbol_map <- function(ensembl_ids) {
  if (file.exists(map_file)) {
    symbol_map <- read.csv(map_file)
    if (all(ensembl_ids %in% symbol_map$ensembl)) return(symbol_map)
  }
  symbol_map <- gprofiler2::gconvert(ensembl_ids)[c('input', 'name')] %>%
    distinct(input, .keep_all = TRUE) %>%
    rename('ensembl' = 'input', 'symbol' = 'name')
  write.csv(symbol_map, map_file, row.names = FALSE)
  symbol_map
}

estimates <- list(); marker_info <- list()
for (tissue in tissues) {
  # refiltering
  kept_specimens <- colnames(read.csv(paste0(scratch_path, "/processed_data/", tissue, "_RNAseq_counts_filtered.csv"),
                                      row.names = 1, check.names = FALSE, nrows = 1))
  counts <- read.csv(paste0(scratch_path, "/processed_data/", tissue, "_RNAseq_counts.csv"), row.names = 1, check.names = FALSE)[, kept_specimens]
  metadata <- read.csv(paste0(scratch_path, "/processed_data/", tissue, "_RNAseq_metadata.csv"), row.names = 1, check.names = FALSE)[kept_specimens, ]
  logcpm <- cpm(DGEList(as.matrix(counts)), log = TRUE, prior.count = 1)
  logcpm <- logcpm[rowMeans(logcpm) > 1, ]

  # ensemble to name
  symbol_map <- get_symbol_map(rownames(counts))
  expr <- data.frame(Gene.Symbol = symbol_map$symbol[match(rownames(logcpm), symbol_map$ensembl)], mean = rowMeans(logcpm), logcpm, check.names = FALSE) %>%
    filter(!is.na(Gene.Symbol)) %>%
    arrange(desc(mean)) %>%
    filter(!duplicated(Gene.Symbol)) %>%
    dplyr::select(-mean)

  # mgp
  mgp <- mgpEstimate(exprData = expr, genes = marker_groups, geneColName = 'Gene.Symbol', geneTransform = NULL,
                     groups = NULL, seekConsensus = FALSE, removeMinority = TRUE, outlierSampleRemove = FALSE)

  estimates[[tissue]] <- data.frame(region = tissue, specimenID = colnames(logcpm), projid = metadata$projid, RIN = metadata$RIN,
                                    neuron = mgp$estimates$neuron[colnames(logcpm)], nonneuron = mgp$estimates$nonneuron[colnames(logcpm)])
  marker_info[[tissue]] <- data.frame(region = tissue, group = names(marker_groups),
                                      expressed = sapply(mgp$allMarkerExpression, nrow),
                                      kept = sapply(mgp$usedMarkerExpression, nrow),
                                      pc1_var_share = sapply(mgp$trimmedPCAs, function(p) summary(p)$importance[2, 1]), row.names = NULL)
  print(paste0(tissue, ': ', ncol(logcpm), ' specimens'))
}
estimates <- bind_rows(estimates)
marker_info <- bind_rows(marker_info)
write.csv(estimates, paste0(out_dir, "mgp_estimates.csv"), row.names = FALSE)
write.csv(marker_info, paste0(out_dir, "mgp_marker_info.csv"), row.names = FALSE)
print(marker_info)

## neuronal against non-neuronal estimate, every specimen, one panel per region
region_labels <- c(dlpfc = "DLPFC", tc = "TC", fc = "FC", pcc = "PCC", hcn = "HCN")
plot_data <- estimates %>% mutate(region = factor(region_labels[region], levels = region_labels))
panel_stats <- plot_data %>%
  group_by(region) %>%
  summarise(label = sprintf("n = %d\nrho = %.2f", n(), cor(neuron, nonneuron, method = "spearman")), .groups = "drop")

p <- ggplot(plot_data, aes(x = nonneuron, y = neuron)) +
  geom_point(aes(color = RIN), size = 1.2, alpha = 0.8) +
  geom_text(data = panel_stats, aes(label = label), x = Inf, y = Inf, hjust = 1.1, vjust = 1.2, size = 3) +
  facet_wrap(~ region, nrow = 1, scales = "free") +
  scale_color_viridis_c() +
  theme_minimal() +
  labs(x = "Non-neuronal MGP (PC1 score)", y = "Neuronal MGP (PC1 score)",
       title = "Neuronal against non-neuronal marker gene profile, all bulk RNA specimens")

dir.create(paste0(scratch_path, "/figures/supplemental"), recursive = TRUE, showWarnings = FALSE)
ggsave(file = paste0(scratch_path, "/figures/supplemental/12_mgp_neuron_vs_nonneuron.svg"), plot = p, width = 14, height = 3.5, device = svg)

# sequencing batch
batch_info <- bind_rows(lapply(tissues, function(t)
  read.csv(paste0(scratch_path, "/processed_data/", t, "_RNAseq_metadata.csv"), row.names = 1, check.names = FALSE) %>%
    rownames_to_column("specimenID") %>%
    transmute(specimenID, batch = as.character(sequencingBatch))))
plot_data <- plot_data %>% left_join(batch_info, by = "specimenID")
 
p_batch <- ggplot(plot_data, aes(x = nonneuron, y = neuron)) +
  geom_point(aes(color = batch), size = 1.2, alpha = 0.8) +
  geom_text(data = panel_stats, aes(label = label), x = Inf, y = Inf, hjust = 1.1, vjust = 1.2, size = 3) +
  facet_wrap(~ region, nrow = 1, scales = "free") +
  theme_minimal() +
  labs(x = "Non-neuronal MGP (PC1 score)", y = "Neuronal MGP (PC1 score)", color = "Sequencing batch",
       title = "Neuronal against non-neuronal marker gene profile, all bulk RNA specimens, by sequencing batch")
ggsave(file = paste0(scratch_path, "/figures/supplemental/12_mgp_neuron_vs_nonneuron_batch.svg"), plot = p_batch, width = 14, height = 3.5, device = svg)
## library prep
prep_info <- bind_rows(lapply(tissues, function(t)
  read.csv(paste0(scratch_path, "/processed_data/", t, "_RNAseq_metadata.csv"), row.names = 1, check.names = FALSE) %>%
    rownames_to_column("specimenID") %>%
    transmute(specimenID, prep = as.character(libraryPrep))))
plot_data <- plot_data %>% left_join(prep_info, by = "specimenID")
p_prep <- ggplot(plot_data, aes(x = nonneuron, y = neuron)) +
  geom_point(aes(color = prep), size = 1.2, alpha = 0.8) +
  geom_text(data = panel_stats, aes(label = label), x = Inf, y = Inf, hjust = 1.1, vjust = 1.2, size = 3) +
  facet_wrap(~ region, nrow = 1, scales = "free") +
  theme_minimal() +
  labs(x = "Non-neuronal MGP (PC1 score)", y = "Neuronal MGP (PC1 score)", color = "Library prep",
       title = "Neuronal against non-neuronal marker gene profile, all bulk RNA specimens, by library prep")
ggsave(file = paste0(scratch_path, "/figures/supplemental/12_mgp_neuron_vs_nonneuron_libraryprep.svg"), plot = p_prep, width = 14, height = 3.5, device = svg)

## specimens in the MRI analysis set (07's output), all regions on one plot. Each region's MGP is its own PCA, so the raw
## scores are on different scales: they are z-scored within region first (over all of that region's specimens)
mri_specimens <- read.csv(paste0(scratch_path, "/processed_data/07_combined_wholebrain_metadata.csv"))$specimenID
mri_data <- plot_data %>%
  group_by(region) %>%
  mutate(neuron_z = as.numeric(scale(neuron)), nonneuron_z = as.numeric(scale(nonneuron))) %>%
  ungroup() %>%
  filter(specimenID %in% mri_specimens)
mri_stats <- mri_data %>%
  group_by(region) %>%
  summarise(n = n(), rho = cor(neuron, nonneuron, method = "spearman"), .groups = "drop")
mri_label <- paste0(mri_stats$region, ": n = ", mri_stats$n, ", rho = ", sprintf("%.2f", mri_stats$rho), collapse = "\n")
 
p_mri <- ggplot(mri_data, aes(x = nonneuron_z, y = neuron_z, color = region)) +
  geom_point(size = 1.5, alpha = 0.8) +
  annotate("text", x = Inf, y = Inf, label = mri_label, hjust = 1.05, vjust = 1.1, size = 3) +
  theme_minimal() +
  labs(x = "Non-neuronal MGP (z within region)", y = "Neuronal MGP (z within region)", color = "RNA region",
       title = "Neuronal vs non-neuronal MGP, MRI analysis set")
ggsave(file = paste0(scratch_path, "/figures/supplemental/12_mgp_neuron_vs_nonneuron_mri.svg"), plot = p_mri, width = 7, height = 6, device = svg)
 
tc_data <- estimates %>%
  filter(region == "tc") %>%
  mutate(neuronal_index = as.numeric(scale(neuron)) - as.numeric(scale(nonneuron))) %>%
  filter(neuron > -40)
tc_rho <- cor(tc_data$neuron, tc_data$nonneuron, method = "spearman")

p_tc <- ggplot(tc_data, aes(x = nonneuron, y = neuron, color = neuronal_index)) +
  geom_point(size = 1.8, alpha = 0.9) +
  annotate("text", x = Inf, y = Inf, label = sprintf("n = %d\nrho = %.2f", nrow(tc_data), tc_rho), hjust = 1.1, vjust = 1.2, size = 3) +
  scale_color_gradient2(low = "#2166ac", mid = "grey85", high = "#b2182b", midpoint = 0) +
  theme_minimal() +
  labs(x = "Non-neuronal MGP (PC1 score)", y = "Neuronal MGP (PC1 score)", color = "Neuronal\nindex",
       title = "TC: neuronal against non-neuronal marker gene profile",
       subtitle = "index = z(neuronal MGP) - z(non-neuronal MGP), z over all TC specimens")
ggsave(file = paste0(scratch_path, "/figures/supplemental/12_mgp_tc_neuron_vs_nonneuron_index.svg"), plot = p_tc, width = 6.5, height = 5, device = svglite::svglite)