library(limma)
library(edgeR)
library(tidyverse)
library(yaml)
 
rna_tissue <- "temporalcortex"; region_feature <- "middletemporal.GrayVol_norm"
 
env <- read_yaml(here::here("01_environment.yml"))
scratch_path <- env$paths$scratch; code_path <- env$paths$code
 
combined_data <- read.csv(paste0(scratch_path, "/processed_data/07_combined_wholebrain_metadata.csv"), check.names = FALSE)
counts <- read.csv(paste0(scratch_path, "/processed_data/07_rnaseq_counts_subset.csv"), row.names = 1, check.names = FALSE)
dkt <- read.csv(paste0(scratch_path, "/processed_data/DKT_stats_combat_averaged.csv")) %>%
  rename(projid = Subject) %>% group_by(projid) %>% filter(Session == max(Session)) %>% ungroup()
 
## specimens, covariates and the MRI feature, as in 08
data <- combined_data[, -1] %>%
  filter(gsub(" ", "", tissue) == rna_tissue) %>%
  left_join(dkt[, c('projid', region_feature)], by = 'projid') %>%
  column_to_rownames('specimenID')
data <- data[!is.na(data[[region_feature]]), ]
data$x <- data[[region_feature]]
data$sequencingBatch <- factor(data$sequencingBatch); data$libraryPrep <- factor(data$libraryPrep)
batches_with_two_preps <- data %>% distinct(sequencingBatch, libraryPrep) %>% count(sequencingBatch) %>% filter(n > 1)
stopifnot("a sequencing batch used more than one library prep; add libraryPrep to covs" = nrow(batches_with_two_preps) == 0)
covs <- c("age_diff", "age_death", "master_brain_side", "msex")
if (n_distinct(data$sequencingBatch) > 1) covs <- c(covs, "sequencingBatch")
 
## neuronal index, as in 08_dkt_regions_dream_rrna_test.R
mgp <- read.csv(paste0(scratch_path, "/processed_data/mgp/mgp_estimates.csv")) %>%
  filter(region == "tc") %>%
  mutate(score = as.numeric(scale(neuron)) - as.numeric(scale(nonneuron)))
score <- mgp$score[match(rownames(data), mgp$specimenID)]
stopifnot("specimens missing from mgp_estimates.csv" = !anyNA(score))
data$score <- score
data$neuronal_index <- as.numeric(scale(qnorm((rank(score) - 0.5) / length(score))))
cat(sprintf("TC specimens: %d; index vs %s Spearman %.2f\n", nrow(data), region_feature, cor(data$neuronal_index, data$x, method = "spearman")))
 
## the two fits: identical apart from the index
dge <- calcNormFactors(DGEList(as.matrix(counts[, rownames(data)])))
fit_tt <- function(cv) {score <- mgp$score[match(rownames(data), mgp$specimenID)]
  v <- voomWithQualityWeights(dge, model.matrix(reformulate(cv), data))
  topTable(eBayes(lmFit(v, model.matrix(reformulate(c("x", cv)), data))), coef = "x", number = Inf) %>% rownames_to_column("ensembl")
}
fits <- list(without = fit_tt(covs), with = fit_tt(c(covs, "neuronal_index")))
tt_dir <- paste0(scratch_path, "/processed_data/toptables/tc_index_comparison/"); dir.create(tt_dir, recursive = TRUE, showWarnings = FALSE)
for (k in names(fits)) write.csv(fits[[k]], paste0(tt_dir, k, "_index.csv"), row.names = FALSE)
 
## gene symbols (cached map from 12_mgp_estimates.R if there, otherwise gprofiler, as 11 does) and SEA-AD class markers
map_file <- paste0(scratch_path, "/processed_data/ensembl_symbol_map.csv")
symbol_map <- if (file.exists(map_file) && all(rownames(counts) %in% read.csv(map_file)$ensembl)) read.csv(map_file) else
  gprofiler2::gconvert(rownames(counts))[c("input", "name")] %>% distinct(input, .keep_all = TRUE) %>% rename(ensembl = input, symbol = name)
markers <- read.csv(paste0(code_path, "/data/seaad_class_markers.csv")) %>%
  rename(class = cluster) %>%
  filter(p_val_adj == 0 & avg_log2FC > 3 & pct.1 > 0.5) %>%
  group_by(gene) %>% slice_max(pct.1) %>% slice_max(avg_log2FC) %>% ungroup() %>%
  select(symbol = gene, class)
classes <- c("Glutamatergic", "GABAergic", "Astrocyte", "Oligodendrocyte", "OPC", "Microglia-PVM", "Endothelial", "VLMC")
class_colours <- c(Glutamatergic = "#d7301f", GABAergic = "#fc8d59", Astrocyte = "#1f78b4", Oligodendrocyte = "#33a02c",
                   OPC = "#b2df8a", `Microglia-PVM` = "#6a3d9a", Endothelial = "#657fff", VLMC = "#b429e7", `Non-Marker` = "grey80")

titles <- c(without = "Without neuronal index", with = "With neuronal index as a covariate")
titles <- sapply(names(titles), function(k) sprintf("%s\n%d genes at FDR < 0.1, pi1 = %.2f", titles[[k]], sum(fits[[k]]$adj.P.Val < 0.1), 1 - propTrueNull(fits[[k]]$P.Value)))
plot_data <- bind_rows(lapply(names(fits), function(k) fits[[k]] %>% mutate(model = titles[[k]]))) %>%
  left_join(symbol_map, by = "ensembl") %>% left_join(markers, by = "symbol") %>%
  mutate(class = factor(coalesce(class, "Non-Marker"), levels = c(classes, "Non-Marker")),
         model = factor(model, levels = titles), y = -log10(P.Value))
 
## summaries: genes at FDR < 0.1, and markers at FDR < 0.1 by class
stats <- plot_data %>% group_by(model) %>%
  summarise(n = n(), fdr10 = sum(adj.P.Val < 0.1), pi1 = 1 - propTrueNull(P.Value), .groups = "drop")
print(as.data.frame(stats), row.names = FALSE)
by_class <- plot_data %>% filter(class != "Non-Marker") %>% group_by(model, class) %>%
  summarise(markers = n(), fdr10 = sum(adj.P.Val < 0.1), median_logFC = median(logFC), .groups = "drop")
print(as.data.frame(by_class), row.names = FALSE)
 
## volcano plots: same axes in both panels; non-markers underneath, markers on top
fdr_line <- plot_data %>% group_by(model) %>% summarise(p = if (any(adj.P.Val < 0.1)) max(P.Value[adj.P.Val < 0.1]) else NA_real_, .groups = "drop")
point_layer <- if (requireNamespace("ggrastr", quietly = TRUE)) function(...) ggrastr::geom_point_rast(..., raster.dpi = 600) else geom_point
p <- ggplot(plot_data, aes(logFC, y)) +
  point_layer(data = filter(plot_data, class == "Non-Marker"), aes(colour = class), size = 0.6) +
  point_layer(data = filter(plot_data, class != "Non-Marker") %>% arrange(desc(class)), aes(colour = class), size = 1.3) +
  geom_hline(data = filter(fdr_line, !is.na(p)), aes(yintercept = -log10(p)), linetype = "dashed", colour = "grey40") +
  facet_wrap(~ model) +
  scale_colour_manual(values = class_colours, drop = FALSE, name = "SEA-AD class marker") +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank(), strip.background = element_blank()) +
  labs(x = expression(beta), y = expression(-log[10]~p))
#   labs(x = expression(beta), y = expression(-log[10]~p),
#        title = sprintf("TC gene expression and middle temporal volume (n = %d)", nrow(data)),
#        caption = "Dashed line: FDR 0.1.")
out_dir <- paste0(scratch_path, "/figures/supplemental"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(paste0(out_dir, "/13_tc_volcano_index.svg"), p, width = 11, height = 5, device = svglite::svglite)

p <- ggplot(data, aes(x = middletemporal.GrayVol_norm, y = neuronal_index))+
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5, linetype = 'dashed') +
  geom_point(shape = 21, fill = "#c30000", stroke = 0.25, size = 4) 
print(cor(data$middletemporal.GrayVol_norm, data$neuronal_index))
print(summary(lm(data, formula='middletemporal.GrayVol_norm ~ neuronal_index')))


ggsave(paste0(out_dir, "/13_tc_volume_vs_index.svg"), p, width = 6.5, height = 6, device = svglite::svglite)

p <- ggplot(data, aes(y = middletemporal.GrayVol_norm, x = neuronal_index))+
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.5, linetype = 'dashed') +
  geom_point(shape = 21, fill = "#c30000", stroke = 0.25, size = 4) 
print(cor(data$middletemporal.GrayVol_norm, data$neuronal_index))
print(summary(lm(data, formula='middletemporal.GrayVol_norm ~ neuronal_index')))

ggsave(paste0(out_dir, "/13_tc_volume_vs_index_flipped.svg"), p, width = 6.5, height = 6, device = svglite::svglite)

#trajectory
dkt_all <- read.csv(paste0(scratch_path, "/processed_data/DKT_stats_combat_averaged.csv")) %>% rename(projid = Subject)
ages <- read.csv(paste0(scratch_path, "/processed_data/MRI_age_info.csv")) %>% rename(projid = Subject) %>% select(projid, Session, age_scan)
people <- data %>% distinct(projid, score) %>%
  mutate(third = factor(ntile(score, 3), labels = c("bottom third", "middle third", "top third")),
         half = factor(ntile(score, 2), labels = c("bottom half", "top half")))
traj <- dkt_all %>% select(projid, Session, vol = all_of(region_feature)) %>%
  filter(projid %in% people$projid, !is.na(vol)) %>%
  inner_join(ages, by = c("projid", "Session")) %>%
  group_by(projid) %>% mutate(years = age_scan - age_scan[Session == max(Session)]) %>% ungroup() %>%
  inner_join(people, by = "projid") %>% arrange(projid, years)
cat(sprintf("\n%d of %d TC people have session ages; %d scans, %d people with 2+ scans, earliest %.1f years before the last\n",
            n_distinct(traj$projid), nrow(people), nrow(traj), sum(table(traj$projid) > 1), -min(traj$years)))
mri_theme <- theme_bw() + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border = element_blank())
xlab_mri <- "Years before last MRI"; ylab_mri <- "middle temporal volume"
bin_means <- function(df, group) df %>% mutate(bin = round(years)) %>% group_by(.data[[group]], bin) %>%
  summarise(n = n_distinct(projid), mean = mean(vol), se = sd(vol) / sqrt(n), .groups = "drop") %>% filter(n >= 5)

death_seg <- traj %>%
  filter(years == 0) %>%       
  inner_join(distinct(data, projid, age_death), by = "projid") %>%
  filter(!is.na(age_death)) %>%
  mutate(death_dif = age_death - age_scan)

# individual trajectories shaded by the index
half_cols <- c("bottom half" = "#08306b", "top half" = "#67000d")
p_traj <- ggplot(traj, aes(years, vol, group = projid, color = score)) +
  geom_line(linewidth = 0.4, alpha = 1) + 
  geom_point(size = 1, alpha = 1) +
  scale_colour_gradient2(low = "#2166ac", mid = "grey80", high = "#b2182b", midpoint = 0, name = "TC neuronal\nindex") +
  geom_line(stat = 'smooth', data = filter(traj, half == 'bottom half'), aes(years, vol), inherit.aes = FALSE, method = "lm", formula = y ~ x,
                                      se = TRUE, colour = half_cols[['bottom half']], linetype = "dashed", linewidth = 1, alpha = 0.5)+
  geom_line(stat = 'smooth', data = filter(traj, half == 'top half'), aes(years, vol), inherit.aes = FALSE, method = "lm", formula = y ~ x,
                                      se = TRUE, colour = half_cols[['top half']], linetype = "dashed", linewidth = 1, alpha = 0.5)+
  # geom_segment(data = death_seg,
  #              aes(x = 0, xend = death_dif, y = vol, yend = vol, color = score),
  #              inherit.aes = FALSE, linetype = "dashed", linewidth = 0.4) +
  mri_theme + labs(x = xlab_mri, y = ylab_mri, subtitle = sprintf("%d individuals, %d scans", n_distinct(traj$projid), nrow(traj)))
ggsave(paste0(out_dir, "/13_tc_middletemporal_trajectories_index.svg"), p_traj, width = 7.5, height = 5, device = svglite::svglite)

# thirds
third_cols <- c("bottom third" = "#2166ac", "middle third" = "grey55", "top third" = "#b2182b")
binned <- bin_means(traj, "third")
p_third <- ggplot(binned, aes(bin, mean, colour = third, fill = third)) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
  scale_colour_manual(values = third_cols, name = "TC neuronal index") + scale_fill_manual(values = third_cols, name = "TC neuronal index") +
  mri_theme + labs(x = xlab_mri, y = ylab_mri, caption = "Mean +/- SE per one-year bin; bins with fewer than 5 people of a third are not drawn.")
ggsave(paste0(out_dir, "/13_tc_middletemporal_trajectories_thirds.svg"), p_third, width = 7, height = 5, device = svglite::svglite)
print(as.data.frame(binned %>% select(third, bin, n) %>% tidyr::pivot_wider(names_from = third, values_from = n)), row.names = FALSE)