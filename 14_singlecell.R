library(tidyverse)
library(yaml)

env <- read_yaml(here::here("01_environment.yml"))
data_path <- env$paths$data
scratch_path <- env$paths$scratch

out_data <- file.path(scratch_path, "processed_data", "14_snRNA")
out_figs <- file.path(scratch_path, "figures/main")
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)
dir.create(out_figs, recursive = TRUE, showWarnings = FALSE)

min_cells_per_donor  <- 500
# outlier cutoff for the neuron/non-neuron ratio test
max_gray_white_ratio <- 4
# for UMIs at subclass level
min_cells_for_mean   <- 5
# subclass present in this many people to compare case/control
min_donors_per_group <- 10

neuron_subclasses <- c("Chandelier", "L2/3 IT", "L4 IT", "L5 ET", "L5 IT", "L5/6 NP",
                       "L6 CT", "L6 IT", "L6 IT Car3", "L6b", "Lamp5", "Lamp5 Lhx6",
                       "Pax6", "Pvalb", "Sncg", "Sst", "Sst Chodl", "Vip")
non_neuron_subclasses <- c("Astrocyte", "Endothelial", "Microglia-PVM",
                           "Oligodendrocyte", "OPC", "VLMC")

# subclass colors
set.seed(14)
all_subclasses <- c(neuron_subclasses, non_neuron_subclasses)
subclass_colors <- setNames(sample(scales::hue_pal()(length(all_subclasses))), all_subclasses)

plot_theme <- theme_minimal(base_size = 18) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "top",
        legend.key.width = unit(2, "cm"))


green_raw <- readRDS(file.path(data_path, "ROSMAP_RNA/Single_Cell/Green_combined.rds"))

# Case/control from cogdx, as in 14c: AD dementia (cogdx 4) vs no cognitive impairment
# (cogdx 1); everyone else is dropped. Green's own Diagnosis is dementia (cogdx 4-6) vs
# none (cogdx 1-3), checked in 14d. Donor is matched to projid directly, or through
# individualID in the harmonization metadata.
rosmaster <- read.csv(file.path(data_path, "ROSMAP_RNA/Metadata/rosmaster.csv")) %>%
  transmute(projid = as.character(as.integer(projid)), cogdx)
id_map <- read.csv(file.path(data_path, "ROSMAP_RNA/Metadata/RNAseq_Harmonization_ROSMAP_combined_metadata.csv")) %>%
  distinct(individualID, projid) %>%
  transmute(individualID, projid = as.character(as.integer(projid)))

donor_cogdx <- tibble(Donor = unique(as.character(green_raw$Donor))) %>%
  mutate(projid_direct = as.character(suppressWarnings(as.integer(Donor))),
         projid = if_else(projid_direct %in% rosmaster$projid, projid_direct,
                          id_map$projid[match(Donor, id_map$individualID)])) %>%
  left_join(rosmaster, by = "projid") %>%
  transmute(Donor, projid,
            Diagnosis = factor(case_when(cogdx == 4 ~ "Case", cogdx == 1 ~ "Control"),
                               levels = c("Control", "Case")))
print(table(donor_cogdx$Diagnosis, useNA = "ifany"))

cells <- green_raw %>%
  as_tibble() %>%
  transmute(Donor = as.character(Donor), Age, Sex = tolower(Sex),
            Subclass = predicted.id, nCount_RNA) %>%
  inner_join(donor_cogdx, by = "Donor") %>%
  filter(!is.na(Diagnosis)) %>%
  filter(Age != "89+") %>%
  mutate(Age = as.numeric(Age)) %>%
  group_by(Donor) %>%
  filter(n() > min_cells_per_donor) %>%
  ungroup()
rm(green_raw)

unlisted <- setdiff(unique(cells$Subclass), c(neuron_subclasses, non_neuron_subclasses))
if (length(unlisted) > 0) {
  message("Subclasses in neither the neuron nor non-neuron list: ",
          paste(unlisted, collapse = ", "))
}

# summaries of each subclass per donor
donor_subclass <- cells %>%
  group_by(Donor, Age, Sex, Diagnosis, Subclass) %>%
  summarize(n_cells = n(),
            total_umi = sum(nCount_RNA),
            mean_umi = mean(nCount_RNA),
            .groups = "drop") %>%
  complete(nesting(Donor, Age, Sex, Diagnosis), Subclass,
           fill = list(n_cells = 0L, total_umi = 0)) %>%
  group_by(Donor) %>%
  mutate(proportion = n_cells / sum(n_cells),
         umi_share = total_umi / sum(total_umi),
         donor_mean_umi = sum(total_umi) / sum(n_cells)) %>%
  ungroup()

donors <- donor_subclass %>%
  group_by(Donor, Age, Sex, Diagnosis) %>%
  summarize(total_cells = sum(n_cells),
            neuron_count = sum(n_cells[Subclass %in% neuron_subclasses]),
            non_neuron_count = sum(n_cells[Subclass %in% non_neuron_subclasses]),
            .groups = "drop") %>%
  mutate(gray_white_ratio = neuron_count / non_neuron_count)

mean_cells <- donor_subclass %>%
  group_by(Subclass) %>%
  summarize(mean_cells = mean(n_cells))

write_csv(donor_subclass, file.path(out_data, "14_donor_subclass_summary.csv"))
write_csv(donors, file.path(out_data, "14_donor_summary.csv"))
print(table(donors$Diagnosis))

# does gray/white balance differ in AD cases?
gray_white <- donors %>% filter(gray_white_ratio < max_gray_white_ratio)

gray_white_test <- t.test(gray_white_ratio ~ Diagnosis, data = gray_white)
print(gray_white_test)
writeLines(capture.output(print(gray_white_test)),
           file.path(out_data, "14_gray_white_ratio_ttest.txt"))

gray_white_plot <- ggplot(gray_white, aes(x = Diagnosis, y = gray_white_ratio)) +
  geom_violin() +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  labs(x = NULL, y = "Neuron / non-neuron nuclei") +
  plot_theme
ggsave(file.path(out_figs, "14_gray_white_ratio.svg"), gray_white_plot,
       width = 5, height = 6, device = svg)

# Each comparison below is lm(outcome ~ Diagnosis + Age + Sex) per subclass; the
# DiagnosisCase coefficient is the Case - Control difference adjusted for age and sex.

# UMI per cell by subclass (donors with >= min_cells_for_mean nuclei of the subclass;
# subclasses with < min_donors_per_group such donors in either group are skipped)
umi_per_cell_stats <- donor_subclass %>%
  filter(n_cells >= min_cells_for_mean) %>%
  group_by(Subclass) %>%
  filter(sum(Diagnosis == "Case") >= min_donors_per_group,
         sum(Diagnosis == "Control") >= min_donors_per_group) %>%
  group_modify(~ broom::tidy(lm(mean_umi ~ Diagnosis + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "DiagnosisCase")) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value) %>%
  left_join(mean_cells, by = "Subclass") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
write_csv(umi_per_cell_stats, file.path(out_data, "14_umi_per_cell_case_control.csv"))

umi_per_cell_plot <- ggplot(umi_per_cell_stats,
                            aes(x = reorder(Subclass, estimate), y = estimate)) +
  geom_hline(yintercept = 0, color = "steelblue") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high)) +
  geom_point(aes(size = mean_cells)) +
  labs(x = "Subclass", y = "UMIs per nucleus, Case - Control",
       size = "Mean cells per donor:") +
  plot_theme
ggsave(file.path(out_figs, "14_umi_per_cell_case_control.svg"), umi_per_cell_plot,
       width = 10, height = 6, device = svg)

# neuronal composition: each neuronal subclass as a percentage of the donor's neurons
# (all donors, zeros included)
neuron_pct_stats <- donor_subclass %>%
  filter(Subclass %in% neuron_subclasses) %>%
  group_by(Donor) %>%
  mutate(pct_of_neurons = 100 * n_cells / sum(n_cells)) %>%
  group_by(Subclass) %>%
  group_modify(~ broom::tidy(lm(pct_of_neurons ~ Diagnosis + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "DiagnosisCase")) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value) %>%
  left_join(mean_cells, by = "Subclass") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
write_csv(neuron_pct_stats, file.path(out_data, "14_neuron_composition_case_control.csv"))

neuron_pct_plot <- ggplot(neuron_pct_stats,
                          aes(x = reorder(Subclass, estimate), y = estimate)) +
  geom_hline(yintercept = 0, color = "steelblue") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high)) +
  geom_point(aes(size = mean_cells)) +
  labs(x = "Subclass", y = "% of neurons, Case - Control (% pts)",
       size = "Mean cells per donor:") +
  plot_theme +
  theme(legend.key.width = unit(0.8, "cm"))
ggsave(file.path(out_figs, "14_neuron_composition_case_control.svg"), neuron_pct_plot,
       width = 10, height = 6, device = svg)

# umi_share = a subclass's UMIs / the donor's total UMIs,
# ie how much each subclass is likely contributing to the bulk signal (all donors)
umi_share_stats <- donor_subclass %>%
  mutate(umi_share_pct = 100 * umi_share) %>%
  group_by(Subclass) %>%
  group_modify(~ broom::tidy(lm(umi_share_pct ~ Diagnosis + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "DiagnosisCase")) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value) %>%
  left_join(mean_cells, by = "Subclass") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
write_csv(umi_share_stats, file.path(out_data, "14_umi_share_case_control.csv"))

umi_share_plot <- ggplot(umi_share_stats,
                         aes(x = reorder(Subclass, estimate), y = estimate)) +
  geom_hline(yintercept = 0, color = "steelblue") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high)) +
  geom_point(aes(size = mean_cells)) +
  labs(x = "Subclass", y = "UMI share, Case - Control (% pts)",
       size = "Mean cells per donor:") +
  plot_theme
ggsave(file.path(out_figs, "14_umi_share_case_control.svg"), umi_share_plot,
       width = 10, height = 6, device = svg)

# total umi for a subclass divided by total number of cells, IE the contribution
# of that subclass to the overall average umi per cell
umi_contrib <- donor_subclass %>%
  group_by(Donor) %>%
  mutate(umi_contrib = total_umi / sum(n_cells)) %>%
  ungroup()

# getting mean umi by summing up the previous but it's the same as if you just did
# total umi divided by total cells
overall_umi <- umi_contrib %>%
  group_by(Donor, Age, Sex, Diagnosis) %>%
  summarize(donor_mean_umi = sum(umi_contrib), .groups = "drop")
overall_effect <- broom::tidy(lm(donor_mean_umi ~ Diagnosis + Age + Sex, data = overall_umi),
                              conf.int = TRUE) %>%
  filter(term == "DiagnosisCase")
print(overall_effect)

# each subclass's share of control UMIs, to compare with its share of the change
control_share <- donor_subclass %>%
  filter(Diagnosis == "Control") %>%
  group_by(Subclass) %>%
  summarize(control_pct_of_umis = 100 * mean(umi_share))

umi_contrib_stats <- umi_contrib %>%
  group_by(Subclass) %>%
  group_modify(~ broom::tidy(lm(umi_contrib ~ Diagnosis + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "DiagnosisCase")) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value) %>%
  left_join(mean_cells, by = "Subclass") %>%
  left_join(control_share, by = "Subclass") %>%
  mutate(pct_of_overall = 100 * estimate / overall_effect$estimate,
         p_adj = p.adjust(p, method = "BH"))
stopifnot(isTRUE(all.equal(sum(umi_contrib_stats$estimate), overall_effect$estimate)))
write_csv(umi_contrib_stats, file.path(out_data, "14_umi_contribution_case_control.csv"))

umi_contrib_plot <- ggplot(umi_contrib_stats,
                           aes(x = reorder(Subclass, estimate), y = estimate,
                               color = Subclass)) +
  geom_hline(yintercept = 0, color = "grey50") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high), linewidth = 1) +
  geom_point(aes(size = mean_cells)) +
  scale_color_manual(values = subclass_colors, guide = "none") +
  labs(x = "Subclass", y = "Subclass contribution to\nchange in UMIs per nucleus",
       size = "Mean cells per donor:",
       caption = sprintf("Overall change: %.0f UMIs per nucleus (95%% CI %.0f to %.0f)",
                         overall_effect$estimate, overall_effect$conf.low,
                         overall_effect$conf.high)) +
  plot_theme +
  theme(legend.key.width = unit(0.8, "cm"),
        plot.caption = element_text(hjust = 0, size = 12),
        plot.caption.position = "plot")
ggsave(file.path(out_figs, "14_umi_contribution_case_control.svg"), umi_contrib_plot,
       width = 10, height = 6.5, device = svg)

# Does the overall change survive without L2/3 IT nuclei?
without_l23 <- cells %>%
  filter(Subclass != "L2/3 IT") %>%
  group_by(Donor, Age, Sex, Diagnosis) %>%
  summarize(donor_mean_umi = mean(nCount_RNA), .groups = "drop")
without_l23_effect <- broom::tidy(lm(donor_mean_umi ~ Diagnosis + Age + Sex, data = without_l23),
                                  conf.int = TRUE) %>%
  filter(term == "DiagnosisCase")
bind_rows(all_nuclei = overall_effect, without_L23_IT = without_l23_effect, .id = "nuclei") %>%
  print() %>%
  write_csv(file.path(out_data, "14_umi_per_nucleus_with_without_L23IT.csv"))

# subclass umi per nucleus vs neuronal index
dlpfc_index <- read.csv(file.path(scratch_path, "processed_data/mgp/mgp_estimates.csv")) %>%
  filter(region == "dlpfc") %>%
  mutate(neuronal_index = as.numeric(scale(neuron)) - as.numeric(scale(nonneuron)),
         projid = as.character(as.integer(projid))) %>%
  group_by(projid) %>%
  summarize(neuronal_index = mean(neuronal_index), .groups = "drop")

# standardized beta: SD of the index per SD of the subclass's UMIs per nucleus
subclass_vs_index <- donor_subclass %>%
  filter(n_cells >= min_cells_for_mean) %>%
  left_join(distinct(donor_cogdx, Donor, projid), by = "Donor") %>%
  inner_join(dlpfc_index, by = "projid") %>%
  group_by(Subclass) %>%
  filter(n() >= 2 * min_donors_per_group) %>%
  group_modify(~ broom::tidy(lm(scale(neuronal_index) ~ scale(mean_umi) + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "scale(mean_umi)") %>%
                 mutate(n_donors = nrow(.x))) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value, n_donors) %>%
  left_join(mean_cells, by = "Subclass") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
print(arrange(subclass_vs_index, desc(estimate)), n = Inf)
write_csv(subclass_vs_index, file.path(out_data, "14_subclass_umi_vs_neuronal_index.csv"))

subclass_vs_index_plot <- ggplot(subclass_vs_index,
                                 aes(x = reorder(Subclass, estimate), y = estimate)) +
  geom_hline(yintercept = 0, color = "steelblue") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high)) +
  geom_point(aes(size = mean_cells)) +
  labs(x = "Subclass", y = "Bulk neuronal index (SD)\nper SD of UMIs per nucleus",
       size = "Mean cells per donor:") +
  plot_theme +
  theme(legend.key.width = unit(0.8, "cm"))
ggsave(file.path(out_figs, "14_subclass_umi_vs_neuronal_index.svg"), subclass_vs_index_plot,
       width = 10, height = 6, device = svg)

contrib_vs_index <- umi_contrib %>%
  left_join(distinct(donor_cogdx, Donor, projid), by = "Donor") %>%
  inner_join(dlpfc_index, by = "projid") %>%
  group_by(Subclass) %>%
  group_modify(~ broom::tidy(lm(scale(neuronal_index) ~ scale(umi_contrib) + Age + Sex, data = .x),
                             conf.int = TRUE) %>%
                 filter(term == "scale(umi_contrib)") %>%
                 mutate(n_donors = nrow(.x))) %>%
  ungroup() %>%
  select(Subclass, estimate, conf_low = conf.low, conf_high = conf.high, p = p.value, n_donors) %>%
  left_join(mean_cells, by = "Subclass") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
print(arrange(contrib_vs_index, desc(estimate)), n = Inf)
write_csv(contrib_vs_index, file.path(out_data, "14_subclass_contrib_vs_neuronal_index.csv"))

contrib_vs_index_plot <- ggplot(contrib_vs_index,
                                aes(x = reorder(Subclass, estimate), y = estimate)) +
  geom_hline(yintercept = 0, color = "steelblue") +
  geom_linerange(aes(ymin = conf_low, ymax = conf_high)) +
  geom_point(aes(size = mean_cells)) +
  labs(x = "Subclass", y = "Bulk neuronal index (SD) per SD of\nsubclass UMIs / all nuclei",
       size = "Mean cells per donor:") +
  plot_theme +
  theme(legend.key.width = unit(0.8, "cm"))
ggsave(file.path(out_figs, "14_subclass_contrib_vs_neuronal_index.svg"), contrib_vs_index_plot,
       width = 10, height = 6, device = svg)