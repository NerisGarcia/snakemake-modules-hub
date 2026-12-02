# =============================================================================
# Genomic Description of the Isolate Sequences and Genomes
# PLOTTING SCRIPT
# =============================================================================

# Libraries -------------------------------------------------------------------
library(dplyr)
library(tidyverse)
library(stringr)
library(tidyr)
library(ggplot2)
library(scales)
library(patchwork)
library(gghalves)

# personal libraries
library(Itools)
library(customR)


# ── Paths ──────────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)

dataset_name <- "Lcrispatus.v2"
#dataset_name <-  args[1]

dataset_output_dir <- paste0("data/1_datasets", "/", dataset_name, "/")
#dataset_output_dir <- args[2]

figures_output_dir <-  paste0("figures/1_dataset_description", "/", dataset_name)
#figures_output_dir <- args[3]

#figure_log <- args[4]


# Load intermediate data from filtering script --------------------------------
load(paste0(dataset_output_dir, "/", dataset_name, "_qc_filtered_data.RData"))


# ———— Assembly Plots ——————————————————————————————————————————————
# Prepare assembly data (ALL FILTERS from qc.metadata.final, exclude reference samples)

assembly_plot_data <-
  all_outlier_stats %>%
  filter(metric != "BUSCO_Complete") %>%
  group_by(Assembly) %>%
  summarise(
    assembly_flags = str_c(sort(unique(metric)), collapse = "; "),
    .groups = "drop"
  ) %>%
  right_join(joined_stats_flags, by = "Assembly") %>%
  select(Assembly, all_of(assembly_metrics), assembly_flags) %>%
  mutate(has_flag = ifelse(is.na(assembly_flags), "PASS", "OUTLIER")) %>%
  pivot_longer(
    cols = all_of(assembly_metrics),
    names_to = "metric",
    values_to = "value"
  ) %>%
  filter(!is.na(value)) %>%
  mutate(is_outlier = ifelse(is.na(assembly_flags), FALSE, TRUE))
  

assembly_plot_data %>% 
  left_join(select(manifest, Assembly = id, Data_type), by = "Assembly") %>%
  count(has_flag, Data_type)  %>% 
  pivot_wider(names_from = has_flag, values_from = n, values_fill = 0)

flag_levels <- sort(unique(assembly_plot_data$assembly_flags))
non_pass_flags <- setdiff(flag_levels, "PASS")
non_pass_colors <- if (length(non_pass_flags) > 0) {
  setNames(grDevices::hcl.colors(length(non_pass_flags), palette = "Dark 3"), non_pass_flags)
} else {
  character(0)
}

flag_color_key <- c("PASS" = "lightgrey", non_pass_colors)


assembly_type_colors <- c("Isolate" = "#4E79A7", "MAG" = "#E15759")
assembly_type_outlines <- c("Isolate" = "#1f4e79", "MAG" = "#d81b60")

quast_rank_data <-
  assembly_plot_data %>%
  left_join(select(manifest, Assembly = id, Data_type), by = "Assembly") %>%
  mutate(Type = factor(ifelse(Data_type == "MAG", "MAG", "Isolate"), levels = c("Isolate", "MAG"))) %>%
  group_by(metric) %>%
  arrange(desc(value), .by_group = TRUE) %>%
  mutate(sample_order = row_number()) %>%
  ungroup()


quast_box_data <- quast_rank_data %>%
  group_by(metric) %>%
  mutate(box_x = max(sample_order, na.rm = TRUE) * 0.5) %>%
  ungroup()

# Create assembly plots
# Ranked QUAST metrics (ordered high to low, colored and shaped by FILTER - no faceting)


# Threshold lines for each metric facet
threshold_lines <- metric_filtering_stats_out %>%
  filter(metric %in% assembly_metrics) %>%
  pivot_longer(
    cols = c(lower_threshold, upper_threshold),
    names_to = "threshold_type",
    values_to = "threshold"
  ) %>%
  mutate(
    threshold_type = recode(
      threshold_type,
      lower_threshold = "Lower threshold",
      upper_threshold = "Upper threshold"
    )
  )


p_quast_ranked <-
  ggplot(quast_rank_data, aes(x = sample_order, y = value)) +
  geom_violin(fill = "#A4DDEF", alpha = 0.5) +
  geom_hline(
    data = threshold_lines,
    aes(yintercept = threshold),
    inherit.aes = FALSE,
    colour = "#660b0b",
    linewidth = 0.2
  ) +
  geom_point(
    data = dplyr::filter(quast_rank_data, has_flag == "PASS"),
    aes(colour = Type, shape = has_flag), size = 1
  ) +
  geom_point(
    data = dplyr::filter(quast_rank_data, has_flag != "PASS"),
    aes(colour = Type, fill = Type, shape = has_flag), size = 2
  ) +
  scale_shape_manual(values = c("PASS" = 21, "OUTLIER" = 1)) +
  scale_color_manual(values = assembly_type_outlines) +
  scale_fill_manual(values = assembly_type_colors, guide = "none") +
  facet_wrap(~factor(metric, levels = assembly_metrics), scales = "free_y", ncol = 3) +
  labs(
    title = "Assembly QC per Sample",
    x = "Samples ordered high to low",
    y = "Metric value",
    caption = paste0("Dataset: ", dataset_name)  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none"
  )


print(p_quast_ranked)
 

saveplot(p_quast_ranked, file.path(figures_output_dir, paste0(dataset_name, "_qc_assembly.violin_plot")), 
  layout = "custom", height_cm = 15, width_cm = 12, mode = "editing", tag = "filtered")



# Isolate vs MAG half-violin plot ---------------------------------------------

assembly_type_data <- assembly_plot_data %>%
  left_join(select(manifest, Assembly = id, Data_type), by = "Assembly") %>%
  mutate(Type = factor(ifelse(Data_type == "MAG", "MAG", "Isolate"), levels = c("Isolate", "MAG")))

p_assembly_type <-
  ggplot(assembly_type_data, aes(x = "", y = value, fill = Type)) +
  geom_half_violin(
    data = dplyr::filter(assembly_type_data, Type == "Isolate"),
    side = "l", alpha = 0.5, aes(color = Type)
  ) +
  geom_half_violin(
    data = dplyr::filter(assembly_type_data, Type == "MAG"),
    side = "r", alpha = 0.5, aes(color = Type)
  ) +
  geom_boxplot(
    aes(color = Type),
    width = 0.15, outlier.shape = NA, alpha = 0.3,
    position = position_dodge(width = 0.15)
  ) +
  scale_fill_manual(values = assembly_type_colors) +
  scale_color_manual(values = assembly_type_outlines) +
  facet_wrap(~factor(metric, levels = assembly_metrics), scales = "free_y", ncol = 3) +
  labs(
    title = "Assembly QC: isolates vs MAGs",
    x = NULL, y = "Metric value",
    caption = paste0("Dataset: ", dataset_name)
  ) 

print(p_assembly_type)

saveplot(p_assembly_type, file.path(figures_output_dir, paste0(dataset_name, "_qc_assembly.isolate_vs_MAG_half_violin")),
  layout = "custom", height_cm = 15, width_cm = 18, mode = "editing", tag = "filtered")


# LOG ————————————————————————————————————————————————————————————————————
# write log
#filelog <- file(figure_log)
#writeLines(paste("Figure done in", Sys.Date(), ":", figure_log), filelog)
#close(filelog)
