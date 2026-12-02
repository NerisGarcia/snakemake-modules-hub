# =============================================================================
# Genomic Description of the Isolate Sequences and Genomes
# FILTERING AND ANALYSIS SCRIPT
# =============================================================================

# Libraries -------------------------------------------------------------------
library(dplyr)
library(tidyverse)
library(stringr)
library(tidyr)
library(readODS)

# personal libraries
library(Itools)
library(customR)

write_ods_file <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write_ods(x, path)
}


# ── Paths ──────────────────────────────────────────────────────────────

args <- commandArgs(trailingOnly = TRUE)

# ——————————————————————————————————————————————————————————————————————---------
# SECTION 5: ASSEMBLY ANALYSIS
# ——————————————————————————————————————————————————————————————————————---------

# Read sample list
dataset_name <- "Lcrispatus.v2"
#dataset_name <-  args[1]

manifest =  "data/1_datasets/Lcrispatus.v2/Lcrispatus.v2.tsv"
#sample_list <- args[2]

qc_input_dir <-  "data/0_input_data/3_QC"
#qc_input_dir <- args[3]

dataset_output_dir <- paste0("data/1_datasets", "/", dataset_name, "/")
#dataset_output_dir <- args[4]

#figures_output_dir <-  paste0("figures/1_dataset_description", "/", dataset_name)
#figures_output_dir <- args[5]

#figure_log <- args[6]


manifest <- read.table(manifest, header = TRUE, sep = "\t")  

sample_ids <- manifest$id

samples_mags <-
manifest %>%
  filter(Data_type == "MAG") %>%
  pull(id)

# read assmebly summary reports

assembly_report_files <- 
list.files(dirname(qc_input_dir), 
pattern = "assembly_pipeline_summary.tsv", 
full.names = TRUE, 
  recursive = FALSE)


# In this case, sampleid is the first column of each assembly:summary.tsv
assembly_report.temp <-
tibble(file = assembly_report_files) %>%
  mutate(data = map(file, ~ read.csv(.x, sep = "\t", header = TRUE))) %>%
  unnest(data) %>%
  select(-file)   %>% 
  filter(sample %in% sample_ids)


assembly_report.temp  %>%  head

sample_ids_in_assembly <-
assembly_report.temp %>% pull(sample)


missing_assembly_samples <- sample_ids[!sample_ids %in% sample_ids_in_assembly]

missing_assembly_samples

# id missing samples, stop
if(length(missing_assembly_samples) > 0) {
  stop("Missing assembly reports for samples: ", paste(missing_assembly_samples, collapse = ", "))
}

# Keep only samples whose assembly reports do not contain FAIL.
assembly_report <- assembly_report.temp %>%
  filter(if_all(everything(), ~ is.na(.x) | .x != "FAIL"))

sample_ids <- assembly_report %>% pull(sample)


# read quast

quast_report_files <- 
list.files(paste0(qc_input_dir, "/QUAST"), 
pattern = "quast.transposed_report.tsv", 
full.names = TRUE, 
  recursive = TRUE)




# keep only report files whose sample name (filename prefix) is exactly in sample_ids
keep_samples <- function(files, suffix_regex) {
  files[str_remove(basename(files), suffix_regex) %in% sample_ids]
}


quast_report_files <- keep_samples(quast_report_files, "\\.quast\\.transposed_report\\.tsv$")

# exportnames of samples that do not have quast report files
missing_quast_samples <- sample_ids[!sample_ids %in% str_remove(basename(quast_report_files), ".quast.transposed_report.tsv")]

missing_quast_samples

quast_report_files %>% length()

quast_stats <- 
tibble(file = quast_report_files) %>%
  mutate(data = map(file, ~ read.csv(.x, sep = "\t", header = TRUE))) %>%
  unnest(data) %>%
  select(-file) %>%
  rename_with(~ str_squish(str_replace_all(str_remove(.x, "^X"), "\\.+", " "))) %>%
  mutate(
    across(
      starts_with("predicted genes"),
      list(
        complete = ~ as.numeric(str_extract(.x, "^\\s*\\d+")),
        partial  = ~ as.numeric(str_match(.x, "\\+\\s*(\\d+)\\s*part")[, 2])
      ),
      .names = "{.col} {.fn}"
    )
  ) %>%
  select(!starts_with("predicted genes") | ends_with("complete") | ends_with("partial")) %>%
  mutate(across(-Assembly, ~ (as.numeric(.x))))

# Busco results
busco_summary_files <-
list.files(paste0(qc_input_dir, "/BUSCO"),
pattern = "_busco_full_table.tsv",
full.names = TRUE,
  recursive = TRUE)

busco_summary_files <- keep_samples(busco_summary_files, "_busco_full_table\\.tsv$")

busco_summary_files  %>%  length()

busco_missing_samples <- sample_ids[!sample_ids %in% str_remove(basename(busco_summary_files), "_busco_full_table.tsv")]

busco_missing_samples

# CheckM2 reports (if present), restricted to samples in sample_ids
checkm_report_files <-
list.files(paste0(qc_input_dir, "/CHECKM"),
pattern = "checkm2?.*\\.tsv$",
full.names = TRUE,
  recursive = TRUE)
checkm_report_files <- keep_samples(checkm_report_files, "[._]checkm2?.*\\.tsv$")

 checkm_report_files %>%   length()

busco_stats <-
tibble(file = busco_summary_files) %>%
  mutate(data = map(file, ~ read.csv(.x, sep = "\t", header = TRUE, skip=2))) %>%
  unnest(data) %>%
  mutate(Assembly = str_remove(basename(file), "_busco_full_table.tsv")) %>%
  select(-file)   %>% 
  select(Assembly, everything())   %>% 
  group_by(Assembly) %>%  
  count(Status)

busco_stats_wide <-
busco_stats %>%
  pivot_wider(names_from = Status, values_from = n, values_fill = 0, names_prefix = "BUSCO_") 

joined_stats <-
left_join(quast_stats, busco_stats_wide, by = "Assembly")

# Metrics used for assembly QC filtering and plots
assembly_metrics <- c(
  "contigs",
  "Total length",
  "GC",
  "predicted genes unique complete",
  "predicted genes 0 bp complete",
  "predicted genes 0 bp partial", 
  "BUSCO_Complete", 
  "BUSCO_Fragmented", 
  "BUSCO_Missing"
)

# Estimate cutoffs from isolate genomes; apply them to all assemblies below.
metric_filtering_stats <- 
joined_stats %>%
filter(!Assembly %in% samples_mags) %>%
  select(Assembly, all_of(assembly_metrics)) %>%
  pivot_longer(cols = -Assembly, names_to = "metric", values_to = "value") %>%
  filter(metric %in% assembly_metrics) %>%
  filter(!is.na(value)) %>%
  group_by(metric) %>%
  mutate(
    median_v = median(value, na.rm = TRUE),
    mad_v = mad(value, na.rm = TRUE),
    lower_threshold = median_v - (3.5 * mad_v),
    upper_threshold = median_v + (3.5 * mad_v),
  ) %>%
  mutate(lower_threshold = case_when(
    str_starts(metric, regex("contigs", ignore_case = TRUE)) ~ 0, 
    metric == "BUSCO_Fragmented" ~ 0,
    metric == "BUSCO_Missing" ~ 0,
    metric == "BUSCO_Duplicated" ~ 0,
    str_starts(metric, regex("partial", ignore_case = TRUE)) ~ 0, 
    metric == "BUSCO_Complete" ~ median_v - (10 * mad_v),
    TRUE ~ lower_threshold
  ),
    upper_threshold = case_when(
      metric %in% c("BUSCO_Fragmented", "BUSCO_Missing") ~ 15,
      metric == "Largest contig" ~ Inf,      
      TRUE ~ upper_threshold
    )) 

metric_filtering_stats_out <- 
metric_filtering_stats  %>% 
select(metric, median_v, mad_v, lower_threshold, upper_threshold)  %>% 
distinct()  

write_ods_file(metric_filtering_stats_out, paste0(dataset_output_dir, "/", dataset_name, "_assembly_qc_filtering_thresholds.ods"))


all_metric_stats <-
  joined_stats %>%
  select(Assembly, all_of(assembly_metrics)) %>%
  pivot_longer(cols = -Assembly, names_to = "metric", values_to = "value") %>%
  filter(!is.na(value)) %>%
  left_join(metric_filtering_stats_out, by = "metric")

all_outlier_stats <-
  all_metric_stats %>%
  mutate(is_outlier = case_when(
    metric == "BUSCO_Complete" ~ value < lower_threshold,
    metric %in% c("BUSCO_Fragmented", "BUSCO_Missing") ~ value > upper_threshold,
    str_starts(metric, "BUSCO_") ~ FALSE,
    TRUE ~ value < lower_threshold | value > upper_threshold
  )) %>%
  filter(is_outlier)

joined_flags <-
  all_outlier_stats %>%
  group_by(Assembly) %>%
  summarise(
    assembly_flags = str_c(sort(unique(metric)), collapse = "; "),
    .groups = "drop"
  )


joined_stats_flags <- left_join(joined_stats, joined_flags, by = "Assembly")  %>%  ungroup()  %>%  distinct() %>%
  mutate(assembly_flags = replace_na(assembly_flags, "PASS"))

write_ods_file(joined_stats_flags, paste0(dataset_output_dir, "/", dataset_name, "_assembly_qc_summary.ods"))


joined_stats_flags  %>% 
filter(assembly_flags == "PASS")  %>% 
select(Assembly)  %>% 
write.table(., paste0(dataset_output_dir, "/", dataset_name, ".qc_passed.accessions.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)


joined_stats_flags  %>% 
left_join(select(manifest, Assembly = id, Data_type), by = "Assembly") %>%
filter(assembly_flags == "PASS" & Data_type != "MAG")  %>% 
select(Assembly)  %>% 
write.table(., paste0(dataset_output_dir, "/", dataset_name, ".qc_passed.noMAGs.accessions.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)

# Save intermediate data for plotting script
save(
  joined_stats_flags, 
  all_outlier_stats, 
  metric_filtering_stats_out, 
  assembly_metrics, 
  manifest, 
  dataset_name,
  file = paste0(dataset_output_dir, "/", dataset_name, "_qc_filtered_data.RData")
)
