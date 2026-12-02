args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 14) stop("Expected 14 arguments")
sample_file <- args[1]
metadata_file <- args[2]
quast_dir <- args[3]
checkm_dir <- args[4]
busco_dir <- args[5]
dataset <- args[6]
multiplier <- as.numeric(args[7])
min_completeness <- as.numeric(args[8])
max_contamination <- as.numeric(args[9])
outputs <- args[10:14]

if (!is.finite(multiplier) || multiplier < 0 ||
    !is.finite(min_completeness) || min_completeness < 0 || min_completeness > 100 ||
    !is.finite(max_contamination) || max_contamination < 0) {
  stop("MAD multiplier and CheckM2 contamination cutoff must be non-negative; completeness must be between 0 and 100")
}

samples <- trimws(readLines(sample_file, warn = FALSE))
samples <- samples[nzchar(samples) & !startsWith(samples, "#")]
if (!length(samples) || anyDuplicated(samples)) stop("Sample IDs must be non-empty and unique")

metadata <- read.delim(metadata_file, check.names = FALSE, colClasses = "character",
                       quote = "", comment.char = "")
if (!all(c("id", "Data_type") %in% names(metadata))) {
  stop("Metadata must contain id and Data_type columns")
}
if (anyNA(metadata$id) || any(!nzchar(trimws(metadata$id))) || anyDuplicated(metadata$id)) {
  stop("Metadata IDs must be non-empty and unique")
}
idx <- match(samples, metadata$id)
if (anyNA(idx)) stop("Missing metadata for: ", paste(samples[is.na(idx)], collapse = ", "))
types <- metadata$Data_type[idx]
if (anyNA(types) || any(!nzchar(trimws(types)))) stop("Data_type must be provided for every sample")
if (!any(types != "MAG")) stop("At least one non-MAG sample is required for QUAST thresholds")

quast_columns <- c(
  "contigs" = "# contigs",
  "Total length" = "Total length",
  "GC" = "GC (%)",
  "predicted genes unique complete" = "# predicted genes (unique)",
  "predicted genes 0 bp complete" = "# predicted genes (>= 0 bp)",
  "predicted genes 0 bp partial" = "# predicted genes (>= 0 bp)"
)
quast_metrics <- names(quast_columns)
busco_metrics <- paste0("BUSCO_", c("Complete", "Duplicated", "Fragmented", "Missing"))
checkm_metrics <- c("CheckM2_Completeness", "CheckM2_Contamination")
metrics <- c(quast_metrics, checkm_metrics, busco_metrics)

read_report <- function(path) {
  report <- read.delim(path, check.names = FALSE, colClasses = "character",
                       quote = "", comment.char = "")
  if (nrow(report) != 1L) stop("Expected one row in ", path)
  report
}

numeric_value <- function(value, label) {
  result <- suppressWarnings(as.numeric(value))
  if (length(result) != 1L || !is.finite(result)) stop("Invalid ", label, ": ", value)
  result
}

read_sample <- function(sample) {
  quast_path <- file.path(quast_dir, paste0(sample, ".quast.transposed_report.tsv"))
  quast <- read_report(quast_path)
  missing <- setdiff(unique(quast_columns), names(quast))
  if (length(missing)) stop("Missing QUAST columns in ", quast_path, ": ", paste(missing, collapse = ", "))
  values <- setNames(numeric(length(metrics)), metrics)
  for (metric in quast_metrics) {
    value <- quast[[quast_columns[[metric]]]]
    if (startsWith(metric, "predicted genes")) {
      parsed <- regmatches(value, regexec("^\\s*([0-9]+)(?:\\s*\\+\\s*([0-9]+)\\s*part)?\\s*$", value, perl = TRUE))[[1]]
      if (!length(parsed)) stop("Invalid predicted gene value in ", quast_path, ": ", value)
      value <- if (endsWith(metric, "partial")) {
        if (length(parsed) >= 3 && nzchar(parsed[3])) parsed[3] else "0"
      } else parsed[2]
    }
    values[metric] <- numeric_value(value, paste(metric, "in", quast_path))
  }
  checkm_path <- file.path(checkm_dir, sample, "quality_report.tsv")
  checkm <- read_report(checkm_path)
  if (!all(c("Name", "Completeness", "Contamination") %in% names(checkm))) {
    stop("Missing CheckM2 columns in ", checkm_path)
  }
  if (is.na(checkm$Name) || checkm$Name != sample) stop("CheckM2 Name does not match ", sample, " in ", checkm_path)
  for (field in c("Completeness", "Contamination")) {
    value <- numeric_value(checkm[[field]], paste(field, "in", checkm_path))
    if (value < 0 || (field == "Completeness" && value > 100)) {
      stop("Invalid CheckM2 percentage in ", checkm_path)
    }
    values[paste0("CheckM2_", field)] <- value
  }
  busco_path <- file.path(busco_dir, paste0(sample, "_busco_full_table.tsv"))
  lines <- readLines(busco_path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines)) & !startsWith(trimws(lines), "#")]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  if (!length(fields) || any(lengths(fields) < 2)) stop("Invalid BUSCO full table: ", busco_path)
  statuses <- vapply(fields, `[[`, character(1), 2)
  expected <- sub("^BUSCO_", "", busco_metrics)
  if (any(!statuses %in% expected)) stop("Unknown BUSCO status in ", busco_path)
  values[busco_metrics] <- tabulate(match(statuses, expected), nbins = length(expected))
  values
}

values <- t(vapply(samples, read_sample, setNames(numeric(length(metrics)), metrics)))
reference <- types != "MAG"
medians <- apply(values[reference, quast_metrics, drop = FALSE], 2, median)
mads <- apply(values[reference, quast_metrics, drop = FALSE], 2, mad)
lower <- medians - multiplier * mads
upper <- medians + multiplier * mads
lower["contigs"] <- 0

thresholds <- data.frame(
  metric = c(quast_metrics, checkm_metrics),
  median = c(medians, NA, NA),
  mad = c(mads, NA, NA),
  lower_threshold = c(lower, min_completeness, NA),
  upper_threshold = c(upper, NA, max_contamination),
  row.names = NULL, check.names = FALSE
)
outliers <- sweep(values[, quast_metrics, drop = FALSE], 2, lower, "<") |
            sweep(values[, quast_metrics, drop = FALSE], 2, upper, ">")
outliers <- cbind(outliers,
  CheckM2_Completeness = values[, "CheckM2_Completeness"] < min_completeness,
  CheckM2_Contamination = values[, "CheckM2_Contamination"] > max_contamination
)
flags <- apply(outliers, 1, function(x) {
  if (any(x)) paste(sort(colnames(outliers)[x]), collapse = "; ") else "PASS"
})
summary <- data.frame(Assembly = samples, Data_type = types, values,
                      assembly_flags = flags, check.names = FALSE)
for (path in outputs) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
write.table(summary, outputs[1], sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write.table(thresholds, outputs[2], sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
writeLines(samples[flags == "PASS"], outputs[3])
writeLines(samples[flags == "PASS" & types != "MAG"], outputs[4])

library(ggplot2)
plot_data <- do.call(rbind, lapply(metrics, function(metric) {
  data.frame(Assembly = samples, Data_type = ifelse(types == "MAG", "MAG", "Isolate"),
             metric = metric, value = values[, metric],
             status = ifelse(flags == "PASS", "PASS", "FAIL"))
}))
plot_data$metric <- factor(plot_data$metric, levels = metrics)
plot_data <- do.call(rbind, lapply(split(plot_data, plot_data$metric), function(data) {
  data <- data[order(data$value, decreasing = TRUE), ]
  data$rank <- seq_len(nrow(data))
  data
}))
lines <- rbind(
  data.frame(metric = thresholds$metric, threshold = thresholds$lower_threshold),
  data.frame(metric = thresholds$metric, threshold = thresholds$upper_threshold)
)
lines <- lines[is.finite(lines$threshold), ]
lines$metric <- factor(lines$metric, levels = metrics)
plot <- ggplot(plot_data, aes(x = rank, y = value)) +
  geom_hline(data = lines, aes(yintercept = threshold), inherit.aes = FALSE,
             colour = "#660b0b", linewidth = 0.3) +
  geom_point(aes(colour = Data_type, shape = status), size = 1.8) +
  scale_colour_manual(values = c(Isolate = "#4E79A7", MAG = "#E15759")) +
  scale_shape_manual(values = c(PASS = 16, FAIL = 1)) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  labs(title = "Assembly QC per sample", subtitle = dataset,
       x = "Samples ranked high to low", y = "Metric value",
       caption = "BUSCO counts are shown for context and do not affect filtering.") +
  theme_bw() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(outputs[5], plot, width = 12, height = 13)
