library(Biostrings)
library(ggplot2)
source("scripts/config.R")


column_rows <- list()
regional_rows <- list()

for (method in methods) {
  alignment <- readAAStringSet(
    file.path(alignment_dir, paste0("BRCA1_", method, "_alignment.fasta"))
  )[species]
  matrix <- as.matrix(alignment)

  non_gap_count <- colSums(matrix != "-")
  counts <- lapply(seq_len(ncol(matrix)), function(column) {
    residues <- matrix[, column]
    table(residues[residues != "-"])
  })

  # Majority fraction uses all ten species; entropy uses non-gap frequencies.
  majority <- vapply(counts, function(count) {
    if (length(count) == 0) return(0)
    max(count) / nrow(matrix)
  }, numeric(1))

  invariant <- apply(matrix, 2, function(column) {
    all(column != "-") && length(unique(column)) == 1
  })

  entropy <- vapply(seq_len(ncol(matrix)), function(column) {
    if (non_gap_count[column] < 8) return(NA_real_)
    frequencies <- counts[[column]] / non_gap_count[column]
    -sum(frequencies * log2(frequencies))
  }, numeric(1))

  # Map each human reference residue to its alignment column.
  human_columns <- which(matrix["Human", ] != "-")
  human_position <- rep(NA_integer_, ncol(matrix))
  human_position[human_columns] <- seq_along(human_columns)

  region_labels <- rep("Human_gap", ncol(matrix))
  region_labels[human_columns] <- "Remaining"

  for (region in seq_len(nrow(domains))) {
    columns <- human_columns[domains$Start[region]:domains$End[region]]
    region_labels[columns] <- domains$Region[region]
  }

  column_summary <- data.frame(
    Method = method,
    Alignment_column = seq_len(ncol(matrix)),
    Human_residue = human_position,
    Region = region_labels,
    Non_gap_species = non_gap_count,
    Gap_fraction = 1 - non_gap_count / nrow(matrix),
    Majority_fraction_all10 = majority,
    Invariant_all10 = invariant,
    Entropy_bits_non_gap_ge80 = entropy,
    Variable_non_gap = vapply(counts, length, integer(1)) > 1,
    Parsimony_informative_non_gap = vapply(counts, function(count) {
      sum(count >= 2) >= 2
    }, logical(1))
  )
  column_rows[[method]] <- column_summary

  for (region in c(domains$Region, "Remaining")) {
    positions <- column_summary[column_summary$Region == region, ]

    regional_rows[[paste(method, region)]] <- data.frame(
      Method = method, Region = region,
      Human_positions = nrow(positions),
      Entropy_eligible_positions = sum(!is.na(positions$Entropy_bits_non_gap_ge80)),
      Mean_entropy_bits = mean(positions$Entropy_bits_non_gap_ge80, na.rm = TRUE),
      Mean_majority_fraction_all10 = mean(positions$Majority_fraction_all10),
      Strict_invariant_positions = sum(positions$Invariant_all10),
      Strict_invariant_fraction = mean(positions$Invariant_all10),
      Mean_gap_fraction = mean(positions$Gap_fraction)
    )
  }
}

regional_summary <- do.call(rbind, regional_rows)
write_tsv(do.call(rbind, column_rows), "column_conservation.tsv")
write_tsv(regional_summary, "domain_conservation.tsv")


# Compare entropy and strict invariance using descriptive summaries.
plot_data <- rbind(
  data.frame(
    regional_summary[c("Method", "Region")],
    Metric = "Mean Shannon entropy (bits)",
    Value = regional_summary$Mean_entropy_bits
  ),
  data.frame(
    regional_summary[c("Method", "Region")],
    Metric = "Strictly invariant positions (%)",
    Value = 100 * regional_summary$Strict_invariant_fraction
  )
)

plot_data$Region <- factor(plot_data$Region, levels = c(domains$Region, "Remaining"))
plot_data$Method <- factor(plot_data$Method, levels = methods, labels = c("Clustal Omega", "MUSCLE"))
plot_data$Label <- ifelse(
  plot_data$Metric == "Mean Shannon entropy (bits)",
  sprintf("%.3f", plot_data$Value), sprintf("%.1f", plot_data$Value)
)

regional_plot <- ggplot(plot_data, aes(Region, Value, fill = Method)) +
  geom_col(position = position_dodge(0.95), width = 0.8) +
  geom_text(aes(label = Label), position = position_dodge(0.95), vjust = -0.4, size = 3.7) +
  facet_wrap(~Metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("#0072B2", "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = NULL, fill = NULL, title = "Regional conservation of mammalian BRCA1") +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

save_figure(regional_plot, "Figure_1_regional_conservation", 8.5, 4.6)
