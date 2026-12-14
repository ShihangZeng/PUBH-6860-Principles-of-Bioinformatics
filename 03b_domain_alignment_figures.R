library(Biostrings)
library(ggplot2)
source("scripts/config.R")


chemical_groups <- list(
  Acidic = c("D", "E"), Aliphatic = c("A", "G", "V", "I", "L"),
  Amide = c("N", "Q"), Aromatic = c("F", "W", "Y"), Basic = c("H", "K", "R"),
  Hydroxyl = c("S", "T"), Proline = "P", Sulfur = c("C", "M"), Gap = "-"
)
residue_group <- setNames(
  rep(names(chemical_groups), lengths(chemical_groups)),
  unlist(chemical_groups, use.names = FALSE)
)
group_colors <- c(
  Acidic = "#F4A6A6", Aliphatic = "#C5D5E4", Amide = "#F9D49B",
  Aromatic = "#D7B5E8", Basic = "#A8C8F0", Hydroxyl = "#A8E0D0",
  Proline = "#F4B8D4", Sulfur = "#F3E58D", Gap = "white"
)


for (region in seq_len(nrow(domains))) {
  domain <- domains[region, ]
  rows <- list()

  for (method in methods) {
    alignment <- readAAStringSet(
      file.path(alignment_dir, paste0("BRCA1_", method, "_alignment.fasta"))
    )[species]
    matrix <- as.matrix(alignment)
    human_columns <- which(matrix["Human", ] != "-")

    # Include internal insertion columns between the human interval endpoints.
    columns <- human_columns[domain$Start]:human_columns[domain$End]
    residues <- matrix[, columns, drop = FALSE]

    plot_data <- expand.grid(Species = species, Column = seq_along(columns))
    plot_data$Residue <- as.vector(residues)
    plot_data$Method <- method
    plot_data$Property <- residue_group[plot_data$Residue]
    rows[[method]] <- plot_data
  }

  plot_data <- do.call(rbind, rows)
  plot_data$Property <- factor(plot_data$Property, levels = names(chemical_groups))
  plot_data$Species <- factor(plot_data$Species, levels = rev(species))
  plot_data$Method <- factor(plot_data$Method, levels = methods, labels = c("Clustal Omega", "MUSCLE"))

  alignment_plot <- ggplot(plot_data, aes(Column, Species)) +
    geom_tile(aes(fill = Property), color = "white", linewidth = 0.08) +
    geom_text(aes(label = Residue), size = if (domain$Region == "RING") 2.8 else 2.1) +
    facet_grid(Method ~ .) +
    scale_fill_manual(values = group_colors, drop = FALSE) +
    scale_x_continuous(
      expand = c(0, 0),
      breaks = seq(1, max(plot_data$Column), by = if (domain$Region == "RING") 5 else 10)
    ) +
    labs(
      x = "Alignment-local columns (mapped interval includes internal insertions)",
      y = NULL, fill = "Residue property",
      title = paste0(domain$Region, ": human residues ", domain$Start, "-", domain$End)
    ) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "bottom")

  save_figure(alignment_plot, paste0("Figure_S1_", domain$Region, "_alignment"), 12, 5.6)
}
