library(ape)
library(phangorn)
library(ggplot2)
source("scripts/config.R")


datasets <- c(methods, paste0(methods, "_filtered"))
selected_models <- read.delim(file.path(table_dir, "selected_models.tsv"))
trees <- list()
ML_rows <- list()

report_number <- function(report, pattern, field) {
  line <- grep(pattern, readLines(report), value = TRUE)
  as.numeric(strsplit(trimws(line), " +")[[1]][field])
}

for (dataset in datasets) {
  tree <- read.tree(file.path(phylogeny_dir, dataset, "model.treefile"))
  bootstrap_trees <- read.tree(
    file.path(tree_dir, paste0(dataset, "_ML_bootstrap_1000.trees"))
  )
  stopifnot(length(bootstrap_trees) == bootstrap_replicates)

  # Map replicate split frequencies onto the original-data ML tree.
  support <- prop.clades(tree, bootstrap_trees, rooted = FALSE)
  support[is.na(support)] <- 0
  tree$node.label <- as.character(round(100 * support / length(bootstrap_trees), 1))

  tree_name <- paste0(dataset, "_ML")
  trees[[tree_name]] <- tree
  write.tree(tree, file.path(tree_dir, paste0(tree_name, "_supported.treefile")))

  report <- file.path(phylogeny_dir, dataset, "model.iqtree")
  fitted <- selected_models[selected_models$Dataset == dataset, ]

  ML_rows[[dataset]] <- data.frame(
    Dataset = dataset, Model = fitted$BIC_model,
    Log_likelihood = report_number(report, "^Log-likelihood of the tree:", 5),
    BIC = report_number(report, "^Bayesian information criterion", 6),
    Gamma_shape = fitted$Gamma_shape,
    Bootstrap_replicates = length(bootstrap_trees)
  )
}

for (method in methods) {
  trees[[paste0(method, "_NJ")]] <- read.tree(
    file.path(tree_dir, paste0(method, "_NJ_supported.treefile"))
  )
}

principal_names <- c("ClustalOmega_NJ", "ClustalOmega_ML", "MUSCLE_NJ", "MUSCLE_ML")
filtered_names <- paste0(methods, "_filtered_ML")
trees <- trees[c(principal_names, filtered_names)]
class(trees) <- "multiPhylo"


# Identify unrooted splits by their taxa, so labels remain correct after rerooting.
descendant_tips <- function(tree, node) {
  if (node <= Ntip(tree)) return(tree$tip.label[node])

  children <- tree$edge[tree$edge[, 1] == node, 2]
  unlist(lapply(children, function(child) descendant_tips(tree, child)), use.names = FALSE)
}

split_key <- function(side) {
  side <- sort(side)
  other_side <- sort(setdiff(species, side))
  side_text <- paste(side, collapse = "|")
  other_text <- paste(other_side, collapse = "|")

  if (length(side) < length(other_side)) return(side_text)
  if (length(side) > length(other_side)) return(other_text)
  sort(c(side_text, other_text))[1]
}

extract_splits <- function(tree, tree_name) {
  rows <- list()

  for (edge in seq_len(nrow(tree$edge))) {
    node <- tree$edge[edge, 2]
    if (node <= Ntip(tree)) next

    side <- descendant_tips(tree, node)
    if (min(length(side), Ntip(tree) - length(side)) < 2) next

    placental_side <- if ("Opossum" %in% side) setdiff(species, side) else side

    rows[[as.character(node)]] <- data.frame(
      Tree = tree_name, Split = split_key(side),
      Placental_side = paste(sort(placental_side), collapse = " + "),
      Support = as.numeric(tree$node.label[node - Ntip(tree)]),
      Branch_length = tree$edge.length[edge]
    )
  }

  do.call(rbind, rows)
}

split_table <- do.call(rbind, lapply(names(trees), function(name) {
  extract_splits(trees[[name]], name)
}))
write_tsv(split_table, "branch_support_all_trees.tsv")
write_tsv(do.call(rbind, ML_rows), "ML_run_summary.tsv")


# Compare topology without a root or bootstrap weighting.
RF_normalized <- as.matrix(RF.dist(
  trees, normalize = TRUE, rooted = FALSE, check.labels = TRUE
))
RF_raw <- as.matrix(RF.dist(
  trees, normalize = FALSE, rooted = FALSE, check.labels = TRUE
))

dimnames(RF_normalized) <- list(names(trees), names(trees))
dimnames(RF_raw) <- list(names(trees), names(trees))

write.table(
  RF_normalized, file.path(table_dir, "RF_normalized_all_trees.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)
write.table(
  RF_raw, file.path(table_dir, "RF_raw_all_trees.tsv"),
  sep = "\t", quote = FALSE, col.names = NA
)

RF_long <- expand.grid(Tree1 = names(trees), Tree2 = names(trees), stringsAsFactors = FALSE)
RF_long$RF_raw <- as.vector(RF_raw)
RF_long$RF_normalized <- as.vector(RF_normalized)
write_tsv(RF_long, "RF_comparisons.tsv")


groups <- list(
  Human_Chimpanzee = c("Human", "Chimpanzee"),
  Mouse_Rat = c("Mouse", "Rat"),
  Dog_Cat = c("Dog", "Cat"),
  Primates = c("Human", "Chimpanzee", "Macaque"),
  Mouse_Rat_Rabbit = c("Mouse", "Rat", "Rabbit"),
  Dog_Cat_Cow = c("Dog", "Cat", "Cow"),
  Primates_plus_Mouse_Rat_Rabbit = c("Human", "Chimpanzee", "Macaque", "Mouse", "Rat", "Rabbit")
)
group_rows <- list()

for (group_name in names(groups)) {
  for (tree_name in names(trees)) {
    matching <- split_table[
      split_table$Tree == tree_name & split_table$Split == split_key(groups[[group_name]]), ]

    group_rows[[paste(group_name, tree_name)]] <- data.frame(
      Group = group_name, Tree = tree_name, Present = nrow(matching) > 0,
      Support = if (nrow(matching) > 0) matching$Support[1] else NA_real_
    )
  }
}

group_table <- do.call(rbind, group_rows)
group_wide <- reshape(
  group_table[, c("Group", "Tree", "Support")],
  idvar = "Group", timevar = "Tree", direction = "wide"
)
names(group_wide) <- sub("^Support\\.", "", names(group_wide))

write_tsv(group_table, "group_support_comparison.tsv")
write_tsv(group_wide, "group_support_wide.tsv")


filter_summary <- read.delim(file.path(table_dir, "gap_filter_summary.tsv"))
sensitivity_rows <- list()
change_rows <- list()

for (method in methods) {
  original_name <- paste0(method, "_ML")
  filtered_name <- paste0(method, "_filtered_ML")

  original <- split_table[split_table$Tree == original_name, c("Split", "Support")]
  filtered <- split_table[split_table$Tree == filtered_name, c("Split", "Support")]
  changes <- merge(
    original, filtered, by = "Split", all = TRUE,
    suffixes = c("_original", "_filtered")
  )
  changes$Dataset <- method
  changes$Support_change <- changes$Support_filtered - changes$Support_original
  change_rows[[method]] <- changes

  sensitivity_rows[[method]] <- data.frame(
    Dataset = method,
    Retained_columns = filter_summary$Retained_columns[filter_summary$Method == method],
    RF_raw = RF_raw[original_name, filtered_name],
    RF_normalized = RF_normalized[original_name, filtered_name],
    Shared_splits = sum(!is.na(changes$Support_original) & !is.na(changes$Support_filtered)),
    Maximum_absolute_support_change = max(abs(changes$Support_change), na.rm = TRUE)
  )
}

write_tsv(do.call(rbind, sensitivity_rows), "gap_sensitivity_summary.tsv")
write_tsv(do.call(rbind, change_rows), "gap_sensitivity_branch_support.tsv")


root_for_display <- function(tree) {
  original_splits <- extract_splits(tree, "original")
  rooted <- root(tree, outgroup = "Opossum", resolve.root = TRUE)
  rooted <- ladderize(rooted, right = FALSE)
  rooted$node.label <- rep("", rooted$Nnode)

  for (node in seq.int(Ntip(rooted) + 1, Ntip(rooted) + rooted$Nnode)) {
    side <- descendant_tips(rooted, node)
    if (min(length(side), Ntip(rooted) - length(side)) < 2) next

    support <- original_splits$Support[match(split_key(side), original_splits$Split)]
    rooted$node.label[node - Ntip(rooted)] <- format(
      support, trim = TRUE, nsmall = if (support %% 1) 1 else 0
    )
  }

  rooted
}

for (tree_name in names(trees)) {
  write.tree(
    root_for_display(trees[[tree_name]]),
    file.path(tree_dir, paste0(tree_name, "_rooted_display.treefile"))
  )
}

plot_tree_panels <- function(tree_names, filename, width, height, rows, columns) {
  draw <- function() {
    par(mfrow = c(rows, columns), mar = c(2, 1, 3, 1), oma = c(1, 0, 0, 0))

    for (panel in seq_along(tree_names)) {
      tree_name <- tree_names[panel]
      tree <- root_for_display(trees[[tree_name]])
      title_text <- gsub("ClustalOmega", "Clustal Omega", gsub("_", " ", tree_name))

      plot(
        tree, cex = 1, font = 1, edge.width = 1.3, label.offset = 0.015,
        x.lim = c(0, 1.55), y.lim = c(0, 11), show.node.label = FALSE
      )
      title(paste0(LETTERS[panel], "  ", title_text), cex.main = 1)

      # White backgrounds keep branch lines from crossing support labels.
      labeled_nodes <- which(nzchar(tree$node.label)) + Ntip(tree)
      layout <- get("last_plot.phylo", envir = getFromNamespace(".PlotPhyloEnv", "ape"))
      labels <- tree$node.label[labeled_nodes - Ntip(tree)]
      x <- layout$xx[labeled_nodes] - 0.004
      y <- layout$yy[labeled_nodes] + 0.07

      rect(
        x - strwidth(labels, cex = 0.8) - 0.002, y - 0.02,
        x + 0.002, y + strheight(labels, cex = 0.8) + 0.02,
        col = "white", border = NA, xpd = NA
      )
      text(x, y, labels, adj = c(1, 0), cex = 0.8, xpd = NA)
      add.scale.bar(x = 0, y = 0.5, length = 0.2, cex = 0.85)
    }

    mtext(
      "Branch labels: conventional bootstrap support (%), 1000 replicates",
      outer = TRUE, side = 1, line = 0, cex = 0.8
    )
  }

  pdf(file.path(figure_dir, paste0(filename, ".pdf")), width = width, height = height)
  draw()
  dev.off()

  png(
    file.path(figure_dir, paste0(filename, ".png")),
    width = width, height = height, units = "in", res = 300
  )
  draw()
  dev.off()
}

plot_tree_panels(principal_names, "Figure_2_four_phylogenetic_trees", 8, 7, 2, 2)
plot_tree_panels(filtered_names, "Figure_4_gap_filtered_trees", 8, 4.4, 1, 2)


heatmap_data <- RF_long[
  RF_long$Tree1 %in% principal_names & RF_long$Tree2 %in% principal_names, ]
display_names <- c("Clustal Omega NJ", "Clustal Omega ML", "MUSCLE NJ", "MUSCLE ML")
heatmap_data$Tree1 <- factor(heatmap_data$Tree1, levels = principal_names, labels = display_names)
heatmap_data$Tree2 <- factor(
  heatmap_data$Tree2, levels = rev(principal_names), labels = rev(display_names)
)

RF_plot <- ggplot(heatmap_data, aes(Tree1, Tree2, fill = RF_normalized)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.3f", RF_normalized)), size = 4.5) +
  scale_fill_gradient(low = "white", high = "#0072B2", limits = c(0, 1), name = "Normalized\nRF distance") +
  coord_equal() +
  labs(x = NULL, y = NULL, title = "Topology comparison of the four principal trees") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 25, hjust = 1))

save_figure(RF_plot, "Figure_3_RF_comparison", 8, 6)
