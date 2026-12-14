library(ape)
library(phangorn)
library(Biostrings)
source("scripts/config.R")


selected_models <- read.delim(file.path(table_dir, "selected_models.tsv"))
run_rows <- list()

for (method in methods) {
  alignment <- readAAStringSet(
    file.path(alignment_dir, paste0("BRCA1_", method, "_alignment.fasta"))
  )[species]
  data <- phyDat(as.matrix(alignment), type = "AA")

  fitted <- selected_models[selected_models$Dataset == method, ]
  substitution_matrix <- strsplit(fitted$BIC_model, "+", fixed = TRUE)[[1]][1]
  has_gamma <- grepl("+G4", fitted$BIC_model, fixed = TRUE)
  rate_categories <- if (has_gamma) 4 else 1
  gamma_shape <- if (has_gamma) fitted$Gamma_shape else 1

  # NULL uses matrix-specified frequencies. For +F, reuse fitted IQ-TREE frequencies.
  frequencies <- NULL

  if (grepl("+F", fitted$BIC_model, fixed = TRUE)) {
    report <- readLines(file.path(phylogeny_dir, method, "model.iqtree"))
    frequency_lines <- grep("^\\s*pi\\([A-Z]\\)", report, value = TRUE)

    amino_acids <- sub("^.*pi\\(([A-Z])\\).*$", "\\1", frequency_lines)
    values <- as.numeric(sub("^.*=\\s*([0-9.eE+-]+).*$", "\\1", frequency_lines))
    names(values) <- amino_acids

    frequencies <- values[attr(data, "levels")]
    frequencies <- frequencies / sum(frequencies)
  }

  calculate_distances <- function(alignment_data) {
    dist.ml(
      alignment_data, model = substitution_matrix, bf = frequencies,
      k = rate_categories, shape = gamma_shape, exclude = "pairwise"
    )
  }

  infer_NJ <- function(alignment_data) {
    nj(calculate_distances(alignment_data))
  }

  distances <- calculate_distances(data)
  tree <- nj(distances)

  # Each replicate resamples alignment columns; fitted model settings stay fixed.
  set.seed(seed)
  bootstrap_trees <- bootstrap.phyDat(
    data, FUN = infer_NJ, bs = bootstrap_replicates,
    multicore = FALSE, jumble = FALSE
  )

  support <- prop.clades(tree, bootstrap_trees, rooted = FALSE)
  support[is.na(support)] <- 0
  tree$node.label <- as.character(round(100 * support / bootstrap_replicates, 1))

  write.table(
    as.matrix(distances), file.path(table_dir, paste0(method, "_NJ_distances.tsv")),
    sep = "\t", quote = FALSE, col.names = NA
  )
  write.tree(tree, file.path(tree_dir, paste0(method, "_NJ_supported.treefile")))
  write.tree(bootstrap_trees, file.path(tree_dir, paste0(method, "_NJ_bootstrap_1000.trees")))

  run_rows[[method]] <- data.frame(
    Dataset = method, Model = fitted$BIC_model,
    Replicates = length(bootstrap_trees), Seed = seed,
    Rate_categories = rate_categories, Gamma_shape = gamma_shape
  )
}

write_tsv(do.call(rbind, run_rows), "NJ_run_summary.tsv")
