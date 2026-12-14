library(Biostrings)
source("scripts/config.R")

filter_rows <- list()


# Prepare sensitivity-analysis inputs before running the phylogenetic scripts.
for (method in methods) {
  alignment <- readAAStringSet(
    file.path(alignment_dir, paste0("BRCA1_", method, "_alignment.fasta"))
  )[species]

  matrix <- as.matrix(alignment)
  retained <- colMeans(matrix == "-") <= 0.5

  filtered <- AAStringSet(apply(
    matrix[, retained, drop = FALSE], 1, paste0, collapse = ""
  ))

  writeXStringSet(
    filtered,
    file.path(alignment_dir, paste0(method, "_gap_filtered.fasta"))
  )

  filter_rows[[method]] <- data.frame(
    Method = method,
    Original_columns = ncol(matrix),
    Retained_columns = sum(retained),
    Removed_columns = sum(!retained)
  )
}

write_tsv(do.call(rbind, filter_rows), "gap_filter_summary.tsv")
