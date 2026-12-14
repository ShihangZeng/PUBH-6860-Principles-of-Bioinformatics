library(Biostrings)
library(msa)
source("scripts/config.R")


sequences <- readAAStringSet(file.path(alignment_dir, "BRCA1_labeled.fasta"))
aligners <- list(ClustalOmega = msaClustalOmega, MUSCLE = msaMuscle)

quality_rows <- list()
reproduction_rows <- list()
terminal_rows <- list()
domain_rows <- list()
parameters <- list()


for (method in methods) {
  alignment_object <- aligners[[method]](
    sequences, type = "protein", order = "input"
  )

  alignment <- as(alignment_object, "AAStringSet")[species]
  matrix <- as.matrix(alignment)
  filename <- paste0("BRCA1_", method, "_alignment.fasta")

  ungapped <- gsub("-", "", as.character(alignment), fixed = TRUE)
  stopifnot(identical(ungapped, as.character(sequences)))

  supplied <- readAAStringSet(file.path(input_dir, "supplied_alignments", filename))[species]
  reproduction_rows[[method]] <- data.frame(
    Method = method,
    Algorithm_version = trimws(alignment_object@version),
    Matches_supplied_FASTA = identical(as.character(alignment), as.character(supplied))
  )

  writeXStringSet(alignment, file.path(alignment_dir, filename))
  parameters[[method]] <- alignment_object@params

  # Gap-free invariance differs from a constant observed state with gaps.
  invariant <- apply(matrix, 2, function(column) {
    all(column != "-") && length(unique(column)) == 1
  })

  counts <- lapply(seq_len(ncol(matrix)), function(column) {
    residues <- matrix[, column]
    table(residues[residues != "-"])
  })
  distinct_states <- vapply(counts, length, integer(1))
  informative <- vapply(counts, function(count) sum(count >= 2) >= 2, logical(1))

  quality_rows[[method]] <- data.frame(
    Method = method,
    Sequences = nrow(matrix),
    Alignment_columns = ncol(matrix),
    Gap_characters = sum(matrix == "-"),
    Gap_fraction = mean(matrix == "-"),
    Invariant_all10_no_gap = sum(invariant),
    Constant_observed_amino_acid = sum(distinct_states == 1),
    Variable_non_gap = sum(distinct_states > 1),
    Parsimony_informative_non_gap = sum(informative),
    Entropy_eligible_columns = sum(colSums(matrix != "-") >= 8),
    Gap_filter_retained_columns = sum(colMeans(matrix == "-") <= 0.5),
    Sequences_unchanged = identical(ungapped, as.character(sequences))
  )

  human_columns <- which(matrix["Human", ] != "-")

  for (label in species) {
    occupied <- which(matrix[label, ] != "-")

    terminal_rows[[paste(method, label)]] <- data.frame(
      Method = method, Species = label,
      First_non_gap_column = min(occupied),
      Last_non_gap_column = max(occupied),
      Leading_gaps = min(occupied) - 1,
      Trailing_gaps = ncol(matrix) - max(occupied),
      Internal_gaps = sum(matrix[label, min(occupied):max(occupied)] == "-")
    )

    for (region in seq_len(nrow(domains))) {
      columns <- human_columns[domains$Start[region]:domains$End[region]]

      domain_rows[[paste(method, label, region)]] <- data.frame(
        Method = method, Species = label, Region = domains$Region[region],
        Human_positions = length(columns),
        Non_gap_positions = sum(matrix[label, columns] != "-"),
        Gaps = sum(matrix[label, columns] == "-")
      )
    }
  }
}


write_tsv(do.call(rbind, quality_rows), "alignment_QC.tsv")
write_tsv(do.call(rbind, reproduction_rows), "alignment_reproduction_check.tsv")
write_tsv(do.call(rbind, terminal_rows), "terminal_alignment_coverage.tsv")
write_tsv(do.call(rbind, domain_rows), "domain_alignment_coverage.tsv")

capture.output(dput(parameters), file = file.path(table_dir, "saved_alignment_parameters.txt"))
