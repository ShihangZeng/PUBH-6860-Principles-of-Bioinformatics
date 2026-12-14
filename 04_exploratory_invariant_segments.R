source("scripts/config.R")

conservation <- read.delim(file.path(table_dir, "column_conservation.tsv"))
run_rows <- list()


for (method in methods) {
  columns <- conservation[conservation$Method == method, ]
  runs <- rle(columns$Invariant_all10)

  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1
  selected <- which(runs$values & runs$lengths >= 3)

  run_rows[[method]] <- data.frame(
    Method = method,
    Alignment_start = starts[selected],
    Alignment_end = ends[selected],
    Length = runs$lengths[selected],
    Human_start = columns$Human_residue[starts[selected]],
    Human_end = columns$Human_residue[ends[selected]]
  )
}

write_tsv(do.call(rbind, run_rows), "invariant_runs.tsv")


# Select two runs in Clustal Omega, then evaluate the same human intervals in MUSCLE.
selected_runs <- run_rows$ClustalOmega
selected_runs <- selected_runs[order(-selected_runs$Length, selected_runs$Alignment_start), ][1:2, ]
selected_runs <- selected_runs[order(selected_runs$Alignment_start), ]
selected_runs$Region <- c("CR1", "CR2")

comparison_rows <- list()

for (method in methods) {
  columns <- conservation[conservation$Method == method & !is.na(conservation$Human_residue), ]

  for (segment in seq_len(nrow(selected_runs))) {
    interval <- selected_runs$Human_start[segment]:selected_runs$Human_end[segment]
    positions <- columns[columns$Human_residue %in% interval, ]

    comparison_rows[[paste(method, segment)]] <- data.frame(
      Method = method, Region = selected_runs$Region[segment],
      Human_start = min(interval), Human_end = max(interval),
      Invariant_columns = sum(positions$Invariant_all10),
      Evaluated_human_positions = nrow(positions),
      All_evaluated_positions_invariant = all(positions$Invariant_all10)
    )
  }
}

write_tsv(selected_runs, "selected_invariant_runs.tsv")
write_tsv(do.call(rbind, comparison_rows), "selected_run_comparison.tsv")
