# Shared paths and labels. Run scripts from the BRCA1_reproducible folder.
final_dir <- "/Users/zengshihang/Desktop/Phd/PUBH 6860 Bioinformatics/Final"
project_dir <- file.path(final_dir, "BRCA1_reproducible")

input_dir <- file.path(project_dir, "data")
alignment_dir <- file.path(project_dir, "alignments")
table_dir <- file.path(project_dir, "tables")
tree_dir <- file.path(project_dir, "trees")
phylogeny_dir <- file.path(project_dir, "phylogeny")
structure_dir <- file.path(project_dir, "structures")
figure_dir <- file.path(project_dir, "figures")

for (folder in c(alignment_dir, table_dir, tree_dir, phylogeny_dir, figure_dir)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

sequence_info <- read.delim(file.path(input_dir, "sequence_accessions.tsv"))
species <- sequence_info$Species
methods <- c("ClustalOmega", "MUSCLE")
seed <- 20261123
bootstrap_replicates <- 1000

domains <- data.frame(
  Region = c("RING", "BRCT1", "BRCT2"),
  Start = c(24, 1642, 1756),
  End = c(65, 1736, 1855)
)

write_tsv <- function(data, filename) {
  write.table(
    data, file.path(table_dir, filename),
    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
  )
}

save_figure <- function(plot, filename, width, height) {
  for (extension in c("png", "pdf")) {
    ggplot2::ggsave(
      file.path(figure_dir, paste0(filename, ".", extension)),
      plot, width = width, height = height, dpi = 300
    )
  }
}
