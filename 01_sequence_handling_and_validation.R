library(Biostrings)
source("scripts/config.R")


sequences <- readAAStringSet(file.path(input_dir, "BRCA1_mammals.fasta"))

record_index <- vapply(sequence_info$Accession, function(accession) {
  match_index <- which(grepl(accession, names(sequences), fixed = TRUE))
  stopifnot(length(match_index) == 1)
  match_index
}, integer(1))

stopifnot(length(sequences) == 10, !anyDuplicated(record_index))
sequences <- sequences[record_index]
names(sequences) <- species


# Keep the sequence checks specified in Methods.
standard_amino_acids <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
observed_symbols <- unique(unlist(strsplit(as.character(sequences), "")))
stopifnot(all(observed_symbols %in% standard_amino_acids))

human_reference <- readAAStringSet(file.path(input_dir, "BRCA1_human.fasta"))
stopifnot(identical(
  unname(as.character(human_reference)),
  unname(as.character(sequences["Human"]))
))


metadata <- sequence_info
metadata$Length_aa <- width(sequences)

write_tsv(metadata, "sequence_metadata.tsv")
writeXStringSet(sequences, file.path(alignment_dir, "BRCA1_labeled.fasta"))
