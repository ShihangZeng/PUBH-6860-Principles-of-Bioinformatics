library(ape)
library(phangorn)
source("scripts/config.R")


comparison_dir <- file.path(phylogeny_dir, "search_validation")
datasets <- c(methods, paste0(methods, "_filtered"))
comparison_rows <- list()

log_likelihood <- function(filename) {
  line <- grep("^Log-likelihood of the tree:", readLines(filename), value = TRUE)
  as.numeric(strsplit(trimws(line), " +")[[1]][5])
}

for (dataset in datasets) {
  default_prefix <- file.path(comparison_dir, paste0(dataset, "_default"))
  default_tree <- read.tree(paste0(default_prefix, ".treefile"))
  default_logL <- log_likelihood(paste0(default_prefix, ".iqtree"))

  for (search in c("nstop10", "compact")) {
    candidate_prefix <- file.path(comparison_dir, paste0(dataset, "_", search))
    candidate_tree <- read.tree(paste0(candidate_prefix, ".treefile"))

    comparison_rows[[paste(dataset, search)]] <- data.frame(
      Dataset = dataset, Search = search,
      RF = as.numeric(RF.dist(default_tree, candidate_tree, rooted = FALSE)),
      Default_logL = default_logL,
      Candidate_logL = log_likelihood(paste0(candidate_prefix, ".iqtree"))
    )
  }
}

write_tsv(do.call(rbind, comparison_rows), "search_validation.tsv")
