library(bio3d)
library(Biostrings)
library(ggplot2)
source("scripts/config.R")


human_reference <- readAAStringSet(file.path(input_dir, "BRCA1_human.fasta"))
human_amino_acids <- strsplit(as.character(human_reference)[1], "")[[1]]
conservation <- read.delim(file.path(table_dir, "column_conservation.tsv"))

structures <- data.frame(
  PDB = c("1JM7", "1JNX"), Chain = c("A", "X"),
  Start = c(1, 1646), End = c(110, 1859),
  Label = c("1JM7: BRCA1 N-terminus", "1JNX: tandem BRCT")
)

mapping_rows <- list()
projection_rows <- list()
projection_parameters <- list()


for (structure_index in seq_len(nrow(structures))) {
  specification <- structures[structure_index, ]
  pdb_id <- specification$PDB

  # multi = FALSE reads MODEL 1 for the NMR ensemble in 1JM7.
  pdb <- read.pdb(
    file.path(structure_dir, paste0(pdb_id, ".pdb")),
    multi = FALSE, rm.alt = TRUE, verbose = FALSE
  )
  atoms <- pdb$atom[
    pdb$atom$type == "ATOM" & pdb$atom$elety == "CA" &
      pdb$atom$chain == specification$Chain, ]

  # Keep biological construct positions; expression tags are outside these intervals.
  mapping <- data.frame(
    PDB = pdb_id, Chain = specification$Chain,
    Human_residue = specification$Start:specification$End
  )
  atom_index <- match(mapping$Human_residue, atoms$resno)

  mapping$Observed_Calpha <- !is.na(atom_index)
  mapping$Reference_aa <- human_amino_acids[mapping$Human_residue]
  mapping$Structure_aa <- aa321(atoms$resid)[atom_index]
  mapping$Identity_match <- mapping$Observed_Calpha &
    mapping$Reference_aa == mapping$Structure_aa
  mapping$Status <- ifelse(
    !mapping$Observed_Calpha, "Missing_coordinates",
    ifelse(mapping$Identity_match, "Mapped", "Mismatch")
  )

  mapping$Region <- "Other"

  for (region in seq_len(nrow(domains))) {
    inside <- mapping$Human_residue >= domains$Start[region] &
      mapping$Human_residue <= domains$End[region]
    mapping$Region[inside] <- domains$Region[region]
  }

  coordinates <- as.matrix(atoms[, c("x", "y", "z")])
  projection <- prcomp(coordinates, center = TRUE, scale. = FALSE)

  # Fix arbitrary PCA signs so repeated plots have the same orientation.
  for (axis in 1:3) {
    largest_loading <- which.max(abs(projection$rotation[, axis]))

    if (projection$rotation[largest_loading, axis] < 0) {
      projection$rotation[, axis] <- -projection$rotation[, axis]
    }
  }

  projected <- scale(coordinates, center = projection$center, scale = FALSE) %*%
    projection$rotation

  point_data <- data.frame(
    PDB = pdb_id, Structure = specification$Label, Chain = specification$Chain,
    Human_residue = atoms$resno,
    PC1 = projected[, 1], PC2 = projected[, 2],
    Segment = cumsum(c(TRUE, diff(atoms$resno) != 1))
  )

  for (method in methods) {
    columns <- conservation[
      conservation$Method == method & !is.na(conservation$Human_residue), ]
    column_index <- match(mapping$Human_residue, columns$Human_residue)

    mapped <- mapping
    mapped$Method <- method
    mapped$Majority_fraction <- ifelse(
      mapped$Identity_match, columns$Majority_fraction_all10[column_index], NA_real_
    )
    mapped$Entropy_bits <- ifelse(
      mapped$Identity_match, columns$Entropy_bits_non_gap_ge80[column_index], NA_real_
    )
    mapped$Strict_invariant <- ifelse(
      mapped$Identity_match, columns$Invariant_all10[column_index], NA
    )
    mapping_rows[[paste(pdb_id, method)]] <- mapped

    points <- point_data
    points$Method <- method
    points$Majority_fraction <- mapped$Majority_fraction[
      match(points$Human_residue, mapped$Human_residue)
    ]
    projection_rows[[paste(pdb_id, method)]] <- points
  }

  projection_parameters[[pdb_id]] <- list(
    center = projection$center, rotation = projection$rotation,
    explained_variance = projection$sdev^2 / sum(projection$sdev^2),
    chain = specification$Chain, model = 1
  )
}


mapping <- do.call(rbind, mapping_rows)
points <- do.call(rbind, projection_rows)
coverage_rows <- list()
summary_rows <- list()

for (pdb_id in structures$PDB) {
  for (method in methods) {
    mapped <- mapping[mapping$PDB == pdb_id & mapping$Method == method, ]

    for (region in unique(mapped$Region)) {
      positions <- mapped[mapped$Region == region, ]

      summary_rows[[paste(pdb_id, method, region)]] <- data.frame(
        PDB = pdb_id, Chain = positions$Chain[1], Method = method, Region = region,
        Construct_positions = nrow(positions),
        Mapped_positions = sum(positions$Identity_match),
        Missing_positions = sum(!positions$Observed_Calpha),
        Mismatches = sum(positions$Status == "Mismatch"),
        Mean_majority = mean(positions$Majority_fraction, na.rm = TRUE),
        Strict_invariant = sum(positions$Strict_invariant, na.rm = TRUE)
      )
    }
  }
}

for (region in seq_len(nrow(domains))) {
  pdb_id <- if (domains$Region[region] == "RING") "1JM7" else "1JNX"

  for (method in methods) {
    positions <- mapping[
      mapping$PDB == pdb_id & mapping$Method == method &
        mapping$Region == domains$Region[region], ]
    total_positions <- domains$End[region] - domains$Start[region] + 1

    coverage_rows[[paste(region, method)]] <- data.frame(
      PDB = pdb_id, Region = domains$Region[region], Method = method,
      Full_reference_positions = total_positions,
      Positions_within_construct = nrow(positions),
      Outside_construct = total_positions - nrow(positions),
      Observed_identity_matched = sum(positions$Identity_match),
      Missing_within_construct = sum(!positions$Observed_Calpha),
      Mismatches = sum(positions$Status == "Mismatch")
    )
  }
}

write_tsv(mapping, "structure_residue_mapping.tsv")
write_tsv(do.call(rbind, summary_rows), "structure_conservation_summary.tsv")
write_tsv(do.call(rbind, coverage_rows), "structure_domain_coverage.tsv")
write_tsv(points, "structure_projected_coordinates.tsv")
write_tsv(data.frame(
  PDB = structures$PDB, Chain = structures$Chain, Model = 1,
  Source_URL = paste0("https://files.rcsb.org/download/", structures$PDB, ".pdb")
), "structure_sources.tsv")
saveRDS(projection_parameters, file.path(structure_dir, "projection_parameters.rds"))


points$Method <- factor(points$Method, levels = methods, labels = c("Clustal Omega", "MUSCLE"))

structure_plot <- ggplot(points, aes(PC1, PC2)) +
  geom_path(
    aes(group = interaction(PDB, Method, Segment)), color = "grey75", linewidth = 0.6
  ) +
  geom_point(aes(color = Majority_fraction), size = 2.3) +
  geom_text(
    data = points[points$PDB == "1JNX" & points$Human_residue == 1756, ],
    aes(label = Human_residue), nudge_y = 1.6, size = 4, color = "black"
  ) +
  scale_color_viridis_c(
    limits = c(0, 1), option = "C", na.value = "grey70",
    name = "Majority\nfraction", breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  facet_grid(Structure ~ Method) +
  coord_equal() +
  labs(
    x = "First principal axis (Angstrom)",
    y = "Second principal axis (Angstrom)",
    title = "BRCA1 conservation mapped onto experimental structures",
    subtitle = "Identity-checked C-alpha positions; MODEL 1 for 1JM7"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(), legend.position = "right")

save_figure(structure_plot, "Figure_5_structural_conservation", 10, 8)
