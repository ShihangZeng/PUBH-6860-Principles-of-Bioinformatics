
# ============================================================
# BRCA1 MSA: Clustal Omega vs MUSCLE
# Based on PS6.R
#
# Input:
#   BRCA1_mammals.fasta
#
# Outputs:
#   BRCA1_ClustalOmega_alignment.fasta
#   BRCA1_MUSCLE_alignment.fasta
#   BRCA1_MSA_comparison.pdf
#
# Red boxes: RING, BRCT1, BRCT2
# Blue boxes: two longest completely conserved regions
# ============================================================


# ------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------

# Install once if needed:
# install.packages("BiocManager")
# BiocManager::install(c("msa", "Biostrings"))
# install.packages("ggplot2")

library(msa)
library(Biostrings)
library(ggplot2)


# ------------------------------------------------------------
# 2. Read BRCA1 dataset
# ------------------------------------------------------------

input_file <- "BRCA1_mammals.fasta"

if (!file.exists(input_file)) {
  stop("BRCA1_mammals.fasta not found.")
}

homologs <- readAAStringSet(input_file)

stopifnot(length(homologs) == 10)

species <- c(
  "Human",
  "Chimpanzee",
  "Macaque",
  "Mouse",
  "Rat",
  "Rabbit",
  "Dog",
  "Cat",
  "Cow",
  "Opossum"
)

accessions <- c(
  "NP_009225.1",
  "XP_009430355.4",
  "NP_001108421.1",
  "NP_033894.3",
  "NP_036646.2",
  "XP_017204702.3",
  "NP_001013434.1",
  "XP_019673493.2",
  "NP_848668.1",
  "NP_001029141.1"
)

# Identify each sequence by accession
headers <- names(homologs)

indices <- sapply(accessions, function(acc) {
  
  idx <- which(grepl(
    acc, headers, fixed = TRUE
  ))
  
  if (length(idx) != 1) {
    stop(paste("Accession not found uniquely:", acc))
  }
  
  idx
})

homologs <- homologs[indices]
names(homologs) <- species

# Check for invalid amino acid characters
valid_aa <- strsplit(
  "ACDEFGHIKLMNPQRSTVWY", ""
)[[1]]

for (i in seq_along(homologs)) {
  
  residues <- strsplit(
    as.character(homologs[[i]]), ""
  )[[1]]
  
  if (any(!residues %in% valid_aa)) {
    stop(paste("Invalid amino acid:", species[i]))
  }
}

cat("Dataset loaded:", length(homologs), "sequences\n")


# ------------------------------------------------------------
# 3. Run both alignment methods
# ------------------------------------------------------------

cat("\nRunning Clustal Omega...\n")

aln_omega <- msaClustalOmega(
  homologs,
  type = "protein",
  order = "input"
)

cat("\nRunning MUSCLE...\n")

aln_muscle <- msaMuscle(
  homologs,
  type = "protein",
  order = "input"
)


# ------------------------------------------------------------
# 4. Save alignment FASTA files
# ------------------------------------------------------------

omega_fasta <- as(aln_omega, "AAStringSet")
muscle_fasta <- as(aln_muscle, "AAStringSet")

stopifnot(
  setequal(names(omega_fasta), species),
  setequal(names(muscle_fasta), species)
)

omega_fasta <- omega_fasta[species]
muscle_fasta <- muscle_fasta[species]

writeXStringSet(
  omega_fasta,
  "BRCA1_ClustalOmega_alignment.fasta"
)

writeXStringSet(
  muscle_fasta,
  "BRCA1_MUSCLE_alignment.fasta"
)

omega_mat <- as.matrix(omega_fasta)
muscle_mat <- as.matrix(muscle_fasta)

rownames(omega_mat) <- species
rownames(muscle_mat) <- species


# ------------------------------------------------------------
# 5. Identify completely conserved positions
# ------------------------------------------------------------

find_conserved <- function(mat) {
  
  which(apply(mat, 2, function(x) {
    
    all(x != "-") &&
      length(unique(x)) == 1
    
  }))
}

conserved_omega <- find_conserved(omega_mat)
conserved_muscle <- find_conserved(muscle_mat)


# ------------------------------------------------------------
# 6. Identify consecutive conserved regions
# ------------------------------------------------------------

find_regions <- function(positions, min_length = 3) {
  
  if (length(positions) == 0) {
    return(data.frame(
      Start = integer(),
      End = integer(),
      Length = integer()
    ))
  }
  
  groups <- split(
    positions,
    cumsum(c(1, diff(positions) != 1))
  )
  
  regions <- data.frame(
    Start = vapply(groups, min, integer(1)),
    End = vapply(groups, max, integer(1)),
    Length = vapply(groups, length, integer(1))
  )
  
  regions <- regions[
    regions$Length >= min_length,
    ,
    drop = FALSE
  ]
  
  rownames(regions) <- NULL
  regions
}

omega_regions <- find_regions(conserved_omega)
muscle_regions <- find_regions(conserved_muscle)

cat("\nClustal Omega conserved regions:\n")
print(omega_regions)

cat("\nMUSCLE conserved regions:\n")
print(muscle_regions)


# ------------------------------------------------------------
# 7. Select two longest conserved regions
# ------------------------------------------------------------

# Selection is based on Clustal Omega.
# Each region must have at least 3 consecutive
# completely invariant alignment columns.

if (nrow(omega_regions) < 2) {
  stop(
    "Fewer than two conserved regions of length >= 3. ",
    "Inspect the alignment before changing the threshold."
  )
}

selected <- omega_regions[
  order(
    -omega_regions$Length,
    omega_regions$Start
  ),
  ,
  drop = FALSE
]

selected <- selected[1:2, , drop = FALSE]
selected <- selected[
  order(selected$Start),
  ,
  drop = FALSE
]

selected$Region <- c("CR1", "CR2")

cat("\nSelected conserved regions:\n")
print(selected)


# ------------------------------------------------------------
# 8. Calculate conservation and consensus
# ------------------------------------------------------------

get_conservation <- function(mat) {
  
  apply(mat, 2, function(x) {
    
    if (all(x == "-")) return(0)
    
    max(table(x[x != "-"])) / length(x)
    
  })
}

get_consensus <- function(mat) {
  
  apply(mat, 2, function(x) {
    
    if (all(x != "-") &&
        length(unique(x)) == 1) {
      "*"
    } else {
      ""
    }
    
  })
}


# ------------------------------------------------------------
# 9. Amino acid chemical properties
# ------------------------------------------------------------

aa_property <- function(x) {
  
  if (x %in% c("D", "E")) return("Acidic")
  if (x %in% c("K", "R", "H")) return("Basic")
  if (x %in% c("F", "W", "Y")) return("Aromatic")
  if (x %in% c("S", "T")) return("Hydroxyl")
  if (x %in% c("N", "Q")) return("Amide")
  if (x %in% c("C", "M")) return("Sulfur")
  if (x == "P") return("Proline")
  if (x %in% c("A", "G", "V", "L", "I")) {
    return("Aliphatic")
  }
  if (x == "-") return("Gap")
  
  return("Other")
}

property_colors <- c(
  Acidic = "#F4A6A6",
  Basic = "#A8C8F0",
  Aromatic = "#D7B5E8",
  Hydroxyl = "#A8E0D0",
  Amide = "#F9D49B",
  Sulfur = "#F3E58D",
  Proline = "#F4B8D4",
  Aliphatic = "#C5D5E4",
  Gap = "#FFFFFF",
  Other = "#DDDDDD"
)


# ------------------------------------------------------------
# 10. Map human residue numbers to alignment columns
# ------------------------------------------------------------

human_residue_columns <- function(mat) {
  which(mat["Human", ] != "-")
}

# Original human BRCA1 protein sequence
human_original <- unname(
  as.character(homologs["Human"])
)

# Validate both alignments
for (method in c("Clustal Omega", "MUSCLE")) {
  
  mat <- if (method == "Clustal Omega") {
    omega_mat
  } else {
    muscle_mat
  }
  
  human_aligned <- paste0(
    mat["Human", ],
    collapse = ""
  )
  
  human_ungapped <- gsub(
    "-", "",
    human_aligned,
    fixed = TRUE
  )
  
  cat("\nChecking:", method, "\n")
  
  cat(
    "Original length:",
    nchar(human_original), "\n"
  )
  
  cat(
    "Aligned ungapped length:",
    nchar(human_ungapped), "\n"
  )
  
  cat(
    "Sequences identical:",
    identical(human_ungapped, human_original),
    "\n"
  )
  
  if (!identical(human_ungapped, human_original)) {
    stop(paste(
      "Human sequence mismatch in", method
    ))
  }
}

# Map human residue positions to alignment columns
map_human_range <- function(mat, start, end) {
  
  cols <- human_residue_columns(mat)
  
  if (start < 1 ||
      end > length(cols) ||
      start > end) {
    stop("Invalid human residue range.")
  }
  
  c(
    xmin = cols[start] - 0.5,
    xmax = cols[end] + 0.5
  )
}

# ------------------------------------------------------------
# 11. Known BRCA1 functional domains
# ------------------------------------------------------------

# Human reference NP_009225.1
# Positions from Research Project I

domains <- data.frame(
  Region = c("RING", "BRCT1", "BRCT2"),
  Start = c(24, 1642, 1756),
  End = c(65, 1736, 1855)
)

make_domain_boxes <- function(mat, method) {
  
  result <- data.frame()
  
  for (i in seq_len(nrow(domains))) {
    
    pos <- map_human_range(
      mat,
      domains$Start[i],
      domains$End[i]
    )
    
    result <- rbind(
      result,
      data.frame(
        Method = method,
        Region = domains$Region[i],
        xmin = unname(pos["xmin"]),
        xmax = unname(pos["xmax"]),
        ymin = 1.5,
        ymax = 11.5
      )
    )
  }
  
  result
}

domain_boxes <- rbind(
  make_domain_boxes(
    omega_mat, "Clustal Omega"
  ),
  make_domain_boxes(
    muscle_mat, "MUSCLE"
  )
)


# ------------------------------------------------------------
# 12. Map selected conserved regions to human residues
# ------------------------------------------------------------

# The selected regions are gap-free in every species.
# Therefore, they can be mapped to human residue numbers.

omega_human_cols <- human_residue_columns(omega_mat)

selected$Human_Start <- match(
  selected$Start,
  omega_human_cols
)

selected$Human_End <- match(
  selected$End,
  omega_human_cols
)

stopifnot(
  !anyNA(selected$Human_Start),
  !anyNA(selected$Human_End)
)

make_conserved_boxes <- function(mat, method) {
  
  result <- data.frame()
  
  for (i in seq_len(nrow(selected))) {
    
    pos <- map_human_range(
      mat,
      selected$Human_Start[i],
      selected$Human_End[i]
    )
    
    result <- rbind(
      result,
      data.frame(
        Method = method,
        Region = selected$Region[i],
        xmin = unname(pos["xmin"]),
        xmax = unname(pos["xmax"]),
        ymin = 1.5,
        ymax = 11.5
      )
    )
  }
  
  result
}

conserved_boxes <- rbind(
  make_conserved_boxes(
    omega_mat, "Clustal Omega"
  ),
  make_conserved_boxes(
    muscle_mat, "MUSCLE"
  )
)


# ------------------------------------------------------------
# 13. Check conservation of the selected regions
#     in both alignments
# ------------------------------------------------------------

check_selected_regions <- function(mat, method) {
  
  result <- data.frame()
  
  for (i in seq_len(nrow(selected))) {
    
    cols <- human_residue_columns(mat)
    
    selected_cols <- cols[
      selected$Human_Start[i]:
        selected$Human_End[i]
    ]
    
    region_mat <- mat[
      ,
      selected_cols,
      drop = FALSE
    ]
    
    invariant <- apply(
      region_mat,
      2,
      function(x) {
        all(x != "-") &&
          length(unique(x)) == 1
      }
    )
    
    result <- rbind(
      result,
      data.frame(
        Method = method,
        Region = selected$Region[i],
        Human_Start = selected$Human_Start[i],
        Human_End = selected$Human_End[i],
        Fully_Conserved = all(invariant),
        Invariant_Columns = sum(invariant),
        Total_Columns = length(invariant)
      )
    )
  }
  
  result
}

region_comparison <- rbind(
  check_selected_regions(
    omega_mat, "Clustal Omega"
  ),
  check_selected_regions(
    muscle_mat, "MUSCLE"
  )
)

cat("\nConserved-region comparison:\n")
print(region_comparison)


# ------------------------------------------------------------
# 14. Prepare alignment data for plotting
# ------------------------------------------------------------

prepare_alignment <- function(mat, method) {
  
  n <- nrow(mat)
  L <- ncol(mat)
  
  df <- data.frame(
    Position = rep(seq_len(L), each = n),
    Species = rep(rownames(mat), times = L),
    Residue = as.vector(mat),
    Method = method
  )
  
  df$Property <- vapply(
    df$Residue,
    aa_property,
    character(1)
  )
  
  # Human at top, Opossum at bottom
  df$Y <- n -
    match(df$Species, rownames(mat)) + 2
  
  df
}

plot_data <- rbind(
  prepare_alignment(
    omega_mat, "Clustal Omega"
  ),
  prepare_alignment(
    muscle_mat, "MUSCLE"
  )
)


# ------------------------------------------------------------
# 15. Prepare conservation and consensus data
# ------------------------------------------------------------

make_conservation <- function(mat, method) {
  
  data.frame(
    Position = seq_len(ncol(mat)),
    Conservation = get_conservation(mat),
    Consensus = get_consensus(mat),
    Method = method
  )
}

cons_data <- rbind(
  make_conservation(
    omega_mat, "Clustal Omega"
  ),
  make_conservation(
    muscle_mat, "MUSCLE"
  )
)

cons_data$Ymin <- -1.2
cons_data$Ymax <- -1.2 + cons_data$Conservation


# ------------------------------------------------------------
# 16. Set panel order
# ------------------------------------------------------------

method_levels <- c(
  "Clustal Omega",
  "MUSCLE"
)

plot_data$Method <- factor(
  plot_data$Method,
  levels = method_levels
)

cons_data$Method <- factor(
  cons_data$Method,
  levels = method_levels
)

domain_boxes$Method <- factor(
  domain_boxes$Method,
  levels = method_levels
)

conserved_boxes$Method <- factor(
  conserved_boxes$Method,
  levels = method_levels
)


# ------------------------------------------------------------
# 17. Create combined MSA comparison figure
# ------------------------------------------------------------

# Full-length BRCA1 contains approximately 1,800 aa.
# Colored tiles provide an overview.
# Individual residue letters are omitted because
# they would be unreadable at this scale.

p <- ggplot() +
  
  # Residue heatmap
  geom_tile(
    data = plot_data,
    aes(
      x = Position,
      y = Y,
      fill = Property
    ),
    width = 1,
    height = 0.95
  ) +
  
  # Conservation histogram
  geom_rect(
    data = cons_data,
    aes(
      xmin = Position - 0.45,
      xmax = Position + 0.45,
      ymin = Ymin,
      ymax = Ymax
    ),
    fill = "gray45"
  ) +
  
  # Consensus marks
  geom_text(
    data = subset(
      cons_data,
      Consensus == "*"
    ),
    aes(
      x = Position,
      y = 1,
      label = Consensus
    ),
    size = 1.2
  ) +
  
  # Red boxes: functional domains
  geom_rect(
    data = domain_boxes,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = NA,
    color = "#D62828",
    linewidth = 0.6
  ) +
  
  # Blue boxes: conserved regions
  geom_rect(
    data = conserved_boxes,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = NA,
    color = "#2166AC",
    linewidth = 0.8
  ) +
  
  # Domain labels above alignment
  geom_text(
    data = domain_boxes,
    aes(
      x = (xmin + xmax) / 2,
      y = 12.6,
      label = Region
    ),
    color = "#D62828",
    size = 2.7
  ) +
  
  # Conserved region labels
  geom_text(
    data = conserved_boxes,
    aes(
      x = (xmin + xmax) / 2,
      y = 13.1,
      label = Region
    ),
    color = "#2166AC",
    size = 2.7
  ) +
  
  facet_grid(
    Method ~ .,
    switch = "y"
  ) +
  
  scale_fill_manual(
    values = property_colors,
    name = "Residue property"
  ) +
  
  scale_y_continuous(
    breaks = c(1, 2:11),
    labels = c(
      "Consensus",
      rev(species)
    ),
    limits = c(-1.5, 13.6),
    expand = expansion(mult = 0)
  ) +
  
  scale_x_continuous(
    breaks = seq(
      0,
      max(
        ncol(omega_mat),
        ncol(muscle_mat)
      ),
      100
    )
  ) +
  
  labs(
    title = paste(
      "BRCA1 Multiple Sequence Alignment",
      "Across Ten Mammalian Species"
    ),
    subtitle = paste(
      "Clustal Omega (top) and MUSCLE (bottom)"
    ),
    x = "Alignment Position",
    y = NULL,
    caption = paste(
      "Red = predefined functional domains;",
      "Blue = two longest invariant regions;",
      "Gray bars = conservation;",
      "* = fully conserved alignment column."
    )
  ) +
  
  theme_bw(base_size = 11) +
  
  theme(
    panel.grid = element_blank(),
    
    strip.placement = "outside",
    strip.background = element_blank(),
    
    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 11
    ),
    
    legend.position = "bottom",
    
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 8),
    
    plot.title = element_text(
      face = "bold",
      size = 15
    )
  )

print(p)


# ------------------------------------------------------------
# 18. Save figure
# ------------------------------------------------------------

ggsave(
  filename = "BRCA1_MSA_comparison.pdf",
  plot = p,
  width = 24,
  height = 8,
  units = "in",
  limitsize = FALSE
)


# ------------------------------------------------------------
# 19. Final alignment summary
# ------------------------------------------------------------

comparison <- data.frame(
  Method = c("Clustal Omega", "MUSCLE"),
  
  Sequences = c(
    nrow(omega_mat),
    nrow(muscle_mat)
  ),
  
  Alignment_Length = c(
    ncol(omega_mat),
    ncol(muscle_mat)
  ),
  
  Invariant_Columns = c(
    length(conserved_omega),
    length(conserved_muscle)
  ),
  
  Gap_Characters = c(
    sum(omega_mat == "-"),
    sum(muscle_mat == "-")
  )
)

cat("\n========================================\n")
cat("BRCA1 MSA ANALYSIS COMPLETED\n")
cat("========================================\n")

print(comparison)

cat("\nSelected conserved regions:\n")
print(selected)

cat("\nConserved regions in both alignments:\n")
print(region_comparison)

cat("\nOutput files:\n")
cat("1. BRCA1_ClustalOmega_alignment.fasta\n")
cat("2. BRCA1_MUSCLE_alignment.fasta\n")
cat("3. BRCA1_MSA_comparison.pdf\n")

cat("\nSoftware information:\n")
print(R.version.string)
print(packageVersion("msa"))
print(packageVersion("Biostrings"))
print(packageVersion("ggplot2"))


