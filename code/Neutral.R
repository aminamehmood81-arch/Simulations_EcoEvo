# Neutral.R
# Author: Amina Mehmood
# Part 2: neutral model of an ecological community.
# Run from the project root:  source("code/Neutral.R")

# ============================================================
# Parameters (change here)
# ============================================================
community_size  <- 100    # J : number of individuals
n_generations   <- 200    # T : length of the time series
speciation_rate <- 0.1    # nu : chance a new individual is a new species
set.seed(300)             # fixed seed, so the figure is exactly the same every run

# ============================================================
# Functions
# ============================================================

# Build a starting community.
# In:  size (number of individuals), n_species (number of species at the start)
# Out: vector of species labels, one per individual
#      n_species = size -> maximum richness; n_species = 1 -> minimum richness
build_community <- function(size, n_species) {
  if (size < 2) {
    stop("a community needs at least 2 individuals (one dies, another reproduces)")
  }
  if (n_species < 1 || n_species > size) {
    stop("n_species must be between 1 and size")
  }
  return(rep(1:n_species, length.out = size))
}

# Count species in a community.
# In:  community (vector of species labels)
# Out: species richness (number of different labels)
count_species <- function(community) {
  return(length(unique(community)))
}

# One neutral step: one individual dies, another reproduces into the gap.
# In:  community, speciation_rate, next_label (next unused species number)
# Out: list with the updated community and next_label
replace_one_individual <- function(community, speciation_rate, next_label) {
  positions <- sample(length(community), 2)    # 2 different positions
  dead   <- positions[1]
  parent <- positions[2]
  if (runif(1) < speciation_rate) {
    community[dead] <- next_label              # brand-new species
    next_label <- next_label + 1               # never reuse this number
  } else {
    community[dead] <- community[parent]       # inherit parent's species
  }
  return(list(community = community, next_label = next_label))
}

# One generation = community size / 2 steps, rounded down.
# In:  community, speciation_rate, next_label
# Out: list with the updated community and next_label
run_one_generation <- function(community, speciation_rate, next_label) {
  n_steps <- floor(length(community) / 2)
  for (i in seq_len(n_steps)) {
    result     <- replace_one_individual(community, speciation_rate, next_label)
    community  <- result$community
    next_label <- result$next_label
  }
  return(list(community = community, next_label = next_label))
}

# Count how many individuals each species has.
# In:  community (vector of species labels)
# Out: abundances (one number per species, species names dropped)
count_individuals_per_species <- function(community) {
  return(as.vector(table(community)))
}

# Turn abundances into octaves.
# Bin n holds species with abundance from 2^(n-1) up to (not including) 2^n:
# bin 1 = 1, bin 2 = 2-3, bin 3 = 4-7, ...
# The bin of an abundance is floor(log2(abundance)) + 1.
# In:  abundances, n_bins (fixed number of bins, so every vector has the same length)
# Out: octave vector of length n_bins (empty bins are 0)
abundance_to_octaves <- function(abundances, n_bins) {
  bins <- floor(log2(abundances)) + 1
  return(tabulate(bins, nbins = n_bins))
}

# Run the model and record, every generation:
#   richness (panel a) and octaves (panel b).
# Also finds the equilibrium generation: the first generation where no
# individual still carries a species label from the starting community, so the
# start can no longer influence the result (based on the idea of steady state in
# Rosindell, Wong & Etienne 2008; my rule is stricter: NO original species left).
# In:  starting community, speciation_rate, n_generations
# Out: list with
#      richness    : richness at generations 0 to n_generations
#      octaves     : table of octaves, one row per generation (0 to n_generations)
#      equilibrium : first generation with no original label left (NA if never)
simulate <- function(community, speciation_rate, n_generations) {
  next_label   <- max(community) + 1
  starting_max <- next_label - 1                 # biggest label at the start
  equilibrium  <- NA                             # not found yet
  # No species can have more than J individuals, so the number of bins is fixed
  n_bins <- floor(log2(length(community))) + 1

  richness <- numeric(n_generations + 1)
  octaves  <- matrix(0, nrow = n_generations + 1, ncol = n_bins)

  # generation 0 (the start)
  richness[1]  <- count_species(community)
  octaves[1, ] <- abundance_to_octaves(count_individuals_per_species(community), n_bins)

  for (g in seq_len(n_generations)) {
    result     <- run_one_generation(community, speciation_rate, next_label)
    community  <- result$community
    next_label <- result$next_label
    richness[g + 1]  <- count_species(community)
    octaves[g + 1, ] <- abundance_to_octaves(count_individuals_per_species(community), n_bins)
    # record only the FIRST generation where every label is new
    if (is.na(equilibrium) && all(community > starting_max)) {
      equilibrium <- g
    }
  }
  return(list(richness = richness, octaves = octaves, equilibrium = equilibrium))
}

# Labels for octave bins: "1", "2-3", "4-7", ...
octave_labels <- function(n_bins) {
  lower <- 2^(seq_len(n_bins) - 1)
  upper <- 2^seq_len(n_bins) - 1
  return(ifelse(lower == upper, as.character(lower), paste0(lower, "-", upper)))
}

# ============================================================
# Main
# ============================================================
# Check the parameters make sense
stopifnot(community_size >= 2, n_generations >= 1,
          speciation_rate >= 0, speciation_rate <= 1)

start_max <- build_community(community_size, community_size)   # maximum richness
start_min <- build_community(community_size, 1)                # minimum richness

run_max <- simulate(start_max, speciation_rate, n_generations)
run_min <- simulate(start_min, speciation_rate, n_generations)

# Burn-in: both communities must have forgotten their start,
# so use the LATER of the two equilibrium generations.
if (is.na(run_max$equilibrium) || is.na(run_min$equilibrium)) {
  burn_in <- floor(n_generations / 2)            # fallback: second half of the run
  warning("Equilibrium not found: at least one community still contains species ",
          "from its start after ", n_generations, " generations. This method ",
          "cannot find equilibrium when the speciation rate is very small. ",
          "Panel b uses the second half of the run instead.")
} else {
  burn_in <- max(run_max$equilibrium, run_min$equilibrium)
}

# Panel b: average octaves over every generation from burn-in to the end
rows_used   <- (burn_in + 1):(n_generations + 1)  # row g + 1 = generation g
octaves_max <- colMeans(run_max$octaves[rows_used, , drop = FALSE])
octaves_min <- colMeans(run_min$octaves[rows_used, , drop = FALSE])

# Too few generations after burn-in = close to a single snapshot
if (length(rows_used) < 10) {
  warning("Only ", length(rows_used), " generations after burn-in are averaged ",
          "for panel b. Run more generations for a reliable average.")
}

cat("Equilibrium generation - max start:", run_max$equilibrium,
    " min start:", run_min$equilibrium, "\n")
cat("Burn-in:", burn_in, " generations averaged for panel b:", length(rows_used), "\n")

# ============================================================
# Figure (same size and text as Part 1: 10 x 5 inches, 12 pt text)
# ============================================================
col_max <- "#D55E00"   # red   (colour-blind-safe pair, checked for
col_min <- "#0072B2"   # blue   red-green colour blindness)
generations <- 0:n_generations

# bold lower-case panel letter in the top-left corner of the figure region
panel_letter <- function(letter) {
  mtext(letter, side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3,
        at = grconvertX(0.01, "nfc", "user"))
}

dir.create("results", showWarnings = FALSE)
pdf("results/neutral_model_figure.pdf", width = 10, height = 5,
    pointsize = 12, family = "Helvetica")
par(mfrow = c(1, 2), mar = c(4.5, 5, 2.5, 1), mgp = c(3, 0.7, 0),
    tcl = -0.4, lwd = 0.75, las = 1, font.lab = 2)

# ---- Panel a: species richness over time ----
plot(generations, run_max$richness, type = "n", bty = "n", axes = FALSE,
     ylim = c(0, max(run_max$richness, run_min$richness)),
     xlab = "Generation", ylab = "Species richness")
axis(1, lwd = 0.75); axis(2, lwd = 0.75)
abline(v = burn_in, lty = 2, lwd = 1, col = "grey50")
lines(generations, run_max$richness, col = col_max, lwd = 1.5)
lines(generations, run_min$richness, col = col_min, lwd = 1.5)
legend("topright", bg = "white", box.col = "white", inset = c(0, 0.02),
       legend = c("Maximum richness", "Minimum richness", "End of burn-in"),
       col = c(col_max, col_min, "grey50"), lty = c(1, 1, 2), lwd = c(2, 2, 1),
       seg.len = 1.8)
panel_letter("a")

# ---- Panel b: mean species abundance distribution (octaves) ----
heights <- rbind(octaves_max, octaves_min)
barplot(heights, beside = TRUE, col = c(col_max, col_min), border = NA,
        space = c(0, 0.4), axes = FALSE, names.arg = octave_labels(ncol(heights)),
        ylim = c(0, max(heights) * 1.08), mgp = c(3, 0.5, 0), cex.names = 0.7,
        xlab = "Species abundance (octave)", ylab = "Mean number of species")
axis(2, lwd = 0.75)
abline(h = 0, lwd = 0.75)
panel_letter("b")
dev.off()