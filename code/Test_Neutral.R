# test_Neutral.R
# Author: Amina Mehmood
# Unit tests for the functions in Neutral.R. Each test gives a function an input
# where the right answer is known, and stops with an error if the answer is wrong.
# Run from the project root:  source("code/test_Neutral.R")
# (Sourcing Neutral.R also re-makes the figure; it is identical because of the seed.)

source("code/Neutral.R")
set.seed(1)   # tests use their own seed

check <- function(condition, message) {
  if (!isTRUE(condition)) stop("TEST FAILED: ", message)
  cat("passed:", message, "\n")
}

# ---- build_community ----
check(identical(build_community(6, 6), 1:6),                 "max start of 6 is 1 to 6")
check(identical(build_community(6, 1), rep(1L, 6)),          "min start of 6 is six 1s")
check(identical(build_community(6, 3), c(1L, 2L, 3L, 1L, 2L, 3L)), "6 individuals, 3 species")
check(inherits(try(build_community(1, 1), silent = TRUE), "try-error"),
      "size 1 gives an error")
check(inherits(try(build_community(6, 7), silent = TRUE), "try-error"),
      "more species than individuals gives an error")

# ---- count_species ----
check(count_species(c(1, 4, 4, 5, 1, 6, 1)) == 4,  "richness of 1,4,4,5,1,6,1 is 4")
check(count_species(build_community(100, 100)) == 100, "max start of 100 has 100 species")
check(count_species(build_community(100, 1)) == 1,     "min start of 100 has 1 species")

# ---- replace_one_individual ----
forest <- c(1, 1, 2, 3, 3, 3)
r0 <- replace_one_individual(forest, 0, 4)        # no speciation
check(length(r0$community) == 6,                   "one step keeps the size the same")
check(sum(r0$community != forest) <= 1,            "one step changes at most one individual")
check(all(r0$community %in% forest),               "no speciation: no new species label")
check(r0$next_label == 4,                          "no speciation: counter unchanged")
r1 <- replace_one_individual(forest, 1, 4)        # always speciation
check(4 %in% r1$community,                         "speciation: new label 4 appears")
check(r1$next_label == 5,                          "speciation: counter goes up by 1")

# ---- run_one_generation ----
g0 <- run_one_generation(build_community(100, 100), 0, 101)
check(length(g0$community) == 100,                 "a generation keeps the size the same")
check(count_species(g0$community) <= 100,          "no speciation: richness cannot rise")
g1 <- run_one_generation(build_community(101, 1), 1, 2)
check(g1$next_label == 2 + floor(101 / 2),         "odd size 101: 50 steps per generation")

# ---- count_individuals_per_species ----
ab <- count_individuals_per_species(c(1, 1, 1, 2, 2, 4, 4, 4, 4, 4, 4, 4, 4, 9))
check(identical(sort(ab), c(1L, 2L, 3L, 8L)),       "abundances of the worked example are 3, 2, 8, 1")
check(sum(ab) == 14,                               "abundances add up to the community size")

# ---- abundance_to_octaves ----
check(identical(abundance_to_octaves(c(3, 2, 8, 1), 7), c(1L, 2L, 0L, 1L, 0L, 0L, 0L)),
      "worked example gives octaves 1, 2, 0, 1 (empty bin = 0)")
check(identical(abundance_to_octaves(c(1, 2, 3, 4, 7, 8, 15, 16), 5),
                c(1L, 2L, 2L, 2L, 1L)),            "bin edges: 1 | 2-3 | 4-7 | 8-15 | 16-31")
check(length(abundance_to_octaves(5, 7)) == 7,     "octave vector always has n_bins values")

# ---- simulate ----
s <- simulate(build_community(20, 20), 0.1, 30)
check(length(s$richness) == 31,                    "30 generations give 31 richness values")
check(s$richness[1] == 20,                         "generation 0 richness is the start")
check(all(rowSums(s$octaves) == s$richness),       "every species is in exactly one octave")
s0 <- simulate(build_community(20, 20), 0, 30)
check(is.na(s0$equilibrium),                       "no speciation: equilibrium is never found")

cat("\nAll tests passed.\n")