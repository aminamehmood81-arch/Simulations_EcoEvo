# HGT_hpc.R
# Author: Amina Mehmood (written with Claude)
# Part 3 microproject: HGT in a nearly neutral community (Vila et al. 2019 + HGT).
# Design (following Vila et al. 2019: fix the background, vary the parameter of interest,
# compare selection off vs on, 100 replicates):
#   fixed:    J = 1000, mu = 0.01, burn-in = 2 x J generations (checked with my Part 2 method)
#   varied:   h = 0, then 0.001 to 0.5 in 1-2-5 steps (10 values, evenly spaced on a log axis;
#             log steps because measured HGT rates span orders of magnitude)
#   compared: s = 0 (control) vs s = 0.1
# Each array job runs ONE (h, s) combination for a batch of 20 replicates and saves the
# results to its own file. 20 combinations x 5 batches = 100 jobs (limit is 100).
#
# On the HPC:   submitted by hpc/run_hgt_hpc.sh (array job 1-100)
# Local test:   Rscript code/HGT_hpc.R 1 quick      (job 1, tiny settings, about 20 s)
#
# MODEL (one step): death -> birth with probability proportional to w = 1 + s*c ->
#   mutation (prob mu: c +/- 1 and a new species) -> HGT (prob h: a random recipient copies a
#   random donor's c and keeps its own species label). One generation = floor(J/2) steps.
#   h = 0 gives Vila's model; s = 0 is the control (HGT should have no effect).

# ================================================================ SETTINGS
J             <- 1000
burn_in       <- 2 * J                   # Vila et al. (2019) used 4 x community size, which assumes
                                         # forgetting by drift alone. My mutation rate is much higher,
                                         # which speeds up forgetting, so 2 x J is enough: my Part 2
                                         # method (starting type lost) gave about 600 generations.
                                         # Each run records that generation as a check.
n_generations <- burn_in + 4000          # then 4000 generations of measurement (averaging window)
mu            <- 0.01                    # fixed mutation rate
h_values      <- c(0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
                                         # 1-2-5 steps: evenly spaced on a log axis, up to 0.5
                                         # (one transfer per two births; higher is unrealistic)
s_values      <- c(0, 0.1)
reps_per_job  <- 20                      # replicates run inside one job
n_batches     <- 5                       # 5 batches x 20 = 100 replicates per combination
T_survive     <- 20                      # main survival threshold (generations)
T_curve       <- c(10, 20, 50, 100, 200) # extra thresholds for the survival curve
base_seed     <- 300
output_dir    <- "results/hgt_hpc"

# All 20 (h, s) combinations. Job k runs combination ((k-1) mod 20) + 1 and
# batch ((k-1) div 20) + 1, so jobs 1-20 are batch 1, jobs 21-40 batch 2, and so on.
combos <- expand.grid(h = h_values, s = s_values)
n_jobs <- nrow(combos) * n_batches

# ================================================================ WHICH JOB(S)?
# On the HPC the job number comes from PBS_ARRAY_INDEX. Locally it comes from the command line:
#   Rscript code/HGT_hpc.R 1 quick    job 1 only, tiny settings (a few seconds): does it run?
#   Rscript code/HGT_hpc.R all local  ALL jobs, smaller settings, on all laptop cores: preview
#                                     the results and the figure before using the HPC
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) > 1) args[2] else "hpc"
if (mode == "quick") {                   # tiny settings, only to check the script runs
  J <- 200; burn_in <- 100; n_generations <- 300; reps_per_job <- 2; T_curve <- c(10, 20, 50)
  output_dir <- "results/hgt_hpc_quick"
}
if (mode == "local") {                   # small preview: 10 replicates per combination
  J <- 500; burn_in <- 2 * J; n_generations <- burn_in + 2000; reps_per_job <- 2
  T_curve <- c(10, 20, 50, 100)
  output_dir <- "results/hgt_hpc_local"
}
run_all <- length(args) > 0 && args[1] == "all"
job <- if (run_all) NA else
  as.integer(Sys.getenv("PBS_ARRAY_INDEX", unset = if (length(args) > 0) args[1] else NA))
if (!run_all && (is.na(job) || job < 1 || job > n_jobs)) stop("Job number must be between 1 and ", n_jobs)

# ================================================================ THE MODEL
# Same function as the laptop grid (sandbox/HGT_one_community_grid.R).
simulate_hgt <- function(J, s, mu, h, n_generations, burn_in, T_survive, T_curve, seed) {
  set.seed(seed)
  steps <- floor(J / 2)

  # --- the cells
  label <- rep(1L, J)                  # everyone starts as type 1
  c     <- rep(100L, J)                # and at c = 100 (Vila's starting value)

  # --- bookkeeping for every type that ever exists, indexed by its label.
  # Vectors are made big enough in advance ("pre-allocated"), because growing a
  # vector one element at a time is very slow in R.
  max_labels <- J + ceiling(mu * steps * n_generations * 1.5) + 100
  abundance  <- integer(max_labels)    # how many cells each type has right now
  born_gen   <- integer(max_labels)    # generation the type appeared
  born_dir   <- integer(max_labels)    # +1 or -1: direction of the mutation that made it
  died_gen   <- rep(NA_integer_, max_labels)   # generation it went extinct (NA = still alive)
  abundance[1] <- J
  next_label   <- 2L

  richness <- integer(n_generations + 1)
  mean_c   <- numeric(n_generations + 1)
  richness[1] <- 1L
  mean_c[1]   <- 100

  # --- fitness distribution, recorded every 20 generations (every generation would be slow):
  #   sd_c          spread of c across all individuals
  #   between_share share of the variance in c that lies BETWEEN genotypes
  #                 (1 = every genotype has a single c, i.e. fitness is tied to genotype;
  #                  lower = individuals of the same genotype carry different c, i.e. shared)
  snap_every <- 20                     # 300 snapshots over 6000 generations
  snap_gen   <- seq(0, n_generations, by = snap_every)
  sd_c          <- rep(NA_real_, length(snap_gen))
  between_share <- rep(NA_real_, length(snap_gen))
  fitness_snapshot <- function(c, label) {
    m     <- mean(c)
    total <- mean((c - m)^2)                              # variance of c across individuals
    if (total == 0) return(c(0, NA))                      # everyone identical: share undefined
    n     <- tabulate(match(label, unique(label)))        # individuals per genotype
    gsum  <- rowsum(as.numeric(c), match(label, unique(label)), reorder = FALSE)
    between <- sum(n * (gsum / n - m)^2) / length(c)      # variance of genotype means
    c(sqrt(total), between / total)
  }
  sd_c[1] <- 0

  # --- species abundance distribution as octaves (as in Part 2), averaged over snapshots
  # after the burn-in. Octave n holds genotypes with 2^(n-1) to 2^n - 1 individuals.
  n_octaves   <- floor(log2(J)) + 1
  octave_sum  <- numeric(n_octaves)
  n_oct_snaps <- 0

  for (g in seq_len(n_generations)) {
    # Largest w in the community, needed for the accept-reject birth step.
    # Only a mutation can create a larger c, so it is updated there and
    # recomputed exactly once per generation.
    max_w <- 1 + s * max(c)

    for (i in seq_len(steps)) {

      # 1. DEATH
      dead      <- sample.int(J, 1L)
      old_label <- label[dead]
      abundance[old_label] <- abundance[old_label] - 1L
      if (abundance[old_label] == 0L) died_gen[old_label] <- g   # that type just went extinct

      # 2. BIRTH: accept-reject. Pick a random cell, accept it with probability w / max_w,
      #    otherwise pick again. Same result as sample(prob = w), but it does not need to
      #    look at all J cells each step. Vila's C++ code uses the same trick.
      repeat {
        parent <- sample.int(J, 1L)
        if (parent != dead && runif(1) * max_w < 1 + s * c[parent]) break
      }
      new_label <- label[parent]
      new_c     <- c[parent]

      # 3. MUTATION: c +/- 1 and a new type
      if (runif(1) < mu) {
        direction <- if (runif(1) < 0.5) 1L else -1L
        new_c     <- new_c + direction
        new_label <- next_label
        if (next_label > length(abundance)) {          # safety: grow the vectors if needed
          extra <- max_labels
          abundance <- c(abundance, integer(extra))
          born_gen  <- c(born_gen,  integer(extra))
          born_dir  <- c(born_dir,  integer(extra))
          died_gen  <- c(died_gen,  rep(NA_integer_, extra))
        }
        born_gen[new_label] <- g
        born_dir[new_label] <- direction
        next_label <- next_label + 1L
        if (1 + s * new_c > max_w) max_w <- 1 + s * new_c
      }
      label[dead] <- new_label
      c[dead]     <- new_c
      abundance[new_label] <- abundance[new_label] + 1L

      # 4. HGT: recipient takes donor's c, keeps its own label
      if (runif(1) < h) {
        recipient    <- sample.int(J, 1L)
        donor        <- sample.int(J, 1L)
        c[recipient] <- c[donor]
        # (copying an existing c can never create a new maximum, so max_w stays valid)
      }
    }

    richness[g + 1] <- sum(abundance > 0L)             # same as length(unique(label))
    mean_c[g + 1]   <- mean(c)
    if (g %% snap_every == 0) {
      k <- g / snap_every + 1
      snap <- fitness_snapshot(c, label)
      sd_c[k] <- snap[1]; between_share[k] <- snap[2]
      if (g > burn_in) {
        ab <- abundance[abundance > 0L]
        octave_sum  <- octave_sum + tabulate(floor(log2(ab)) + 1, nbins = n_octaves)
        n_oct_snaps <- n_oct_snaps + 1
      }
    }
  }

  # --- survival of new types.
  # Only types born after the burn-in AND at least T_survive generations before the end,
  # so every one of them had the full chance to reach T_survive generations.
  types     <- 2:(next_label - 1L)
  eligible  <- types[born_gen[types] > burn_in & born_gen[types] <= n_generations - T_survive]
  lifetime  <- ifelse(is.na(died_gen[eligible]), Inf, died_gen[eligible] - born_gen[eligible])
  survived  <- lifetime >= T_survive
  dir       <- born_dir[eligible]

  # --- survival curve: the same test for several thresholds.
  # For each threshold, only types born early enough to have had the full chance count.
  # (Named t_cut, not T: in R, T means TRUE.)
  born_after <- types[born_gen[types] > burn_in]
  life_all   <- ifelse(is.na(died_gen[born_after]), Inf,
                       died_gen[born_after] - born_gen[born_after])
  dir_all    <- born_dir[born_after]
  curve <- c()
  for (t_cut in T_curve) {
    ok <- born_gen[born_after] <= n_generations - t_cut
    curve[paste0("surv_all_T",  t_cut)] <- mean(life_all[ok] >= t_cut)
    curve[paste0("surv_up_T",   t_cut)] <- mean(life_all[ok & dir_all ==  1L] >= t_cut)
    curve[paste0("surv_down_T", t_cut)] <- mean(life_all[ok & dir_all == -1L] >= t_cut)
  }

  after      <- (burn_in + 2):(n_generations + 1)     # +1 because position 1 is generation 0
  snap_after <- snap_gen > burn_in
  list(summary = c(richness      = mean(richness[after]),
                   mean_c        = mean(mean_c[after]),
                   sd_c          = mean(sd_c[snap_after]),
                   between_share = mean(between_share[snap_after], na.rm = TRUE),
                   survival_all  = mean(survived),
                   survival_up   = mean(survived[dir ==  1L]),
                   survival_down = mean(survived[dir == -1L]),
                   n_new_types   = length(eligible),
                   original_lost_gen = died_gen[1],   # my Part 2 burn-in check: generation when
                   curve),                            # the starting type (label 1) went extinct
       richness_series = richness,
       fitness_series  = data.frame(generation = snap_gen, mean_c = mean_c[snap_gen + 1],
                                    sd_c = sd_c, between_share = between_share),
       final_c = c - mean(c),                           # end-of-run c, relative to the mean
       final_label = label,                             # end-of-run genotype of each individual
       octaves = octave_sum / max(n_oct_snaps, 1))      # mean number of genotypes per octave
}

# ================================================================ RUN AND SAVE
# Job k runs combination ((k-1) mod 20) + 1 for one batch of replicates.
# Seed depends only on the combination and the replicate number, so every run is
# reproducible and no two runs share a seed, whatever job or computer runs it.
run_job <- function(job) {
  combo_id <- (job - 1) %% nrow(combos) + 1
  batch    <- (job - 1) %/% nrow(combos) + 1
  reps     <- (batch - 1) * reps_per_job + seq_len(reps_per_job)
  h <- combos$h[combo_id]; s <- combos$s[combo_id]
  cat(sprintf("Job %d: combination %d (h = %g, mu = %g, s = %g), replicates %d-%d\n",
              job, combo_id, h, mu, s, min(reps), max(reps)))
  start_time <- Sys.time()
  rows <- list(); series <- list()
  for (r in reps) {
    seed <- base_seed + combo_id * 1000 + r
    out  <- simulate_hgt(J, s, mu, h, n_generations, burn_in, T_survive, T_curve, seed)
    rows[[length(rows) + 1]] <- data.frame(job = job, combo = combo_id, rep = r, seed = seed,
                                           h = h, mu = mu, s = s, as.list(out$summary))
    series[[length(series) + 1]] <- list(richness = out$richness_series,
                                          fitness  = out$fitness_series,
                                          final_c  = out$final_c,
                                          final_label = out$final_label,
                                          octaves  = out$octaves)
  }
  result   <- do.call(rbind, rows)
  run_time <- as.numeric(Sys.time() - start_time, units = "secs")
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(output_dir, sprintf("job_%03d.rds", job))
  saveRDS(list(result = result, series = series, run_time_secs = run_time,
               settings = list(J = J, n_generations = n_generations, burn_in = burn_in,
                               T_survive = T_survive, T_curve = T_curve)), file)
  cat(sprintf("Saved %s (%d runs, %.0f s)\n", file, nrow(result), run_time))
}

if (run_all) {
  n_cores <- if (.Platform$OS.type == "windows") 1 else max(1, parallel::detectCores() - 1)
  cat("Running all", n_jobs, "jobs on", n_cores, "core(s)...\n")
  invisible(parallel::mclapply(seq_len(n_jobs), run_job, mc.cores = n_cores))
} else {
  run_job(job)
}