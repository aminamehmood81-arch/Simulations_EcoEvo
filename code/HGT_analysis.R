# HGT_analysis.R
# Author: Amina Mehmood (written with Claude)
# Combines the HPC result files (results/hgt_hpc/job_*.rds) into one table,
# checks nothing is missing, and summarises each outcome against h.
# Effect sizes follow Vila et al. (2019, Supplementary Methods): the slope of an ordinary
# least squares regression over all replicates, other parameters kept constant.
# Run from the project root:  source("code/HGT_analysis.R")
#   (local preview:  Rscript code/HGT_analysis.R local;  quick test:  ... quick)

args       <- commandArgs(trailingOnly = TRUE)
tag        <- if (length(args) > 0) args[1] else "hpc"          # "hpc", "local" or "quick"
input_dir  <- if (tag == "hpc") "results/hgt_hpc" else paste0("results/hgt_hpc_", tag)
out_tag    <- if (tag == "hpc") "" else paste0("_", tag)
files      <- sort(list.files(input_dir, pattern = "^job_\\d+\\.rds$", full.names = TRUE))
if (length(files) == 0) stop("No result files found in ", input_dir)

# ---- combine all jobs into one table ----
jobs   <- lapply(files, readRDS)
runs   <- do.call(rbind, lapply(jobs, `[[`, "result"))
series <- do.call(c, lapply(jobs, `[[`, "series"))   # per run: richness, fitness series, final c
cat(sprintf("%d job files, %d runs in total\n", length(files), nrow(runs)))

# ---- check: every (h, s) combination should have the same number of replicates ----
reps_per_combo <- table(h = runs$h, s = runs$s)
print(reps_per_combo)
if (length(unique(as.vector(reps_per_combo))) > 1)
  warning("Combinations have different numbers of replicates: some jobs may be missing or failed.")
if (any(duplicated(runs$seed))) warning("Some seeds are repeated.")

# ---- burn-in check (my Part 2 method): when did the starting species go extinct? ----
# It must be before the burn-in in every run, otherwise the start may still affect the results.
burn_in <- jobs[[1]]$settings$burn_in
cat(sprintf("Starting species lost at generation: median %.0f, max %.0f (burn-in = %d)\n",
            median(runs$original_lost_gen, na.rm = TRUE),
            max(runs$original_lost_gen, na.rm = TRUE), burn_in))
late <- is.na(runs$original_lost_gen) | runs$original_lost_gen > burn_in
cat(sprintf("Runs where the starting species was still present after the burn-in: %d of %d (%.1f%%)\n",
            sum(late), nrow(runs), 100 * mean(late)))
if (any(late))
  warning("In some runs the starting species was still present after the burn-in (see the robustness check below).")

# ---- summary: mean and standard error of each outcome, per (h, s) ----
runs$survival_gap <- runs$survival_up - runs$survival_down   # survival advantage of species born fitter

# Fitness difference between species (in c steps): the standard deviation of species mean c.
# Worked out for each snapshot as sd_c x sqrt(between_share), then averaged after the burn-in.
burn_in_used <- jobs[[1]]$settings$burn_in
runs$burn_in  <- burn_in_used
runs$between_sd <- sapply(series, function(x) {
  f <- x$fitness[x$fitness$generation > burn_in_used, ]
  mean(f$sd_c * sqrt(f$between_share), na.rm = TRUE)
})
# Rate of evolution (James's suggestion): how fast mean fitness c rises after the burn-in,
# as the slope of mean c against generation, in c steps per 1000 generations.
runs$evol_rate <- sapply(series, function(x) {
  f <- x$fitness[x$fitness$generation > burn_in_used, ]
  1000 * coef(lm(mean_c ~ generation, data = f))[["generation"]]
})
se <- function(x) sd(x) / sqrt(length(x))
outcomes <- c("richness", "evol_rate", "mean_c", "sd_c", "between_sd", "between_share", "survival_all", "survival_gap")
summary_table <- do.call(rbind, lapply(split(runs, list(runs$h, runs$s)), function(d) {
  row <- data.frame(h = d$h[1], s = d$s[1], n = nrow(d))
  for (v in outcomes) {
    row[[paste0(v, "_mean")]] <- mean(d[[v]])
    row[[paste0(v, "_se")]]   <- se(d[[v]])
  }
  row
}))
summary_table <- summary_table[order(summary_table$s, summary_table$h), ]
print(format(summary_table, digits = 3), row.names = FALSE)

# ---- effect of h: regression slope against log10(h + 0.0001), separately for s = 0 and s > 0 ----
# (log scale because h spans 0 to 0.5; 0.0001 is added so that h = 0 can be included)
effects <- do.call(rbind, lapply(sort(unique(runs$s)), function(sv) {
  d <- runs[runs$s == sv, ]
  do.call(rbind, lapply(outcomes, function(v) {
    fit <- summary(lm(d[[v]] ~ log10(d$h + 1e-4)))$coefficients[2, ]
    data.frame(s = sv, outcome = v, slope = fit[["Estimate"]], p_value = fit[["Pr(>|t|)"]])
  }))
}))
print(format(effects, digits = 3), row.names = FALSE)

# ---- key numbers for the write-up: no HGT (h = 0) vs maximum HGT, for s = 0 and s > 0 ----
h_max <- max(runs$h)
key <- do.call(rbind, lapply(sort(unique(runs$s)), function(sv) {
  do.call(rbind, lapply(c("richness", "evol_rate", "sd_c", "between_sd", "between_share",
                          "survival_all", "survival_gap"), function(v) {
    a0 <- runs[runs$s == sv & runs$h == 0, v]; a1 <- runs[runs$s == sv & runs$h == h_max, v]
    data.frame(s = sv, outcome = v, no_HGT = mean(a0), max_HGT = mean(a1),
               change_percent = 100 * (mean(a1) - mean(a0)) / abs(mean(a0)),
               p_value = t.test(a0, a1)$p.value)
  }))
}))
cat(sprintf("\nKey numbers: h = 0 vs h = %g (mean over replicates; Welch t-test)\n", h_max))
print(format(key, digits = 3), row.names = FALSE)

# ---- robustness: do the key results change without the runs where the start lingered? ----
if (any(late)) {
  keep <- !late
  robust <- do.call(rbind, lapply(sort(unique(runs$s)), function(sv) {
    do.call(rbind, lapply(c("richness", "evol_rate", "between_sd", "survival_gap"), function(v) {
      all0 <- mean(runs[runs$s == sv & runs$h == 0, v]);     all1 <- mean(runs[runs$s == sv & runs$h == h_max, v])
      k0   <- mean(runs[keep & runs$s == sv & runs$h == 0, v]); k1 <- mean(runs[keep & runs$s == sv & runs$h == h_max, v])
      data.frame(s = sv, outcome = v, all_runs_h0 = all0, all_runs_hmax = all1,
                 without_late_h0 = k0, without_late_hmax = k1)
    }))
  }))
  cat("\nRobustness check: all runs vs runs where the starting species was lost before the burn-in\n")
  print(format(robust, digits = 3), row.names = FALSE)
}

write.csv(key, paste0("results/hgt_hpc_key_numbers", out_tag, ".csv"), row.names = FALSE)
write.csv(runs,          paste0("results/hgt_hpc_runs", out_tag, ".csv"),    row.names = FALSE)
write.csv(summary_table, paste0("results/hgt_hpc_summary", out_tag, ".csv"), row.names = FALSE)
write.csv(effects,       paste0("results/hgt_hpc_effects", out_tag, ".csv"), row.names = FALSE)
saveRDS(series,          paste0("results/hgt_hpc_series", out_tag, ".rds"))
cat("Saved combined runs, summary and effect sizes to results/\n")