# HGT_figure.R
# Author: Amina Mehmood (written with Claude)
# Results figure for the Part 3 microproject (four panels), made from the output of HGT_analysis.R.
#   (a, b: lines = mean over 100 replicates, shaded bands = +/- 1 SD; c: faint dots = single
#    communities, big dots = means with 95% confidence intervals)
#   a  number of species over time, no HGT vs maximum HGT (selection on); dashed = end of burn-in
#   b  mean fitness c over the whole run (all start at c = 100), selection on: no HGT vs
#      maximum HGT (controls without selection stay flat at 100 and are not drawn)
#   c  fitness difference between species (SD of species mean c) vs h, on a log axis
#      (selection on vs off; h = 0 shown at the left of the axis break)
#   d  fitness make-up of the 6 most common species in one community (selection on): each bar
#      is one species, coloured by the share of its individuals at each fitness level (c - mean)
#   e  heat maps for all species of the same example community as d, no HGT vs maximum HGT:
#      x = species ranked from least to most fit, y = fitness relative to the community mean,
#      colour = share of that species' members at that fitness (each column adds up to 100%)
#      (set e_mode <- "pooled" to pool all 100 communities instead)
# Run from the project root:  Rscript code/HGT_figure.R          (HPC results)
#   local preview:           Rscript code/HGT_figure.R local
# Output: results/hgt_results.pdf  (or results/hgt_results_local.pdf)
# (plain "-" is used in labels instead of special dash symbols, which pdf() cannot always print)

args    <- commandArgs(trailingOnly = TRUE)
tag     <- if (length(args) > 0) args[1] else "hpc"
out_tag <- if (tag == "hpc") "" else paste0("_", tag)
runs    <- read.csv(paste0("results/hgt_hpc_runs", out_tag, ".csv"))
series  <- readRDS(paste0("results/hgt_hpc_series", out_tag, ".rds"))   # same order as runs

se       <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
h_values <- sort(unique(runs$h))
h_high   <- max(h_values); s_on <- max(runs$s)
burn_in  <- runs$burn_in[1]
pick     <- function(hv, sv = s_on) which(runs$s == sv & runs$h == hv)
avg_series <- function(ids, get) rowMeans(do.call(cbind, lapply(series[ids], get)))
sd_series  <- function(ids, get) apply(do.call(cbind, lapply(series[ids], get)), 1, sd)
ribbon     <- function(x, m, s, col) {               # shaded band = mean +/- 1 SD over replicates
  polygon(c(x, rev(x)), c(m - s, rev(m + s)), col = adjustcolor(col, 0.18), border = NA)
}

# ---- colours (Okabe-Ito, colour-blind safe) ------------------------------------------------
col_none <- "#E69F00"                       # no HGT
col_high <- "#0072B2"                       # maximum HGT
col_sel  <- c(on = "black", off = "grey55") # selection on / off (control)
lab_none <- "No HGT (h = 0)"
lab_high <- paste0("HGT (h = ", h_high, ")")

pdf(paste0("results/hgt_results", out_tag, ".pdf"), width = 9, height = 11.2, pointsize = 11,
    family = "Helvetica")
layout(matrix(c(1, 1, 2, 2,
                3, 3, 4, 4,
                5, 5, 6, 6), nrow = 3, byrow = TRUE), widths = c(1, 1, 1, 1))
par(oma = c(0, 1, 0, 0), mar = c(4.5, 4.8, 2.4, 1), mgp = c(2.9, 0.6, 0), tcl = -0.3,
    las = 1, bty = "l", lwd = 0.8, cex.lab = 1.05, cex.axis = 0.9)
lab_cex <- par("cex") * par("cex.lab")            # size of axis titles drawn by plot()
panel_letter <- function(l) {                     # letter at the top-left corner of the panel
  x <- grconvertX(par("fig")[1] + 0.012, "ndc", "user")
  mtext(l, side = 3, at = x, adj = 0, line = 0.8, font = 2, cex = 1.35)
}
burn_line <- function(ytop) {
  abline(v = burn_in, lty = 2, col = "grey40")
}

# ---- a: number of species over time ---------------------------------------------------------
r_none <- avg_series(pick(0), function(x) x$richness)
r_high <- avg_series(pick(h_high), function(x) x$richness)
rs_none <- sd_series(pick(0), function(x) x$richness)
rs_high <- sd_series(pick(h_high), function(x) x$richness)
gens   <- seq_along(r_none) - 1
top    <- max(r_none + rs_none, r_high + rs_high) * 1.2
plot(NA, xlim = range(gens), ylim = c(0, top), xlab = "Generations", ylab = "Number of species")
ribbon(gens, r_none, rs_none, col_none); ribbon(gens, r_high, rs_high, col_high)
lines(gens, r_none, col = col_none, lwd = 1.2)
lines(gens, r_high, col = col_high, lwd = 1.2)
burn_line(top * 0.97)
legend("bottomright", legend = c(lab_none, lab_high), col = c(col_none, col_high), lwd = 2,
       bty = "n", cex = 0.85)
panel_letter("a")

# ---- b: mean fitness over the whole run -------------------------------------------------------
# Selection on (s = 0.1): no HGT vs maximum HGT. All communities start at c = 100.
# Without selection (s = 0) mean c stays flat at 100 with or without HGT (not drawn; see text).
g_snap <- series[[1]]$fitness$generation
mc  <- function(ids) avg_series(ids, function(x) x$fitness$mean_c)
sdc <- function(ids) sd_series(ids, function(x) x$fitness$mean_c)
b_lines <- list(list(pick(0),      col_none, 1, lab_none),        # selection on (s = s_on);
                list(pick(h_high), col_high, 1, lab_high))        # controls (s = 0) stay flat at 100
b_m <- lapply(b_lines, function(z) mc(z[[1]])); b_s <- lapply(b_lines, function(z) sdc(z[[1]]))
ylim_b <- range(100, unlist(Map(`+`, b_m, b_s)), unlist(Map(`-`, b_m, b_s)))
ylim_b <- ylim_b + c(-0.02, 0.12) * diff(ylim_b)
plot(NA, xlim = range(g_snap), ylim = ylim_b, xlab = "Generations", ylab = "Mean fitness (c)")
for (k in seq_along(b_lines)) ribbon(g_snap, b_m[[k]], b_s[[k]], b_lines[[k]][[2]])
for (k in seq_along(b_lines)) lines(g_snap, b_m[[k]], col = b_lines[[k]][[2]], lwd = 1.6,
                                    lty = b_lines[[k]][[3]])
legend("topleft", bty = "n", cex = 0.85, lwd = 1.8,
       col = sapply(b_lines, `[[`, 2), lty = sapply(b_lines, `[[`, 3),
       legend = sapply(b_lines, `[[`, 4))
panel_letter("b")

# ---- c: fitness difference between species vs h (log axis) ------------------------------------
# h = 0 cannot go on a log axis, so it is drawn half a decade to the left of 0.001, after a break.
x_pos  <- function(h) ifelse(h == 0, log10(min(h_values[h_values > 0])) - 0.6, log10(h))
x_brk  <- log10(min(h_values[h_values > 0])) - 0.3
ylim_c <- c(0, max(runs$between_sd, na.rm = TRUE) * 1.05)
plot(NA, xlim = range(x_pos(h_values)) + c(-0.15, 0.15), ylim = ylim_c, xaxt = "n",
     xlab = "HGT probability per step (h)", ylab = "Fitness difference\nbetween species")
ticks <- h_values
axis(1, at = x_pos(ticks), labels = ticks, cex.axis = 0.8, las = 2)
axis.break <- function(x) {                       # two short slashes on the x axis
  usr <- par("usr"); dy <- diff(usr[3:4]) * 0.025; dx <- diff(usr[1:2]) * 0.012
  par(xpd = NA)
  rect(x - dx, usr[3] - dy, x + dx, usr[3] + dy, col = "white", border = NA)
  segments(x - dx * 1.6 + c(0, dx), usr[3] - dy, x - dx * 0.4 + c(0, dx), usr[3] + dy)
  par(xpd = FALSE)
}
axis.break(x_brk)
# Small faint dots = the 100 single communities (shows the spread); big dots = their mean,
# with whiskers = 95% confidence interval of the mean (1.96 x SE; often hidden by the dot).
set.seed(1)                                          # same jitter every time the figure is made
for (which_s in c("off", "on")) {
  sv  <- if (which_s == "on") s_on else 0
  d   <- runs[runs$s == sv, ]
  off <- if (which_s == "on") 0.07 else -0.07
  points(x_pos(d$h) + off + runif(nrow(d), -0.035, 0.035), d$between_sd, pch = 16, cex = 0.35,
         col = adjustcolor(col_sel[which_s], 0.25))
}
for (which_s in c("off", "on")) {
  sv  <- if (which_s == "on") s_on else 0
  d   <- runs[runs$s == sv, ]
  off <- if (which_s == "on") 0.07 else -0.07
  m   <- tapply(d$between_sd, d$h, mean, na.rm = TRUE)
  ci  <- 1.96 * tapply(d$between_sd, d$h, se)
  x   <- x_pos(as.numeric(names(m))) + off
  arrows(x, m - ci, x, m + ci, angle = 90, code = 3, length = 0.02, col = col_sel[which_s], lwd = 1.1)
  pos <- x > x_brk                                 # no line across the axis break
  lines(x[pos], m[pos], col = col_sel[which_s], lwd = 1.6, lty = if (which_s == "on") 1 else 2)
  points(x, m, pch = 21, cex = 1.1, col = col_sel[which_s],
         bg = if (which_s == "on") "black" else "white")
}
legend("topright", legend = c(paste0("s = ", s_on), "s = 0"),
       col = col_sel, lty = c(1, 2), lwd = 1.6, pch = 21, pt.bg = c("black", "white"),
       bty = "n", cex = 0.85)
panel_letter("c")

# ---- d: fitness make-up of the 6 most common species (bars) ------------------------------------
# Each bar is one species; the colours show what share of its individuals sit at each fitness
# level (c relative to the community mean, rounded; beyond +/-3 grouped at the edge).
# Bars side by side show differences BETWEEN species; colours inside a bar show differences
# WITHIN a species. No HGT: one colour per bar. HGT: several colours in every bar.
levels_c <- -3:3
col_lev  <- hcl.colors(length(levels_c), "viridis")          # dark purple = -3 ... yellow = +3
make_up <- function(run_id) {
  lab  <- series[[run_id]]$final_label
  fc   <- pmin(pmax(round(series[[run_id]]$final_c), min(levels_c)), max(levels_c))
  top6 <- names(sort(table(lab), decreasing = TRUE))[1:6]
  sapply(top6, function(g) 100 * prop.table(table(factor(fc[lab == g], levels = levels_c))))
}
top6_share <- function(run_id) {                      # % of the community held by the top 6
  ab <- sort(table(series[[run_id]]$final_label), decreasing = TRUE)
  100 * sum(ab[1:6]) / sum(ab)
}
m_none <- make_up(pick(0)[1]); m_high <- make_up(pick(h_high)[1])
par(mar = c(4.5, 4.8, 2.4, 5))                                  # room for the colour key
bars <- cbind(m_none, matrix(0, length(levels_c), 1), m_high)   # empty column as a gap
bp <- barplot(bars, col = col_lev, border = "white", lwd = 0.5, space = 0.15, names.arg = rep("", 13),
              ylab = "Cells within each species (%)", ylim = c(0, 100), las = 1)
axis(1, at = bp[c(1:6, 8:13)], labels = rep(1:6, 2), tick = FALSE, line = -0.6, cex.axis = 0.85)
mtext(lab_none, side = 1, line = 1.6, at = mean(bp[1:6]),  cex = lab_cex * 0.9, font = 2, col = col_none)
mtext(lab_high, side = 1, line = 1.6, at = mean(bp[8:13]), cex = lab_cex * 0.9, font = 2, col = col_high)
mtext("Most common species in the community", side = 1, line = 2.8, cex = lab_cex)
cat(sprintf("Panel d: the six species hold %.0f%% (no HGT) and %.0f%% (HGT) of all individuals\n",
            top6_share(pick(0)[1]), top6_share(pick(h_high)[1])))
par(xpd = NA)
legend(x = max(bp) + 0.6, y = 102, legend = sub("^\\+0$", "0", sprintf("%+d", rev(levels_c))),
       fill = rev(col_lev), border = "grey50", bty = "n", cex = 0.85, title = "c - mean",
       y.intersp = 0.9)
par(xpd = FALSE)
panel_letter("d")

# ---- e: heat maps, all species in one community ----------------------------------------------
# Columns = species, sorted from lowest to highest mean fitness. Rows = fitness relative to the
# community mean (rounded to whole c steps; beyond +/-3 grouped at the edge). Colour = share of
# the species' members in that row, so every column adds up to 100%. White = no members.
# No HGT: one coloured cell per column, climbing along a diagonal (each species has one fitness).
# HGT: colour spreads up and down every column and the diagonal flattens (fitness shared).
fit_rows <- -3:3
n_bins   <- 20
heat_col <- hcl.colors(100, "YlGnBu", rev = TRUE)          # light yellow = few, dark blue = most
heat_mat <- function(ids) {
  # pool all communities: within each community, rank species by mean fitness and put them into
  # n_bins equal groups (least fit -> fittest); then, for each group, the share of its individuals
  # at each fitness level. Averaging over 100 communities removes the noise of a single snapshot.
  counts <- matrix(0, length(fit_rows), n_bins)
  for (id in ids) {
    lab <- series[[id]]$final_label
    if (length(lab) == 0) next                                  # (older preview files lack labels)
    fc  <- pmin(pmax(round(series[[id]]$final_c), min(fit_rows)), max(fit_rows))
    sp_mean <- tapply(series[[id]]$final_c, lab, mean)
    rank_p  <- (rank(sp_mean, ties.method = "first") - 0.5) / length(sp_mean)
    col_of  <- ceiling(rank_p * n_bins)[as.character(lab)]
    counts  <- counts + table(factor(fc, levels = fit_rows), factor(col_of, levels = 1:n_bins))
  }
  sweep(counts, 2, pmax(colSums(counts), 1), "/")
}
# Single community (same example community as panel d): one column per species, sorted from
# lowest to highest mean fitness; colour = share of that species' members at each fitness.
heat_mat_one <- function(run_id) {
  lab <- series[[run_id]]$final_label
  fc  <- pmin(pmax(round(series[[run_id]]$final_c), min(fit_rows)), max(fit_rows))
  sp  <- names(sort(tapply(series[[run_id]]$final_c, lab, mean)))   # least fit -> fittest
  sapply(sp, function(g) prop.table(table(factor(fc[lab == g], levels = fit_rows))))
}
e_mode <- "one"                       # "one" = the example community of panel d; "pooled" = 100 pooled
heat <- function(ids, col_title, title, show_y) {
  m <- if (e_mode == "one") heat_mat_one(ids[1]) else heat_mat(ids)
  xb <- 0:ncol(m) + 0.5                                             # one equal column per species
  image(x = xb, y = fit_rows, z = t(m), col = heat_col, zlim = c(1e-9, 1),
        xlab = "", ylab = "", axes = FALSE, useRaster = TRUE)          # raster: no white seams
  m0 <- t(m); m0[m0 > 0] <- NA                                     # paint empty cells white
  image(x = xb, y = fit_rows, z = m0, col = "white", add = TRUE, useRaster = TRUE)
  abline(h = 0, col = "grey35", lty = 2)                            # community mean
  abline(h = fit_rows[-1] - 0.5, col = "grey90", lwd = 0.4)
  box(bty = "o", col = "grey60")
  rk <- seq(0, ncol(m), by = 10)                                   # 0, 10, 20 ... from the left edge
  axis(1, at = rk + 0.5, labels = rk, cex.axis = 0.8, mgp = c(2, 0.4, 0))
  axis(2, at = fit_rows, labels = if (show_y) sub("^\\+0$", "0", sprintf("%+d", fit_rows)) else FALSE)
  mtext(title, side = 3, line = 0.2, col = col_title, font = 2, cex = lab_cex * 0.9)
  mtext("Species, ranked from least to most fit", side = 1, line = 1.9, cex = lab_cex)
  cat(sprintf("Panel e (%s): %d species\n", title, ncol(m)))
}
par(mar = c(4.2, 4.8, 2.4, 1))
heat(pick(0), col_none, lab_none, TRUE)
mtext("Fitness relative to the\ncommunity average (c - mean)", side = 2, line = 2.3,
      las = 0, cex = lab_cex)
panel_letter("e")
par(mar = c(4.2, 1.5, 2.4, 5.5))
heat(pick(h_high), col_high, lab_high, TRUE)
# colour key
usr <- par("usr"); par(xpd = NA)
kx <- usr[2] + diff(usr[1:2]) * c(0.05, 0.11)
rasterImage(as.raster(matrix(rev(heat_col), ncol = 1)), kx[1], -2.5, kx[2], 2.5, interpolate = TRUE)
rect(kx[1], -2.5, kx[2], 2.5, border = "grey60")
k_at <- seq(0, 1, by = 0.2)
segments(kx[2], -2.5 + 5 * k_at, kx[2] + diff(kx) * 0.25, -2.5 + 5 * k_at, col = "grey40")
text(kx[2], -2.5 + 5 * k_at, c("0", "0.2", "0.4", "0.6", "0.8", "1"), pos = 4, cex = 0.75)
text(mean(kx), 3.35, "Share of cells\nwithin species", cex = 0.72)
par(xpd = FALSE)

invisible(dev.off())
cat("Saved", paste0("results/hgt_results", out_tag, ".pdf"), "\n")