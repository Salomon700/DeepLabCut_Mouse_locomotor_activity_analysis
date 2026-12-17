#!/usr/bin/env Rscript
# Locomotion analysis from a DeepLabCut tracking CSV (Body_center only).
# R version of mouse_locomotion_analysis.py. Base R only (no packages needed).
#
# Usage (terminal):
#   Rscript mouse_locomotion_analysis.R TRACKING.csv --fps 30 --p-cut 0.6 --bin-s 10 \
#           --arena 14 48 613 456 --outdir results_R
#   (use "--arena auto" to take the bounding box of the tracked path instead)
# or in RStudio: edit the settings block below and run the whole script.
#
# Method: Body_center points with likelihood < p_cut are set to NA; steps larger than
# jump_px are set to NA; gaps of up to max_gap frames are linearly interpolated, longer
# gaps stay NA. Distance = frame-to-frame displacement (px); speed = distance * fps.
# Mean speed = distance / valid time, where valid time = valid frames / fps.
# Central zone = the middle centre_frac of arena width and height (0.5 = 25% of area).

## ---- settings (defaults; command-line arguments override them) ----
work_dir <- "C:/Users/Solomon/Desktop/Obsidion vault/Classes/2026 Fall semester/Experimental Neuroanatomy and Neurophysiology/Final report"
csv_file <- "Resnet50_Mouse locomotor activit.csv"
fps <- 30            # frames per second (video metadata)
p_cut <- 0.6         # likelihood cutoff for Body_center (DeepLabCut default)
jump_px <- 40        # steps larger than this (px per frame) are treated as tracking errors
max_gap <- 10        # longest gap (frames) that is interpolated
bin_s <- 10          # time bin for the speed table and plot (s)
smooth_s <- 0.5      # rolling-median window for the speed shown in the trajectory plot (s)
centre_frac <- 0.5   # centre zone = middle 50% of arena width and height
arena <- c(14, 48, 613, 456)   # X0 Y0 X1 Y1 in px (measured from frame 0); NULL = bounding box of the track
sens_cuts <- c(0.3, 0.5, 0.6, 0.8)   # cutoffs for the sensitivity check
bodyparts <- c("Nose", "Body_center", "tail_base")
outdir <- "results_R"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  if (dir.exists(work_dir)) setwd(work_dir)      # RStudio / interactive use
} else {
  csv_file <- args[1]
  i <- 2
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--fps") { fps <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--p-cut") { p_cut <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--jump-px") { jump_px <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--max-gap") { max_gap <- as.integer(args[i + 1]); i <- i + 2
    } else if (a == "--bin-s") { bin_s <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--smooth-s") { smooth_s <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--centre-frac") { centre_frac <- as.numeric(args[i + 1]); i <- i + 2
    } else if (a == "--outdir") { outdir <- args[i + 1]; i <- i + 2
    } else if (a == "--arena") {
      if (args[i + 1] == "auto") { arena <- NULL; i <- i + 2
      } else { arena <- as.numeric(args[(i + 1):(i + 4)]); i <- i + 5 }
    } else stop("Unknown argument: ", a)
  }
}

## ---- read the DeepLabCut CSV (3 header rows: scorer, bodyparts, coords) ----
read_dlc <- function(path) {
  raw <- read.csv(path, header = FALSE, stringsAsFactors = FALSE)
  bp <- as.character(unlist(raw[2, ])); co <- as.character(unlist(raw[3, ]))
  dat <- raw[-(1:3), -1, drop = FALSE]
  dat <- as.data.frame(lapply(dat, as.numeric))
  names(dat) <- paste(bp[-1], co[-1], sep = ".")
  dat
}

## ---- clean the Body_center track ----
interp_short_gaps <- function(v, max_gap) {
  n <- length(v); isna <- is.na(v); out <- v
  r <- rle(isna); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  for (k in seq_along(r$values)) {
    if (!r$values[k]) next
    s <- starts[k]; e <- ends[k]
    if (s == 1 || e == n) next                 # leading/trailing gaps stay NA
    if (r$lengths[k] > max_gap) next           # long gaps stay NA
    out[s:e] <- approx(c(s - 1, e + 1), c(v[s - 1], v[e + 1]), xout = s:e)$y
  }
  out
}
clean_track <- function(df, p_cut, jump_px, max_gap) {
  x <- df$Body_center.x; y <- df$Body_center.y; lik <- df$Body_center.likelihood
  bad <- lik < p_cut; x[bad] <- NA; y[bad] <- NA
  # jump rule: step between consecutive frames larger than jump_px (both valid)
  step <- c(NA, sqrt(diff(x)^2 + diff(y)^2))
  jump <- !is.na(step) & step > jump_px
  x[jump] <- NA; y[jump] <- NA
  masked <- is.na(x)
  xi <- interp_short_gaps(x, max_gap); yi <- interp_short_gaps(y, max_gap)
  list(x = xi, y = yi, masked = masked, missing = is.na(xi) | is.na(yi), n_jump = sum(jump))
}

# rolling median of a speed trace (NA steps are bridged for smoothing, then put back)
smooth_speed <- function(s, k) {
  ok <- !is.na(s)
  if (sum(ok) < k) return(s)
  idx <- seq_along(s)
  filled <- approx(idx[ok], s[ok], xout = idx, rule = 2)$y
  out <- as.numeric(runmed(filled, k, endrule = "median"))
  out[!ok] <- NA
  out
}

## ---- main analysis ----
analyse <- function(df, fps, p_cut, jump_px, max_gap, arena, bin_s, smooth_s, centre_frac) {
  tr <- clean_track(df, p_cut, jump_px, max_gap)
  x <- tr$x; y <- tr$y; n <- length(x)
  ok <- !tr$missing                                      # valid frames
  d <- c(NA, sqrt(diff(x)^2 + diff(y)^2))                # px per frame
  d[!(ok & c(FALSE, ok[-n]))] <- NA                      # step needs this and the previous frame valid
  speed <- d * fps
  k <- 2 * floor(smooth_s * fps / 2) + 1                 # odd window length in frames
  speed_sm <- smooth_speed(speed, max(3, k))
  t <- (0:(n - 1)) / fps
  if (is.null(arena)) {
    X0 <- min(x, na.rm = TRUE); X1 <- max(x, na.rm = TRUE)
    Y0 <- min(y, na.rm = TRUE); Y1 <- max(y, na.rm = TRUE)
  } else { X0 <- arena[1]; Y0 <- arena[2]; X1 <- arena[3]; Y1 <- arena[4] }
  w <- X1 - X0; h <- Y1 - Y0; m <- (1 - centre_frac) / 2
  cz <- c(X0 + m * w, Y0 + m * h, X1 - m * w, Y1 - m * h)
  in_c <- !is.na(x) & x >= cz[1] & x <= cz[3] & y >= cz[2] & y <= cz[4]
  tot <- sum(d, na.rm = TRUE); vt <- sum(ok) / fps
  res <- list(n_frames = n, duration_s = n / fps, frames_masked = sum(tr$masked),
              pct_masked = 100 * mean(tr$masked), frames_still_missing = sum(tr$missing),
              n_jump_frames = tr$n_jump, total_distance_px = tot, valid_time_s = vt,
              mean_speed_px_s = tot / vt, centre_pct = 100 * mean(in_c[ok]),
              arena = c(X0, Y0, X1, Y1), centre_zone = cz)
  edges <- seq(0, n / fps, by = bin_s); edges <- edges[edges < n / fps]
  bins <- do.call(rbind, lapply(edges, function(a) {
    b <- min(a + bin_s, n / fps); mm <- t >= a & t < a + bin_s
    vf <- sum(ok[mm]); dist <- sum(d[mm], na.rm = TRUE); cc <- in_c[mm & ok]
    data.frame(t_start_s = a, t_end_s = b, t_mid_s = (a + b) / 2, valid_frames = vf,
               distance_px = dist, mean_speed_px_s = ifelse(vf > 0, dist / (vf / fps), NA),
               centre_pct = ifelse(length(cc) > 0, 100 * mean(cc), NA))
  }))
  list(res = res, bins = bins, x = x, y = y, d = d, speed = speed, speed_sm = speed_sm,
       ok = ok, t = t, cz = cz, ar = c(X0, Y0, X1, Y1))
}

## ---- tracking-quality tables (raw model output) ----
qc_bodyparts <- function(df, p_cut) {
  do.call(rbind, lapply(bodyparts, function(b) {
    nm <- paste0(b, ".likelihood")
    if (!(nm %in% names(df))) return(NULL)
    l <- df[[nm]]
    data.frame(bodypart = b, n_below_cutoff = sum(l < p_cut), pct_below_cutoff = 100 * mean(l < p_cut),
               median_likelihood = median(l), min_likelihood = min(l))
  }))
}
pair_dist <- function(df, a, b) {
  sqrt((df[[paste0(a, ".x")]] - df[[paste0(b, ".x")]])^2 + (df[[paste0(a, ".y")]] - df[[paste0(b, ".y")]])^2)
}
qc_skeleton <- function(df) {
  pairs <- list(c("Nose", "Body_center"), c("Body_center", "tail_base"), c("Nose", "tail_base"))
  do.call(rbind, lapply(pairs, function(p) {
    cols <- paste0(rep(p, each = 2), c(".x", ".y"))
    if (!all(cols %in% names(df))) return(NULL)
    d <- pair_dist(df, p[1], p[2])
    data.frame(pair = paste(p, collapse = " - "), median_px = median(d),
               q25_px = unname(quantile(d, 0.25)), q75_px = unname(quantile(d, 0.75)), max_px = max(d))
  }))
}

## ---- run ----
df <- read_dlc(csv_file)
out <- analyse(df, fps, p_cut, jump_px, max_gap, arena, bin_s, smooth_s, centre_frac)

sens <- do.call(rbind, lapply(sens_cuts, function(pc) {
  r <- analyse(df, fps, pc, jump_px, max_gap, arena, bin_s, smooth_s, centre_frac)$res
  data.frame(p_cut = pc, total_distance_px = r$total_distance_px, mean_speed_px_s = r$mean_speed_px_s,
             centre_pct = r$centre_pct, pct_masked = r$pct_masked, frames_still_missing = r$frames_still_missing)
}))
qc <- qc_bodyparts(df, p_cut)
skel <- qc_skeleton(df)
raw_step <- sqrt(diff(df$Body_center.x)^2 + diff(df$Body_center.y)^2)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(t_s = out$t, x_px = out$x, y_px = out$y, step_px = out$d,
                     speed_px_s = out$speed, speed_smooth_px_s = out$speed_sm,
                     valid = out$ok, likelihood = df$Body_center.likelihood),
          file.path(outdir, "per_frame.csv"), row.names = FALSE)
write.csv(out$bins, file.path(outdir, "speed_bins.csv"), row.names = FALSE)
write.csv(sens, file.path(outdir, "sensitivity.csv"), row.names = FALSE)
write.csv(qc, file.path(outdir, "qc_bodyparts.csv"), row.names = FALSE)
write.csv(skel, file.path(outdir, "qc_skeleton.csv"), row.names = FALSE)

r <- out$res
lines <- c(
  sprintf("File: %s", csv_file),
  sprintf("Settings: fps=%g, p_cut=%g, jump_px=%g, max_gap=%d, bin_s=%g, centre_frac=%g",
          fps, p_cut, jump_px, max_gap, bin_s, centre_frac),
  sprintf("Arena (px): X0=%.1f Y0=%.1f X1=%.1f Y1=%.1f%s", r$arena[1], r$arena[2], r$arena[3], r$arena[4],
          ifelse(is.null(arena), "  [bounding box of the track: approximate]", "")),
  sprintf("Centre zone (px): x %.1f-%.1f, y %.1f-%.1f", r$centre_zone[1], r$centre_zone[3],
          r$centre_zone[2], r$centre_zone[4]),
  sprintf("Frames: %d (%.1f s); masked %d (%.1f%%); still missing %d; jump frames %d",
          r$n_frames, r$duration_s, r$frames_masked, r$pct_masked, r$frames_still_missing, r$n_jump_frames),
  sprintf("Total distance: %.1f px over %.1f s valid time", r$total_distance_px, r$valid_time_s),
  sprintf("Mean speed: %.1f px/s", r$mean_speed_px_s),
  sprintf("Time in central zone: %.1f%%  (expected %.0f%% if space were used evenly)",
          r$centre_pct, 100 * centre_frac^2),
  sprintf("Largest raw Body_center step: %.1f px per frame", max(raw_step, na.rm = TRUE)),
  "", "Speed and centre time per bin:", capture.output(print(out$bins, row.names = FALSE)),
  "", "Sensitivity to the likelihood cutoff:", capture.output(print(sens, row.names = FALSE)),
  "", "Likelihood by body part (raw model output):", capture.output(print(qc, row.names = FALSE)),
  "", "Distances between body parts (px):", capture.output(print(skel, row.names = FALSE))
)
writeLines(lines, file.path(outdir, "summary.txt"))
cat(lines, sep = "\n")

## ---- figure: speed bins, trajectory coloured by speed, tracking confidence ----
cols <- if (exists("hcl.colors")) hcl.colors(100, "viridis") else rev(heat.colors(100))
sm <- out$speed_sm
rng <- range(sm, na.rm = TRUE)
idx <- cut(sm, breaks = seq(rng[1], rng[2], length.out = 101), include.lowest = TRUE, labels = FALSE)
png(file.path(outdir, "locomotion_summary.png"), width = 15, height = 4.4, units = "in", res = 200)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 1))
plot(out$bins$t_mid_s, out$bins$mean_speed_px_s, type = "b", pch = 19, col = "#1f6feb",
     ylim = c(0, max(out$bins$mean_speed_px_s, na.rm = TRUE) * 1.1),
     xlab = "Time (s)", ylab = "Mean speed (px/s)", main = sprintf("Speed in %g-s bins", bin_s))
ar <- out$ar; cz <- out$cz
plot(out$x, out$y, col = cols[idx], pch = 16, cex = 0.5, asp = 1,
     xlim = c(min(ar[1], out$x, na.rm = TRUE) - 10, max(ar[3], out$x, na.rm = TRUE) + 10),
     ylim = c(max(ar[4], out$y, na.rm = TRUE) + 10, min(ar[2], out$y, na.rm = TRUE) - 10),
     xlab = "x (px)", ylab = "y (px)", main = "Trajectory of body centre")
rect(ar[1], ar[2], ar[3], ar[4], border = "grey40")
rect(cz[1], cz[2], cz[3], cz[4], border = "black", lty = 2)
mtext(sprintf("colour = speed, %.0f to %.0f px/s (rolling median)", rng[1], rng[2]), side = 3, line = 0, cex = 0.7)
plot(out$t, df$Body_center.likelihood, type = "l", col = "grey40", ylim = c(0, 1),
     xlab = "Time (s)", ylab = "Likelihood", main = "Tracking confidence")
abline(h = p_cut, col = "red", lty = 2)
legend("bottomright", legend = sprintf("cutoff %g", p_cut), col = "red", lty = 2, bty = "n")
dev.off()