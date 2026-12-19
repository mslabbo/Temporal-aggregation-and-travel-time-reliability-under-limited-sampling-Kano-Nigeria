args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
input <- args[[1L]]
output <- args[[2L]]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
read_result <- function(path) read.csv(file.path(input, path), stringsAsFactors = FALSE)
runs <- read_result("data/runs_validated.csv")
sessions <- read_result("data/sessions_reconciled.csv")
roads <- c("MMW", "KTR", "MDR")
sessions$corridor <- factor(sessions$corridor, levels = roads)
time_fit <- lm(mean_log ~ corridor + later, sessions)
plot_file <- function(name, height, make) {
  width_in <- 6.3
  height_in <- width_in * height / 1500
  for (ext in c("pdf", "png", "tiff")) {
    target <- file.path(output, paste0(name, ".", ext))
    if (ext == "pdf") pdf(target, width = width_in, height = height_in, pointsize = 11.8,
                           family = "Helvetica", useDingbats = FALSE)
    if (ext == "png") png(target, width = width_in, height = height_in, units = "in", res = 360, pointsize = 11.8)
    if (ext == "tiff") tiff(target, width = width_in, height = height_in, units = "in", res = 360,
                            pointsize = 11.8, compression = "lzw")
    par(las = 1, family = "sans", col.axis = "#334155", col.lab = "#18273A", col.main = "#18273A")
    make()
    dev.off()
  }
}
palette <- c(Morning = "#3C6B9C", Midday = "#A95819", Evening = "#27786E")
plot_file("figure_1_observed_runs", 900, function() {
  par(mar = c(4.3, 12, 5, 1.5))
  y <- rev(seq_len(nrow(sessions)))
  plot(NA, xlim = c(0, 25), ylim = range(y) + c(-.5, .5), axes = FALSE,
       xlab = "Travel time per run (minutes)", ylab = "")
  abline(v = seq(0, 25, 5), h = y, col = "#E2E8F0", lty = 1)
  axis(1, at = seq(0, 25, 5))
  axis(2, at = y, labels = sessions$label, tick = FALSE, cex.axis = .81)
  points(runs$minutes, y[match(runs$session, sessions$session)],
         pch = c(Morning = 16, Midday = 17, Evening = 15)[runs$period],
         col = adjustcolor(palette[runs$period], alpha.f = .79), cex = 1.08)
  title("Observed travel times by survey session", adj = 0, line = 3.05)
  mtext("48 recorded runs across 12 sessions", side = 3, line = 1.65, adj = 0, cex = .88)
  legend("topright", legend = names(palette), pch = c(16, 17, 15), col = palette, horiz = TRUE, bty = "n", cex = .78)
})

plot_file("figure_2_bti_and_uncertainty", 770, function() {
  boot <- subset(read_result("tables/trip_bootstrap.csv"), metric == "bti")
  values <- read_result("tables/period_descriptive.csv")
  par(mfrow = c(1, 2), mar = c(4.7, 4.8, 5.15, 1.4), oma = c(0, 0, 2, 0))
  show <- function(d, cats, intervals, title_text, shape, color) {
    y <- (4 - match(d$corridor, roads)) + c(-.18, 0, .18)[match(d$band, cats)]
    x <- if (intervals) d$estimate else d$bti
    plot(NA, xlim = c(0, 105), ylim = c(.5, 4.28), xlab = "Buffer time index (%)", ylab = "", axes = FALSE)
    abline(v = seq(0, 100, 20), h = 1:3, col = "#E2E8F0")
    axis(1, at = seq(0, 100, 20))
    axis(2, at = 3:1, labels = roads, tick = FALSE)
    j <- match(d$band, cats)
    if (intervals) segments(d$lower, y, d$upper, y, col = adjustcolor(color[j], .72), lwd = 2)
    points(x, y, pch = shape[j], col = color[j], cex = .95)
    title(title_text, line = 2.9, adj = 0, cex.main = .98)
    legend("top", legend = cats, pch = shape, col = color, bty = "n", horiz = TRUE,
           x.intersp = .55, cex = .69)
  }
  show(boot, c("Pooled", "Morning", "Mixed later"), TRUE, "95% trip-bootstrap intervals", c(18, 16, 15),
       c("#243C54", palette["Morning"], "#77488A"))
  show(values[values$band %in% names(palette), ], names(palette), FALSE, "Observed bands", c(16, 17, 15), palette)
  mtext("Mixed later combines midday and evening", outer = TRUE, side = 3, line = .12, font = 2, cex = 1)
})

plot_file("figure_3_queue", 800, function() {
  par(mar = c(4.6, 5, 4.9, 2))
  clr <- c(MMW = "#3C6B9C", KTR = "#A95819", MDR = "#27786E")
  plot(NA, xlim = c(-5, 520), ylim = c(.95, 3.33), xlab = "Mean of recorded queue entries (m)",
       ylab = "Session mean / observed Free reference", axes = FALSE)
  abline(h = seq(1, 3, .5), col = "#E2E8F0")
  axis(1, at = seq(0, 500, 100)); axis(2, at = seq(1, 3, .5))
  points(sessions$queue_mean, sessions$ratio, pch = ifelse(sessions$later, 17, 16),
         col = clr[as.character(sessions$corridor)], cex = 1.21)
  title("Queue entries and travel time by session", adj = 0, line = 2.8)
  mtext("Circles = morning. Triangles = mixed later. Each point is one observed session.", side = 3, adj = 0, line = 1.2, cex = .81)
  legend("topright", legend = roads, col = clr, pch = 15, horiz = TRUE, bty = "n", cex = .81)
})

plot_file("figure_4_empirical_tail", 760, function() {
  d <- read_result("figures/figure_4_data.csv")
  par(mar = c(4.4, 5.1, 4.9, 1.7))
  plot(NA, xlim = c(1, 4.4), ylim = c(0, 6.2), xlab = "Runs per empirical resample", ylab = "95% interval width for P95 (minutes)", axes = FALSE)
  abline(h = 0:6, col = "#E2E8F0")
  axis(1, at = 1:4, labels = c(16, 32, 64, 128)); axis(2, at = 0:6)
  for (i in seq_along(roads)) {
    x <- d[d$corridor == roads[i], ]
    lines(seq_len(nrow(x)), x$width, type = "b", pch = c(16, 17, 15)[i], col = palette[i], lwd = 2)
  }
  title("Empirical resampling and upper-tail precision", adj = 0, line = 2.85)
  mtext("Each curve reuses its corridor's 16 recorded durations. Widths are conditional on that sample.",
        side = 3, adj = 0, line = 1.25, cex = .81)
  legend("topright", legend = roads, col = palette, pch = c(16, 17, 15), lty = 1, bty = "n", horiz = TRUE, cex = .78)
})

plot_file("time_model_diagnostics", 950, function() {
  par(mfrow = c(2, 2), mar = c(4.3, 5.2, 2.7, 1), oma = c(0, 0, 2.8, 0))
  for (choice in c(1, 2, 3, 4)) {
    plot(time_fit, which = choice, id.n = 0, col = "#3C6B9C", pch = 19, sub.caption = "")
  }
  mtext("Session-level log travel-time diagnostics", outer = TRUE, side = 3, font = 2, line = 1)
})

plot_file("figure_s1_flagged_sensitivity", 790, function() {
  d <- read_result("tables/flagged_sensitivity.csv")
  ids <- unique(d$scenario)
  labels <- c("All trips", "KTR 7 and 8", "MMW 1", "KTR 7 and 8 + MMW 1", "KTR 6", "KTR 6 + MMW 1", "All four flagged")
  stopifnot(length(ids) == length(labels))
  par(mar = c(4.7, 13, 4.3, 1.8))
  y <- rev(seq_along(ids))
  plot(NA, xlim = c(25, 78), ylim = c(.5, 7.85), xlab = "Pooled buffer time index (%)", ylab = "", axes = FALSE)
  abline(v = seq(30, 75, 5), h = y, col = "#E2E8F0")
  axis(1, at = seq(30, 75, 5)); axis(2, at = y, labels = labels, tick = FALSE, cex.axis = .82)
  for (i in seq_along(roads)) {
    s <- d[d$corridor == roads[i], ]
    points(s$bti, y[match(s$scenario, ids)] + c(-.16, 0, .16)[i], col = palette[i], pch = c(16, 17, 15)[i])
  }
  title("Sensitivity to flagged timing records", adj = 0, line = 2.6)
  legend("topright", legend = roads, col = palette, pch = c(16, 17, 15), horiz = TRUE, bty = "n", cex = .8)
})

