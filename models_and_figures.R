args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
out <- args[1L]
archive <- args[2L]
options(digits = 17)
read_result <- function(path) read.csv(file.path(out, path), stringsAsFactors = FALSE)
write_result <- function(x, path) write.csv(x, file.path(out, path), row.names = FALSE, na = "")
runs <- read_result("data/runs_validated.csv")
sessions <- read_result("data/sessions_reconciled.csv")
roads <- c("MMW", "KTR", "MDR")
runs$corridor <- factor(runs$corridor, levels = roads)
sessions$corridor <- factor(sessions$corridor, levels = roads)
stopifnot(nrow(runs) == 48L, nrow(sessions) == 12L, length(unique(sessions$corridor_date)) == 6L)

estimate <- function(name, formula, data, term, cov = "OLS", reference = "t") {
  d <- model.frame(formula, data, na.action = na.fail)
  x <- model.matrix(formula, d)
  n <- nrow(x)
  k <- ncol(x)
  g <- if (cov == "CR1") length(unique(data$session)) else NA_integer_
  rank <- qr(x)$rank
  row <- data.frame(model = name, equation = paste(deparse(formula), collapse = " "), term = term,
                    n = n, parameters = k, rank = rank, clusters = g, covariance = cov, reference = reference,
                    condition_number = if (rank == k) kappa(x, exact = TRUE) else NA_real_,
                    inferential_df = NA_real_, estimate_log = NA_real_, se_log = NA_real_,
                    lower_log = NA_real_, upper_log = NA_real_, ratio = NA_real_, ratio_lower = NA_real_,
                    ratio_upper = NA_real_, p_working_model = NA_real_, status = "rank or replication insufficient")
  if (rank < k || n <= k || (cov == "CR1" && g < 2L) || !(term %in% colnames(x))) return(row)
  fit <- lm(formula, data, na.action = na.fail)
  covariance <- switch(cov, OLS = vcov(fit), HC3 = sandwich::vcovHC(fit, type = "HC3"),
                       CR1 = sandwich::vcovCL(fit, cluster = data$session, type = "HC1", cadjust = TRUE))
  v <- covariance[term, term]
  if (!is.finite(v) || v <= 0) {
    row$status <- "covariance unavailable"
    row$estimate_log <- unname(coef(fit)[term])
    row$ratio <- exp(row$estimate_log)
    return(row)
  }
  df <- if (reference == "normal") Inf else if (cov == "CR1") g - 1 else fit$df.residual
  beta <- unname(coef(fit)[term])
  se <- sqrt(v)
  limits <- beta + c(-1, 1) * qt(.975, df) * se
  row[1, c("inferential_df", "estimate_log", "se_log", "lower_log", "upper_log", "ratio", "ratio_lower",
           "ratio_upper", "p_working_model")] <- c(df, beta, se, limits, exp(beta), exp(limits),
                                                  2 * pt(abs(beta / se), df, lower.tail = FALSE))
  row$status <- "descriptive working model"
  row
}

deletion_fits <- function(name, formula, data, term, cov, fields, flagged = list()) {
  full <- estimate(name, formula, data, term, cov)
  cases <- list()
  for (field in fields) {
    for (value in unique(data[[field]])) {
      cases[[paste(field, value, sep = ":")]] <- data[[field]] == value
    }
  }
  if (length(flagged)) cases <- c(cases, flagged)
  do.call(rbind, lapply(names(cases), function(label) {
    fit <- estimate(name, formula, data[!cases[[label]], , drop = FALSE], term, cov)
    cbind(deletion = label, omitted_n = sum(cases[[label]]), change_from_full_log =
            fit$estimate_log - full$estimate_log, fit)
  }))
}

time_main <- mean_log ~ corridor + later
time_alt <- log(mean_time) ~ corridor + later
paired <- lapply(split(sessions, sessions$corridor_date), function(s) {
  a <- s[s$later == 0, ]
  b <- s[s$later == 1, ]
  stopifnot(nrow(a) == 1, nrow(b) == 1)
  delta <- b$mean_log - a$mean_log
  data.frame(corridor = a$corridor, date = a$date, later_band = b$band, morning_session = a$session,
             later_session = b$session, delta_log = delta, ratio_geometric = exp(delta),
             ratio_arithmetic = b$mean_time / a$mean_time)
})
paired <- do.call(rbind, paired)
paired_fit <- estimate("paired_date_fixed_effects", mean_log ~ corridor_date + later, sessions, "later")
stopifnot(abs(mean(paired$delta_log) - paired_fit$estimate_log) < 1e-12)
timing <- rbind(estimate("session_mean_log", time_main, sessions, "later"),
                estimate("session_log_mean", time_alt, sessions, "later"),
                estimate("session_mean_log_HC3", time_main, sessions, "later", "HC3"), paired_fit,
                estimate("historical_run_cluster_t", log(minutes) ~ corridor + later, runs, "later", "CR1"),
                estimate("historical_run_cluster_normal", log(minutes) ~ corridor + later, runs, "later", "CR1", "normal"))
prior <- read.csv(file.path(archive, "results/models/model_contrasts.csv"))
for (pair in list(c("session_mean_log", "session_meanlog"), c("session_log_mean", "session"),
                  c("historical_run_cluster_t", "run_cluster"), c("historical_run_cluster_normal", "run_cluster_normal"))) {
  a <- timing[timing$model == pair[[1L]], ]
  b <- prior[prior$model == pair[[2L]], ]
  stopifnot(max(abs(unlist(a[c("ratio", "ratio_lower", "ratio_upper")]) - unlist(b[c("effect", "lo", "hi")]))) < 1e-10)
}
write_result(timing, "models/timing_models.csv")
write_result(paired, "models/paired_days.csv")
write_result(data.frame(n = nrow(paired), average_log_difference = mean(paired$delta_log),
    ratio_from_average = exp(mean(paired$delta_log)), minimum_pair_ratio = min(paired$ratio_geometric),
    maximum_pair_ratio = max(paired$ratio_geometric)), "models/paired_day_summary.csv")
write_result(rbind(deletion_fits("session_mean_log", time_main, sessions, "later", "OLS", c("session", "corridor_date")),
                   deletion_fits("session_log_mean", time_alt, sessions, "later", "OLS", c("session", "corridor_date"))),
             "models/timing_influence.csv")
write_result(prior[grepl("^hc3_", prior$model), ], "models/historical_corridor_HC3.csv")
time_fit <- lm(time_main, sessions)
time_diagnostics <- data.frame(session = sessions$session, corridor = sessions$corridor, later = sessions$later,
    fitted = fitted(time_fit), residual = residuals(time_fit), standardized = rstandard(time_fit),
    leverage = hatvalues(time_fit), cooks_distance = cooks.distance(time_fit))
write_result(time_diagnostics, "models/timing_diagnostics.csv")
residual_groups <- lapply(split(time_diagnostics, time_diagnostics$later), function(d) {
  data.frame(band = if (d$later[1]) "Mixed later" else "Morning", n = nrow(d),
             mean_residual = mean(d$residual), residual_sd = sd(d$residual),
             residual_rms = sqrt(mean(d$residual^2)), max_leverage = max(d$leverage),
             max_cooks_distance = max(d$cooks_distance))
})
write_result(do.call(rbind, residual_groups), "models/timing_residual_summary.csv")

queue_vars <- c("queue_mean", "queue_published", "queue_max", "delay_mean")
rho_records <- list()
for (name in queue_vars) {
  for (scope in c("All", "Morning", "Mixed later")) {
    d <- if (scope == "All") sessions else sessions[sessions$later == as.integer(scope == "Mixed later"), ]
    q <- d[[name]]
    ok <- length(unique(q)) > 1L && length(unique(d$ratio)) > 1L
    estimate_rho <- if (ok) cor(q, d$ratio, method = "spearman") else NA_real_
    rho_records[[length(rho_records) + 1L]] <- data.frame(field = name, scope = scope, n = nrow(d),
        n_zero = sum(q == 0), n_positive = sum(q > 0), n_unique = length(unique(q)), rho = estimate_rho,
        status = if (ok) "descriptive association" else "constant rank")
  }
}
rho <- do.call(rbind, rho_records)
stopifnot(abs(rho$rho[rho$field == "queue_published" & rho$scope == "All"] - 0.873426293482294) < 1e-8,
          abs(rho$rho[rho$field == "queue_mean" & rho$scope == "All"] - 0.893062206192518) < 1e-8)
write_result(rho, "models/friction_spearman.csv")

support <- lapply(split(sessions, list(sessions$corridor, sessions$later)), function(d) {
  q <- d$queue_mean
  data.frame(corridor = d$corridor[1L], group = if (d$later[1L]) "Mixed later" else "Morning",
             sessions = nrow(d), zero = sum(q == 0), positive = sum(q > 0), min_queue_m = min(q),
             max_queue_m = max(q), distinct_queues = length(unique(q)),
             range_spans_zero_to_100m = any(q == 0) && any(q >= 100),
             roadwork_primary_sessions = sum(d$roadwork_primary_any), roadwork_combined_sessions = sum(d$roadwork_incident_any))
})
write_result(do.call(rbind, support), "models/friction_support.csv")
s_q <- log(ratio) ~ corridor + later + log1p(queue_mean)
r_q <- log(minutes) ~ corridor + later + log1p(queue_trip)
friction <- rbind(estimate("session_queue_mean_later_adjusted", s_q, sessions, "log1p(queue_mean)"),
                  estimate("session_queue_mean_unadjusted_for_later", log(ratio) ~ corridor + log1p(queue_mean),
                           sessions, "log1p(queue_mean)"),
                  estimate("session_queue_published_later_adjusted", log(ratio) ~ corridor + later + log1p(queue_published),
                           sessions, "log1p(queue_published)"),
                  estimate("session_queue_max_later_adjusted", log(ratio) ~ corridor + later + log1p(queue_max),
                           sessions, "log1p(queue_max)"),
                  estimate("trip_queue_later_adjusted", r_q, runs, "log1p(queue_trip)", "CR1"),
                  estimate("trip_queue_later_adjusted_normal", r_q, runs, "log1p(queue_trip)", "CR1", "normal"))
write_result(friction, "models/friction_associations.csv")
flags <- list(KTR_29_trips_7_8 = runs$corrected_run_sensitivity > 0,
              MMW_24_trip_1 = runs$session == "MMW.24.Morning" & runs$trip == 1L)
flags$both_flag_sets <- flags[[1L]] | flags[[2L]]
flags$KTR_29_trip_6 <- runs$session == "KTR.29.Evening" & runs$trip == 6L
flags$KTR_29_trip_6_and_MMW_24_trip_1 <- flags$KTR_29_trip_6 | flags$MMW_24_trip_1
flags$all_four_flagged <- flags$KTR_29_trip_6 | flags$both_flag_sets
write_result(rbind(deletion_fits("session_queue_adjusted", s_q, sessions, "log1p(queue_mean)", "OLS",
                                 c("session", "corridor_date")),
                   deletion_fits("trip_queue_adjusted", r_q, runs, "log1p(queue_trip)", "CR1",
                                 c("session", "corridor_date"), flags)), "models/friction_influence.csv")
queue_aux <- lm(log1p(queue_mean) ~ corridor + later, sessions)
write_result(data.frame(session = sessions$session, actual_log1p_queue = log1p(sessions$queue_mean),
    residual_log1p_queue = residuals(queue_aux)), "models/friction_residualized_queue.csv")
roadwork <- do.call(rbind, lapply(c("roadwork_cause", "roadwork_incident", "roadwork_published"), function(field) {
  simple <- reformulate(c("corridor", "later", field), response = "log(minutes)")
  interacted <- reformulate(c("corridor * later", field), response = "log(minutes)")
  rbind(estimate(paste0(field, "_cluster_t"), simple, runs, field, "CR1"),
        estimate(paste0(field, "_cluster_normal"), simple, runs, field, "CR1", "normal"),
        estimate(paste0(field, "_interaction_rank_check"), interacted, runs, field, "CR1"))
}))
write_result(roadwork, "models/roadwork_diagnostics.csv")
write_result(sessions[, c("corridor", "date", "band", "n", "roadwork_primary_n", "roadwork_primary_any",
                         "roadwork_incident_n", "roadwork_incident_any", "roadwork_published")], "models/roadwork_field_counts.csv")

plot_file <- function(name, height, make) {
  png(file.path(out, "figures", paste0(name, ".png")), width = 1500, height = height, res = 145)
  par(las = 1, family = "sans", col.axis = "#334155", col.lab = "#18273A", col.main = "#18273A")
  make()
  invisible(dev.off())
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
    plot(NA, xlim = c(0, 105), ylim = c(.5, 3.62), xlab = "Buffer time index (%)", ylab = "", axes = FALSE)
    abline(v = seq(0, 100, 20), h = 1:3, col = "#E2E8F0")
    axis(1, at = seq(0, 100, 20))
    axis(2, at = 3:1, labels = roads, tick = FALSE)
    j <- match(d$band, cats)
    if (intervals) segments(d$lower, y, d$upper, y, col = adjustcolor(color[j], .72), lwd = 2)
    points(x, y, pch = shape[j], col = color[j], cex = .95)
    title(title_text, line = 2.9, adj = 0, cex.main = .98)
    legend("topright", legend = cats, pch = shape, col = color, bty = "n", cex = .74)
  }
  show(boot, c("Pooled", "Morning", "Mixed later"), TRUE, "Illustrative 95% trip-bootstrap intervals", c(18, 16, 15),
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
  par(mfrow = c(2, 2), mar = c(4.3, 4.3, 2.7, 1), oma = c(0, 0, 2.8, 0))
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

capture.output(sessionInfo(), file = file.path(out, "logs", "R_session_info.txt"))
cat("Timing, friction, model validation and five figures completed.\n")
