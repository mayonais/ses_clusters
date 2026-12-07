# Recovery of the main model's complete one-SD heat contrasts.
# Source after shared_functions.R and hri_ed_analysis.R. No fitting on source().

generating_heat_irrs <- function(grid, zone_levels, shared, deviations) {
  stopifnot(length(grid) == length(shared), all(diff(grid) > 0),
    min(grid) <= 0, max(grid) >= 1,
    is.matrix(deviations), nrow(deviations) == length(grid),
    ncol(deviations) == length(zone_levels), !anyDuplicated(zone_levels),
    all(is.finite(shared)), all(is.finite(deviations)))
  if (!is.null(colnames(deviations))) {
    stopifnot(setequal(colnames(deviations), zone_levels))
    deviations <- deviations[, match(zone_levels, colnames(deviations)), drop = FALSE]
  }
  nodes <- findInterval(c(0, 1), (head(grid, -1L) + tail(grid, -1L)) / 2) + 1L
  shared_contrast <- shared[nodes[2L]] - shared[nodes[1L]]
  zone_contrast <- deviations[nodes[2L], ] - deviations[nodes[1L], ]
  log_irr <- c(shared_contrast + zone_contrast, shared_contrast)
  data.frame(climate_zone = c(as.character(zone_levels), "shared_only"),
    true_log_IRR = as.numeric(log_irr), true_IRR = exp(as.numeric(log_irr)),
    stringsAsFactors = FALSE)
}

check_heat_irr_benchmark <- function() {
  # Known linear responses give exact contrasts. Nonzero levels must cancel,
  # and permuted matrix columns must still match their zone labels.
  grid <- seq(-2, 2, by = 0.5)
  zones <- c("20", "22", "28", "29", "30")
  slopes <- c(-0.1, 0, 0.1, 0.2, 0.3)
  deviations <- outer(grid, slopes) + matrix(rep(1:5, each = length(grid)), nrow = length(grid))
  colnames(deviations) <- zones
  permutation <- c(5L, 2L, 4L, 1L, 3L)
  observed <- generating_heat_irrs(grid, zones, 2 + 0.2 * grid,
    deviations[, permutation, drop = FALSE])
  expected <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.2)
  error <- max(abs(observed$true_log_IRR - expected))
  flat <- generating_heat_irrs(grid, zones, rep(2, length(grid)),
    matrix(rep(1:5, each = length(grid)), nrow = length(grid)))
  stopifnot(error < 1e-12, all(flat$true_IRR == 1))
  list(passed = TRUE, max_absolute_log_IRR_error = error,
    cases = "Distinct linear slopes, constant levels, permuted zones, shared-only response")
}

prepare_simulation_heat_irrs <- function(inputs, shared, deviations) {
  full <- make_full_heat_lincombs(inputs$data, inputs$nonlinear_heat, inputs$formula)
  zone_key <- ifelse(is.na(full$combinations$climate_zone), "shared_only",
    as.character(full$combinations$climate_zone))
  truth <- generating_heat_irrs(inputs$nonlinear_heat$grid,
    inputs$nonlinear_heat$zone_levels, shared, deviations)
  # Repeated SES-by-zone entries have the same heat effect: evaluate each once.
  keep <- match(truth$climate_zone, zone_key)
  keep <- keep[!is.na(keep)]
  full$combinations <- full$combinations[keep, , drop = FALSE]
  full$lincombs <- full$lincombs[keep]
  selected_zones <- zone_key[keep]
  truth <- truth[match(selected_zones, truth$climate_zone), , drop = FALSE]
  rownames(truth) <- NULL
  stopifnot(!anyDuplicated(truth$climate_zone), nrow(truth) == length(unique(zone_key)),
    length(full$lincombs) == nrow(truth), all(is.finite(truth$true_IRR)))
  list(full = full, truth = truth,
    nodes = findInterval(c(0, 1), (head(inputs$nonlinear_heat$grid, -1L) +
      tail(inputs$nonlinear_heat$grid, -1L)) / 2) + 1L)
}

simulation_irr_signature <- function(inputs, setup, runner, starting_model_md5) {
  # Export formatting does not affect the fitted numerical results.
  code <- c(runner, "LA_simulated_ed/simulation_functions.R",
    "LA_simulated_ed/generating_simulated_data.R", "shared_functions.R", "hri_ed_analysis.R")
  numeric_names <- c("generating_heat_irrs", "prepare_simulation_heat_irrs", "extract_simulation_heat_irrs")
  numeric_code <- setNames(lapply(numeric_names, function(name) {
    fun <- get(name, mode = "function")
    list(formals = deparse(formals(fun)), body = deparse(body(fun)))
  }), numeric_names)
  heat_object_md5(list(schema_version = 2L, data = inputs$data,
    formula = deparse(inputs$formula), precision = inputs$precision_prior,
    correlation = inputs$correlation$specification, fixed = inputs$fixed_prior,
    family = inputs$family_prior, heat_metadata = inputs$nonlinear_heat,
    truth = setup$truth, nodes = setup$nodes, lincombs = setup$full$lincombs,
    source_md5 = tools::md5sum(code), numeric_helpers = numeric_code,
    starting_model_md5 = starting_model_md5,
    INLA = as.character(utils::packageVersion("INLA"))))
}

extract_simulation_heat_irrs <- function(fit, setup, scenario, replicate) {
  estimated <- summarise_heat_fit(fit, setup$full)$heat
  stopifnot(identical(as.character(estimated$lincomb_id),
    as.character(setup$full$combinations$lincomb_id)))
  result <- data.frame(scenario = scenario, replicate = as.integer(replicate),
    setup$truth, IRR_median = estimated$IRR_median,
    IRR_lower = estimated$IRR_lower, IRR_upper = estimated$IRR_upper,
    P_IRR_gt_1 = estimated$P_IRR_gt_1, row.names = NULL)
  result$estimated_log_IRR <- log(result$IRR_median)
  result$log_IRR_error <- result$estimated_log_IRR - result$true_log_IRR
  result$IRR_error <- result$IRR_median - result$true_IRR
  result$relative_error_pct <- 100 * (result$IRR_median / result$true_IRR - 1)
  result$covered_95 <- result$IRR_lower <= result$true_IRR & result$true_IRR <= result$IRR_upper
  result$interval_width <- result$IRR_upper - result$IRR_lower
  numeric_fields <- vapply(result, is.numeric, logical(1))
  stopifnot(all(is.finite(as.matrix(result[numeric_fields]))),
    all(result$IRR_lower > 0), all(result$IRR_lower <= result$IRR_median),
    all(result$IRR_median <= result$IRR_upper),
    all(result$P_IRR_gt_1 >= 0 & result$P_IRR_gt_1 <= 1))
  result
}

write_simulation_heat_irr_outputs <- function(results, output_dir, grid, zone_levels,
                                             n_reps, benchmark, scenario_label,
                                             saved_counts_reused) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  expected_zones <- c(as.character(zone_levels), "shared_only")
  expected <- expand.grid(replicate = seq_len(n_reps), climate_zone = expected_zones,
    stringsAsFactors = FALSE)
  key <- paste(results$replicate, results$climate_zone)
  stopifnot(!anyDuplicated(key),
    setequal(key, paste(expected$replicate, expected$climate_zone)),
    nrow(results) == nrow(expected), isTRUE(benchmark$passed))
  results <- results[order(results$replicate, match(results$climate_zone, expected_zones)), ]
  rownames(results) <- NULL
  summary <- dplyr::summarise(dplyr::group_by(results, scenario, climate_zone),
    replicates = dplyr::n(), mean_true_IRR = mean(true_IRR),
    mean_estimated_IRR = mean(IRR_median), log_IRR_bias = mean(log_IRR_error),
    log_IRR_RMSE = sqrt(mean(log_IRR_error^2)), IRR_bias = mean(IRR_error),
    IRR_RMSE = sqrt(mean(IRR_error^2)),
    mean_relative_error_pct = mean(relative_error_pct),
    median_absolute_relative_error_pct = stats::median(abs(relative_error_pct)),
    covered_replicates = sum(covered_95), coverage_95 = mean(covered_95),
    mean_interval_width = mean(interval_width), .groups = "drop")
  summary <- summary[match(expected_zones, summary$climate_zone), ]
  write.csv(results, file.path(output_dir, "heat_irr_recovery.csv"), row.names = FALSE)
  write.csv(summary, file.path(output_dir, "heat_irr_recovery_summary.csv"), row.names = FALSE)
  # Comparison figures are generated separately by plot_irr_recovery.R.
  print(summary)
  invisible(summary)
}

# Reporting from saved curve-node estimates; no fitting or random draws.
# Bias is averaged across replicates at a fixed node, never across heat values.

curve_recovery_points <- function(points, heat) {
  required <- c("scenario", "replicate", "effect", "ID", "truth", "estimate")
  stopifnot(all(required %in% names(points)), all(is.finite(points$truth)),
    all(is.finite(points$estimate)))
  points$node <- as.integer(points$ID)
  points$climate_zone <- NA_character_
  points$x <- points$node
  shared <- points$effect == "acute_heat_rw2_shared"
  deviation <- points$effect == "acute_heat_rw2_dev"
  n_grid <- length(heat$grid)
  stopifnot(all(points$node[shared] %in% seq_len(n_grid)),
    all(points$node[deviation] %in% seq_len(n_grid * length(heat$zone_levels))))
  points$climate_zone[shared] <- "shared_only"
  points$climate_zone[deviation] <- heat$zone_levels[
    (points$node[deviation] - 1L) %/% n_grid + 1L]
  points$node[deviation] <- (points$node[deviation] - 1L) %% n_grid + 1L
  points$x[shared | deviation] <- heat$grid[points$node[shared | deviation]]
  points$error <- points$estimate - points$truth
  key <- points[c("scenario", "replicate", "effect", "climate_zone", "node")]
  stopifnot(!anyDuplicated(key))
  points
}

combined_heat_points <- function(points, heat) {
  shared <- points[points$effect == "acute_heat_rw2_shared", ]
  zone_points <- points[points$effect == "acute_heat_rw2_dev", ]
  zones <- c(heat$zone_levels, "shared_only")
  combined <- dplyr::bind_rows(lapply(zones, function(zone) {
    out <- shared[c("scenario", "replicate", "node", "x", "truth", "estimate")]
    out$climate_zone <- zone
    if (zone != "shared_only") {
      deviation <- zone_points[zone_points$climate_zone == zone, ]
      key <- function(x) paste(x$scenario, x$replicate, x$node)
      index <- match(key(out), key(deviation))
      stopifnot(!anyNA(index), nrow(out) == nrow(deviation))
      out$truth <- out$truth + deviation$truth[index]
      out$estimate <- out$estimate + deviation$estimate[index]
    }
    out
  }))
  reference_node <- findInterval(0, (head(heat$grid, -1L) + tail(heat$grid, -1L)) / 2) + 1L
  combined <- dplyr::group_by(combined, scenario, replicate, climate_zone)
  combined <- dplyr::mutate(combined,
    response_truth = truth - truth[node == reference_node],
    response_estimate = estimate - estimate[node == reference_node])
  combined <- dplyr::ungroup(combined)
  combined$error <- combined$estimate - combined$truth
  combined$response_error <- combined$response_estimate - combined$response_truth
  observed_zone <- ifelse(is.na(heat$zone), "shared_only", as.character(heat$zone))
  observed <- table(factor(observed_zone, levels = zones),
    factor(heat$observed_index, levels = seq_along(heat$grid)))
  combined$observed_zip_days <- as.numeric(observed[cbind(
    match(combined$climate_zone, zones), combined$node)])
  stopifnot(nrow(combined) == nrow(shared) * length(zones),
    !anyDuplicated(combined[c("scenario", "replicate", "climate_zone", "node")]),
    all(combined$error[combined$climate_zone == "shared_only"] == shared$error),
    all(combined$response_error[combined$node == reference_node] == 0))
  combined
}

write_curve_recovery_outputs <- function(points, output_dir, heat, label) {
  points <- curve_recovery_points(points, heat)
  per_rep <- dplyr::summarise(dplyr::group_by(points, scenario, replicate, effect),
    RMSE = sqrt(mean(error^2)), .groups = "drop")
  summary <- dplyr::summarise(dplyr::group_by(per_rep, scenario, effect),
    RMSE = sqrt(mean(RMSE^2)), replicates = dplyr::n(), .groups = "drop")
  pointwise <- dplyr::summarise(dplyr::group_by(points,
    scenario, effect, climate_zone, node, x),
    mean_truth = mean(truth), mean_estimate = mean(estimate),
    bias = mean(error), bias_MCSE = stats::sd(error) / sqrt(dplyr::n()),
    RMSE = sqrt(mean(error^2)), replicates = dplyr::n(), .groups = "drop")
  # Retain the established CSV paths for compatibility, but remove their
  # aggregate signed-bias columns. Pointwise bias has its own explicit table.
  write.csv(per_rep, file.path(output_dir, "replicate_bias_rmse.csv"), row.names = FALSE)
  write.csv(summary, file.path(output_dir, "bias_rmse.csv"), row.names = FALSE)
  write.csv(pointwise, file.path(output_dir, "pointwise_curve_bias.csv"), row.names = FALSE)
  # Version 2 also has these established aliases.
  if (file.exists(file.path(output_dir, "recovery_summary.csv"))) {
    write.csv(summary, file.path(output_dir, "recovery_summary.csv"), row.names = FALSE)
    write.csv(per_rep, file.path(output_dir, "replicate_recovery_metrics.csv"), row.names = FALSE)
    saveRDS(per_rep, file.path(output_dir, "replicate_recovery_metrics.rds"))
  }

  combined <- combined_heat_points(points, heat)
  combined_bias <- dplyr::summarise(dplyr::group_by(combined,
    scenario, climate_zone, node, x),
    mean_truth = mean(truth), mean_estimate = mean(estimate),
    bias = mean(error), bias_MCSE = stats::sd(error) / sqrt(dplyr::n()),
    RMSE = sqrt(mean(error^2)),
    response_bias = mean(response_error),
    response_bias_MCSE = stats::sd(response_error) / sqrt(dplyr::n()),
    response_RMSE = sqrt(mean(response_error^2)),
    observed_zip_days = dplyr::first(observed_zip_days),
    replicates = dplyr::n(), .groups = "drop")
  combined_rmse <- dplyr::summarise(dplyr::group_by(combined, scenario, climate_zone),
    RMSE_full_grid = sqrt(mean(error^2)),
    RMSE_observed_heat = sqrt(stats::weighted.mean(error^2, observed_zip_days)),
    response_RMSE_full_grid = sqrt(mean(response_error^2)),
    response_RMSE_observed_heat = sqrt(stats::weighted.mean(response_error^2, observed_zip_days)),
    replicates = dplyr::n_distinct(replicate), grid_nodes = dplyr::n_distinct(node),
    observed_zip_days_per_replicate = sum(observed_zip_days) / replicates,
    .groups = "drop")
  write.csv(combined, file.path(output_dir, "combined_curve_estimates.csv"), row.names = FALSE)
  write.csv(combined_bias, file.path(output_dir, "pointwise_combined_curve_bias.csv"), row.names = FALSE)
  write.csv(combined_rmse, file.path(output_dir, "combined_curve_rmse.csv"), row.names = FALSE)

  zones <- c(heat$zone_levels, "shared_only")
  combined$zone_label <- factor(combined$climate_zone, levels = zones,
    labels = c(paste("Zone", heat$zone_levels), "Shared only (unassigned ZIPs)"))
  for (response in c(FALSE, TRUE)) {
    plot_points <- combined
    if (response) {
      plot_points$truth <- plot_points$response_truth
      plot_points$estimate <- plot_points$response_estimate
    }
    truth_lines <- dplyr::distinct(plot_points, replicate, zone_label, node, x, truth)
    p <- ggplot2::ggplot() +
      ggplot2::geom_line(data = truth_lines, ggplot2::aes(x, truth,
        group = interaction(replicate, zone_label)), colour = "black",
        linetype = "dashed", linewidth = 0.7, alpha = 0.7) +
      ggplot2::geom_line(data = plot_points, ggplot2::aes(x, estimate,
        colour = factor(replicate), group = interaction(replicate, zone_label)),
        linewidth = 0.5, alpha = 0.8) +
      ggplot2::facet_wrap(~zone_label, ncol = 3, scales = "free_y") +
      ggplot2::labs(title = paste0(label, ": ", if (response)
        "combined heat response relative to zero heat" else "combined shared and climate-zone curves"),
        subtitle = "Black dashed: generating truth; colored solid: replicate estimates; y ranges vary by panel",
        x = "ZIP-centered heat (county-wide SD units)",
        y = if (response) "Log-rate contrast from heat = 0" else "Combined log-rate effect",
        colour = "Replicate") +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(legend.position = "bottom", plot.title.position = "plot")
    filename <- if (response) "combined_heat_response_from_zero.png" else "combined_estimated_vs_true_curves.png"
    ggplot2::ggsave(file.path(output_dir, filename), p,
      width = 12, height = 7.5, units = "in", dpi = 220, bg = "white")
  }
  print(summary)
  print(combined_rmse)
  invisible(list(component_rmse = summary, combined_rmse = combined_rmse))
}
