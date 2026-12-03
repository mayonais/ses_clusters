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
