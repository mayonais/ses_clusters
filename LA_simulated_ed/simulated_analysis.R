# Fit the current model structure and use its shared IRR helpers on simulated counts.
source("LA_simulated_ed/simulation_functions.R")

analyse_simulated_heat_data <- function(output_dir = simulation_paths()$output) {
  suppressPackageStartupMessages(library(INLA))
  suppressPackageStartupMessages(library(dplyr))
  source("shared_functions.R", local = TRUE)
  source("hri_ed_analysis.R", local = TRUE)
  paths <- simulation_paths(output_dir)
  if (!file.exists(paths$inputs)) stop("Generate the Los Angeles simulation before fitting it.")
  simulation <- readRDS(paths$inputs)
  inputs <- simulation$inputs
  truth <- simulation$truth
  manifest <- simulation$manifest
  # Rebuild a compact formula environment after reading the serialized inputs;
  # source(local=TRUE) can leave the original formula bound to a transient frame.
  formula_env <- new.env(parent = .GlobalEnv)
  formula_env$precision_hyper <- list(prec = inputs$precision_prior)
  formula_env$zone_correlation_hyper <- inputs$correlation$hyper
  formula_env$n_grid <- length(inputs$nonlinear_heat$grid)
  formula_env$n_zones <- length(inputs$nonlinear_heat$zone_levels)
  inputs$formula <- stats::as.formula(paste(deparse(inputs$formula), collapse = " "),
    env = formula_env)
  stopifnot(identical(inputs$input_md5, unname(tools::md5sum(paths$input))),
    identical(manifest$shared_functions_md5, unname(tools::md5sum("shared_functions.R"))))
  checks <- validate_los_angeles_simulation(inputs, truth)
  full <- make_full_heat_lincombs(inputs$data, inputs$nonlinear_heat, inputs$formula)
  # With no cluster-specific acute-heat slopes, the heat contrast repeats for
  # every SES cluster in a given zone. Fit one linear combination per zone.
  zone_key <- ifelse(is.na(full$combinations$climate_zone), "missing",
    full$combinations$climate_zone)
  keep <- !duplicated(zone_key)
  full$combinations <- full$combinations[keep, , drop = FALSE]
  full$lincombs <- full$lincombs[keep]
  metrics <- list()
  recovery <- list()
  for (family in "nbinomial") {
    model_dir <- file.path(paths$output, family)
    dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
    signature <- heat_object_md5(list(simulation = manifest$signature,
      formula = deparse(inputs$formula), precision = inputs$precision_prior,
      correlation = inputs$correlation$specification, fixed = inputs$fixed_prior,
      family_prior = if (family == "nbinomial") inputs$family_prior else NULL,
      family = family, INLA = as.character(utils::packageVersion("INLA"))))
    model_file <- file.path(model_dir, paste0(family, "_model.rds"))
    signature_file <- file.path(model_dir, "signature.txt")
    if (file.exists(model_file)) {
      stopifnot(file.exists(signature_file), identical(readLines(signature_file), signature))
      fit <- readRDS(model_file)
      message("Using saved Los Angeles simulation ", family, " fit.")
    } else {
      message("Fitting Los Angeles simulation ", family, " model with the current main-model terms...")
      fit <- fit_inla_model(inputs, model_dir, family = family,
        lincomb = full$lincombs, save_config = FALSE)
      fit$nonlinear_heat <- inputs$nonlinear_heat
      fit$full_heat_irr <- full
      saveRDS(fit, model_file)
      writeLines(signature, signature_file)
    }
    stopifnot(fit$mode$mode.status == 0L,
      identical(fit$names.fixed, colnames(model.matrix(heat_fixed_formula(inputs$formula), inputs$data))),
      isTRUE(all.equal(as.numeric(fit$.args$E), as.numeric(inputs$data$Population))))
    for (random in fit$all.hyper$random) stopifnot(
      identical(as.character(random$hyper[[1L]]$prior), "pc.prec"),
      identical(as.numeric(random$hyper[[1L]]$param), c(1, 0.01)))
    if (family == "nbinomial") stopifnot(
      identical(as.character(fit$all.hyper$family[[1L]]$hyper[[1L]]$prior), "pc.mgamma"),
      identical(as.numeric(fit$all.hyper$family[[1L]]$hyper[[1L]]$param), 7))
    diagnostics <- summarise_zip_fit(fit, inputs$data, family, inputs$reference_cluster)
    summaries <- summarise_heat_fit(fit, full)
    cluster_results <- merge(diagnostics$clusters,
      truth$clusters[c("cluster", "cluster_label", "vulnerability_score", "assigned_IRR")],
      by = "cluster", all.x = TRUE, sort = FALSE)
    stopifnot(nrow(cluster_results) == checks$clusters, !anyNA(cluster_results$assigned_IRR))
    cluster_results$covered <- with(cluster_results, lower <= assigned_IRR & upper >= assigned_IRR)
    cluster_results$relative_error_pct <- 100 * (cluster_results$IRR / cluster_results$assigned_IRR - 1)
    heat_results <- merge(summaries$heat,
      truth$heat[c("lincomb_id", "assigned_log_IRR", "assigned_IRR")],
      by = "lincomb_id", all.x = TRUE, sort = FALSE)
    stopifnot(nrow(heat_results) == nrow(full$combinations), !anyNA(heat_results$assigned_IRR))
    heat_results$covered <- with(heat_results, IRR_lower <= assigned_IRR & IRR_upper >= assigned_IRR)
    heat_results$relative_error_pct <- 100 * (heat_results$IRR_median / heat_results$assigned_IRR - 1)
    metrics[[family]] <- diagnostics$metrics
    known <- !is.na(heat_results$climate_zone)
    # The same zone response is repeated across SES combinations; evaluate each
    # zone once when reporting heat-recovery coverage.
    unique_heat <- heat_results[!duplicated(ifelse(known, heat_results$climate_zone, "missing")), ]
    recovery[[family]] <- data.frame(family = family,
      baseline_cluster_coverage = mean(cluster_results$covered[cluster_results$cluster != inputs$reference_cluster]),
      baseline_cluster_median_absolute_error_pct = stats::median(abs(cluster_results$relative_error_pct)),
      baseline_cluster_Spearman = stats::cor(cluster_results$IRR, cluster_results$assigned_IRR, method = "spearman"),
      unique_heat_responses = nrow(unique_heat), heat_curve_coverage = mean(unique_heat$covered),
      heat_median_absolute_error_pct = stats::median(abs(unique_heat$relative_error_pct)))
    write.csv(cluster_results, file.path(model_dir, "baseline_cluster_irr_recovery.csv"), row.names = FALSE)
    write.csv(heat_results, file.path(model_dir, "heat_irr_recovery.csv"), row.names = FALSE)
    plot <- ggplot2::ggplot(cluster_results, ggplot2::aes(x = assigned_IRR, y = IRR)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0) +
      ggplot2::geom_point() + ggplot2::coord_equal() +
      ggplot2::labs(title = paste("Statewide simulated baseline cluster IRRs:", family),
        x = "Assigned conditional cluster IRR", y = "Estimated conditional cluster IRR",
        subtitle = paste("Shared vulnerability score; reference cluster", inputs$reference_cluster)) +
      ggplot2::theme_minimal(base_size = 11)
    heat_plot <- ggplot2::ggplot(unique_heat, ggplot2::aes(x = assigned_IRR, y = IRR_median)) +
      ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = IRR_lower, ymax = IRR_upper), width = 0) +
      ggplot2::geom_point() +
      ggplot2::labs(title = paste("Los Angeles simulated one-SD heat IRRs:", family),
        x = "Assigned full heat-curve IRR", y = "Posterior median full heat-curve IRR",
        subtitle = "Same INLA linear-combination marginals as the main model") +
      ggplot2::theme_minimal(base_size = 11)
    ggplot2::ggsave(file.path(model_dir, "baseline_cluster_irr_recovery.png"),
      plot = plot, width = 7, height = 6, units = "in", dpi = 220, bg = "white")
    ggplot2::ggsave(file.path(model_dir, "heat_irr_recovery.png"),
      plot = heat_plot, width = 7, height = 6, units = "in", dpi = 220, bg = "white")
    rm(fit); gc(verbose = FALSE)
    message("Completed Los Angeles simulation ", family, " model and both IRR recovery tables.")
  }
  model_metrics <- dplyr::bind_rows(metrics)
  recovered <- dplyr::bind_rows(recovery)
  write.csv(model_metrics, file.path(paths$output, "model_metrics.csv"), row.names = FALSE)
  write.csv(recovered, file.path(paths$output, "recovery_summary.csv"), row.names = FALSE)
  report <- list(status = "completed", checks = checks, simulation_signature = manifest$signature,
    metrics = model_metrics, recovery = recovered, R = R.version.string,
    INLA = as.character(utils::packageVersion("INLA")), posterior_sampling = FALSE,
    interpretation = "One exchangeable synthetic realization of the current negative-binomial model; recovery assesses the injected IRRs for this run.")
  jsonlite::write_json(report, file.path(paths$output, "validation.json"),
    auto_unbox = TRUE, pretty = TRUE, digits = 16)
  print(model_metrics)
  print(recovered)
  invisible(report)
}

if (sys.nframe() == 0L) analyse_simulated_heat_data()
