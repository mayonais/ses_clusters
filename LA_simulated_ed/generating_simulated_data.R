# Synthetic LA counts on the main analysis design and model.
source("LA_simulated_ed/simulation_functions.R")

generate_simulated_heat_data <- function(output_dir = simulation_paths()$output, seed = 1L) {
  suppressPackageStartupMessages(library(dplyr))
  source("shared_functions.R", local = TRUE)
  source("hri_ed_analysis.R", local = TRUE)
  paths <- simulation_paths(output_dir)
  dir.create(paths$output, recursive = TRUE, showWarnings = FALSE)
  inputs <- los_angeles_heat_inputs()
  data <- inputs$data
  profiles <- inputs$cluster_profiles
  reference <- inputs$reference_cluster
  grid <- inputs$nonlinear_heat$grid
  zone_levels <- inputs$nonlinear_heat$zone_levels
  known_zone <- !is.na(inputs$nonlinear_heat$zone)
  zone_index <- match(inputs$nonlinear_heat$zone, zone_levels)
  set.seed(seed)

  # All simulated effects enter through the same design as the main model.
  cluster_effect <- log(profiles$true_multiplier)
  names(cluster_effect) <- profiles$cluster
  cluster_effect <- cluster_effect - cluster_effect[[reference]]
  chronic_effect <- 0.10
  month_effect <- c(`5` = 0, `6` = 0.10, `7` = 0.25, `8` = 0.20, `9` = 0.05, `10` = -0.05)
  weekday_effect <- setNames(c(0, 0.02, 0.01, 0, -0.01, 0.02, 0.03), levels(data$day_of_week))
  days <- sort(unique(data$doy))
  rw2_draw <- function(n, sigma) {
    if (n < 3L) return(rep(0, n))
    # Draw from the Moore-Penrose generalized inverse of the intrinsic RW2
    # precision. This matches INLA's scale.model=TRUE generalized-variance
    # scaling and sets the unpenalized constant/linear null-space components
    # to zero, instead of assigning them a boundary-condition distribution.
    D <- diff(diag(n), differences = 2L)
    Q <- crossprod(D)
    eig <- eigen(Q, symmetric = TRUE)
    keep <- eig$values > max(eig$values) * 1e-10
    scaled_basis <- sweep(eig$vectors[, keep, drop = FALSE], 2L,
      sqrt(eig$values[keep]), "/")
    marginal_variance <- rowSums(scaled_basis^2)
    scale <- exp(mean(log(pmax(marginal_variance, .Machine$double.eps))))
    drop(scaled_basis %*% stats::rnorm(sum(keep))) * sigma / sqrt(scale)
  }
  # pc.prec(1, .01) is exponential on the marginal SD, rate=-log(.01).
  draw_rw2_sd <- function() stats::rexp(1L, rate = -log(0.01))
  seasonal <- rw2_draw(length(days), draw_rw2_sd())
  shared <- rw2_draw(length(grid), draw_rw2_sd())
  # Draw the true exchangeable correlation from the same dimension-specific PC
  # prior used by the fitted grouped model, then generate zone curves jointly.
  zone_correlation_true <- sample_exchangeable_pc_rho(inputs$correlation)
  zone_correlation_matrix <- matrix(zone_correlation_true,
    nrow = length(zone_levels), ncol = length(zone_levels))
  diag(zone_correlation_matrix) <- 1
  zone_cholesky <- t(chol(zone_correlation_matrix))
  zone_sigma <- draw_rw2_sd()
  zone_innovations <- replicate(length(zone_levels), rw2_draw(length(grid), zone_sigma))
  deviations <- zone_innovations %*% t(zone_cholesky)
  colnames(deviations) <- zone_levels
  zip_effect <- stats::rnorm(length(unique(data$zip_id)), sd = draw_rw2_sd())
  heat <- shared[inputs$nonlinear_heat$observed_index]
  heat[known_zone] <- heat[known_zone] + deviations[cbind(
    inputs$nonlinear_heat$observed_index[known_zone], zone_index[known_zone])]
  eta_without_intercept <- unname(cluster_effect[as.character(data$cluster)]) +
    chronic_effect * data$chronic_heat + month_effect[as.character(data$month)] +
    weekday_effect[as.character(data$day_of_week)] + seasonal[match(data$doy, days)] +
    heat + zip_effect[data$zip_id]
  # Target a full-184-day-season equivalent rate over the retained person-days.
  target_seasonal_rate <- 14.9
  target_total <- target_seasonal_rate / (10000 * 184) * sum(data$Population)
  intercept <- log(target_total / sum(data$Population * exp(eta_without_intercept)))
  eta <- as.numeric(intercept + eta_without_intercept)
  expected_count <- data$Population * exp(eta)
  nb_size <- 0.5
  data$D2 <- stats::rnbinom(nrow(data), mu = expected_count, size = nb_size)
  inputs$data <- data

  full <- make_full_heat_lincombs(data, inputs$nonlinear_heat, inputs$formula)
  nodes <- findInterval(c(0, 1), (head(grid, -1L) + tail(grid, -1L)) / 2) + 1L
  heat_truth <- full$combinations
  heat_truth$assigned_log_IRR <- vapply(heat_truth$climate_zone, function(zone) {
    effect <- diff(shared[nodes])
    if (!is.na(zone)) effect <- effect + diff(deviations[nodes, match(zone, zone_levels)])
    as.numeric(effect)
  }, numeric(1))
  heat_truth$assigned_IRR <- exp(heat_truth$assigned_log_IRR)
  cluster_truth <- as.data.frame(profiles)
  cluster_truth$assigned_log_IRR <- unname(cluster_effect[cluster_truth$cluster])
  cluster_truth$assigned_IRR <- exp(cluster_truth$assigned_log_IRR)
  truth <- list(heat = heat_truth, clusters = cluster_truth, eta = eta,
    expected_count = expected_count, intercept = intercept, chronic_effect = chronic_effect,
    month_effect = month_effect, weekday_effect = weekday_effect, seasonal_days = days,
    seasonal = seasonal, shared = shared, deviations = deviations, zip_effect = zip_effect,
    nb_size = nb_size, target_seasonal_rate = target_seasonal_rate,
    zone_correlation_true = zone_correlation_true)
  checks <- validate_los_angeles_simulation(inputs, truth)
  manifest <- list(schema_version = 1L, seed = as.integer(seed), checks = checks,
    dates = as.character(range(data$date)), weighting = "retained LA ZIP-days",
    input_md5 = inputs$input_md5, heat_input_md5 = inputs$heat_input_md5,
    zone_input_md5 = inputs$zone_input_md5,
    shared_functions_md5 = unname(tools::md5sum("shared_functions.R")),
    score_function = "shared_functions.R::compute_vulnerability_score",
    model_structure = "main LA NB: fixed effects, seasonal/shared/zone RW2 and ZIP iid",
    random_effect_generation = "Scaled RW2 generalized-inverse draws and iid effects with pc.prec(1, 0.01) SD draws; zone curves exchangeable",
    zone_correlation_true = zone_correlation_true,
    heat_IRR_method = "make_full_heat_lincombs + summarise_heat_fit: INLA contrast marginals",
    baseline_IRR_method = "summarise_zip_fit: exp(posterior mean log IRR), marginal 95% interval",
    correlation_prior = inputs$correlation$specification, newly_generated_excess_draws = 0L)
  simulation <- list(inputs = inputs, truth = truth, manifest = manifest)
  signature <- heat_object_md5(list(data = data, truth = truth, manifest = manifest))
  manifest$signature <- signature
  simulation$manifest <- manifest
  if (file.exists(paths$manifest) && !identical(readRDS(paths$manifest)$signature, signature))
    stop("This output directory contains a different simulation; use a new output_dir.")
  saveRDS(simulation, paths$inputs)
  saveRDS(manifest, paths$manifest)
  message("Generated ", nrow(data), " daily counts for ", checks$ZIPs, " Los Angeles ZIPs; ",
    checks$clusters, " SES clusters; ", checks$climate_zones, " climate zones.")
  invisible(simulation)
}

if (sys.nframe() == 0L) generate_simulated_heat_data()
