# Shared inputs and checks for the Los Angeles simulation. No fitting on source().
simulation_library_paths <- function() {
  version <- paste(R.version$major, strsplit(R.version$minor, ".", fixed = TRUE)[[1L]][1L], sep = ".")
  .libPaths(c(file.path("C:/Users/yysma/AppData/Local/R/win-library", version),
    file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", version), .libPaths()))
  invisible(.libPaths())
}

simulation_library_paths()

simulation_paths <- function(output_dir = "LA_simulated_ed/random_rw2_curves") {
  if (!file.exists("LA_simulated_ed/simulation_functions.R"))
    stop("Run the simulation scripts from the project root.")
  list(input = "Los_Angeles_discrete_none/heat_model_layout.rds",
       output = output_dir,
       inputs = file.path(output_dir, "simulation_inputs.rds"),
       manifest = file.path(output_dir, "simulation_manifest.rds"))
}

# Draw rho from the same exchangeable PC-prior table supplied to INLA.
# The table is on INLA's internal theta scale and already includes its Jacobian.
sample_exchangeable_pc_rho <- function(correlation) {
  tab <- correlation$table
  theta <- tab$theta
  density <- exp(tab$log_density - max(tab$log_density))
  interval_mass <- diff(theta) * (head(density, -1L) + tail(density, -1L)) / 2
  cdf <- c(0, cumsum(interval_mass))
  target <- stats::runif(1L, min = 0, max = tail(cdf, 1L))
  interval <- findInterval(target, cdf, rightmost.closed = TRUE)
  interval <- max(1L, min(interval, length(interval_mass)))
  fraction <- (target - cdf[interval]) / interval_mass[interval]
  theta_draw <- theta[interval] + fraction * (theta[interval + 1L] - theta[interval])
  K <- correlation$specification$K
  exp_theta <- exp(theta_draw)
  rho <- (exp_theta - 1) / (exp_theta + K - 1)
  # Keep finite-precision tail draws strictly inside the positive-definite range.
  min(max(rho, -1 / (K - 1) + 1e-10), 1 - 1e-10)
}

los_angeles_heat_inputs <- function() {
  source("shared_functions.R", local = TRUE)
  source("hri_ed_analysis.R", local = TRUE)
  inputs <- preserved_nb_inputs()
  layout <- readRDS("Los_Angeles_discrete_none/heat_model_layout.rds")
  score <- seq_along(levels(inputs$data$cluster))
  score[match(inputs$reference_cluster, levels(inputs$data$cluster))] <- -1
  inputs$cluster_profiles <- data.frame(cluster = levels(inputs$data$cluster),
    cluster_label = levels(inputs$data$cluster), vulnerability_score = score,
    true_multiplier = exp(0.20 * as.numeric(scale(score))))
  inputs$input_md5 <- unname(tools::md5sum("Los_Angeles_discrete_none/heat_model_layout.rds"))
  inputs$heat_input_md5 <- inputs$source_md5[["layout"]]
  inputs$zone_input_md5 <- inputs$source_md5[["grid"]]
  inputs$layout <- layout
  inputs
}

validate_los_angeles_simulation <- function(inputs, truth) {
  source("shared_functions.R", local = TRUE)
  source("hri_ed_analysis.R", local = TRUE)
  data <- inputs$data
  stopifnot(nrow(data) > 0L, all(is.finite(data$D2)), all(data$D2 >= 0),
    all(data$D2 == floor(data$D2)), all(data$Population > 0),
    !anyDuplicated(data[c("zip", "date")]), !anyNA(data$cluster),
    length(inputs$nonlinear_heat$grid) == 50L,
    length(inputs$nonlinear_heat$zone_levels) == 5L)
  design <- model.matrix(heat_fixed_formula(inputs$formula), data)
  stopifnot(!any(grepl("acute_heat", colnames(design))),
    ncol(design) == nlevels(data$cluster) + 12L,
    identical(inputs$reference_cluster,
      as.character(inputs$cluster_profiles$cluster[which.min(inputs$cluster_profiles$vulnerability_score)])))
  full <- make_full_heat_lincombs(data, inputs$nonlinear_heat, inputs$formula)
  stopifnot(identical(full$combinations$lincomb_id, truth$heat$lincomb_id),
    all(is.finite(truth$heat$assigned_IRR)),
    all(is.finite(truth$eta)), length(truth$eta) == nrow(data),
    max(abs(truth$expected_count - data$Population * exp(truth$eta))) < 1e-8)
  # The K=5 correlation-prior table must remain compatible with the main fit.
  saved_prior <- read.csv("Los_Angeles_discrete_none/climate_zone_added_nb_pc/correlation_pc_prior.csv")
  current_prior <- exchangeable_pc_prior(5)$table
  stopifnot(isTRUE(all.equal(current_prior, saved_prior, tolerance = 1e-12)))
  list(observations = nrow(data), ZIPs = length(unique(data$zip)), clusters = nlevels(data$cluster),
    climate_zones = length(inputs$nonlinear_heat$zone_levels), fixed_coefficients = ncol(design),
    full_heat_contrasts = nrow(full$combinations), reference_cluster = inputs$reference_cluster,
    heat_sd_f = inputs$heat_sd_f, same_main_model_terms = TRUE,
    main_five_zone_prior_table_unchanged = TRUE)
}
