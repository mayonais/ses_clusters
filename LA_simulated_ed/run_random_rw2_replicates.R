# Five-replicate recovery run for Version 1: randomly generated RW2 truths.
# Run from project root: Rscript --vanilla LA_simulated_ed/run_random_rw2_replicates.R [replicates]
source("LA_simulated_ed/simulation_functions.R")
source("LA_simulated_ed/generating_simulated_data.R")
source("shared_functions.R")
source("hri_ed_analysis.R")
source("LA_simulated_ed/irr_recovery_functions.R")
suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args)) as.integer(args[[1L]]) else 5L
if (length(n_reps) != 1L || is.na(n_reps) || n_reps < 1L)
  stop("replicates must be a positive integer")

out_dir <- "LA_simulated_ed/random_rw2_curves"
rep_dir <- file.path(out_dir, "replicates")
irr_dir <- file.path(out_dir, "irr_recovery")
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(irr_dir, recursive = TRUE, showWarnings = FALSE)
irr_benchmark <- check_heat_irr_benchmark()
main_fit <- readRDS("Los_Angeles_discrete_none/climate_zone_added_nb_pc/nbinomial_model.rds")
starting_model_md5 <- unname(tools::md5sum(
  "Los_Angeles_discrete_none/climate_zone_added_nb_pc/nbinomial_model.rds"))
plot_inputs <- los_angeles_heat_inputs()
plot_grid <- plot_inputs$nonlinear_heat$grid
plot_zones <- plot_inputs$nonlinear_heat$zone_levels
rm(plot_inputs)

extract_curve_points <- function(fit, rep_id, truth_curves) {
  bind_rows(lapply(names(truth_curves), function(nm) {
    estimates <- fit$summary.random[[nm]]
    truth_tab <- truth_curves[[nm]]
    # INLA's grouped RW2 summary repeats the 1:50 grid ID for each zone;
    # its row order is zone-major, matching the generator's matrix vectorization.
    ids <- if (nm == "acute_heat_rw2_dev") as.character(seq_len(nrow(estimates))) else
      as.character(estimates$ID)
    index <- match(ids, truth_tab$ID)
    if (anyNA(index)) stop("Could not align simulated truth for ", nm)
    data.frame(scenario = "random_rw2", replicate = rep_id, effect = nm,
      ID = ids, truth = truth_tab$truth[index], estimate = estimates$mean)
  }))
}

fit_rep <- function(simulation, rep_id, irr_setup) {
  inputs <- simulation$inputs
  # Rebind the formula's small prior environment after generation so every
  # replicate is fitted with the current main-model hyperpriors.
  formula_env <- new.env(parent = .GlobalEnv)
  formula_env$precision_hyper <- list(prec = inputs$precision_prior)
  formula_env$zone_correlation_hyper <- inputs$correlation$hyper
  formula_env$n_grid <- length(inputs$nonlinear_heat$grid)
  formula_env$n_zones <- length(inputs$nonlinear_heat$zone_levels)
  inputs$formula <- stats::as.formula(paste(deparse(inputs$formula), collapse = " "),
    env = formula_env)
  rep_path <- file.path(rep_dir, sprintf("rep_%03d", rep_id))
  work_dir <- file.path(rep_path, "inla_work")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  start <- list(theta = main_fit$mode$theta, x = main_fit$mode$x,
    restart = TRUE, fixed = FALSE)
  fit <- INLA::inla(inputs$formula, family = "nbinomial", data = inputs$data,
    E = inputs$data$Population, control.fixed = inputs$fixed_prior,
    control.family = inputs$family_prior, control.mode = start,
    lincomb = irr_setup$full$lincombs,
    control.compute = list(dic = TRUE, waic = TRUE, config = FALSE),
    control.predictor = list(compute = TRUE), num.threads = "2:1", verbose = FALSE,
    working.directory = normalizePath(work_dir, winslash = "/", mustWork = TRUE))
  stopifnot(fit$mode$mode.status == 0L,
    identical(fit$names.fixed,
      colnames(model.matrix(heat_fixed_formula(inputs$formula), inputs$data))))
  grid <- inputs$nonlinear_heat$grid
  climate_zones <- inputs$nonlinear_heat$zone_levels
  truth <- simulation$truth
  truth_curves <- list(
    doy = data.frame(ID = as.character(truth$seasonal_days), truth = truth$seasonal),
    acute_heat_rw2_shared = data.frame(ID = as.character(seq_along(truth$shared)),
      truth = truth$shared),
    acute_heat_rw2_dev = data.frame(ID = as.character(seq_along(truth$deviations)),
      truth = as.vector(truth$deviations)))
  points <- extract_curve_points(fit, rep_id, truth_curves)
  heat_irrs <- extract_simulation_heat_irrs(fit, irr_setup, "random_rw2", rep_id)
  rm(fit); gc(verbose = FALSE)
  root <- normalizePath(rep_path, winslash = "/", mustWork = TRUE)
  target <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)
  stopifnot(identical(target, paste0(root, "/inla_work")))
  unlink(target, recursive = TRUE, force = TRUE)
  list(curves = points, heat_irrs = heat_irrs)
}

point_files <- file.path(out_dir, sprintf("curve_estimates_rep_%03d.rds", seq_len(n_reps)))
all_points <- vector("list", n_reps)
all_irrs <- vector("list", n_reps)
all_counts_reused <- TRUE
for (rep_id in seq_len(n_reps)) {
  point_file <- point_files[[rep_id]]
  rep_path <- file.path(rep_dir, sprintf("rep_%03d", rep_id))
  input_file <- file.path(rep_path, "simulation_inputs.rds")
  if (file.exists(input_file)) {
    simulation <- readRDS(input_file)
    stopifnot(identical(simulation$manifest$seed, 2000L + rep_id))
  } else {
    all_counts_reused <- FALSE
    seed <- 2000L + rep_id
    simulation <- generate_simulated_heat_data(output_dir = rep_path, seed = seed)
    saveRDS(simulation$truth, file.path(rep_path, "generating_truth.rds"))
  }
  irr_setup <- prepare_simulation_heat_irrs(simulation$inputs,
    simulation$truth$shared, simulation$truth$deviations)
  old_truth <- simulation$truth$heat
  old_zone <- ifelse(is.na(old_truth$climate_zone), "shared_only", old_truth$climate_zone)
  stopifnot(max(abs(irr_setup$truth$true_log_IRR -
    old_truth$assigned_log_IRR[match(irr_setup$truth$climate_zone, old_zone)])) < 1e-12)
  signature <- simulation_irr_signature(simulation$inputs, irr_setup,
    "LA_simulated_ed/run_random_rw2_replicates.R", starting_model_md5)
  cache_file <- file.path(irr_dir, sprintf("replicate_%03d.rds", rep_id))
  cached <- if (file.exists(cache_file)) readRDS(cache_file) else NULL
  if (!is.null(cached) && identical(cached$signature, signature)) {
    recovered <- cached$result
    message("Using verified heat-IRR cache for random replicate ", rep_id)
  } else {
    message("Fitting random replicate ", rep_id, " with complete heat-IRR contrasts")
    recovered <- fit_rep(simulation, rep_id, irr_setup)
    saveRDS(list(signature = signature, result = recovered,
      synthetic_data_md5 = heat_object_md5(simulation$inputs$data[c("zip", "date", "D2")])), cache_file)
  }
  all_points[[rep_id]] <- recovered$curves
  all_irrs[[rep_id]] <- recovered$heat_irrs
  saveRDS(all_points[[rep_id]], point_file)
  rm(simulation, cached, recovered); gc(verbose = FALSE)
  message("Completed random-RW2 replicate ", rep_id, " / ", n_reps)
}

write_simulation_heat_irr_outputs(bind_rows(all_irrs), irr_dir, plot_grid,
  plot_zones, n_reps, irr_benchmark, "Random RW2", all_counts_reused)

points <- bind_rows(all_points)
points$error <- points$estimate - points$truth
per_rep <- points %>% group_by(scenario, replicate, effect) %>% summarise(
  bias = mean(error), RMSE = sqrt(mean(error^2)), .groups = "drop")
summary_metrics <- per_rep %>% group_by(scenario, effect) %>% summarise(
  bias = mean(bias), RMSE = sqrt(mean(RMSE^2)), replicates = n(), .groups = "drop")
write.csv(points, file.path(out_dir, "curve_estimates.csv"), row.names = FALSE)
write.csv(per_rep, file.path(out_dir, "replicate_bias_rmse.csv"), row.names = FALSE)
write.csv(summary_metrics, file.path(out_dir, "bias_rmse.csv"), row.names = FALSE)

points$grid_id <- as.integer(points$ID)
points$panel <- points$effect
points$x <- points$grid_id
points$zone_id <- NA_integer_
heat_shared <- points$effect == "acute_heat_rw2_shared"
heat_zone <- points$effect == "acute_heat_rw2_dev"
points$x[heat_shared] <- plot_grid[points$grid_id[heat_shared]]
points$x[heat_zone] <- plot_grid[(points$grid_id[heat_zone] - 1L) %% length(plot_grid) + 1L]
points$panel[heat_shared] <- "Shared heat curve"
points$panel[heat_zone] <- paste("Zone", plot_zones[
  (points$grid_id[heat_zone] - 1L) %/% length(plot_grid) + 1L])
points$panel[points$effect == "doy"] <- "Seasonal curve"
truth_lines <- points %>% distinct(replicate, effect, panel, ID, x, truth)
plot <- ggplot2::ggplot() +
  ggplot2::geom_line(data = points,
    ggplot2::aes(x = x, y = estimate, colour = factor(replicate),
      group = interaction(replicate, panel)), alpha = 0.7, linewidth = 0.45) +
  ggplot2::geom_line(data = truth_lines,
    ggplot2::aes(x = x, y = truth, group = interaction(replicate, panel)),
    colour = "black", linetype = "dashed", alpha = 0.8, linewidth = 0.65) +
  ggplot2::facet_wrap(~panel, scales = "free_x", ncol = 3) +
  ggplot2::labs(title = "Random RW2 curves: estimated versus true",
    subtitle = "Black dashed lines are generating truths; colored solid lines are fitted estimates",
    x = "Day of year or heat-grid value", y = "Effect (log scale)", colour = "Replicate") +
  ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(out_dir, "estimated_vs_true_curves.png"), plot,
  width = 12, height = 7, units = "in", dpi = 220, bg = "white")
message("Finished Version 1; wrote curve summaries and complete one-SD heat IRR recovery.")
