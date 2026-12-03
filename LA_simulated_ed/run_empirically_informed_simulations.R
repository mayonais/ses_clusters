# Version 2: empirically informed LA curve/count simulations.
# Run from project root: Rscript --vanilla LA_simulated_ed/run_empirically_informed_simulations.R [replicates]
source("LA_simulated_ed/simulation_functions.R")
source("shared_functions.R")
source("hri_ed_analysis.R")
source("LA_simulated_ed/irr_recovery_functions.R")
suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args)) as.integer(args[[1L]]) else 5L
if (length(n_reps) != 1L || is.na(n_reps) || n_reps < 1L)
  stop("replicates must be a positive integer")

out_dir <- "LA_simulated_ed/empirically_informed_rw2_curves"
count_dir <- file.path(out_dir, "synthetic_counts")
irr_dir <- file.path(out_dir, "irr_recovery")
dir.create(count_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(irr_dir, recursive = TRUE, showWarnings = FALSE)
irr_benchmark <- check_heat_irr_benchmark()
dir.create(file.path(out_dir, "fits"), recursive = TRUE, showWarnings = FALSE)

main_fit_path <- "Los_Angeles_discrete_none/climate_zone_added_nb_pc/nbinomial_model.rds"
if (!file.exists(main_fit_path)) stop("Missing fitted LA model: ", main_fit_path)
main_fit <- readRDS(main_fit_path)
starting_model_md5 <- unname(tools::md5sum(main_fit_path))
inputs <- preserved_nb_inputs()
data_template <- inputs$data
fit_data <- main_fit$.args$data
if (!identical(as.character(data_template$zip), as.character(fit_data$zip)) ||
    !identical(as.Date(data_template$date), as.Date(fit_data$date)))
  stop("The saved main fit rows do not match preserved_nb_inputs().")

# Use posterior means from the fitted LA model as fixed generating truths.
random_names <- c("doy", "acute_heat_rw2_shared", "acute_heat_rw2_dev", "zip_id")
fixed_design <- model.matrix(heat_fixed_formula(inputs$formula), data_template)
fixed_truth <- main_fit$summary.fixed$mean[match(colnames(fixed_design),
  rownames(main_fit$summary.fixed))]
names(fixed_truth) <- colnames(fixed_design)
if (anyNA(fixed_truth)) stop("Could not align fitted fixed effects to the simulation design.")
eta <- drop(fixed_design %*% fixed_truth)
random_truth <- setNames(vector("list", length(random_names)), random_names)
for (nm in random_names) {
  z <- main_fit$summary.random[[nm]]
  ids <- if (nm == "acute_heat_rw2_dev") seq_len(nrow(z)) else as.character(z$ID)
  random_truth[[nm]] <- data.frame(ID = as.character(ids), truth = z$mean)
}
get_random <- function(name, ids) {
  tab <- random_truth[[name]]
  ans <- tab$truth[match(as.character(ids), tab$ID)]
  if (anyNA(ans)) stop("Could not align fitted random effect: ", name)
  ans
}
eta <- eta + get_random("doy", data_template$doy)
eta <- eta + get_random("acute_heat_rw2_shared", data_template$acute_heat_rw2_shared)
known_zone <- !is.na(data_template$acute_heat_rw2_dev)
dev_id <- (data_template$climate_zone_group - 1L) * length(inputs$nonlinear_heat$grid) +
  data_template$acute_heat_rw2_dev
eta[known_zone] <- eta[known_zone] + get_random("acute_heat_rw2_dev", dev_id[known_zone])
eta <- eta + get_random("zip_id", data_template$zip_id)
size_name <- grep("^size for the nbinomial", rownames(main_fit$summary.hyperpar), value = TRUE)
nb_size <- main_fit$summary.hyperpar$mean[match(size_name, rownames(main_fit$summary.hyperpar))]
if (length(nb_size) != 1L || !is.finite(nb_size) || nb_size <= 0) stop("Invalid fitted NB size.")
mu <- data_template$Population * exp(eta)
if (any(!is.finite(mu)) || any(mu <= 0)) stop("Invalid generating means.")
truth <- list(fixed = data.frame(effect = names(fixed_truth), truth = unname(fixed_truth)),
  random = random_truth, heat_grid = inputs$nonlinear_heat$grid,
  climate_zones = inputs$nonlinear_heat$zone_levels,
  source_model = normalizePath(main_fit_path), nb_size = nb_size,
  mean_expected_visits = sum(mu), generating_eta = eta)
truth_file <- file.path(out_dir, "generating_truth.rds")
if (file.exists(truth_file)) {
  stopifnot(isTRUE(all.equal(readRDS(truth_file), truth)))
} else saveRDS(truth, truth_file)
truth_shared <- get_random("acute_heat_rw2_shared", seq_along(truth$heat_grid))
truth_deviations <- matrix(get_random("acute_heat_rw2_dev",
  seq_len(length(truth$heat_grid) * length(truth$climate_zones))),
  nrow = length(truth$heat_grid), dimnames = list(NULL, truth$climate_zones))
irr_setup <- prepare_simulation_heat_irrs(inputs, truth_shared, truth_deviations)

curve_points <- function(fit, rep_id) {
  bind_rows(lapply(c("doy", "acute_heat_rw2_shared", "acute_heat_rw2_dev"), function(nm) {
    est <- fit$summary.random[[nm]]
    est_id <- if (nm == "acute_heat_rw2_dev") seq_len(nrow(est)) else as.character(est$ID)
    truth_tab <- random_truth[[nm]]
    idx <- match(as.character(est_id), truth_tab$ID)
    if (anyNA(idx)) stop("Could not align fitted curve: ", nm)
    data.frame(scenario = "original", replicate = rep_id, effect = nm,
      ID = as.character(est_id), truth = truth_tab$truth[idx], estimate = est$mean)
  }))
}

fit_one <- function(dat, rep_id) {
  model_dir <- file.path(out_dir, "fits", sprintf("rep_%03d", rep_id))
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
  inputs$data <- dat
  work_dir <- file.path(model_dir, "inla_work")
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
  stopifnot(fit$mode$mode.status == 0L, all(is.finite(fit$summary.fixed$mean)),
    all(is.finite(fit$summary.hyperpar$mean)))
  points <- curve_points(fit, rep_id)
  heat_irrs <- extract_simulation_heat_irrs(fit, irr_setup, "original", rep_id)
  rm(fit); gc(verbose = FALSE)
  root <- normalizePath(file.path(out_dir, "fits"), winslash = "/", mustWork = TRUE)
  target <- normalizePath(model_dir, winslash = "/", mustWork = TRUE)
  stopifnot(identical(target, paste0(root, "/", sprintf("rep_%03d", rep_id))))
  unlink(target, recursive = TRUE, force = TRUE)
  list(curves = points, heat_irrs = heat_irrs)
}

all_points <- vector("list", n_reps)
all_irrs <- vector("list", n_reps)
all_counts_reused <- TRUE
for (rep_id in seq_len(n_reps)) {
  seed <- 1000L + rep_id
  count_file <- file.path(count_dir, sprintf("rep_%03d.rds", rep_id))
  if (!file.exists(count_file)) {
    all_counts_reused <- FALSE
    set.seed(seed)
    counts <- stats::rnbinom(nrow(data_template), mu = mu, size = nb_size)
    saveRDS(data.frame(zip = data_template$zip, date = data_template$date, D2 = counts), count_file)
  }
  original <- data_template
  counts <- readRDS(count_file)
  stopifnot(identical(as.character(counts$zip), as.character(original$zip)),
    identical(as.Date(counts$date), as.Date(original$date)))
  original$D2 <- counts$D2
  point_cache <- file.path(out_dir, sprintf("curve_estimates_original_rep_%03d.rds", rep_id))
  replicate_inputs <- inputs
  replicate_inputs$data <- original
  signature <- simulation_irr_signature(replicate_inputs, irr_setup,
    "LA_simulated_ed/run_empirically_informed_simulations.R", starting_model_md5)
  cache_file <- file.path(irr_dir, sprintf("replicate_%03d.rds", rep_id))
  cached <- if (file.exists(cache_file)) readRDS(cache_file) else NULL
  if (!is.null(cached) && identical(cached$signature, signature)) {
    recovered <- cached$result
    message("Using verified heat-IRR cache for empirical replicate ", rep_id)
  } else {
    message("Fitting empirical replicate ", rep_id, " with complete heat-IRR contrasts")
    recovered <- fit_one(original, rep_id)
    saveRDS(list(signature = signature, result = recovered,
      synthetic_data_md5 = heat_object_md5(original[c("zip", "date", "D2")])), cache_file)
  }
  all_points[[rep_id]] <- recovered$curves
  all_irrs[[rep_id]] <- recovered$heat_irrs
  saveRDS(all_points[[rep_id]], point_cache)
  saveRDS(bind_rows(all_points[seq_len(rep_id)]), file.path(out_dir, "curve_estimates.rds"))
  rm(replicate_inputs, cached, recovered); gc(verbose = FALSE)
  message("Completed empirical replicate ", rep_id, " / ", n_reps)
}

write_simulation_heat_irr_outputs(bind_rows(all_irrs), irr_dir, truth$heat_grid,
  truth$climate_zones, n_reps, irr_benchmark, "Empirically informed", all_counts_reused)

points <- bind_rows(all_points)
points$error <- points$estimate - points$truth
per_rep <- points %>% group_by(scenario, replicate, effect) %>% summarise(
  bias = mean(error), mse = mean(error^2), .groups = "drop")
summary_metrics <- per_rep %>% group_by(scenario, effect) %>% summarise(
  bias = mean(bias), RMSE = sqrt(mean(mse)), replicates = n(), .groups = "drop")
write.csv(points, file.path(out_dir, "curve_estimates.csv"), row.names = FALSE)
write.csv(per_rep, file.path(out_dir, "replicate_bias_rmse.csv"), row.names = FALSE)
write.csv(summary_metrics, file.path(out_dir, "bias_rmse.csv"), row.names = FALSE)
write.csv(per_rep, file.path(out_dir, "replicate_recovery_metrics.csv"), row.names = FALSE)
write.csv(summary_metrics, file.path(out_dir, "recovery_summary.csv"), row.names = FALSE)
saveRDS(per_rep, file.path(out_dir, "replicate_recovery_metrics.rds"))

points$grid_id <- as.integer(points$ID)
points$panel <- points$effect
points$x <- points$grid_id
is_shared <- points$effect == "acute_heat_rw2_shared"
is_zone <- points$effect == "acute_heat_rw2_dev"
points$x[is_shared] <- truth$heat_grid[points$grid_id[is_shared]]
points$x[is_zone] <- truth$heat_grid[(points$grid_id[is_zone] - 1L) %% length(truth$heat_grid) + 1L]
points$panel[points$effect == "doy"] <- "Seasonal curve"
points$panel[is_shared] <- "Shared heat curve"
points$panel[is_zone] <- paste("Zone", truth$climate_zones[
  (points$grid_id[is_zone] - 1L) %/% length(truth$heat_grid) + 1L])
truth_lines <- points %>% distinct(effect, panel, ID, x, truth)
p <- ggplot2::ggplot() +
  ggplot2::geom_line(data = points, ggplot2::aes(x = x, y = estimate,
    colour = factor(replicate), group = interaction(replicate, panel)),
    alpha = 0.7, linewidth = 0.45) +
  ggplot2::geom_line(data = truth_lines, ggplot2::aes(x = x, y = truth, group = panel),
    colour = "black", linewidth = 0.9) +
  ggplot2::facet_wrap(~panel, scales = "free_x", ncol = 3) +
  ggplot2::labs(title = "Estimated vs. true RW2 curves: empirically informed",
    subtitle = "Black line is the fixed generating curve; colored lines are replicate estimates",
    x = "Day of year or heat-grid value", y = "Effect (log scale)", colour = "Replicate") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(file.path(out_dir, "estimated_vs_true_curves.png"), p,
  width = 11, height = 8, units = "in", dpi = 220, bg = "white")
message("Finished Version 2; wrote curve summaries and complete one-SD heat IRR recovery.")
