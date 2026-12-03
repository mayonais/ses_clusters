# Plot the saved IRR recovery tables without refitting either simulation.
# Rscript --vanilla LA_simulated_ed/plot_irr_recovery.R [random|empirical]
source("LA_simulated_ed/simulation_functions.R")
suppressPackageStartupMessages(library(ggplot2))

versions <- c(random = "random_rw2_curves", empirical = "empirically_informed_rw2_curves")
titles <- c(random = "Random RW2 curves", empirical = "Empirically informed curves")
args <- commandArgs(trailingOnly = TRUE)
selected <- if (length(args)) args else names(versions)
if (any(!selected %in% names(versions))) stop("Choose random, empirical, or omit arguments for both.")

for (version in selected) {
  folder <- file.path("LA_simulated_ed", versions[[version]], "irr_recovery")
  data <- read.csv(file.path(folder, "heat_irr_recovery.csv"), stringsAsFactors = FALSE)
  zones <- c("20", "22", "28", "29", "30", "shared_only")
  labels <- c(paste("Zone", zones[1:5]), "Shared only\n(unassigned ZIPs)")
  data$zone_label <- factor(data$climate_zone, levels = zones, labels = labels)
  stopifnot(!anyNA(data$zone_label), all(is.finite(as.matrix(data[c(
    "true_IRR", "IRR_median", "IRR_lower", "IRR_upper")]))), all(data$IRR_lower > 0))
  # Give each facet the same x/y bounds, preserving a 45-degree identity line
  # while allowing the assigned-zone panels to show their smaller errors.
  bounds <- do.call(rbind, lapply(levels(data$zone_label), function(label) {
    part <- data[data$zone_label == label, ]
    limits <- range(c(part$true_IRR, part$IRR_lower, part$IRR_upper))
    data.frame(zone_label = factor(label, levels = levels(data$zone_label)),
      x = limits, y = limits)
  }))
  n_reps <- length(unique(data$replicate))
  caption <- sprintf("%d replicates per response. Axes use logarithmic scales; ranges vary by panel.", n_reps)
  if (n_reps < 50L) caption <- paste(caption, "Coverage remains a descriptive check.")
  plot <- ggplot(data, aes(x = true_IRR, y = IRR_median, colour = factor(replicate))) +
    geom_blank(data = bounds, aes(x = x, y = y), inherit.aes = FALSE) +
    geom_abline(intercept = 0, slope = 1, colour = "grey45", linetype = "dashed") +
    geom_errorbar(aes(ymin = IRR_lower, ymax = IRR_upper), width = 0, linewidth = 0.45) +
    geom_point(size = 2) + facet_wrap(~zone_label, ncol = 3, scales = "free") +
    scale_x_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_number(accuracy = 0.01)) +
    scale_y_log10(breaks = scales::breaks_log(n = 4), labels = scales::label_number(accuracy = 0.01)) +
    labs(title = paste(titles[[version]], ": one-SD heat IRR recovery", sep = ""),
      subtitle = "Posterior medians and 95% credible intervals; dashed line shows exact recovery",
      x = "True IRR", y = "Estimated IRR", colour = "Replicate", caption = caption) +
    theme_minimal(base_size = 11) +
    theme(aspect.ratio = 1, legend.position = "bottom", plot.title.position = "plot",
      strip.text = element_text(size = 11), panel.spacing = grid::unit(1, "lines"))
  output <- file.path(folder, "heat_irr_recovery_comparison.png")
  ggsave(output, plot, width = 11, height = 9, units = "in", dpi = 220, bg = "white")
  message("Saved ", output)
}
