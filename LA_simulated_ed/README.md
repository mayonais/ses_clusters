# Los Angeles simulated ED model validation

The retained result folders are:

- `random_rw2_curves/`: five random RW2 curve/count simulations, fit with the LA negative-binomial INLA model.
- `empirically_informed_rw2_curves/`: five synthetic count datasets generated from fixed posterior-mean effects from the fitted LA model, then fit with the same model.

Each retained version has `bias_rmse.csv`, `replicate_bias_rmse.csv`, `curve_estimates.csv`, and `estimated_vs_true_curves.png` for recovery of the individual curves. The two legacy `bias_rmse` filenames now contain **RMSE only**. Aggregate signed curve bias is omitted because centering can force cancellation across heat values.

`pointwise_curve_bias.csv` gives bias at each fixed heat node (or seasonal day), averaged across replicates, with each replicate compared to its own truth. Zone deviations are kept separate by zone. The table also gives pointwise RMSE and Monte Carlo standard errors of bias; five replicates provide only a descriptive check.

Combined shared-plus-zone recovery is evaluated within each replicate before taking errors:

- `combined_curve_estimates.csv`: true and fitted `f(x) + g_z(x)` at all 50 heat nodes, plus contrasts relative to the node nearest zero. Unassigned ZIPs use the shared curve only.
- `combined_curve_rmse.csv`: combined-curve RMSE over the full grid and weighted by observed ZIP-day heat frequencies within each response group. Both also appear for the contrast relative to zero heat. The observed frequencies are those of the retained LA design, not population weights.
- `pointwise_combined_curve_bias.csv`: bias and RMSE across replicates at each heat value, including the contrast relative to zero, with no averaging of signed errors over heat.
- `combined_estimated_vs_true_curves.png` and `combined_heat_response_from_zero.png`: combined curve levels and heat-response contrasts, respectively.

The reporting functions are in the existing `irr_recovery_functions.R`. Both full simulation runners call `write_curve_recovery_outputs()` after fitting; this function also accepts the saved curve estimates and heat-grid metadata when recomputing summaries in an R session.

The separate component RMSEs remain substantial: shared/zone RMSEs are 0.8640/0.8275 in the random runs and 1.0376/1.0381 in the empirically informed runs. Adding the shared and zone curves reduces full-grid RMSE to 0.1069–0.5671 and 0.0908–0.5164 across assigned zones, respectively. Recovery remains uneven, and the shared-only response retains the large shared-curve error. These outputs do not establish uniformly accurate heat-response recovery.

Both versions also evaluate the complete one-SD heat IRR, using the same nearest-grid endpoints and INLA linear-combination marginals as the main analysis. This includes the shared curve and each zone deviation together. There are six distinct contrasts per replicate: zones 20, 22, 28, 29 and 30, plus the shared-only response for ZIPs without an assigned zone. Repeated SES-by-zone rows are evaluated once because their heat contrasts are identical.

New results are written under `irr_recovery/` in each version's folder:

- `heat_irr_recovery.csv`: true IRRs, posterior medians, 95% credible intervals, posterior probabilities, errors and interval inclusion for each replicate and response.
- `heat_irr_recovery_summary.csv`: bias and RMSE on both IRR and log-IRR scales, relative errors and interval coverage by response.
- `heat_irr_recovery_comparison.png`: presentation figure with readable square panels, a complete shared-only label, and the same x/y range within each panel. Generate both versions with `Rscript --vanilla LA_simulated_ed/plot_irr_recovery.R`; this reads the exported CSVs and does not refit models.
- `replicate_001.rds` through `replicate_005.rds`: compact signature-checked recovery caches for the default five replicates; additional requested replicates receive matching filenames.

The companion [results report](../latex_documentation/results.pdf), with [LaTeX source](../latex_documentation/results.tex), contains main-model, prior-sensitivity, data-check, and simulation results, including the numeric component, combined-curve, and IRR summaries and their interpretation. The simulation section of the methods document contains evaluation definitions and procedures. Assigned-zone log-IRR RMSEs are 0.0241–0.2853 (random) and 0.0842–0.2059 (empirically informed). Shared-only log-IRR RMSEs are 0.4223 and 0.4981. For the latter, the true IRR is 1.8663 and the average fitted median is 3.0416; median absolute relative error is 50.8%.

The existing synthetic counts are reused. Older curve-only caches do not contain the joint contrast uncertainty, so the first run with IRR recovery refits each dataset. It then updates the curve summaries from the same fits and saves compact IRR caches. Later runs reuse caches only when their data, generating truth, model, priors, numerical code and INLA version match. Changes limited to the IRR table-export helper do not invalidate the numerical caches. The real-data model and cluster assignments are not refitted by these scripts.

The inexpensive contrast and completeness checks remain inside the R code. Optional JSON run specifications, execution records, logs and the initial duplicate plot are not retained or generated by the repeated IRR workflows.

Coverage with five replicates can only change in steps of 20 percentage points. It is a descriptive interval-inclusion check, not a precise calibration estimate. These simulations still do not test suppressed-count reconstruction.

Version 1 draws scaled RW2 effects from the generalized inverse with `pc.prec(1, 0.01)` SD draws and exchangeable climate-zone correlation. Since the intrinsic RW2 precision has no proper prior for its linear null-space component, the generator sets that component to zero. The fitted model remains unchanged.

The large component errors are predominantly opposing linear trends. In the empirically informed runs, a centered linear trend accounts for 99.0–99.8% of shared-curve squared error; shared errors and mean zone errors have correlations from -0.9990 to -0.9950. Moving a centered straight line from the shared curve to every zone curve preserves their sums, sum-to-zero constraints, and RW2 penalties. Unassigned ZIPs provide information that distinguishes this allocation, but contribute only three ZIPs, 367 ZIP-days, and 24.5 expected visits under the empirical truth. Zone 20 has 449 ZIP-days and 42.0 expected visits. This explains why good separate-component recovery cannot be assumed and why some complete IRRs also remain uncertain.

The CSV findings from the earlier generating-data and arithmetic checks are retained in `recovery_checks/`. Those checks reconstructed predictors and truth indexing for all ten datasets and reproduced the five empirical count datasets exactly from seeds 1001–1005. The standalone checker scripts were removed; these saved findings do not independently verify INLA's posterior approximation or establish that every main-model IRR is well calibrated.

Run Version 1 with `run_random_rw2_replicates.R`, or Version 2 with `run_empirically_informed_simulations.R`, from the project root. Both scripts accept an optional replicate count and default to five.
