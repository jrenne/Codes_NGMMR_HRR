script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
root<-normalizePath(file.path(dirname(script),'..'))
audit_dir<-file.path(root,'inputs')
output_dir<-file.path(root,'results/historical_inference')
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)

episodes <- read.csv(file.path(audit_dir, "historical_episodes.csv"))
episodes <- subset(episodes, high & barro_coverage)
joint <- episodes$joint
duration <- episodes$duration
log_severity <- episodes$log_z
countries <- unique(episodes$country)
country_id <- match(episodes$country, countries)
log_min <- min(log_severity[joint])
gamma <- 3
n_joint <- sum(joint)

# For a given Pareto endpoint, the MLE of the inverse shape is
# mean(log Z) - log(z0). Evaluate the ratio in that parameterization to
# handle both infinite third moments and the limiting shape of infinity.
ratio <- function(p, inverse_shape, log_z0) {
  retention <- pmax(0, 1 - gamma * inverse_shape)
  retention / ((1 - p) * retention + p * exp(gamma * log_z0))
}

fit <- function(weights) {
  total_duration <- sum(weights * duration)
  if (total_duration == 0) {
    return(c(overlap = NA_real_, mean_log_z = NA_real_))
  }
  overlap <- sum(weights[joint] * duration[joint]) / total_duration
  if (sum(weights[joint]) == 0) {
    # With zero fitted overlap, the mixture has no loss and its ratio is one.
    return(c(overlap = overlap, mean_log_z = NA_real_))
  }
  mean_log_z <- weighted.mean(log_severity[joint], weights[joint])
  c(overlap = overlap, mean_log_z = mean_log_z)
}

point <- fit(rep(1, nrow(episodes)))
overlap <- unname(point["overlap"])
mean_log_z <- unname(point["mean_log_z"])
shape <- 1 / (mean_log_z - log_min)
reference <- ratio(overlap, 1 / shape, log_min)
published_overlap <- .356
published_log_z0 <- log(1.03)
published <- ratio(published_overlap, 1 / 5.45, published_log_z0)
stopifnot(nrow(episodes) == 92, n_joint == 25, length(countries) == 16,
          sum(duration) == 329, sum(duration[joint]) == 117,
          all(log_severity[joint] > 0), all(log_severity[!joint] == 0),
          round(exp(log_min), 2) == 1.03, round(shape, 2) == 5.45,
          round(100 * overlap, 1) == 35.6, round(published, 3) == .663)

draw_weights <- function(id, n) {
  tabulate(sample.int(n, n, replace = TRUE), nbins = n)[id]
}

# Move blocks of years jointly across countries, keeping each episode
# intact and assigning it to the midpoint of its calendar span.
historical <- readRDS(file.path(audit_dir, "historical_annual_data.rds"))
years <- seq.int(min(historical$year), max(historical$year))
midpoint <- floor((episodes$first + episodes$last) / 2)
year_id <- match(midpoint, years)
n_years <- length(years)
stopifnot(!anyNA(year_id))

calendar_weights <- function(block_length) {
  starts <- sample.int(n_years, ceiling(n_years / block_length), replace = TRUE)
  blocks <- outer(seq_len(block_length) - 1L, starts - 1L, "+")
  sampled_years <- (as.vector(blocks)[seq_len(n_years)] %% n_years) + 1L
  tabulate(sampled_years, nbins = n_years)[year_id]
}

interval <- function(x, level = .95) {
  tail <- (1 - level) / 2
  unname(quantile(x, c(tail, 1 - tail), na.rm = TRUE))
}

run_bootstrap <- function(scheme, sample_weights, n_draws = 49999L) {
  draws <- replicate(n_draws, fit(sample_weights()))
  p <- draws["overlap", ]
  mu <- draws["mean_log_z", ]
  no_loss <- !is.na(p) & p == 0
  inv_shape <- pmax(0, mu - log_min)
  r_at_one <- ratio(p, mu, 0)
  r_at_min <- ratio(p, inv_shape, log_min)
  r_at_one[no_loss] <- r_at_min[no_loss] <- 1
  stopifnot(all(r_at_one <= r_at_min + 1e-12, na.rm = TRUE))
  p_ci <- interval(p)
  shape_ci <- interval(1 / inv_shape)
  r_at_min_ci <- interval(r_at_min)

  # Every admissible endpoint belongs to [1, min(Z)]. The ratio increases
  # with the endpoint when the inverse shape is refitted. Project the
  # percentile intervals over that support, avoiding a bootstrap of min(Z).
  results <- data.frame(
    scheme, n_draws, no_episodes = sum(is.na(p)), no_joint_episodes = sum(no_loss),
    overlap_lo = p_ci[1], overlap_hi = p_ci[2],
    shape_lo_at_sample_min = shape_ci[1], shape_hi_at_sample_min = shape_ci[2],
    ratio_lo_at_sample_min = r_at_min_ci[1], ratio_hi_at_sample_min = r_at_min_ci[2],
    ratio_lo_unknown_endpoint = interval(r_at_one)[1],
    ratio_hi_unknown_endpoint = r_at_min_ci[2],
    infinite_moment_share_at_sample_min = mean(r_at_min == 0, na.rm = TRUE),
    infinite_moment_share_at_one = mean(r_at_one == 0, na.rm = TRUE)
  )
  # One-at-a-time diagnostics use the same draws and hold the other
  # component at its full-sample estimate. Shape requires a joint loss.
  overlap_only <- interval(ratio(p, 1 / shape, log_min))
  severity_only <- c(interval(ratio(overlap, mu, 0))[1],
                     interval(ratio(overlap, inv_shape, log_min))[2])
  diagnostics <- data.frame(
    scheme, severity_draws = sum(!is.na(mu)),
    overlap_only_lo = overlap_only[1], overlap_only_hi = overlap_only[2],
    severity_only_lo = severity_only[1], severity_only_hi = severity_only[2]
  )
  list(intervals = results, diagnostics = diagnostics, overlap_975 = interval(p, .975))
}

set.seed(20261117)
bootstraps <- list(
  iid = run_bootstrap("iid_episodes", function() draw_weights(seq_along(joint), length(joint))),
  country = run_bootstrap("country", function() draw_weights(country_id, length(countries))),
  run_bootstrap("calendar_10y", function() calendar_weights(10)),
  run_bootstrap("calendar_20y", function() calendar_weights(20)),
  run_bootstrap("calendar_30y", function() calendar_weights(30)),
  run_bootstrap("country_and_calendar_20y", function() {
    draw_weights(country_id, length(countries)) * calendar_weights(20)
  })
)
results <- do.call(rbind, lapply(bootstraps, `[[`, "intervals"))
diagnostics <- do.call(rbind, lapply(bootstraps, `[[`, "diagnostics"))

# Likelihood inference conditional on n iid Pareto losses. The minimum
# log excess and the sum of the remaining spacings give independent pivots.
spacing_sum <- sum(log_severity[joint] - log_min)
shape_pivot <- function(level) {
  tail <- (1 - level) / 2
  qchisq(c(tail, 1 - tail), 2 * (n_joint - 1)) / (2 * spacing_sum)
}

pareto_projection <- function(level, p_limits) {
  # Both independent pivots cover with probability sqrt(level).
  limits <- shape_pivot(sqrt(level))
  max_minimum_pivot <- qexp(sqrt(level))
  min_log_endpoint <- max(0, log_min - max_minimum_pivot / (n_joint * limits[2]))
  # The third moment is decreasing in shape along the lower endpoint
  # of the region here, since max_minimum_pivot/n_joint < 1.
  stopifnot(max_minimum_pivot / n_joint < 1)
  c(ratio(p_limits[2], 1 / limits[1], log_min),
    ratio(p_limits[1], 1 / limits[2], min_log_endpoint))
}

iid_shape_ci <- shape_pivot(.95)
wald_shape_ci <- shape * exp(qnorm(c(.025, .975)) / sqrt(n_joint))
stopifnot(published_log_z0 <= log_min)
fixed_endpoint_sum <- sum(log_severity[joint] - published_log_z0)
fixed_endpoint_shape <- n_joint / fixed_endpoint_sum
fixed_endpoint_shape_ci <- qchisq(c(.025, .975), 2 * n_joint) / (2 * fixed_endpoint_sum)
fixed_endpoint_ci <- ratio(published_overlap, 1 / fixed_endpoint_shape_ci, published_log_z0)

country_overlap_975 <- bootstraps$country$overlap_975
fixed_overlap_ci <- pareto_projection(.95, rep(published_overlap, 2))
joint_projection_ci <- pareto_projection(.975, country_overlap_975)
likelihood <- data.frame(
  method = c("log_wald_shape", "exact_pareto_shape", "pareto_projection_overlap_fixed",
             "bonferroni_projection_country_overlap", "exact_shape_endpoint_fixed",
             "exact_risk_factor_overlap_and_endpoint_fixed"),
  parameter = c("shape", "shape", "risk_factor", "risk_factor", "shape", "risk_factor"),
  estimate = c(shape, shape, ratio(published_overlap, 1 / shape, log_min), reference,
               fixed_endpoint_shape, ratio(published_overlap, 1 / fixed_endpoint_shape, published_log_z0)),
  lo = c(wald_shape_ci[1], iid_shape_ci[1], fixed_overlap_ci[1], joint_projection_ci[1],
         fixed_endpoint_shape_ci[1], fixed_endpoint_ci[1]),
  hi = c(wald_shape_ci[2], iid_shape_ci[2], fixed_overlap_ci[2], joint_projection_ci[2],
         fixed_endpoint_shape_ci[2], fixed_endpoint_ci[2]),
  overlap_lo = c(NA, NA, published_overlap, country_overlap_975[1], NA, published_overlap),
  overlap_hi = c(NA, NA, published_overlap, country_overlap_975[2], NA, published_overlap)
)
estimates <- data.frame(
  episodes = nrow(episodes), n_joint, countries = length(countries),
  overlap, overlap_numerator = sum(duration[joint]), overlap_denominator = sum(duration),
  first_joint_midpoint = min(midpoint[joint]), last_joint_midpoint = max(midpoint[joint]),
  z0 = exp(log_min), shape, ratio = reference, ratio_published_inputs = published,
  iid_shape_lo = iid_shape_ci[1], iid_shape_hi = iid_shape_ci[2]
)
write.csv(estimates, file.path(output_dir, "point_estimates.csv"), row.names = FALSE)
write.csv(results, file.path(output_dir, "bootstrap_intervals.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(output_dir, "component_diagnostics.csv"), row.names = FALSE)
write.csv(likelihood, file.path(output_dir, "likelihood_intervals.csv"), row.names = FALSE)
print(estimates, row.names = FALSE)
print(results, row.names = FALSE)
print(likelihood, row.names = FALSE)
