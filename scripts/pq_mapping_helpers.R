## Epstein-Zin change-of-measure helpers.
##
## Convention:
## - RGNMM baseline matrices are estimated under real Q and can be passed
##   directly to the Epstein-Zin mapping.
## - HRR's stored pinew matrices are handled in the figure scripts as real-Q
##   matrices; they should not be passed through nominal_to_real_q again.

suppressPackageStartupMessages({
  library(haven)
})

source(file.path("scripts", "transition_parameterization.R"))

q_to_p <- function(Q, w, tol = 1e-12) {
  Q <- as.matrix(Q)
  w <- as.numeric(w)
  Q_div_w <- sweep(Q, 2, w, "/")
  s <- rowSums(Q_div_w)
  if (any(s <= tol)) {
    stop("Some rows have nearly zero normalization in Q-to-P mapping.")
  }
  Q_div_w / s
}

solve_ez_fixed_point_from_q <- function(Q, g_tilde, g_star,
                                        beta, gamma, psi,
                                        tol = 1e-8,
                                        max_iter = 100000) {
  J <- nrow(Q)
  u <- rep(1, J)
  a <- (1 - 1 / psi) / (1 - gamma)
  b <- 1 / (1 - 1 / psi)

  for (it in seq_len(max_iter)) {
    w <- as.numeric(g_star) * u^(1 / psi - gamma)
    P <- q_to_p(Q, w)
    m <- as.numeric(P %*% (as.numeric(g_tilde) * u^(1 - gamma)))
    if (any(m <= 0) || any(!is.finite(m))) {
      stop("Non-positive/non-finite fixed-point intermediate value.")
    }
    u_new <- ((1 - beta) + beta * (m^a))^b
    err <- max(abs(u_new - u))
    if (err < tol) {
      w_new <- as.numeric(g_star) * u_new^(1 / psi - gamma)
      return(list(u = u_new, w = w_new, P = q_to_p(Q, w_new),
                  converged = TRUE, iter = it, err = err))
    }
    u <- u_new
  }

  w <- as.numeric(g_star) * u^(1 / psi - gamma)
  list(u = u, w = w, P = q_to_p(Q, w),
       converged = FALSE, iter = max_iter, err = err)
}

disaster_calibration_mode <- function() {
  mode <- if (exists("DISASTER_CALIBRATION", inherits = TRUE)) {
    get("DISASTER_CALIBRATION", inherits = TRUE)
  } else {
    Sys.getenv("DISASTER_CALIBRATION", unset = "per_period")
  }
  match.arg(mode, c("per_period", "five_year_episode"))
}

disaster_calibration_tag <- function() {
  if (disaster_calibration_mode() == "five_year_episode") {
    "episode5_refpsi1p5"
  } else {
    "perperiod"
  }
}

ez_disaster_inputs <- function(n_state, p_high = 0.356, p_low = 0.085) {
  beta <- 0.99
  gamma <- 3
  g <- 0.02
  z0_high <- 1.03
  alpha_high <- 5.45
  z0_low <- 1.06
  alpha_low <- 15.18

  disaster_moment <- function(kappa, p, z0, alpha) {
    exp(-kappa * g) *
      (p * alpha / (alpha - kappa) * z0^kappa + 1 - p)
  }

  g_tilde <- rep(exp((1 - gamma) * g), n_state)
  g_tilde[1] <- disaster_moment(gamma - 1, p_low, z0_low, alpha_low)
  g_tilde[n_state] <- disaster_moment(
    gamma - 1, p_high, z0_high, alpha_high
  )

  g_star <- rep(exp(-gamma * g), n_state)
  g_star[1] <- disaster_moment(gamma, p_low, z0_low, alpha_low)
  g_star[n_state] <- disaster_moment(
    gamma, p_high, z0_high, alpha_high
  )

  list(beta = beta, gamma = gamma, g_tilde = g_tilde, g_star = g_star)
}

episode_disaster_probability <- function(P, state, p_disaster,
                                         years = 5L) {
  survival <- rep(1, nrow(P))
  survival[state] <- 1 - p_disaster

  # The current state counts as the first year of the episode. Subsequent
  # exposure depends on how often the Markov chain returns to that state.
  alive <- numeric(nrow(P))
  alive[state] <- survival[state]
  if (years > 1L) {
    transition_without_disaster <- sweep(P, 2, survival, "*")
    for (h in seq_len(years - 1L)) {
      alive <- as.numeric(alive %*% transition_without_disaster)
    }
  }
  1 - sum(alive)
}

hazard_for_episode_probability <- function(P, state, target,
                                           years = 5L) {
  objective <- function(p) {
    episode_disaster_probability(P, state, p, years) - target
  }
  uniroot(objective, interval = c(0, 1), tol = 1e-10)$root
}

calibrate_episode_disaster_hazards <- function(Q, psi = 1.5,
                                               episode_years = 5L,
                                               target_high = 0.356,
                                               target_low = 0.085,
                                               tol = 1e-7,
                                               max_iter = 50L) {
  p_high <- target_high
  p_low <- target_low

  for (it in seq_len(max_iter)) {
    ez <- ez_disaster_inputs(nrow(Q), p_high = p_high, p_low = p_low)
    sol <- solve_ez_fixed_point_from_q(
      Q, ez$g_tilde, ez$g_star,
      beta = ez$beta, gamma = ez$gamma, psi = psi
    )
    p_new <- c(
      low = hazard_for_episode_probability(
        sol$P, 1L, target_low, episode_years
      ),
      high = hazard_for_episode_probability(
        sol$P, nrow(Q), target_high, episode_years
      )
    )
    err <- max(abs(p_new - c(low = p_low, high = p_high)))
    p_low <- p_new[["low"]]
    p_high <- p_new[["high"]]
    if (err < tol) break
  }

  c(low = p_low, high = p_high, iterations = it)
}

solve_ez_from_q_with_disasters <- function(Q, psi,
                                           mode = disaster_calibration_mode(),
                                           episode_years = 5L,
                                           target_high = 0.356,
                                           target_low = 0.085,
                                           calibrated_hazards = NULL,
                                           calibration_psi = 1.5) {
  mode <- match.arg(mode, c("per_period", "five_year_episode"))
  if (mode == "five_year_episode") {
    if (is.null(calibrated_hazards)) {
      calibrated_hazards <- calibrate_episode_disaster_hazards(
        Q, psi = calibration_psi, episode_years = episode_years,
        target_high = target_high, target_low = target_low
      )
    }
    p_low <- calibrated_hazards[["low"]]
    p_high <- calibrated_hazards[["high"]]
    calibration_iter <- calibrated_hazards[["iterations"]]
  } else {
    p_low <- target_low
    p_high <- target_high
    calibration_iter <- 0L
  }

  ez <- ez_disaster_inputs(nrow(Q), p_high = p_high, p_low = p_low)
  sol <- solve_ez_fixed_point_from_q(
    Q, ez$g_tilde, ez$g_star,
    beta = ez$beta, gamma = ez$gamma, psi = psi
  )
  sol$p_high <- p_high
  sol$p_low <- p_low
  sol$episode_prob_high <- episode_disaster_probability(
    sol$P, nrow(Q), p_high, episode_years
  )
  sol$episode_prob_low <- episode_disaster_probability(
    sol$P, 1L, p_low, episode_years
  )
  sol$disaster_calibration <- mode
  sol$disaster_calibration_iter <- calibration_iter
  sol
}
