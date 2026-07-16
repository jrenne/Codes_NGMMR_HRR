## Real risk-neutral transition matrix used in the paper.

source(file.path("scripts", "hrr_model_bins.R"))

hrr_zero_pattern <- function() {
  amatrix_hrr_101(rep(0.05, 6)) > 0
}

full_transition_pattern <- function(n_state = 8L) {
  matrix(TRUE, n_state, n_state)
}

extended_pi_grid <- function(n_state = 8L) {
  if (n_state != 8L) stop("The paper uses the eight-state HRR grid.")
  c(-2, seq(-0.5, 4.5, by = 1), 6)
}

nominal_to_real_q <- function(Qn, pi_values_pct) {
  inflation <- exp(pi_values_pct / 100)
  diag(as.vector(1 / (Qn %*% inflation))) %*%
    Qn %*% diag(as.vector(inflation))
}

real_to_nominal_q <- function(Qr, pi_values_pct) {
  inflation <- exp(pi_values_pct / 100)
  unnormalized <- sweep(Qr, 2, inflation, "/")
  unnormalized / rowSums(unnormalized)
}

stable_softmax <- function(x) {
  ex <- exp(x - max(x))
  ex / sum(ex)
}

scale_state <- function(k, n_state = 8L) {
  (k - (n_state + 1) / 2) / ((n_state - 1) / 2)
}

eta_to_smooth_row_poly4_A <- function(eta, mask = full_transition_pattern()) {
  # For row i and destination j, the quartic-logit score is
  # sum_l a_l(s_i) s_j^l, where each a_l is quadratic in current state s_i.
  n_state <- nrow(mask)
  A <- matrix(0, n_state, n_state)

  for (i in seq_len(n_state)) {
    allowed <- which(mask[i, ])
    si <- scale_state(i, n_state)
    sj <- scale_state(allowed, n_state)
    coefficients <- vapply(0:3, function(k) {
      eta[3 * k + 1] + eta[3 * k + 2] * si + eta[3 * k + 3] * si^2
    }, numeric(1))
    scores <- coefficients[1] * sj + coefficients[2] * sj^2 +
      coefficients[3] * sj^3 + coefficients[4] * sj^4
    A[i, allowed] <- stable_softmax(scores)
  }
  A
}

eta_to_structured_mlogit_A <- function(eta, mask = full_transition_pattern(),
                                       variant = "smooth_row_poly4") {
  if (variant != "smooth_row_poly4") {
    stop("The replication package retains only the paper's smooth_row_poly4 specification.")
  }
  eta_to_smooth_row_poly4_A(eta, mask)
}

rn_variant_eta_length <- function(variant = "smooth_row_poly4", mask = NULL) {
  if (variant != "smooth_row_poly4") {
    stop("The replication package retains only the paper's smooth_row_poly4 specification.")
  }
  12L
}

matrix_power <- function(A, n) {
  if (n == 0L) return(diag(nrow(A)))
  out <- diag(nrow(A))
  for (k in seq_len(n)) out <- out %*% A
  out
}

# HRR's forward target: average year-on-year probabilities for years 6--10.
forward_proxy_bins_model <- function(A, bt) {
  powers <- lapply(5:9, function(h) matrix_power(A, h))
  as.numeric(A[bt, ] %*% Reduce("+", powers) / 5)
}

# Distribution of five-year average inflation between years 5 and 10.
forward_average_bins_model <- function(A, bt,
                                       pi_bar = c(-2, seq(-0.5, 4.5, by = 1), 6),
                                       pi_lim = c(seq(-1, 5, by = 1), Inf)) {
  n_state <- length(pi_bar)
  n_bin <- length(pi_lim)
  step <- 2L
  x_int <- as.integer(round(step * pi_bar))
  min_sum <- 5L * min(x_int)
  max_sum <- 5L * max(x_int)
  offset <- 1L - min_sum
  n_sum <- max_sum - min_sum + 1L

  dist_state <- numeric(n_state)
  dist_state[bt] <- 1
  dist_fwd <- matrix(0, n_state, n_sum)

  for (h in seq_len(10)) {
    if (h <= 5) {
      dist_state <- as.numeric(dist_state %*% A)
    } else {
      next_fwd <- matrix(0, n_state, n_sum)
      for (j in seq_len(n_state)) {
        if (h == 6) {
          mass_by_sum <- sum(dist_state * A[, j])
          idx_new <- offset + x_int[j]
          next_fwd[j, idx_new] <- mass_by_sum
        } else {
          mass_by_sum <- as.numeric(crossprod(A[, j], dist_fwd))
          idx_old <- which(mass_by_sum != 0)
          idx_new <- idx_old + x_int[j]
          keep <- idx_new >= 1L & idx_new <= n_sum
          next_fwd[j, idx_new[keep]] <- next_fwd[j, idx_new[keep]] +
            mass_by_sum[idx_old[keep]]
        }
      }
      dist_fwd <- next_fwd
    }
  }

  cum_prob <- colSums(dist_fwd)
  used <- which(cum_prob != 0)
  avg <- ((used - offset) / step) / 5
  bin <- n_bin + 1L -
    rowSums(outer(avg, pi_lim, function(a, lim) lim - a > -1e-7))
  out <- vapply(seq_len(n_bin), function(b) {
    sum(cum_prob[used[bin == b]])
  }, numeric(1))
  out / sum(out)
}
