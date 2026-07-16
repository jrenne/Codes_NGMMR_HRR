## Epstein-Zin change-of-measure helpers.
##
## Convention:
## - NGMMR baseline matrices are estimated under real Q and can be passed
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
                                        tol = 1e-10,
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
