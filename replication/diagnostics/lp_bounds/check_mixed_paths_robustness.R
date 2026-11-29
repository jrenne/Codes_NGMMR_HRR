# Sensitivity of the strict-threshold monthly bounds to disaster calibration.
# At fixed d the problem is linear. For a range of d, lift d^2 into a
# separate variable and bound it by two tangents and a secant. Refine
# intervals until feasible values and the LP bounds agree to ratio_tol.
args <- commandArgs(trailingOnly=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
folder <- dirname(normalizePath(script))
output <- if (length(args)) args[1] else file.path(folder, "mixed_path_bounds_robustness.csv")

baseline <- read.csv(file.path(folder, "mixed_path_bounds.csv"))
baseline <- baseline[baseline$source == "strict_spot", ]
horizons <- c("5y", "10y", "5y5y")
reference_d <- 1 - (1 - .013)^5
m <- 5.45 * 1.03^3 / (5.45 - 3)
delta <- m - 1
alpha <- .356
w <- 1 + alpha * delta
hrr_ratio <- 1/w
ratio_tol <- 2e-6

states <- expand.grid(h1=0:1, h2=0:1, d1=0:1, d2=0:1, h10=0:1)
states <- subset(states, h1*h2 <= h10 & h10 <= (h1 | h2))
n <- nrow(states)
stopifnot(n == 24L, nrow(baseline) == 332L)
events <- t(as.matrix(states[c("h1", "h10", "h2")]))
iid <- with(states, rbind(d1==0 & d2==0, d1==0 & d2==1,
                          d1==1 & d2==0, d1==1 & d2==1))
pricing <- with(states, rbind(h1*m^d1, h10*m^(d1+d2), h2*m^(d1+d2)))
overlap <- with(states, rbind(h1*(d1-alpha), h10*((d1 | d2)-alpha), h2*(d2-alpha)))
iid_rhs <- rbind(c(1, -2, 1), c(0, 1, -1), c(0, 1, -1), c(0, 0, 1))
pricing_rhs <- rbind(c(1, delta, 0), c(1, 2*delta, delta^2), c(1, 2*delta, delta^2))

solve_lp <- function(objective, A, rhs, upper=NULL, upper_rhs=NULL, lower=NULL, lower_rhs=NULL) {
  fit <- boot::simplex(objective, A1=upper, b1=upper_rhs, A2=lower, b2=lower_rhs,
                        A3=A, b3=rhs, maxi=TRUE, n.iter=5000, eps=1e-10)
  if (fit$solved == -1L) return(NULL)
  x <- unname(fit$soln)
  stopifnot(fit$solved == 1L, min(x) >= -1e-10,
            max(abs(A %*% x - rhs)) <= 5e-10)
  if (!is.null(upper)) stopifnot(all(upper %*% x <= upper_rhs + 5e-10))
  if (!is.null(lower)) stopifnot(all(lower %*% x >= lower_rhs - 5e-10))
  list(x=x, value=sum(objective*x))
}

make_solver <- function(q, overlap_10y, match_hrr_at=NULL) {
  selected <- if (overlap_10y) c(1, 2, 3) else c(1, 3)
  A <- rbind(iid, pricing, overlap[selected, , drop=FALSE])
  rhs <- rbind(iid_rhs, q*pricing_rhs, matrix(0, length(selected), 3))
  if (!is.null(match_hrr_at)) {
    A <- rbind(A, events[match_hrr_at, ])
    rhs <- rbind(rhs, c(q[match_hrr_at]*hrr_ratio, 0, 0))
  }
  stopifnot(all(q > 0))
  fixed <- function(objective, d) {
    tryCatch(solve_lp(objective, A, drop(rhs %*% c(1, d, d^2))), error=function(e) {
      stop("d=", format(d, digits=17), ": ", conditionMessage(e), call.=FALSE)
    })
  }
  lifted_A <- cbind(A, -rhs[, 2:3, drop=FALSE])

  relaxed <- function(objective, lo, hi) {
    # The graph of s=d^2 lies in this triangle on [lo, hi].
    upper <- cbind(matrix(0, 3, n), rbind(c(1, 0), c(2*lo, -1), c(2*hi, -1)))
    lower <- cbind(matrix(0, 2, n), rbind(c(1, 0), c(lo+hi, -1)))
    solve_lp(c(objective, 0, 0), lifted_A, rhs[, 1],
             upper, c(hi, lo^2, hi^2), lower, c(lo, lo*hi))
  }

  capped <- function(objective, cap) {
    best <- -Inf
    consider <- function(d) {
      # A failed fixed-rate pivot supplies no witness; the outer LP still
      # bounds the interval, which can be refined around that rate.
      fit <- tryCatch(fixed(objective, d), error=function(e) NULL)
      if (!is.null(fit)) best <<- max(best, fit$value)
    }
    consider(cap)
    pending <- list(c(0, cap))
    while (length(pending)) {
      interval <- pending[[length(pending)]]
      pending[[length(pending)]] <- NULL
      lo <- interval[1]
      hi <- interval[2]
      fit <- relaxed(objective, lo, hi)
      if (is.null(fit) || fit$value <= best + ratio_tol) next
      d <- min(hi, max(lo, fit$x[n+1]))
      consider(d)
      if (fit$value <= best + ratio_tol) next

      mid <- (lo + hi)/2
      consider(mid)
      if (fit$value <= best + ratio_tol) next
      if (hi-lo <= 1e-8) stop("Could not certify an endpoint within ratio_tol")

      # Visit the half containing the relaxed optimum first.
      halves <- list(c(lo, mid), c(mid, hi))
      if (d <= mid) halves <- rev(halves)
      pending <- c(pending, halves)
    }
    if (is.finite(best)) best else NA_real_
  }

  if (!is.null(match_hrr_at)) {
    return(function(cap) is.finite(capped(numeric(n), cap)))
  }

  function(rate_mode, cap) {
    limits <- matrix(NA_real_, 3, 2, dimnames=list(horizons, c("min", "max")))
    for (h in 1:3) for (side in 1:2) {
      sign <- if (side == 1) -1 else 1
      objective <- sign * events[h, ] / q[h]
      value <- if (rate_mode == "fixed") {
        fit <- fixed(objective, reference_d)
        if (is.null(fit)) NA_real_ else fit$value
      } else {
        capped(objective, cap)
      }
      if (is.na(value)) {
        stopifnot(h == 1L, side == 1L)
        return(limits)
      }
      limits[h, side] <- sign * value
    }
    stopifnot(all(limits[, "min"] <= limits[, "max"] + ratio_tol))
    limits
  }
}

scenarios <- data.frame(rate_mode=c("fixed", "cap_6.33", "cap_10"),
                        cap=c(reference_d, reference_d, .10))
rows <- list()
for (overlap_10y in c(TRUE, FALSE)) {
  for (i in seq_len(nrow(baseline))) {
    x <- baseline[i, ]
    q <- as.numeric(x[paste0("q_", horizons)])
    solve <- make_solver(q, overlap_10y)
    for (j in seq_len(nrow(scenarios))) {
      mode <- scenarios$rate_mode[j]
      cap <- scenarios$cap[j]
      limits <- tryCatch(solve(mode, cap), error=function(e) {
        stop(x$country, " ", x$month, ", ", mode, ", 10y overlap ", overlap_10y, ": ", conditionMessage(e), call.=FALSE)
      })
      feasible <- all(is.finite(limits))
      if (mode == "fixed") fixed_limits <- limits
      includes_hrr <- function(h) {
        if (!feasible) return(NA)
        inside <- function(bounds) {
          all(is.finite(bounds)) && bounds[1] <= hrr_ratio && hrr_ratio <= bounds[2]
        }
        if (inside(fixed_limits[h, ])) return(TRUE)
        if (mode == "fixed" || hrr_ratio < limits[h, 1]-ratio_tol ||
            hrr_ratio > limits[h, 2]+ratio_tol) return(FALSE)
        # A free d need not give a convex feasible set. Check the candidate
        # ratio by imposing it as an equality, separately at each horizon.
        match <- make_solver(q, overlap_10y, match_hrr_at=h)
        match(cap)
      }
      if (mode == "fixed" && overlap_10y) {
        stopifnot(feasible == x$all_overlap_ok)
        if (feasible) {
          for (h in 1:3) for (side in c("min", "max")) {
            expected <- x[[paste("p", horizons[h], side, sep="_")]]
            stopifnot(abs(limits[h, side]*q[h] - expected) < 2e-9)
          }
        }
      }
      if (mode == "fixed" && !overlap_10y) stopifnot(feasible == x$block_overlap_ok)
      out <- data.frame(country=x$country, date=x$date, month=x$month,
                        rate_mode=mode, d_cap=cap, overlap_10y=overlap_10y, feasible=feasible,
                        d_min=(w*limits[1, "min"]-1)/delta, d_max=(w*limits[1, "max"]-1)/delta,
                        hrr_feasible_10y=includes_hrr(2), hrr_feasible_5y5y=includes_hrr(3))
      if (feasible) stopifnot(out$d_min > 0, out$d_max <= cap + 1e-8)
      for (h in 1:3) {
        name <- horizons[h]
        out[[paste0("q_", name)]] <- q[h]
        for (side in c("min", "max")) {
          out[[paste("ratio", name, side, sep="_")]] <- limits[h, side]
          out[[paste("p", name, side, sep="_")]] <- limits[h, side]*q[h]
        }
      }
      rows[[length(rows)+1L]] <- out
    }
    if (i %% 50 == 0) cat("10y overlap:", overlap_10y, "completed months:", i, "\n")
  }
}
results <- do.call(rbind, rows)
for (country in unique(results$country)) for (month in unique(results$month)) {
  x <- results[results$country == country & results$month == month, ]
  stopifnot(nrow(x) == 6L)
  limit_columns <- grep("^ratio_", names(x), value=TRUE)
  low <- grep("_min$", limit_columns, value=TRUE)
  high <- grep("_max$", limit_columns, value=TRUE)
  check_nesting <- function(inner, outer) {
    if (!inner$feasible) return(invisible(NULL))
    stopifnot(outer$feasible, all(inner[low] >= outer[low] - ratio_tol),
              all(inner[high] <= outer[high] + ratio_tol),
              !inner$hrr_feasible_10y || outer$hrr_feasible_10y,
              !inner$hrr_feasible_5y5y || outer$hrr_feasible_5y5y)
  }
  for (overlap_10y in c(TRUE, FALSE)) {
    y <- x[x$overlap_10y == overlap_10y, ]
    check_nesting(y[y$rate_mode == "fixed", ], y[y$rate_mode == "cap_6.33", ])
    check_nesting(y[y$rate_mode == "cap_6.33", ], y[y$rate_mode == "cap_10", ])
  }
  for (mode in scenarios$rate_mode) {
    y <- x[x$rate_mode == mode, ]
    check_nesting(y[y$overlap_10y, ], y[!y$overlap_10y, ])
  }
}
write.csv(results, output, row.names=FALSE, na="")
cat("Verified the fixed-rate benchmark and nesting across all scenarios.\n")
