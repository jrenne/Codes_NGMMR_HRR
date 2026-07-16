## Estimate real RN transition matrices from HRR probability targets.

source(file.path("scripts", "estimation_helpers.R"))

make_tail_weight_spec <- function(tail_bin_weight = 1,
                                  tail_moment_weight = 2,
                                  fwd_bin_weight = 0,
                                  fwd_tail_bin_weight = tail_bin_weight,
                                  tail_weight_side = c("high", "both")) {
  tail_weight_side <- match.arg(tail_weight_side)
  bin_weights <- rep(1, 24)
  ## In each 8-bin block, bins 7 and 8 are the >4% inflation tail. Optionally
  ## bins 1 and 2 (<0%) can also be overweighted. The optional forward block
  ## contains the average real-Q year-on-year distribution.
  tail_bins_one_block <- if (tail_weight_side == "both") c(1:2, 7:8) else 7:8
  tail_bins <- c(tail_bins_one_block,
                 8 + tail_bins_one_block)
  bin_weights[tail_bins] <- tail_bin_weight
  bin_weights[17:24] <- fwd_bin_weight
  bin_weights[16 + tail_bins_one_block] <- fwd_tail_bin_weight

  list(
    bin_weights = bin_weights,
    tail_moment_weight = tail_moment_weight,
    tail_bin_weight = tail_bin_weight,
    fwd_bin_weight = fwd_bin_weight,
    fwd_tail_bin_weight = fwd_tail_bin_weight,
    tail_weight_side = tail_weight_side
  )
}

weighted_finegrid_loss <- function(model_g5, model_g10, model_fwd,
                                   target_g5, target_g10, target_fwd,
                                   weight_spec,
                                   include_fwd = TRUE) {
  if (include_fwd) {
    bin_errors <- c(model_g5 - target_g5,
                    model_g10 - target_g10,
                    model_fwd - target_fwd)
    bin_weights <- weight_spec$bin_weights
  } else {
    bin_errors <- c(model_g5 - target_g5,
                    model_g10 - target_g10)
    bin_weights <- weight_spec$bin_weights[1:16]
  }
  bin_loss <- sum(bin_weights * bin_errors^2) / sum(bin_weights)

  tail_errors <- c(
    sqrt(sum(model_g5[7:8])) - sqrt(sum(target_g5[7:8])),
    sqrt(sum(model_g10[7:8])) - sqrt(sum(target_g10[7:8]))
  )
  if (weight_spec$tail_weight_side == "both") {
    low_tail_errors <- c(
      sqrt(sum(model_g5[1:2])) - sqrt(sum(target_g5[1:2])),
      sqrt(sum(model_g10[1:2])) - sqrt(sum(target_g10[1:2]))
    )
    tail_errors <- as.vector(rbind(low_tail_errors, tail_errors))
  }
  tail_loss <- weight_spec$tail_moment_weight * mean(tail_errors^2)

  bin_loss + tail_loss
}

stationary_distribution <- function(A) {
  n <- nrow(A)
  M <- t(A) - diag(n)
  M[n, ] <- 1
  b <- c(rep(0, n - 1L), 1)
  out <- tryCatch(
    as.numeric(solve(M, b)),
    error = function(e) rep(NA_real_, n)
  )
  if (any(!is.finite(out))) {
    return(rep(NA_real_, n))
  }
  pmax(out, 0) / sum(pmax(out, 0))
}

long_run_mean_pct <- function(A,
                              pi_bar_pct = c(-2, seq(-0.5, 4.5, by = 1), 6)) {
  stat <- stationary_distribution(A)
  if (any(!is.finite(stat))) {
    return(NA_real_)
  }
  sum(stat * pi_bar_pct)
}

finegrid_zc_bins <- function(dists, year_id, month_id, horizon,
                             measure = c("real", "nominal"),
                             pi_lim_pct = c(seq(-1, 5, by = 1), Inf)) {
  measure <- match.arg(measure)
  support_pct <- 100 * as.numeric(dists$sprt.Z[, 1])
  source_name <- if (measure == "real") "data.ZC.Q" else "data.ZC.N"
  pmf <- as.numeric(dists[[source_name]][, horizon, year_id, month_id])
  ## HRR's reported tail probabilities include grid points that sit on the
  ## threshold, e.g. the 4.0% support point enters the ">4%" tail because the
  ## stored floating-point value is just above 0.04.  Assign threshold points
  ## to the upper bin so bins 7:8 match those reported-tail conventions.
  bin <- length(pi_lim_pct) + 1L -
    rowSums(outer(support_pct, pi_lim_pct, function(x, lim) lim - x > 1e-7))
  out <- numeric(8)
  for (b in seq_len(8)) {
    out[b] <- sum(pmf[bin == b], na.rm = TRUE)
  }
  out / sum(out)
}

make_year_month_index <- function(dists) {
  years <- as.integer(dists$years[, 1])
  last_month <- as.integer(dists$last.month[1, 1])
  do.call(
    rbind,
    lapply(seq_along(years), function(year_id) {
      month_max <- if (year_id == length(years)) last_month else 12L
      data.frame(
        year_id = year_id,
        year = years[year_id],
        month = seq_len(month_max)
      )
    })
  )
}

make_finegrid_targets <- function(res, dists,
                                  area = Sys.getenv("AREA", unset = "US"),
                                  target_measure = c("real", "nominal")) {
  area <- normalize_hrr_area(area)
  target_measure <- match.arg(target_measure)
  fs_data <- res$fs.data
  n_month <- dim(fs_data)[2]
  ym <- make_year_month_index(dists)

  g5 <- matrix(NA_real_, 8, n_month)
  g10 <- matrix(NA_real_, 8, n_month)
  fwd <- matrix(NA_real_, 8, n_month)
  for (m in seq_len(n_month)) {
    if (target_measure == "real") {
      g5[, m] <- res$gs.data[, 1, m]
      g10[, m] <- res$gs.data[, 2, m]
    } else {
      g5[, m] <- finegrid_zc_bins(dists, ym$year_id[m], ym$month[m],
                                  horizon = 5, measure = "nominal")
      g10[, m] <- finegrid_zc_bins(dists, ym$year_id[m], ym$month[m],
                                   horizon = 10, measure = "nominal")
    }
    ## HRR estimate their transition matrix against the average of the five
    ## real-Q year-on-year forward distributions.  This is fs.data, which is
    ## constructed from mms.YOY.Q in their replication package.
    fwd[, m] <- as.numeric(fs_data[, m])
  }

  list(g5 = g5, g10 = g10, fwd = fwd,
       target_measure = target_measure,
       fwd_target_source = "hrr_mms_yoy_q",
       fwd_proxy_rho = NA_real_,
       year_month = ym)
}

fit_one_month_finegrid <- function(month_id,
                                   targets,
                                   gs_model,
                                   fs_model,
                                   hrr_reference_model,
                                   bts,
                                   nb_loop,
                                   nlminb_iter,
                                   nm_iter,
                                   variant,
                                   mask,
                                   eta0,
                                   weight_spec,
                                   include_fwd_target,
                                   fwd_model_object,
                                   lr_mean_target_pct,
                                   lr_mean_weight,
                                   hrr_lr_mean_pct,
                                   lr_extreme_cap,
                                   lr_extreme_weight,
                                   lr_extreme_floor,
                                   lr_extreme_floor_weight,
                                   persistence_cap,
                                   persistence_weight,
                                   theta_center,
                                   theta_shrink_weight,
                                   pi_bar) {
  target_g5 <- targets$g5[, month_id]
  target_g10 <- targets$g10[, month_id]
  target_fwd <- targets$fwd[, month_id]
  bt <- bts[month_id]
  compute_fwd <- function(A) {
    if (fwd_model_object == "proxy") {
      forward_proxy_bins_model(A, bt)
    } else {
      forward_average_bins_model(A, bt, pi_bar = pi_bar)
    }
  }

  obj <- function(eta) {
    A <- eta_to_structured_mlogit_A(eta, mask = mask, variant = variant)
    mod <- avg_inf_510_fast(A, bt, pi_bar = pi_bar)
    fwd <- compute_fwd(A)
    loss <- weighted_finegrid_loss(
      model_g5 = mod$g5,
      model_g10 = mod$g10,
      model_fwd = fwd,
      target_g5 = target_g5,
      target_g10 = target_g10,
      target_fwd = target_fwd,
      weight_spec = weight_spec,
      include_fwd = include_fwd_target
    )
    omega <- NULL
    if (lr_mean_weight > 0) {
      lr_mean <- long_run_mean_pct(A, pi_bar_pct = pi_bar)
      if (!is.finite(lr_mean)) {
        return(1e6)
      }
      loss <- loss + lr_mean_weight *
        ((lr_mean - lr_mean_target_pct) / 100)^2
    }
    if (lr_extreme_weight > 0) {
      omega <- stationary_distribution(A)
      if (any(!is.finite(omega))) {
        return(1e6)
      }
      excess <- pmax(omega[c(1, length(omega))] - lr_extreme_cap, 0)
      loss <- loss + lr_extreme_weight * mean(excess^2)
    }
    if (lr_extreme_floor_weight > 0) {
      if (is.null(omega)) {
        omega <- stationary_distribution(A)
      }
      if (any(!is.finite(omega))) {
        return(1e6)
      }
      shortfall <- pmax(lr_extreme_floor - omega[c(1, length(omega))], 0)
      loss <- loss + lr_extreme_floor_weight * mean(shortfall^2)
    }
    if (persistence_weight > 0) {
      excess <- pmax(c(A[1, 1], A[nrow(A), ncol(A)]) - persistence_cap, 0)
      loss <- loss + persistence_weight * mean(excess^2)
    }
    if (!is.null(theta_center) && theta_shrink_weight > 0) {
      loss <- loss + theta_shrink_weight *
        mean(((eta - theta_center$center) / theta_center$scale)^2)
    }
    loss
  }

  fit <- fit_with_nlminb_nm_loops(
    z0 = eta0,
    obj = obj,
    nb_loop = nb_loop,
    nlminb_iter = nlminb_iter,
    nm_iter = nm_iter,
    trace = FALSE
  )

  A <- eta_to_structured_mlogit_A(fit$par, mask = mask, variant = variant)
  mod <- avg_inf_510_fast(A, bt, pi_bar = pi_bar)
  fwd <- compute_fwd(A)
  omega <- stationary_distribution(A)
  lr_mean <- if (any(!is.finite(omega))) NA_real_ else sum(omega * pi_bar)

  hrr_g5 <- hrr_reference_model$g5[, month_id]
  hrr_g10 <- hrr_reference_model$g10[, month_id]
  hrr_fwd <- hrr_reference_model$fwd[, month_id]

  diagnostics <- data.frame(
    month = month_id,
    objective_ngmmr_24 = fit$value,
    objective_hrr_24 = weighted_finegrid_loss(
      model_g5 = hrr_g5,
      model_g10 = hrr_g10,
      model_fwd = hrr_fwd,
      target_g5 = target_g5,
      target_g10 = target_g10,
      target_fwd = target_fwd,
      weight_spec = weight_spec,
      include_fwd = include_fwd_target
    ),
    rmse24_hrr_pp = rmse_pp(c(hrr_g5 - target_g5,
                              hrr_g10 - target_g10,
                              hrr_fwd - target_fwd)),
    rmse24_ngmmr_pp = rmse_pp(c(mod$g5 - target_g5,
                                mod$g10 - target_g10,
                                fwd - target_fwd)),
    rmse5_hrr_pp = rmse_pp(hrr_g5 - target_g5),
    rmse5_ngmmr_pp = rmse_pp(mod$g5 - target_g5),
    rmse10_hrr_pp = rmse_pp(hrr_g10 - target_g10),
    rmse10_ngmmr_pp = rmse_pp(mod$g10 - target_g10),
    rmse_fwd_hrr_pp = rmse_pp(hrr_fwd - target_fwd),
    rmse_fwd_ngmmr_pp = rmse_pp(fwd - target_fwd),
    qtail0_5y_target = sum(target_g5[1:2]),
    qtail0_5y_hrr = sum(hrr_g5[1:2]),
    qtail0_5y_ngmmr = sum(mod$g5[1:2]),
    qtail4_5y_target = sum(target_g5[7:8]),
    qtail4_5y_hrr = sum(hrr_g5[7:8]),
    qtail4_5y_ngmmr = sum(mod$g5[7:8]),
    qtail0_10y_target = sum(target_g10[1:2]),
    qtail0_10y_hrr = sum(hrr_g10[1:2]),
    qtail0_10y_ngmmr = sum(mod$g10[1:2]),
    qtail4_10y_target = sum(target_g10[7:8]),
    qtail4_10y_hrr = sum(hrr_g10[7:8]),
    qtail4_10y_ngmmr = sum(mod$g10[7:8]),
    qtail0_5y5y_target = sum(target_fwd[1:2]),
    qtail0_5y5y_hrr = sum(hrr_fwd[1:2]),
    qtail0_5y5y_ngmmr = sum(fwd[1:2]),
    qtail4_5y5y_target = sum(target_fwd[7:8]),
    qtail4_5y5y_hrr = sum(hrr_fwd[7:8]),
    qtail4_5y5y_ngmmr = sum(fwd[7:8]),
    lr_mean_target_pct = lr_mean_target_pct,
    lr_mean_weight = lr_mean_weight,
    lr_mean_hrr_pct = hrr_lr_mean_pct[month_id],
    lr_mean_ngmmr_pct = lr_mean,
    lr_mean_penalty_ngmmr =
      lr_mean_weight * ((lr_mean - lr_mean_target_pct) / 100)^2,
    lr_prob_state1_ngmmr = omega[1],
    lr_prob_state8_ngmmr = omega[length(omega)],
    lr_extreme_cap = lr_extreme_cap,
    lr_extreme_weight = lr_extreme_weight,
    lr_extreme_floor = lr_extreme_floor,
    lr_extreme_floor_weight = lr_extreme_floor_weight,
    lr_extreme_penalty_ngmmr =
      lr_extreme_weight * mean(pmax(omega[c(1, 8)] - lr_extreme_cap, 0)^2),
    lr_extreme_floor_penalty_ngmmr =
      lr_extreme_floor_weight * mean(pmax(lr_extreme_floor - omega[c(1, 8)], 0)^2),
    persistence_cap = persistence_cap,
    persistence_weight = persistence_weight,
    q11_ngmmr = A[1, 1],
    q88_ngmmr = A[nrow(A), ncol(A)],
    persistence_penalty_ngmmr =
      persistence_weight * mean(pmax(c(A[1, 1], A[nrow(A), ncol(A)]) - persistence_cap, 0)^2),
    theta_shrink_weight = theta_shrink_weight,
    theta_shrink_penalty_ngmmr = if (!is.null(theta_center)) {
      theta_shrink_weight *
        mean(((fit$par - theta_center$center) / theta_center$scale)^2)
    } else {
      0
    },
    tail_bin_weight = weight_spec$tail_bin_weight,
    fwd_bin_weight = weight_spec$fwd_bin_weight,
    fwd_tail_bin_weight = weight_spec$fwd_tail_bin_weight,
    tail_moment_weight = weight_spec$tail_moment_weight,
    tail_weight_side = weight_spec$tail_weight_side,
    valid_A = is_valid_transition_matrix(A)
  )

  list(
    diagnostics = diagnostics,
    eta = fit$par,
    A = A,
    history = fit$history,
    target = list(g5 = target_g5, g10 = target_g10, fwd = target_fwd),
    hrr = list(g5 = hrr_g5, g10 = hrr_g10, fwd = hrr_fwd),
    hrr_real = list(g5 = gs_model[, 1, month_id],
                    g10 = gs_model[, 2, month_id],
                    fwd = fs_model[, month_id]),
    ngmmr = list(g5 = mod$g5, g10 = mod$g10, fwd = fwd)
  )
}

plot_finegrid_rmse <- function(diagnostics, output_file) {
  pdf(output_file, width = 11, height = 7)
  oldpar <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  on.exit({
    par(oldpar)
    dev.off()
  }, add = TRUE)

  plot_one <- function(hrr, ngmmr, title) {
    ymax <- max(c(hrr, ngmmr), na.rm = TRUE) * 1.08
    plot(diagnostics$date, hrr, type = "l", col = "gray55", lwd = 2,
         ylim = c(0, ymax), xlab = "", ylab = "RMSE, pp",
         main = title, las = 1)
    grid()
    lines(diagnostics$date, ngmmr, col = "black", lwd = 2)
    legend("topleft", legend = c("HRR", "NGMMR"),
           col = c("gray55", "black"), lwd = 2, bty = "n")
  }

  plot_one(diagnostics$rmse24_hrr_pp, diagnostics$rmse24_ngmmr_pp,
           "5y + 10y + 5y5y")
  plot_one(diagnostics$rmse5_hrr_pp, diagnostics$rmse5_ngmmr_pp, "5y")
  plot_one(diagnostics$rmse10_hrr_pp, diagnostics$rmse10_ngmmr_pp, "10y")
  plot_one(diagnostics$rmse_fwd_hrr_pp, diagnostics$rmse_fwd_ngmmr_pp, "5y5y")
  mtext("Fine-grid target fit: HRR matrix vs. NGMMR",
        outer = TRUE, font = 2)
}

main <- function() {
  area <- normalize_hrr_area(Sys.getenv("AREA", unset = "US"))
  n_cores <- as.integer(Sys.getenv("N_CORES", unset = "8"))
  nb_loop <- as.integer(Sys.getenv("NB_LOOP", unset = "3"))
  nlminb_iter <- as.integer(Sys.getenv("NLMINB_ITER", unset = "20"))
  nm_iter <- as.integer(Sys.getenv("NM_ITER", unset = "1000"))
  tail_bin_weight <- as.numeric(Sys.getenv("TAIL_BIN_WEIGHT", unset = "1"))
  tail_moment_weight <- as.numeric(Sys.getenv("TAIL_MOMENT_WEIGHT", unset = "2"))
  fwd_bin_weight <- as.numeric(Sys.getenv("FWD_BIN_WEIGHT", unset = "0"))
  fwd_tail_bin_weight <- as.numeric(Sys.getenv("FWD_TAIL_BIN_WEIGHT", unset = "0"))
  tail_weight_side <- Sys.getenv("TAIL_WEIGHT_SIDE", unset = "high")
  include_fwd_target <- as.logical(as.integer(Sys.getenv("INCLUDE_5Y5Y_TARGET", unset = "0")))
  fwd_model_object <- Sys.getenv("FWD_MODEL_OBJECT", unset = "proxy")
  fwd_model_object <- match.arg(fwd_model_object, c("average", "proxy"))
  lr_mean_target_pct <- as.numeric(Sys.getenv("LR_MEAN_TARGET_PCT", unset = "2.5"))
  lr_mean_weight <- as.numeric(Sys.getenv("LR_MEAN_WEIGHT", unset = "0"))
  lr_extreme_cap <- as.numeric(Sys.getenv("LR_EXTREME_CAP", unset = "0.05"))
  lr_extreme_weight <- as.numeric(Sys.getenv("LR_EXTREME_WEIGHT", unset = "0"))
  lr_extreme_floor <- as.numeric(Sys.getenv("LR_EXTREME_FLOOR", unset = "0.02"))
  lr_extreme_floor_weight <- as.numeric(Sys.getenv("LR_EXTREME_FLOOR_WEIGHT", unset = "0"))
  persistence_cap <- as.numeric(Sys.getenv("PERSISTENCE_CAP", unset = "0.85"))
  persistence_weight <- as.numeric(Sys.getenv("PERSISTENCE_WEIGHT", unset = "0"))
  theta_center_file <- Sys.getenv("THETA_CENTER_FILE", unset = "")
  theta_shrink_weight <- as.numeric(Sys.getenv("THETA_SHRINK_WEIGHT", unset = "0"))
  eta_start_file <- Sys.getenv("ETA_START_FILE", unset = "")
  variant <- Sys.getenv("MODEL_VARIANT", unset = "smooth_row_poly4")
  q_mask <- Sys.getenv("Q_MASK", unset = "full")
  q_mask <- match.arg(q_mask, c("hrr", "full"))
  pi_bar <- extended_pi_grid(8L)
  weight_spec <- make_tail_weight_spec(
    tail_bin_weight = tail_bin_weight,
    tail_moment_weight = tail_moment_weight,
    fwd_bin_weight = fwd_bin_weight,
    fwd_tail_bin_weight = fwd_tail_bin_weight,
    tail_weight_side = tail_weight_side
  )

  mask <- if (q_mask == "full") full_transition_pattern(8L) else hrr_zero_pattern()
  eta_length <- rn_variant_eta_length(variant, mask = mask)
  eta0 <- rep(0, eta_length)
  theta_center <- NULL
  if (nzchar(theta_center_file)) {
    theta_center_df <- read.csv(theta_center_file, check.names = FALSE)
    theta_cols <- paste0("eta", seq_len(eta_length))
    theta_scale_cols <- paste0(theta_cols, "_scale")
    if (!all(theta_cols %in% names(theta_center_df))) {
      stop(sprintf("THETA_CENTER_FILE must contain eta1,...,eta%d columns.",
                   eta_length))
    }
    theta_scale <- if (all(theta_scale_cols %in% names(theta_center_df))) {
      as.numeric(theta_center_df[1, theta_scale_cols])
    } else {
      rep(1, eta_length)
    }
    theta_center <- list(
      center = as.numeric(theta_center_df[1, theta_cols]),
      scale = pmax(theta_scale, 0.5)
    )
    eta0 <- theta_center$center
  }

  weight_tag <- sprintf("%stailbin%s_tailmoment%s",
                        tail_weight_side,
                        gsub("\\.", "p", format(tail_bin_weight, trim = TRUE)),
                        gsub("\\.", "p", format(tail_moment_weight, trim = TRUE)))
  target_measure <- Sys.getenv("TARGET_MEASURE", unset = "real")
  target_measure <- match.arg(target_measure, c("real", "nominal"))
  out_name <- paste0(target_measure, "_Q_refit_", variant, "_finegrid_targets_", weight_tag)
  if (q_mask != "hrr") {
    out_name <- paste0(out_name, "_", q_mask, "support")
  }
  if (!include_fwd_target) {
    out_name <- paste0(out_name, "_spot_only")
  } else {
    fwd_bin_tag <- gsub("\\.", "p", format(fwd_bin_weight, trim = TRUE))
    fwd_tail_tag <- gsub("\\.", "p", format(fwd_tail_bin_weight, trim = TRUE))
    out_name <- paste0(out_name, "_fwd", fwd_model_object,
                       "_fwdBin", fwd_bin_tag,
                       "_fwdTail", fwd_tail_tag)
  }
  if (lr_mean_weight > 0) {
    lr_target_tag <- gsub("\\.", "p", format(lr_mean_target_pct, trim = TRUE))
    lr_weight_tag <- gsub("\\.", "p", format(lr_mean_weight, trim = TRUE))
    out_name <- paste0(out_name, "_lrMean", lr_target_tag, "W", lr_weight_tag)
  }
  if (lr_extreme_weight > 0) {
    lr_cap_tag <- gsub("\\.", "p", format(100 * lr_extreme_cap, trim = TRUE))
    lr_extreme_weight_tag <- gsub("\\.", "p", format(lr_extreme_weight, trim = TRUE))
    out_name <- paste0(out_name, "_lrExtremeCap", lr_cap_tag, "W", lr_extreme_weight_tag)
  }
  if (lr_extreme_floor_weight > 0) {
    lr_floor_tag <- gsub("\\.", "p", format(100 * lr_extreme_floor, trim = TRUE))
    lr_extreme_floor_weight_tag <- gsub("\\.", "p", format(lr_extreme_floor_weight, trim = TRUE))
    out_name <- paste0(out_name, "_lrExtremeFloor", lr_floor_tag, "W", lr_extreme_floor_weight_tag)
  }
  if (persistence_weight > 0) {
    persistence_cap_tag <- gsub("\\.", "p", format(100 * persistence_cap, trim = TRUE))
    persistence_weight_tag <- gsub("\\.", "p", format(persistence_weight, trim = TRUE))
    out_name <- paste0(out_name, "_persistCap", persistence_cap_tag, "W", persistence_weight_tag)
  }
  if (!is.null(theta_center) && theta_shrink_weight > 0) {
    theta_shrink_tag <- gsub("\\.", "p", format(theta_shrink_weight, trim = TRUE))
    out_name <- paste0(out_name, "_thetaShrinkW", theta_shrink_tag)
  }
  out_name <- paste0(area, "_", out_name)
  out_dir <- file.path(getwd(), "outputs", out_name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  res <- load_hrr_monthquart(area)
  dists <- load_hrr_dists(area)
  targets <- make_finegrid_targets(res, dists, area = area,
                                   target_measure = target_measure)

  gs_model <- unwrap_matlab_cell(res$gs.model)
  fs_model <- unwrap_matlab_cell(res$fs.model)
  pinew <- unwrap_matlab_cell(res$pinew)
  infl <- as.numeric(dists$infl)
  n_month <- dim(res$gs.data)[3]
  bts <- compute_bts(infl)[seq_len(n_month)]
  hrr_reference_model <- list(
    g5 = matrix(NA_real_, 8, ncol(pinew)),
    g10 = matrix(NA_real_, 8, ncol(pinew)),
    fwd = matrix(NA_real_, 8, ncol(pinew))
  )
  ## HRR's saved pinew matrices are real-Q objects.  The baseline target
  ## measure is real Q, so we use them directly; the nominal branch is kept for
  ## robustness exercises.
  for (k in seq_len(ncol(pinew))) {
    A_real <- amatrix_hrr_101(pinew[, k])
    A_target <- if (target_measure == "real") A_real else real_to_nominal_q(A_real, pi_bar)
    hrr_bins <- avg_inf_510_fast(A_target, bts[k], pi_bar = pi_bar)
    hrr_reference_model$g5[, k] <- hrr_bins$g5
    hrr_reference_model$g10[, k] <- hrr_bins$g10
    hrr_reference_model$fwd[, k] <- if (fwd_model_object == "proxy") {
      forward_proxy_bins_model(A_target, bts[k])
    } else {
      forward_average_bins_model(A_target, bts[k], pi_bar = pi_bar)
    }
  }
  hrr_lr_mean_pct <- vapply(seq_len(ncol(pinew)), function(k) {
    long_run_mean_pct(amatrix_hrr_101(pinew[, k]), pi_bar_pct = pi_bar)
  }, numeric(1))
  month_ids <- parse_month_ids(n_month)
  month_labels <- make_month_labels(n_month)

  eta_start_by_month <- NULL
  if (nzchar(eta_start_file)) {
    eta_start_df <- read.csv(eta_start_file, check.names = FALSE)
    eta_cols <- grep("^eta[0-9]+$", names(eta_start_df), value = TRUE)
    if (!("month" %in% names(eta_start_df)) || length(eta_cols) != length(eta0)) {
      stop(sprintf("ETA_START_FILE must contain month and eta1,...,eta%d columns.",
                   length(eta0)))
    }
    eta_start_by_month <- as.matrix(eta_start_df[, eta_cols])
    rownames(eta_start_by_month) <- as.character(eta_start_df$month)
  }

  target_label <- if (include_fwd_target) "5y/10y/forward YOY" else "5y/10y"
  message(sprintf("Running %s %s-Q target fit for %d dates with %d cores.",
                  area, target_measure, length(month_ids), n_cores))
  message(sprintf("Target horizons: %s.", target_label))
  message(sprintf("Variant: %s.", variant))
  message(sprintf("Transition support: %s.", q_mask))
  message(sprintf("Weights: side=%s, tail bins=%g, aggregate tail moment=%g.",
                  tail_weight_side, tail_bin_weight, tail_moment_weight))
  message(sprintf("Objective includes average forward YOY target: %s.",
                  ifelse(include_fwd_target, "yes", "no")))
  if (include_fwd_target) {
    message(sprintf("Forward YOY bin weight: %g.", fwd_bin_weight))
    message(sprintf("Forward YOY high-tail bin weight: %g.", fwd_tail_bin_weight))
    message(sprintf("Forward model-implied object: %s.", fwd_model_object))
  }
  if (lr_mean_weight > 0) {
    message(sprintf("Objective includes long-run %s-Q mean target %.2f%% with weight %g.",
                    target_measure,
                    lr_mean_target_pct, lr_mean_weight))
  }
  if (lr_extreme_weight > 0) {
    message(sprintf("Objective penalizes stationary probabilities of states 1 and 8 above %.2f%% with weight %g.",
                    100 * lr_extreme_cap, lr_extreme_weight))
  }
  if (lr_extreme_floor_weight > 0) {
    message(sprintf("Objective penalizes stationary probabilities of states 1 and 8 below %.2f%% with weight %g.",
                    100 * lr_extreme_floor, lr_extreme_floor_weight))
  }
  if (persistence_weight > 0) {
    message(sprintf("Objective penalizes Q11 and Q88 above %.2f%% with weight %g.",
                    100 * persistence_cap, persistence_weight))
  }
  if (!is.null(theta_center) && theta_shrink_weight > 0) {
    message(sprintf("Objective shrinks eta toward %s with weight %g.",
                    theta_center_file, theta_shrink_weight))
  }
  if (!is.null(eta_start_by_month)) {
    message(sprintf("Warm starts: %s", eta_start_file))
  }

  worker <- function(month_id, verbose = n_cores <= 1) {
    if (verbose) {
      message(sprintf("Starting month %03d (%s)", month_id, month_labels[month_id]))
    }
    run_fit <- function(start) {
      fit_one_month_finegrid(
        month_id = month_id,
        targets = targets,
        gs_model = gs_model,
        fs_model = fs_model,
        hrr_reference_model = hrr_reference_model,
        bts = bts,
        nb_loop = nb_loop,
        nlminb_iter = nlminb_iter,
        nm_iter = nm_iter,
        variant = variant,
        mask = mask,
        eta0 = start,
        weight_spec = weight_spec,
        include_fwd_target = include_fwd_target,
        fwd_model_object = fwd_model_object,
        lr_mean_target_pct = lr_mean_target_pct,
        lr_mean_weight = lr_mean_weight,
        hrr_lr_mean_pct = hrr_lr_mean_pct,
        lr_extreme_cap = lr_extreme_cap,
        lr_extreme_weight = lr_extreme_weight,
        lr_extreme_floor = lr_extreme_floor,
        lr_extreme_floor_weight = lr_extreme_floor_weight,
        persistence_cap = persistence_cap,
        persistence_weight = persistence_weight,
        theta_center = theta_center,
        theta_shrink_weight = theta_shrink_weight,
        pi_bar = pi_bar
      )
    }

    start <- if (!is.null(eta_start_by_month) &&
                 as.character(month_id) %in% rownames(eta_start_by_month)) {
      unname(eta_start_by_month[as.character(month_id), ])
    } else {
      eta0
    }
    out <- run_fit(start)

    high_tail_collapse <- (
      (out$diagnostics$qtail4_5y_target > 1e-3 &&
         out$diagnostics$qtail4_5y_ngmmr < 1e-5) ||
        (out$diagnostics$qtail4_10y_target > 1e-3 &&
           out$diagnostics$qtail4_10y_ngmmr < 1e-5) ||
        out$diagnostics$objective_ngmmr_24 > 1e-2
    )
    if (high_tail_collapse && !is.null(eta_start_by_month)) {
      extra_months <- unique(c(month_id - 1L, month_id + 1L))
      extra_months <- extra_months[
        extra_months >= 1L &
          extra_months <= nrow(eta_start_by_month) &
          as.character(extra_months) %in% rownames(eta_start_by_month)
      ]
      extra_starts <- lapply(extra_months, function(k) {
        unname(eta_start_by_month[as.character(k), ])
      })
      if (!is.null(theta_center)) {
        extra_starts <- c(extra_starts, list(theta_center$center))
      }
      extra_starts <- c(extra_starts, list(rep(0, length(eta0))))
      candidates <- c(list(out), lapply(extra_starts, run_fit))
      values <- vapply(candidates, function(x) x$diagnostics$objective_ngmmr_24,
                       numeric(1))
      out <- candidates[[which.min(values)]]
    }
    if (verbose) {
      message(sprintf("Finished month %03d: HRR %.3f pp, NGMMR %.3f pp.",
                      month_id,
                      out$diagnostics$rmse24_hrr_pp,
                      out$diagnostics$rmse24_ngmmr_pp))
    }
    out
  }

  progress_file <- file.path(out_dir, "diagnostics_in_progress.csv")
  write_progress <- function(results_so_far) {
    diagnostics_so_far <- do.call(rbind, lapply(results_so_far, `[[`, "diagnostics"))
    diagnostics_so_far$label <- month_labels[diagnostics_so_far$month]
    diagnostics_so_far$date <- as.Date(paste0(diagnostics_so_far$label, "-01"))
    diagnostics_so_far <- diagnostics_so_far[order(diagnostics_so_far$month), ]
    write.csv(diagnostics_so_far, progress_file, row.names = FALSE)
    invisible(diagnostics_so_far)
  }

  run_batch <- function(batch_ids) {
    if (.Platform$OS.type == "unix" && n_cores > 1) {
      parallel::mclapply(batch_ids, worker,
                         mc.cores = min(n_cores, length(batch_ids)),
                         mc.preschedule = FALSE)
    } else {
      lapply(batch_ids, worker)
    }
  }

  start_time <- proc.time()[["elapsed"]]
  batches <- split(month_ids, ceiling(seq_along(month_ids) / max(1, n_cores)))
  results <- vector("list", 0)
  message(sprintf("Progress will be written to %s.", progress_file))

  if (.Platform$OS.type == "unix" && n_cores > 1) {
    for (batch_id in seq_along(batches)) {
      batch_ids <- batches[[batch_id]]
      message(sprintf("Batch %03d/%03d: months %03d-%03d (%s to %s).",
                      batch_id, length(batches),
                      min(batch_ids), max(batch_ids),
                      month_labels[min(batch_ids)], month_labels[max(batch_ids)]))
      batch_results <- run_batch(batch_ids)
      results <- c(results, batch_results)
      diagnostics_so_far <- write_progress(results)
      elapsed_min <- (proc.time()[["elapsed"]] - start_time) / 60
      message(sprintf("Completed %d/%d dates in %.1f minutes. Mean NGMMR RMSE: %.3f pp.",
                      nrow(diagnostics_so_far), length(month_ids), elapsed_min,
                      mean(diagnostics_so_far$rmse24_ngmmr_pp)))
    }
  } else {
    for (batch_id in seq_along(batches)) {
      batch_ids <- batches[[batch_id]]
      message(sprintf("Batch %03d/%03d: month %03d (%s).",
                      batch_id, length(batches),
                      batch_ids, month_labels[batch_ids]))
      batch_results <- run_batch(batch_ids)
      results <- c(results, batch_results)
      diagnostics_so_far <- write_progress(results)
      elapsed_min <- (proc.time()[["elapsed"]] - start_time) / 60
      message(sprintf("Completed %d/%d dates in %.1f minutes. Mean NGMMR RMSE: %.3f pp.",
                      nrow(diagnostics_so_far), length(month_ids), elapsed_min,
                      mean(diagnostics_so_far$rmse24_ngmmr_pp)))
    }
  }

  diagnostics <- do.call(rbind, lapply(results, `[[`, "diagnostics"))
  diagnostics$label <- month_labels[diagnostics$month]
  diagnostics$date <- as.Date(paste0(diagnostics$label, "-01"))
  diagnostics <- diagnostics[order(diagnostics$month), ]

  saveRDS(results, file.path(out_dir, "all_results.rds"))
  save_matrix_stack(
    results, "A",
    file.path(out_dir, paste0("ngmmr_Q", substr(target_measure, 1, 1),
                              "_matrices.rds"))
  )
  write.csv(diagnostics, file.path(out_dir, "diagnostics.csv"), row.names = FALSE)

  summary_stats <- data.frame(
    metric = c("RMSE 5y+10y+5y5y", "RMSE 5y", "RMSE 10y", "RMSE 5y5y",
               "Tail <0 5y", "Tail >4 5y",
               "Tail <0 10y", "Tail >4 10y",
               "Tail <0 5y5y", "Tail >4 5y5y"),
    mean_hrr_pp = c(mean(diagnostics$rmse24_hrr_pp),
                    mean(diagnostics$rmse5_hrr_pp),
                    mean(diagnostics$rmse10_hrr_pp),
                    mean(diagnostics$rmse_fwd_hrr_pp),
                    rmse_pp(diagnostics$qtail0_5y_hrr -
                              diagnostics$qtail0_5y_target),
                    rmse_pp(diagnostics$qtail4_5y_hrr -
                              diagnostics$qtail4_5y_target),
                    rmse_pp(diagnostics$qtail0_10y_hrr -
                              diagnostics$qtail0_10y_target),
                    rmse_pp(diagnostics$qtail4_10y_hrr -
                              diagnostics$qtail4_10y_target),
                    rmse_pp(diagnostics$qtail0_5y5y_hrr -
                              diagnostics$qtail0_5y5y_target),
                    rmse_pp(diagnostics$qtail4_5y5y_hrr -
                              diagnostics$qtail4_5y5y_target)),
    mean_ngmmr_pp = c(mean(diagnostics$rmse24_ngmmr_pp),
                      mean(diagnostics$rmse5_ngmmr_pp),
                      mean(diagnostics$rmse10_ngmmr_pp),
                      mean(diagnostics$rmse_fwd_ngmmr_pp),
                      rmse_pp(diagnostics$qtail0_5y_ngmmr -
                                diagnostics$qtail0_5y_target),
                      rmse_pp(diagnostics$qtail4_5y_ngmmr -
                                diagnostics$qtail4_5y_target),
                      rmse_pp(diagnostics$qtail0_10y_ngmmr -
                                diagnostics$qtail0_10y_target),
                      rmse_pp(diagnostics$qtail4_10y_ngmmr -
                                diagnostics$qtail4_10y_target),
                      rmse_pp(diagnostics$qtail0_5y5y_ngmmr -
                                diagnostics$qtail0_5y5y_target),
                      rmse_pp(diagnostics$qtail4_5y5y_ngmmr -
                                diagnostics$qtail4_5y5y_target))
  )
  message("\nDone.")
  message(sprintf("Diagnostics: %s", file.path(out_dir, "diagnostics.csv")))
  print(summary_stats, digits = 4)
}

if (sys.nframe() == 0) {
  main()
}
