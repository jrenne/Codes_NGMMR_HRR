## Baseline comparison: HRR matrices, RGNMM fitted on 5y/10y, and RGNMM
## fitted on 5y/10y plus HRR's average forward distribution.

source(file.path("scripts", "make_fit_diagnostics.R"))

quartic_out_dir <- function(area, include_forward = FALSE) {
  baseline_real_q_dir(area, theta_shrink = TRUE,
                      include_forward = include_forward)
}

compute_ngmmr_series_for_dir <- function(area, label, out_dir,
                                         psi_value = 1.5) {
  old_default <- default_out_dir
  default_out_dir <<- function(area_inner) {
    if (normalize_hrr_area(area_inner) != normalize_hrr_area(area)) {
      stop("Unexpected area in temporary default_out_dir.")
    }
    out_dir
  }
  on.exit({
    default_out_dir <<- old_default
  }, add = TRUE)

  out <- compute_area_ies_series(area, psi_values = psi_value,
                                 matrix_source = "ngmmr")
  out$calibration <- label
  out
}

make_physical_probability_series <- function() {
  hrr <- do.call(rbind, lapply(c("US", "EZ"), function(area) {
    out <- compute_area_ies_series(area, psi_values = 1.5,
                                   matrix_source = "hrr")
    out$calibration <- "HRR matrices"
    out
  }))

  spot <- do.call(rbind, lapply(c("US", "EZ"), function(area) {
    compute_ngmmr_series_for_dir(
      area, "RGNMM 5y/10y",
      quartic_out_dir(area, include_forward = FALSE)
    )
  }))

  fwd <- do.call(rbind, lapply(c("US", "EZ"), function(area) {
    compute_ngmmr_series_for_dir(
      area, "RGNMM + forward",
      quartic_out_dir(area, include_forward = TRUE)
    )
  }))

  rbind(hrr, spot, fwd)
}

plot_physical_probability_comparison <- function(series, output_file) {
  area_labels <- c(US = "U.S.", EZ = "EA")
  horizons <- c("5y", "5y5y", "10y")
  calibration_labels <- c("HRR matrices", "RGNMM 5y/10y", "RGNMM + forward")
  threshold <- 4

  pdf(output_file, width = 11.2, height = 7.5, pointsize = 15)
  oldpar <- par(mfrow = c(2, 3), mar = c(3.8, 4.6, 2.8, 1.0),
                oma = c(3.2, 0, 0.4, 0),
                cex.axis = 1.15, cex.lab = 1.22, cex.main = 1.2)
  on.exit({
    par(oldpar)
    dev.off()
  }, add = TRUE)

  for (area in c("US", "EZ")) {
    for (horizon in horizons) {
      y_col <- paste0("p_", horizon)
      panel <- series[series$area == area &
                        series$threshold == threshold, ]
      y_range <- 100 * panel[[y_col]]
      ymax <- 1.12 * max(y_range, na.rm = TRUE)
      if (!is.finite(ymax) || ymax <= 0) ymax <- 1

      first <- panel[panel$calibration == calibration_labels[1], ]
      first <- first[order(first$date), ]
      plot(first$date, rep(NA_real_, nrow(first)),
           type = "n", ylim = c(0, ymax), xlab = "",
           ylab = "Probability (%)", las = 1,
           main = sprintf("%s, %s", area_labels[[area]], horizon))
      grid()

      for (cal in calibration_labels) {
        pdat <- panel[panel$calibration == cal, ]
        pdat <- pdat[order(pdat$date), ]
        if (cal == "HRR matrices") {
          lines(pdat$date, 100 * pdat[[y_col]],
                col = "gray65", lwd = 2.0, lty = 3)
        } else if (cal == "RGNMM 5y/10y") {
          lines(pdat$date, 100 * pdat[[y_col]],
                col = "gray35", lwd = 2.1, lty = 2)
        } else {
          lines(pdat$date, 100 * pdat[[y_col]],
                col = "black", lwd = 2.3, lty = 1)
        }
      }
    }
  }

  par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0),
      oma = c(0, 0, 0, 0))
  plot.new()
  legend("bottom",
         legend = calibration_labels,
         col = c("gray65", "gray35", "black"),
         lty = c(3, 2, 1),
         lwd = c(2.0, 2.1, 2.3),
         bg = "white", box.col = "gray80",
         ncol = 3, inset = 0.01, xpd = NA, cex = 1.0)
}

bin_rmse_for_model <- function(area, model = c("hrr", "hrr_refit",
                                               "ngmmr_spot", "ngmmr_fwd")) {
  model <- match.arg(model)
  target_results <- readRDS(file.path(quartic_out_dir(area, FALSE),
                                      "all_results.rds"))
  hrr_ref <- hrr_reference_model(area)
  hrr_form_bins <- NULL
  if (model == "hrr_refit") {
    hrr_form_bins <- make_hrr_form_refit_bins(
      area, file.path(getwd(), "outputs", "comment_figures")
    )
  }
  model_results <- NULL
  if (model %in% c("ngmmr_spot", "ngmmr_fwd")) {
    model_results <- readRDS(file.path(
      quartic_out_dir(area, model == "ngmmr_fwd"),
      "all_results.rds"
    ))
  }

  get_model_bins <- function(i, slot, h_label) {
    if (model == "hrr") {
      hrr_ref[[i]][[slot]]
    } else if (model == "hrr_refit") {
      tmp <- hrr_form_bins[hrr_form_bins$month == i &
                             hrr_form_bins$horizon == h_label, ]
      tmp <- tmp[order(tmp$bin), ]
      tmp$q_hrr_form_refit_bin
    } else {
      model_results[[i]]$ngmmr[[slot]]
    }
  }

  out <- list()
  row_id <- 1L
  for (h in c("5y", "10y", "5y5y")) {
    slot <- switch(h, "5y" = "g5", "10y" = "g10", "5y5y" = "fwd")
    err <- numeric(0)
    tail_err <- numeric(0)
    for (i in seq_along(target_results)) {
      model_bins <- get_model_bins(i, slot, h)
      target_bins <- target_results[[i]]$target[[slot]]
      err <- c(err, model_bins - target_bins)
      tail_err <- c(tail_err, sum(model_bins[7:8]) - sum(target_bins[7:8]))
    }
    out[[row_id]] <- data.frame(
      horizon = h,
      bins = rmse_pp(err),
      tail4 = rmse_pp(tail_err)
    )
    row_id <- row_id + 1L
  }
  do.call(rbind, out)
}

make_quartic_rmse_table <- function(output_dir) {
  models <- c("hrr", "hrr_refit", "ngmmr_spot", "ngmmr_fwd")
  labels <- c(
    hrr = "HRR",
    hrr_refit = "HRR-refit",
    ngmmr_spot = "RGNMM 5y/10y",
    ngmmr_fwd = "RGNMM + fwd."
  )

  rows <- list()
  row_id <- 1L
  for (area in c("US", "EZ")) {
    for (model in models) {
      rm <- bin_rmse_for_model(area, model)
      rows[[row_id]] <- data.frame(
        area = area,
        model = labels[[model]],
        bins_5y = rm$bins[rm$horizon == "5y"],
        bins_10y = rm$bins[rm$horizon == "10y"],
        bins_5y5y = rm$bins[rm$horizon == "5y5y"],
        tail4_5y = rm$tail4[rm$horizon == "5y"],
        tail4_10y = rm$tail4[rm$horizon == "10y"],
        tail4_5y5y = rm$tail4[rm$horizon == "5y5y"]
      )
      row_id <- row_id + 1L
    }
  }
  table <- do.call(rbind, rows)

  area_label <- ifelse(table$area == "US", "U.S.", "EA")
  area_print <- area_label
  area_print[duplicated(area_print)] <- ""
  tex_rows <- sprintf(
    "%s & %s & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f \\\\",
    area_print, table$model, table$bins_5y, table$bins_10y,
    table$bins_5y5y, table$tail4_5y, table$tail4_10y,
    table$tail4_5y5y
  )
  tex_rows <- append(tex_rows, "\\addlinespace", after = 4)
  tex <- c(
    "\\begingroup",
    "\\setlength{\\tabcolsep}{3.5pt}",
    "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}llrrrrrr@{}}",
    "\\toprule",
    "Area & Model & 5y bins & 10y bins & Fwd. bins & 5y $>4\\%$ & 10y $>4\\%$ & Fwd. $>4\\%$ \\\\",
    "\\midrule",
    tex_rows,
    "\\bottomrule",
    "\\end{tabular*}",
    "\\endgroup"
  )
  write.csv(table, file.path(output_dir, "RMSE_HRR_HRRrefit_quartic_RGNMM.csv"),
            row.names = FALSE)
  writeLines(tex, file.path(output_dir, "RMSE_HRR_HRRrefit_quartic_RGNMM.tex"))
  table
}

main <- function() {
  out_dir <- file.path(getwd(), "outputs", "comment_figures")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  series <- make_physical_probability_series()
  plot_physical_probability_comparison(
    series,
    file.path(out_dir, "P_tail_HRR_quartic_spot_quartic_5y5y.pdf")
  )

  rmse_table <- make_quartic_rmse_table(out_dir)
  print(rmse_table)
  message("Done.")
}

if (sys.nframe() == 0) {
  main()
}
