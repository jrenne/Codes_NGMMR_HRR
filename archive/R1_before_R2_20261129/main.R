## Main replication script. Run from the R project root.

# FALSE regenerates the paper outputs from the stored estimates. TRUE first
# re-estimates both target specifications for the United States and euro area.
REESTIMATE <- FALSE

# Disaster calibration used only in the real-Q to P mapping:
# - "per_period" uses HRR's 35.6% and 8.5% values in every extreme-state year.
# - "five_year_episode" chooses per-period probabilities so that the chance of
#   at least one disaster over five years, starting in the corresponding
#   extreme inflation state, equals 35.6% and 8.5%.
DISASTER_CALIBRATION <- "five_year_episode"

# Parallel workers used for date-level estimation and probability series.
AREAS <- c("US", "EZ")
N_CORES <- 8

# Each date-level fit alternates between nlminb and Nelder-Mead NB_LOOP times.
# The two iteration limits apply to one pass of the corresponding algorithm.
NB_LOOP <- 3
NLMINB_ITER <- 20
NM_ITER <- 1000

source(file.path("scripts", "baseline_config.R"))

run_side_effect_script <- function(file) {
  sys.source(file.path("scripts", file), envir = new.env(parent = globalenv()))
}

source_script <- function(file) {
  source(file.path("scripts", file), local = globalenv())
}

run_script_main <- function(file) {
  source_script(file)
  get("main", envir = globalenv())()
}

set_env <- function(...) {
  values <- list(...)
  keys <- names(values)
  old <- Sys.getenv(keys, unset = NA_character_)
  do.call(Sys.setenv, values)
  invisible(old)
}

restore_env <- function(old) {
  for (key in names(old)) {
    if (is.na(old[[key]])) {
      Sys.unsetenv(key)
    } else {
      do.call(Sys.setenv, setNames(list(old[[key]]), key))
    }
  }
}

make_theta_center_file <- function(area, first_stage_dir,
                                   include_forward = FALSE) {
  results <- readRDS(file.path(first_stage_dir, "all_results.rds"))
  eta <- do.call(rbind, lapply(results, `[[`, "eta"))
  center <- colMeans(eta)
  scale <- apply(eta, 2, sd)
  scale <- pmax(scale, 0.5)
  out <- as.data.frame(t(c(center, scale)))
  names(out) <- c(paste0("eta", seq_along(center)),
                  paste0("eta", seq_along(scale), "_scale"))
  target_tag <- if (include_forward) "with_forward" else "spot_only"
  center_dir <- file.path("tempo", "smooth_row_poly4_real_q_shrinkage",
                          target_tag)
  dir.create(center_dir, showWarnings = FALSE, recursive = TRUE)
  center_file <- file.path(center_dir,
                           paste0(area, "_theta_center_mean_poly4_scaled.csv"))
  write.csv(out, center_file, row.names = FALSE)
  center_file
}

make_eta_start_file <- function(area, first_stage_dir,
                                include_forward = FALSE) {
  results <- readRDS(file.path(first_stage_dir, "all_results.rds"))
  eta <- do.call(rbind, lapply(results, `[[`, "eta"))
  out <- data.frame(month = seq_len(nrow(eta)), eta)
  names(out) <- c("month", paste0("eta", seq_len(ncol(eta))))
  target_tag <- if (include_forward) "with_forward" else "spot_only"
  start_dir <- file.path("tempo", "smooth_row_poly4_real_q_shrinkage",
                         target_tag)
  dir.create(start_dir, showWarnings = FALSE, recursive = TRUE)
  start_file <- file.path(start_dir,
                          paste0(area, "_eta_start_first_stage_poly4.csv"))
  write.csv(out, start_file, row.names = FALSE)
  start_file
}

estimate_area <- function(area, theta_center_file = "",
                          theta_shrink_weight = "0.01",
                          eta_start_file = "",
                          include_forward = FALSE) {
  # Fixed paper specification: real-Q targets, full support, twelve-parameter
  # quartic logits, high-tail moment weight 2, and weak long-run plausibility
  # penalties. The final fit shrinks each date toward its area-specific center.
  old <- set_env(
    AREA = area,
    N_CORES = as.character(N_CORES),
    NB_LOOP = as.character(NB_LOOP),
    NLMINB_ITER = as.character(NLMINB_ITER),
    NM_ITER = as.character(NM_ITER),
    TARGET_MEASURE = "real",
    MODEL_VARIANT = "smooth_row_poly4",
    Q_MASK = "full",
    TAIL_WEIGHT_SIDE = "high",
    TAIL_BIN_WEIGHT = "1",
    TAIL_MOMENT_WEIGHT = "2",
    INCLUDE_5Y5Y_TARGET = if (include_forward) "1" else "0",
    FWD_MODEL_OBJECT = "proxy",
    FWD_BIN_WEIGHT = if (include_forward) "1" else "0",
    FWD_TAIL_BIN_WEIGHT = if (include_forward) "1" else "0",
    LR_MEAN_TARGET_PCT = "2.5",
    LR_MEAN_WEIGHT = "10",
    LR_EXTREME_CAP = "0.20",
    LR_EXTREME_WEIGHT = "5",
    LR_EXTREME_FLOOR = "0.02",
    LR_EXTREME_FLOOR_WEIGHT = "5",
    PERSISTENCE_WEIGHT = "0",
    THETA_CENTER_FILE = theta_center_file,
    THETA_SHRINK_WEIGHT = theta_shrink_weight,
    ETA_START_FILE = eta_start_file
  )
  on.exit(restore_env(old), add = TRUE)

  run_script_main("estimate_rn_matrix.R")
}

required_estimation_outputs <- function() {
  files <- unlist(lapply(AREAS, function(area) {
    unlist(lapply(c(FALSE, TRUE), function(include_forward) {
      out_dir <- baseline_real_q_dir(area, theta_shrink = TRUE,
                                     include_forward = include_forward,
                                     absolute = FALSE)
      file.path(out_dir, c("all_results.rds", "ngmmr_Qr_matrices.rds",
                           "diagnostics.csv"))
    }))
  }))
  files
}

check_estimation_outputs <- function() {
  missing <- required_estimation_outputs()[!file.exists(required_estimation_outputs())]
  if (length(missing) > 0) {
    stop(
      "Existing estimates are missing. Set REESTIMATE <- TRUE or restore:\n",
      paste0(" - ", missing, collapse = "\n"),
      call. = FALSE
    )
  }
}

run_all <- function() {
  message("\n1. Three-date Epstein-Zin example")
  run_side_effect_script("three_date_ez_example.R")

  if (REESTIMATE) {
    message("\n2. Estimating real risk-neutral matrices")
    for (include_forward in c(FALSE, TRUE)) {
      target_label <- if (include_forward) "5y/10y + forward" else "5y/10y"
      for (area in AREAS) {
        message(sprintf("\n--- %s: first-stage real-Q fit (%s) ---",
                        area, target_label))
        estimate_area(area, theta_center_file = "",
                      theta_shrink_weight = "0",
                      include_forward = include_forward)
        first_stage_dir <- baseline_real_q_dir(area, theta_shrink = FALSE,
                                               include_forward = include_forward,
                                               absolute = FALSE)
        theta_center_file <- make_theta_center_file(area, first_stage_dir,
                                                    include_forward)
        eta_start_file <- make_eta_start_file(area, first_stage_dir,
                                              include_forward)
        message(sprintf("\n--- %s: final real-Q fit with shrinkage (%s) ---",
                        area, target_label))
        estimate_area(area, theta_center_file = theta_center_file,
                      theta_shrink_weight = "0.01",
                      eta_start_file = eta_start_file,
                      include_forward = include_forward)
      }
    }
  } else {
    message("\n2. Reusing existing real risk-neutral matrix estimates")
    check_estimation_outputs()
  }

  message("\n3. Ratio and physical-probability figures")
  run_script_main("make_ratio_and_probability_figures.R")

  message("\n4. Real-Q fit figure")
  run_script_main("make_fit_diagnostics.R")

  message("\n5. Baseline probability comparison and RMSE table")
  run_script_main("make_quartic_baseline_comparison.R")

  message("\nDone. Main outputs have been regenerated.")
}

run_all()
