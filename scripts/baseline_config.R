## Shared names for the baseline real-Q estimates used by the comment.

baseline_real_q_suffix <- function(theta_shrink = TRUE,
                                   include_forward = FALSE) {
  target_tag <- if (include_forward) {
    "fullsupport_fwdproxy_fwdBin1_fwdTail1_"
  } else {
    "fullsupport_spot_only_"
  }
  suffix <- paste0(
    "_real_Q_refit_smooth_row_poly4_finegrid_targets_",
    "hightailbin1_tailmoment2_",
    target_tag,
    "lrMean2p5W10_lrExtremeCap20W5_lrExtremeFloor2W5"
  )
  if (theta_shrink) {
    suffix <- paste0(suffix, "_thetaShrinkW0p01")
  }
  suffix
}

baseline_real_q_dir <- function(area, theta_shrink = TRUE,
                                include_forward = FALSE,
                                absolute = TRUE) {
  root <- if (absolute) getwd() else "."
  file.path(root, "outputs",
            paste0(area, baseline_real_q_suffix(theta_shrink,
                                                include_forward)))
}
