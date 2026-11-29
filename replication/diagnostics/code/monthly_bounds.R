# Draw the strict-threshold monthly P/Q bounds in base R.

args <- commandArgs(trailingOnly=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
folder <- normalizePath(file.path(dirname(script),'../lp_bounds'))
source(file.path(dirname(script),'base_figures.R'),local=TRUE)
scenario <- if (length(args)>1L) match.arg(args[2], c("one_loss", "free", "fixed")) else "one_loss"
filename <- switch(scenario, one_loss="monthly_risk_adjustment_bounds_one_loss.pdf",
                   free="monthly_risk_adjustment_bounds_free_ten_year.pdf",
                   fixed="monthly_risk_adjustment_bounds.pdf")
output <- if (length(args)) args[1] else file.path(folder, filename)
fixed_ten_year <- scenario == "fixed"
loss_moment <- 5.45*1.03^3/(5.45-3)
hrr <- 1/(1+.356*(loss_moment-1))
stopifnot(round(hrr,3)==.663)

bounds <- subset(read.csv(file.path(folder, "mixed_path_bounds.csv")), source == "strict_spot")
stopifnot(nrow(bounds)==332L, anyDuplicated(bounds[c("country","month")])==0L)
prefix <- switch(scenario, one_loss="one_loss_p_", free="block_overlap_p_", fixed="p_")
feasibility <- bounds[[switch(scenario, one_loss="one_loss_ok", free="block_overlap_ok", fixed="all_overlap_ok")]]
horizons <- c("5y", "10y", "5y5y")
data <- do.call(rbind, lapply(horizons, function(horizon) {
  q <- bounds[[paste0("q_", horizon)]]
  data.frame(bounds[c("country","date","month")], horizon=horizon, q=q, feasible=feasibility,
             lower=bounds[[paste0(prefix, horizon, "_min")]],
             upper=bounds[[paste0(prefix, horizon, "_max")]])
}))
stopifnot(nrow(data)==996L, all(data$q>0),
          all(is.finite(data$lower)==data$feasible),
          all(is.finite(data$upper)==data$feasible))

data$date <- as.Date(data$date)
data$lower_ratio <- data$lower/data$q
data$upper_ratio <- data$upper/data$q
data$begin_month <- as.Date(paste0(data$month,"-01"))
data$end_month <- as.Date(format(data$begin_month+32,"%Y-%m-01"))
data$region <- factor(data$country, levels=c("US","EZ"), labels=c("United States","Euro area"))
data$panel <- factor(data$horizon, levels=c("5y","10y","5y5y"),
                     labels=c("5y spot","10y spot","5y5y"))
data <- data[order(data$region, data$panel, data$begin_month), ]
data$segment <- ave(seq_len(nrow(data)), data$region, data$panel, FUN=function(rows) {
  gaps <- head(data$end_month[rows], -1) != tail(data$begin_month[rows], -1)
  status_changes <- diff(as.integer(data$feasible[rows])) != 0
  cumsum(c(TRUE, gaps | status_changes))
})
periods <- split(data, list(data$region, data$panel, data$segment), drop=TRUE)
is_feasible <- vapply(periods, function(period) period$feasible[1], logical(1))

# Extend the bounds at each end of a feasible run to the month boundary.
# This also displays the bounds for isolated feasible months.
feasible <- do.call(rbind, c(list(data[FALSE, ]), lapply(periods[is_feasible], function(period) {
  first <- period[1, ]
  last <- period[nrow(period), ]
  first$date <- first$begin_month
  last$date <- last$end_month
  rbind(first, period, last)
})))

# Draw a single rectangle for each run of consecutive infeasible months.
infeasible <- do.call(rbind, c(list(data[FALSE, ]), lapply(periods[!is_feasible], function(period) {
  shade <- period[1, ]
  shade$end_month <- tail(period$end_month, 1)
  shade
})))
xlim <- range(c(data$begin_month, data$end_month))
# Use a common vertical scale for the two free-frequency specifications.
axis_prefix <- if (fixed_ten_year) "p_" else "block_overlap_p_"
axis_limits <- vapply(horizons, function(horizon) {
  limits <- as.matrix(bounds[paste0(axis_prefix, horizon, c("_min", "_max"))])
  range(limits/bounds[[paste0("q_", horizon)]], na.rm=TRUE)
}, numeric(2))
axis_bounds <- range(axis_limits, hrr)
ylim <- axis_bounds + diff(axis_bounds)*c(-.035, .06)
y_ticks <- if (fixed_ten_year) seq(.3, .8, .1) else seq(.2, 1.2, .2)
band_fill <- "grey90"
missing_fill <- "grey76"

draw <- function() {
  par(family="serif", las=1, mgp=c(2.4, .55, 0), tck=-.02,
      oma=c(.3, .4, 1.75, .3), lend="butt")
  layout(rbind(matrix(1:6, ncol=2, byrow=TRUE), c(7, 7)),
         heights=c(1, 1, 1, .23))
  par(cex=1)

  for (panel_name in levels(data$panel)) {
    for (region_name in levels(data$region)) {
      par(mar=c(1.8, 3.0, .65, .7))
      plot(xlim, ylim, type="n", axes=FALSE, xlab="", ylab="",
           xaxs="i", yaxs="i")
      shade <- subset(infeasible, panel == panel_name & region == region_name)
      if (nrow(shade)) {
        rect(shade$begin_month, ylim[1], shade$end_month, ylim[2],
             col=missing_fill, border=NA)
      }

      panel_bounds <- subset(feasible, panel == panel_name & region == region_name)
      for (run in split(panel_bounds, panel_bounds$segment)) {
        polygon(c(run$date, rev(run$date)),
                c(run$lower_ratio, rev(run$upper_ratio)),
                col=band_fill, border=NA)
        lines(run$date, run$lower_ratio, lwd=1.15)
        lines(run$date, run$upper_ratio, lwd=1.15)
      }

      abline(h=hrr, lty=2, lwd=1.4)
      base_dates(xlim, gap.axis=.4)
      axis(2, at=y_ticks, labels=sprintf("%.1f", y_ticks))
      box(bty="l")
      if (region_name == levels(data$region)[1]) {
        mtext(panel_name, side=2, line=2.1, las=0, cex=1.10)
      }
      if (panel_name == levels(data$panel)[1]) {
        heading_x <- grconvertX(mean(as.numeric(xlim)), from="user", to="nic")
        mtext(region_name, side=3, outer=TRUE, at=heading_x, line=.25,
              font=1, cex=1.16)
      }
    }
  }

  par(mar=rep(0, 4))
  plot.new()
  plot.window(xlim=c(0, 1), ylim=c(0, 1))
  labels <- c("Admissible ratios", "Empty feasible set", "HRR (0.663)")
  legend_cex <- .98
  legend(.5, .54, legend=labels, text.width=strwidth(labels, cex=legend_cex)+.018,
         pch=c(22, 22, NA), pt.bg=c(band_fill, missing_fill, NA),
         col=c("black", missing_fill, "black"), pt.cex=1.15,
         lty=c(0, 0, 2), lwd=1.4, seg.len=2.5,
         horiz=TRUE, bty="n", xjust=.5, yjust=.5, cex=legend_cex)
}

grDevices::pdf(output, width=10.5, height=7.1, family="Times", pointsize=16.5,
               useDingbats=FALSE)
tryCatch(draw(), finally=grDevices::dev.off())
