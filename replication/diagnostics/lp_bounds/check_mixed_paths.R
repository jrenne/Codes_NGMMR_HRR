# Monthly bounds allowing each mixed inflation path to clear or miss the
# ten-year threshold, with a free or fixed conditional ten-year loss frequency.
args <- commandArgs()
script <- sub("^--file=", "", grep("^--file=", args, value=TRUE))
folder <- dirname(normalizePath(script))
original <- read.csv(file.path(folder, "monthly_bounds.csv"))
d <- 1 - (1 - .013)^5
m <- 5.45 * 1.03^3 / (5.45 - 3)
alpha <- .356
mu <- 1 + d * (m - 1)
full <- expand.grid(h1=0:1, h2=0:1, d1=0:1, d2=0:1, h10=0:1)
admissible <- with(full, h1*h2 <= h10 & h10 <= (h1 | h2))

get_solver <- function(states) {
  events <- t(as.matrix(states[c("h1", "h10", "h2")]))
  iid <- with(states, rbind(d1==0 & d2==0, d1==0 & d2==1,
                            d1==1 & d2==0, d1==1 & d2==1))
  price <- with(states, rbind(h1*m^d1, h10*m^(d1+d2), h2*m^(d1+d2)))
  overlap <- with(states, rbind(h1*(d1-alpha), h10*((d1 | d2)-alpha), h2*(d2-alpha)))
  matrices <- list(no_overlap=rbind(iid, price),
    block_overlap=rbind(iid, price, overlap[c(1,3),]),
    all_overlap=rbind(iid, price, overlap))
  function(q, mode, bounds=TRUE) {
    A <- matrices[[mode]]
    rhs <- c((1-d)^2, d*(1-d), d*(1-d), d^2, q*c(mu,mu^2,mu^2),
             rep(0, nrow(A)-7))
    solve <- function(objective, maximum=FALSE) {
      out <- boot::simplex(objective, A3=A, b3=rhs, maxi=maximum, n.iter=5000)
      if (out$solved == -1) return(NULL)
      stopifnot(out$solved==1, min(out$soln)> -1e-8,
                max(abs(A %*% out$soln-rhs)) < 1e-8)
      sum(objective*out$soln)
    }
    witness <- solve(rep(0,ncol(A)))
    if (is.null(witness)) return(list(ok=FALSE, limits=matrix(NA_real_,3,2)))
    limits <- matrix(NA_real_,3,2)
    if (bounds) for (h in 1:3) for (k in 1:2) limits[h,k] <- solve(events[h,],k==2)
    list(ok=TRUE, limits=limits)
  }
}
weak <- get_solver(full[admissible,])
strong <- get_solver(full[with(full, h10 == (h1 | h2)),])
one_loss <- get_solver(full[admissible & with(full, !(h10 & d1 & d2)),])
horizons <- c("5y","10y","5y5y")
rows <- lapply(seq_len(nrow(original)), function(j) {
  x <- original[j,]
  q <- unlist(x[c("q_5y","q_10y","q_5y5y")],use.names=FALSE)
  exact <- strong(q,"all_overlap")
  stopifnot(exact$ok == as.logical(x$all_overlap_fixed_ok))
  if (exact$ok) for (h in 1:3) for (k in 1:2) {
    expected <- x[[paste("all_overlap_fixed_p",horizons[h],c("min","max")[k],sep="_")]]
    stopifnot(abs(exact$limits[h,k]-expected)<1e-8)
  }
  without <- weak(q,"no_overlap",bounds=FALSE)
  blocks <- weak(q,"block_overlap")
  capped <- one_loss(q,"block_overlap")
  full_fit <- weak(q,"all_overlap")
  stopifnot(!full_fit$ok || (blocks$ok && without$ok), !blocks$ok || without$ok)
  stopifnot(!exact$ok || full_fit$ok)
  if (exact$ok) stopifnot(all(exact$limits[,1]>=full_fit$limits[,1]-1e-8),
                          all(exact$limits[,2]<=full_fit$limits[,2]+1e-8))
  if (full_fit$ok) stopifnot(all(blocks$limits[,1]<=full_fit$limits[,1]+1e-8),
                             all(blocks$limits[,2]>=full_fit$limits[,2]-1e-8))
  if (capped$ok) stopifnot(blocks$ok, all(blocks$limits[,1]<=capped$limits[,1]+1e-8),
                           all(blocks$limits[,2]>=capped$limits[,2]-1e-8))
  row <- data.frame(x[c("country","date","month","source","q_5y","q_10y","q_5y5y")],
    no_overlap_ok=without$ok, block_overlap_ok=blocks$ok, all_overlap_ok=full_fit$ok,
    one_loss_ok=capped$ok,
    p_5y_min=full_fit$limits[1,1], p_5y_max=full_fit$limits[1,2],
    p_10y_min=full_fit$limits[2,1], p_10y_max=full_fit$limits[2,2],
    p_5y5y_min=full_fit$limits[3,1], p_5y5y_max=full_fit$limits[3,2])
  for (h in seq_along(horizons)) {
    row[[paste0("block_overlap_p_", horizons[h], "_min")]] <- blocks$limits[h,1]
    row[[paste0("block_overlap_p_", horizons[h], "_max")]] <- blocks$limits[h,2]
    row[[paste0("one_loss_p_", horizons[h], "_min")]] <- capped$limits[h,1]
    row[[paste0("one_loss_p_", horizons[h], "_max")]] <- capped$limits[h,2]
  }
  row
})
write.csv(do.call(rbind, rows), file.path(folder, "mixed_path_bounds.csv"), row.names=FALSE, na="")
cat("Verified strong-shock feasibility and all fixed-frequency endpoints with the R simplex solver.\n")

mixed_rows <- do.call(rbind, rows)
format_ranges <- function(data, feasible, prefix, scenario) {
  keep <- feasible & data$source %in% c("strict_spot","published_spot")
  x <- data[keep,]
  out <- x[c("country","date","month","source")]
  out$scenario <- scenario
  for (h in horizons) {
    out[[paste0("q_",h,"_percent")]] <- 100*x[[paste0("q_",h)]]
    for (side in c("min","max")) {
      bound <- paste0("p_",h,"_",side)
      out[[paste0(bound,"_percent")]] <- 100*x[[paste0(prefix,bound)]]
    }
  }
  out
}
compatible <- rbind(
  format_ranges(original,as.logical(original$all_overlap_fixed_ok),"all_overlap_fixed_","one_block_suffices_d_fixed"),
  format_ranges(original,as.logical(original$all_overlap_rare_ok),"all_overlap_rare_","one_block_suffices_d_capped"),
  format_ranges(mixed_rows,mixed_rows$all_overlap_ok,"","mixed_path_can_miss_d_fixed")
)
stopifnot(all(complete.cases(compatible)),anyDuplicated(compatible[c("country","date","source","scenario")])==0)
write.csv(compatible[order(compatible$source,compatible$scenario,compatible$country,compatible$date),],
          file.path(folder,"compatible_dates.csv"),row.names=FALSE)
