print.adaplan_fit <- function(x, ...) {
  r <- x$results
  cat(sprintf("AdaPlan   |   checkpoint %d of %d   |   %s\n",
              x$stop_index, length(x$settings$grid),
              x$checkpoints$action[x$stop_index]))
  cat(sprintf("Pilot %d   |   Confirmation %d   |   Family level %g\n",
              x$pilot, length(x$confirm_rows), x$settings$alpha))
  cat(sprintf("Selected %d of %d hypotheses. Rejected %d.\n",
              sum(r$selected), nrow(r), sum(r$rejected)))
  if (any(r$selected)) {
    cat(sprintf("Bonferroni cutoff %.5g per selected hypothesis.\n", x$cutoff))
    if (any(r$selected & is.na(r$p_value)))
      cat("Some selected tests could not be evaluated. See $results$status.\n")
    if (any(r$selected & r$calibration == "asymptotic normal"))
      cat("Some tests use an asymptotic normal calibration.\n")
    keep <- which(r$selected)
    show <- keep[seq_len(min(length(keep), 10L))]
    print(r[show, c("hypothesis", "alternative", "estimate", "p_value",
                    "p_adjusted", "rejected")], row.names = FALSE, digits = 4)
    if (length(show) < length(keep)) cat("First 10 selected tests shown. See $results.\n")
  }
  invisible(x)
}

as.data.frame.adaplan_fit <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame(x$results, row.names = row.names, optional = optional, ...)
}

plot.adaplan_fit <- function(x, ..., main = "AdaPlan stopping decisions",
                            xlab = "Pilot size", ylab = "Predicted discoveries",
                            ylim = NULL) {
  path <- x$checkpoints
  series <- as.matrix(path[, c("D_hat", "lookahead", "rollout")])
  color <- c("#116762", "#C45419", "#554EAA")
  shape <- c(16, 1, 17)
  lines <- c(1, 2, 3)
  limits <- range(series, finite = TRUE)
  span <- diff(limits)
  if (span == 0) span <- max(1, limits[2L] * 0.2)
  if (is.null(ylim))
    ylim <- c(max(0, limits[1L] - 0.1 * span), limits[2L] + 0.45 * span)
  ticks <- unique(round(seq(1, nrow(path), length.out = min(8L, nrow(path)))))
  graphics::plot(path$pilot, path$D_hat, type = "n", bty = "l", ylim = ylim, xaxt = "n",
                 main = main, xlab = xlab, ylab = ylab, ...)
  graphics::axis(1, at = path$pilot[ticks])
  graphics::abline(v = x$pilot, col = "grey75", lty = 3)
  graphics::matlines(path$pilot, series, type = "o", col = color,
                     pch = shape, lty = lines, lwd = 1.6)
  graphics::legend("top", legend = c("Stop now", "Look-ahead", "Rollout"),
                   col = color, lty = lines, pch = shape, bty = "n",
                   horiz = TRUE, cex = 0.85)
  invisible(x)
}
