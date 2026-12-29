library(adaplan)
set.seed(6)
gap <- 0.4 + 1.5 * runif(140)
diffs <- matrix(rnorm(140 * 8), 140) +
  outer(gap, c(0.45, -0.4, 0, 0, 0.05, -0.1, 0, 0.05))
diffs[seq(1, 140, 4), 2] <- NA_real_
diffs[seq(1, 140, 7), 3] <- NA_real_
diffs[1:12, 8] <- NA_real_
colnames(diffs) <- paste0("d", 1:8)
d <- data.frame(gap = gap, diffs)
analyze <- function(data) {
  adaplan(data, dose_test("gap", gamma = 1.18), seed = 9, draws = 4, grid = c(12,24,36,48),
          warmup = 0)
}
x <- analyze(d)
y <- adaplan_dose(gap, diffs, gamma = 1.18, seed = 9, draws = 4, grid = c(12,24,36,48),
                  warmup = 0)
stopifnot(identical(x$results, y$results), identical(x$checkpoints, y$checkpoints),
          identical(x$results$hypothesis, colnames(diffs)),
          x$pilot == 36, x$settings$screen == "Sens-Val", x$cutoff == .1/3,
          identical(which(x$results$selected), c(1L,2L,6L)),
          identical(which(x$results$rejected), 1:2), x$results$n[2] == 78,
          x$results$status[8] == "ineligible", is.na(x$results$alternative[8]))
d[x$confirm_rows, "d2"] <- NA
y <- analyze(d)
stopifnot(identical(x$checkpoints, y$checkpoints),
          y$results$status[2] == "too few complete pairs",
          y$results$n[2] == 0, is.na(y$results$p_value[2]),
          !y$results$rejected[2], y$cutoff == x$cutoff)

z <- data.frame(gap = rep(1, 8), y = c(-1, rep(1, 7)))
f <- adaplan(z, dose_test("gap"), grid = 6)
stopifnot(f$results$selected, is.na(f$results$p_value),
          f$results$status == "degenerate weak-null score", !f$results$rejected)
