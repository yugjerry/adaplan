library(adaplan)
set.seed(2)
study <- function(mu) {
  y <- sweep(matrix(rnorm(120 * 12), 120, 12), 2, mu, "+")
  colnames(y) <- paste0("outcome_", seq_len(12))
  y
}
east <- study(c(0.5, 0.4, rep(c(0.3, -0.3), 5)))
west <- study(c(0.4, 0.5, rep(c(-0.3, 0.3), 5)))
studies <- list(east = east, west = west)

fit <- adaplan(studies, pch_test(), seed = 9)
print(fit)
print(fit$checkpoints, digits = 4)
print(subset(fit$view_results, hypothesis == "outcome_9",
             select = c(view, estimate, std_error, p_value)))

held <- fit$confirm_rows
keep <- fit$results$selected
study_p <- function(y) {
  z <- colSums(y[held, keep, drop = FALSE]) / sqrt(length(held))
  pnorm(z, lower.tail = FALSE)
}
joint_p <- pmax(study_p(east), study_p(west))
stopifnot(all(abs(joint_p - fit$results$p_value[keep]) < 1e-12))

set.seed(123)
mu <- c(seq(2, 3, length.out = 12), 0, rep(-5, 487)) / sqrt(400)
Y <- sweep(matrix(rnorm(400 * 500), 400, 500), 2, mu, "+")
means <- adaplan(Y, gaussian_test(), seed = 42)
print(means)

set.seed(31)
D <- data.frame(speed = rnorm(200, -1), accuracy = rnorm(200, 0.9))
paired <- adaplan(D, matched_test(gamma = 2), seed = 42)
print(paired)

set.seed(6)
gap <- runif(140, 0.4, 1.9)
dr <- matrix(rnorm(140 * 8), 140) +
  outer(gap, c(0.45, -0.4, 0, 0, 0.05, -0.1, 0, 0.05))
dr[seq(1, 140, 4), 2] <- NA_real_
dr[seq(1, 140, 7), 3] <- NA_real_
dr[1:14, 8] <- NA_real_
pairs <- data.frame(gap, dr)
dose <- adaplan(pairs, dose_test("gap"), seed = 9)
print(subset(dose$results, selected,
             select = c(hypothesis, n, estimate, p_adjusted, rejected)))
