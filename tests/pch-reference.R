library(adaplan)

RNGkind("Mersenne-Twister", "Inversion")
set.seed(2)
study <- function(mu) {
  y <- sweep(matrix(rnorm(120 * 12), 120, 12), 2, mu, "+")
  colnames(y) <- paste0("outcome_", seq_len(12))
  y
}
a <- study(c(0.5, 0.4, rep(c(0.3, -0.3), 5)))
b <- study(c(0.4, 0.5, rep(c(-0.3, 0.3), 5)))

fit <- adaplan(list(a = a, b = b), tests = pch_test(),
               grid = c(12, 24, 36, 48), draws = 4, seed = 9)
path <- fit$checkpoints

close_to <- function(x, target) {
  isTRUE(all.equal(x, target, tolerance = 1e-5, scale = 1, check.attributes = FALSE))
}
stopifnot(
  fit$pilot == 24L,
  all(path$pilot == c(12, 24)),
  all(path$selected == c(8, 4)),
  close_to(path$D_hat, c(1.7877218302, 1.9853612405)),
  identical(path$action, c("warm-up", "stop")),
  close_to(path$lookahead, c(NA, 1.9819541542)),
  close_to(path$rollout, c(NA, 1.7571068706))
)

selected <- c(1, 2, 9, 11)
heldout_p <- function(y) {
  pnorm(colSums(y[25:120, selected]) / sqrt(96), lower.tail = FALSE)
}
p <- pmax(heldout_p(a), heldout_p(b))
results <- fit$results
stopifnot(
  identical(unname(which(results$selected)), as.integer(selected)),
  identical(unname(which(results$rejected)), 1:2),
  all(is.na(results$p_value[-selected])),
  max(abs(results$p_value[selected] - p)) < 1e-12,
  max(abs(results$p_adjusted[selected] - pmin(1, 4 * p))) < 1e-12
)
