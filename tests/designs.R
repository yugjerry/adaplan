library(adaplan)
options(warnPartialMatchDollar = TRUE, warn = 2)

set.seed(612)
n <- 120
labels <- paste0("outcome", 1:4)
make_study <- function() {
  d <- matrix(rnorm(n * 4), n, dimnames = list(NULL, labels))
  sweep(d, 2, c(0.8, -0.8, 0.4, 0.2), "+")
}
a <- make_study()
b <- make_study()
c3 <- make_study()
grid <- c(16L, 32L, 48L, 64L)
dz <- runif(n, 0.4, 1.4)
state <- .Random.seed
stopifnot(
  identical(adaplan(a, gaussian_test(), seed = 7, grid = grid),
            adaplan_gaussian(a, seed = 7, grid = grid)),
  identical(adaplan(a, gaussian_test(), seed = 7, grid = grid),
            adaplan(a, mean_tests(labels, known_sd = 1), seed = 7, grid = grid)),
  identical(adaplan(a, matched_test(gamma = 1.5, clip = 2), warmup = 0.2,
                    seed = 6, grid = grid),
            adaplan_matched(a, gamma = 1.5, clip = 2, warmup = 0.2,
                            seed = 6, grid = grid)),
  identical(adaplan(a, matched_test(statistic = "signed_rank"), seed = 7, grid = grid),
            adaplan_matched(a, statistic = "signed_rank", seed = 7, grid = grid)),
  identical(adaplan(a, dose_test(dz, gamma = 1.2), seed = 7, grid = grid),
            adaplan_dose(dz, a, gamma = 1.2, seed = 7, grid = grid)),
  identical(.Random.seed, state)
)

views <- list(east = a, west = b)
joint <- function(data) adaplan(data, pch_test(), seed = 8, grid = grid, shuffle = TRUE)
fit <- joint(views)
arr <- array(c(a, b), dim = c(n, 4, 2), dimnames = list(NULL, labels, names(views)))
stopifnot(
  identical(fit, adaplan_pch(views, seed = 8, grid = grid, shuffle = TRUE)),
  identical(fit, joint(arr)),
  identical(fit, joint(list(east = a, west = b[, 4:1]))),
  identical(fit$results$hypothesis, labels),
  identical(fit$view_results$view, rep(names(views), 4)),
  !any(fit$results$rejected & !fit$results$selected),
  !length(intersect(fit$pilot_rows, fit$confirm_rows)),
  identical(.Random.seed, state)
)
changed <- views
for (j in seq_along(changed)) changed[[j]][fit$confirm_rows, ] <- -9
alt <- joint(changed)
stopifnot(identical(fit$checkpoints, alt$checkpoints),
          identical(fit$pilot_results, alt$pilot_results),
          any(fit$results$rejected), !any(alt$results$rejected))

bad <- views
bad$east[fit$confirm_rows, !fit$results$selected] <- NA_real_
stopifnot(any(!fit$results$selected), identical(joint(bad), fit))

three <- list(east = a, west = b, south = c3)
sds <- c(south = 1.5, east = 1.2, west = .7)
replication <- pch_test(r = 2, known_sd = sds, null = .1, alternative = "less")
f <- adaplan(three, replication, grid = grid, seed = 10, alpha = .05)
p <- function(ids) {
  ps <- vapply(names(three), function(v) {
    mu <- colMeans(three[[v]][ids, , drop = FALSE])
    pnorm((mu - .1) * sqrt(length(ids)) / sds[v])
  }, numeric(4))
  pmin(1, 2 * apply(ps, 1, function(row) sort(row)[2]))
}
selected <- p(f$pilot_rows) <= .75
expected <- p(f$confirm_rows)[selected]
stopifnot(any(selected), identical(unname(selected), f$results$selected),
          max(abs(expected - f$results$p_value[selected])) < 1e-12,
          max(abs(p.adjust(expected, "bonferroni") - f$results$p_adjusted[selected])) < 1e-12)
at_least <- utils::getFromNamespace(".at_least", "adaplan")
pr <- c(.2, .5, .7)
stopifnot(abs(at_least(3, 2, function(j) pr[j]) -
                (.2*.5 + .2*.7 + .5*.7 - 2*prod(pr))) < 1e-14)

d <- data.frame(a = a[, 1], b = b[, 1], c = c3[, 1], x = a[, 3], y = b[, 3])
tests <- list(triple = pch_test(c("a", "b", "c"), r = 2),
              location = gaussian_test("x"),
              both = pch_test(c("a", "b")),
              signed = u_stat(function(a, b) sign(a$y + b$y)),
              change = m_stat(function(d) d$x + d$y))
mix <- adaplan(d, tests, grid = grid, seed = 6, draws = 4)
r <- mix$results
held <- d[mix$confirm_rows, ]
pabc <- pnorm(-sqrt(nrow(held)) * colMeans(held[1:3]))
stopifnot(identical(r$hypothesis, names(tests)), all(r$selected),
          mix$cutoff == 0.1/5, max(mix$checkpoints$D_hat) <= 5,
          all(abs(r$p_adjusted - p.adjust(r$p_value, "bonferroni")) < 1e-12),
          abs(r$p_value[1] - min(1, 2 * sort(pabc)[2])) < 1e-12,
          abs(r$p_value[3] - max(pabc[1:2])) < 1e-12,
          identical(mix$view_results$view, c("a","b","c","a","b")),
          max(abs(mix$view_results$p_value - pabc[c(1:3,1:2)])) < 1e-12)

fails <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  stopifnot(grepl(pattern, msg, fixed = TRUE))
}
fails(adaplan(views), "pch_test")
fails(joint(list(a, b[-1, ])), "number of rows")
fails(joint(list(a, b[, -1])), "matching outcomes")
fails(joint(list(a, unname(b))), "every study")
fails(adaplan(views, pch_test(r = 3)), "exceed")
fails(adaplan(views, pch_test(known_sd = c(east = 1, south = 2))), "view names")
fails(pch_test(r = 1), "integer")
fails(adaplan(d, pch_test("a")), "at least two")
fails(adaplan(d, pch_test(c("a", "missing"))), "Unknown column")
fails(adaplan(d, list(m = dose_test("a"))), "separate dose family")
fails(adaplan(d, dose_test("a"), alpha_screen = .75), "Sens-Val")
fails(adaplan(d, dose_test(dz[-1])), "gap per row")
fails(adaplan(d, dose_test("a", columns = "a")), "separate from")
fails(adaplan(d, dose_test(rep(0, n))), "strictly positive")
fails(gaussian_test(known_sd = 0), "known_sd")
