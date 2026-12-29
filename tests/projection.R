library(adaplan)
project <- utils::getFromNamespace(".u_projection", "adaplan")

brute <- function(data, kernel, degree) {
  tuples <- utils::combn(nrow(data), degree)
  h <- apply(tuples, 2L, function(ids) {
    do.call(kernel, lapply(ids, function(i) data[i, , drop = FALSE]))
  })
  vapply(seq_len(nrow(data)), function(i) mean(h[colSums(tuples == i) > 0]), 0)
}
d <- data.frame(x = c(-9, 1, 5, 0, 2, 3, 6, -4), y = c(1, 5, 2, 4, 3, 7, 8, 9))
kernels <- list(
  function(a, b) sign((a$x - b$x) * (a$y - b$y)),
  function(a, b, c) a$x * b$x * c$x,
  function(a, b, c, d) pmax(a$x, b$x, c$x, d$x)
)
for (i in seq_along(kernels)) {
  g <- project(d, kernels[[i]], i + 1L)
  stopifnot(isTRUE(all.equal(g, brute(d, kernels[[i]], i + 1L))))
}

wide <- data.frame(x = seq_len(400L))
g <- project(wide, function(a, b) a$x + b$x, 2L)
stopifnot(isTRUE(all.equal(g, wide$x + (sum(wide$x) - wide$x) / 399)))
g0 <- project(wide, function(a, b) rep(0.1, nrow(a)), 2L)
stopifnot(identical(g0, rep(0.1, 400L)))

for (bad in list(function(a, b) 0, function(a, b) a$x * Inf,
                 function(a, b) cbind(a$x), function(a, b) as.character(a$x))) {
  stopifnot(inherits(try(project(d, bad, 2L), silent = TRUE), "try-error"))
}
limit <- tryCatch(project(wide, kernels[[2L]], 3L), error = conditionMessage)
stopifnot(grepl("10,000,000", limit, fixed = TRUE))

variance <- u_stat(null = 1, projection = function(d) {
  z <- d$x - mean(d$x)
  n <- length(z)
  (n * z^2 + sum(z^2)) / (2 * (n - 1))
})
slow <- u_stat(function(a, b) (a$x - b$x)^2 / 2, null = 1)
a <- adaplan(wide, list(v = variance), grid = 80)
b <- adaplan(wide, list(v = slow), grid = 80)
stopifnot(isTRUE(all.equal(a$results, b$results)),
          isTRUE(all.equal(a$pilot_results, b$pilot_results)))
big <- data.frame(x = seq_len(10000))
fast <- adaplan(big, list(v = variance), grid = 5000)
stopifnot(isTRUE(all.equal(fast$results$estimate, var(5001:10000))),
          inherits(try(adaplan(big, list(v = slow), grid = 5000), silent = TRUE), "try-error"))
