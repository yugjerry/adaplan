library(adaplan)

fails <- function(expr, pattern) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  stopifnot(grepl(pattern, msg, fixed = TRUE))
}
d <- data.frame(x = 1:20)
for (grid in list(integer(), 0, 20, 1, 19, 3.5, c(10, 4), c(5, 5), NA, Inf)) {
  fails(adaplan(d, grid = grid), "grid")
}
for (level in list(0, 1, NaN, "one", c(.1, .2))) {
  fails(adaplan(d, alpha = level), "alpha")
  fails(adaplan(d, alpha_screen = level), "alpha")
}
fails(adaplan(d, seed = -1), "seed")
fails(adaplan(d, seed = 2^31), "seed")
fails(adaplan(d, draws = 0), "draws")
for (share in list(-0.1, 1, NA_real_, TRUE, c(0.1, 0.2))) {
  fails(adaplan(d, warmup = share), "warmup")
}
fails(adaplan(d, warmup = 0.5, grid = c(4, 6)), "no larger pilot size")
fails(adaplan(d, shuffle = NA), "shuffle")
fails(adaplan(d, list(m_stat("x"))), "named list")
fails(adaplan(d, list(a = m_stat("x"), a = m_stat("x"))), "named list")
fails(adaplan(d, list(a = m_stat("z"))), "Unknown column")
fails(adaplan(d, list(a = u_stat(function(a, b) a$x + b$x)), grid = 3), "grid")
fails(adaplan(d, list(bad = m_stat(function(x) 1))), "'bad' at pilot")
fails(adaplan(d, list(bad = m_stat(function(x) x$x * Inf))), "finite")
fails(adaplan(d, list(bad = signed_rank_test("x", gamma = 0.5))), "gamma")
for (m in c(3, 17)) fails(adaplan(d, signed_rank_test("x"), grid = m), "grid")
fails(adaplan(data.frame(x = c(0, 1:19)), list(bad = signed_rank_test("x"))), "zeros")
fails(adaplan(data.frame(x = c(-1, 1:19)), list(bad = signed_rank_test("x"))), "tied")
fails(adaplan(data.frame(x = c(1:10, NA_real_, 12:20)), grid = 10), "confirmation")
fails(m_stat("x", known_sd = 0), "known_sd")
fails(m_stat("x", alternative = "two.sided"), "alternative")
fails(m_stat("x", scale = -1), "scale")
fails(u_stat(mean, degree = 1), "degree")
fails(u_stat(7), "kernel")
fails(u_stat(mean, projection = mean), "exactly one")
fails(adaplan(d, list(bad = u_stat(projection = function(d) 1))), "projection")
fails(huber_test("x", clip = 0), "clip")
fails(adaplan(d, list(a = m_stat("x", confirm = function(d, ...)
  t.test(d$x))), grid = 8), "htest alternative")
for (bad in list(NA, 2, c(.1, .2), NULL, TRUE)) {
  fails(adaplan(d, list(a = m_stat("x", confirm = function(...) bad)), grid = 8),
        "p-value")
}
grid <- utils::getFromNamespace(".validate_grid", "adaplan")
stopifnot(identical(grid(NULL, 100, 2), seq(10L, 80L, 2L)),
          identical(grid(NULL, 8, 4), 4L),
          identical(grid(NULL, 400, 2), seq(40L, 320L, 8L)))
