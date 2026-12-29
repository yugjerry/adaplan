library(adaplan)

d <- data.frame(x = c(1:8, 1:12), y = c(-1:-8, -12:-1),
                a = rep(c(0, 1, 1, 1), 5))
calls <- list()
exact <- function(block, null, alternative) {
  calls[[length(calls) + 1L]] <<- block
  binom.test(sum(block$a), nrow(block), p = null, alternative = alternative)
}
tests <- list(
  shift = m_stat("x", null = c(value = 1)),
  decline = m_stat("y", alternative = "less"),
  binary = m_stat("a", null = 0.5, confirm = exact),
  spread = u_stat(function(a, b) (a$x - b$x)^2 / 2, null = 1),
  excluded = m_stat("y", confirm = function(...) stop("must not be called"))
)
fit <- adaplan(d, tests, grid = 8, alpha_screen = 0.5, alpha = 0.05)
r <- as.data.frame(fit)
held <- d[9:20, ]
p <- c(t.test(held$x, mu = 1, alternative = "greater")$p.value,
       t.test(held$y, alternative = "less")$p.value,
       binom.test(9, 12, alternative = "greater")$p.value)
h <- outer(held$x, held$x, function(x, y) (x - y)^2 / 2)
g <- rowSums(h) / (nrow(held) - 1)
se <- 2 * sd(g) / sqrt(nrow(held))
p <- c(p, pnorm((var(held$x) - 1) / se, lower.tail = FALSE))
stopifnot(identical(calls, list(held)), identical(r, fit$results),
          identical(r$hypothesis, names(tests)),
          identical(r$selected, c(rep(TRUE, 4), FALSE)),
          is.na(r$p_value[5]), !r$rejected[5],
          isTRUE(all.equal(r$std_error[4], se)),
          isTRUE(all.equal(r$estimate[4], var(held$x))),
          isTRUE(all.equal(r$p_value[1:4], p)),
          isTRUE(all.equal(r$p_adjusted[1:4], p.adjust(p, "bonferroni"))),
          identical(r$rejected[1:4], p <= 0.05 / 4), fit$cutoff == 0.05 / 4,
          is.na(fit$checkpoints$lookahead), is.na(fit$checkpoints$rollout))

d <- data.frame(x = c(1:6, rep(1, 6)), z = c(1:6, rep(-1, 6)))
fit <- adaplan(d, list(a = m_stat("x"),
                       b = m_stat("z", confirm = function(...) 0.04)), grid = 6, alpha = .05)
stopifnot(all(fit$results$selected), is.na(fit$results$p_value[1]),
          fit$results$p_adjusted[2] == .08, !any(fit$results$rejected),
          fit$results$status[1] == "zero reference scale")

d <- data.frame(y = c(-4:-1, 8:11, -8:-1))
fit <- adaplan(d, list(frozen = m_stat("y", alternative = "pilot", known_sd = 1)),
               grid = c(4, 8), warmup = 0.25)
stopifnot(fit$pilot == 8L, fit$stop_index == 2L,
          identical(fit$checkpoints$action, c("warm-up", "last split")),
          all(is.na(fit$checkpoints$lookahead)), !fit$results$selected,
          fit$results$alternative == "less", is.na(fit$cutoff))

empty <- adaplan(matrix(-3, ncol = 1, nrow = 16), grid = c(4, 8), warmup = 0)
stopifnot(empty$pilot == 8L, empty$checkpoints$action[1] == "no usable scores",
          empty$results$status == "ineligible", !empty$results$rejected,
          empty$results$hypothesis == "V1", is.na(empty$results$p_value))
zero <- adaplan(data.frame(x = c(rep(0, 4), 1:12)), huber_test("x"), grid = c(4, 8),
                warmup = 0)
stopifnot(identical(zero$checkpoints$eligible, c(0L, 1L)),
          zero$checkpoints$action[1] == "no usable scores", zero$pilot == 8L)
ties <- adaplan(data.frame(x = rep(-100, 16)), list(x = m_stat("x", known_sd = 1)),
                grid = c(4, 8), warmup = 0, seed = 3)
stopifnot(ties$pilot == 4, ties$checkpoints$D_hat == 0,
          ties$checkpoints$lookahead == 0, ties$checkpoints$rollout == 0)

f <- adaplan(data.frame(y = 1:20), list(u = u_stat(function(a, b, c)
  (a$y + b$y + c$y) / 3, degree = 3)), grid = 8)
stopifnot(isTRUE(all.equal(f$results$estimate, mean(9:20))))
