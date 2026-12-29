library(adaplan)

plan <- utils::getFromNamespace(".dose_plan", "adaplan")
confirm <- utils::getFromNamespace(".dose_confirm", "adaplan")
screen <- utils::getFromNamespace(".dose_screen", "adaplan")
root <- utils::getFromNamespace(".sensval_root", "adaplan")

RNGkind("Mersenne-Twister", "Inversion")
set.seed(6)
dz <- 0.4 + 1.5 * runif(140)
dr <- matrix(rnorm(140 * 8), 140) +
  outer(dz, c(0.45, -0.4, 0, 0, 0.05, -0.1, 0, 0.05))
dr[seq(1, 140, 4), 2] <- NA_real_
dr[seq(1, 140, 7), 3] <- NA_real_
dr[1:12, 8] <- NA_real_
d <- data.frame(dz = dz, dr)
tests <- setNames(lapply(names(d)[-1L], function(s)
  list(score = s, exposure = "dz", gamma = 1.18)), names(d)[-1L])
opts <- list(grid = c(12, 24, 36, 48), total = nrow(d), alpha = 0.1,
             draws = 4, rollout_seed = 9, warmup = 0)
state <- .Random.seed
f <- plan(d, seq_len(nrow(d)), tests, opts)
near <- function(actual, expected, tolerance = 1e-6)
  isTRUE(all.equal(actual, expected, tolerance = tolerance, scale = 1))
stopifnot(
  identical(state, .Random.seed),
  f$pilot == 36, f$stop_index == 3L,
  identical(which(f$selected), c(1L, 2L, 6L)),
  identical(f$summaries$direction, c(1, -1, 1, 1, 1, -1, -1, NA)),
  near(f$checkpoints$selected, c(7, 5, 3)),
  near(f$checkpoints$D_hat, c(1.9857921027, 2.9660573125, 2.5524617279)),
  near(f$checkpoints$lookahead, c(1.9266504544, 2.9922526146, 2.4791633579)),
  near(f$checkpoints$rollout, c(2.0271304528, NA, 2.4429063122))
)
held <- d[-seq_len(f$pilot), ]
h <- confirm(tests[f$selected], held, f$summaries$direction[f$selected])
stopifnot(near(h$n, c(104, 78, 104)),
          near(h$p_value, c(0.0002208637259498, 0.0000620027169845, 0.7231495124), 1e-10),
          identical(h$p_value <= opts$alpha / sum(f$selected), c(TRUE, TRUE, FALSE)))

ok <- !is.na(held$X2)
z <- held$dz[ok]
y <- held$X2[ok]
beta <- sum(z * y) / sum(z^2)
w <- -z * y / mean(z^2)
G <- 1.18^z
K <- (G + 1)^2 / (2 * G) * (w - (G - 1) / (G + 1) * abs(w))
stopifnot(near(h$estimate[2L], beta, 1e-12),
          near(h$sigma[2L], sd(z * (y - z * beta) / mean(z^2)), 1e-12),
          near(h$p_value[2L], pnorm(-sqrt(length(K)) * mean(K) / sd(K)), 1e-12))
for (units in c(1e-200, 1e200)) {
  tmp <- held
  tmp$X2 <- units * tmp$X2
  scaled <- confirm(tests[2], tmp, -1)
  stopifnot(near(scaled$p_value, h$p_value[2], 1e-12))
}

changed <- d
changed[-seq_len(f$pilot), -1L] <- NA_real_
stopifnot(identical(plan(changed, seq_len(nrow(d)), tests, opts), f))
empty <- confirm(tests[1], changed[-seq_len(f$pilot), ], 1)
stopifnot(is.na(empty$p_value), empty$n == 0)

stopifnot(near(root(c(1, 1, -1, -1), c(0, 1, 0, 1)), c(0, 0.5, 0.5, 1)))
toggle <- function(divisor) seq_len(4L) <= if (divisor >= 3) 2 else 3
stopifnot(sum(screen(4L, toggle)) == 2L)

transient <- function(divisor) seq_len(4L) <= if (divisor == 4) 1 else if (divisor >= 3) 2 else 3
stopifnot(sum(screen(4L, transient)) == 2L,
          sum(screen(4L, transient, simulated = TRUE)) == 3L)

bad <- held
bad$dz[1] <- 0
stopifnot(inherits(try(confirm(tests[1], bad, 1), silent = TRUE), "try-error"))
bad$dz[1] <- 1
bad$X1[1] <- Inf
stopifnot(inherits(try(confirm(tests[1], bad, 1), silent = TRUE), "try-error"))
bad$X1[1] <- 1
bad$dz[1] <- 1e5
stopifnot(inherits(try(confirm(tests[1], bad, 1), silent = TRUE), "try-error"))
