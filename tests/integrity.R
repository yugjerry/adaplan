library(adaplan)

set.seed(202)
data <- data.frame(id = 1:160, x = rnorm(160, .65), y = rnorm(160, .3))
seen <- list()
score <- function(block) {
  seen[[length(seen) + 1L]] <<- block$id
  block$x
}
tests <- list(x = m_stat(score, known_sd = 1),
              y = u_stat(function(a, b) sign(a$y + b$y)),
              paired = huber_test("x", gamma = 1.2),
              ranks = signed_rank_test("y"))
run <- function(data) adaplan(data, tests, grid = c(16, 32, 48, 64, 80),
                              seed = 14, shuffle = TRUE, draws = 5)
state <- .Random.seed
a <- run(data)
stopifnot(identical(.Random.seed, state), a$results$selected[1],
          identical(sort(c(a$pilot_rows, a$confirm_rows)), seq_len(nrow(data))),
          !length(intersect(a$pilot_rows, a$confirm_rows)),
          length(seen) == a$stop_index + 1L,
          identical(seen[[length(seen)]], a$confirm_rows))
for (k in seq_len(a$stop_index)) {
  stopifnot(identical(seen[[k]], a$pilot_rows[seq_len(a$checkpoints$pilot[k])]))
}
changed <- data
changed[a$confirm_rows, c("x", "y")] <- -changed[a$confirm_rows, c("x", "y")] - 5
b <- run(changed)
stopifnot(identical(a$checkpoints, b$checkpoints),
          identical(a$pilot_results, b$pilot_results),
          identical(a$pilot_rows, b$pilot_rows),
          identical(a$results$alternative, b$results$alternative),
          a$results$rejected[1], !b$results$rejected[1],
          identical(a, run(data)))

stopifnot(!any(vapply(unlist(a, recursive = TRUE), is.function, FALSE)))

shuffled <- adaplan(data[c("x", "y")], grid = c(16, 32, 48), shuffle = TRUE)
rows <- c(shuffled$pilot_rows, shuffled$confirm_rows)
replay <- adaplan(data[rows, c("x", "y")], grid = c(16, 32, 48),
                  seed = shuffled$settings$rollout_seed)
stopifnot(is.null(shuffled$settings$seed), !is.null(shuffled$settings$rollout_seed),
          identical(shuffled$checkpoints, replay$checkpoints),
          identical(shuffled$results, replay$results))

x <- data.frame(x = data$x, y = data$y)
common <- list(x = m_stat("x"), y = m_stat("y"))
scaled <- list(x = m_stat(function(d) 10 * d$x, scale = 10), y = m_stat("y"))
a <- adaplan(x, common, grid = c(24, 48), seed = 7)
b <- adaplan(x, scaled, grid = c(24, 48), seed = 7)
stopifnot(a$pilot == b$pilot,
          isTRUE(all.equal(a$checkpoints$D_hat, b$checkpoints$D_hat, tolerance = 1e-6)),
          isTRUE(all.equal(a$results$p_value, b$results$p_value)))

d <- data.frame(x = 1:24, y = c(-1:-12, rep(NA_real_, 12)))
f <- adaplan(d, list(x = m_stat("x"), y = signed_rank_test("y", alternative = "greater")),
             grid = 12)
stopifnot(identical(f$results$selected, c(TRUE, FALSE)), is.na(f$results$p_value[2]))

dest <- tempfile(fileext = ".pdf")
pdf(dest)
plot(f)
plot(b)
invisible(dev.off())
stopifnot(file.size(dest) > 0)
unlink(dest)
