library(adaplan)
set.seed(26)
n <- 240
study <- data.frame(
  before = rnorm(n),
  time_change = rnorm(n, -0.12),
  responded = rbinom(n, 1, 0.55),
  marker = rnorm(n),
  control = rnorm(n, -0.15)
)
study$after <- study$before + rnorm(n, 0.25)
study$followup <- 0.30 * study$marker + rnorm(n)

tests <- list(
  gain = m_stat(function(d) d$after - d$before),
  faster = m_stat("time_change", alternative = "less"),
  response = m_stat("responded", null = 0.5,
    confirm = function(d, null, alternative) {
      binom.test(sum(d$responded), nrow(d), p = null, alternative = alternative)
    }),
  concordance = u_stat(function(a, b) {
    sign((a$marker - b$marker) * (a$followup - b$followup))
  }),
  control = m_stat("control")
)

fit <- adaplan(study, tests, grid = seq(24, 120, by = 12),
               alpha = 0.05, seed = 77)
print(fit)
print(fit$checkpoints, digits = 4)

print(fit$results[c("hypothesis", "selected", "p_adjusted", "rejected", "status")])

stopifnot(!length(intersect(fit$pilot_rows, fit$confirm_rows)))
held <- study[fit$confirm_rows, , drop = FALSE]
i <- match("gain", fit$results$hypothesis)
if (fit$results$selected[i]) {
  direct <- t.test(held$after - held$before, alternative = "greater")
  stopifnot(isTRUE(all.equal(direct$p.value, fit$results$p_value[i])))
}

if (interactive()) plot(fit)
