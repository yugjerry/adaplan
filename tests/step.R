library(adaplan)

sizes <- utils::getFromNamespace(".validate_grid", "adaplan")
stopifnot(
  identical(sizes(NULL, 400, 2, step = .05), seq(40L, 320L, 20L)),
  identical(sizes(NULL, 103, 2, step = .15), c(11L, 26L, 42L, 57L, 73L, 83L)),
  identical(sizes(NULL, 100, 2, step = .70), c(10L, 80L)),
  identical(sizes(NULL, 21, 2, step = 1e-12), 3:17),
  identical(sizes(NULL, 12, 4, step = .01), 4:8)
)

warm <- utils::getFromNamespace(".warmup_grid", "adaplan")
sizes400 <- sizes(NULL, 400, 2)
stopifnot(
  identical(warm(sizes400, .10, 400, 2), sizes400),
  identical(warm(sizes400, .20, 400, 2), seq(80L, 320L, 8L)),
  identical(warm(sizes400, .05, 400, 2), c(20L, sizes400)),
  identical(warm(c(12L, 24L, 36L), .07, 100, 2), c(7L, 12L, 24L, 36L)),
  identical(warm(sizes(NULL, 30, 4), .10, 30, 4), sizes(NULL, 30, 4)),
  identical(warm(c(4L, 8L), .05, 20, 2), c(2L, 4L, 8L))
)

set.seed(35)
y <- matrix(rnorm(80 * 4), 80)
studies <- list(y, matrix(rnorm(length(y)), 80))
gap <- runif(80, .5, 1.5)
default <- adaplan(y, seed = 7)
stopifnot(identical(default, adaplan(y, step = .02, seed = 7)),
          identical(default, adaplan(y, warmup = .1, seed = 7)),
          identical(default$settings$step, .02),
          default$checkpoints$action[1] == "warm-up")

plain <- adaplan(y, warmup = 0, seed = 7)
fixed <- adaplan(y, grid = 24, seed = 7)
stopifnot(identical(plain$settings$grid, default$settings$grid),
          plain$checkpoints$action[1] != "warm-up",
          !is.na(plain$checkpoints$lookahead[1]),
          fixed$settings$warmup == 0, identical(fixed$checkpoints$action, "last split"))

warmed <- adaplan(y, warmup = .2, seed = 7)
stopifnot(identical(warmed$settings$warmup, .2),
          identical(warmed$settings$grid, default$settings$grid[default$settings$grid >= 16L]),
          warmed$checkpoints$pilot[1] == 16L, warmed$checkpoints$action[1] == "warm-up",
          is.na(warmed$checkpoints$lookahead[1]), warmed$pilot > 16L)

check <- function(data, tests, shortcut) {
  grid <- c(8L, 24L, 40L, 56L, 64L)
  fit <- adaplan(data, tests, step = .2, seed = 3)
  fixed <- adaplan(data, tests, grid = grid, seed = 3)
  stopifnot(identical(fit, shortcut), identical(fit$settings$grid, grid),
            identical(fit$settings$step, .2), is.null(fixed$settings$step),
            identical(fit$checkpoints, fixed$checkpoints),
            identical(fit$results, fixed$results))
}
check(y, gaussian_test(), adaplan_gaussian(y, step = .2, seed = 3))
check(y, matched_test(), adaplan_matched(y, step = .2, seed = 3))
check(studies, pch_test(), adaplan_pch(studies, step = .2, seed = 3))
check(y, dose_test(gap), adaplan_dose(gap, y, step = .2, seed = 3))

bad_step <- function(expr) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  stopifnot(grepl("step", msg, fixed = TRUE))
}
for (s in list(0, -.1, .71, Inf, NA_real_, "5%", c(.1, .2), TRUE)) {
  bad_step(adaplan(y, step = s))
}
bad_step(adaplan(y, grid = c(8, 24), step = .02))
