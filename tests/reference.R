library(adaplan)

RNGkind("Mersenne-Twister", "Inversion")
set.seed(123)
y <- sweep(matrix(rnorm(1440), 120, 12), 2, c(0.5, 0.4, rep(-0.2, 10)), "+")
colnames(y) <- paste0("y", 1:12)

check_reference <- function(tests, pilot, selected, rejected, reward, lookahead, rollout) {
    fit <- adaplan(y, tests, grid = c(12, 24, 36, 48), draws = 4, seed = 9, warmup = 0)
    path <- fit$checkpoints
    close_to <- function(actual, expected) {
        isTRUE(all.equal(actual, expected, tolerance = 1e-5, scale = 1,
                         check.attributes = FALSE))
    }
    stopifnot(
        fit$pilot == pilot,
        identical(unname(fit$results$selected), seq_len(ncol(y)) %in% selected),
        identical(unname(fit$results$rejected), seq_len(ncol(y)) %in% rejected),
        close_to(path$D_hat, reward),
        close_to(path$lookahead, lookahead),
        close_to(path$rollout, rollout)
    )
}

check_reference(
    mean_tests(colnames(y), known_sd = 1),
    pilot = 12, selected = c(1, 2, 4, 5, 7, 8, 11, 12), rejected = 1:2,
    reward = 3.4038970583, lookahead = 3.3476264951, rollout = 3.3467590171
)

matched_tests <- function(test) {
    setNames(lapply(colnames(y), test, gamma = 1.4, alternative = "greater"),
             colnames(y))
}

check_reference(
    matched_tests(huber_test),
    pilot = 24, selected = c(1, 2, 5, 7), rejected = 1,
    reward = c(2.9578450802, 0.4878870013),
    lookahead = c(3.0178867575, 0.4815404314),
    rollout = c(NA, 0.4433116390)
)

check_reference(
    matched_tests(signed_rank_test),
    pilot = 24, selected = c(1, 2, 5, 7), rejected = 1:2,
    reward = c(3.3474499770, 0.9734525572),
    lookahead = c(3.3731035676, 0.9355419842),
    rollout = c(NA, 0.8261049045)
)

path <- function(seed, ...) {
    adaplan(y, gaussian_test(), grid = c(12, 24, 36, 48),
            draws = 4, seed = seed, ...)$checkpoints
}
state <- .Random.seed
full <- path(.Machine$integer.max, warmup = 0)
warm <- path(.Machine$integer.max)
stopifnot(
    all(is.finite(full$rollout[1:2])),
    warm$action[1] == "warm-up", is.na(warm$rollout[1]),
    identical(full$D_hat, warm$D_hat), identical(full[-1, ], warm[-1, ]),
    identical(state, .Random.seed)
)
