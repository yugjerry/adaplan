.working_state <- function(s, tests, m) {
  unit <- vapply(tests, function(t) t$scale, 0)
  rank <- vapply(tests, function(t) t$type == "signed rank", FALSE)
  x <- s$direction * (s$estimate - s$reference) / unit
  sd <- s$sigma / unit
  om <- s$omega / unit
  if (any(!is.finite(c(x, sd, om))) || any(sd / sqrt(m) <= 0 | om <= 0))
    stop("Invalid planning scales. Check the units of your scores.", call. = FALSE)

  list(x = unname(x), sd = unname(sd), fixed = unname(om * !rank),
       rank = unname(om * rank / .rank_factor(m)))
}

.omega <- function(state, size) state$fixed + state$rank * .rank_factor(size)

.power <- function(state, u, n, alpha, q) {
  cutoff <- stats::qnorm(alpha / max(1, q), lower.tail = FALSE)
  stats::pnorm(outer(-cutoff * .omega(state, n), sqrt(n) * u, "+") / state$sd)
}

.bin_state <- function(state, prior, m) {
  # look-ahead grid: 200 bins of the pilot mean by 6 bins of the log pilot SD
  xb <- .bin_index(state$x, 200L)
  sb <- .bin_index(log(state$sd), 6L)
  cell <- (xb$index - 1L) * 6L + sb$index
  sums <- rowsum(cbind(1, state$sd^2, state$fixed, state$rank), cell)
  key <- as.integer(rownames(sums)) - 1L
  count <- sums[, 1L]
  x <- xb$centers[key %/% 6L + 1L]
  se <- exp(sb$centers[key %% 6L + 1L]) / sqrt(m)
  list(x = x, sd = sqrt(sums[, 2L] / count), fixed = sums[, 3L] / count,
       rank = sums[, 4L] / count, weight = .posterior(prior, x, se) * count)
}

.refit <- function(state, previous, m) {
  if (is.null(state$required)) {
    fit <- .fit_prior(state$x, state$sd / sqrt(m), previous)
    active <- fit$pi > 0
    state$prior <- list(u = fit$u[active], pi = fit$pi[active])
  } else {
    fit <- .fit_joint(state$x, 1 / sqrt(m), previous)
    state$prior <- fit[c("u", "pi")]
  }
  state$fit <- fit
  state
}

.screen_state <- function(state, m, opts) {
  if (is.null(state$required)) {
    state$post <- .posterior(state$prior, state$x, state$sd / sqrt(m))
    state$selected <- sqrt(m) * state$x / .omega(state, m) >= opts$screen_z
  } else {
    state$post <- .joint_posterior(state$prior, state$x, 1 / sqrt(m))
    pass <- sqrt(m) * state$x >= .view_cutoff(state, opts$alpha_screen)
    state$selected <- rowSums(pass) >= state$required
  }
  state$weight <- state$post * state$selected
  state
}

.reward <- function(states, n, alpha) {
  q <- sum(vapply(states, function(s) {
    if (is.null(s$selected)) sum(s$weight) else sum(s$selected)
  }, 0))
  if (q == 0) return(0)
  sum(vapply(states, function(s) {
    u <- s$prior$u
    if (is.null(s$required)) {
      return(sum(s$weight * .power(s, u, n, alpha, q)))
    }
    z <- .view_cutoff(s, alpha / max(1, q))
    power <- .at_least(ncol(u), s$required, function(j) stats::pnorm(sqrt(n) * u[, j] - z))
    sum(colSums(s$weight) * power)
  }, 0))
}

.for_prediction <- function(state, m) {
  if (is.null(state$required)) {
    b <- .bin_state(state, state$prior, m)
  } else {
    b <- .bin_views(state$x)
    b$required <- state$required
    b$weight <- .joint_posterior(state$prior, b$x, 1 / sqrt(m)) * b$count
  }
  b$prior <- state$prior
  b
}

.forecast <- function(b, m, future, opts) {
  delta <- future - m
  u <- b$prior$u
  if (is.null(b$required)) {
    threshold <- opts$screen_z * sqrt(future) * .omega(b, future)
    z <- outer(m * b$x - threshold, delta * u, "+") / (sqrt(delta) * b$sd)
    p <- stats::pnorm(z)
  } else {
    threshold <- .view_cutoff(b, opts$alpha_screen) * sqrt(future)
    p <- .at_least(ncol(u), b$required, function(j) {
      z <- outer(m * b$x[, j] - threshold, delta * u[, j], "+") / sqrt(delta)
      stats::pnorm(z)
    })
  }
  b$weight <- b$weight * p
  b
}

.lookahead <- function(states, k, opts) {
  if (k == length(opts$grid)) return(-Inf)
  m <- opts$grid[k]
  bins <- lapply(states, .for_prediction, m = m)
  best <- 0
  for (future in opts$grid[seq.int(k + 1L, length(opts$grid))]) {
    predicted <- lapply(bins, .forecast, m = m, future = future, opts = opts)
    best <- max(best, .reward(predicted, opts$total - future, opts$alpha))
  }
  best
}

.draw_atom <- function(post) {
  cdf <- post
  if (ncol(cdf) > 1L) {
    for (i in 2:ncol(cdf)) cdf[, i] <- cdf[, i] + cdf[, i - 1L]
  }
  cdf[, ncol(cdf)] <- 1
  1L + rowSums(stats::runif(nrow(cdf)) > cdf)
}

.simulate_next <- function(s, m, next_m, opts) {
  delta <- next_m - m
  if (is.null(s$required)) {
    mu <- s$prior$u[.draw_atom(s$post)]
    noise <- s$sd * stats::rnorm(length(mu))
  } else {
    mu <- .draw_views(s$prior$u, s$post)
    noise <- matrix(stats::rnorm(length(mu)), nrow(mu), ncol(mu), byrow = TRUE)
  }
  s$x <- (m * s$x + delta * mu + sqrt(delta) * noise) / next_m
  .screen_state(s, next_m, opts)
}

.rollout <- function(states, k, opts) {
  m <- opts$grid[k]
  next_m <- opts$grid[k + 1L]
  values <- numeric(opts$draws)
  for (i in seq_along(values)) {
    simulated <- lapply(states, .simulate_next, m = m, next_m = next_m, opts = opts)
    stop_now <- .reward(simulated, opts$total - next_m, opts$alpha)
    values[i] <- max(stop_now, .lookahead(simulated, k + 1L, opts))
  }
  mean(values)
}

.checkpoint <- function(k, opts, eligible, selected, value, gap, lookahead, rollout,
                        grow_if_empty = TRUE) {
  ahead <- simulated <- NA_real_
  if (k == length(opts$grid)) {
    action <- "last split"
  } else if (opts$warmup > 0 && k == 1L) {
    action <- "warm-up"
  } else if (grow_if_empty && !any(eligible)) {
    action <- "no usable scores"
  } else {
    ahead <- lookahead
    action <- "continue"
    if (value >= ahead) {
      # one random stream per checkpoint, with seeds wrapping at 2^31
      seed <- (as.double(opts$rollout_seed) + k) %% (2^31)
      simulated <- withr::with_seed(seed, rollout)
      if (value >= simulated) action <- "stop"
    }
  }
  data.frame(pilot = opts$grid[k], eligible = sum(eligible),
             selected = sum(selected), D_hat = value, lookahead = ahead,
             rollout = simulated, prior_gap = gap, action = action)
}

.plan <- function(data, order, tests, opts) {
  direction <- vapply(tests, function(t)
    switch(t$alternative, greater = 1, less = -1, pilot = NA_real_), 0)
  groups <- .test_groups(tests)
  priors <- list()
  history <- vector("list", length(opts$grid))
  converged <- TRUE
  for (k in seq_along(opts$grid)) {
    m <- opts$grid[k]
    block <- data[order[seq_len(m)], , drop = FALSE]
    step <- .raw_block(tests, block, direction, groups)
    direction <- step$summaries$direction
    states <- step$states
    selected <- rep(FALSE, length(tests))
    gap <- NA_real_
    for (key in names(states)) {
      state <- .refit(states[[key]], priors[[key]], m)
      priors[[key]] <- state$fit
      gap <- max(gap, state$fit$gap, na.rm = TRUE)
      converged <- converged && state$fit$converged
      state <- .screen_state(state, m, opts)
      selected[state$indices] <- state$selected
      states[[key]] <- state
    }
    value <- .reward(states, opts$total - m, opts$alpha)
    history[[k]] <- .checkpoint(k, opts, step$eligible, selected, value, gap,
                               .lookahead(states, k, opts), .rollout(states, k, opts))
    if (history[[k]]$action %in% c("stop", "last split")) break
  }
  checkpoints <- do.call(rbind, history[seq_len(k)])
  if (!converged)
    warning("A prior fit missed its convergence tolerance. Inspect checkpoints$prior_gap.",
            call. = FALSE)
  list(pilot = m, stop_index = k, checkpoints = checkpoints, views = step$views,
       summaries = step$summaries, eligible = step$eligible, selected = selected)
}
