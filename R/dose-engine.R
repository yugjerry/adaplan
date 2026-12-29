.sensval_root <- function(a, b) {
  r <- sqrt(pmax(0, a^2 + 4 * b * (1 - b)))
  root <- (2 * b + a^2 - a * r) / (2 * (1 + a^2))
  pos <- a > 0
  root[pos] <- 2 * b[pos]^2 / (2 * b[pos] + a[pos]^2 + a[pos] * r[pos])
  pmin(1, pmax(0, root))
}

.dose_block <- function(block, tests, direction, opts = NULL) {
  z <- block[[tests[[1L]]$exposure]]
  if (!is.numeric(z) || !is.null(dim(z)) || any(!is.finite(z) | z <= 0))
    stop("Exposure gaps must be finite and strictly positive.", call. = FALSE)
  z <- as.double(z)
  confirming <- is.null(opts)
  first <- is.null(direction)
  if (first) direction <- rep(NA_real_, length(tests))
  stage <- if (confirming) "confirmation" else "pilot"
  ans <- vapply(seq_along(tests), function(i) {
    test <- tests[[i]]
    fail <- function(reason)
      stop(sprintf("Hypothesis '%s' at %s: %s", names(tests)[i], stage, reason),
           call. = FALSE)
    dr <- block[[test$score]]
    if (!(is.numeric(dr) || (is.logical(dr) && all(is.na(dr)))) ||
        !is.null(dim(dr)) || any(is.infinite(dr)))
      fail("Outcome differences must be numeric and finite or missing.")
    ok <- !is.na(dr)
    dz <- z[ok]
    n <- length(dz)
    row <- c(estimate = NA_real_, reference = 0, sigma = NA_real_,
             omega = NA_real_, direction = direction[[i]], n = n,
             p_value = NA_real_, x = NA_real_, wbar = NA_real_,
             slope = NA_real_, scale = NA_real_, sigma_q = NA_real_,
             kappa = NA_real_, sigma_F = NA_real_)
    if (n < 2L) return(row)

    den <- mean(dz^2)
    v <- dz * dr[ok] / den
    if (!is.finite(den) || any(!is.finite(v)))
      fail("Nonfinite slope contributions. Rescale the inputs.")
    beta <- mean(v)
    size <- max(abs(v))
    if (size > 0) v <- v / size
    row["estimate"] <- beta
    row["sigma"] <- if (size == 0) 0 else size * stats::sd(v - (beta / size) * (dz^2 / den))
    if (!is.finite(row["sigma"])) fail("Nonfinite slope SE. Rescale the inputs.")
    if (first) row["direction"] <- if (beta >= 0) 1 else -1
    if (is.na(row["direction"])) return(row)
    if (!confirming) {
      expected <- (opts$total - nrow(block)) * n / nrow(block)
      if (expected <= 1 || mean((v - mean(v))^2) <= 1e-12 * mean(v^2)) return(row)
    }

    w <- row[["direction"]] * v
    bound <- test$gamma^dz
    if (any(!is.finite(bound))) fail("Pair-specific sensitivity bounds exceed the numerical range.")

    K <- w * (1 + ifelse(w >= 0, 1 / bound, bound))
    factor <- max(abs(K))
    if (factor > 0) K <- K / factor
    sd_K <- stats::sd(K)
    if (confirming) {
      if (sd_K > 1e-12) row["p_value"] <- stats::pnorm(-sqrt(n) * mean(K) / sd_K)
      return(row)
    }
    if (sd_K <= 1e-12 * abs(mean(K))) fail("Degenerate weak-null score.")

    q <- abs(w)
    ratio <- min(1, sum(q[w > 0]) / sum(q))
    sq <- sqrt(n * sum(q^2)) / sum(q)
    a <- stats::qnorm(opts$alpha, lower.tail = FALSE) * sq / sqrt(n)
    kappa <- .sensval_root(a, ratio)
    rv <- sqrt(kappa * (1 - kappa))
    sigma_F <- 0
    if (rv > 0) {
      derivative <- 1 + a * (1 - 2 * kappa) / (2 * rv)
      sigma_F <- if (abs(derivative) < 1e-8) NA_real_ else sq * rv / abs(derivative)
    }
    lambda <- sum((1 + (bound + 1 / bound) / 2) * (q / sum(q)))
    row["x"] <- mean(K) / sd_K
    row["wbar"] <- mean(w)
    row["slope"] <- (lambda / factor) / sd_K
    if (!is.finite(row["slope"])) fail("Planning exceeded the numerical range.")
    row["scale"] <- mean(q)
    row["sigma_q"] <- sq
    row["kappa"] <- kappa
    row["sigma_F"] <- sigma_F
    row
  }, numeric(14))
  as.data.frame(t(ans))
}

.dose_confirm <- function(tests, block, direction) {
  h <- .dose_block(block, tests, direction)
  h[c("estimate", "reference", "sigma", "omega", "direction", "n", "p_value")]
}

.sensval_tau <- function(a, b, cp, scale) {
  eps <- 1e-8
  margin <- function(k) k + a * sqrt(k * (1 - k)) - b
  turning <- (1 + sign(a) / sqrt(1 + a^2)) / 2
  left <- margin(eps)
  right <- margin(1 - eps)
  middle <- margin(pmin(1 - eps, pmax(eps, turning)))
  all_pass <- pmin(left, right, middle) > 0
  crossing <- left <= 0 & right > 0
  upper <- !all_pass & left > 0 & a < 0 & margin(turning) <= 0 &
    margin(1 - 1e-12) > 0 & pmax(left, right, middle) > 0
  k <- .sensval_root(a, b)
  tau <- scale * (2 * (k + cp * sqrt(k * (1 - k))) - 1)
  tau[!(crossing | (upper & k < 1 / (1 + cp^2)))] <- Inf
  tau[all_pass] <- -Inf
  tau
}

.dose_screen <- function(count, at, simulated = FALSE) {
  divisor <- count
  seen <- list()
  # at most 50 updates of the Bonferroni divisor
  for (i in seq_len(50L)) {
    selected <- at(divisor)
    next_d <- sum(selected)
    if (next_d == divisor || next_d == 0) return(selected)

    if (any(vapply(seen, identical, FALSE, selected))) break
    seen[[i]] <- selected
    divisor <- next_d
  }
  if (simulated) return(selected)
  for (d in seq_len(count)) {
    selected <- at(d)
    if (sum(selected) <= d) return(selected)
  }
}

.dose_state <- function(s, prefix, tests, opts) {
  rate <- s$n / prefix
  target <- tests[[1L]]$gamma / (1 + tests[[1L]]$gamma)
  zp <- stats::qnorm(opts$alpha, lower.tail = FALSE)

  cutoff <- function(p, divisor, observed = FALSE) {
    m <- p * rate
    n <- (opts$total - p) * rate
    cp <- zp * s$sigma_q / sqrt(m)
    a <- cp - stats::qnorm(opts$alpha / divisor, lower.tail = FALSE) * s$sigma_q / sqrt(n)
    b <- target - s$sigma_F * zp * sqrt(1 / m + 1 / n)
    valid <- is.finite(b) & n > 1
    if (observed) {
      return(valid & s$kappa + a * sqrt(s$kappa * (1 - s$kappa)) >= b)
    }
    b[!valid] <- 0
    tau <- .sensval_tau(a, b, cp, s$scale)
    threshold <- s$x + s$slope * (tau - s$wbar)
    if (any(is.finite(tau) & !is.finite(threshold)))
      stop("Dose planning exceeded the numerical range. Check the sensitivity bounds.",
           call. = FALSE)
    threshold[!valid] <- Inf
    threshold
  }
  selected <- .dose_screen(length(tests), function(d) cutoff(prefix, d, TRUE))
  list(x = s$x, rate = rate, selected = selected, cutoff = cutoff, count = length(tests))
}

.dose_prior <- function(x, se, prior) {
  if (is.null(prior) || min(x) < min(prior$u) || max(x) > max(prior$u)) {
    # prior support: 150 equally spaced atoms
    pad <- 2 * stats::median(se)
    u <- seq(min(x - pad, prior$u), max(x + pad, prior$u), length.out = 150L)
    pi <- rep(1 / length(u), length(u))
  } else {
    # warm start: 90% previous weights and 10% uniform
    u <- prior$u
    pi <- 0.9 * prior$pi + 0.1 / length(u)
  }
  likelihood <- .prior_kernel(x, se, u)
  fit <- .mixture_weights(likelihood, rep(1 / length(x), length(x)), pi)
  c(list(u = u), fit)
}

.dose_reward <- function(weights, atoms, n, alpha) {
  q <- sum(weights)
  if (q == 0) return(0)
  z <- stats::qnorm(alpha / max(1, q), lower.tail = FALSE)
  power <- stats::pnorm(outer(sqrt(n), atoms) - z)
  power[n <= 1, ] <- 0
  sum(weights * power)
}

.dose_ahead <- function(k, state, prior, post, opts) {
  if (k == length(opts$grid)) return(-Inf)
  p <- opts$grid[k]
  m <- p * state$rate
  best <- 0
  for (future in opts$grid[seq.int(k + 1L, length(opts$grid))]) {
    delta <- (future - p) * state$rate
    numerator <- m * state$x + outer(delta, prior$u)
    divisor <- max(1, sum(state$selected))
    # at most five updates of the predicted number selected
    for (i in seq_len(5L)) {
      threshold <- state$cutoff(future, divisor)
      weights <- post * stats::pnorm((numerator - (m + delta) * threshold) / sqrt(delta))
      updated <- max(1, round(sum(weights)))
      if (updated == divisor) break
      divisor <- updated
    }
    n <- (opts$total - future) * state$rate
    best <- max(best, .dose_reward(weights, prior$u, n, opts$alpha))
  }
  best
}

.dose_rollout <- function(k, state, prior, post, opts) {
  p <- opts$grid[k]
  p1 <- opts$grid[k + 1L]
  m <- p * state$rate
  delta <- (p1 - p) * state$rate
  n1 <- (opts$total - p1) * state$rate
  simulated <- state
  values <- numeric(opts$draws)
  for (i in seq_along(values)) {
    mu <- prior$u[.draw_atom(post)]
    increment <- delta * mu + sqrt(delta) * stats::rnorm(length(m))
    simulated$x <- (m * state$x + increment) / (m + delta)
    selected <- .dose_screen(state$count, function(d) simulated$x >= state$cutoff(p1, d),
                             simulated = TRUE)
    simulated$selected <- selected
    post1 <- .posterior(prior, simulated$x, 1 / sqrt(m + delta))
    stop_now <- .dose_reward(post1 * selected, prior$u, n1, opts$alpha)
    values[i] <- max(stop_now, .dose_ahead(k + 1L, simulated, prior, post1, opts))
  }
  mean(values)
}

.dose_plan <- function(data, order, tests, opts) {
  prior <- direction <- NULL
  history <- vector("list", length(opts$grid))
  for (k in seq_along(opts$grid)) {
    m <- opts$grid[k]
    s <- .dose_block(data[order[seq_len(m)], , drop = FALSE], tests, direction, opts)
    direction <- s$direction
    eligible <- is.finite(s$x)
    selected <- rep(FALSE, length(tests))
    value <- 0
    gap <- NA_real_
    if (any(eligible)) {
      state <- .dose_state(s[eligible, ], m, tests, opts)
      selected[eligible] <- state$selected
      se <- 1 / sqrt(s$n[eligible])
      prior <- .dose_prior(state$x, se, prior)
      gap <- prior$gap
      active <- prior$pi > 0
      fit <- list(u = prior$u[active], pi = prior$pi[active])
      post <- .posterior(fit, state$x, se)
      n <- (opts$total - m) * state$rate
      value <- .dose_reward(post * state$selected, fit$u, n, opts$alpha)
    }

    history[[k]] <- .checkpoint(k, opts, eligible, selected, value, gap,
      if (any(eligible)) .dose_ahead(k, state, fit, post, opts) else 0,
      if (any(eligible)) .dose_rollout(k, state, fit, post, opts) else 0,
      grow_if_empty = FALSE)
    if (history[[k]]$action %in% c("last split", "stop")) break
  }
  checkpoints <- do.call(rbind, history[seq_len(k)])
  if (any(checkpoints$prior_gap > 1e-7, na.rm = TRUE))
    warning("A prior fit missed its convergence tolerance. Inspect checkpoints$prior_gap.",
            call. = FALSE)
  list(pilot = m, stop_index = k, checkpoints = checkpoints,
       summaries = s[c("estimate", "reference", "sigma", "omega", "direction", "n")],
       eligible = eligible, selected = selected)
}
