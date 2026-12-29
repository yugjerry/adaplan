.bin_index <- function(x, bins) {
  lo <- min(x)
  hi <- max(x)
  if (hi == lo) {
    return(list(centers = rep(lo, bins), index = rep.int(1L, length(x))))
  }
  edges <- seq(lo, hi, length.out = bins + 1L)

  pos <- bins * (x - lo) / (hi - lo)
  nearest <- round(pos)
  tied <- abs(pos - nearest) <= 32 * bins * .Machine$double.eps
  pos[tied] <- nearest[tied]
  list(centers = (edges[-1L] + edges[-length(edges)]) / 2,
       index = as.integer(pmin(floor(pos) + 1, bins)))
}

.prior_kernel <- function(x, se, u) {
  d <- abs(outer(x, u, "-"))
  near <- d[cbind(seq_along(x), max.col(-d, ties.method = "first"))]
  log_k <- -0.5 * ((d - near) / se) * ((d + near) / se)
  log_k[d == near] <- 0
  exp(log_k)
}

.posterior <- function(prior, x, se) {
  active <- prior$pi > 0
  k <- .prior_kernel(x, se, prior$u[active])
  w <- k * rep(prior$pi[active], each = length(x))
  w <- w / rowSums(w)
  if (all(active)) return(w)
  ans <- matrix(0, length(x), length(active))
  ans[, active] <- w
  ans
}

.mixture_weights <- function(k, weight, pi, tol = 1e-7, maxit = 200L) {
  sw <- sqrt(weight)
  f <- drop(k %*% pi)
  ll <- sum(weight * log(f))
  for (iter in seq_len(maxit)) {
    gradient <- drop(crossprod(k, weight / f))
    if (max(gradient) <= 1 + tol) break

    a <- rbind(k * (sw / f), 100)
    fit <- nnls::nnls(a, c(2 * sw, 100))
    if (fit$mode != 1L || sum(fit$x) <= 0) break
    candidate <- fit$x / sum(fit$x)
    slope <- sum((candidate - pi) * gradient)
    step <- 1
    while (step > 1e-8) {
      p <- (1 - step) * pi + step * candidate
      p[p < 1e-12] <- 0
      p <- p / sum(p)
      trial <- drop(k %*% p)

      if (all(trial >= 1e-6 * weight) &&
          sum(weight * log(trial)) >= ll + 0.25 * step * slope - 1e-14) break
      step <- step / 2
    }
    if (step <= 1e-8) break
    pi <- p
    f <- trial
    ll <- sum(weight * log(f))
  }
  gap <- max(0, max(crossprod(k, weight / f)) - 1)
  list(pi = pi, gap = gap, converged = gap <= tol)
}

.fit_prior <- function(x, se, previous = NULL) {
  if (is.null(previous)) {
    # prior support: 150 equally spaced atoms
    pad <- 2 * stats::median(se)
    u <- seq(min(x) - pad, max(x) + pad, length.out = 150L)
    pi <- rep(1 / length(u), length(u))
  } else {
    # warm start: 90% previous weights and 10% uniform
    u <- previous$u
    pi <- 0.9 * previous$pi + 0.1 / length(u)
  }

  # fitting grid: 300 bins of the estimate by 8 bins of the log standard error
  xb <- .bin_index(x, 300L)
  sb <- .bin_index(log(se), 8L)
  cell <- (xb$index - 1L) * 8L + sb$index
  counts <- tabulate(cell)
  keep <- which(counts > 0L)
  centers <- xb$centers[(keep - 1L) %/% 8L + 1L]
  scale <- if (min(se) == max(se)) {
    se[1L]
  } else {
    exp(sb$centers[(keep - 1L) %% 8L + 1L])
  }
  k <- .prior_kernel(centers, scale, u)
  c(list(u = u), .mixture_weights(k, counts[keep] / length(x), pi))
}
