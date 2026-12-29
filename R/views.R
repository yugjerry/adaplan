.row_kth <- function(x, k) {
  if (k == 1L) return(Reduce(pmin, as.data.frame(x)))
  if (k == ncol(x)) return(Reduce(pmax, as.data.frame(x)))
  apply(x, 1L, function(z) sort(z, partial = k)[k])
}

.test_groups <- function(tests) {
  key <- vapply(tests, function(t) {
    if (t$type == "PCH") paste("pch", length(t$views), t$r, sep = ".") else "scores"
  }, "")
  split(seq_along(tests), key)
}

.view_block <- function(tests, block, direction, confirm) {
  j <- length(tests[[1L]]$views)
  r <- tests[[1L]]$r
  n <- nrow(block)
  means <- t(vapply(seq_along(tests), function(i) {
    t <- tests[[i]]
    vapply(seq_len(j), function(k) {
      y <- block[[t$fields[k]]]
      if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y)))
        stop("Expected finite numeric data for hypothesis '", names(tests)[i],
             "' in view '", t$views[k], "' at ",
             if (confirm) "confirmation." else "the pilot.", call. = FALSE)
      mean(y)
    }, 0)
  }, numeric(j)))
  sd <- t(vapply(tests, function(t) t$view_sd, numeric(j)))
  null <- unname(vapply(tests, function(t) t$null, 0))
  x <- (means - null) * direction / sd
  if (any(!is.finite(x))) stop("Nonfinite standardized view mean. Check units.", call. = FALSE)

  estimate <- direction * .row_kth(means * direction, j - r + 1L)
  s <- data.frame(estimate = estimate, reference = null, sigma = NA_real_,
                  omega = NA_real_, direction = direction, row.names = NULL)
  p <- stats::pnorm(sqrt(n) * x, lower.tail = FALSE)
  if (confirm) s$p_value <- pmin(1, (j - r + 1L) * .row_kth(p, r))
  views <- data.frame(
    hypothesis = rep(names(tests), each = j),
    view = unlist(lapply(tests, function(t) t$views), use.names = FALSE),
    known_sd = as.vector(t(sd)), estimate = as.vector(t(means)),
    std_error = as.vector(t(sd)) / sqrt(n), p_value = as.vector(t(p))
  )
  list(summaries = s, views = views, x = unname(x))
}

.raw_block <- function(tests, block, direction, groups, confirm = FALSE) {
  s <- states <- views <- list()
  eligible <- rep(TRUE, length(tests))
  for (key in names(groups)) {
    i <- groups[[key]]
    if (key == "scores") {
      part <- .evaluate(tests[i], block, direction[i], confirm)
      ok <- part$sigma > 0 & part$omega > 0
      eligible[i] <- ok
      if (!confirm && any(ok)) {
        state <- .working_state(part[ok, ], tests[i[ok]], nrow(block))
        state$indices <- i[ok]
        states[[key]] <- state
      }
    } else {
      v <- .view_block(tests[i], block, direction[i], confirm)
      part <- v$summaries
      views[[key]] <- v$views
      if (!confirm)
        states[[key]] <- list(indices = i, x = v$x, required = tests[[i[1L]]]$r)
    }
    s[[key]] <- part
  }
  out <- do.call(rbind, s)[order(unlist(groups, use.names = FALSE)), , drop = FALSE]
  rownames(out) <- NULL
  out$n <- nrow(block)
  list(summaries = out, states = states, eligible = eligible, views = views)
}

.at_least <- function(j, r, probability) {
  if (r == j) {
    out <- probability(1L)
    for (i in 2:j) out <- out * probability(i)
    return(out)
  }
  tails <- c(list(1), rep(list(0), r))
  for (i in seq_len(j)) {
    p <- probability(i)
    for (k in min(i, r):1L)
      tails[[k + 1L]] <- tails[[k + 1L]] * (1 - p) + tails[[k]] * p
  }
  tails[[r + 1L]]
}

.view_cutoff <- function(state, level) {
  stats::qnorm(level / (ncol(state$x) - state$required + 1L), lower.tail = FALSE)
}

.bin_views <- function(x) {
  if (ncol(x) != 2L) return(list(x = x, count = rep(1, nrow(x))))
  # look-ahead grid: 64 bins of the pilot mean per study
  a <- .bin_index(x[, 1L], 64L)
  b <- .bin_index(x[, 2L], 64L)
  counts <- tabulate((a$index - 1L) * 64L + b$index)
  key <- which(counts > 0L) - 1L
  list(x = cbind(a$centers[key %/% 64L + 1L], b$centers[key %% 64L + 1L]),
       count = counts[key + 1L])
}

.draw_views <- function(u, post) {
  if (ncol(u) != 2L) return(u[.draw_atom(post), , drop = FALSE])
  group <- match(u[, 1L], sort(unique(u[, 1L])))
  marginal <- t(rowsum(t(post), group))
  first <- .draw_atom(marginal)
  conditional <- post * outer(first, group, "==")
  conditional <- conditional / rowSums(conditional)
  u[.draw_atom(conditional), , drop = FALSE]
}
