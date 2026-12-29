.fit_joint <- function(x, se, previous = NULL) {
  if (ncol(x) == 2L) return(.fit_bivariate(x, se, previous))

  u <- .joint_candidates(x)
  fit <- .mixture_weights(.joint_kernel(x, se, u), rep(1 / nrow(x), nrow(x)),
                          rep(1 / nrow(u), nrow(u)), tol = 1e-6)
  active <- fit$pi > 0
  list(u = u[active, , drop = FALSE], pi = fit$pi[active],
       gap = fit$gap, converged = fit$converged)
}

.joint_candidates <- function(x) {
  center <- colMeans(x)
  distance <- function(point) rowSums(sweep(x, 2L, point, "-")^2)
  nearest <- distance(center)
  keep <- integer()
  # 74 spread-out estimates, their midpoints to the center, the center and
  # the origin give at most 150 candidate atoms
  while (length(keep) < 74L && max(nearest) > 0) {
    next_id <- which.max(nearest)
    keep <- c(keep, next_id)
    nearest <- pmin(nearest, distance(x[next_id, ]))
  }
  reps <- x[keep, , drop = FALSE]
  midpoints <- sweep(reps, 2L, center, "+") / 2
  unique(unname(rbind(0, center, reps, midpoints)))
}

.joint_kernel <- function(x, se, u) {
  squared <- 0
  for (j in seq_len(ncol(x))) {
    squared <- squared + outer(x[, j], u[, j], "-")^2
  }
  nearest <- squared[cbind(seq_len(nrow(x)), max.col(-squared, ties.method = "first"))]
  if (any(!is.finite(nearest)))
    stop("Joint squared distances overflowed. Check outcome units.", call. = FALSE)
  exp(-0.5 * ((squared - nearest) / se) / se)
}

.joint_posterior <- function(prior, x, se) {
  w <- .joint_kernel(x, se, prior$u) * rep(prior$pi, each = nrow(x))
  w / rowSums(w)
}

.joint_peaks <- function(d, tol) {
  n <- nrow(d)
  before <- c(1L, seq_len(n - 1L))
  after <- c(2:n, n)
  vertical <- pmax(d, d[before, ], d[after, ])
  largest <- pmax(vertical, vertical[, before], vertical[, after])
  ids <- which(d >= largest & d > 1 + tol)
  if (length(ids) > 25L) ids <- ids[order(d[ids], decreasing = TRUE)[1:25]]
  sort(ids)
}

.fit_bivariate <- function(x, se, previous) {
  tol <- 1e-6
  # 150 candidate atoms and 64 bins of the pilot mean per study
  g <- 150L
  bins <- 64L
  if (is.null(previous)) {
    axes <- lapply(1:2, function(j)
      seq(min(x[, j]) - 2 * se, max(x[, j]) + 2 * se, length.out = g))
    coarse <- seq.int(1L, g, by = 8L)
    ids <- as.vector(outer(coarse, (coarse - 1L) * g, "+"))
    pi <- rep(1 / length(ids), length(ids))
  } else {
    axes <- previous$axes
    ids <- previous$ids
    pi <- previous$pi
  }

  first <- .bin_index(x[, 1L], bins)
  second <- .bin_index(x[, 2L], bins)
  count <- tabulate((first$index - 1L) * bins + second$index, bins^2)
  occupied <- which(count > 0L)
  weight <- count[occupied] / nrow(x)
  a <- .prior_kernel(first$centers, se, axes[[1L]])
  b <- .prior_kernel(second$centers, se, axes[[2L]])
  a_obs <- a[(occupied - 1L) %/% bins + 1L, , drop = FALSE]
  b_obs <- b[(occupied - 1L) %% bins + 1L, , drop = FALSE]
  columns <- function(idx) {
    a_obs[, (idx - 1L) %/% g + 1L, drop = FALSE] *
      b_obs[, (idx - 1L) %% g + 1L, drop = FALSE]
  }

  k <- columns(ids)

  if (any(drop(k %*% pi) < 1e-6 * weight)) {
    nearest <- (max.col(a_obs, ties.method = "first") - 1L) * g +
      max.col(b_obs, ties.method = "first")
    ids <- union(ids, nearest)
    # warm start: 90% previous weights and 10% uniform
    pi <- 0.9 * c(pi, numeric(length(ids) - length(pi))) + 0.1 / length(ids)
    k <- columns(ids)
  }

  ratio <- matrix(0, bins, bins)
  for (iter in 0:200) {
    ratio[occupied] <- weight / drop(k %*% pi)
    d <- crossprod(b, ratio) %*% a
    gap <- max(0, max(d) - 1)
    if (gap <= tol || iter == 200L) break
    add <- setdiff(.joint_peaks(d, tol), ids)
    if (length(add)) {
      ids <- c(ids, add)
      pi <- c(pi, numeric(length(add)))
      k <- cbind(k, columns(add))
    }
    step <- .mixture_weights(k, weight, pi, tol = tol, maxit = 1L)
    if (identical(step$pi, pi)) break
    active <- step$pi > 0
    pi <- step$pi[active]
    ids <- ids[active]
    k <- k[, active, drop = FALSE]
  }

  active <- which(pi > 0)
  keep <- active[order(ids[active])]
  ids <- ids[keep]
  u <- cbind(axes[[1L]][(ids - 1L) %/% g + 1L], axes[[2L]][(ids - 1L) %% g + 1L])
  list(u = u, pi = pi[keep], gap = gap, converged = gap <= tol, axes = axes, ids = ids)
}
