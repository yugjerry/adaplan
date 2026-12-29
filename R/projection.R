.u_projection <- function(data, kernel, degree) {
  n <- nrow(data)
  count <- choose(n, degree)
  if (!is.finite(count) || count > 1e7) {
    stop(sprintf(paste0("A degree-%d U-statistic on %d rows exceeds the ",
                        "10,000,000-tuple limit per block. ",
                        "Use a faster analytic projection or a smaller design."),
                 degree, n), call. = FALSE)
  }

  offsets <- lapply(seq_len(degree), function(k) round(choose(seq_len(n) - 1L, k)))
  batch <- 65536L
  total <- numeric(n)
  for (start in seq.int(0L, count - 1L, by = batch)) {
    index <- seq.int(start, min(start + batch, count) - 1L)
    rows <- vector("list", degree)
    for (k in degree:2L) {
      j <- findInterval(index, offsets[[k]])
      rows[[k]] <- j
      index <- index - offsets[[k]][j]
    }
    rows[[1L]] <- index + 1L
    args <- lapply(rows, function(i) data[i, , drop = FALSE])
    h <- do.call(kernel, args)
    if (!is.numeric(h) || !is.null(dim(h)) || length(h) != length(index) ||
        any(!is.finite(h))) {
      stop("The kernel must return a numeric vector with one finite value per tuple.",
           call. = FALSE)
    }

    if (start == 0L) origin <- as.double(h[1L])
    h <- as.double(h) - origin
    for (i in rows) {
      sums <- rowsum(h, i, reorder = FALSE)
      at <- as.integer(rownames(sums))
      total[at] <- total[at] + sums[, 1L]
    }
  }
  g <- origin + total / choose(n - 1L, degree - 1L)
  if (any(!is.finite(g))) {
    stop("U-statistic sums overflowed. Rescale the kernel.", call. = FALSE)
  }
  g
}
