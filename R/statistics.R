.block_stat <- function(test, block, direction) {
  n <- nrow(block)
  if (!is.null(test$projection)) {
    y <- test$projection(block)
    if (!is.numeric(y) || !is.null(dim(y)) || length(y) != n || any(!is.finite(y)))
      stop("projection must return one finite numeric value per row.")
    y <- as.double(y)
  } else if (test$type == "U") {
    y <- .u_projection(block, test$score, test$degree)
  } else {
    y <- if (is.function(test$score)) test$score(block) else block[[test$score]]
    if (!is.numeric(y) || !is.null(dim(y)) || length(y) != n || any(!is.finite(y)))
      stop("Expected one finite numeric score per row. Check column names and missing values.")
    y <- as.double(y)
  }

  estimate <- mean(y)
  reference <- test$null
  if (is.na(direction)) direction <- if (estimate >= reference) 1 else -1
  if (test$type %in% c("M", "U")) {
    sigma <- if (!is.null(test$known_sd)) test$known_sd else test$degree * stats::sd(y)
    omega <- sigma
  } else {
    gamma <- test$gamma
    bias <- (gamma - 1) / (gamma + 1)
    root_v <- 2 * sqrt(gamma) / (gamma + 1)
    if (test$type == "Huber") {
      xi <- pmax(-1, pmin(1, y / test$clip))
      estimate <- mean(xi)
      reference <- direction * bias * mean(abs(xi))
      contribution <- direction * xi - bias * abs(xi)
      omega <- root_v * sqrt(mean(xi^2))
    } else {
      if (any(y == 0) || anyDuplicated(abs(y)))
        stop("Signed ranks require no zeros or tied absolute differences.")

      g <- (n - 2 * findInterval(-y, sort(y)) - sign(y)) / (n - 1)
      estimate <- mean(g)
      reference <- direction * bias
      contribution <- 2 * g
      omega <- root_v * .rank_factor(n)
    }
    sigma <- max(sqrt(mean((contribution - mean(contribution))^2)), 1e-6)
  }

  values <- c(estimate = estimate, reference = reference, sigma = sigma,
              omega = omega, direction = direction)
  if (any(!is.finite(values))) stop("Nonfinite block statistic. Check score units.")
  values
}

.rank_factor <- function(n) sqrt(2 * (2 * n - 1) / (3 * (n - 1)))

.evaluate <- function(tests, block, direction, confirm = FALSE) {
  stage <- if (confirm) "confirmation" else "pilot"
  n <- nrow(block)
  ans <- vapply(seq_along(tests), function(i) {
    test <- tests[[i]]
    tryCatch({
      s <- .block_stat(test, block, direction[[i]])
      if (!confirm) return(s)
      p <- .p_value(test, block, s)
      c(s, p_value = p)
    }, error = function(e) {
      stop(sprintf("Hypothesis '%s' at %s (n = %d): %s",
                   names(tests)[i], stage, n, conditionMessage(e)), call. = FALSE)
    })
  }, numeric(5L + confirm))
  as.data.frame(t(ans))
}

.p_value <- function(test, block, s) {
  d <- s[["direction"]]
  if (!is.null(test$confirm)) {
    alternative <- if (d == 1) "greater" else "less"
    p <- test$confirm(block, test$null, alternative)
    if (inherits(p, "htest")) {
      if (length(p$alternative) == 1L &&
          p$alternative %in% c("greater", "less", "two.sided") &&
          p$alternative != alternative)
        stop("The htest alternative does not match the planned direction.")
      p <- p$p.value
    }
    if (!.scalar(p) || p < 0 || p > 1)
      stop("confirm must return a single p-value in [0, 1] or an htest.")
    return(unname(p))
  }
  if (s[["omega"]] == 0) return(NA_real_)
  n <- nrow(block)
  z <- d * (s[["estimate"]] - s[["reference"]]) * sqrt(n) / s[["omega"]]
  if (test$calibration == "Student t") {
    stats::pt(z, df = n - 1L, lower.tail = FALSE)
  } else {
    stats::pnorm(z, lower.tail = FALSE)
  }
}
