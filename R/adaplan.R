adaplan <- function(data, tests = NULL, grid = NULL, alpha = 0.10,
                    alpha_screen = 0.75, draws = 16L, seed = NULL,
                    shuffle = FALSE, warmup = 0.1, step = 0.02) {
  if (!is.null(grid) && !missing(step))
    stop("Supply either grid (row counts) or step (a full-sample proportion).",
         call. = FALSE)
  design <- .design(data, tests)
  data <- design$data
  tests <- design$tests
  dose <- tests[[1L]]$type == "dose"
  if (dose && !missing(alpha_screen))
    stop("Dose tests use Sens-Val screening at alpha. Omit alpha_screen.", call. = FALSE)

  for (level in list(alpha, alpha_screen)) {
    if (!.scalar(level) || level <= 0 || level >= 1)
      stop("alpha and alpha_screen must lie strictly between 0 and 1.", call. = FALSE)
  }
  .integer_from(draws, 1, "draws")
  if (!is.null(seed)) .integer_from(seed, 0, "seed")
  if (!is.logical(shuffle) || length(shuffle) != 1L || is.na(shuffle))
    stop("shuffle must be TRUE or FALSE.", call. = FALSE)
  if (!.scalar(warmup) || warmup < 0 || warmup >= 1)
    stop("warmup must be a proportion of the full sample in [0, 1).", call. = FALSE)

  total <- nrow(data)
  degree <- max(vapply(tests, function(t) t$degree, 1L))
  if (!is.null(grid)) step <- NULL
  grid <- .validate_grid(grid, total, 2 * degree, step)
  if (length(grid) == 1L) warmup <- 0
  if (warmup > 0) grid <- .warmup_grid(grid, warmup, total, 2 * degree)

  max_block <- max(max(grid), total - min(grid))
  for (i in seq_along(tests)) {
    t <- tests[[i]]
    fields <- c(if (is.character(t$score)) t$score, t$fields)
    absent <- setdiff(fields, names(data))
    if (length(absent))
      stop("Unknown column '", absent[1L], "' for hypothesis '", names(tests)[i], "'.",
           call. = FALSE)
    if (t$type == "U" && is.null(t$projection) && choose(max_block, t$degree) > 1e7)
      stop("Hypothesis '", names(tests)[i], "' could exceed 10,000,000 tuples ",
           "in one block. Supply an efficient projection to u_stat().", call. = FALSE)
  }
  opts <- list(total = total, grid = grid, step = step, alpha = alpha, alpha_screen = alpha_screen,
               screen_z = stats::qnorm(alpha_screen, lower.tail = FALSE),
               draws = draws, seed = seed, shuffle = shuffle, warmup = warmup)
  opts$screen <- if (dose) "Sens-Val" else "raw"
  if (dose) opts$alpha_screen <- opts$screen_z <- NULL
  run <- function() {
    order <- if (shuffle) sample.int(total) else seq_len(total)
    if (length(grid) > 1L) {
      opts$rollout_seed <- if (is.null(seed)) sample.int(.Machine$integer.max, 1L) else seed
    }
    split <- if (dose) .dose_plan(data, order, tests, opts) else .plan(data, order, tests, opts)
    .confirm(data, order, tests, split, opts)
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}

.validate_grid <- function(grid, total, minimum, step = 0.02) {
  if (total < 2 * minimum)
    stop("Need at least ", minimum, " rows on each side of the split.", call. = FALSE)
  if (is.null(grid)) {
    if (!.scalar(step) || step <= 0 || step > 0.70)
      stop("step must be a proportion of the full sample in (0, 0.70].",
           call. = FALSE)
    if (step * total <= 1) {
      sizes <- seq.int(ceiling(total / 10), ceiling(8 * total / 10))
    } else {
      sizes <- .round_up(total * c(seq(0.10, 0.80, by = step), 0.80))
    }
    grid <- unique(pmin(total - minimum, pmax(minimum, sizes)))
  }
  if (!is.numeric(grid) || !is.null(dim(grid)) || !length(grid) ||
      any(!is.finite(grid)) || any(grid != floor(grid)) ||
      any(grid < minimum | grid > total - minimum) || any(diff(grid) <= 0))
    stop("grid must contain strictly increasing integer pilot sizes between ",
         minimum, " and ", total - minimum, ".", call. = FALSE)
  as.integer(grid)
}

.round_up <- function(target) {
  near <- abs(target - round(target)) <= 32 * .Machine$double.eps * pmax(1, target)
  target[near] <- round(target[near])
  ceiling(target)
}

.warmup_grid <- function(grid, warmup, total, minimum) {
  first <- as.integer(max(minimum, .round_up(warmup * total)))
  later <- grid[grid > first]
  if (!length(later))
    stop("The warm-up pilot has ", first, " rows, but grid has no larger pilot size. ",
         "Lower warmup or extend grid.", call. = FALSE)
  c(first, later)
}

.confirm <- function(data, order, tests, split, opts) {
  m <- split$pilot
  pilot_rows <- order[seq_len(m)]
  confirm_rows <- order[-seq_len(m)]
  s <- split$summaries
  selected <- split$selected
  q <- sum(selected)
  pilot_results <- data.frame(
    hypothesis = names(tests), n = s$n, estimate = s$estimate, reference = s$reference,
    std_error = s$sigma / sqrt(s$n), reference_se = s$omega / sqrt(s$n),
    eligible = split$eligible, selected = selected
  )
  results <- data.frame(
    hypothesis = names(tests), method = vapply(tests, function(t) t$type, ""),
    alternative = ifelse(s$direction > 0, "greater", "less"),
    calibration = vapply(tests, function(t) t$calibration, ""),
    selected = selected, n = NA_integer_, estimate = NA_real_, reference = NA_real_,
    std_error = NA_real_, reference_se = NA_real_, p_value = NA_real_,
    p_adjusted = NA_real_, rejected = FALSE,
    status = ifelse(split$eligible, "screened out", "ineligible"),
    row.names = NULL
  )
  views <- NULL
  if (length(split$views)) {
    views <- do.call(rbind, split$views)
    names(views)[4:6] <- c("pilot_estimate", "pilot_std_error", "pilot_p_value")
    views[c("estimate", "std_error", "p_value")] <- NA_real_
    views$selected <- selected[match(views$hypothesis, names(tests))]
  }
  if (q > 0L) {
    heldout <- data[confirm_rows, , drop = FALSE]
    chosen <- tests[selected]
    d <- s$direction[selected]
    if (opts$screen == "Sens-Val") {
      h <- .dose_confirm(chosen, heldout, d)
    } else {
      block <- .raw_block(chosen, heldout, d, .test_groups(chosen), confirm = TRUE)
      h <- block$summaries
      if (length(block$views)) {
        metrics <- c("estimate", "std_error", "p_value")
        verified <- do.call(rbind, block$views)
        stopifnot(identical(views$hypothesis[views$selected], verified$hypothesis),
                  identical(views$view[views$selected], verified$view))
        views[views$selected, metrics] <- verified[metrics]
      }
    }
    results$n[selected] <- h$n
    results$estimate[selected] <- h$estimate
    results$reference[selected] <- h$reference
    results$std_error[selected] <- h$sigma / sqrt(h$n)
    results$reference_se[selected] <- h$omega / sqrt(h$n)
    results$p_value[selected] <- h$p_value
    results$p_adjusted[selected] <- pmin(1, q * h$p_value)
    results$rejected[selected] <- !is.na(h$p_value) & h$p_value <= opts$alpha / q
    unavailable <- if (opts$screen == "Sens-Val") "degenerate weak-null score" else
      "zero reference scale"
    results$status[selected] <- ifelse(!is.na(h$p_value), "tested",
                                      ifelse(h$n < 2L, "too few complete pairs", unavailable))
  }
  if (!is.null(views)) {
    views <- views[order(match(views$hypothesis, names(tests))), , drop = FALSE]
    rownames(views) <- NULL
  }
  structure(list(pilot = m, stop_index = split$stop_index, pilot_rows = pilot_rows,
                 confirm_rows = confirm_rows, checkpoints = split$checkpoints,
                 pilot_results = pilot_results, results = results,
                 specifications = .test_settings(tests), view_results = views,
                 cutoff = if (q) opts$alpha / q else NA_real_, settings = opts),
            class = "adaplan_fit")
}

.test_settings <- function(tests) {
  data.frame(
    hypothesis = names(tests),
    column = vapply(tests, function(t)
      if (is.character(t$score)) t$score else NA_character_, ""),
    method = vapply(tests, function(t) t$type, ""),
    degree = vapply(tests, function(t) if (t$type == "PCH") NA_integer_ else t$degree, 1L),
    views = vapply(tests, function(t) if (t$type == "PCH") length(t$views) else 1L, 1L),
    r = vapply(tests, function(t) if (t$type == "PCH") t$r else NA_integer_, 1L),
    exposure = vapply(tests, function(t)
      if (t$type == "dose") t$exposure else NA_character_, ""),
    custom_projection = vapply(tests, function(t) !is.null(t$projection), FALSE),
    alternative = vapply(tests, function(t) t$alternative, ""),
    null = vapply(tests, function(t)
      if (t$type %in% c("M", "U", "PCH", "dose")) t$null else NA_real_, 0),
    scale = vapply(tests, function(t) t$scale, 0),
    known_sd = vapply(tests, function(t)
      if (is.null(t$known_sd)) NA_real_ else t$known_sd, 0),
    gamma = vapply(tests, function(t)
      if (t$type %in% c("Huber", "signed rank", "dose")) t$gamma else NA_real_, 0),
    clip = vapply(tests, function(t) if (is.null(t$clip)) NA_real_ else t$clip, 0),
    calibration = vapply(tests, function(t) t$calibration, ""),
    row.names = NULL
  )
}
