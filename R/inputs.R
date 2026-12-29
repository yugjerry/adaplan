.as_table <- function(data) {
  if (!(is.matrix(data) && is.numeric(data)) && !is.data.frame(data))
    stop("data must be a numeric matrix or data frame.", call. = FALSE)
  if (!is.null(colnames(data)) && !.valid_names(colnames(data)))
    stop("Use unique, nonempty column names.", call. = FALSE)
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (!.valid_names(names(data))) stop("Supply at least one outcome.", call. = FALSE)
  data
}

.bind_views <- function(test, fields, views = fields) {
  j <- length(fields)
  if (j < 2L)
    stop("PCH requires at least two views. Supply a list of studies or specify ",
         "view columns in pch_test().", call. = FALSE)
  if (is.null(test$r)) test$r <- j
  if (test$r > j) stop("r cannot exceed the number of views.", call. = FALSE)
  test$r <- as.integer(test$r)
  sd <- test$view_sd
  if (length(sd) == 1L) {
    sd <- rep(unname(sd), j)
  } else if (length(sd) != j) {
    stop("Supply one known_sd or one per view.", call. = FALSE)
  } else if (!is.null(names(sd))) {
    if (!.valid_names(names(sd)) || !setequal(names(sd), views))
      stop("Named known_sd values must match the view names.", call. = FALSE)
    sd <- sd[views]
  }
  test$view_sd <- unname(sd)
  test$views <- views
  test$fields <- fields
  test
}

.study_design <- function(data, test) {
  if (!inherits(test, "adaplan_test") || test$type != "PCH")
    stop("For a list of studies or a 3D array, specify tests = pch_test().",
         call. = FALSE)
  if (is.array(data)) {
    if (!is.numeric(data) || length(dim(data)) != 3L)
      stop("Expected a numeric array of rows by outcomes by views.", call. = FALSE)
    dims <- dim(data)
    labels <- dimnames(data)
    data <- lapply(seq_len(dims[3L]), function(j) {
      matrix(data[, , j], nrow = dims[1L], ncol = dims[2L],
             dimnames = list(NULL, labels[[2L]]))
    })
    names(data) <- labels[[3L]]
  }
  if (length(data) < 2L) stop("Supply at least two studies.", call. = FALSE)
  views <- names(data)
  if (is.null(views)) views <- paste0("view", seq_along(data))
  if (!.valid_names(views)) stop("Use unique, nonempty study names.", call. = FALSE)
  named <- vapply(data, function(x) !is.null(colnames(x)), FALSE)
  if (any(named) && !all(named))
    stop("Name the outcomes in every study or leave all unnamed.", call. = FALSE)
  tables <- lapply(data, .as_table)
  if (length(unique(vapply(tables, nrow, 1L))) != 1L)
    stop("All views must have the same number of rows.", call. = FALSE)
  columns <- test$columns
  if (is.null(columns)) {
    columns <- names(tables[[1L]])
    if (!all(vapply(tables, function(t) setequal(names(t), columns), FALSE)))
      stop("Studies must have matching outcomes. Specify shared columns explicitly ",
           "if they include other variables.", call. = FALSE)
  }
  if (!all(vapply(tables, function(t) all(columns %in% names(t)), FALSE)))
    stop("Each requested outcome must be present in every study.", call. = FALSE)
  ids <- matrix(paste0("v", seq_len(length(columns) * length(views))), nrow = length(columns))
  joined <- tables[[1L]][, FALSE, drop = FALSE]
  for (j in seq_along(tables)) {
    joined[ids[, j]] <- tables[[j]][columns]
  }
  specs <- lapply(seq_along(columns), function(i) .bind_views(test, ids[i, ], views))
  list(data = joined, tests = stats::setNames(specs, columns))
}

.expand_family <- function(data, family) {
  t <- family$template
  columns <- family$columns
  if (is.null(columns)) columns <- names(data)
  if (t$type == "dose") {
    if (is.numeric(t$exposure)) {
      if (length(t$exposure) != nrow(data))
        stop("Supply one exposure gap per row.", call. = FALSE)
      key <- make.unique(c(names(data), ".gap"))[ncol(data) + 1L]
      data[[key]] <- t$exposure
      t$exposure <- key
    } else {
      if (!t$exposure %in% names(data) || !is.numeric(data[[t$exposure]]))
        stop("Supply a numeric exposure gap column.", call. = FALSE)
      if (is.null(family$columns)) columns <- setdiff(columns, t$exposure)
    }
    if (t$exposure %in% columns || !length(columns))
      stop("Dose outcomes must be separate from the exposure column.", call. = FALSE)
  }
  specs <- lapply(columns, function(column) {
    t$score <- column
    t
  })
  list(data = data, tests = stats::setNames(specs, columns))
}

.design <- function(data, tests) {
  if ((is.list(data) && !is.data.frame(data)) || length(dim(data)) == 3L)
    return(.study_design(data, tests))
  data <- .as_table(data)
  if (is.null(tests)) tests <- mean_tests(names(data))
  if (inherits(tests, "adaplan_family")) return(.expand_family(data, tests))
  if (inherits(tests, "adaplan_test")) {
    label <- if (is.character(tests$score)) tests$score else "test"
    tests <- stats::setNames(list(tests), label)
  }
  if (is.list(tests)) {
    for (i in seq_along(tests)) {
      if (!inherits(tests[[i]], "adaplan_family")) next
      family <- tests[[i]]
      if (family$template$type == "dose")
        stop("Pass dose_test() directly. Sens-Val needs a separate dose family.",
             call. = FALSE)
      if (length(family$columns) != 1L)
        stop("Specify a single column per named test or pass the whole family directly.",
             call. = FALSE)
      tests[[i]] <- .expand_family(data, family)$tests[[1L]]
    }
  }
  if (!is.list(tests) || !.valid_names(names(tests)) ||
      !all(vapply(tests, inherits, FALSE, what = "adaplan_test")))
    stop("tests must be a single specification or a nonempty, uniquely named list ",
         "of individual tests.", call. = FALSE)
  for (i in seq_along(tests)) {
    if (tests[[i]]$type == "PCH")
      tests[[i]] <- .bind_views(tests[[i]], tests[[i]]$columns)
  }
  list(data = data, tests = tests)
}
