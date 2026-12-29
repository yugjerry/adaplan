gaussian_test <- function(columns = NULL, known_sd = 1, null = 0,
                          alternative = "greater") {
  .positive(known_sd, "known_sd")
  .family(columns, .spec("M", NULL, 1L, null, alternative, 1, NULL,
                         known_sd = known_sd))
}

matched_test <- function(columns = NULL, statistic = c("huber", "signed_rank"),
                         gamma = 1, clip = 1, alternative = "pilot") {
  statistic <- match.arg(statistic)
  if (statistic == "huber") {
    .positive(clip, "clip")
    template <- .spec("Huber", NULL, 1L, 0, alternative, 1, NULL,
                      gamma = gamma, clip = clip)
  } else {
    if (!missing(clip) && !identical(clip, 1))
      stop("clip applies only to Huber scores.", call. = FALSE)
    template <- .spec("signed rank", NULL, 2L, 0, alternative, 1, NULL, gamma = gamma)
  }
  .family(columns, template)
}

pch_test <- function(columns = NULL, r = NULL, known_sd = 1, null = 0,
                     alternative = "greater") {
  if (!is.null(columns) && !.valid_names(columns))
    stop("Supply unique column names for pch_test().", call. = FALSE)
  if (!is.null(r)) .integer_from(r, 2L, "r")
  if (!is.numeric(known_sd) || !is.null(dim(known_sd)) || !length(known_sd) ||
      any(!is.finite(known_sd)) || any(known_sd <= 0))
    stop("known_sd must contain positive finite standard deviations.", call. = FALSE)
  test <- .spec("PCH", NULL, 1L, null, alternative, 1, NULL)
  if (test$alternative == "pilot")
    stop("Set a common 'greater' or 'less' alternative for PCH.", call. = FALSE)
  test$columns <- columns
  test$r <- r
  test$view_sd <- known_sd
  test$calibration <- "Gaussian PCH"
  test
}

dose_test <- function(exposure, columns = NULL, gamma = 1) {
  if (!is.numeric(exposure) || !is.null(dim(exposure))) .check_name(exposure)
  template <- .spec("dose", NULL, 1L, 0, "pilot", 1, NULL, gamma = gamma)
  template$exposure <- exposure
  .family(columns, template)
}

.family <- function(columns, template) {
  if (!is.null(columns) && !.valid_names(columns))
    stop("Supply unique, nonempty column names.", call. = FALSE)
  structure(list(columns = columns, template = template), class = "adaplan_family")
}

adaplan_gaussian <- function(data, known_sd = 1, null = 0, alternative = "greater",
                             columns = NULL, ...) {
  adaplan(data, gaussian_test(columns, known_sd, null, alternative), ...)
}

adaplan_matched <- function(data, gamma = 1, clip = 1,
                            statistic = c("huber", "signed_rank"),
                            alternative = "pilot", columns = NULL, ...) {
  adaplan(data, matched_test(columns, match.arg(statistic), gamma, clip, alternative), ...)
}

adaplan_pch <- function(studies, r = NULL, known_sd = 1, null = 0,
                        alternative = "greater", columns = NULL, ...) {
  adaplan(studies, pch_test(columns, r, known_sd, null, alternative), ...)
}

adaplan_dose <- function(dz, dr, gamma = 1, columns = NULL, ...) {
  adaplan(dr, dose_test(dz, columns, gamma), ...)
}
