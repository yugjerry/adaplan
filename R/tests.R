m_stat <- function(score, null = 0, alternative = "greater", known_sd = NULL,
                   confirm = NULL, scale = 1) {
  if (!is.function(score)) .check_name(score)
  if (!is.null(known_sd)) .positive(known_sd, "known_sd")
  .spec("M", score, 1L, null, alternative, scale, confirm, known_sd = known_sd)
}

u_stat <- function(kernel = NULL, degree = 2L, null = 0, alternative = "greater",
                   confirm = NULL, scale = 1, projection = NULL) {
  if (is.null(kernel) == is.null(projection) ||
      !(is.function(kernel) || is.function(projection)))
    stop("Supply exactly one function, kernel or projection.", call. = FALSE)
  .integer_from(degree, 2, "degree")
  .spec("U", kernel, as.integer(degree), null, alternative, scale, confirm,
        projection = projection)
}

mean_tests <- function(columns, null = 0, alternative = "greater",
                       known_sd = NULL, scale = 1) {
  if (!.valid_names(columns))
    stop("Supply unique, nonempty column names.", call. = FALSE)
  stats::setNames(lapply(columns, m_stat, null = null, alternative = alternative,
                         known_sd = known_sd, scale = scale), columns)
}

huber_test <- function(column, clip = 1, gamma = 1, alternative = "pilot") {
  .check_name(column)
  .positive(clip, "clip")
  .spec("Huber", column, 1L, 0, alternative, 1, NULL, gamma = gamma, clip = clip)
}

signed_rank_test <- function(column, gamma = 1, alternative = "pilot") {
  .check_name(column)
  .spec("signed rank", column, 2L, 0, alternative, 1, NULL, gamma = gamma)
}

.spec <- function(type, score, degree, null, alternative, scale, confirm,
                  gamma = 1, clip = NULL, known_sd = NULL, projection = NULL) {
  if (!.scalar(null)) stop("null must be one finite number.", call. = FALSE)
  if (!.scalar(gamma) || gamma < 1) stop("gamma must be at least 1.", call. = FALSE)
  .positive(scale, "scale")
  if (!is.character(alternative) || length(alternative) != 1L ||
      !alternative %in% c("greater", "less", "pilot"))
    stop("alternative must be 'greater', 'less' or 'pilot'.", call. = FALSE)
  if (!is.null(confirm) && !is.function(confirm))
    stop("confirm must be a function.", call. = FALSE)
  calibration <- if (!is.null(confirm)) "custom" else if (type != "M") {
    "asymptotic normal"
  } else if (is.null(known_sd)) "Student t" else "Gaussian z"
  structure(list(type = type, score = score, degree = degree, null = unname(null),
                 alternative = unname(alternative), scale = unname(scale), confirm = confirm,
                 gamma = unname(gamma), clip = unname(clip), known_sd = unname(known_sd),
                 calibration = calibration, projection = projection), class = "adaplan_test")
}

.scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

.positive <- function(x, what) {
  if (!.scalar(x) || x <= 0)
    stop(what, " must be a positive finite number.", call. = FALSE)
}

.integer_from <- function(x, min_value, what) {
  if (!.scalar(x) || x < min_value || x > .Machine$integer.max || x != floor(x))
    stop(what, " must be an integer of at least ", min_value, ".", call. = FALSE)
}

.valid_names <- function(x) {
  is.character(x) && length(x) > 0L && !anyNA(x) && all(nzchar(trimws(x))) &&
    !anyDuplicated(x)
}

.check_name <- function(x) {
  if (length(x) != 1L || !.valid_names(x))
    stop("Supply a single column name.", call. = FALSE)
}
