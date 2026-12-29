library(adaplan)
fit_prior <- getFromNamespace(".fit_prior", "adaplan")
posterior <- getFromNamespace(".posterior", "adaplan")
bin_index <- getFromNamespace(".bin_index", "adaplan")

eps <- .Machine$double.eps
for (bins in c(6L, 8L, 64L, 200L, 300L)) {
  edges <- c(0, .5 - 64 * eps, .5 - 16 * eps, .5, .5 + 16 * eps, 1)
  mid <- bins / 2
  stopifnot(all(bin_index(edges, bins)$index == c(1, mid, rep(mid + 1, 3), bins)))
}
stopifnot(identical(bin_index(c(2, 2), 6L)$index, c(1L, 1L)))

x <- c(-0.30, -0.26, -0.20, -0.15, 0.01, 0.28, 0.39, 0.40, 0.80)
se <- c(0.05, 0.20, 0.13, 0.30, 0.15, 0.18, 0.14, 0.10, 0.35)
check_fit <- function(x, se, expected, previous = NULL) {
  prior <- fit_prior(x, se, previous)
  post <- posterior(prior, x, se)
  stopifnot(prior$converged, prior$gap <= 1e-7,
            length(prior$u) == 150L, all(prior$pi >= 0),
            abs(sum(prior$pi) - 1) < 1e-12,
            max(abs(rowSums(post) - 1)) < 1e-12,
            max(abs(post %*% prior$u - expected)) < 1e-6)
  prior
}

common <- check_fit(x, rep(0.15, length(x)),
                    c(-0.18152141, -0.18140593, -0.18100164, -0.17996860,
                      -0.12702886, 0.33938415, 0.35040112, 0.35140399, 0.77778999))
first <- check_fit(x, se,
                   c(-0.26912641, -0.23282697, -0.23360641, -0.12573109,
                     -0.09676865, 0.36278035, 0.39194348, 0.39261472, 0.37075166))
later <- check_fit(0.7 * x + 0.13, 0.6 * se,
                   c(-0.06375837, -0.03552706, -0.03239472, 0.02184600,
                     0.06826997, 0.39118710, 0.40393726, 0.40402680, 0.39787532),
                   first)
stopifnot(identical(later$u, first$u))

constant <- fit_prior(rep(0.07, 4), rep(0.3, 4))
one <- posterior(constant, 0.07, 0.3)
tiny <- fit_prior(0, 1e-13)
off_grid <- posterior(list(u = c(-1, 0, 1), pi = c(0.4, 0, 0.6)),
                      c(-2, 0, 2), 1e-200)
stopifnot(constant$converged, identical(dim(one), c(1L, 150L)),
          abs(sum(one) - 1) < 1e-12,
          tiny$converged, abs(sum(tiny$u * tiny$pi)) <= 0.014 * 1e-13,
          all(off_grid == rbind(c(1, 0, 0), c(0.4, 0, 0.6), c(0, 0, 1))))
