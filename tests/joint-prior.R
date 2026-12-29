library(adaplan)
fit_joint <- utils::getFromNamespace(".fit_joint", "adaplan")
posterior <- utils::getFromNamespace(".joint_posterior", "adaplan")

x <- cbind(c(-.31, -.26, -.16, -.15, .10, .28, .39, .39, .46, .59),
           c(-.43, -.41, .58, .51, -.11, -.41, -.40, .34, .43, .35))
z <- cbind(c(-.1, .3, .3, -.2, 0), c(-.2, .4, -.1, .2, 0))
check <- function(prior, x, se) {
  w <- posterior(prior, x, se)
  stopifnot(prior$converged, prior$gap <= 1e-6,
            all(prior$pi > 0), abs(sum(prior$pi) - 1) < 1e-12,
            ncol(prior$u) == ncol(x), nrow(prior$u) == length(prior$pi),
            ncol(w) == nrow(prior$u), nrow(w) == nrow(x),
            all(w >= 0), max(abs(rowSums(w) - 1)) < 1e-12)
  w %*% prior$u
}

first <- fit_joint(x, .15)
expected <- cbind(c(-.08573838, .47183130, .20789828, -.13880979, .11206968),
                  c(-.28668904, .37324073, -.23187551, .49758466, -.13065240))
stopifnot(max(abs(check(first, z, .15) - expected)) < 1e-6)
later <- fit_joint(.9 * x + .02, .11, first)
expected <- cbind(c(-.16987306, .44653593, .20176697, -.11266242, .11400119),
                  c(-.30060314, .35066628, -.19307635, .49139836, -.08250199))
stopifnot(identical(first$axes, later$axes),
          max(abs(check(later, z, .11) - expected)) < 1e-6)

three <- cbind(x, x[, 1] + x[, 2])
fit <- fit_joint(three, .2)
means <- check(fit, three, .2)
for (i in seq_len(nrow(three))) {
  mass <- fit$pi * apply(fit$u, 1, function(u) prod(dnorm(three[i, ], u, .2)))
  stopifnot(max(abs(means[i, ] - drop(mass %*% fit$u) / sum(mass))) < 1e-10)
}

prior <- list(u = rbind(c(1, 0), c(0, 1)), pi = c(.75, .25))
w <- posterior(prior, rbind(c(0, 0), c(100, 0), c(0, 100)), 1e-200)
stopifnot(all(w == rbind(c(.75, .25), c(1, 0), c(0, 1))))
for (j in 2:4) {
  singleton <- matrix(0, 1L, j)
  fit <- fit_joint(singleton, .2)
  stopifnot(all(is.finite(check(fit, singleton, .2))))
}

extreme <- cbind(c(-1000, 1000), c(-1000, 1000))
initial <- fit_joint(extreme, .05)
extreme[, 1] <- -extreme[, 1]
updated <- fit_joint(extreme, .01, initial)
stopifnot(all(sign(check(updated, extreme, .01)) == sign(extreme)))
