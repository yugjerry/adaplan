\docType{package}
\name{adaplan-package}
\alias{adaplan-package}
\title{Adaptive sample splitting for large-scale testing of \if{latex}{\cr}composite hypotheses}
\description{
AdaPlan chooses how many observations to use for screening a family
of hypotheses. A larger pilot can improve the choice of hypotheses
and test directions, but leaves fewer observations for confirmation.
}
\details{
At each candidate split, \code{\link[=adaplan]{adaplan()}} uses the pilot data to predict
how many discoveries to expect if screening ends there. It compares
this prediction with the expected number of discoveries from continuing.
When screening ends, it tests the selected hypotheses once on the
remaining observations with a Bonferroni correction.

The aim is to maximize the expected number of discoveries while
controlling the family-wise error rate, the probability of at least
one false rejection. This requires valid confirmation p-values
conditional on the pilot at each candidate split.
}
\section{Applications}{

\itemize{
\item \strong{Outcome-wide analysis in matched designs.} Use \code{\link[=matched_test]{matched_test()}}
for a binary treatment or \code{\link[=dose_test]{dose_test()}} for a continuous exposure.
\item \strong{Composite Gaussian mean testing.} Use \code{\link[=gaussian_test]{gaussian_test()}} to test a
one-sided hypothesis for each outcome with known marginal variance.
\item \strong{Partial conjunction testing.} Use \code{\link[=pch_test]{pch_test()}} to assess whether an
effect is present in at least a prespecified number of independent studies.
}

For other hypotheses, specify an M-statistic with \code{\link[=m_stat]{m_stat()}} or a
U-statistic with \code{\link[=u_stat]{u_stat()}}. Run \code{browseVignettes("adaplan")} to find
worked examples for each design and a paired study with custom tests.
}

\references{
Gui Y, Engelman M, Herd P, Sicinski K, Small D and Ren Z (2026).
\href{https://arxiv.org/abs/2612.44988}{Adaptive sample
splitting for large-scale testing of composite hypotheses}.
arXiv:2612.44988.
}
\author{
\strong{Maintainer}: Yu Gui \email{yugui@wharton.upenn.edu} [copyright holder]

Authors:
\itemize{
  \item Michal Engelman [copyright holder]
  \item Pamela Herd [copyright holder]
  \item Kamil Sicinski [copyright holder]
  \item Dylan Small [copyright holder]
  \item Zhimei Ren [copyright holder]
}

}
