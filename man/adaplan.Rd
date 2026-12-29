\name{adaplan}
\alias{adaplan}
\title{Adaptive sample splitting and confirmatory testing}
\usage{
adaplan(
  data,
  tests = NULL,
  grid = NULL,
  alpha = 0.1,
  alpha_screen = 0.75,
  draws = 16L,
  seed = NULL,
  shuffle = FALSE,
  warmup = 0.1,
  step = 0.02
)
}
\arguments{
\item{data}{A numeric matrix or data frame with one independent unit per
row. Outcomes within a row may be dependent. An unnamed matrix receives
names V1, V2, etc. User-supplied functions receive data frames.
For \code{\link[=pch_test]{pch_test()}}, supply a list of tables (one per study) or a numeric
array indexed by row, outcome and study. Studies use the same row
count and split. Named outcomes align by name and unnamed outcomes by
position. Only \code{\link[=dose_test]{dose_test()}} handles missing outcomes.}

\item{tests}{A \link[=gaussian_test]{test specification}, an individual
test or a named list of hypotheses. A list may combine \code{\link[=m_stat]{m_stat()}},
\code{\link[=u_stat]{u_stat()}}, \code{\link[=huber_test]{huber_test()}}, \code{\link[=signed_rank_test]{signed_rank_test()}} and \code{\link[=pch_test]{pch_test()}}
on columns of one table. The default \code{\link[=mean_tests]{mean_tests()}} tests each
column with a one-sided t-test. Specify the outcome columns when
the data include identifiers or covariates.}

\item{grid}{Optional strictly increasing integer pilot set sizes in rows.
Supply a single size for a fixed split. If the largest degree of any
statistic is \eqn{d}, each set needs at least \eqn{2d} rows.
Specify either \code{grid} or \code{step}.}

\item{alpha}{Target family-wise error rate in (0, 1).}

\item{alpha_screen}{Level in (0, 1) for screening by one-sided p-values.
For \code{\link[=dose_test]{dose_test()}}, omit this argument. Sens-Val screening
(Bekerman et al., 2026) uses \code{alpha}.}

\item{draws}{Number of Monte Carlo draws for the rollout value.
The default is 16.}

\item{seed}{Optional nonnegative integer seed for shuffling and rollout.
Supplying it restores the caller's random state on exit.}

\item{shuffle}{If \code{TRUE}, randomly permute the rows before forming the
first pilot set. Otherwise use the original row order.}

\item{warmup}{Proportion of the full sample used as a warm-up pilot for
exploration. The warm-up pilot fixes any data-dependent testing
directions, and no stopping decision is made on it. AdaPlan then expands
the pilot set through the larger candidate sizes and decides at each one
whether to stop. The default \code{0.1} uses the first 10 percent of the
rows. The warm-up pilot is never smaller than the smallest size allowed
in \code{grid}. Set \code{warmup = 0} to omit the warm-up, so that the first
candidate size is already a decision step. A fixed split has no warm-up.}

\item{step}{Pilot increment as a proportion of the full sample size.
The default \code{0.02} gives 10, 12, ..., 80 percent. Use a positive
fraction up to \code{0.70}. The final target is always 80 percent, so
the last increment can be shorter. For multiple studies the
denominator is the original row count in each study. For matched
pairs it is the total pair count, before outcome-specific omissions.}
}
\value{
An \code{adaplan_fit} list with print, plot and data frame methods.
\itemize{
\item \code{stop_index} is the stopping time \eqn{\hat{\tau}}{tau-hat}, the
one-based index of the selected split. \code{pilot} is the corresponding
pilot set size \eqn{m_{\hat{\tau}}}{m[tau-hat]}.
\item \code{pilot_rows} and \code{confirm_rows} give the original row indices of the
pilot and confirmatory sets. For multiple studies these indices and
sample sizes apply to each study.
\item \code{checkpoints} gives the estimated reward (\code{D_hat}), look-ahead value
(\code{lookahead}), rollout value (\code{rollout}), numbers of eligible and
retained hypotheses, prior optimization gap and action at each visited
step. Skipped calculations are \code{NA}.
\item \code{pilot_results} reports the final pilot estimates, reference means,
standard errors, eligibility and screening decisions.
\item \code{results} has one row per hypothesis. \code{selected} identifies the
screened set and \code{rejected} the rejection set. \code{p_value} and
\code{p_adjusted} are the raw and Bonferroni-adjusted confirmatory
p-values. Untested hypotheses have missing p-values. Other columns
give the direction, calibration, estimate, reference mean, standard
errors, sample size (\code{n}) and test status.
\item For continuous exposures, \code{estimate} is the unadjusted slope through
the origin with a delta-method standard error. The p-value uses a
separate sensitivity-adjusted score. For partial conjunction, the
estimate is the r-th largest study mean (r-th smallest for a lower
alternative). Standard errors are reported by study.
\item \code{view_results} gives study-specific pilot and confirmatory estimates,
standard errors and p-values for partial conjunction tests, or \code{NULL}
otherwise. Only the combined p-values determine rejections.
\item \code{cutoff} gives the Bonferroni level or \code{NA} if no hypothesis is retained.
\item \code{settings$grid} records the pilot set sizes, \code{settings$step} the
requested increment (\code{NULL} for an explicit grid) and
\code{settings$rollout_seed} the base seed of the rollout draws.
\code{specifications} records scalar test settings. Save the analysis
script to retain any user-supplied functions.
}
}
\description{
\code{adaplan()} uses the pilot data to decide whether to stop screening
or add another block of observations. When screening ends, it tests
the selected hypotheses on the remaining observations. All hypotheses
share one split.
}
\details{
Prespecify the hypotheses, grid and row order independently of the
outcomes. Choose the seed before inspecting any confirmatory results.
Use \code{shuffle = TRUE} to permute the rows independently of the outcomes.

\strong{Pilot set and confirmatory set.} At step \eqn{k}, the first
\eqn{m_k} of the \eqn{I} observations form the pilot set. The remaining
\eqn{I-m_k} observations form the confirmatory set if the procedure
stops at this step. The splitting ratio is \eqn{m_k/I}. With \code{step},
AdaPlan rounds each target size up, restricts it to the feasible range
and removes duplicates. For example, \code{step = 0.05} with 400 observations
gives pilot set sizes 40, 60, 80, ..., 320. With the default
\code{warmup = 0.1}, the first 40 observations form the warm-up pilot and
the decision steps are 60, 80, ..., 320. With \code{warmup = 0.2}, the
warm-up pilot has 80 observations and the decision steps are
100, 120, ..., 320.

\strong{Pilot screening.} The screened set consists of the hypotheses
retained at the current step. To estimate confirmatory power, AdaPlan
fits a mixing distribution by nonparametric maximum likelihood using
all eligible pilot estimates, including those outside the screened set.
Scalar statistics share a prior after centering, orienting and scaling.
Set \code{scale} in advance when effects are measured in different units.
Partial conjunction hypotheses share a separate joint prior for each
combination of the number of studies and the replication requirement.

\strong{Stopping rule.} The reward \eqn{D_k} is the expected number of
discoveries conditional on the pilot data if the procedure stops now.
The continuation value \eqn{C_k} is the corresponding expectation if
the pilot set expands and the procedure subsequently stops optimally.
Algorithm 1 of Gui et al. (2026) stops at the first step where the
estimated reward is at least the estimated continuation value. As in
Appendix F.1 of the paper, AdaPlan estimates the continuation value by
the larger of two quantities.
\itemize{
\item The \strong{look-ahead value} \eqn{L_k} corresponds to committing now
to the best remaining fixed split.
\item The \strong{rollout value} \eqn{L_k^{(\mathrm{roll})}} allows one more block of pilot
observations before choosing between stopping and the best remaining
fixed split.
}

At each decision step, AdaPlan stops if the estimated reward is at
least as large as both continuation estimates,
\eqn{\hat{D}_k \ge \max(\hat{L}_k, \hat{L}_k^{(\mathrm{roll})})}{D_hat >= max(lookahead, rollout)}.
If the look-ahead value exceeds the estimated reward, AdaPlan expands
the pilot set without simulating the rollout. If no earlier step is
chosen, the pilot ends at the last candidate size.

\strong{Confirmatory testing.} If the screened set contains \eqn{q > 0}
hypotheses at the stopping time, each is tested at the Bonferroni level
\eqn{\alpha/q}{alpha/q} on the confirmatory set.

\strong{Error control.} AdaPlan controls the family-wise error rate at
\code{alpha} when the confirmatory p-values are valid conditional on the
pilot set at every candidate split (Proposition 3.2 of Gui et al., 2026).
The Gaussian z and Student t
tests are exact under their Gaussian models. The tests for matched
pairs, continuous exposures and U-statistics use large-sample normal
approximations. Custom tests must use only the supplied observations
and prespecified inputs.
}
\references{
Gui Y, Engelman M, Herd P, Sicinski K, Small D and Ren Z (2026).
\href{https://arxiv.org/abs/2612.44988}{Adaptive sample
splitting for large-scale testing of composite hypotheses}.
arXiv:2612.44988.

Bekerman W, Dalal A, del Ninno C and Small DS (2026). Planning for gold:
Hypothesis screening with split samples for valid powerful testing in
matched observational studies. \emph{Biometrika}, 113(1), asaf078.
\doi{10.1093/biomet/asaf078}.
}
\examples{
set.seed(21)
d <- data.frame(x = rnorm(120, 0.6), y = rnorm(120))
tests <- list(location = m_stat("x"),
              spread = u_stat(function(a, b) (a$y - b$y)^2 / 2, null = 1))
fit <- adaplan(d, tests, step = 0.05, seed = 7)
fit$stop_index
fit$pilot
fit$checkpoints
subset(fit$results, selected, select = c(hypothesis, p_adjusted, rejected))

d2 <- data.frame(x = rnorm(120, 0.5), y = rnorm(120))
both <- adaplan(list(a = d, b = d2), pch_test(), grid = c(20, 40), seed = 7)
both$view_results
}
