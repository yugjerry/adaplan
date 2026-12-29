# Adaptive sample splitting for large-scale testing of composite hypotheses

A pilot sample helps narrow the list of hypotheses to test.
Each observation used for screening leaves one fewer for confirmation.

`adaplan()` chooses the split one block at a time.
It uses only the pilot to decide when to stop, then tests the selected hypotheses once on the remaining observations.
If you are new to the package, [install it](#installation) before running the example.

## Quick start

We want to identify which of 20 outcomes have positive population means.
Each row represents one of 200 independent participants.
The simulated measurements are Gaussian with known standard deviation 1.
Only the first three means are positive.

```r
library(adaplan)

set.seed(7)
Y <- matrix(rnorm(200 * 20), nrow = 200)
colnames(Y) <- paste0("outcome_", 1:20)
Y[, 1:3]  <- Y[, 1:3]  + 0.30
Y[, 4:20] <- Y[, 4:20] - 0.20

fit <- adaplan(Y, gaussian_test(), alpha = 0.05, seed = 42)
fit
fit$pilot
subset(fit$results, rejected, select = c(hypothesis, estimate, p_adjusted))
```

The pilot starts with a warm-up of 20 participants and grows by four at a time.
At 24, the first decision step, the prediction for stopping exceeds both estimates for continuing.

![The predicted advantage of stopping is positive at 24 pilot rows.](man/figures/README-split.png)

Ten outcomes pass the screen.
AdaPlan tests them on the remaining 176 participants, using a Bonferroni cutoff of 0.05/10.
Outcomes 1, 2 and 3 pass this threshold.

Use `fit$checkpoints` to inspect each decision and `fit$confirm_rows` to locate the observations used for testing.
Choose the design and seed before looking at the outcomes.
The seed fixes the 16 rollout draws at each step.

## Choosing a test

| Data | Test specification |
| --- | --- |
| Numeric outcomes, one row per participant | Use `adaplan(Y)` for one-sided Student t tests or `gaussian_test()` for known SDs. |
| Several studies measuring the same outcomes | Use `pch_test()` for partial conjunction hypotheses across independent studies. |
| Matched pairs | Supply paired differences to `matched_test()`. For continuous exposure gaps, see `dose_test()`. |
| A custom row score or symmetric kernel | Use `m_stat()` for row scores and `u_stat()` for kernels. A named list can include both. |

The [design guide](articles/designs.html) shows how to prepare the data and interpret the results.
The [paired study](articles/paired-study.html) works through five custom hypotheses in one family.

## Installation

Install the package from GitHub in R 4.1 or later.

```r
install.packages("remotes")
remotes::install_github("yugjerry/adaplan")
library(adaplan)
```

To include the compiled guides, add `build_vignettes = TRUE` to the second call.
Open them with `browseVignettes("adaplan")`.
