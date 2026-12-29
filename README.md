# AdaPlan for R

How should we balance **exploration and confirmation** when testing many hypotheses?
A larger pilot sample can help identify promising hypotheses, but it leaves fewer observations to test them.

AdaPlan expands the pilot one block at a time, tracking the optimal split fraction without assuming a parametric distribution for the effects.
It tests the selected hypotheses on the remaining observations, using a Bonferroni correction to control the family-wise error rate.
Under suitable separation conditions on population effects, AdaPlan nearly matches the power of the best fixed split.

Explore the guides to [study designs](vignettes/designs.Rmd) and [custom tests](vignettes/paired-study.Rmd), or run `help(package = "adaplan")` for the functions and arguments.

## When to stop

At step $k$, AdaPlan compares two predictions for the number of discoveries.

- $\widehat{D}_k$ if we **stop now** and test the selected hypotheses on the remaining data.
- $\widehat{C}_k$ if we **continue** and choose the best time to stop later.

AdaPlan stops at the first eligible step where

```math
\widehat{D}_k \geq \widehat{C}_k.
```

In practice, AdaPlan approximates $\widehat{C}_k$ by taking the larger of the look-ahead estimate $\widehat{L}_k$ and the one-step rollout estimate $\widehat{L}_k^{(\mathrm{roll})}$.

## Installation

Install the package from GitHub in R 4.1 or later.

```r
install.packages("remotes")
remotes::install_github("yugjerry/adaplan")
```

## Testing 20 means

Which of 20 outcomes have positive population means?
We simulate 200 participants, each with 20 Gaussian measurements of known unit variance.
Only the first three means are positive.

```r
library(adaplan)

set.seed(7)
Y <- matrix(rnorm(200 * 20), nrow = 200)
Y[, 1:3]  <- Y[, 1:3]  + 0.30
Y[, 4:20] <- Y[, 4:20] - 0.20

fit <- adaplan(Y, gaussian_test(), alpha = 0.05, seed = 42)
fit$pilot
which(fit$results$rejected)
```

The first 20 participants form the warm-up pilot.
AdaPlan stops at 24 participants and selects ten outcomes.
The tests on the remaining 176 participants identify outcomes 1, 2 and 3.

![The pilot stops at 24 rows, leaving 176 for confirmation.](man/figures/README-split.png)

Use `fit$checkpoints` to see why the pilot stopped and `fit$results` for estimates and adjusted p-values.

## Citation and license

Yu Gui, Michal Engelman, Pamela Herd, Kamil Sicinski, Dylan Small and Zhimei Ren (2026). [*Adaptive sample splitting for large-scale testing of composite hypotheses*](https://arxiv.org/abs/2612.44988).

The code for the paper’s simulations is in the [adaptive-sample-splitting](https://github.com/yugjerry/adaptive-sample-splitting) repository.
Run `citation("adaplan")` for BibTeX. The package is available under the [MIT license](LICENSE.md).
