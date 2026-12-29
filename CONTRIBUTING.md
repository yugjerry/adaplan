# Contributing to adaplan

To report a problem, include a small example using synthetic data, the result you expected and the result you observed.
Include the seed, test definitions, pilot schedule and output of `sessionInfo()`.
Remove private data and local paths.

## Developing the package

Install the dependencies in R.

```r
install.packages(c("nnls", "withr", "knitr", "rmarkdown"))
```

The R functions live in `R/` and the help pages in `man/`.
When changing the public interface, update the corresponding help pages and `NAMESPACE`.
Keep the examples in `inst/examples/` consistent with the guides in `vignettes/`.

Add a small, reproducible test in `tests/` for each change in behavior.
For changes to pilot planning, verify that replacing the unrevealed observations leaves the split and selected hypotheses unchanged.

## Building locally

Run these commands from the package root with Pandoc and LaTeX available.

```sh
R CMD build .
version="$(Rscript --vanilla -e 'cat(read.dcf("DESCRIPTION")[1, "Version"])')"
R CMD check "adaplan_${version}.tar.gz"
```

To preview the documentation, run `pkgdown::build_site()` in R with pkgdown installed.
