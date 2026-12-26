# cutoffbias

An R package that corrects pooled sensitivity and specificity when the studies selected their cutoff in their own data. It needs only the published 2 by 2 tables, the scale of the score, the selection rule and the list of studies that selected their cutoff.

A study that takes the cutoff with the best accuracy in its own data reports results that are too good on average. A meta-analysis inherits this error, and adding more studies does not remove it. The package simulates the expected error for each study size and selection rule, and subtracts it at the pooled accuracy.

## Installation

```r
install.packages("remotes")
remotes::install_github("qili3613/cutoffbias")
```

The package needs R 4.1 or later and uses only packages that come with R. To install the guide as well, which needs `knitr`, `rmarkdown` and Pandoc, use

```r
remotes::install_github("qili3613/cutoffbias", build_vignettes = TRUE, dependencies = TRUE)
```

The source of the guide can be read in [vignettes/cutoffbias.Rmd](vignettes/cutoffbias.Rmd).

## Who it is for

The package is for people who carry out or review meta-analyses of diagnostic tests and find that some studies chose their cutoff from their own data, with only one 2 by 2 table published for each study.

Other R packages answer different questions. [mada](https://CRAN.R-project.org/package=mada) and [meta4diag](https://CRAN.R-project.org/package=meta4diag) fit bivariate models to one table for each study and take the reported tables as they are. [diagmeta](https://CRAN.R-project.org/package=diagmeta) models studies that report several cutoffs, and is the better choice when the studies report them. None of the three describes a correction for a single cutoff that was selected in the study data. The estimates of this package are averages with equal weights and do not replace a bivariate model for the spread between studies.

## Example

```r
library(cutoffbias)

fit <- correct_cutoff(tp, fp, fn, tn, selected,
  rule = "youden", scale = continuous_scale(),
  study = study, data = crp, seed = 8300, cores = 4
)
fit
```

```text
Pooled accuracy of 17 studies, 8 with a cutoff selected in the study data
Selection rule youden (8)
Continuous score

                                        Sensitivity         Specificity
Corrected, model-based interval 59.6 (54.0 to 65.1) 66.4 (62.1 to 70.7)
Corrected, t interval           59.6 (47.6 to 71.5) 66.4 (55.7 to 77.0)
Uncorrected                     62.7 (51.0 to 74.4) 69.2 (58.9 to 79.5)

Values are percentages with approximate 95% intervals.
```

```r
check_rule(fit, seed = 8350)
plot(fit)
```

## Functions

| Function | Purpose |
|---|---|
| `correct_cutoff()` | Corrected estimates with intervals, and the correction of each study |
| `check_rule()` | Whether each table can come from the stated rule, and the simulated share of studies with a Youden index at or below the reported one |
| `expected_optimism()` | Large sample formula for the size of the error under the Youden rule |
| `discrete_scale()`, `continuous_scale()` | Describe the score of the test |

The vignette `vignette("cutoffbias")` gives a worked example and the limits of the method.

## What the result means

The target is the average accuracy, in new patients, at the cutoffs that the studies used. It is not the accuracy at one best cutoff. The scale, the rule and the list of studies that selected their cutoff must come from the reviewer. Repeat the analysis under each plausible choice where they are uncertain.

The intervals are approximate and can be far too narrow with few people or an accuracy near 0 or 100%. The help page `?correct_cutoff` lists what they assume.

## Tests

The tests compare the package with stored values from the code of the article, for the three rules and both kinds of score. The stored values were made by `data-raw/reference.R` with the code of the article at commit `3a05e25`, in a folder next to this one. Set the environment variables `NOT_CRAN=true` and `CUTOFFBIAS_SLOW=yes` to also rerun the published example.

## Help and contributions

Questions, bug reports and ideas are welcome at https://github.com/qili3613/cutoffbias/issues. [CONTRIBUTING.md](CONTRIBUTING.md) says how to report a problem or suggest a change.

## Citation

See `citation("cutoffbias")`. The code and results of the article are at https://doi.org/10.5281/zenodo.25652442.

## Licence

MIT
