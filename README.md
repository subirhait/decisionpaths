<!-- README.md is generated from README.Rmd. Please edit that file -->

# decisionpaths

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/decisionpaths)](https://CRAN.R-project.org/package=decisionpaths)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

## Overview

`decisionpaths` audits treatment patterns in longitudinal health data:
who receives a treatment, when they start, how persistently they stay on
it, and how these patterns differ across patient groups. It works with
person-period data from electronic health records, claims, registries,
cohorts, and trials, and it is built for incomplete follow-up.

Every person-period is **observed**, **missing**, or **not at risk**:

| Status | Example | Path token |
|---|---|---|
| Observed | treatment known for that period | `0` or `1` |
| Missing | at risk, but the record is absent (loss to follow-up) | `NA` |
| Not at risk | before entry, after death, ineligible | `.` |

A patient with missing periods and no observed treatment is **unknown**,
not untreated, so the share ever treated is reported with bounds. The
same holds period by period: `dp_audit()` reports the share treated among
patients with a record and bounds on the share among all patients at
risk.

| Function | What it does |
|---|---|
| `dp_from_episodes()` | Turn start–stop treatment episodes and follow-up windows into person-periods, with optional grace periods; episodes with a missing date stop the function or make the periods they could cover unknown |
| `dp_build()` | Place person-period data on a common schedule with observed / missing / not-at-risk status |
| `dp_describe()` | Per-patient descriptors: share of periods treated, switching, onset, longest run, ever-treated status |
| `dp_initiation()` | Cumulative incidence of treatment initiation with staggered entry and censoring (Kaplan-Meier), or with competing events such as death (Aalen-Johansen) |
| `dp_discontinuation()` | Time to discontinuation from the first treated period, with a grace period and three ways to treat unknown periods |
| `dp_sensitivity()` | Tipping-point sensitivity analysis between the bounds: how different unknown periods must be to change a conclusion |
| `dp_ipw()` | Share treated per period with inverse-probability weights for whether a period is recorded |
| `dp_dri()` | Switching, persistence against two benchmarks, cluster-bootstrap intervals |
| `dp_entropy()` | Shannon entropy of treatment paths, with Miller–Madow correction |
| `dp_equity()` | Group counts, bounds on the share ever treated, standardized mean differences |
| `dp_audit()` | The descriptive tools in one call (descriptors, initiation, persistence, entropy, group comparison), plus the share treated in each period with bounds over all at-risk patients. `dp_discontinuation()`, `dp_sensitivity()`, and `dp_ipw()` are called separately |

### Persistence and its two benchmarks

A patient treated in every period never switches, so a low switching rate
can mean high exposure rather than continuity. The **persistence index**
compares observed switches with those expected if each patient's treated
periods were in random order (the runs count of Wald and Wolfowitz, 1940).
With `wave_benchmark = TRUE`, `dp_dri()` also holds fixed the number of
patients treated in each period. This is the exact conditional null of a
logistic model with patient and period effects, so it separates carry-over
from stable patient differences and common time trends. When everyone
follows the same rollout, or each patient switches once and stays treated,
the totals leave no room to test, and the package says so.

## Installation

```r
install.packages("decisionpaths")

# development version
# install.packages("remotes")
remotes::install_github("subirhait/decisionpaths")
```

## Example: IV antibiotics in a cystic fibrosis trial

The `rhDNase` data in the survival package record courses of intravenous
antibiotics (start and stop day) for 647 patients randomized to rhDNase or
placebo and followed for about 24 weeks.

```r
library(decisionpaths)
library(survival)

d  <- rhDNase
fu <- d[!duplicated(d$id), c("id", "trt", "entry.dt", "end.dt")]
fu$entry <- 0
fu$exit  <- as.numeric(fu$end.dt - fu$entry.dt)
fu$arm   <- factor(ifelse(fu$trt == 1, "rhDNase", "Placebo"))
ep <- d[!is.na(d$ivstart), c("id", "ivstart", "ivstop")]

pp <- dp_from_episodes(ep, fu[, c("id", "arm", "entry", "exit")],
                       id = "id", start = "ivstart", stop = "ivstop",
                       entry = "entry", exit = "exit",
                       period = 14, n_periods = 12)
dp <- dp_build(pp, id, period, treated, group = arm, eligible = eligible)

dp_equity(dp, ref = "Placebo")$summary   # treated / never / unknown, bounds
dp_initiation(dp)                        # 43.4% placebo vs 33.1% rhDNase by week 24
dp_dri(dp, wave_benchmark = TRUE)        # persistence 0.39, beyond the period trend
```

## References

- Kaplan, E. L., & Meier, P. (1958). Nonparametric estimation from
  incomplete observations. *Journal of the American Statistical
  Association*, 53(282), 457–481. <https://doi.org/10.1080/01621459.1958.10501452>
- Shannon, C. E. (1948). A mathematical theory of communication.
  *Bell System Technical Journal*, 27(3), 379–423.
  <https://doi.org/10.1002/j.1538-7305.1948.tb01338.x>
- Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz, J.
  (2014). A fast and unbiased procedure to randomize ecological binary
  matrices with fixed row and column totals. *Nature Communications*, 5,
  4114. <https://doi.org/10.1038/ncomms5114>
- Wald, A., & Wolfowitz, J. (1940). On a test whether two samples are from
  the same population. *The Annals of Mathematical Statistics*, 11(2),
  147–162. <https://doi.org/10.1214/aoms/1177731909>

## Author

Subir Hait, Michigan State University (<haitsubi@msu.edu>),
ORCID [0009-0004-9871-9677](https://orcid.org/0009-0004-9871-9677)
