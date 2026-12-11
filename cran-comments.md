## Update

This is an update from 0.3.0 to 0.4.0. It follows 0.3.0 (published
2026-12-04) closely because 0.3.0 had no vignette. This version adds two
vignettes and four new tools for incomplete follow-up: a tipping-point
sensitivity analysis (dp_sensitivity()), competing events in
dp_initiation(), time to discontinuation (dp_discontinuation()), and
inverse-probability weights for missing periods (dp_ipw()). It also fixes
some edge cases: units with no at-risk period are now left out of shares,
and curves are NA where nothing is estimable instead of carrying a value
forward. Results for data without these edge cases are unchanged. See
NEWS.md.

## Test environments

* local Windows 11, R 4.6.0
* Ubuntu 24.04, R 4.3.3
* win-builder, R-devel

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Days since last update: 6

  This update follows 0.3.0 closely for the reason given above.

## Reverse dependencies

DecisionDrift (same maintainer) lists decisionpaths in Suggests only and
does not call its functions.
