## Update

This is an update from 0.1.0 (the current CRAN version) to 0.3.0.
Versions 0.2.0 and 0.2.1 were development versions and were not released
on CRAN. The update refocuses the package on treatment patterns in health
data. It adds dp_from_episodes(), dp_initiation(), an eligibility (not at
risk) status, and per-period bounds in dp_audit(), and it fixes several
bugs in 0.1.0, including group results in dp_dri() and dp_equity() and
duplicated print methods. See NEWS.md.

## Test environments

* local Windows 11, R 4.6.0
* win-builder, R-devel (2026-11-17 r90926)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  Possibly misspelled words in DESCRIPTION: Kaplan, Strona, Wolfowitz,
  et, al.

  These are author names and "et al." in method references
  (Kaplan and Meier, 1958; Wald and Wolfowitz, 1940; Strona et al., 2014),
  each given with its DOI. They are spelled correctly.

## Reverse dependencies

DecisionDrift (same maintainer) lists decisionpaths in Suggests only and
does not call its functions.
