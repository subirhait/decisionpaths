# decisionpaths 0.4.0

## New features

* `dp_sensitivity()` is a tipping-point sensitivity analysis for unknown
  periods. One parameter, `delta`, sets the odds of treatment in an unknown
  period relative to a known period in the same wave and group; `delta = 0`
  and `delta = Inf` give the existing bounds, `delta = 1` treats unknown
  periods like known ones. It works for the share treated in a wave and the
  share ever treated, alone or as a contrast between groups or between two
  waves, and reports every value of `delta` at which a contrast changes
  sign (a contrast can cross zero more than once). For the share ever
  treated it also gives bounds under any dependence between a patient's
  unknown periods, since the main estimate assumes they are independent.
  Each tipping point has a status (`"crossing"`, `"no crossing in range"`,
  `"zero throughout range"`, or `"zero at delta = 1"`), so a contrast that
  is zero everywhere is not reported as many crossings. For the share ever
  treated, tipping points are labelled as coming from the independence
  estimate, and `dependence_tipping_delta` gives the first `delta` at which
  the dependence bounds include zero. Group-wave cells with unknown periods
  but no observed decision, where the baseline probability of 0.5 is an
  assumption, are listed in `$unanchored` and flagged when printed.
  It has print and plot methods.
* `dp_initiation(competing = )` takes competing events, such as deaths,
  and returns the Aalen-Johansen cumulative incidence of initiation with
  infinitesimal-jackknife intervals. Estimates and standard errors agree
  with `survival::survfit()` for multi-state data. Without `competing` the
  Kaplan-Meier results are unchanged.
* `dp_discontinuation()` estimates time to treatment discontinuation from
  the first treated period, with a `grace` number of untreated periods and
  three sensitivity scenarios for unknown periods (`"censor"`, `"stop"`,
  `"continue"`). The scenarios change the risk sets, so their curves are
  not bounds and need not be ordered.
* `dp_ipw()` estimates the share treated per wave with inverse-probability
  weights for whether a period is recorded, from a logistic model with
  user covariates and the derived variables `.wave` and `.prior_treated`,
  with unit-bootstrap intervals that refit the model. The output includes
  the bounds and diagnostics for the weights: the smallest fitted
  probability of being recorded, the largest weight, and any warnings from
  the model fit. It relies on every at-risk period having a real chance of
  being recorded (positivity) and on a correct observation model.
* `dp_from_episodes(grace = )` joins episodes separated by at most `grace`
  untreated days (a permissible gap).
* Two vignettes: "Getting started with decisionpaths" (the rhDNase trial)
  and "Incomplete follow-up" (simulated data with a known truth).

## Fixes

* A unit with no at-risk period now has `ever_status = "not_at_risk"`
  in `dp_describe()` and is left out of the shares ever treated in
  `dp_equity()`, as it already was in `dp_sensitivity()`. Before, it counted
  as "never" in `dp_equity()`, so the two functions could disagree at the
  sensitivity bounds. `dp_equity()` gains `n_eligible` (the denominator)
  and `n_not_at_risk`.
* `dp_discontinuation()` and `dp_initiation()` return `NA` where nothing
  is estimable, instead of carrying a value forward: a group with no
  starters no longer shows a persistence of 1, a group with no evaluable
  at-risk wave no longer shows a cumulative incidence of 0, and curves stop
  at the last period with anyone in the risk set. The print methods say
  when a group is not estimable.
* The group of a unit is now its first non-missing value in time order.
  Before, a missing value in the first row left the unit without a group.
  `dp_entropy()` uses the same rule. A group variable missing for every
  row gives a warning.
* `dp_from_episodes(partial_period = "unknown_if_ambiguous")` codes a last
  period cut short by a loss to follow-up as unknown when the unfollowed
  days could change its classification. The default, `"observed_days"`,
  keeps the earlier behaviour.
* `dp_ipw()` reports how many bootstrap replicates succeeded and failed
  (failed replicates were dropped silently before), the replicates behind
  each interval (`n_boot`), the effective sample size of the weights
  (`ess`), and the number of trimmed weights with the largest weight before
  trimming.
* Documentation: `dp_sensitivity()` now says that crossings are those
  detected on its search grid, and that `delta = 1` uses the
  continuity-corrected share. The wave-adjusted benchmark of `dp_dri()`
  says that its null draws are correlated Markov-chain draws, so its
  p-value is approximate, and no longer claims that identical simulated
  switch counts prove that no other arrangement exists. The audit printout
  is headed "Longitudinal Treatment Path Audit".

* `tests/testthat.R` now calls `test_check()`, so `R CMD check` runs the
  test suite. Earlier versions loaded the package without running the
  tests.
* `dp_sensitivity()`: a dependence bound that reaches zero and stays there
  is now found as a tipping point; earlier only a change of sign was
  searched for. A contrast that only approaches zero, without changing
  sign, is not reported as a crossing.
* `dp_ipw()` stops with a clear message when a term in `formula` is not
  finite for some rows (for example `log(x)` with `x <= 0`), instead of
  fitting on fewer rows and misaligning the weights.

# decisionpaths 0.3.0

The package is now aimed at treatment-pattern studies in health data:
initiation, persistence, and interruption of treatment in electronic
health records, claims, registries, cohorts, and trials.

## New features

* `dp_from_episodes()` turns start-stop treatment episodes and each
  patient's follow-up window into person-periods. Overlapping episodes are
  merged; a period is treated by a minimum number of days or a minimum
  share of followed days. `after_exit` (or a per-patient `exit_type`
  column) says whether periods after exit are missing (loss to follow-up,
  the default) or not at risk (death, planned end, ineligibility).
  Episodes with a missing start or stop stop the function by default;
  `missing_dates = "unknown"` instead marks the untreated periods such an
  episode could cover as unknown, so they are never coded as untreated.
* `dp_build(eligible = )` marks person-periods in which the patient was not
  at risk. These periods are left out of denominators, never make a patient
  "unknown", and appear as `.` in path strings.
* `dp_initiation()` estimates the cumulative incidence of treatment
  initiation (discrete-time Kaplan-Meier) with staggered entry and
  censoring at the first missing period, by group, with Greenwood
  intervals. `new_users = TRUE` drops patients treated in their first
  at-risk period. It has print and plot methods and is part of
  `dp_audit()`. It reports how many patients were left out because their
  first period is missing, how many were censored at a gap, and how many
  of those had later observed periods, since informative gaps can bias
  the estimate in either direction.
* `dp_describe()` gains `n_at_risk`; `dp_audit()` prevalence gains
  `n_not_at_risk` and per-period bounds `prev_lower` and `prev_upper` on
  the share treated among all at-risk patients, counting each missing
  patient as untreated or treated.

## Changes

* Title, Description, README, and documentation are rewritten for health
  data. survival is added to Suggests for the example and tests.

# decisionpaths 0.2.1 (development version, not released on CRAN)

A correctness release for incomplete panels.

## Bug fixes

* `dp_equity()` counted a unit with missing waves and no observed
  assignment as never assigned. Units are now classified as assigned,
  never assigned (all scheduled waves observed, all 0), or unknown, and
  `dp_equity()` reports the counts, the denominator, and lower and upper
  bounds on the share ever assigned (`prop_ever_lower`,
  `prop_ever_upper`), plus the share among units with known status
  (`prop_ever_known`). This replaces `prop_ever`.
* Paths are now aligned to a common schedule of waves, with `NA` marking a
  missing wave. Previously a unit seen at waves 1 and 2 and a unit seen at
  waves 1 and 4 both had path `0-1`, and a panel with the same number of
  rows per unit was reported as balanced even when units were seen at
  different times. `balanced` now means every unit has a row at every
  scheduled wave; `complete` and `n_missing` are new.
* `dp_build()` accepted character `"0"`/`"1"` decisions but later
  functions treated them as text (for example, prevalence became `NA`).
  Decisions given as numeric, logical, or character/factor 0/1 are now
  converted to integer once in `dp_build()`.
* `dp_audit()` skipped equity diagnostics unless `group` was passed again,
  even when it was set in `dp_build()`. It now defaults to the stored
  group.
* Onsets for `Date` time columns were returned as numbers; they now keep
  the `Date` class, and SMDs for onset are in days.

## New features

* `dp_build(schedule = )` sets the audit window explicitly. Observed times
  outside the schedule are an error, and `dp_build()` reports how many
  unit-waves are missing.
* `gaps = c("skip", "break")` in `dp_describe()`, `dp_dri()`,
  `dp_equity()`, and `dp_audit()`. `"skip"` (the default, as before)
  treats observed decisions as consecutive; `"break"` counts only
  transitions between adjacent scheduled waves that are both observed, so
  `1-NA-1` is two runs of length 1 rather than one run of length 2.
* `dp_describe()` gains `n_observed`, `n_missing`, and `ever_status`.
* `dp_dri(wave_benchmark = TRUE)` adds a second benchmark for persistence.
  The existing index compares each unit with a random reordering of its
  own assignments; the new one also holds fixed the number assigned at
  each wave, drawing matrices with the same unit and wave totals by
  curveball trades (Strona et al., 2014). This is the conditional null of
  a logistic model with unit and wave effects and no serial dependence. It
  separates persistence within units from a common rollout and reports
  when the totals leave no room to tell them apart (for example, everyone
  on the same rollout, or a pure staggered adoption).
* `dp_audit()` prevalence now lists every scheduled wave with counts of
  observed and missing units.

# decisionpaths 0.2.0 (development version, not released on CRAN)

## Bug fixes

* `dp_equity()` failed whenever the group variable was not literally named
  `group`, so `dp_audit()` silently skipped equity diagnostics. Fixed.
* `dp_dri()` never returned by-group results unless the group variable was
  named `group`. Fixed.
* Duplicate print and summary methods in two source files overrode the
  intended ones; `print()` on a `decision_path` object showed empty counts.
  The duplicates are removed and `print.decision_path()` is rewritten.
* `plot()` on `dp_equity` and `dp_audit` objects referred to components that
  did not exist. Both now work.
* Three test files contained copies of function code instead of tests,
  which masked the package functions during testing. Replaced with real
  tests.

## Changes

* `dp_dri()` now also reports a chance-corrected persistence index: one
  minus observed switches over the switches expected if each unit's own
  assignments were in random order (Wald and Wolfowitz, 1940). The DRI is
  now documented as a descriptive temporal-stability index rather than a
  psychometric reliability coefficient, and the Cronbach (1951) reference
  is removed.
* `dp_dri()` and `dp_audit()` gain `ci`, `R`, and `conf` for
  cluster-bootstrap (resampling units) percentile intervals.
* `dp_entropy()` now reports the Miller-Madow bias-corrected entropy and
  documents `normalized_entropy` as an evenness index.
* `dp_equity()` now returns a `dp_equity` object with a group summary
  (including share ever assigned, DRI, and persistence) and a table of
  standardized mean differences against a reference group (`ref`).
  This replaces the plain tibble returned in 0.1.0.
* `dp_audit()` adds decision prevalence over time as its first step.
* `dp_build()` now rejects duplicated id-time rows and missing ids or times.
* `dp_describe()` and `dp_dri()` are much faster on large panels.
* The package no longer imports dplyr or magrittr.
* The Description no longer mentions infrastructure-type classification,
  which the package does not implement.

# decisionpaths 0.1.0

* Initial CRAN release.
