# Tests for features added in 0.4.0

# Simulated cohort with staggered entry, missing waves, and two groups.
.sim_cohort <- function(n = 300, Tn = 8, seed = 1) {
  set.seed(seed)
  id    <- rep(seq_len(n), each = Tn)
  wk    <- rep(seq_len(Tn), n)
  grp   <- rep(sample(c("a", "b"), n, TRUE), each = Tn)
  dec   <- stats::rbinom(n * Tn, 1, ifelse(grp == "a", 0.08, 0.14))
  entry <- rep(sample(1:3, n, TRUE), each = Tn)
  dec[stats::runif(n * Tn) < 0.05] <- NA
  data.frame(id = id, wk = wk, dec = dec, grp = grp, el = wk >= entry)
}

# ---- competing events in dp_initiation() -----------------------------------

test_that("competing events: Aalen-Johansen matches survival::survfit", {
  skip_if_not_installed("survival")
  d  <- .sim_cohort()
  set.seed(2)
  dd <- data.frame(id = sample(unique(d$id), 50), wk = sample(2:8, 50, TRUE))
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  aj <- dp_initiation(dp, competing = dd)
  expect_true(attr(aj, "competing"))
  expect_true(all(c("n_competing", "cum_competing") %in% names(aj)))

  # rebuild each unit's follow-up as survival data
  gr <- decisionpaths:::.dp_grid(dp)
  cw <- decisionpaths:::.dp_competing_waves(dp, dd, gr)
  M <- gr$M; E <- gr$eligible; Tn <- ncol(M)
  rows <- list()
  for (i in seq_len(nrow(M))) {
    at <- which(E[i, ]); ci <- cw[i]; e0 <- at[1]
    if (!is.na(ci) && ci < e0) next
    if (is.na(M[i, e0]) && !(!is.na(ci) && ci == e0)) next
    st <- 0; last <- e0 - 1; out <- NA
    for (j in e0:Tn) {
      if (!is.na(ci) && j == ci) {
        st <- if (E[i, j] && !is.na(M[i, j]) && M[i, j] == 1) 1 else 2
        out <- j; break
      }
      if (!E[i, j] || is.na(M[i, j])) break
      if (M[i, j] == 1) { st <- 1; out <- j; break }
      last <- j
    }
    if (is.na(out)) out <- last
    if (out < e0) next
    rows[[length(rows) + 1]] <- data.frame(id = i, t0 = e0 - 1, t1 = out, st = st)
  }
  sd <- do.call(rbind, rows)
  sd$st <- factor(sd$st, 0:2, c("cens", "init", "death"))
  f  <- survival::survfit(survival::Surv(t0, t1, st) ~ 1, data = sd, id = id)
  ss <- summary(f, times = seq_len(Tn), extend = TRUE)
  k  <- which(f$states == "init")
  expect_equal(aj$cum_inc, unname(ss$pstate[, k]), tolerance = 1e-10)
  # infinitesimal-jackknife standard error, recovered from the interval
  z <- stats::qnorm(0.975); S <- 1 - aj$cum_inc
  se <- -log(log(1 - aj$lower) / log(S)) / z * S * abs(log(S))
  ok <- is.finite(se)
  expect_equal(se[ok], unname(ss$std.err[ok, k]), tolerance = 1e-5)
})

test_that("without competing events the Kaplan-Meier result is unchanged", {
  d  <- .sim_cohort(seed = 3)
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  km <- dp_initiation(dp)
  aj <- dp_initiation(dp, competing = data.frame(id = integer(0), wk = integer(0)))
  expect_equal(km$cum_inc, aj$cum_inc)
  expect_true(all(aj$cum_competing == 0))
})

test_that("competing events lower the cumulative incidence of initiation", {
  d  <- .sim_cohort(seed = 4)
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  dd <- data.frame(id = unique(d$id)[1:80], wk = 3)
  km <- dp_initiation(dp)
  aj <- dp_initiation(dp, competing = dd)
  expect_true(all(aj$cum_inc <= km$cum_inc + 1e-12))
  expect_true(all(aj$cum_inc + aj$cum_competing <= 1 + 1e-12))
})

test_that("competing input is validated", {
  d  <- .sim_cohort(n = 20)
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  expect_error(dp_initiation(dp, competing = data.frame(id = 1)), "must have columns")
  expect_error(dp_initiation(dp, competing = data.frame(id = 1, wk = 99)), "not scheduled")
  expect_error(dp_initiation(dp, competing = data.frame(id = c(1, 1), wk = 2:3)), "one row per unit")
  expect_error(dp_initiation(dp, competing = data.frame(id = 999, wk = 2)), "not in")
})

# ---- dp_sensitivity() ------------------------------------------------------

test_that("delta 0 and Inf reproduce the bounds of dp_audit and dp_equity", {
  d   <- .sim_cohort(seed = 5)
  d$dec[d$wk %in% 6:8 & d$id %% 3 == 0] <- NA
  dp0 <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  au  <- dp_audit(dp0)$prevalence
  g   <- as.data.frame(dp_sensitivity(dp0, delta = c(0, Inf))$grid)
  expect_equal(g$estimate[g$delta == 0], au$prev_lower)
  expect_equal(g$estimate[is.infinite(g$delta)], au$prev_upper)

  dp <- suppressMessages(dp_build(d, id, wk, dec, group = grp, eligible = el))
  eq <- dp_equity(dp)$summary
  ev <- as.data.frame(dp_sensitivity(dp, measure = "ever", delta = c(0, Inf))$grid)
  expect_equal(ev$estimate[ev$delta == 0], eq$prop_ever_lower)
  expect_equal(ev$estimate[is.infinite(ev$delta)], eq$prop_ever_upper)
})

test_that("delta = 1 imputes the corrected observed share", {
  dat <- data.frame(id = 1:4, t = 1, y = c(1, 0, 0, NA))
  dp  <- suppressMessages(dp_build(dat, id, t, y))
  g   <- dp_sensitivity(dp, delta = 1)$grid
  expect_equal(g$estimate, (1 + (1.5 / 4)) / 4)
})

test_that("estimates rise with delta and tipping points cross zero", {
  d  <- .sim_cohort(seed = 6)
  d$dec[d$wk >= 6 & d$id %% 2 == 0] <- NA
  dp <- suppressMessages(dp_build(d, id, wk, dec, group = grp, eligible = el))
  s  <- dp_sensitivity(dp, contrast = "time")
  tp <- s$tipping
  expect_equal(nrow(tp), 4L)
  sens_fun <- function(d1, d0) {
    g <- dp_sensitivity(dp, contrast = "time", delta = sort(unique(c(d1, d0))))$grid
    g$estimate[abs(g$delta_1 - d1) < 1e-9 & abs(g$delta_0 - d0) < 1e-9]
  }
  r <- tp$tipping_delta[tp$path == "first varied, reference at 1"]
  if (!is.na(r)) expect_equal(sens_fun(r, 1), 0, tolerance = 1e-6)
  one <- dp_sensitivity(dp, measure = "ever", delta = c(0.5, 1, 2))$grid
  for (gg in c("a", "b")) {
    v <- one$estimate[one$grp == gg]
    expect_true(all(diff(v) > 0))
  }
})

test_that("every crossing is found, not only a sign change between the ends", {
  # one wave; A: 0 treated, 1 untreated, 1 unknown; B: 1 treated, 7 untreated, 7 unknown
  d  <- data.frame(id = 1:17, t = 1, g = c(rep("A", 2), rep("B", 15)),
                   y = c(0, NA, 1, rep(0, 7), rep(NA, 7)))
  dp <- suppressMessages(dp_build(d, id, t, y, group = g))
  tp <- dp_sensitivity(dp, contrast = "group", ref = "A")$tipping
  eq <- tp[tp$path == "both deltas equal", ]
  expect_equal(eq$n_crossings[1], 2L)
  expect_equal(eq$tipping_delta, c(2, 15), tolerance = 1e-6)
})

test_that("identical groups give 'zero throughout', not hundreds of crossings", {
  d  <- data.frame(id = 1:8, t = 1, g = rep(c("A", "B"), each = 4),
                   y = c(1, 0, NA, 0,   1, 0, NA, 0))
  dp <- suppressMessages(dp_build(d, id, t, y, group = g))
  for (m in c("prevalence", "ever")) {
    tp <- dp_sensitivity(dp, measure = m, contrast = "group", ref = "A")$tipping
    expect_equal(tp$status[tp$path == "both deltas equal"], "zero throughout range")
    expect_equal(tp$status[tp$path == "opposite directions"], "zero at delta = 1")
    # varying one side moves the contrast off zero exactly at delta = 1
    one <- tp[tp$path == "first varied, reference at 1", ]
    expect_equal(one$n_crossings, 1L)
    expect_equal(one$tipping_delta, 1, tolerance = 1e-6)
    expect_true(max(tp$n_crossings) <= 1L)
  }
  tp <- dp_sensitivity(dp, measure = "ever", contrast = "group", ref = "A")$tipping
  expect_true(all(tp$basis == "independence estimate"))
  expect_true(all(tp$dependence_interval_has_zero_at_1))
  expect_true(all(tp$dependence_tipping_delta == 1))
})

test_that("dependence bounds reach zero no later than the independence estimate", {
  d  <- .sim_cohort(seed = 9)
  d$dec[d$wk >= 5 & d$id %% 2 == 0] <- NA
  dp <- suppressMessages(dp_build(d, id, wk, dec, group = grp, eligible = el))
  tp <- dp_sensitivity(dp, measure = "ever", contrast = "group", ref = "a")$tipping
  r  <- tp[tp$path == "opposite directions", ]
  if (!is.na(r$tipping_delta[1]) && !is.na(r$dependence_tipping_delta[1])) {
    expect_lte(r$dependence_tipping_delta[1], r$tipping_delta[1] + 1e-6)
  }
  expect_true(all(is.na(tp$dependence_tipping_delta) | tp$dependence_tipping_delta > 0))
})

test_that("cells with no observed decision are flagged as unanchored", {
  d  <- data.frame(id = rep(1:4, each = 2), t = rep(1:2, 4),
                   g = rep(c("A", "B"), each = 4),
                   y = c(1, NA, 0, NA,   1, 0, 0, 1))
  dp <- suppressMessages(dp_build(d, id, t, y, group = g))
  s  <- dp_sensitivity(dp, delta = 1)
  ua <- s$unanchored
  expect_equal(nrow(ua), 1L)
  expect_equal(ua$g, "A"); expect_equal(ua$time, 2); expect_equal(ua$n_unknown, 2)
  expect_message(print(s), "no observed decision")
  s2 <- dp_sensitivity(suppressMessages(dp_build(d[d$g == "B", ], id, t, y)), delta = 1)
  expect_equal(nrow(s2$unanchored), 0L)
})

test_that("dependence bounds for ever treated match the Frechet bounds", {
  d  <- data.frame(id = rep(1:4, each = 2), t = rep(1:2, 4),
                   y = c(NA, NA, 1, 0, 0, 0, 0, 1))
  dp <- suppressMessages(dp_build(d, id, t, y))
  g  <- dp_sensitivity(dp, measure = "ever", delta = 1)$grid
  p  <- 1.5 / 4                       # corrected observed share in each wave
  expect_equal(g$estimate, (1 - (1 - p)^2 + 2) / 4)
  expect_equal(g$lower_dependence, (p + 2) / 4)
  expect_equal(g$upper_dependence, (min(1, 2 * p) + 2) / 4)
  expect_true(g$lower_dependence <= g$estimate && g$estimate <= g$upper_dependence)
  gc <- dp_sensitivity(dp, measure = "ever", contrast = "none", delta = c(0, Inf))$grid
  expect_equal(gc$lower_dependence, gc$estimate)
  expect_equal(gc$upper_dependence, gc$estimate)
})

test_that("dp_sensitivity validates its input", {
  d  <- .sim_cohort(n = 30)
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  expect_error(dp_sensitivity(dp, contrast = "group"), "needs a group")
  expect_error(dp_sensitivity(dp, measure = "ever", contrast = "time"), "prevalence")
  expect_error(dp_sensitivity(dp, delta = -1), "non-negative")
  expect_error(dp_sensitivity(dp, contrast = "time", from = 2, to = 2), "differ")
})

# ---- dp_discontinuation() and grace periods ---------------------------------

.disc_dat <- function() {
  data.frame(id = rep(1:5, each = 6), wk = rep(1:6, 5),
             rx = c(1, 1, 0, 0, 0, 0,   0, 1, 1, 1, 1, 1,   1, 0, 1, 1, 0, 0,
                    1, 1, NA, NA, 1, 1,  0, 0, 1, 1, 1, 0))
}

test_that("discontinuation matches a hand calculation", {
  dp <- suppressMessages(dp_build(.disc_dat(), id, wk, rx))
  r  <- dp_discontinuation(dp)
  expect_equal(r$n_risk[1:4], c(5, 3, 2, 1))
  expect_equal(r$n_event[1:4], c(1, 1, 1, 0))
  expect_equal(r$on_treatment[1:3], c(0.8, 0.8 * 2 / 3, 0.8 * 2 / 3 * 1 / 2))
  expect_equal(attr(r, "n_censored_unknown"), 1L)
  g1 <- dp_discontinuation(dp, grace = 1)
  expect_equal(sum(g1$n_event), 2)
})

test_that("the unknown-period scenarios are not bounds", {
  # the scenarios change the risk sets, so "censor" can lie outside the
  # other two at a time where every curve is estimable
  d  <- data.frame(id = rep(1:3, each = 4), t = rep(1:4, 3),
                   y = c(1, 1, 1, 1,   NA, 1, 1, 0,   1, 1, NA, 0))
  dp <- suppressMessages(dp_build(d, id, t, y))
  st <- dp_discontinuation(dp, unknown = "stop")$on_treatment
  ce <- dp_discontinuation(dp, unknown = "censor")$on_treatment
  co <- dp_discontinuation(dp, unknown = "continue")$on_treatment
  expect_equal(st, c(1, 1 / 3, 1 / 3))
  expect_equal(ce, c(1, 1 / 2, 1 / 2))
  expect_equal(co, c(1, 2 / 3, 1 / 3))
  expect_true(ce[3] > max(st[3], co[3]))
  # where no unit is followed, the curve is NA, not carried forward
  d2 <- data.frame(id = rep(1:2, each = 3), t = rep(1:3, 2),
                   y = c(1, NA, 0,   1, 1, NA))
  ce2 <- dp_discontinuation(suppressMessages(dp_build(d2, id, t, y)),
                            unknown = "censor")$on_treatment
  expect_equal(ce2, c(1, NA))
})

test_that("discontinuation agrees with survival::survfit", {
  skip_if_not_installed("survival")
  d  <- .sim_cohort(seed = 8)
  d$dec <- ifelse(is.na(d$dec), NA, stats::rbinom(nrow(d), 1, 0.6))
  dp <- suppressMessages(dp_build(d, id, wk, dec, eligible = el))
  r  <- dp_discontinuation(dp)
  # rebuild time and status per unit with the same rules (grace = 0)
  gr <- decisionpaths:::.dp_grid(dp); M <- gr$M; E <- gr$eligible; Tn <- ncol(M)
  tt <- st <- c()
  for (i in seq_len(nrow(M))) {
    at <- which(E[i, ]); tr <- at[!is.na(M[i, at]) & M[i, at] == 1]
    if (!length(tr)) next
    s <- tr[1]; last <- s; ev <- 0
    if (s < Tn) for (j in (s + 1):Tn) {
      if (!E[i, j] || is.na(M[i, j])) break
      if (M[i, j] == 0) { ev <- 1; last <- j; break }
      last <- j
    }
    tt <- c(tt, if (ev == 1) last - s else last - s); st <- c(st, ev)
  }
  f  <- survival::survfit(survival::Surv(tt, st) ~ 1)
  ss <- summary(f, times = seq_len(Tn - 1), extend = TRUE)
  ok <- r$n_risk > 0
  expect_equal(r$on_treatment[ok], ss$surv[ok], tolerance = 1e-10)
  # beyond the last follow-up survfit carries the value forward; we do not
  expect_true(all(is.na(r$on_treatment[!ok])))
})

test_that("grace in dp_from_episodes joins episodes across short gaps", {
  fu <- data.frame(pid = 1, entry = 0, exit = 27)
  ep <- data.frame(pid = 1, from = c(0, 12), to = c(8, 20))
  a  <- dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
                         entry = "entry", exit = "exit", period = 7)
  b  <- dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
                         entry = "entry", exit = "exit", period = 7, grace = 3)
  expect_equal(sum(a$days_treated), 9 + 9)
  expect_equal(sum(b$days_treated), 21)
  expect_error(dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
                                entry = "entry", exit = "exit", grace = -1), "grace")
})

# ---- dp_ipw() ---------------------------------------------------------------

.ipw_sim <- function(seed, n = 400, Tn = 4) {
  set.seed(seed)
  sev <- stats::rbinom(n, 1, 0.5)
  d <- data.frame(id = rep(seq_len(n), each = Tn), wave = rep(seq_len(Tn), n))
  s <- rep(sev, each = Tn)
  d$rx <- stats::rbinom(nrow(d), 1, stats::plogis(-1.5 + 1.6 * s))
  truth <- as.numeric(tapply(d$rx, d$wave, mean))
  d$rx[stats::runif(nrow(d)) < stats::plogis(-2 + 2.2 * s)] <- NA
  list(d = d, cov = data.frame(id = seq_len(n), severe = sev), truth = truth)
}

test_that("weights remove bias when observation depends on a covariate", {
  err <- t(vapply(1:20, function(s) {
    z  <- .ipw_sim(s)
    dp <- suppressMessages(dp_build(z$d, id, wave, rx))
    r  <- dp_ipw(dp, ~ severe, covariates = z$cov, B = 0)
    c(mean(r$observed_share - z$truth), mean(r$ipw_share - z$truth))
  }, numeric(2)))
  expect_lt(abs(mean(err[, 2])), 0.01)
  expect_gt(abs(mean(err[, 1])), 0.03)
})

test_that("dp_ipw reports positivity and fit diagnostics", {
  z  <- .ipw_sim(4, n = 200)
  dp <- suppressMessages(dp_build(z$d, id, wave, rx))
  r  <- dp_ipw(dp, ~ severe, covariates = z$cov, B = 0)
  dg <- attr(r, "diagnostics")
  expect_true(all(c("min_prob_observed", "n_prob_below_0.05", "weights",
                    "converged", "warnings") %in% names(dg)))
  expect_true(dg$min_prob_observed > 0 && dg$min_prob_observed <= 1)
  expect_equal(unname(dg$weights[5]), attr(r, "max_weight"))
  # near-violation of positivity: almost never recorded when severe
  z$d$rx[rep(z$cov$severe, each = 4) == 1 & z$d$wave != 1] <- NA
  dp2 <- suppressMessages(dp_build(z$d, id, wave, rx))
  r2  <- dp_ipw(dp2, ~ severe * .wave, covariates = z$cov, B = 0)
  expect_gt(attr(r2, "diagnostics")$n_prob_below_0.05, 0)
  invisible(utils::capture.output(expect_message(print(r2), "below 0.05")))
})

test_that("a constant observation model gives the observed share", {
  z  <- .ipw_sim(1, n = 80)
  dp <- suppressMessages(dp_build(z$d, id, wave, rx))
  r  <- dp_ipw(dp, ~ 1, B = 0)
  expect_equal(r$ipw_share, r$observed_share)
  expect_true(all(r$bound_lower <= r$ipw_share & r$ipw_share <= r$bound_upper))
})

test_that("dp_ipw bootstraps, uses derived variables, and validates input", {
  z  <- .ipw_sim(2, n = 60)
  z$d$sex <- ifelse(z$d$id %% 2 == 0, "F", "M")
  dp <- suppressMessages(dp_build(z$d, id, wave, rx, group = sex))
  set.seed(3)
  r  <- dp_ipw(dp, ~ severe + .wave + .prior_treated, covariates = z$cov, B = 20)
  expect_s3_class(r, "dp_ipw")
  expect_true(all(r$lower <= r$upper, na.rm = TRUE))
  expect_equal(nrow(r), 2 * 4)
  expect_error(dp_ipw(dp, ~ nothing, B = 0), "not found")
  expect_error(dp_ipw(dp, rx ~ severe, covariates = z$cov), "one-sided")
  bad <- z$cov; bad$severe[1] <- NA
  expect_error(dp_ipw(dp, ~ severe, covariates = bad, B = 0), "missing covariates")
})

test_that("a bound that reaches zero is a tipping point; a touch is not a crossing", {
  f <- function(d) max(0, 3 - d)            # positive below 3, zero from 3 on
  h <- decisionpaths:::.dp_first_hit(function(d) f(d) <= 0)
  expect_equal(h, 3, tolerance = 1e-6)
  r <- decisionpaths:::.dp_roots(f)          # no change of sign
  expect_equal(r$status, "no crossing in range")
  expect_equal(decisionpaths:::.dp_first_hit(function(d) TRUE), 1)
  expect_true(is.na(decisionpaths:::.dp_first_hit(function(d) FALSE)))
  # a genuine sign change is still found
  expect_equal(decisionpaths:::.dp_roots(function(d) 3 - d)$roots, 3, tolerance = 1e-6)
})

test_that("a contrast that only approaches zero has no crossing", {
  # A: every patient treated; B: one treated, one with four unknown periods.
  # A - B is positive for every finite delta and tends to 0.
  d  <- data.frame(id = rep(1:4, each = 4), t = rep(1:4, 4),
                   g = rep(c("A", "A", "B", "B"), each = 4),
                   y = c(1, 0, 0, 0,   1, 1, 0, 0,   1, 0, 0, 0,   NA, NA, NA, NA))
  dp <- suppressMessages(dp_build(d, id, t, y, group = g))
  tp <- dp_sensitivity(dp, measure = "ever", contrast = "group", ref = "B")$tipping
  expect_true(all(is.na(tp$tipping_delta)))
  expect_true(all(tp$status %in% c("no crossing in range")))
  # the dependence bounds genuinely include zero already at delta = 1
  expect_true(all(tp$dependence_tipping_delta == 1))
})

test_that("dp_ipw stops when the observation model would drop rows", {
  z  <- .ipw_sim(5, n = 40)
  z$cov$x <- rep(c(-1, 2), length.out = nrow(z$cov))   # log(x) undefined for half
  dp <- suppressMessages(dp_build(z$d, id, wave, rx))
  expect_error(suppressWarnings(dp_ipw(dp, ~ log(x), covariates = z$cov, B = 0)),
               "could not be fitted")
  z$cov$x <- rep(c(0.5, 2), length.out = nrow(z$cov))
  expect_s3_class(dp_ipw(dp, ~ log(x), covariates = z$cov, B = 0), "dp_ipw")
})
