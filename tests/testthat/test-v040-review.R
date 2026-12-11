# Regression tests for fixes made after an external review of 0.4.0.

test_that("a unit with no at-risk wave is 'not_at_risk' and left out of shares", {
  dat <- data.frame(id = rep(1:2, each = 2), t = rep(1:2, 2),
                    rx = c(1, 1, NA, NA), el = c(TRUE, TRUE, FALSE, FALSE),
                    g = "a")
  dat2 <- rbind(dat, data.frame(id = rep(3:4, each = 2), t = rep(1:2, 2),
                                rx = c(0, 0, 1, 0), el = TRUE, g = "b"))
  dp <- dp_build(dat2, id, t, rx, group = g, eligible = el)
  d <- dp_describe(dp)
  expect_equal(d$ever_status, c("assigned", "not_at_risk", "never", "assigned"))
  eq <- dp_equity(dp)$summary
  a <- eq[eq$g == "a", ]
  expect_equal(c(a$n, a$n_eligible, a$n_not_at_risk), c(2L, 1L, 1L))
  expect_equal(c(a$prop_ever_lower, a$prop_ever_upper, a$prop_ever_known), c(1, 1, 1))
  # the sensitivity bounds agree with dp_equity()
  s <- dp_sensitivity(dp, measure = "ever", delta = c(0, 1, Inf))$grid
  expect_equal(s$estimate[s$g == "a" & s$delta == 0], a$prop_ever_lower)
  expect_equal(s$estimate[s$g == "a" & is.infinite(s$delta)], a$prop_ever_upper)
})

test_that("persistence is NA, not 1, for a group with no starters", {
  dat <- data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4),
                    rx = c(1, 1, 0,  1, 0, 0,  0, 0, 0,  0, 0, 0),
                    g = rep(c("a", "b"), each = 6))
  dp <- dp_build(dat, id, t, rx, group = g)
  r <- dp_discontinuation(dp)
  expect_true(all(is.na(r$on_treatment[r$g == "b"])))
  expect_false(anyNA(r$on_treatment[r$g == "a" & r$n_risk > 0]))
  expect_message(print(r), "not estimable")
})

test_that("persistence is NA beyond the last period anyone was followed", {
  dat <- data.frame(id = rep(1:2, each = 4), t = rep(1:4, 2),
                    rx = c(1, 1, 1, 1,  0, 0, 0, 1))
  r <- dp_discontinuation(dp_build(dat, id, t, rx))
  # unit 1 followed 3 periods after start, unit 2 none; no one beyond 3
  expect_equal(r$on_treatment[1:3], c(1, 1, 1))
  expect_true(all(r$n_risk[is.na(r$on_treatment)] == 0))
})

test_that("initiation is NA for a group with no evaluable at-risk wave", {
  dat <- data.frame(id = rep(1:4, each = 3), t = rep(1:3, 4),
                    rx = c(0, 1, 1,  0, 0, 0,  NA, 0, 0,  NA, 1, 1),
                    g = rep(c("a", "b"), each = 6))
  ini <- dp_initiation(dp_build(dat, id, t, rx, group = g))
  expect_true(all(is.na(ini$cum_inc[ini$g == "b"])))
  expect_equal(ini$cum_inc[ini$g == "a"], c(0, 0.5, 0.5))
  expect_message(print(ini), "not estimable")
})

test_that("initiation is NA before anyone enters the risk set", {
  dat <- data.frame(id = rep(1:2, each = 3), t = rep(1:3, 2),
                    rx = c(NA, 0, 1,  NA, 0, 0),
                    el = c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE))
  ini <- dp_initiation(dp_build(dat, id, t, rx, eligible = el))
  expect_true(is.na(ini$cum_inc[1]))
  expect_equal(ini$cum_inc[2:3], c(0, 0.5))
})

test_that("group comes from the first non-missing value", {
  dat <- data.frame(id = rep(101:102, each = 3), t = rep(1:3, 2),
                    rx = c(0, 1, 1,  1, 1, 0),
                    sex = c(NA, "F", "F",  "M", "M", "M"))
  dp <- dp_build(dat, id, t, rx, group = sex)
  expect_equal(as.character(dp_describe(dp)$group), c("F", "M"))
  e <- dp_entropy(dp)$by_group
  expect_setequal(as.character(e$sex), c("F", "M"))
  expect_equal(sum(e$n), 2L)
})

test_that("a group variable missing for every row warns and gives no groups", {
  dat <- data.frame(id = rep(1:2, each = 2), t = rep(1:2, 2), rx = c(0, 1, 1, 1),
                    g = NA_character_)
  dp <- dp_build(dat, id, t, rx)
  dp$group_var <- "g"; dp$paths$g <- NA_character_
  expect_warning(d <- dp_describe(dp), "missing for every row")
  expect_true(all(is.na(d$group)))
})

test_that("a period cut short by a loss can be coded unknown", {
  fu <- data.frame(pid = 1:3, entry = 0, exit = c(8, 8, 8))
  # period 2 = days 7-13; followed days 7-8 (2 days)
  ep <- data.frame(pid = c(1, 2), from = c(7, 0), to = c(8, 6))
  a <- dp_from_episodes(ep, fu, "pid", "from", "to", "entry", "exit",
                        period = 7, min_days = 4)
  expect_equal(a$treated[a$period == 2], c(0L, 0L, 0L))
  b <- suppressMessages(
    dp_from_episodes(ep, fu, "pid", "from", "to", "entry", "exit",
                     period = 7, min_days = 4,
                     partial_period = "unknown_if_ambiguous"))
  # pid 1: 2 treated + 5 unfollowed days could reach 4 -> unknown
  # pid 2, 3: 0 treated + 5 unfollowed could reach 4 -> unknown
  expect_true(all(is.na(b$treated[b$period == 2])))
  c2 <- suppressMessages(
    dp_from_episodes(ep, fu, "pid", "from", "to", "entry", "exit",
                     period = 7, min_days = 6,
                     partial_period = "unknown_if_ambiguous"))
  # pid 2, 3: 0 + 5 < 6 -> untreated; pid 1: 2 + 5 >= 6 -> unknown
  expect_equal(c2$treated[c2$period == 2], c(NA, 0L, 0L))
  # a not-at-risk exit is judged on followed days only
  d <- dp_from_episodes(ep, fu, "pid", "from", "to", "entry", "exit",
                        period = 7, min_days = 4, after_exit = "not_at_risk",
                        partial_period = "unknown_if_ambiguous")
  expect_equal(d$treated[d$period == 2], c(0L, 0L, 0L))
})

test_that("dp_ipw reports bootstrap successes, failures and ESS", {
  set.seed(3)
  n <- 40
  dat <- data.frame(id = rep(1:n, each = 3), wave = rep(1:3, n))
  sev <- rep(stats::rbinom(n, 1, 0.5), each = 3)
  dat$rx <- stats::rbinom(nrow(dat), 1, 0.3 + 0.3 * sev)
  dat$rx[stats::runif(nrow(dat)) < 0.1 + 0.3 * sev] <- NA
  dp <- dp_build(dat, id, wave, rx)
  cov <- data.frame(id = 1:n, severe = sev[seq(1, 3 * n, by = 3)])
  r <- suppressWarnings(dp_ipw(dp, ~ severe, covariates = cov, B = 20))
  dg <- attr(r, "diagnostics")
  expect_equal(dg$n_boot_success + dg$n_boot_failed, 20L)
  expect_true(all(r$ess <= r$n_observed + 1e-9))
  expect_true(all(r$n_boot <= dg$n_boot_success))
  expect_equal(dg$n_weights_trimmed, 0L)
  r2 <- suppressWarnings(dp_ipw(dp, ~ severe, covariates = cov, B = 0, trim = 1.2))
  expect_true(attr(r2, "diagnostics")$n_weights_trimmed > 0)
})
