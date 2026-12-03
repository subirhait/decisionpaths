# Eligibility, episodes-to-periods, and initiation incidence (0.3.0).

ep_fixture <- function() {
  list(
    fu = data.frame(pid = 1:3, entry = 0, exit = c(27, 27, 10),
                    arm = c("A", "B", "B")),
    ep = data.frame(pid = c(1, 1, 2), from = c(3, 15, 0), to = c(9, 16, 27))
  )
}

test_that("dp_from_episodes counts treated days per period", {
  f  <- ep_fixture()
  pp <- dp_from_episodes(f$ep, f$fu, id = "pid", start = "from", stop = "to",
                         entry = "entry", exit = "exit", period = 7)
  expect_equal(nrow(pp), 12L)
  p1 <- pp[pp$pid == 1, ]
  expect_equal(p1$days_treated, c(4, 3, 2, 0))
  expect_equal(p1$treated, c(1L, 1L, 1L, 0L))
  expect_equal(pp$arm[pp$pid == 2][1], "B")
  p3 <- pp[pp$pid == 3, ]
  expect_equal(p3$days_followed, c(7, 4, 0, 0))
  expect_equal(p3$treated, c(0L, 0L, NA, NA))
  expect_true(all(p3$eligible))

  nar <- dp_from_episodes(f$ep, f$fu, id = "pid", start = "from", stop = "to",
                          entry = "entry", exit = "exit", period = 7,
                          after_exit = "not_at_risk")
  expect_equal(nar$eligible[nar$pid == 3], c(TRUE, TRUE, FALSE, FALSE))

  share <- dp_from_episodes(f$ep, f$fu, id = "pid", start = "from", stop = "to",
                            entry = "entry", exit = "exit", period = 7,
                            min_share = 0.5)
  expect_equal(share$treated[share$pid == 1], c(1L, 0L, 0L, 0L))
})

test_that("overlapping episodes are not double counted", {
  fu <- data.frame(id = 1, a = 0, b = 13)
  ep <- data.frame(id = c(1, 1), s = c(1, 3), e = c(5, 8))
  pp <- dp_from_episodes(ep, fu, "id", "s", "e", "a", "b", period = 14)
  expect_equal(pp$days_treated, 8)
})

test_that("dp_from_episodes handles dates and checks inputs", {
  fu <- data.frame(id = 1, a = as.Date("2026-01-01"), b = as.Date("2026-01-14"))
  ep <- data.frame(id = 1, s = as.Date("2026-01-08"), e = as.Date("2026-01-09"))
  pp <- dp_from_episodes(ep, fu, "id", "s", "e", "a", "b", period = 7)
  expect_s3_class(pp$period_start, "Date")
  expect_equal(pp$treated, c(0L, 1L))
  expect_error(dp_from_episodes(data.frame(id = 2, s = 1, e = 2),
                                data.frame(id = 1, a = 0, b = 5),
                                "id", "s", "e", "a", "b"), "no row")
  expect_error(dp_from_episodes(data.frame(id = 1, s = 3, e = 2),
                                data.frame(id = 1, a = 0, b = 5),
                                "id", "s", "e", "a", "b"), "before start")
})

test_that("not-at-risk waves do not make a unit unknown", {
  f  <- ep_fixture()
  pp <- dp_from_episodes(f$ep, f$fu, id = "pid", start = "from", stop = "to",
                         entry = "entry", exit = "exit", period = 7,
                         after_exit = "not_at_risk")
  dp <- dp_build(pp, pid, period, treated, group = arm, eligible = eligible)
  desc <- dp_describe(dp)
  expect_equal(desc$ever_status, c("assigned", "assigned", "never"))
  expect_equal(desc$n_at_risk, c(4L, 4L, 2L))
  expect_equal(unname(dp$path_strings[3]), "0-0-.-.")

  pm <- dp_from_episodes(f$ep, f$fu, id = "pid", start = "from", stop = "to",
                         entry = "entry", exit = "exit", period = 7)
  dm <- suppressMessages(dp_build(pm, pid, period, treated, eligible = eligible))
  expect_equal(dp_describe(dm)$ever_status[3], "unknown")
  expect_equal(unname(dm$path_strings[3]), "0-0-NA-NA")
})

test_that("dp_initiation matches a hand-computed Kaplan-Meier", {
  # 4 units over 4 waves; unit 3 censored after wave 2; unit 4 never starts
  dat <- data.frame(id = rep(1:4, each = 4), week = rep(1:4, 4),
                    start = c(0, 0, 1, 1,  0, 1, 1, 0,  0, 0, NA, NA,  0, 0, 0, 0))
  ini <- dp_initiation(suppressMessages(dp_build(dat, id, week, start)))
  expect_equal(ini$n_risk, c(4L, 4L, 2L, 1L))
  expect_equal(ini$n_event, c(0L, 1L, 1L, 0L))
  expect_equal(ini$n_censor, c(0L, 1L, 0L, 1L))
  # S = (1)(3/4)(1/2)(1) -> cumulative incidence 5/8
  expect_equal(ini$cum_inc, c(0, 1 / 4, 5 / 8, 5 / 8))
})

test_that("dp_initiation agrees with survival::survfit on real data", {
  skip_if_not_installed("survival")
  d  <- survival::rhDNase
  fu <- d[!duplicated(d$id), c("id", "trt", "entry.dt", "end.dt")]
  fu$entry <- 0
  fu$exit  <- as.numeric(fu$end.dt - fu$entry.dt)
  ep <- d[!is.na(d$ivstart), c("id", "ivstart", "ivstop")]
  pp <- dp_from_episodes(ep, fu[, c("id", "trt", "entry", "exit")], "id",
                         "ivstart", "ivstop", "entry", "exit",
                         period = 14, n_periods = 12)
  dp <- suppressMessages(dp_build(pp, id, period, treated, group = trt,
                                  eligible = eligible))
  ini <- dp_initiation(dp)
  tt <- t(vapply(split(pp, pp$id), function(z) {
    z <- z[!is.na(z$treated), ]
    w <- which(z$treated == 1)
    if (length(w)) c(z$period[w[1]], 1) else c(max(z$period), 0)
  }, numeric(2)))
  arm <- fu$trt[match(as.integer(rownames(tt)), fu$id)]
  for (g in c(0, 1)) {
    fit <- survival::survfit(survival::Surv(tt[arm == g, 1], tt[arm == g, 2]) ~ 1)
    km  <- 1 - summary(fit, times = 1:12, extend = TRUE)$surv
    expect_equal(ini$cum_inc[ini$trt == g], km, tolerance = 1e-10)
  }
})

test_that("dp_initiation handles late entry and new users", {
  dat <- data.frame(id = rep(1:3, each = 3), t = rep(1:3, 3),
                    d = c(1, 1, 1,  0, 1, 1,  0, 0, 1),
                    e = c(TRUE, TRUE, TRUE,  TRUE, TRUE, TRUE,  FALSE, TRUE, TRUE))
  dp  <- dp_build(dat, id, t, d, eligible = e)
  all <- dp_initiation(dp)
  expect_equal(all$n_risk, c(2L, 2L, 1L))       # unit 3 enters at wave 2
  expect_equal(attr(all, "n_prevalent"), 1L)
  nu <- dp_initiation(dp, new_users = TRUE)
  expect_equal(nu$n_risk, c(1L, 2L, 1L))
  expect_equal(nu$cum_inc[3], 1)
})

test_that("dp_audit reports per-wave bounds over at-risk units", {
  dat <- data.frame(id = rep(1:4, each = 2), time = rep(1:2, 4),
                    decision = c(1, 1,  0, NA,  NA, 0,  0, 1),
                    elig = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE))
  dp <- dp_build(dat, id, time, decision, eligible = "elig")
  p <- dp_audit(dp)$prevalence
  # wave 1: unit 4 not at risk; observed 1 and 0, one missing -> 1/3 to 2/3
  expect_equal(p$prev_lower[1], 1 / 3)
  expect_equal(p$prev_upper[1], 2 / 3)
  # wave 2: observed 1, 0, 1 and one missing -> 2/4 to 3/4
  expect_equal(p$prev_lower[2], 2 / 4)
  expect_equal(p$prev_upper[2], 3 / 4)
  expect_true(all(p$prev_lower <= p$prevalence & p$prevalence <= p$prev_upper))
})

test_that("dp_from_episodes rejects missing episode dates by default", {
  fu <- data.frame(pid = 1:2, entry = 0, exit = 27)
  ep <- data.frame(pid = c(1, 2), from = c(3, NA), to = c(9, 20))
  expect_error(dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
                                entry = "entry", exit = "exit", period = 7),
               "missing start or stop")
})

test_that("missing_dates = 'unknown' makes the uncovered periods unknown", {
  fu <- data.frame(pid = 1:2, entry = 0, exit = 27)
  # patient 2: start missing, stop day 20 -> could cover days 0-20 (periods 1-3)
  ep <- data.frame(pid = c(1, 2, 2), from = c(3, NA, 25), to = c(9, 20, 26))
  expect_message(
    pp <- dp_from_episodes(ep, fu, id = "pid", start = "from", stop = "to",
                           entry = "entry", exit = "exit", period = 7,
                           missing_dates = "unknown"),
    "made 3 untreated period")
  p2 <- pp[pp$pid == 2, ]
  expect_equal(p2$treated, c(NA, NA, NA, 1L))
  expect_true(all(p2$eligible))
  # patient 1 unchanged
  expect_equal(pp$treated[pp$pid == 1], c(1L, 1L, 0L, 0L))
  # a patient whose only episode is incomplete is unknown, not never treated
  fu3 <- data.frame(pid = 1:3, entry = 0, exit = 27)
  ep3 <- rbind(ep, data.frame(pid = 3, from = 10, to = NA))
  pp3 <- suppressMessages(dp_from_episodes(ep3, fu3, id = "pid", start = "from",
           stop = "to", entry = "entry", exit = "exit", period = 7,
           missing_dates = "unknown"))
  expect_equal(pp3$treated[pp3$pid == 3], c(0L, NA, NA, NA))
  dp <- dp_build(pp3, pid, period, treated, eligible = eligible)
  expect_equal(dp_describe(dp)$ever_status[3], "unknown")
})

test_that("dp_initiation counts gap censoring and returns after a gap", {
  dat <- data.frame(id = rep(1:4, each = 4), t = rep(1:4, 4),
                    d = c(0, NA, 0, 1,   0, NA, NA, NA,   NA, 0, 1, 1,   0, 0, 1, 1))
  ini <- dp_initiation(dp_build(dat, id, t, d))
  expect_equal(attr(ini, "n_first_missing"), 1L)
  expect_equal(attr(ini, "n_censored_gap"), 2L)
  expect_equal(attr(ini, "n_return_after_gap"), 1L)
})
