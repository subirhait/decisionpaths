# Regression tests for the 0.2.1 correctness release.

test_that("ever-assigned status separates unknown from never", {
  dat <- data.frame(id = rep(1:4, each = 2), time = rep(1:2, 4),
                    decision = c(0, 1,  NA, NA,  0, 0,  0, NA),
                    g = rep("a", 8))
  dp <- suppressMessages(dp_build(dat, id, time, decision, group = g))
  desc <- dp_describe(dp)
  expect_equal(desc$ever_status, c("assigned", "unknown", "never", "unknown"))
  expect_equal(desc$n_missing, c(0L, 2L, 0L, 1L))

  dat$g <- rep(c("a", "b"), each = 4)
  eq <- dp_equity(suppressMessages(dp_build(dat, id, time, decision, group = g)))
  a <- eq$summary[eq$summary$g == "a", ]
  expect_equal(a$n, 2L)
  expect_equal(c(a$n_assigned, a$n_never, a$n_unknown), c(1L, 0L, 1L))
  expect_equal(c(a$prop_ever_lower, a$prop_ever_upper, a$prop_ever_known),
               c(0.5, 1, 1))
  b <- eq$summary[eq$summary$g == "b", ]
  expect_equal(c(b$prop_ever_lower, b$prop_ever_upper, b$prop_ever_known),
               c(0, 0.5, 0))
})

test_that("paths are aligned to the schedule", {
  dat <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 4),
                    decision = c(0, 1, 0, 1))
  dp <- suppressMessages(dp_build(dat, id, time, decision))
  expect_false(dp$balanced)
  expect_equal(unname(dp$path_strings), c("0-1-NA", "0-NA-1"))
  expect_equal(dp$n_waves, 3L)

  dp4 <- suppressMessages(dp_build(dat, id, time, decision, schedule = 1:4))
  expect_equal(unname(dp4$path_strings), c("0-1-NA-NA", "0-NA-NA-1"))
  expect_equal(dp4$n_missing, 4L)
  expect_error(dp_build(dat, id, time, decision, schedule = 1:3),
               "not in")
})

test_that("gaps = 'break' stops runs and transitions at missing waves", {
  dat <- data.frame(id = 1, time = 1:3, decision = c(1, NA, 1))
  dp  <- suppressMessages(dp_build(dat, id, time, decision))
  expect_equal(dp_describe(dp, gaps = "skip")$longest_run, 2L)
  expect_equal(dp_describe(dp, gaps = "break")$longest_run, 1L)
  expect_equal(dp_describe(dp, gaps = "skip")$switching_rate, 0)
  expect_true(is.na(dp_describe(dp, gaps = "break")$switching_rate))

  dat2 <- data.frame(id = 1, time = 1:5, decision = c(0, 1, NA, 1, 0))
  dp2  <- suppressMessages(dp_build(dat2, id, time, decision))
  # skip: 0-1-1-0 -> 2 switches over 3 transitions
  expect_equal(dp_describe(dp2, gaps = "skip")$switching_rate, 2 / 3)
  # break: segments 0-1 and 1-0 -> 2 switches over 2 transitions
  expect_equal(dp_describe(dp2, gaps = "break")$switching_rate, 1)
  d <- dp_dri(dp2, gaps = "break")
  # expected switches: 2*1*1/2 per segment = 1 + 1
  expect_equal(d$persistence, 1 - 2 / 2)
  expect_error(dp_describe(dp2, gaps = "nope"), "gaps")
})

test_that("skip and break agree on complete panels", {
  dp <- dp_build(make_panel(), id, time, decision, group = ses)
  expect_equal(dp_dri(dp, gaps = "skip")$DRI, dp_dri(dp, gaps = "break")$DRI)
  expect_equal(dp_dri(dp, gaps = "skip")$persistence,
               dp_dri(dp, gaps = "break")$persistence)
})

test_that("decision inputs are normalized once", {
  base <- data.frame(id = rep(1:2, each = 2), time = rep(1:2, 2))
  num  <- dp_build(transform(base, decision = c(0, 1, 1, 1)), id, time, decision)
  chr  <- dp_build(transform(base, decision = c("0", "1", "1", "1")), id, time, decision)
  lgl  <- dp_build(transform(base, decision = c(FALSE, TRUE, TRUE, TRUE)), id, time, decision)
  fct  <- dp_build(transform(base, decision = factor(c("0", "1", "1", "1"))), id, time, decision)
  for (dp in list(chr, lgl, fct)) {
    expect_type(dp$paths$decision, "integer")
    expect_equal(dp_audit(dp)$prevalence$prevalence, c(0.5, 1))
    expect_equal(dp$path_strings, num$path_strings)
  }
  expect_error(dp_build(transform(base, decision = c("no", "yes", "1", "0")),
                        id, time, decision), "binary")
  expect_error(dp_build(transform(base, decision = c(0, 2, 1, 1)),
                        id, time, decision), "binary")
})

test_that("Date onsets keep their class", {
  dat <- data.frame(id = rep(1:2, each = 2),
                    time = as.Date("2026-01-01") + rep(c(0, 7), 2),
                    decision = c(0, 1, 1, 1), g = c("a", "a", "b", "b"))
  dp <- dp_build(dat, id, time, decision, group = g)
  desc <- dp_describe(dp)
  expect_s3_class(desc$onset, "Date")
  expect_equal(desc$onset, as.Date(c("2026-01-08", "2026-01-01")))
  eq <- dp_equity(dp)
  expect_s3_class(eq$summary$mean_onset, "Date")
  onset <- eq$smd_table[eq$smd_table$metric == "onset", ]
  expect_equal(onset$difference, -7)  # b (Jan 1) vs reference a (Jan 8)
})

test_that("dp_audit defaults to the group stored by dp_build", {
  dp  <- dp_build(make_panel(), id, time, decision, group = ses)
  out <- dp_audit(dp)
  expect_equal(out$group, "ses")
  expect_s3_class(out$equity, "dp_equity")
})

test_that("wave benchmark flags a common rollout as untestable", {
  roll <- data.frame(id = rep(1:20, each = 6), time = rep(1:6, 20),
                     decision = rep(c(0, 0, 0, 1, 1, 1), 20))
  set.seed(1)
  r <- dp_dri(dp_build(roll, id, time, decision), wave_benchmark = TRUE,
              n_sim = 50)
  expect_equal(r$persistence, 1 - 1 / 3)
  expect_false(r$wave$informative)
  expect_true(is.na(r$wave$persistence_wave))
  expect_match(r$wave$note, "no room")
  expect_null(dp_dri(dp_build(roll, id, time, decision))$wave)
})

test_that("wave benchmark is near zero without serial dependence", {
  set.seed(7)
  N <- 300; Tn <- 6
  beta <- seq(-1.5, 1.5, length.out = Tn)
  a    <- stats::rnorm(N)
  M <- matrix(stats::rbinom(N * Tn, 1, stats::plogis(outer(a, beta, "+"))), N)
  dat <- data.frame(id = rep(seq_len(N), each = Tn), time = rep(seq_len(Tn), N),
                    decision = as.vector(t(M)))
  r <- dp_dri(dp_build(dat, id, time, decision), wave_benchmark = TRUE,
              n_sim = 300)
  expect_true(r$wave$informative)
  expect_lt(abs(r$wave$persistence_wave), 0.05)
  expect_gt(r$wave$p_value, 0.01)
})

test_that("wave benchmark detects state dependence beyond the rollout", {
  set.seed(8)
  N <- 300; Tn <- 6
  beta <- seq(-1.5, 1.5, length.out = Tn)
  M <- matrix(0L, N, Tn)
  M[, 1] <- stats::rbinom(N, 1, stats::plogis(beta[1]))
  for (t in 2:Tn) M[, t] <- stats::rbinom(N, 1, stats::plogis(beta[t] + 2 * M[, t - 1]))
  dat <- data.frame(id = rep(seq_len(N), each = Tn), time = rep(seq_len(Tn), N),
                    decision = as.vector(t(M)))
  r <- dp_dri(dp_build(dat, id, time, decision), wave_benchmark = TRUE,
              n_sim = 300)
  expect_gt(r$wave$persistence_wave, 0.1)
  expect_lt(r$wave$p_value, 0.01)
})

test_that("curveball sweeps preserve both margins", {
  set.seed(3)
  M <- matrix(stats::rbinom(40 * 7, 1, 0.4), 40)
  M2 <- M
  for (i in 1:20) M2 <- .dp_curveball_sweep(M2)
  expect_equal(rowSums(M2), rowSums(M))
  expect_equal(colSums(M2), colSums(M))
  expect_false(identical(M2, M))
})
