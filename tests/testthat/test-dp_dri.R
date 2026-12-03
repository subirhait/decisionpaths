test_that("DRI and persistence match hand calculations", {
  dat <- data.frame(id = rep(1:2, each = 3), time = rep(1:3, 2),
                    decision = c(0, 1, 1, 1, 1, 0))
  dri <- dp_dri(dp_build(dat, id, time, decision))
  # both units: 1 switch of 2 transitions; expected switches 2*2*1/3 = 4/3
  expect_equal(dri$mean_switching_rate, 0.5)
  expect_equal(dri$DRI, 0.5)
  expect_equal(dri$persistence, 1 - 2 / (8 / 3))
  expect_equal(dri$n_units, 2L)
  expect_null(dri$by_group)
})

test_that("dp_dri returns by-group results for any group name", {
  dp  <- dp_build(make_panel(), id, time, decision, group = ses)
  dri <- dp_dri(dp)
  expect_s3_class(dri$by_group, "tbl_df")
  expect_true("ses" %in% names(dri$by_group))
  low <- dri$by_group[dri$by_group$ses == "Low", ]
  expect_equal(low$mean_switching_rate, mean(c(0.5, 0.5, 0)))
})

test_that("persistence is zero-centred for random orderings", {
  set.seed(42)
  n <- 400; t <- 10
  dat <- data.frame(id = rep(seq_len(n), each = t), time = rep(seq_len(t), n),
                    decision = rbinom(n * t, 1, 0.3))
  dri <- dp_dri(dp_build(dat, id, time, decision))
  expect_lt(abs(dri$persistence), 0.05)
})

test_that("persistence is positive when assignments are clustered", {
  dat <- data.frame(id = rep(1:50, each = 8), time = rep(1:8, 50),
                    decision = rep(c(0, 0, 0, 0, 1, 1, 1, 1), 50))
  dri <- dp_dri(dp_build(dat, id, time, decision))
  expect_gt(dri$persistence, 0.7)
})

test_that("cluster bootstrap intervals bracket the estimates", {
  set.seed(1)
  dp  <- dp_build(make_panel(), id, time, decision, group = ses)
  dri <- dp_dri(dp, ci = TRUE, R = 199)
  expect_s3_class(dri$ci, "tbl_df")
  expect_equal(nrow(dri$ci), 6L)
  ov <- dri$ci[dri$ci$level == "overall" & dri$ci$statistic == "DRI", ]
  expect_true(ov$lower <= ov$estimate && ov$estimate <= ov$upper)
  expect_error(dp_dri(dp, ci = TRUE, conf = 2), "conf")
})
