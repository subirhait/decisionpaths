test_that("dp_describe computes per-unit descriptors", {
  dp   <- dp_build(make_panel(), id, time, decision, group = ses)
  desc <- dp_describe(dp)

  expect_s3_class(desc, "dp_describe")
  expect_equal(nrow(desc), 6L)
  expect_equal(desc$dosage, c(2, 2, 0, 3, 1, 2) / 3)
  expect_equal(desc$switching_rate, c(0.5, 0.5, 0, 0, 1, 1))
  expect_equal(desc$onset, c(2, 1, NA, 1, 2, 1))
  expect_equal(desc$longest_run, c(2L, 2L, 0L, 3L, 1L, 1L))
  expect_equal(desc$path[1], "0-1-1")
  expect_equal(desc$group, rep(c("Low", "High"), each = 3))
})

test_that("dp_describe handles missing decisions and single waves", {
  dat <- data.frame(id = c(1, 1, 1, 2), time = c(1, 2, 3, 1),
                    decision = c(1, NA, 0, 1))
  desc <- suppressMessages(dp_describe(dp_build(dat, id, time, decision)))
  expect_equal(desc$switching_rate, c(1, NA))
  expect_equal(desc$dosage, c(0.5, 1))
})
