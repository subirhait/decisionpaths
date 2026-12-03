test_that("dp_equity works with a group variable not named 'group'", {
  dp <- dp_build(make_panel(), id, time, decision, group = ses)
  eq <- dp_equity(dp, group = "ses", ref = "Low")

  expect_s3_class(eq, "dp_equity")
  expect_equal(eq$ref_level, "Low")
  expect_equal(eq$summary$ses, c("High", "Low"))
  low <- eq$summary[eq$summary$ses == "Low", ]
  expect_equal(c(low$n_assigned, low$n_never, low$n_unknown), c(2L, 1L, 0L))
  expect_equal(low$prop_ever_lower, 2 / 3)
  expect_equal(low$prop_ever_upper, 2 / 3)
  expect_equal(nrow(eq$smd_table), 4L)
  dos <- eq$smd_table[eq$smd_table$metric == "dosage", ]
  expect_equal(dos$difference, mean(c(1, 1 / 3, 2 / 3)) - mean(c(2 / 3, 2 / 3, 0)))
})

test_that("dp_equity defaults to the dp_build group and errors clearly", {
  dp <- dp_build(make_panel(), id, time, decision, group = ses)
  expect_equal(dp_equity(dp)$group_var, "ses")
  expect_error(dp_equity(dp, ref = "Mid"), "Reference level")
  dp0 <- dp_build(make_panel(), id, time, decision)
  expect_error(dp_equity(dp0), "No grouping variable")
})
