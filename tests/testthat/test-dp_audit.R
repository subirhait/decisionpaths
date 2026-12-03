test_that("dp_audit returns all components, including equity", {
  dp  <- dp_build(make_panel(), id, time, decision, group = ses)
  out <- dp_audit(dp, group = "ses")

  expect_s3_class(out, "dp_audit")
  expect_true(all(c("prevalence", "descriptors", "dri", "entropy", "equity")
                  %in% names(out)))
  expect_s3_class(out$equity, "dp_equity")
  expect_equal(out$prevalence$prevalence, c(1 / 2, 2 / 3, 1 / 2))
  expect_output(print(out))
})

test_that("dp_audit warns and skips equity for an unknown group", {
  dp <- dp_build(make_panel(), id, time, decision)
  expect_warning(out <- dp_audit(dp, group = "nope"), "not found")
  expect_null(out$equity)
})
