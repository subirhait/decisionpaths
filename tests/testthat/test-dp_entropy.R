test_that("entropy and Miller-Madow correction are correct", {
  dp  <- dp_build(make_panel(), id, time, decision)
  ent <- dp_entropy(dp)
  # six distinct paths among six units
  expect_equal(ent$n_unique_paths, 6L)
  expect_equal(ent$entropy, log2(6))
  expect_equal(ent$entropy_mm, log2(6) + 5 / (2 * 6 * log(2)))
  expect_equal(ent$normalized_entropy, 1)
})

test_that("entropy is zero when all paths are identical", {
  dat <- data.frame(id = rep(1:3, each = 2), time = rep(1:2, 3),
                    decision = rep(c(0, 1), 3))
  ent <- dp_entropy(dp_build(dat, id, time, decision))
  expect_equal(ent$entropy, 0)
  expect_equal(ent$normalized_entropy, 0)
})

test_that("by-group entropy and mutual information are returned", {
  dp  <- dp_build(make_panel(), id, time, decision, group = ses)
  ent <- dp_entropy(dp, mutual_info = TRUE)
  expect_equal(nrow(ent$by_group), 2L)
  expect_equal(ent$mutual_info, 1)
})
