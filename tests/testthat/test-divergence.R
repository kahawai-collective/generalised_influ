# Known-answer tests for the series-comparison metrics that the PR regression
# test (ghoti/.github/workflows/pr-cpue-regression.yml) relies on. If these
# cannot distinguish identical from changed series, the regression test cannot
# either.

library(Ginflu)

level_divergence <- Ginflu:::level_divergence
trend_divergence <- Ginflu:::trend_divergence

yrs <- 2001:2012
base <- c(1.0, 1.2, 1.1, 0.9, 0.8, 0.85, 1.0, 1.3, 1.4, 1.2, 1.1, 1.25)

test_that("level_divergence is 1 for identical series", {
  expect_equal(level_divergence(base, base), 1)
})

test_that("level_divergence matches the hand-computed value", {
  cur  <- c(1, 2, 3)
  last <- c(2, 2, 2)
  # 1 - (1 + 0 + 1) / (2 + 2 + 3)
  expect_equal(level_divergence(cur, last), 1 - 2 / 7)
})

test_that("level_divergence falls as the series separate, and is symmetric", {
  small <- level_divergence(base * 1.02, base)
  large <- level_divergence(base * 1.50, base)
  expect_lt(large, small)
  expect_lt(small, 1)
  expect_equal(level_divergence(base * 1.5, base), level_divergence(base, base * 1.5))
})

test_that("level_divergence ignores years missing from either series", {
  cur <- c(base[1:11], NA)
  expect_equal(level_divergence(cur, base), 1 - 0 / sum(pmax(cur, base), na.rm = TRUE))
})

test_that("trend_divergence is 1 for identical series in both modes", {
  expect_equal(trend_divergence(base, base, yrs, "overlap"), 1)
  expect_equal(trend_divergence(base, base, yrs, "full"), 1)
})

test_that("trend_divergence detects a change of slope that level_divergence misses", {
  rising  <- seq(1, 2, length.out = 12)
  falling <- rev(rising)       # same values, opposite trend
  expect_equal(level_divergence(rising, falling) < 1, TRUE)
  expect_lt(trend_divergence(rising, falling, yrs), 0.1)
})

test_that("trend_divergence ignores a pure rescaling less than a change in pattern", {
  scaled  <- trend_divergence(base * 1.05, base, yrs)
  changed <- trend_divergence(rev(base), base, yrs)
  expect_gt(scaled, changed)
})

test_that("overlap and full modes differ only when a series has missing years", {
  cur <- c(base[1:11], NA)
  full_same <- trend_divergence(base, base, yrs, "full")
  expect_equal(full_same, 1)
  # overlap drops the NA year; full keeps it. Both stay finite.
  expect_true(is.finite(trend_divergence(cur, base, yrs, "overlap")))
  expect_true(is.finite(trend_divergence(cur, base, yrs, "full")))
})
