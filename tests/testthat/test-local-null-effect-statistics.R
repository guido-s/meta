test_that("random effects tests use the null effect", {
  n <- c(40, 55, 62, 48, 70, 51)
  mean <- c(121, 118, 124, 119, 126, 122)
  sd <- c(9, 11, 10, 12, 8, 10)
  cluster <- c(1, 1, 2, 2, 3, 3)
  #
  expect_null_effect <- function(x) {
    statistic <- (x$TE.random - 120) / x$seTE.random
    expect_equal(x$statistic.random, statistic)
    expect_equal(x$pval.random, 2 * pt(-abs(statistic), x$df.random))
  }
  #
  for (method in c("HK", "CR0", "CR1", "CR2")) {
    expect_null_effect(metamean(n, mean, sd, null.effect = 120,
                                cluster = cluster, method.random.ci = method))
    expect_null_effect(metamean(n, mean, sd, null.effect = 120,
                                method.random.ci = method))
  }
})

test_that("common effect test with user-specified weights uses the null effect", {
  ma <- metagen(c(1, 2, 4), c(1, 1, 1), null.effect = 2,
                weights.common = c(1, 1, 2))
  expect_equal(ma$statistic.common, (ma$TE.common - 2) / ma$seTE.common)
})
