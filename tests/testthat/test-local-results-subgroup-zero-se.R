# Synthetic examples from numero-uno-jpn in issue #138.
test_that("a zero subgroup SE makes the random-effects test unavailable", {
  a <- c(4.1, 3.2, 4.9)
  b <- rep(2, 3)
  c3 <- c(5, 4.2, 5.6)
  for (effects in list(c(a, b), c(a, b, c3), c(b, b + 1))) {
    groups <- rep(LETTERS[seq_len(length(effects) / 3)], each = 3)
    expect_warning(
      x <- metagen(effects, rep(0.4, length(effects)), subgroup = groups,
                   method.random.ci = "HK"),
      "subgroup differences.*HK.*zero standard error")
    expect_identical(unname(x$seTE.random.w["B"]), 0)
    expect_identical(x$Q.b.random, NA_real_)
    expect_identical(x$df.Q.b.random, NA_real_)
    expect_identical(x$pval.Q.b.random, NA_real_)
    expect_equal(x$df.Q.b.common, length(unique(groups)) - 1)
    expect_true(is.finite(x$Q.b.common))
    expect_equal(x$pval.Q.b.common,
                 pchisq(x$Q.b.common, x$df.Q.b.common, lower.tail = FALSE))
  }

  # A and C alone give the Q previously reported for all three groups.
  ac <- metagen(c(a, c3), rep(0.4, 6), subgroup = rep(c("A", "C"), each = 3),
                method.random.ci = "HK")
  Q <- (mean(a) - mean(c3))^2 / (var(a) / 3 + var(c3) / 3)
  expect_equal(ac$Q.b.random, Q)
  expect_equal(ac$df.Q.b.random, 1)
  expect_equal(ac$pval.Q.b.random, pchisq(Q, 1, lower.tail = FALSE))
})

test_that("identical effects give zero HK dispersion even with unequal weights", {
  # The weighted mean of three 0.3s can differ from 0.3 by one rounding step.
  expect_silent(
    x <- metagen(c(4.1, 3.2, 4.9, 0.3, 0.3, 0.3, 0.7),
                 c(rep(0.4, 3), 0.31, 0.5, 0.23, 0.4), exclude = 7,
                 subgroup = rep(c("A", "B"), c(3, 4)),
                 method.random.ci = "HK", warn = FALSE))
  expect_identical(unname(x$seTE.random.w["B"]), 0)
  expect_identical(x$Q.b.random, NA_real_)
  expect_identical(x$df.Q.b.random, NA_real_)
  expect_identical(x$pval.Q.b.random, NA_real_)
})

test_that("genuinely small positive HK standard errors still contribute", {
  x <- metagen(1e-16 * c(-1, 0, 1, 1, 2, 3), rep(0.4, 6),
               subgroup = rep(c("A", "B"), each = 3), method.random.ci = "HK")
  expect_true(all(x$seTE.random.w > 0 & x$seTE.random.w < .Machine$double.eps))
  expect_equal(x$Q.b.random, 6)
  expect_equal(x$df.Q.b.random, 1)
  expect_equal(x$pval.Q.b.random, pchisq(6, 1, lower.tail = FALSE))
})

test_that("a zero SE affects only its own interval method", {
  effects <- c(4.1, 3.2, 4.9, 2, 2, 2)
  groups <- rep(c("A", "B"), each = 3)
  expect_warning(
    x <- metagen(effects, rep(0.4, 6), subgroup = groups,
                 method.random.ci = c("classic", "HK", "HK"),
                 adhoc.hakn.ci = c("", "", "se")),
    "subgroup differences.*HK.*zero standard error")
  for (field in c("Q.b.random", "df.Q.b.random", "pval.Q.b.random")) {
    expect_identical(names(x[[field]]), colnames(x$seTE.random.w))
    expect_identical(x[[field]][["HK"]], NA_real_)
  }
  for (i in c(1, 3)) {
    single <- metagen(effects, rep(0.4, 6), subgroup = groups,
                      method.random.ci = x$method.random.ci[i],
                      adhoc.hakn.ci = x$adhoc.hakn.ci[i])
    expect_true(is.finite(x$Q.b.random[i]))
    expect_equal(x$Q.b.random[[i]], single$Q.b.random)
    expect_equal(x$df.Q.b.random[[i]], 1)
    expect_equal(x$pval.Q.b.random[[i]], single$pval.Q.b.random)
  }
})
