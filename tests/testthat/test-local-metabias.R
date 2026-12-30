metabias_count_fixture <- function(type, ...) {
  dat <- data.frame(
    event.e = c(8, 15, 21, 13, 25, 32, 11, 18, 27, 9, 38, 45),
    n.e = c(45, 62, 78, 95, 120, 155, 70, 105, 140, 80, 180, 210),
    event.c = c(12, 11, 18, 10, 21, 25, 15, 13, 20, 14, 29, 30),
    n.c = c(51, 58, 83, 100, 130, 160, 75, 110, 145, 85, 190, 220))
  if (type == "binary")
    metabin(event.e, n.e, event.c, n.c, data = dat, sm = "OR",
              method = "Inverse", method.tau = "DL", ...)
  else
    metaprop(event.e, n.e, data = dat, sm = "PLOGIT",
               method = "Inverse", method.tau = "DL", ...)
}

expect_metabias_count_lm <- function(actual, dat, type, method) {
  if (type == "binary") {
    effect <- log(dat$event.e / (dat$n.e - dat$event.e)) -
      log(dat$event.c / (dat$n.c - dat$event.c))
    events <- dat$event.e + dat$event.c
    total <- dat$n.e + dat$n.c
  }
  else {
    effect <- qlogis(dat$event.e / dat$n.e)
    events <- dat$event.e
    total <- dat$n.e
  }
  predictor <- if (method == "Peters") 1 / total else total
  fit <- lm(effect ~ predictor, weights = events * (total - events) / total)
  reference <- summary(fit)
  coefficients <- reference$coefficients
  expect_equal(unname(actual$intercept), unname(coefficients[1, 1]))
  expect_equal(unname(actual$se.intercept), unname(coefficients[1, 2]))
  expect_equal(unname(actual$estimate), unname(coefficients[2, 1:2]))
  expect_equal(unname(actual$statistic), unname(coefficients[2, 3]))
  expect_equal(actual$pval, unname(coefficients[2, 4]))
  expect_equal(actual$p.value, actual$pval)
  expect_equal(actual$df, nrow(dat) - 2)
  expect_equal(actual$tau, reference$sigma)
  expect_identical(actual$method.bias, method)
}

test_that("Macaskill FPV and Peters match independent weighted regressions", {
  for (type in c("binary", "proportion")) {
    x <- metabias_count_fixture(type)
    for (method in c("Macaskill", "Peters")) {
      expect_silent(actual <- metabias(x, method.bias = method))
      expect_metabias_count_lm(actual, x$data, type, method)
    }
  }
})

test_that("Macaskill and Peters align counts after subsets and exclusions", {
  selections <- list(
    list(subset = c(2, 4, 5, 6, 8, 9, 11, 12), exclude = integer()),
    list(subset = 1:12, exclude = c(4, 9)),
    list(subset = c(2, 4, 5, 6, 8, 9, 11, 12), exclude = c(4, 9)))
  for (type in c("binary", "proportion")) {
    for (selection in selections) {
      x <- metabias_count_fixture(type, subset = selection$subset,
                                   exclude = selection$exclude)
      included <- setdiff(selection$subset, selection$exclude)
      for (method in c("Macaskill", "Peters")) {
        expect_silent(actual <- metabias(x, method.bias = method, k.min = 3))
        expect_metabias_count_lm(actual, x$data[included, ], type, method)
      }
    }
  }
})

test_that("Macaskill and Peters filter counts with missing study estimates", {
  for (type in c("binary", "proportion")) {
    x <- metabias_count_fixture(type, subset = 2:12, exclude = 4)
    # Study 4 is already excluded and must not count as a dropped observation.
    x$TE[c(3, 5)] <- NA
    x$seTE[8] <- NA
    included <- setdiff(2:12, c(4, 6, 9))
    for (method in c("Macaskill", "Peters")) {
      expect_warning(actual <- metabias(x, method.bias = method, k.min = 3),
                      "metabias(): 2 studies with a non-estimable effect omitted.", fixed = TRUE)
      expect_metabias_count_lm(actual, x$data[included, ], type, method)
    }
  }
})

test_that("Macaskill and Peters reject unsupported meta-analysis classes", {
  dat <- metabias_count_fixture("binary")$data
  unsupported <- list(
    metagen(log(dat$event.e / dat$n.e), seq(.1, .32, length.out = 12),
              n.e = dat$n.e, n.c = dat$n.c, method.tau = "DL"),
    metacont(dat$n.e, dat$event.e, rep(2, 12), dat$n.c, dat$event.c,
               rep(3, 12), method.tau = "DL"),
    metacor(seq(.1, .6, length.out = 12), dat$n.e, method.tau = "DL"),
    metamean(dat$n.e, dat$event.e, rep(2, 12), method.tau = "DL"),
    metainc(dat$event.e, dat$n.e, dat$event.c, dat$n.c, method.tau = "DL"),
    metarate(dat$event.e, dat$n.e, method = "Inverse", method.tau = "DL"))
  for (x in unsupported)
    for (method in c("Macaskill", "Peters"))
      expect_error(metabias(x, method.bias = method),
                   "only defined for meta-analysis conducted with metabin() or metaprop().",
                   fixed = TRUE)
})

test_that("sample-size regressions allow equal study standard errors", {
  dat <- data.frame(event.e = c(5, 6, 8, 12), n.e = c(25, 18, 16, 18),
                     event.c = rep(10, 4), n.c = rep(20, 4))
  binary <- metabin(event.e, n.e, event.c, n.c, data = dat, sm = "OR",
                     method = "Inverse", method.tau = "DL")
  proportion <- metaprop(event.e, n.e, data = dat, sm = "PLOGIT",
                          method = "Inverse", method.tau = "DL")
  for (type in c("binary", "proportion")) {
    x <- if (type == "binary") binary else proportion
    expect_length(unique(x$seTE), 1)
    expect_gt(length(unique(dat$n.e)), 1)
    for (method in c("Macaskill", "Peters")) {
      expect_silent(actual <- metabias(x, method.bias = method, k.min = 3))
      expect_metabias_count_lm(actual, dat, type, method)
    }
    expect_error(metabias(x, method.bias = "Egger", k.min = 3),
                 "all studies have the same precision", fixed = TRUE)
  }
})
