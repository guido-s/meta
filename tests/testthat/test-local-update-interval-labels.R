update_interval_fixture <- function(method.random.ci = c("classic", "HK"),
                                    method.predict = c("V", "HK")) {
  metagen(c(-0.2, 0.12, 0.4, 0.62, 0.91), c(0.13, 0.24, 0.17, 0.31, 0.25),
          method.tau = "REML", method.random.ci = method.random.ci,
          method.predict = method.predict, prediction = TRUE)
}

test_that("update regenerates inherited labels when interval methods change", {
  x <- update_interval_fixture()
  methods <- c("HK", "classic")
  prediction <- c("HK", "V")
  reordered <- update(x, method.random.ci = methods, method.predict = prediction)
  reference <- update_interval_fixture(methods, prediction)
  fields <- c("method.random.ci", "method.predict", "text.random", "text.predict",
              "lower.random", "upper.random", "lower.predict", "upper.predict")
  expect_equal(reordered[fields], reference[fields])

  replaced <- update(x, method.predict = c("S", "HK"))
  reference <- update_interval_fixture(method.predict = c("S", "HK"))
  expect_identical(replaced$text.predict, reference$text.predict)
  expect_identical(replaced$text.random, x$text.random)
})

test_that("update preserves explicit interval labels and validates their lengths", {
  x <- update_interval_fixture()
  random.labels <- c("Random HK", "Random classic")
  predict.labels <- c("Prediction HK", "Prediction V")
  observed <- update(x, method.random.ci = c("HK", "classic"),
                     method.predict = c("HK", "V"), text.random = random.labels,
                     text.predict = predict.labels)
  expect_identical(observed$text.random, random.labels)
  expect_identical(observed$text.predict, predict.labels)
  expect_error(update(x, text.random = "Random"), "'text.random' must be of same length")
  expect_error(update(x, text.predict = "Prediction"), "'text.predict' must be of same length")
})

test_that("update refreshes labels when HK corrections are added and cleared", {
  x <- update_interval_fixture()
  correction <- c("", "se")
  corrected <- update(x, adhoc.hakn.ci = correction, adhoc.hakn.pi = correction)
  expect_identical(unname(corrected$method.random.ci), unname(x$method.random.ci))
  expect_identical(unname(corrected$method.predict), unname(x$method.predict))
  expect_identical(unname(corrected$adhoc.hakn.ci), correction)
  expect_identical(unname(corrected$adhoc.hakn.pi), correction)
  expect_identical(corrected$text.random, sub("(HK)", "(HK-SE)", x$text.random, fixed = TRUE))
  expect_identical(corrected$text.predict, sub("(HK)", "(HK-SE)", x$text.predict, fixed = TRUE))

  cleared <- update(corrected, method.random.ci = x$method.random.ci,
                    method.predict = x$method.predict)
  fields <- c("method.random.ci", "method.predict", "adhoc.hakn.ci", "adhoc.hakn.pi",
              "text.random", "text.predict")
  expect_identical(cleared[fields], x[fields])
})

test_that("update aligns interval labels when adding a cluster", {
  fit <- function(...)
    metagen(c(0.1, 0.2, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9), rep(0.2, 8),
            method.tau = "REML", method.random.ci = c("classic", "HK"),
            prediction = TRUE, ...)
  cluster <- rep(1:4, each = 2L)
  x <- fit(method.predict = c("V", "HK"))
  observed <- update(x, cluster = cluster)
  reference <- fit(cluster = cluster, method.predict = "V")

  expect_true(observed$three.level)
  expect_identical(observed$text.random, reference$text.random)
  expect_identical(unname(observed$method.predict), "V")
  expect_identical(observed$text.predict, reference$text.predict)
  expect_length(observed$text.predict, 1L)
  expect_length(observed$lower.predict, 1L)
})

test_that("switching to a GLMM relabels default HK intervals but keeps custom labels", {
  methods <- c("classic", "HK")
  fit <- function(method, ...)
    metabin(c(1, 5, 10, 3), c(50, 60, 70, 40),
            c(3, 8, 6, 6), c(50, 60, 70, 40), sm = "OR", method = method,
            method.random.ci = methods, ...)
  x <- fit("Inverse")
  observed <- update(x, method = "GLMM")
  reference <- fit("GLMM")

  expect_identical(observed$method, "GLMM")
  expect_identical(unname(observed$method.random.ci), methods)
  expect_identical(observed$text.random, reference$text.random)
  expect_match(observed$text.random[2L], "(t-based)", fixed = TRUE)

  custom <- c("Primary", "Sensitivity (HK)")
  x.custom <- fit("Inverse", text.random = custom)
  expect_identical(update(x.custom, method = "GLMM")$text.random, custom)
})
