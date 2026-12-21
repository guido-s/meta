metaadd_overall_fixture <- function(methods = "classic") {
  data("Fleiss1993bin", package = "meta", envir = environment())
  primary <- metabin(d.asp, n.asp, d.plac, n.plac, data = Fleiss1993bin, sm = "OR",
                     method.random.ci = methods)
  added <- metabin(sum(d.asp), sum(n.asp), sum(d.plac), sum(n.plac),
                   data = Fleiss1993bin, sm = "OR", text.common = "Naive pooling")
  list(primary = primary, added = added)
}

overall_effect_labels <- function(x, ...) {
  observed <- issue_forest_draw(
    x, test = list(overall = TRUE),
    label = list(test.overall.common = "COMMON_EFFECT",
                 test.overall.random = "RANDOM_EFFECT"),
    digits.stat = 2, digits.pval = 4, zero.pval = TRUE,
    scientific.pval = FALSE, ...)
  labels <- lapply(observed$cols$col.studlab$labels, `[[`, "label")
  lapply(c(common = "COMMON_EFFECT", random = "RANDOM_EFFECT"), function(tag)
    Filter(function(z) is.call(z) && identical(z[[2]], tag), labels))
}

overall_effect_pval <- function(pval) {
  paste0(" = ", formatC(pval, format = "f", digits = 4))
}

test_that("metaadd appends results when only a second meta-analysis is supplied", {
  x <- metaadd_overall_fixture()
  result <- metaadd(x$primary, data = x$added)

  expect_s3_class(result, "metaadd")
  expect_identical(result$text.common, c(x$primary$text.common, "Naive pooling"))
  expect_equal(result$pval.common, c(x$primary$pval.common, x$added$pval.common))
  expect_equal(result$pval.random, x$primary$pval.random)
  expect_identical(metaadd(x$primary), x$primary)
})

test_that("overall effect labels keep common and random results separate", {
  x <- metaadd_overall_fixture()
  # Supply type so the forest regression also runs against the unpatched code.
  result <- suppressWarnings(metaadd(x$primary, data = x$added, type = "common"))
  labels <- overall_effect_labels(result)

  expect_length(labels$common, 1)
  expect_length(labels$random, 1)
  expect_equal(labels$common[[1]][[5]], formatC(x$primary$statistic.common, digits = 2, format = "f"))
  expect_equal(labels$common[[1]][[8]], overall_effect_pval(x$primary$pval.common))
  expect_equal(labels$random[[1]][[5]], formatC(x$primary$statistic.random, digits = 2, format = "f"))
  expect_equal(labels$random[[1]][[8]], overall_effect_pval(x$primary$pval.random))
})

test_that("overall random effects use the degrees of freedom of the first method", {
  x <- metaadd_overall_fixture(c("HK", "classic"))
  result <- suppressWarnings(metaadd(x$primary, data = x$added, type = "common"))
  random <- overall_effect_labels(result)$random[[1]]

  expect_equal(random[[3]], substitute(italic(t)[df], list(df = round(x$primary$df.random[1], 1))))
  expect_equal(unname(random[[5]]),
               unname(formatC(x$primary$statistic.random[1], digits = 2, format = "f")))
  expect_equal(unname(random[[8]]), overall_effect_pval(x$primary$pval.random[1]))
  p_only <- overall_effect_labels(result, print = list(stat = FALSE))$random[[1]]
  expect_equal(unname(p_only[[5]]), overall_effect_pval(x$primary$pval.random[1]))
})
