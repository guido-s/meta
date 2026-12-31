plot_interval_fixture <- function(method.random.ci = c("classic", "HK"),
                                  method.predict = c("V", "HK")) {
  metagen(c(-0.2, 0.12, 0.4, 0.62, 0.91), c(0.13, 0.24, 0.17, 0.31, 0.25),
          method.tau = "REML", method.random.ci = method.random.ci,
          method.predict = method.predict, prediction = TRUE, level.predict = 0.9)
}

capture_drapery_intervals <- function(x, xlim = c(-1, 2), ...) {
  observed <- list()
  draw <- drapery
  environment(draw) <- list2env(list(
    lines = function(x, y, ...) {
      observed$curve <<- cbind(x = unname(x), y = unname(y))
      graphics::lines(x, y, ...)
    },
    polygon = function(x, y, ...) {
      observed$region <<- cbind(x = unname(x), y = unname(y))
      graphics::polygon(x, y, ...)
    }), parent = environment(draw))

  draw(x, xlim = xlim, n.grid = 150, study.results = FALSE,
       common = FALSE, random = TRUE, prediction = TRUE, ...)
  observed
}

test_that("funnel and Baujat plots use one pooled random effects estimate", {
  x <- plot_interval_fixture()
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())

  expect_no_condition(funnel(x, common = FALSE, random = TRUE))
  filled <- trimfill(x)
  expect_gt(filled$k0, 0)
  expect_no_condition(funnel(filled, common = FALSE, random = TRUE))

  expect_no_condition(observed <- baujat(x, pooled = "random"))
  reference <- baujat(plot_interval_fixture("classic", "V"), pooled = "random")
  expect_equal(observed[c("x", "y")], reference[c("x", "y")])
})

test_that("drapery uses one confidence interval and one prediction interval", {
  x <- plot_interval_fixture()
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())

  first <- capture_drapery_intervals(x)
  second <- capture_drapery_intervals(x, method.random.ci = "HK", method.predict = "HK")
  expect_equal(first, capture_drapery_intervals(plot_interval_fixture("classic", "V")))
  expect_equal(second, capture_drapery_intervals(plot_interval_fixture("HK", "HK")))
  expect_false(isTRUE(all.equal(first$curve, second$curve)))
  expect_false(isTRUE(all.equal(first$region, second$region)))

  limits <- unname(c(x$lower.predict[2L], x$upper.predict[2L]))
  p <- capture_drapery_intervals(x, xlim = limits, type = "pvalue",
                                method.predict = "HK")$region
  endpoints <- p[c(2L, nrow(p) - 1L), , drop = FALSE]
  expect_equal(unname(endpoints[, "x"]), limits)
  expect_equal(unname(endpoints[, "y"]), rep(0.1, 2L))
})
