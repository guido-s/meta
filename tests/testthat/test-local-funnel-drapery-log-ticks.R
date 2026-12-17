capture_funnel_drapery_axis <- function(x, draw, ...) {
  observed <- NULL
  axis <- graphics::axis
  testthat::local_mocked_bindings(
    axis = function(side, at = NULL, labels = TRUE, ...) {
      if (side == 1)
        observed <<- list(at = at, labels = labels)
      axis(side, at = at, labels = labels, ...)
    }, .package = "meta")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  draw(x, ...)
  observed
}

test_that("automatic log-measure ticks span the axis in funnel and drapery plots", {
  limits <- c(0.00038, 0.025)
  for (sm in c("IRLN", "PLN", "MLN")) {
    m <- metagen(log(c(0.001, 0.002, 0.003, 0.008, 0.01)), rep(0.2, 5),
                 sm = sm, method.tau = "DL")
    for (scale in c(1, 1000)) {
      if (sm == "MLN")
        display.scale <- 1
      else
        display.scale <- scale
      for (draw in list(funnel, drapery)) {
        observed <- capture_funnel_drapery_axis(
          m, draw, xlim = display.scale * limits,
          pscale = scale, irscale = scale)
        expected <- display.scale * c(0.0005, 0.001, 0.002, 0.005, 0.01, 0.02)
        expect_equal(observed$labels, expected)
        expect_equal(observed$at, log(expected / display.scale))
        expect_true(any(observed$at < mean(log(limits))))
        expect_true(any(observed$at > mean(log(limits))))
      }
    }
  }
})

test_that("log-measure axes preserve explicit ticks and transformed-scale axes", {
  limits <- c(0.00038, 0.025)
  ticks <- c(0.0004, 0.003, 0.024)
  for (sm in c("IRLN", "PLN", "MLN")) {
    m <- metagen(log(c(0.001, 0.002, 0.003, 0.008, 0.01)), rep(0.2, 5),
                 sm = sm, method.tau = "DL")
    if (sm == "MLN")
      scale <- 1
    else
      scale <- 1000
    for (draw in list(funnel, drapery)) {
      observed <- capture_funnel_drapery_axis(
        m, draw, xlim = scale * limits, at = scale * ticks,
        pscale = 1000, irscale = 1000)
      expect_equal(observed$labels, scale * ticks)
      expect_equal(observed$at, log(ticks))

      transformed <- capture_funnel_drapery_axis(
        m, draw, backtransf = FALSE, xlim = log(limits), at = c(-7, -5),
        pscale = 1000, irscale = 1000)
      expect_equal(transformed$at, c(-7, -5))
      expect_true(transformed$labels)
    }
  }
})

test_that("trim-and-fill rate plots retain ticks below one per thousand", {
  m <- metarate(x2i, t2i, data = metadat::dat.nielweise2008, sm = "IRLN",
                irscale = 1000, irunit = "catheter-days")
  tf <- trimfill(m)
  for (draw in list(funnel, drapery)) {
    observed <- capture_funnel_drapery_axis(tf, draw)
    expect_true(all(is.finite(observed$at)))
    expect_equal(observed$at, log(observed$labels / 1000))
    expect_true(any(observed$labels < 1))
    expect_true(any(observed$labels > 1))
  }
})
