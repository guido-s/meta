axis_tick_widths <- function(label, fontsize, fontface, fontfamily) {
  vapply(as.list(label), function(z) {
    grob <- grid::textGrob(z, gp = grid::gpar(
      fontsize = fontsize, fontface = fontface, fontfamily = fontfamily))
    grid::convertWidth(grid::grobWidth(grob), "mm", valueOnly = TRUE)
  }, numeric(1))
}

expect_axis_ticks_fit <- function(at, widths, plotwidth, xlim, gap = 1) {
  if (length(at) > 1L) {
    distances <- abs(diff(at) / diff(xlim)) * plotwidth
    required <- (head(widths, -1L) + tail(widths, -1L)) / 2 + gap
    expect_true(all(distances + 1e-7 >= required))
  }
}

capture_axis_ticks <- function(x, ..., device.width = 12, setup = NULL) {
  resolved <- drawn <- thinned <- list()
  resolve <- meta:::axis_labels
  draw <- meta:::draw.axis
  thin <- meta:::thin_axis_labels
  testthat::local_mocked_bindings(
    axis_labels = function(...) {
      axis <- resolve(...)
      resolved[[length(resolved) + 1L]] <<- axis
      axis
    },
    thin_axis_labels = function(at, widths, plotwidth, xlim, gap = 1) {
      keep <- thin(at, widths, plotwidth, xlim, gap)
      thinned[[length(thinned) + 1L]] <<- list(
        at = at, widths = widths, plotwidth = plotwidth,
        xlim = xlim, gap = gap, keep = keep)
      keep
    },
    draw.axis = function(x, column, axis.row, axis.label.row, axis, ...) {
      drawn[[length(drawn) + 1L]] <<- axis
      draw(x, column, axis.row, axis.label.row, axis, ...)
    }, .package = "meta")
  grDevices::pdf(NULL, width = device.width, height = 10)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device))
  if (!is.null(setup))
    setup()
  result <- forest(x, ...)
  list(resolved = resolved, drawn = drawn, thinned = thinned,
       result = result)
}

test_that("axis tick thinning preserves fitting selections and padding", {
  at <- seq(0, 10, by = 2)
  widths <- rep(8, length(at))
  expect_identical(meta:::thin_axis_labels(at, widths, 100, c(0, 10)),
                   seq_along(at))
  expect_identical(meta:::thin_axis_labels(c(0, 1), c(8, 8), 9, c(0, 1)),
                   1:2)
  expect_length(meta:::thin_axis_labels(c(0, 1), c(8, 8), 8.5, c(0, 1)), 1L)
  expect_identical(meta:::thin_axis_labels(c(0, 1), c(8, 8), 8.5,
                                         c(0, 1), gap = 0), 1:2)
  expect_length(meta:::thin_axis_labels(c(0, 1), c(8, 8), 10,
                                      c(0, 1), gap = 3), 1L)
})

test_that("thinning terminates with fitting labels and preserves endpoints", {
  cases <- list(
    list(at = 0:10, widths = rep(12, 11), xlim = c(0, 10)),
    list(at = 0:10, widths = c(4, 45, 3, 25, 4, 60, 2, 30, 5, 40, 4),
         xlim = c(0, 10)),
    list(at = c(0, 0.01, 0.1, 0.5, 1), widths = c(5, 20, 3, 15, 5),
         xlim = c(0, 1)),
    list(at = 0:10, widths = rep(12, 11), xlim = c(10, 0)),
    list(at = log(c(0.01, 0.1, 0.5, 1, 2, 10, 100)),
         widths = c(18, 12, 9, 3, 3, 6, 9), xlim = log(c(0.01, 100))))
  for (case in cases) {
    counts <- integer(0)
    for (plotwidth in c(0.01, 5, 20, 50, 100, 10000)) {
      keep <- meta:::thin_axis_labels(case$at, case$widths, plotwidth,
                                     case$xlim)
      expect_type(keep, "integer")
      expect_gte(length(keep), 1L)
      expect_lte(length(keep), length(case$at))
      expect_true(all(keep %in% seq_along(case$at)))
      expect_true(all(diff(keep) > 0))
      if (length(keep) >= 2L)
        expect_equal(range(keep), c(1L, length(case$at)))
      expect_axis_ticks_fit(case$at[keep], case$widths[keep], plotwidth,
                            case$xlim)
      counts <- c(counts, length(keep))
    }
    expect_true(all(diff(counts) >= 0))
    expect_equal(tail(counts, 1), length(case$at))
  }
  expect_length(meta:::thin_axis_labels(0:1, c(100, 100), 1, c(0, 1)), 1L)
})

test_that("degenerate geometry leaves tick indices unchanged", {
  expect_identical(meta:::thin_axis_labels(numeric(0), numeric(0),
                                         20, c(0, 1)), integer(0))
  expect_identical(meta:::thin_axis_labels(1, 100, 0, c(1, 1)), 1L)
  base <- list(at = 0:2, widths = c(10, 20, 30),
               plotwidth = 1, xlim = c(0, 2))
  invalid <- list(
    list(plotwidth = 0), list(plotwidth = -1),
    list(plotwidth = NA_real_), list(plotwidth = Inf),
    list(plotwidth = NaN), list(xlim = c(1, 1)),
    list(xlim = c(NA_real_, 2)), list(xlim = c(0, Inf)),
    list(at = c(0, NA_real_, 2)), list(at = c(0, Inf, 2)),
    list(widths = c(10, NA_real_, 30)),
    list(widths = c(10, Inf, 30)), list(widths = c(10, NaN, 30)))
  for (change in invalid) {
    args <- utils::modifyList(base, change)
    expect_identical(do.call(meta:::thin_axis_labels, args), 1:3)
  }
})

test_that("axis labels retain native coordinates and defer capping", {
  axis <- meta:::axis_labels(c(-1, 11), c(2, 4, 8), TRUE, FALSE, TRUE)
  expect_equal(axis$at, c(2, 4, 8))
  expect_equal(axis$label, c(2, 4, 8))
  expect_true(axis$draw.labels)
  expect_false("range" %in% names(axis))
  expect_false("cap" %in% names(axis))
  auto <- meta:::axis_labels(c(0.13, 0.87), NULL, TRUE, FALSE, TRUE)
  expect_false("range" %in% names(auto))
  logaxis <- meta:::axis_labels(log(c(0.01, 100)), c(0.1, 1, 10),
                               c("low", "null", "high"), TRUE, TRUE)
  expect_equal(logaxis$at, log(c(0.1, 1, 10)))
  expect_identical(logaxis$label, c("low", "null", "high"))
  expect_false("range" %in% names(logaxis))
  empty <- meta:::axis_labels(c(0, 1), numeric(0), FALSE, FALSE, TRUE)
  expect_identical(empty$at, numeric(0))
  expect_false("range" %in% names(empty))
  one <- meta:::axis_labels(c(0, 2), 1, TRUE, FALSE, TRUE)
  expect_false("range" %in% names(one))
})

test_that("axis capping uses the final automatic ticks on linear and log axes", {
  for (sm in c("MD", "OR")) {
    ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), sm = sm,
                   method.tau = "DL")
    if (sm == "OR")
      xlim <- c(0.01, 100)
    else
      xlim <- c(0, 1)

    for (plotwidth in c("1mm", "200mm")) {
      for (cap in c("none", "lower", "upper", "both")) {
        observed <- capture_axis_ticks(
          ma, xlim = xlim, cap = cap, plotwidth = plotwidth, fs.axis = 30)
        axis <- observed$drawn[[1]]
        limits <- observed$thinned[[1]]$xlim

        if (plotwidth == "1mm")
          expect_length(axis$at, 1L)
        else
          expect_identical(axis$at, observed$resolved[[1]]$at)

        if (cap == "none")
          expected <- limits
        else if (cap == "lower")
          expected <- c(min(axis$at), max(limits))
        else if (cap == "upper")
          expected <- c(min(limits), max(axis$at))
        else
          expected <- range(axis$at)

        expect_equal(axis$range, expected)
      }
    }
  }
})

test_that("axis capping handles explicit, single, and empty tick selections", {
  ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), method.tau = "DL")
  for (at in list(c(0.2, 0.5, 0.8), 0.5, numeric(0))) {
    expected <- list(none = c(0, 1), lower = c(0.2, 1),
                      upper = c(0, 0.8), both = c(0.2, 0.8))
    if (length(at) == 1)
      expected <- list(none = c(0, 1), lower = c(0.5, 1),
                        upper = c(0, 0.5), both = c(0.5, 0.5))
    else if (length(at) == 0)
      expected <- rep(list(numeric(0)), 4)

    for (i in seq_along(expected)) {
      cap <- c("none", "lower", "upper", "both")[i]
      observed <- capture_axis_ticks(ma, xlim = c(0, 1), at = at, cap = cap,
                                      label = length(at) > 0)
      expect_length(observed$thinned, 0L)
      expect_identical(observed$drawn[[1]]$at, at)
      expect_equal(observed$drawn[[1]]$range, expected[[i]])
    }
  }
})

test_that("axis capping validates scalar inputs and accepts logical shorthands", {
  ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), method.tau = "DL")
  for (cap in list(NA, logical(0), c(TRUE, FALSE), character(0),
                   c("lower", "upper"), NULL, "invalid"))
    expect_error(forest(ma, cap = cap), "Argument 'cap'")

  for (cap in c(FALSE, TRUE)) {
    observed <- capture_axis_ticks(ma, xlim = c(0, 1), at = c(0.2, 0.8),
                                    cap = cap)
    if (cap)
      expected <- c(0.2, 0.8)
    else
      expected <- c(0, 1)
    expect_equal(observed$drawn[[1]]$range, expected)
  }
})

test_that("automatic linear axes use actual font metrics and plot width", {
  ma <- metagen(c(0.1, 0.15, 0.2), rep(0.02, 3), method.tau = "DL")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  counts <- integer(0)
  for (style in list(list(size = 9, face = "plain", family = "Helvetica"),
                     list(size = 24, face = "bold", family = "Courier"))) {
    observed <- capture_axis_ticks(
      ma, xlim = c(0.1234, 0.1239), plotwidth = "25mm",
      fs.axis = style$size, ff.axis = style$face, fontfamily = style$family)
    expect_length(observed$resolved, 1L)
    expect_length(observed$thinned, 1L)
    expect_length(observed$drawn, 1L)
    initial <- observed$resolved[[1]]
    geometry <- observed$thinned[[1]]
    selected <- observed$drawn[[1]]
    widths <- axis_tick_widths(initial$label, style$size, style$face,
                               style$family)
    expect_equal(geometry$widths, widths, tolerance = 1e-7)
    expect_equal(geometry$plotwidth, 25, tolerance = 1e-7)
    expect_equal(geometry$at, initial$at)
    expect_equal(selected$at, initial$at[geometry$keep])
    expect_equal(selected$label, initial$label[geometry$keep])
    expect_equal(selected$range, geometry$xlim)
    expect_lt(length(selected$at), length(initial$at))
    expect_axis_ticks_fit(selected$at, widths[geometry$keep], 25,
                          geometry$xlim)
    counts <- c(counts, length(selected$at))
    expect_false("axis" %in% names(observed$result))
  }
  expect_lte(counts[2], counts[1])
})

test_that("a wide automatic axis retains the usual ticks and labels", {
  ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), method.tau = "DL")
  observed <- capture_axis_ticks(ma, xlim = c(0, 1), plotwidth = "200mm")
  expect_length(observed$resolved, 1L)
  expect_length(observed$drawn, 1L)
  expect_identical(observed$drawn[[1]],
                   c(observed$resolved[[1]], list(range = c(0, 1))))
})

test_that("drawing uses the resolved native axis and original baseline span", {
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
  withr::defer(grid::popViewport())
  baseline <- NULL
  testthat::local_mocked_bindings(
    axis_labels = function(...) stop("axis must not be resolved while drawing"),
    grid.lines = function(x, ...) {
      baseline <<- x
      grid::grid.lines(x = x, ...)
    }, .package = "meta")
  axis <- list(at = log(c(0.5, 2)), label = c("0.5", "2"),
               draw.labels = TRUE, range = log(c(0.1, 10)))
  meta:::draw.axis(
    x = list(range = log(c(0.1, 10))), column = 1,
    axis.row = 1, axis.label.row = 2, axis = axis,
    fs.axis = 12, ff.axis = "plain", fontfamily = "Helvetica",
    lwd = 1, col.line = "black", col.label = "black")
  expect_equal(as.numeric(baseline), axis$range)
  expect_identical(grid::unitType(baseline), rep("native", 2))
})

test_that("explicit ticks and custom labels are never automatically thinned", {
  ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), method.tau = "DL")
  at <- seq(0, 1, by = 0.1)
  for (labels in list(TRUE, paste("Long custom axis label", seq_along(at)),
                      FALSE)) {
    observed <- capture_axis_ticks(
      ma, xlim = c(0, 1), at = at, label = labels,
      plotwidth = "5mm", fs.axis = 20)
    expect_length(observed$resolved, 1L)
    expect_length(observed$thinned, 0L)
    expect_identical(observed$drawn[[1]],
                     c(observed$resolved[[1]], list(range = c(0, 1))))
    expect_equal(observed$drawn[[1]]$at, at)
    if (!is.logical(labels))
      expect_identical(observed$drawn[[1]]$label, labels)
  }
})

test_that("logarithmic axes thin and draw in native log coordinates only once", {
  ma <- metagen(log(c(0.7, 1, 1.4)), rep(0.2, 3), sm = "OR",
                method.tau = "DL")
  observed <- capture_axis_ticks(ma, xlim = c(0.01, 100),
                                 plotwidth = "15mm", fs.axis = 20)
  expect_length(observed$resolved, 1L)
  expect_length(observed$thinned, 1L)
  geometry <- observed$thinned[[1]]
  initial <- observed$resolved[[1]]
  selected <- observed$drawn[[1]]
  expect_equal(initial$at, log(as.numeric(initial$label)))
  expect_equal(geometry$at, initial$at)
  expect_equal(selected$at, initial$at[geometry$keep])
  expect_true(all(is.finite(selected$at)))
  expect_equal(selected$range, geometry$xlim)
  expect_lt(length(selected$at), length(initial$at))
  expect_axis_ticks_fit(selected$at, geometry$widths[geometry$keep],
                        geometry$plotwidth, geometry$xlim)
  explicit <- capture_axis_ticks(
    ma, xlim = c(0.01, 100), at = c(0.1, 1, 10),
    label = c("low", "null", "high"), plotwidth = "5mm")
  expect_length(explicit$thinned, 0L)
  expect_length(explicit$resolved, 1L)
  expect_equal(explicit$drawn[[1]]$at, log(c(0.1, 1, 10)))
  expect_identical(explicit$drawn[[1]]$label, c("low", "null", "high"))
})

test_that("saved autosized plots resolve once and pass each selection unchanged to drawing", {
  ma <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3), method.tau = "DL")
  file <- tempfile(fileext = ".pdf")
  withr::defer(unlink(file))
  observed <- capture_axis_ticks(
    ma, xlim = c(0.1234, 0.1239), plotwidth = "20mm", fs.axis = 18,
    cap = "both", filename = file, device = "pdf")
  expect_true(file.exists(file))
  expect_gt(file.info(file)$size, 0)
  expect_length(observed$resolved, 1L)
  expect_length(observed$drawn, 1L)
  expect_length(observed$thinned, length(observed$drawn))
  for (axis in observed$drawn) {
    expect_identical(axis, observed$drawn[[1]])
    expect_equal(axis$range, range(axis$at))
  }
  expect_lt(length(observed$drawn[[1]]$at),
            length(observed$resolved[[1]]$at))
})

test_that("new-page axes do not inherit an existing viewport's font scaling", {
  ma <- metagen(c(.1, .2, .3), rep(.1, 3), method.tau = "DL")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expected <- NULL
  for (cex in c(.1, 1, 3)) {
    observed <- capture_axis_ticks(
      ma, xlim = c(.1234, .1239), plotwidth = "25mm", fs.axis = 18,
      setup = function() {
        grid::grid.newpage()
        grid::pushViewport(grid::viewport(gp = grid::gpar(cex = cex)))
      })
    geometry <- observed$thinned[[1]]
    axis <- observed$drawn[[1]]
    widths <- axis_tick_widths(observed$resolved[[1]]$label, 18, "plain", "")
    expect_equal(geometry$widths, widths, tolerance = 1e-7)
    expect_axis_ticks_fit(axis$at, widths[geometry$keep], 25, geometry$xlim)
    if (is.null(expected))
      expected <- axis
    else
      expect_identical(axis, expected)
  }
})

test_that("layout-relative plot widths use the allocated forest column", {
  ma <- metagen(c(.1, .2, .3), rep(.1, 3), method.tau = "DL")
  observed <- capture_axis_ticks(
    ma, xlim = c(.1234, .1239), plotwidth = grid::unit(1, "null"),
    fs.axis = 18, leftcols = FALSE, rightcols = FALSE, device.width = 3)
  geometry <- observed$thinned[[1]]
  axis <- observed$drawn[[1]]
  expect_gt(geometry$plotwidth, 0)
  expect_lte(geometry$plotwidth, 3 * 25.4)
  expect_lt(length(axis$at), length(observed$resolved[[1]]$at))
  expect_axis_ticks_fit(axis$at, geometry$widths[geometry$keep],
                        geometry$plotwidth, geometry$xlim)
})

test_that("saved relative-width axes fit on each rendering device", {
  ma <- metagen(c(.1, .2, .3), rep(.1, 3), method.tau = "DL")
  file <- tempfile(fileext = ".pdf")
  withr::defer(unlink(file))
  observed <- capture_axis_ticks(
    ma, xlim = c(.1234, .1239), plotwidth = grid::unit(1, "null"),
    fs.axis = 18, leftcols = FALSE, rightcols = FALSE,
    filename = file, device = "pdf", width = 4)
  expect_length(observed$resolved, 1L)
  expect_length(observed$thinned, length(observed$drawn))
  for (i in seq_along(observed$drawn)) {
    geometry <- observed$thinned[[i]]
    axis <- observed$drawn[[i]]
    expect_equal(axis$at, geometry$at[geometry$keep])
    expect_axis_ticks_fit(axis$at, geometry$widths[geometry$keep],
                          geometry$plotwidth, geometry$xlim)
  }
})

test_that("leave-one-out proportion forest axes have nonoverlapping labels", {
  ma <- metaprop(
    event = c(2186, 91, 126, 543, 6496, 10850, 86, 668, 843, 647,
              11521, 1111, 2090, 2193, 1913),
    n = c(21826, 912, 1084, 7646, 55215, 114783, 527, 9403, 11274,
          8888, 126764, 11554, 16599, 25127, 22783),
    method = "Inverse", method.tau = "DL")
  loo <- metainf(ma)
  observed <- capture_axis_ticks(loo, plotwidth = "20mm", fs.axis = 18)
  expect_length(observed$resolved, 1L)
  expect_length(observed$thinned, 1L)
  geometry <- observed$thinned[[1]]
  selected <- observed$drawn[[1]]
  expect_equal(selected$at, geometry$at[geometry$keep])
  expect_equal(selected$label,
               observed$resolved[[1]]$label[geometry$keep])
  expect_equal(selected$range, geometry$xlim)
  expect_axis_ticks_fit(selected$at, geometry$widths[geometry$keep],
                        geometry$plotwidth, geometry$xlim)
})
