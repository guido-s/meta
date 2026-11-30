local_bubble_regplot_data <- function() {
  data.frame(
    bubble_dose = c(2, 8, 3, 11, 6, 1, 9, 4, 12, 5, 10, 7,
                    14, 16, 13, 18, 15, 17),
    bubble_region = factor(rep(c("north", "south", "west"), 6)),
    effect = c(.12, .45, .31, .62, .28, .18, .51, .22, .71,
               .36, .57, .43, .68, .91, .73, .82, .79, .96),
    se = seq(.10, .27, length.out = 18),
    study = paste("Bubble study", seq_len(18)))
}

local_bubble_regplot_fit <- function(...) {
  dat <- local_bubble_regplot_data()
  ma <- metagen(effect, se, studlab = study, data = dat,
                method.tau = "REML", ...)
  metareg(ma, ~ bubble_dose + bubble_region)
}

local_bubble_regplot_capture <- function(.env = parent.frame(), draw = FALSE) {
  captured <- new.env(parent = emptyenv())
  captured$calls <- list()
  regplot <- metafor::regplot
  testthat::local_mocked_bindings(
    regplot = function(x, ...) {
      captured$x <- x
      captured$args <- list(...)
      captured$calls <- c(captured$calls, list(captured$args))
      captured$result <- if (draw) regplot(x, ...) else list(delegated = TRUE)
      invisible(captured$result)
    }, .package = "meta", .env = .env)
  captured
}

test_that("bubble delegates defaults and invisibly returns the plotting result", {
  mr <- local_bubble_regplot_fit(level.ma = .90)
  captured <- local_bubble_regplot_capture()

  result <- withVisible(bubble(mr))
  expect_identical(result$value, captured$result)
  expect_false(result$visible)
  expect_identical(captured$x, mr)
  expect_length(captured$calls, 1)
  args <- captured$args
  expect_true(args$pred)
  expect_true(args$ci)
  expect_false(args$pi)
  expect_equal(args$level, 90)
  expect_equal(args$plim, c(.5, 5))
  expect_equal(args$pch, 21)
  expect_equal(args$bg, "darkgray")
  expect_false(args$label)
  expect_equal(args$labsize, .8)
  expect_true(is.null(args$psize))
  expect_false(any(c("other.values", "level.predict", "pscale", "irscale") %in%
                     names(formals(meta:::bubble.metareg))))
})

test_that("bubble selects exact model-matrix columns with or without intercept", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  bubble(mr)
  selected <- captured$args$mod
  if (is.numeric(selected))
    selected <- colnames(mr$X)[selected]
  expect_identical(selected, "bubble_dose")

  for (column in c("bubble_dose", "bubble_regionsouth", "bubble_regionwest")) {
    bubble(mr, covariate = column)
    selected <- captured$args$mod
    if (is.numeric(selected))
      selected <- colnames(mr$X)[selected]
    expect_identical(selected, column)
  }
  for (bad in list("bubble_region", "bubble", "absent", "", NA_character_,
                   c("bubble_dose", "bubble_regionsouth"), 2, TRUE))
    expect_error(bubble(mr, covariate = bad), "covariate")

  ma <- mr$.meta$x
  nointercept <- metareg(ma, ~ bubble_region + bubble_dose, intercept = FALSE)
  bubble(nointercept)
  selected <- captured$args$mod
  if (is.numeric(selected))
    selected <- colnames(nointercept$X)[selected]
  expect_identical(selected, colnames(nointercept$X)[1])

  nointercept <- metareg(ma, ~ bubble_dose + bubble_region, intercept = FALSE)
  bubble(nointercept)
  selected <- captured$args$mod
  if (is.numeric(selected))
    selected <- colnames(nointercept$X)[selected]
  expect_identical(selected, "bubble_dose")

  intercept <- metareg(ma, ~ 1)
  ncall <- length(captured$calls)
  expect_warning(result <- withVisible(bubble(intercept)),
                 "[Nn]o covariate|[Ii]ntercept")
  expect_null(result$value)
  expect_false(result$visible)
  expect_length(captured$calls, ncall)
})

test_that("bubble forwards intervals, axes, and advanced regplot arguments once", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()
  grid <- seq(1, 18, length.out = 7)
  pred <- predict(mr, newmods = cbind(grid, 0, 0))

  bubble(mr, regline = FALSE, ci = FALSE, prediction = TRUE, level = .80,
         xlim = c(0, 20), ylim = c(-1, 2), xlab = "Dose", ylab = "Effect",
         ref = .25, xvals = grid, legend = TRUE, at = c(-.5, 0, .5),
         digits = 3, grid = TRUE)
  args <- captured$args
  expect_false(args$pred)
  expect_false(args$ci)
  expect_true(args$pi)
  expect_equal(args$level, 80)
  expect_equal(args$xlim, c(0, 20))
  expect_equal(args$ylim, c(-1, 2))
  expect_identical(args$xlab, "Dose")
  expect_identical(args$ylab, "Effect")
  expect_equal(args$refline, .25)
  expect_identical(args$xvals, grid)
  expect_true(args$legend)
  expect_equal(args$at, c(-.5, 0, .5))
  expect_equal(args$digits, 3)
  expect_true(args$grid)
  expect_false(anyDuplicated(names(args)) > 0)

  bubble(mr, regline = FALSE, pred = pred, xvals = grid, legend = "topright",
          level = .80)
  expect_identical(captured$args$pred, pred)
  expect_identical(captured$args$xvals, grid)
  expect_identical(captured$args$legend, "topright")
  expect_equal(captured$args$level, 80)
  expect_false(anyDuplicated(names(captured$args)) > 0)
})

test_that("bubble maps named styles and atomic shorthand to regplot", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  bubble(mr, col = list(col = "navy", line = "red", ci = "blue",
                        predict = "green", ref = "orange"),
         lty = list(lty = 2, ci = 3, predict = 4, ref = 5),
         lwd = list(lwd = 1, ci = 2, predict = 3, ref = 4),
         fill = list(ci = "lightblue", predict = "lightgreen"),
         pch = 22, bg = "white")
  expect_equal(captured$args$col, "navy")
  expect_equal(unname(captured$args$lcol), c("red", "blue", "green", "orange"))
  expect_equal(unname(captured$args$lty), 2:5)
  expect_equal(unname(captured$args$lwd), 1:4)
  expect_equal(unname(captured$args$shade), c("lightblue", "lightgreen"))
  expect_equal(captured$args$pch, 22)
  expect_equal(captured$args$bg, "white")

  bubble(mr, col = "purple", lty = 2, lwd = 3)
  expect_equal(captured$args$col, "purple")
  expect_equal(unname(captured$args$lty)[1], 2)
  expect_equal(unname(captured$args$lwd)[1], 3)
  bubble(mr, fill = list(ci = NA, predict = NA))
  expect_true(all(is.na(captured$args$shade)))
  expect_error(bubble(mr, fill = "blue"), "fill|list")
})

test_that("bubble retains legacy styling but warns and drops removed arguments", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  suppressWarnings(bubble(mr, col.line = "red", col.ci = "blue",
                          lty.ref = 3, lwd.ci = 2))
  expect_equal(unname(captured$args$lcol)[1:2], c("red", "blue"))
  expect_equal(unname(captured$args$lty)[4], 3)
  expect_equal(unname(captured$args$lwd)[2], 2)
  expect_false(any(c("col.line", "col.ci", "lty.ref", "lwd.ci") %in%
                     names(captured$args)))

  for (arg in c("pos.studlab", "offset", "axes", "box", "pscale", "irscale")) {
    call <- c(list(x = mr), setNames(list(FALSE), arg))
    expect_warning(do.call(bubble, call), arg)
    expect_false(arg %in% names(captured$args))
  }
  expect_warning(bubble(mr, transf = exp), "transf.*atransf|atransf.*transf")
  expect_false("transf" %in% names(captured$args))
})

test_that("bubble leaves random sizes to regplot and forwards common and numeric sizes", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  bubble(mr)
  expect_null(captured$args$psize)
  bubble(mr, cex = "random")
  expect_null(captured$args$psize)
  for (type in c("common", "fixed")) {
    bubble(mr, cex = type, min.cex = .7, max.cex = 4)
    expect_identical(captured$args$psize, "seinv")
    expect_equal(captured$args$plim, c(.7, 4))
  }
  for (size in list(2, seq(.5, 2, length.out = mr$k))) {
    bubble(mr, cex = size)
    expect_equal(captured$args$psize, size)
  }
  common <- metareg(mr$.meta$x, ~ bubble_dose, method.tau = "FE")
  bubble(common)
  expect_null(captured$args$psize)
  expect_error(bubble(mr, min.cex = 3, max.cex = 1), "min.cex|max.cex")
  expect_error(bubble(mr, cex = "unknown"), "cex")
})

test_that("bubble uses meta study labels rather than numeric backend slabs", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()
  mr$slab <- as.character(seq_len(mr$k))

  bubble(mr, studlab = TRUE, cex.studlab = 1.2)
  expect_true(captured$args$label)
  expect_identical(captured$args$slab, mr$data$.studlab)
  expect_equal(captured$args$labsize, 1.2)
  bubble(mr, studlab = FALSE)
  expect_false(captured$args$label)
  labels <- paste("Custom", seq_len(mr$k))
  bubble(mr, studlab = labels)
  expect_true(captured$args$label)
  expect_identical(captured$args$slab, labels)
  expect_error(bubble(mr, studlab = letters[1:2]), "studlab|label|[Ll]ength")

  mr$data$.studlab <- NULL
  bubble(mr, studlab = TRUE)
  expect_identical(captured$args$slab, mr$.meta$x$studlab)
})

test_that("bubble aligns labels after meta and backend study selection", {
  dat <- local_bubble_regplot_data()
  dat$bubble_dose[6] <- NA_real_
  dat$effect[8] <- NA_real_
  ma <- metagen(effect, se, studlab = study, data = dat,
                subset = 2:18, exclude = c(3, 11), method.tau = "REML")
  mr <- suppressWarnings(metareg(ma, ~ bubble_dose + bubble_region,
                                  subset = seq_len(15) != 4))
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  rows <- seq_len(nrow(mr$data))
  if (!is.null(mr$subset))
    rows <- rows[mr$subset]
  rows <- rows[mr$not.na]
  expect_length(rows, mr$k)
  expect_lt(mr$k, nrow(mr$data))

  bubble(mr, studlab = TRUE)
  expect_identical(captured$args$slab, mr$data$.studlab)
  expect_identical(captured$result$slab, mr$data$.studlab[rows])
  expect_true(captured$args$label)
  labels <- paste("Stored row", seq_len(nrow(mr$data)))
  bubble(mr, studlab = labels)
  expect_identical(captured$args$slab, labels)
  expect_identical(captured$result$slab, labels[rows])
  fitted.labels <- paste("Fitted row", seq_len(mr$k))
  bubble(mr, studlab = fitted.labels)
  expect_identical(captured$args$slab[rows], fitted.labels)
  expect_identical(captured$result$slab, fitted.labels)

  original.labels <- paste("Original row", seq_len(nrow(dat)))
  bubble(mr, studlab = original.labels)
  original.rows <- match(mr$data$.studlab[rows], dat$study)
  expect_identical(captured$result$slab, original.labels[original.rows])

  numeric.subset <- suppressWarnings(
    metareg(ma, ~ bubble_dose + bubble_region, subset = c(1:3, 5:15)))
  bubble(numeric.subset, studlab = TRUE)
  expect_identical(captured$result$slab, mr$data$.studlab[rows])
})

test_that("bubble backtransforms only tick labels and respects explicit atransf", {
  mr <- local_bubble_regplot_fit(sm = "OR")
  captured <- local_bubble_regplot_capture()
  bubble(mr, backtransf = TRUE, ref = .3)
  expect_true(is.function(captured$args$atransf))
  expect_equal(captured$args$atransf(c(-1, 0, 1)), exp(c(-1, 0, 1)))
  expect_false("transf" %in% names(captured$args))
  expect_equal(captured$args$refline, log(.3))
  expect_equal(captured$x$yi, mr$yi)
  expect_equal(captured$x$X, mr$X)

  bubble(mr, backtransf = FALSE)
  expect_true(is.null(captured$args$atransf) ||
                identical(captured$args$atransf, FALSE))
  custom <- function(z) z + 17
  bubble(mr, backtransf = TRUE, atransf = custom)
  expect_identical(captured$args$atransf, custom)
  bubble(mr, backtransf = FALSE, atransf = custom)
  expect_identical(captured$args$atransf, custom)

  identity <- local_bubble_regplot_fit(sm = "MD")
  expect_silent(bubble(identity, backtransf = TRUE))
})

test_that("bubble explicit ratio references follow the forest convention", {
  mr <- local_bubble_regplot_fit(sm = "RR", null.effect = log(1.5))
  captured <- local_bubble_regplot_capture()
  forest.args <- NULL
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      forest.args <<- list(...)
      draw(...)
    }, .package = "meta")
  grDevices::pdf(NULL, width = 16, height = 12)
  withr::defer(grDevices::dev.off())
  for (back in c(FALSE, TRUE)) {
    for (reference in c(.5, 1, 2)) {
      bubble(mr, backtransf = back, ref = reference)
      forest(mr$.meta$x, backtransf = back, ref = reference)
      expect_equal(captured$args$refline, forest.args$ref)
    }
    bubble(mr, backtransf = back)
    expect_equal(captured$args$refline, log(1.5))
    bubble(mr, backtransf = back, ref = NA)
    expect_true(is.na(captured$args$refline))
  }
  bubble(mr, backtransf = FALSE, ref = 0)
  expect_equal(captured$args$refline, 0)
  bubble(mr, backtransf = FALSE, atransf = exp, ref = 2)
  expect_equal(captured$args$refline, log(2))
  bubble(mr, backtransf = TRUE, atransf = FALSE, ref = .3)
  expect_equal(captured$args$refline, .3)
  custom <- function(z) exp(z)
  bubble(mr, atransf = custom, ref = .3)
  expect_equal(captured$args$refline, .3)
})

test_that("single-outcome references use the original scale without double transformation", {
  captured <- local_bubble_regplot_capture()
  mr <- local_bubble_regplot_fit(sm = "PLOGIT", null.effect = qlogis(.2))
  bubble(mr)
  expect_equal(captured$args$refline, qlogis(.2))
  bubble(mr, backtransf = FALSE, ref = .4)
  expect_equal(captured$args$refline, qlogis(.4))

  dat <- local_bubble_regplot_data()
  ma <- metacor(seq(.1, .6, length.out = 18), rep(100, 18),
                 data = dat, sm = "ZCOR", null.effect = .2)
  mr <- metareg(ma, ~ bubble_dose + bubble_region)
  bubble(mr, backtransf = FALSE)
  expect_equal(captured$args$refline, atanh(.2))
  bubble(mr, backtransf = FALSE, ref = .4)
  expect_equal(captured$args$refline, atanh(.4))
  bubble(mr, ref = NA)
  expect_true(is.na(captured$args$refline))
})

test_that("bubble transforms original-scale ylim only for exponential tick labels", {
  captured <- local_bubble_regplot_capture()
  limits <- c(.1, 2)
  for (measure in c("OR", "RR", "PLN", "IRLN", "MLN")) {
    mr <- local_bubble_regplot_fit(sm = measure)
    bubble(mr, ylim = limits)
    expect_equal(captured$args$ylim, log(limits))
    expect_equal(captured$x$yi, mr$yi)
    bubble(mr, ylim = rev(limits))
    expect_equal(captured$args$ylim, log(rev(limits)))
    bubble(mr, backtransf = FALSE, ylim = c(-3, .7))
    expect_equal(captured$args$ylim, c(-3, .7))
    bubble(mr, backtransf = FALSE, atransf = exp, ylim = limits)
    expect_equal(captured$args$ylim, log(limits))
    bubble(mr, atransf = FALSE, ylim = c(-3, .7))
    expect_equal(captured$args$ylim, c(-3, .7))
    bubble(mr)
    expect_false("ylim" %in% names(captured$args))
  }
  mr <- local_bubble_regplot_fit(sm = "RR")
  custom <- function(z) exp(z)
  bubble(mr, atransf = custom, ylim = c(-3, .7),
         at = log(c(.1, .5, 1, 2)), ref = 0)
  expect_equal(captured$args$ylim, c(-3, .7))
  expect_equal(captured$args$at, log(c(.1, .5, 1, 2)))
  expect_equal(captured$args$refline, 0)
  for (value in list(c(0, 2), c(-1, 2), c(.1, Inf), c(NA_real_, 2),
                     NULL, .1, c(.1, 1, 2), c(".1", "2"), matrix(limits)))
    expect_error(bubble(mr, ylim = value), "ylim", fixed = TRUE)
  identity <- local_bubble_regplot_fit(sm = "MD")
  bubble(identity, ylim = c(-3, .7))
  expect_equal(captured$args$ylim, c(-3, .7))
})

test_that("bubble accepts exponential tick positions on the same scale as forest", {
  mr <- local_bubble_regplot_fit(sm = "RR")
  captured <- local_bubble_regplot_capture()
  ticks <- c(.1, .2, .5, 1, 2)
  forest.axis <- meta:::axis_labels(log(c(.1, 2)), ticks, TRUE, TRUE, TRUE)
  bubble(mr, ylim = c(.1, 2), at = ticks, ref = 1)
  expect_equal(captured$args$at, forest.axis$at)
  expect_equal(captured$args$ylim, log(c(.1, 2)))
  expect_equal(captured$args$refline, 0)
  expect_equal(captured$args$atransf(captured$args$at), ticks)
  bubble(mr, backtransf = FALSE, at = log(ticks))
  expect_equal(captured$args$at, log(ticks))
  bubble(mr, backtransf = FALSE, atransf = exp, at = ticks)
  expect_equal(captured$args$at, log(ticks))
  bubble(mr, atransf = FALSE, at = log(ticks))
  expect_equal(captured$args$at, log(ticks))
  bubble(mr, at = NULL)
  expect_null(captured$args$at)
  bubble(mr, at = numeric())
  expect_identical(captured$args$at, numeric())
  for (value in list(c(0, 1), c(-1, 1), c(.1, Inf), c(NA_real_, 1),
                     "1", matrix(ticks), 1i))
    expect_error(bubble(mr, at = value), "Argument 'at'", fixed = TRUE)
  identity <- local_bubble_regplot_fit(sm = "MD")
  bubble(identity, at = c(-1, 0, 1))
  expect_equal(captured$args$at, c(-1, 0, 1))
})

test_that("bubble accepts ratio-scale limits for the Colditz meta-regression", {
  skip_if_not_installed("metadat")
  data("dat.colditz1994", package = "metadat")
  mh2 <- metabin(tpos, tpos + tneg, cpos, cpos + cneg,
                 data = dat.colditz1994, studlab = paste(author, year))
  mr2 <- metareg(mh2, ablat)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  plotted <- withVisible(bubble(mr2, xlim = c(10, 60), ylim = c(.1, 2),
                                at = c(.1, .2, .5, 1, 2), yaxs = "i"))
  expect_false(plotted$visible)
  expect_s3_class(plotted$value, "regplot")
  expect_equal(unname(graphics::par("usr")[3:4]), log(c(.1, 2)))
  expect_equal(plotted$value$yi, as.numeric(mr2$yi))
})

test_that("bubble warns for explicitly requested unsupported inverse only", {
  dat <- local_bubble_regplot_data()
  ma <- metacor(seq(.1, .6, length.out = 18), rep(100, 18),
                data = dat, studlab = study, sm = "ZCOR", null.effect = .2)
  mr <- metareg(ma, ~ bubble_dose + bubble_region)
  captured <- local_bubble_regplot_capture()

  expect_silent(bubble(mr))
  expect_warning(bubble(mr, backtransf = TRUE),
                 "backtransf|[Tt]ransform|[Aa]nalysis")
  expect_true(is.null(captured$args$atransf) ||
                identical(captured$args$atransf, FALSE))
  expect_false("transf" %in% names(captured$args))
  expect_equal(captured$args$refline, atanh(.2))
  expect_silent(bubble(mr, backtransf = FALSE))
  custom <- function(z) tanh(z)
  expect_silent(bubble(mr, backtransf = TRUE, atransf = custom))
  expect_identical(captured$args$atransf, custom)
})

test_that("bubble converts stored nulls and requires explicit tick scaling", {
  dat <- local_bubble_regplot_data()
  models <- list(
    metamean(rep(60, 18), exp(dat$effect), rep(.5, 18), data = dat,
             sm = "MLN", null.effect = 1.5),
    metaprop(5:22, rep(100, 18), data = dat, sm = "PLN",
             method = "Inverse", null.effect = .15),
    metarate(5:22, rep(1000, 18), data = dat, sm = "IRLN", null.effect = .02))
  expected <- log(c(1.5, .15, .02))
  captured <- local_bubble_regplot_capture()

  for (i in seq_along(models)) {
    mr <- metareg(models[[i]], ~ bubble_dose + bubble_region)
    bubble(mr, backtransf = FALSE)
    expect_equal(captured$args$refline, expected[i])
    bubble(mr, backtransf = TRUE)
    expect_equal(captured$args$refline, expected[i])
    bubble(mr, ref = .4, backtransf = TRUE)
    expect_equal(captured$args$refline, log(.4))
    bubble(mr, ref = .4, backtransf = FALSE)
    expect_equal(captured$args$refline, log(.4))
  }
  for (i in 2:3) {
    mr <- metareg(models[[i]], ~ bubble_dose + bubble_region)
    scale.name <- if (i == 2) "pscale" else "irscale"
    scale.value <- if (i == 2) 100 else 1000
    mr$.meta$x[[scale.name]] <- scale.value
    expect_silent(bubble(mr, backtransf = TRUE))
    expect_equal(captured$args$atransf(c(-4, -2)), exp(c(-4, -2)))
    expect_identical(captured$args$ylab,
                     if (i == 2) "Proportion" else "Incidence Rate")
    expect_warning(do.call(bubble, c(list(x = mr, backtransf = TRUE),
                                     setNames(list(scale.value), scale.name))),
                   "Use argument 'atransf' to scale y-axis tick labels.", fixed = TRUE)
    expect_false(any(c("pscale", "irscale") %in% names(captured$args)))
    expect_equal(captured$args$atransf(c(-4, -2)), exp(c(-4, -2)))
    custom <- local({
      factor <- scale.value
      function(z) factor * exp(z)
    })
    bubble(mr, atransf = custom, ylab = "Custom tick scale",
           ylim = c(-8, 0), ref = .4)
    expect_equal(captured$args$atransf(c(-4, -2)),
                  exp(c(-4, -2)) * scale.value)
    expect_identical(captured$args$ylab, "Custom tick scale")
    expect_equal(captured$args$ylim, c(-8, 0))
    expect_equal(captured$args$refline, log(.4))
    expect_equal(captured$x$yi, mr$yi)
  }
})

test_that("bubble real plots agree with direct regplot results", {
  mr <- local_bubble_regplot_fit(sm = "OR")
  direct <- metafor::regplot
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())

  for (column in c("bubble_dose", "bubble_regionsouth")) {
    expect_invisible(bubble(mr, covariate = column, cex = "common",
                            backtransf = TRUE, prediction = TRUE,
                            studlab = TRUE))
    observed <- captured$result
    reference <- direct(mr, mod = column, pred = TRUE, ci = TRUE, pi = TRUE,
                        atransf = exp, psize = "seinv", plim = c(.5, 5),
                        slab = mr$data$.studlab, label = TRUE, labsize = .8,
                        pch = 21, bg = "darkgray", level = 100 * mr$.meta$level.ma)
    expect_s3_class(observed, "regplot")
    expect_equal(observed, reference)
  }
})

test_that("bubble validates styles and does not forward consumed arguments", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()
  expect_error(bubble(mr, col = list(line = "blue"), col.line = "red"),
               "cannot both be specified", fixed = TRUE)
  expect_error(bubble(mr, col = list(line = "blue", line = "red")), "named list")
  expect_error(bubble(mr, col = list(unknown = "blue")), "Unknown element")
  expect_error(bubble(mr, fill = list(ci = c("blue", "red"))), "fill.ci")
  expect_error(bubble(mr, lwd = list(ci = -1)), "lwd.ci")
  expect_error(bubble(mr, legend = TRUE, legend = FALSE), "duplicated")
  for (value in list(NA_real_, NaN, c(.8, .9), 0, 1))
    expect_error(bubble(mr, level = value), "level")
  expect_silent(bubble(mr, pos.studlab = NULL, offset = NULL,
                       axes = NULL, box = NULL, transf = NULL,
                       pscale = NULL, irscale = NULL))
  expect_false(any(c("pos.studlab", "offset", "axes", "box", "transf",
                     "pscale", "irscale") %in%
                     names(captured$args)))
})

test_that("bubble forwards supplied curves and aligns fitted-only plotting vectors", {
  dat <- local_bubble_regplot_data()
  dat$bubble_dose[5] <- NA_real_
  ma <- metagen(effect, se, data = dat, studlab = study)
  mr <- suppressWarnings(metareg(ma, ~ bubble_dose + I(bubble_dose^2)))
  grid <- seq(0, 20, length.out = 15)
  predicted <- predict(mr, newmods = cbind(grid, grid^2))
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expect_invisible(bubble(mr, pred = predicted, xvals = grid,
                          cex = seq(1, 2, length.out = mr$k),
                          col = rep("navy", mr$k), bg = rep("white", mr$k),
                          pch = rep(22, mr$k), studlab = TRUE))
  expect_identical(captured$args$pred, predicted)
  expect_identical(captured$args$xvals, grid)
  expect_equal(captured$result$psize, seq(1, 2, length.out = mr$k))
  expect_identical(captured$result$col, rep("navy", mr$k))
  expect_identical(captured$result$slab, dat$study[-5])
})
