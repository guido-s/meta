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
  if (!draw)
    testthat::local_mocked_bindings(
      regplot_bounded_axis = function(args, limits, axis.args)
        do.call(get("regplot", asNamespace("meta")), args),
      .package = "meta", .env = .env)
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
  expect_equal(args$plim, c(.5, 3))
  expect_equal(args$pch, 21)
  expect_equal(args$bg, "darkgray")
  expect_identical(args$lty, c("solid", "dashed", "dotted", "solid"))
  expect_equal(args$lwd, c(3, 1, 1, 2))
  expect_identical(args$lcol, rep("black", 3))
  expect_identical(args$shade, c("gray85", "gray95"))
  expect_true(all(grDevices::col2rgb(args$shade, alpha = TRUE)["alpha", ] == 255))
  expect_false(args$label)
  expect_equal(args$labsize, .8)
  expect_true(is.null(args$psize))
  expect_false(any(c("other.values", "level.predict") %in%
                      names(formals(meta:::bubble.metareg))))
  expect_true(all(c("pscale", "irscale", "irunit") %in%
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
  expect_identical(captured$args$lty,
                    c("dashed", "dotted", "dotdash", "longdash"))
  expect_equal(unname(captured$args$lwd), 1:4)
  expect_equal(unname(captured$args$shade), c("lightblue", "lightgreen"))
  expect_equal(captured$args$pch, 22)
  expect_equal(captured$args$bg, "white")

  bubble(mr, col = "purple", lty = 2, lwd = 3)
  expect_equal(captured$args$col, "purple")
  expect_identical(captured$args$lty[1], "dashed")
  expect_equal(unname(captured$args$lwd)[1], 3)
  bubble(mr, fill = list(ci = NA, predict = NA))
  expect_true(all(is.na(captured$args$shade)))
  expect_error(bubble(mr, fill = "blue"), "fill|list")
})

test_that("bubble accepts named line types, numeric codes, and dash patterns", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()
  styles <- c("blank", "solid", "dashed", "dotted", "dotdash", "longdash",
               "twodash")

  for (i in seq_along(styles)) {
    bubble(mr, lty = styles[i])
    expect_identical(captured$args$lty[1], styles[i])
    bubble(mr, lty = i - 1)
    expect_identical(captured$args$lty[1], styles[i])
  }
  for (pattern in c("44", "1343", "1A", "aB12", "123456", "12345678")) {
    bubble(mr, lty = pattern)
    expect_identical(captured$args$lty[1], pattern)
  }
  for (code in c(.3, 1.5, 7, 12, 1e10)) {
    bubble(mr, lty = code)
    index <- trunc(code)
    if (index > 0)
      index <- (index - 1) %% 6 + 1
    expect_identical(captured$args$lty[1], styles[index + 1])
  }
  lty <- list(lty = "blank", ci = 2, predict = "1343", ref = "twodash")
  original <- lty
  bubble(mr, lty = lty)
  expect_identical(captured$args$lty, c("blank", "dashed", "1343", "twodash"))
  expect_identical(lty, original)
  bubble(mr, lty = "solid", lty.ci = "dotted", lty.predict = "44", lty.ref = 0)
  expect_identical(captured$args$lty, c("solid", "dotted", "44", "blank"))
  expect_false(any(c("lty.ci", "lty.predict", "lty.ref") %in%
                     names(captured$args)))
})

test_that("bubble rejects invalid line types before delegation", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  for (value in list(-1, Inf, -Inf, NA_real_, NaN, TRUE, 1i, numeric(),
                     c(1, 2), NA_character_, character(), c("solid", "dashed"),
                     "", "1", "s", "SOLID", "unknown", "10", "123", "GG",
                     "1234567890", list("solid")))
    expect_error(bubble(mr, lty = list(ci = value)), "lty.ci", fixed = TRUE)
  expect_length(captured$calls, 0)
})

test_that("bubble legends draw with default, numeric, and character line types", {
  data("Fleiss1993cont", package = "meta")
  Fleiss1993cont$age <- c(55, 65, 52, 65, 58)
  ma <- metacont(n.psyc, mean.psyc, sd.psyc, n.cont, mean.cont, sd.cont,
                 data = Fleiss1993cont, sm = "SMD")
  mr <- metareg(ma, age)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())

  expect_s3_class(bubble(mr, legend = TRUE), "regplot")
  for (prediction in c(FALSE, TRUE))
    for (lty in list(1, "solid", "44",
                     list(lty = "blank", ci = 2, predict = "1343", ref = 0)))
      expect_s3_class(bubble(mr, legend = TRUE, prediction = prediction,
                            lty = lty), "regplot")
})

test_that("bubble uses opaque bands and the native reference-line colour", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture(draw = TRUE)
  bands <- references <- list()
  polygon <- graphics::polygon
  abline <- graphics::abline
  testthat::local_mocked_bindings(
    polygon = function(...) {
      bands[[length(bands) + 1L]] <<- list(...)
      polygon(...)
    },
    abline = function(...) {
      references[[length(references) + 1L]] <<- list(...)
      abline(...)
    }, .package = "metafor")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())

  for (prediction in c(FALSE, TRUE)) {
    bands <- references <- list()
    expect_invisible(bubble(mr, prediction = prediction, legend = TRUE, ref = 0))
    expect_identical(captured$args$shade, c("gray85", "gray95"))
    expect_identical(vapply(bands, function(x) x$col, character(1)),
                     if (prediction) c("gray95", "gray85") else "gray85")
    expect_length(references, 1)
    reference <- references[[1]]
    expect_equal(reference$lwd, 2)
    references <- list()
    metafor::regplot(mr, mod = "bubble_dose", refline = 0, pi = prediction)
    expect_identical(reference$col, references[[1]]$col)
  }
  for (colour in list("red", NA_character_, NULL)) {
    references <- list()
    expect_invisible(bubble(mr, col = list(ref = colour), prediction = TRUE,
                            legend = TRUE, ref = 0))
    if (is.null(colour))
      expect_identical(references[[1]]$col, reference$col)
    else
      expect_identical(references[[1]]$col, colour)
  }
  expect_error(bubble(mr, col = list(ci = NULL)), "col.ci", fixed = TRUE)
})

test_that("bubble retains legacy styling but warns and drops removed arguments", {
  mr <- local_bubble_regplot_fit()
  captured <- local_bubble_regplot_capture()

  suppressWarnings(bubble(mr, col.line = "red", col.ci = "blue",
                          lty.ref = 3, lwd.ci = 2))
  expect_equal(unname(captured$args$lcol)[1:2], c("red", "blue"))
  expect_identical(captured$args$lty[4], "dotted")
  expect_equal(unname(captured$args$lwd)[2], 2)
  expect_false(any(c("col.line", "col.ci", "lty.ref", "lwd.ci") %in%
                     names(captured$args)))

  for (arg in c("pos.studlab", "offset", "axes", "box")) {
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
  selected.rows <- setdiff(2:18, c(3, 8, 11))
  backend.subset <- selected.rows != 7
  expect_warning(
    expect_warning(mr <- metareg(ma, ~ bubble_dose + bubble_region,
                                  subset = backend.subset),
                   "Meta-regression: 1 study with a non-estimable effect omitted.", fixed = TRUE),
    "NAs omitted from model fitting", fixed = TRUE)
  expect_identical(mr$data$.studlab, dat$study[selected.rows])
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
  expect_identical(original.rows, setdiff(selected.rows, c(6, 7)))
  expect_identical(captured$result$slab, original.labels[original.rows])
  bubble(mr, studlab = original.labels[ma$subset], pch = seq_len(nrow(dat)))
  expect_identical(captured$result$slab, original.labels[original.rows])
  expect_identical(captured$args$pch, selected.rows)

  numeric.subset <- suppressWarnings(
    metareg(ma, ~ bubble_dose + bubble_region, subset = which(backend.subset)))
  bubble(numeric.subset, studlab = TRUE)
  expect_identical(captured$result$slab, mr$data$.studlab[rows])

  mr$data$.studlab <- NULL
  bubble(mr, studlab = TRUE)
  expect_identical(captured$result$slab, dat$study[original.rows])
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

test_that("single-outcome references use the original scale regardless of backtransformation", {
  captured <- local_bubble_regplot_capture()
  mr <- local_bubble_regplot_fit(sm = "PLOGIT", null.effect = qlogis(.2))
  bubble(mr)
  expect_equal(captured$args$refline, qlogis(.2))
  bubble(mr, backtransf = TRUE, ref = .4)
  expect_equal(captured$args$refline, qlogis(.4))
  bubble(mr, backtransf = FALSE, ref = .4)
  expect_equal(captured$args$refline, qlogis(.4))

  dat <- local_bubble_regplot_data()
  ma <- metacor(seq(.1, .6, length.out = 18), rep(100, 18),
                 data = dat, sm = "ZCOR", null.effect = .2)
  mr <- metareg(ma, ~ bubble_dose + bubble_region)
  bubble(mr, backtransf = FALSE)
  expect_equal(captured$args$refline, atanh(.2))
  bubble(mr, backtransf = TRUE, ref = .4)
  expect_equal(captured$args$refline, atanh(.4))
  bubble(mr, backtransf = FALSE, ref = .4)
  expect_equal(captured$args$refline, atanh(.4))
  bubble(mr, ref = NA)
  expect_true(is.na(captured$args$refline))
})

test_that("bubble transforms original-scale ylim for exponential tick labels", {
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

test_that("bubble accepts original-scale proportion limits and ticks", {
  dat <- data.frame(event = c(1, 4, 8, 12, 20, 30), n = rep(100, 6), x = 1:6)
  ma <- metaprop(event, n, data = dat, method = "Inverse")
  mr <- metareg(ma, ~ x)
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  ticks <- c(.02, .27)

  expect_invisible(bubble(mr))
  expect_invisible(bubble(mr, ylim = ticks, yaxs = "i"))
  expect_equal(captured$args$ylim, qlogis(ticks))
  expect_equal(unname(graphics::par("usr")[3:4]), qlogis(ticks))
  expect_invisible(bubble(mr, at = ticks))
  expect_equal(captured$args$at, qlogis(ticks))
  expect_equal(captured$args$atransf(captured$args$at), ticks)
  expect_equal(captured$result$yi, as.numeric(mr$yi))
  expect_invisible(bubble(mr, pscale = 100, ylim = 100 * ticks, at = 100 * ticks))
  expect_equal(captured$args$ylim, qlogis(ticks))
  expect_equal(captured$args$at, qlogis(ticks))
  expect_equal(captured$args$atransf(captured$args$at), 100 * ticks)
})

test_that("bubble converts non-exponential limits and ticks using the axis transformation", {
  captured <- local_bubble_regplot_capture()
  forwards <- list(PLOGIT = qlogis, ZCOR = atanh,
                   PAS = function(z) asin(sqrt(z)),
                   PFT = function(z) asin(sqrt(z)), IRS = sqrt, IRFT = sqrt,
                   PRAW = I, IR = I, RD = I, IRD = I, COR = I, MD = I)
  values <- c(.02, .1, .27)
  for (measure in names(forwards)) {
    mr <- local_bubble_regplot_fit(sm = measure)
    for (factor in c(1, 100)) {
      scale <- 1
      options <- list()
      if (measure %in% c("PLOGIT", "PAS", "PFT", "PRAW", "RD")) {
        scale <- factor
        options <- list(pscale = scale)
      }
      else if (measure %in% c("IRS", "IRFT", "IR", "IRD")) {
        scale <- factor
        options <- list(irscale = scale)
      }
      displayed <- scale * values
      expected <- forwards[[measure]](values)
      do.call(bubble, c(list(x = mr, at = displayed, ylim = range(displayed)), options))
      expect_equal(captured$args$at, expected, info = measure)
      expect_equal(captured$args$ylim, expected[c(1, 3)], info = measure)
      expect_equal(captured$args$atransf(captured$args$at), displayed, info = measure)
      expect_identical(captured$x, mr)
      do.call(bubble, c(list(x = mr, ylim = rev(range(displayed))), options))
      expect_equal(captured$args$ylim, rev(expected[c(1, 3)]), info = measure)
      do.call(bubble, c(list(x = mr, backtransf = FALSE, at = values,
                            ylim = range(values)), options))
      expect_equal(captured$args$at, values)
      expect_equal(captured$args$ylim, range(values))
    }
  }
})

test_that("bubble validates non-exponential axis inputs and preserves explicit transformations", {
  mr <- local_bubble_regplot_fit(sm = "PLOGIT")
  captured <- local_bubble_regplot_capture()
  for (value in list(c(0, .2), c(.1, 1), c(.1, Inf), c(.1, NA_real_),
                     NULL, .1, c(.1, .2, .3), matrix(c(.1, .2)), c(".1", ".2")))
    expect_error(bubble(mr, ylim = value), "ylim", fixed = TRUE)
  for (value in list(c(0, .2), c(.1, 1), Inf, NA_real_, ".1", matrix(.1), 1i))
    expect_error(bubble(mr, at = value), "at", fixed = TRUE)
  bubble(mr, at = NULL)
  expect_null(captured$args$at)
  bubble(mr, at = numeric())
  expect_identical(captured$args$at, numeric())
  for (explicit in list(FALSE, function(z) plogis(z))) {
    bubble(mr, atransf = explicit, at = c(-2, 0), ylim = c(-3, 1), pscale = 100)
    expect_identical(captured$args$atransf, explicit)
    expect_equal(captured$args$at, c(-2, 0))
    expect_equal(captured$args$ylim, c(-3, 1))
  }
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

test_that("bubble automatically backtransforms Fisher z tick labels", {
  dat <- local_bubble_regplot_data()
  ma <- metacor(seq(.1, .6, length.out = 18), rep(100, 18),
                data = dat, studlab = study, sm = "ZCOR", null.effect = .2)
  mr <- metareg(ma, ~ bubble_dose + bubble_region)
  captured <- local_bubble_regplot_capture()

  expect_silent(bubble(mr))
  expect_silent(bubble(mr, backtransf = TRUE))
  expect_equal(captured$args$atransf(c(-1, 0, 1)), tanh(c(-1, 0, 1)))
  expect_identical(captured$args$ylab, "Correlation")
  expect_false("transf" %in% names(captured$args))
  expect_equal(captured$args$refline, atanh(.2))
  expect_silent(bubble(mr, backtransf = FALSE))
  custom <- function(z) tanh(z)
  expect_silent(bubble(mr, backtransf = TRUE, atransf = custom))
  expect_identical(captured$args$atransf, custom)
})

test_that("bubble converts stored nulls and inherits automatic tick scaling", {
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
    expect_equal(captured$args$atransf(c(-4, -2)),
                 scale.value * exp(c(-4, -2)))
    expect_identical(captured$args$ylab,
                     if (i == 2) "Events per 100 observations" else
                       "Events per 1000 person-years")
    expect_silent(do.call(bubble, c(list(x = mr, backtransf = TRUE),
                                    setNames(list(scale.value), scale.name))))
    expect_false(any(c("pscale", "irscale") %in% names(captured$args)))
    expect_equal(captured$args$atransf(c(-4, -2)),
                 scale.value * exp(c(-4, -2)))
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

test_that("bubble supports all built-in tick-label backtransformations", {
  captured <- local_bubble_regplot_capture()
  z <- c(.1, .3, .5)
  inverses <- list(OR = exp, RR = exp, HR = exp, IRR = exp, ROM = exp,
                   DOR = exp, PLN = function(z) pmin(1, exp(z)),
                   IRLN = exp, MLN = exp,
                   ZCOR = tanh, PLOGIT = plogis,
                   PAS = function(z) sin(z)^2, PFT = function(z) sin(z)^2,
                   IRS = function(z) z^2, IRFT = function(z) z^2,
                   VE = function(z) 100 * (1 - exp(z)),
                   PRAW = I, IR = I, COR = I, MRAW = I,
                   RD = I, IRD = I, MD = I, SMD = I)
  for (measure in names(inverses)) {
    mr <- local_bubble_regplot_fit(sm = measure)
    original <- mr
    expect_silent(bubble(mr, backtransf = TRUE))
    expect_equal(captured$args$atransf(z), inverses[[measure]](z), info = measure)
    expect_identical(captured$x, original)
    expect_identical(mr, original)
    bubble(mr, backtransf = FALSE, ref = .2, at = z, ylim = c(.1, .5))
    expect_identical(captured$args$atransf, FALSE)
    if (meta:::is_single(measure))
      expect_equal(captured$args$refline, transf(.2, measure), info = measure)
    else
      expect_equal(captured$args$refline, .2, info = measure)
    expect_equal(captured$args$at, z)
    expect_equal(captured$args$ylim, c(.1, .5))
  }
})

test_that("bubble scales automatic labels and exponential coordinates consistently", {
  captured <- local_bubble_regplot_capture()
  for (measure in c("PLOGIT", "PLN", "PRAW", "PAS", "PFT", "RD",
                     "IR", "IRLN", "IRS", "IRFT", "IRD")) {
    mr <- local_bubble_regplot_fit(sm = measure)
    if (measure %in% c("IR", "IRLN", "IRS", "IRFT", "IRD"))
      scale.name <- "irscale"
    else
      scale.name <- "pscale"
    scale <- 100
    call <- c(list(x = mr, backtransf = TRUE),
              setNames(list(scale), scale.name))
    do.call(bubble, call)
    sm.axis <- measure
    if (sm.axis == "PFT")
      sm.axis <- "PAS"
    else if (sm.axis == "IRFT")
      sm.axis <- "IRS"
    expect_equal(captured$args$atransf(c(.1, .3)),
                 scale * backtransf(c(.1, .3), sm.axis), info = measure)
    expect_false(any(c("pscale", "irscale", "irunit") %in% names(captured$args)))
    if (measure %in% c("PLN", "IRLN")) {
      do.call(bubble, c(call, list(at = c(1, 10, 20), ylim = c(1, 20), ref = .1)))
      expect_equal(captured$args$at, log(c(.01, .1, .2)))
      expect_equal(captured$args$ylim, log(c(.01, .2)))
      expect_equal(captured$args$atransf(captured$args$at), c(1, 10, 20))
      expect_equal(captured$args$refline, log(.1))
    }
    do.call(bubble, c(call, list(atransf = exp, at = c(.1, .2),
                                ylim = c(.1, .2), ref = .1)))
    expect_identical(captured$args$atransf, exp)
    expect_equal(captured$args$at, log(c(.1, .2)))
    expect_equal(captured$args$ylim, log(c(.1, .2)))
    expect_equal(captured$args$refline, log(.1))
  }
})

test_that("bubble uses denominator-free Freeman-Tukey axes and references", {
  dat <- local_bubble_regplot_data()
  models <- list(
    metaprop(5:22, seq(50, 220, by = 10), data = dat, sm = "PFT",
              method = "Inverse", method.tau = "DL", null.effect = .2),
    metarate(5:22, seq(100, 1800, by = 100), data = dat, sm = "IRFT",
              method.tau = "DL", null.effect = .2))
  captured <- local_bubble_regplot_capture(draw = TRUE)
  forest.ref <- NULL
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      args <- list(...)
      forest.ref <<- args$ref
      do.call(draw, args)
    }, .package = "meta")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (ma in models) {
    mr <- metareg(ma, ~ bubble_dose + bubble_region)
    original <- mr
    if (ma$sm == "PFT") {
      inverse <- function(z) sin(z)^2
      forward <- function(z) asin(sqrt(z))
      harmonic <- "n.harmonic.mean"
    }
    else {
      inverse <- function(z) z^2
      forward <- sqrt
      harmonic <- "t.harmonic.mean"
    }
    expect_invisible(bubble(mr, backtransf = TRUE, prediction = TRUE))
    expect_equal(captured$args$atransf(c(.1, .3)), inverse(c(.1, .3)))
    expect_equal(captured$args$refline, forward(.2))
    expect_equal(captured$result$yi, as.numeric(mr$yi))
    changed <- mr
    changed$.meta$x[[harmonic]] <- 10000
    bubble(changed, backtransf = TRUE, ref = .1)
    expect_equal(captured$args$atransf(c(.1, .3)), inverse(c(.1, .3)))
    expect_equal(captured$args$refline, forward(.1))
    bubble(mr, backtransf = FALSE, ref = .1)
    expected.ref <- transf(.1, ma$sm, n = ma$n.harmonic.mean,
                           time = ma$t.harmonic.mean)
    expect_equal(captured$args$refline, expected.ref)
    bubble(mr, atransf = inverse, ref = .1)
    expect_identical(captured$args$atransf, inverse)
    expect_equal(captured$args$refline, expected.ref)
    forest(ma, backtransf = FALSE, ref = .1)
    expect_equal(captured$args$refline, forest.ref)
    expect_identical(mr, original)
  }
})

test_that("custom bubble inverses require a forward transformation for supplied coordinates", {
  dat <- data.frame(md = c(-1, -.5, 0, .5, 1), se = rep(.2, 5), x = 1:5)
  ma <- metagen(md, se, sm = "Unknown", func.backtransf = "plogis",
                 data = dat, method.tau = "DL")
  mr <- metareg(ma, ~ x)
  original <- mr
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  expect_invisible(bubble(mr))
  expect_equal(captured$args$atransf(c(-1, 0, 1)), plogis(c(-1, 0, 1)))
  n <- length(captured$calls)
  expect_error(bubble(mr, ylim = c(.2, .8)),
               "Cannot convert 'ylim'.*no 'func.transf'.*rerun.*meta-analysis.*'atransf'")
  expect_error(bubble(mr, at = c(.2, .5, .8)),
               "Cannot convert 'at'.*no 'func.transf'.*rerun.*meta-analysis.*'atransf'")
  expect_error(bubble(mr, ylim = c(.2, .8), at = c(.2, .5, .8)),
               "Cannot convert 'ylim'", fixed = TRUE)
  expect_length(captured$calls, n)
  expect_invisible(bubble(mr, at = NULL))
  expect_null(captured$args$at)
  expect_invisible(bubble(mr, at = numeric()))
  expect_identical(captured$args$at, numeric())
  expect_invisible(bubble(mr, backtransf = FALSE, ylim = c(-2, 2), at = c(-1, 0, 1)))
  expect_identical(captured$args$atransf, FALSE)
  expect_equal(captured$args$ylim, c(-2, 2))
  expect_equal(captured$args$at, c(-1, 0, 1))
  for (back in c(FALSE, TRUE)) {
    expect_invisible(bubble(mr, backtransf = back, atransf = plogis,
                            ylim = c(-2, 2), at = c(-1, 0, 1)))
    expect_identical(captured$args$atransf, plogis)
    expect_equal(captured$args$ylim, c(-2, 2))
    expect_equal(captured$args$at, c(-1, 0, 1))
  }
  expect_invisible(bubble(mr, atransf = exp, ylim = c(.2, .8), at = c(.2, .5, .8)))
  expect_equal(captured$args$ylim, log(c(.2, .8)))
  expect_equal(captured$args$at, log(c(.2, .5, .8)))
  expect_identical(mr, original)

  ma <- metagen(md, se, sm = "Unknown", data = dat, method.tau = "DL",
                 transf = TRUE, func.transf = "qlogis", func.backtransf = "plogis")
  mr <- metareg(ma, ~ x)
  expect_invisible(bubble(mr, ylim = c(.2, .8), at = c(.2, .5, .8), yaxs = "i"))
  expect_equal(captured$args$ylim, qlogis(c(.2, .8)))
  expect_equal(captured$args$at, qlogis(c(.2, .5, .8)))
  expect_equal(captured$args$atransf(captured$args$at), c(.2, .5, .8))
  expect_equal(unname(graphics::par("usr")[3:4]), qlogis(c(.2, .8)))
})

test_that("the extracted axis converter distinguishes built-in and custom inverses", {
  for (fbt in list(NULL, "", NA_character_)) {
    ma <- list(sm = "PLOGIT", func.backtransf = fbt, func.transf = NULL)
    expect_equal(meta:::axis_forward(c(.2, .8), "ylim", FALSE, 1, "PLOGIT", ma, TRUE),
                 qlogis(c(.2, .8)))
  }
  ma <- list(sm = "Unknown", func.backtransf = "plogis", func.transf = NULL)
  expect_identical(meta:::axis_forward(numeric(), "at", FALSE, 1, "Unknown", ma, TRUE),
                   numeric())
  ma$sm <- "PLOGIT"
  expect_error(meta:::axis_forward(.2, "at", FALSE, 1, "PLOGIT", ma, TRUE),
               "no 'func.transf'", fixed = TRUE)
  for (fbt in list("exp", exp)) {
    mr <- local_bubble_regplot_fit(sm = "Unknown", func.backtransf = "exp")
    mr$.meta$x$func.backtransf <- fbt
    captured <- local_bubble_regplot_capture()
    expect_silent(bubble(mr, ylim = c(.2, .8), at = c(.2, .5, .8)))
    expect_equal(captured$args$ylim, log(c(.2, .8)))
    expect_equal(captured$args$at, log(c(.2, .5, .8)))
  }
})

test_that("bubble honours custom inverse arguments and explicit atransf with targs", {
  mr <- local_bubble_regplot_fit(sm = "PLOGIT")
  mr$.meta$x$func.backtransf <- function(z, offset) plogis(z - offset)
  mr$.meta$x$args.backtransf <- list(offset = 2)
  mr$.meta$x$func.transf <- function(z, offset) qlogis(z) + offset
  mr$.meta$x$args.transf <- list(offset = 2)
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  bubble(mr, pscale = 100, ref = .2)
  expect_equal(captured$args$atransf(c(-1, 0, 1)), 100 * plogis(c(-1, 0, 1) - 2))
  expect_equal(captured$args$refline, qlogis(.2) + 2)
  bubble(mr, pscale = 100, at = c(20, 40), ylim = c(20, 40))
  expect_equal(captured$args$at, qlogis(c(.2, .4)) + 2)
  expect_equal(captured$args$ylim, qlogis(c(.2, .4)) + 2)
  expect_equal(captured$args$atransf(captured$args$at), c(20, 40))
  custom <- function(z, targs) targs$scale * plogis(z)
  for (back in c(FALSE, TRUE)) {
    bubble(mr, backtransf = back, pscale = 1000, atransf = custom,
           targs = list(scale = 10), ylab = "Custom scale", ref = .2)
    expect_identical(captured$args$atransf, custom)
    expect_identical(captured$args$targs, list(scale = 10))
    expect_equal(captured$args$atransf(c(-1, 0, 1), captured$args$targs),
                 10 * plogis(c(-1, 0, 1)))
    expect_identical(captured$args$ylab, "Custom scale")
    expect_equal(captured$args$refline, qlogis(.2) + 2)
    expect_equal(captured$result$yi, as.numeric(mr$yi))
  }
})

test_that("bubble inherits and overrides the rate unit without converting rates", {
  dat <- local_bubble_regplot_data()
  ma <- metarate(5:22, rep(1000, 18), data = dat, sm = "IRLN",
                 irscale = 1000, irunit = "person-days", method.tau = "DL")
  mr <- metareg(ma, ~ bubble_dose + bubble_region)
  captured <- local_bubble_regplot_capture()
  bubble(mr)
  expect_identical(captured$args$ylab, "Events per 1000 person-days")
  bubble(mr, irunit = "person-hours")
  expect_identical(captured$args$ylab, "Events per 1000 person-hours")
  expect_equal(captured$args$atransf(c(-4, -2)), 1000 * exp(c(-4, -2)))
  expect_false("irunit" %in% names(captured$args))
  expect_identical(mr$.meta$x$irunit, "person-days")
  for (value in list(42, "", NA_character_, NA, NULL)) {
    expect_silent(bubble(mr, irunit = value))
    expect_false("irunit" %in% names(captured$args))
    expect_equal(captured$args$atransf(-2), 1000 * exp(-2))
  }
  for (value in list(character(), c("days", "years"), list("days")))
    expect_error(bubble(mr, irunit = value), "irunit", fixed = TRUE)
})

for (scale.name in c("pscale", "irscale")) {
  test_that(paste("bubble validates finite scalar numeric", scale.name), {
    mr <- local_bubble_regplot_fit()
    captured <- local_bubble_regplot_capture()
    for (value in list(NA_real_, NaN, numeric(), c(1, 2), "100", TRUE, 1i))
      expect_error(do.call(bubble, c(list(x = mr), setNames(list(value), scale.name))))
    for (value in c(Inf, -Inf))
      expect_error(do.call(bubble, c(list(x = mr), setNames(list(value), scale.name))),
                   paste0("Infinite values not allowed in argument '", scale.name, "'."),
                   fixed = TRUE)
    expect_length(captured$calls, 0)
  })

  test_that(paste("bubble accepts finite scaling values and NULL for", scale.name), {
    if (scale.name == "pscale")
      measure <- "PLOGIT"
    else
      measure <- "IRLN"
    mr <- local_bubble_regplot_fit(sm = measure)
    captured <- local_bubble_regplot_capture()
    for (value in list(.5, 0, -1, NULL)) {
      expect_silent(do.call(bubble, c(list(x = mr), setNames(list(value), scale.name))))
      if (is.null(value))
        value <- 1
      expect_equal(captured$args$atransf(.2), value * backtransf(.2, measure))
      expect_false(scale.name %in% names(captured$args))
    }
  })
}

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
                        atransf = exp, psize = "seinv", plim = c(.5, 3),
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

test_that("automatic bubble ticks stay inside built-in transformation domains", {
  dat <- data.frame(x = 1:5)
  models <- list(
    IRS = metarate(c(0, 1, 2, 5, 10), rep(100, 5), data = dat,
                   sm = "IRS", method.tau = "DL"),
    IRFT = metarate(c(0, 1, 2, 5, 10), rep(100, 5), data = dat,
                    sm = "IRFT", method.tau = "DL"),
    IR = metarate(c(0, 1, 2, 5, 10), rep(100, 5), data = dat,
                  sm = "IR", method.tau = "DL"),
    PRAW = metaprop(c(0, 1, 2, 10, 20), rep(50, 5), data = dat,
                    sm = "PRAW", method = "Inverse", method.tau = "DL"),
    PAS = metaprop(c(0, 1, 2, 48, 50), rep(50, 5), data = dat,
                   sm = "PAS", method = "Inverse", method.tau = "DL"),
    PFT = metaprop(c(0, 1, 2, 48, 50), rep(50, 5), data = dat,
                   sm = "PFT", method = "Inverse", method.tau = "DL"),
    PLN = metaprop(c(1, 40, 45, 49, 50), rep(50, 5), data = dat,
                   sm = "PLN", method = "Inverse", method.tau = "DL"))
  observed <- NULL
  draw.axis <- function(side, ...) {
    if (side == 2 && graphics::par("yaxt") != "n")
      observed <<- list(...)
    graphics::axis(side, ...)
  }
  testthat::local_mocked_bindings(axis = draw.axis, .package = "meta")
  testthat::local_mocked_bindings(axis = draw.axis, .package = "metafor")
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  graphics::par(yaxt = "s")

  for (measure in names(models)) {
    mr <- metareg(models[[measure]], ~ x)
    limits <- switch(measure, PLN = c(-Inf, 0), PRAW = c(0, 1),
                     PAS = c(0, pi / 2), PFT = c(0, pi / 2), c(0, Inf))
    for (prediction in c(FALSE, TRUE)) {
      for (scale in c(1, 100)) {
        observed <- NULL
        result <- withVisible(bubble(mr, prediction = prediction, digits = 4L,
                                     pscale = scale, irscale = scale,
                                     col = "red", bg = "yellow", lwd = 5,
                                     col.axis = "navy", cex.axis = .8, las = 1,
                                     legend = TRUE))
        axis <- observed
        range <- graphics::par("usr")
        expect_false(result$visible)
        expect_s3_class(result$value, "regplot")
        expect_true(all(axis$at >= limits[1] & axis$at <= limits[2]), info = measure)
        expect_gt(length(axis$at), 0)
        expect_equal(anyDuplicated(as.character(axis$labels)), 0, info = measure)
        expect_identical(axis$col.axis, "navy")
        expect_equal(axis$cex.axis, .8)
        expect_equal(axis$las, 1)
        expect_null(axis[["col"]])
        expect_null(axis[["lwd"]])
        expect_null(axis[["lty"]])
        expect_null(axis[["bg"]])
        expect_identical(graphics::par("yaxt"), "s")
        native <- do.call(metafor::regplot, c(list(x = mr), captured$args))
        expect_equal(result$value, native)
        expect_equal(graphics::par("usr"), range)
        expected <- observed$at[observed$at >= limits[1] & observed$at <= limits[2]]
        expect_equal(axis$at, expected)
        expect_identical(as.character(axis$labels), formatC(
          vapply(expected, captured$args$atransf, numeric(1)),
          digits = 4L, format = "f", drop0trailing = TRUE))
      }
    }
  }
})

test_that("bubble domain handling preserves explicit ticks and transformation overrides", {
  dat <- data.frame(x = 1:5)
  ma <- metarate(c(0, 1, 2, 5, 10), rep(100, 5), data = dat,
                 sm = "IRS", method.tau = "DL")
  mr <- metareg(ma, ~ x)
  calls <- list()
  draw.axis <- function(side, ...) {
    if (side == 2 && graphics::par("yaxt") != "n")
      calls[[length(calls) + 1L]] <<- list(...)
    graphics::axis(side, ...)
  }
  testthat::local_mocked_bindings(axis = draw.axis, .package = "meta")
  testthat::local_mocked_bindings(axis = draw.axis, .package = "metafor")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  graphics::par(yaxt = "s")

  expect_invisible(bubble(mr, at = c(0, .01, .04)))
  expect_equal(calls[[length(calls)]]$at, c(0, .1, .2))
  expect_invisible(bubble(mr, backtransf = FALSE))
  expect_true(any(calls[[length(calls)]]$at < 0))
  expect_invisible(bubble(mr, atransf = I))
  expect_true(any(calls[[length(calls)]]$at < 0))
  custom <- mr
  custom$.meta$x$func.backtransf <- "identity"
  expect_invisible(bubble(custom))
  expect_true(any(calls[[length(calls)]]$at < 0))
  graphics::par(yaxt = "n")
  n <- length(calls)
  expect_invisible(bubble(mr))
  expect_length(calls, n)
  expect_identical(graphics::par("yaxt"), "n")
  graphics::par(yaxt = "s")
  testthat::local_mocked_bindings(regplot = function(...) stop("Plot failed"),
                                 .package = "meta")
  expect_error(bubble(mr), "Plot failed", fixed = TRUE)
  expect_identical(graphics::par("yaxt"), "s")
})

test_that("vaccine-efficacy bubble plots retain log vaccine-ratio coordinates", {
  data("Olkin1995", package = "meta")
  ma <- metabin(ev.exp, n.exp, ev.cont, n.cont,
                 data = Olkin1995[1:10, ], sm = "VE")
  mr <- metareg(ma, ~ year)
  original <- mr
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  cases <- list(list(), list(ylim = c(0, 80)), list(at = c(0, 40, 70)),
                 list(ylim = c(0, 80), at = c(0, 40, 70)),
                 list(ylim = c(80, 0), at = c(70, 40, 0), ref = 50),
                 list(ylim = c(-100, 90), at = c(-50, 0, 50, 80), ref = -20))
  for (back in c(FALSE, TRUE)) {
    for (options in cases) {
      if (!back && "ylim" %in% names(options))
        options$ylim <- sort(options$ylim)
      result <- withVisible(do.call(bubble, c(list(x = mr, backtransf = back,
                                                   yaxs = "i"), options)))
      expect_false(result$visible)
      expect_s3_class(result$value, "regplot")
      if (back) {
        expect_true(is.function(captured$args$atransf))
        expect_equal(captured$args$atransf(c(-1, 0, 1)), logVR2VE(c(-1, 0, 1)))
        expect_identical(captured$args$ylab, "Vaccine Eff.")
      }
      else {
        expect_identical(captured$args$atransf, FALSE)
        expect_identical(captured$args$ylab, "Log Vaccine Ratio")
      }
      if ("ylim" %in% names(options)) {
        expected <- options$ylim
        if (back)
          expected <- sort(VE2logVR(expected))
        expect_equal(captured$args$ylim, expected)
        expect_equal(unname(graphics::par("usr")[3:4]), expected)
      }
      if ("at" %in% names(options)) {
        if (back) {
          expect_equal(captured$args$at, VE2logVR(options$at))
          expect_equal(captured$args$atransf(captured$args$at), options$at)
        }
        else
          expect_equal(captured$args$at, options$at)
      }
      if ("ref" %in% names(options)) {
        if (back)
          expect_equal(captured$args$refline, VE2logVR(options$ref))
        else
          expect_equal(captured$args$refline, options$ref)
      }
      else
        expect_equal(captured$args$refline, ma$null.effect)
      if (back || !("ylim" %in% names(options)))
        expect_lt(graphics::par("usr")[3], graphics::par("usr")[4])
      expect_equal(result$value$yi, as.numeric(mr$yi))
    }
  }
  bubble(mr, ref = 50)
  expect_equal(captured$args$refline, VE2logVR(50))
  expect_equal(captured$args$atransf(captured$args$refline), 50)
  expect_error(bubble(mr, ylim = c(0, 100)), "ylim", fixed = TRUE)
  expect_error(bubble(mr, at = c(0, 100)), "at", fixed = TRUE)
  ticks <- c(0, 40, 70)
  bubble(mr, atransf = logVR2VE, ylab = "Vaccine efficacy (%)",
         at = VE2logVR(ticks), ref = VE2logVR(50))
  expect_identical(captured$args$atransf, logVR2VE)
  expect_equal(captured$args$at, VE2logVR(ticks))
  expect_equal(captured$args$atransf(captured$args$at), ticks)
  expect_equal(captured$args$refline, VE2logVR(50))
  expect_identical(mr, original)
  generic <- local_bubble_regplot_fit(sm = "VE", null.effect = VE2logVR(50))
  bubble(generic)
  expect_equal(captured$args$refline, VE2logVR(50))
  expect_equal(captured$args$atransf(captured$args$refline), 50)
})

test_that("ASD and IRSD bubble plots retain their difference scales", {
  dat <- data.frame(x = 1:5)
  models <- list(
    metainc(1:5, rep(10, 5), 2:6, rep(10, 5), sm = "IRSD", data = dat,
             method.tau = "DL"),
    metabin(1:5, rep(10, 5), 2:6, rep(10, 5), sm = "ASD", data = dat,
             method.tau = "DL"))
  captured <- local_bubble_regplot_capture(draw = TRUE)
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (ma in models) {
    mr <- metareg(ma, ~ x)
    original <- mr
    expect_silent(baseline <- withVisible(bubble(mr)))
    args <- captured$args
    expect_identical(args$atransf, FALSE)
    expect_identical(args$ylab, meta:::xlab_meta(ma$sm, FALSE))
    expect_silent(result <- withVisible(bubble(mr, backtransf = FALSE)))
    expect_identical(result, baseline)
    expect_identical(captured$args, args)
    expect_warning(result <- withVisible(bubble(mr, backtransf = TRUE)),
                   paste0("Argument 'backtransf = TRUE' is ignored for '", ma$sm,
                          "'; no unique back-transformation is available."),
                   fixed = TRUE)
    expect_identical(result, baseline)
    expect_identical(captured$args, args)
    expect_warning(bubble(mr, backtransf = TRUE, ylim = c(-.5, .5),
                           at = c(-.2, 0, .2), ref = -.1,
                           pscale = 100, irscale = 1000),
                   "backtransf = TRUE", fixed = TRUE)
    expect_identical(captured$args$atransf, FALSE)
    expect_equal(captured$args$ylim, c(-.5, .5))
    expect_equal(captured$args$at, c(-.2, 0, .2))
    expect_equal(captured$args$refline, -.1)
    expect_identical(captured$args$ylab, args$ylab)
    expect_silent(bubble(mr, backtransf = TRUE, atransf = I,
                         ylab = "Custom difference", at = c(-.2, 0, .2)))
    expect_identical(captured$args$atransf, I)
    expect_identical(captured$args$ylab, "Custom difference")
    expect_equal(captured$args$at, c(-.2, 0, .2))
    expect_identical(mr, original)
    custom <- mr
    custom$.meta$x$func.backtransf <- "identity"
    expect_silent(bubble(custom, backtransf = TRUE, ylab = "Custom difference"))
    expect_equal(captured$args$atransf(c(-.2, 0, .2)), c(-.2, 0, .2))
  }
})
