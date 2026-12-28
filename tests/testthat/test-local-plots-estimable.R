capture_estimable_plot <- function(x, draw, ...) {
  observed <- list(points = list(), text = list())
  points <- graphics::points
  text <- graphics::text
  testthat::local_mocked_bindings(
    points = function(x, y, ...) {
      observed$points[[length(observed$points) + 1L]] <<-
        c(list(x = x, y = y), list(...))
      points(x, y, ...)
    },
    text = function(x, y, labels = NULL, ...) {
      observed$text[[length(observed$text) + 1L]] <<-
        c(list(x = x, y = y, labels = labels), list(...))
      text(x, y, labels = labels, ...)
    }, .package = "meta")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  observed$result <- draw(x, ...)
  observed
}

test_that("funnel axes and plotting vectors use the same estimable studies", {
  dat <- data.frame(event.e = c(5, 0, 8, 12, 16, 20),
                    event.c = c(3, 4, 6, 9, 13, 17),
                    n.e = seq(100, 150, 10), n.c = seq(200, 250, 10),
                    label = LETTERS[1:6])
  x <- metabin(event.e, n.e, event.c, n.c, data = dat, studlab = label,
                method = "Inverse", method.tau = "DL", incr = 0,
                exclude = label == "D")
  original <- x
  selected <- c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE)
  pch <- 1:6
  col <- grDevices::rainbow(6)
  cex <- seq(0.6, 1.1, 0.1)
  for (yaxis in c("se", "invse", "invvar", "size", "invsqrtsize", "ess")) {
    expect_warning(observed <- capture_estimable_plot(
      x, funnel, yaxis = yaxis, pch = pch, col = col, bg = rev(col),
      cex = cex, studlab = TRUE),
      "Funnel plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
    weight <- switch(yaxis,
      se = x$seTE,
      invse = 1 / x$seTE,
      invvar = 1 / x$seTE^2,
      size = floor(x$n.e) + floor(x$n.c),
      invsqrtsize = 1 / sqrt(floor(x$n.e) + floor(x$n.c)),
      ess = 1 / sqrt(4 * floor(x$n.e) * floor(x$n.c) /
                       (floor(x$n.e) + floor(x$n.c))))
    expect_equal(observed$result$xvals, exp(x$TE[selected]))
    expect_equal(observed$result$yvals, weight[selected])
    expect_identical(observed$points[[1]]$pch, pch[selected])
    expect_identical(observed$points[[1]]$col, col[selected])
    expect_identical(observed$points[[1]]$bg, rev(col)[selected])
    expect_equal(observed$points[[1]]$cex, cex[selected])
    expect_identical(observed$text[[1]]$labels, x$studlab[selected])
    expect_false(anyNA(observed$text[[1]]$cex))
  }
  expect_identical(x, original)
})

test_that("Baujat labels and styles stay aligned without changing label controls", {
  dat <- data.frame(cor = c(0.1, 1, 0.2, 0.3, 0.4, 0.5),
                    n = seq(20, 45, 5), label = LETTERS[1:6])
  x <- metacor(cor, n, data = dat, studlab = label, method.tau = "DL",
                exclude = label == "D")
  original <- x
  selected <- c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE)
  pch <- 1:6
  col <- grDevices::rainbow(6)
  cex <- seq(0.6, 1.1, 0.1)
  pos <- rep(1:4, length.out = 6)
  expect_warning(observed <- capture_estimable_plot(
    x, baujat, pch = pch, cex = cex, col = col, bg = rev(col),
    pos.studlab = pos),
    "Baujat plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_identical(observed$result$studlab, x$studlab[selected])
  expect_identical(observed$points[[1]]$pch, pch[selected])
  expect_identical(observed$points[[1]]$col, col[selected])
  expect_identical(observed$points[[1]]$bg, rev(col)[selected])
  expect_equal(observed$points[[1]]$cex, cex[selected])
  expect_identical(observed$text[[1]]$labels, x$studlab[selected])
  expect_equal(observed$text[[1]]$cex, 0.8)
  expect_equal(observed$text[[1]]$pos, pos[selected])

  expect_warning(threshold <- capture_estimable_plot(x, baujat, studlab = 1e6),
                 "Baujat plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_true(all(threshold$text[[1]]$labels == ""))
  expect_identical(threshold$result$studlab, x$studlab[selected])

  complete <- update(x, subset = selected)
  for (studlab in c(TRUE, FALSE)) {
    expect_no_condition(reference <- capture_estimable_plot(
      complete, baujat, studlab = studlab))
    expect_identical(reference$result$studlab, complete$studlab)
    expect_equal(reference$result$x, observed$result$x)
    expect_equal(reference$result$y, observed$result$y)
  }
  expect_identical(x, original)
})

test_that("radial plot points and text retain their study-specific styles", {
  dat <- data.frame(cor = c(0.1, 1, 0.2, 0.3, 0.4, 0.5),
                    n = seq(20, 45, 5), label = LETTERS[1:6])
  x <- metacor(cor, n, data = dat, studlab = label, method.tau = "DL",
                exclude = label == "D")
  original <- x
  selected <- c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE)
  col <- grDevices::rainbow(6)
  cex <- c(0.7, 1.1)
  expect_warning(observed <- capture_estimable_plot(
    x, radial, pch = 1:6, cex = cex, col = col),
    "Radial plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_equal(observed$points[[1]]$x, 1 / x$seTE[selected])
  expect_equal(observed$points[[1]]$y, x$TE[selected] / x$seTE[selected])
  expect_identical(observed$points[[1]]$pch, (1:6)[selected])
  expect_identical(observed$points[[1]]$col, col[selected])
  expect_equal(observed$points[[1]]$cex, rep(cex, 3)[selected])

  expect_warning(observed <- capture_estimable_plot(
    x, radial, text = x$studlab, cex = cex, col = col),
    "Radial plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
  expect_identical(observed$text[[1]]$labels, x$studlab[selected])
  expect_identical(observed$text[[1]]$col, col[selected])
  expect_equal(observed$text[[1]]$cex, rep(cex, 3)[selected])
  expect_identical(x, original)
})

test_that("diagnostic plots reject wholly inestimable input before drawing", {
  x <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3))
  x$TE[] <- Inf
  for (draw in list(funnel, baujat, radial))
    expect_error(capture_estimable_plot(x, draw), "no studies with estimable effect available.",
                 fixed = TRUE)
})

test_that("L'Abbe plots omit boundary points only when their coordinates are non-finite", {
  x <- metabin(c(4, 0, 6, 8, 10), rep(30, 5),
                c(3, 5, 4, 0, 6), rep(40, 5),
                studlab = LETTERS[1:5], sm = "OR", method = "Inverse",
                incr = 0, exclude = 4)
  original <- x
  expect_no_condition(raw <- capture_estimable_plot(
    x, labbe, backtransf = TRUE, studlab = TRUE))
  expect_equal(raw$points[[1]]$x, c(3, 5, 4, 6) / 40)
  expect_equal(raw$points[[1]]$y, c(4, 0, 6, 10) / 30)
  expect_identical(raw$text[[1]]$labels, LETTERS[c(1, 2, 3, 5)])

  expect_warning(transformed <- capture_estimable_plot(
    x, labbe, backtransf = FALSE, weight = "same", studlab = TRUE,
    pch = 21:23, cex = c(0.7, 0.9, 1.1),
    col = c("red", "blue", "black"), bg = c("gray", "white", "pink"),
    lwd = 1:3, pos.studlab = c(1, 2, 4), cex.studlab = c(0.6, 0.8, 1)),
    "L'Abbe plot: 1 study omitted due to non-finite plotting coordinates",
    fixed = TRUE)
  points <- transformed$points[[1]]
  expect_equal(points$x, qlogis(c(3, 4, 6) / 40))
  expect_equal(points$y, qlogis(c(4, 6, 10) / 30))
  expect_identical(points$pch, c(21L, 23L, 22L))
  expect_equal(points$cex, c(0.7, 1.1, 0.9))
  expect_identical(points$col, c("red", "black", "blue"))
  expect_identical(points$bg, c("gray", "pink", "white"))
  expect_identical(points$lwd, c(1L, 3L, 2L))
  labels <- transformed$text[[1]]
  expect_equal(labels$x, points$x)
  expect_equal(labels$y, points$y)
  expect_identical(labels$labels, LETTERS[c(1, 3, 5)])
  expect_equal(labels$pos, c(1, 4, 2))
  expect_equal(labels$cex, c(0.6, 1, 0.8))
  expect_identical(x, original)
})

test_that("L'Abbe plots handle zero weights and wholly non-finite coordinates", {
  x <- metabin(c(0, 4), c(30, 30), c(2, 0), c(30, 30),
                sm = "OR", method = "Inverse", incr = 0)
  expect_true(all(x$w.common == 0))
  expect_true(all(x$w.random == 0))
  for (weight in c("common", "random")) {
    expect_no_condition(raw <- capture_estimable_plot(
      x, labbe, backtransf = TRUE, common = FALSE, random = FALSE,
      weight = weight, cex = c(0.7, 1.1)))
    expect_equal(raw$points[[1]]$x, c(2, 0) / 30)
    expect_equal(raw$points[[1]]$y, c(0, 4) / 30)
    expect_equal(raw$points[[1]]$cex, c(0.7, 1.1))
  }
  expect_error(capture_estimable_plot(x, labbe, backtransf = FALSE),
               "L'Abbe plot: no studies with finite plotting coordinates",
               fixed = TRUE)
})

test_that("numeric L'Abbe plots keep weights and labels aligned after filtering", {
  x <- c(0.1, 0.2, 0.4, 0.6)
  y <- c(0.12, 0, 0.35, 0.5)
  expect_no_condition(raw <- capture_estimable_plot(
    x, labbe, y = y, sm = "OR", studlab = LETTERS[1:4], weight = 0,
    cex = c(0.7, 1.1)))
  expect_equal(raw$points[[1]]$x, x)
  expect_equal(raw$points[[1]]$y, y)
  expect_equal(raw$points[[1]]$cex, c(0.7, 1.1, 0.7, 1.1))
  expect_identical(raw$text[[1]]$labels, LETTERS[1:4])

  expect_warning(transformed <- capture_estimable_plot(
    x, labbe, y = y, sm = "OR", backtransf = FALSE, weight = c(1, 100, 4),
    pch = 21:23, cex = c(1, 0.8), col = c("red", "blue", "black"),
    bg = c("gray", "white", "pink"), lwd = 1:3, studlab = LETTERS[1:4],
    pos.studlab = c(1, 2, 4), cex.studlab = c(0.6, 0.8, 1)),
    "L'Abbe plot: 1 study omitted due to non-finite plotting coordinates",
    fixed = TRUE)
  keep <- c(1L, 3L, 4L)
  points <- transformed$points[[1]]
  expect_equal(points$x, qlogis(x[keep]))
  expect_equal(points$y, qlogis(y[keep]))
  expect_equal(points$cex, c(2, 4, 1.6))
  expect_identical(points$pch, c(21L, 23L, 21L))
  expect_identical(points$col, c("red", "black", "red"))
  expect_identical(points$bg, c("gray", "pink", "gray"))
  expect_identical(points$lwd, c(1L, 3L, 1L))
  labels <- transformed$text[[1]]
  expect_equal(labels$x, points$x)
  expect_equal(labels$y, points$y)
  expect_identical(labels$labels, LETTERS[keep])
  expect_equal(labels$pos, c(1, 4, 1))
  expect_equal(labels$cex, c(0.6, 1, 0.6))
})

test_that("numeric L'Abbe plots retain finite arcsine boundary coordinates", {
  x <- c(0, 0.25, 1)
  y <- c(0.1, 0.4, 0)
  expect_no_condition(observed <- capture_estimable_plot(
    x, labbe, y = y, sm = "ASD", backtransf = FALSE))
  expect_equal(observed$points[[1]]$x, asin(sqrt(x)))
  expect_equal(observed$points[[1]]$y, asin(sqrt(y)))
  expect_error(capture_estimable_plot(
    c(0, 1), labbe, y = c(0.2, 0.4), sm = "OR", backtransf = FALSE),
    "L'Abbe plot: no studies with finite plotting coordinates", fixed = TRUE)
})

test_that("drapery uses the same studies for limits, curves, and returned data", {
  dat <- data.frame(r = c(0.1, 1, 0.2, 0.3, 0.4, -1),
                    n = c(40, 20, 50, 25, 30, 35),
                    study_colour = grDevices::rainbow(6),
                    label_size = seq(0.6, 1.1, by = 0.1))
  x <- metacor(r, n, data = dat, studlab = LETTERS[1:6],
                 exclude = c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE),
                 method.tau = "DL")
  original <- x
  keep <- c(1L, 4L, 5L)
  reference <- metacor(x$cor[keep], x$n[keep], method.tau = "DL")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  for (type in c("zvalue", "pvalue", "surprisal")) {
    expect_warning(res <- drapery(
      x, type = type, n.grid = 100, labels = "id", subset.labels = c(2, 4, 5),
      col.study = study_colour, lty.study = 1:6, lwd.study = 1:6,
      col.labels = rev(study_colour), cex.labels = label_size, srt.labels = 1:6),
      "Drapery plot: 1 study with a non-estimable effect omitted.", fixed = TRUE)
    expect_identical(res$ID, keep)
    expect_identical(res$studlab, x$studlab[keep])
    expect_identical(res$col.study, dat$study_colour[keep])
    expect_equal(res$lty.study, keep)
    expect_equal(res$lwd.study, keep)
    expect_identical(res$col.labels, rev(dat$study_colour)[keep])
    expect_equal(res$cex.labels, dat$label_size[keep])
    expect_equal(res$srt.labels, keep)
    expect_identical(res$subset.labels, c(FALSE, TRUE, TRUE))
    for (field in c("TE", "seTE", "lower", "upper", "statistic", "pval",
                    "w.common", "w.random"))
      expect_equal(res[[field]], x[[field]][keep])
    expect_equal(attr(res, "xlim"),
                 attr(drapery(reference, type = type, plot = FALSE), "xlim"))
  }
  expect_identical(x, original)
})

test_that("drapery derives finite limits even when retained CI bounds are infinite", {
  x <- metagen(c(0.1, 0.2, 0.4), rep(0.1, 3), method.tau = "DL")
  x$lower[] <- -Inf
  x$upper[] <- Inf
  expect_no_condition(res <- drapery(x, plot = FALSE))
  expect_equal(attr(res, "xlim"), range(x$TE))
  expect_equal(res$lower, x$lower)
  expect_equal(res$upper, x$upper)

  expect_no_condition(res <- drapery(x, plot = FALSE, xlim = c(-1, 1)))
  expect_equal(attr(res, "xlim"), c(-1, 1))
})

test_that("drapery reports when no estimable studies are available", {
  x <- metacor(c(1, -1), c(20, 30))
  expect_error(drapery(x, plot = FALSE),
               "Drapery plot: no studies with estimable effect available.", fixed = TRUE)
})
