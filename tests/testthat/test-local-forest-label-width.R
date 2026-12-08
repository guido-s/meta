forest_label_width_fixture <- function() {
  metagen(c(-0.3, 0.2, 0.5, 0.1), c(0.15, 0.2, 0.25, 0.18),
          studlab = paste("Study", 1:4), method.tau = "DL",
          method.random.ci = "classic", common = TRUE, random = TRUE,
          prediction = FALSE)
}

forest_label_width_measure <- function(x, ..., dimensions = FALSE) {
  args <- modifyList(
    list(x = x, layout = "meta", details = FALSE, backtransf = FALSE,
         leftcols = "studlab", rightcols = c("effect", "ci"),
         xlim = c(-1, 1), ref = 0, plotwidth = "20mm", xlab = "", smlab = "",
         bottom.lr = TRUE,
         label = list(left = strrep("Left favour label ", 6),
                      right = strrep("Right favour label ", 7)),
         calcwidth = list(common = FALSE, random = FALSE,
                          hetstat = FALSE, tests = FALSE)),
    list(...))
  if (dimensions)
    return(do.call(forest_dims, c(args, list(units = "mm", device = "pdf"))))

  grDevices::pdf(NULL, width = 24, height = 16)
  on.exit(grDevices::dev.off())
  result <- do.call(forest, args)
  vapply(result[c("colgap.forest.left", "colgap.forest.right")],
         function(x) grid::convertWidth(x, "mm", valueOnly = TRUE), numeric(1))
}

test_that("favour-label width controls select each side independently", {
  ma <- forest_label_width_fixture()
  states <- list(c(FALSE, TRUE), c(TRUE, FALSE), c(FALSE, FALSE))

  for (layout in c("meta", "JAMA")) {
    enabled <- forest_label_width_measure(ma, layout = layout)
    baseline <- forest_label_width_measure(
      ma, layout = layout, label = list(left = "", right = ""))
    expect_true(all(enabled > baseline))
    for (legacy in c(FALSE, TRUE)) {
      for (state in states) {
        controls <- setNames(as.list(state), c("label.left", "label.right"))
        if (legacy)
          options <- setNames(controls, paste0("calcwidth.", names(controls)))
        else
          options <- list(calcwidth = controls)
        gaps <- do.call(forest_label_width_measure,
                        c(list(x = ma, layout = layout), options))
        expected <- baseline
        expected[state] <- enabled[state]
        expect_equal(gaps, expected, tolerance = 1e-7)
      }
    }
  }
})

test_that("multiline favour labels use the widest line on each side", {
  ma <- forest_label_width_fixture()
  labels <- list(left = strrep("Left favour label ", 6),
                 right = strrep("Right favour label ", 7))
  multiline <- list(left = paste("Short", labels$left, sep = "\n"),
                    right = paste(labels$right, "Short", "End", sep = "\n"))
  for (left in c(FALSE, TRUE)) {
    for (right in c(FALSE, TRUE)) {
      controls <- list(label.left = left, label.right = right)
      single <- forest_label_width_measure(ma, calcwidth = controls)
      multiple <- forest_label_width_measure(
        ma, label = multiline, calcwidth = controls)
      expect_equal(multiple, single, tolerance = 1e-7)
      dims.single <- forest_label_width_measure(
        ma, calcwidth = controls, dimensions = TRUE)
      dims.multiple <- forest_label_width_measure(
        ma, label = multiline, calcwidth = controls, dimensions = TRUE)
      expect_equal(dims.multiple$width, dims.single$width, tolerance = 1e-7)
      expect_gt(dims.multiple$height, dims.single$height)
    }
  }
})

test_that("favour-label controls preserve explicit forest gaps", {
  ma <- forest_label_width_fixture()
  explicit <- list(forest.left = "0mm", forest.right = "7mm")
  for (legacy in c(FALSE, TRUE)) {
    for (enabled in c(FALSE, TRUE)) {
      controls <- list(label.left = enabled, label.right = enabled)
      if (legacy)
        options <- setNames(controls, paste0("calcwidth.", names(controls)))
      else
        options <- list(calcwidth = controls)
      baseline <- do.call(forest_label_width_measure, c(list(x = ma), options))
      dims.baseline <- do.call(forest_label_width_measure,
                               c(list(x = ma, dimensions = TRUE), options))
      for (sides in list(1L, 2L, 1:2)) {
        if (legacy)
          gaps <- setNames(explicit[sides],
                           paste0("colgap.", names(explicit)[sides]))
        else
          gaps <- list(colgap = explicit[sides])
        actual <- do.call(forest_label_width_measure,
                          c(list(x = ma), options, gaps))
        expected <- baseline
        expected[sides] <- c(0, 7)[sides]
        expect_equal(actual, expected, tolerance = 1e-7)
        dims <- do.call(forest_label_width_measure,
                        c(list(x = ma, dimensions = TRUE), options, gaps))
        expect_equal(dims$width - dims.baseline$width,
                     sum(expected - baseline), tolerance = 1e-7)
        expect_equal(dims$height, dims.baseline$height, tolerance = 1e-7)
      }
    }
  }
})

test_that("forest methods forward label-width controls to drawing and dimensions", {
  ma <- forest_label_width_fixture()
  models <- list(meta = ma, metacum = metacum(ma, pooled = "random"),
                  metainf = metainf(ma, pooled = "random"),
                  metabind = metabind(ma, update(ma, method.tau = "REML")))
  observed <- NULL
  draw <- meta:::forest.meta
  testthat::local_mocked_bindings(
    forest.meta = function(...) {
      observed <<- list(...)
      do.call(draw, observed)
    }, .package = "meta")

  for (x in models) {
    baseline <- forest_label_width_measure(
      x, calcwidth = list(label.left = FALSE, label.right = FALSE))
    dims.baseline <- forest_label_width_measure(
      x, calcwidth = list(label.left = FALSE, label.right = FALSE),
      dimensions = TRUE)
    for (state in list(c(TRUE, TRUE), c(FALSE, TRUE), c(TRUE, FALSE),
                       c(FALSE, FALSE))) {
      controls <- setNames(as.list(state), c("label.left", "label.right"))
      modern <- NULL
      for (legacy in c(FALSE, TRUE)) {
        if (legacy)
          options <- setNames(controls, paste0("calcwidth.", names(controls)))
        else
          options <- list(calcwidth = controls)
        gaps <- do.call(forest_label_width_measure, c(list(x = x), options))
        expect_false(anyDuplicated(names(observed)) > 0)
        if (legacy) {
          expect_identical(observed$calcwidth.label.left, state[1])
          expect_identical(observed$calcwidth.label.right, state[2])
        }
        else
          expect_identical(observed$calcwidth[names(controls)], controls)
        expect_equal(gaps[!state], baseline[!state], tolerance = 1e-7)
        expect_true(all(gaps[state] > baseline[state]))

        dims <- do.call(forest_label_width_measure,
                        c(list(x = x, dimensions = TRUE), options))
        expect_equal(dims$width - dims.baseline$width,
                     sum(gaps - baseline), tolerance = 1e-7)
        expect_equal(dims$height, dims.baseline$height, tolerance = 1e-7)
        expect_identical(dims$units, "mm")
        if (legacy)
          expect_equal(dims, modern, tolerance = 1e-7)
        else
          modern <- dims
      }
    }
  }
})
