forest_label_fixture <- function() {
  metabin(c(10, 20, 15, 25), rep(100, 4),
           c(8, 12, 10, 15), rep(100, 4),
           subgroup = c("A", "A", "B", "B"),
           method = "Inverse", method.tau = "DL")
}

forest_label_plot <- function(x, ...) {
  observed <- axis.input <- NULL
  draw <- meta:::forest_meta_internal
  axis <- meta:::axis_labels
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      observed <<- list(...)
      do.call(draw, observed)
    },
    axis_labels = function(xlim, at, label, ...) {
      axis.input <<- label
      axis(xlim, at, label, ...)
    }, .package = "meta")
  grDevices::pdf(NULL, width = 16, height = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  result <- forest(x, ...)
  list(result = result, args = observed, axis = axis.input)
}

test_that("label lists and legacy label fields preserve explicit headings and tests", {
  x <- forest_label_fixture()
  settings <- list(e = "Treatment", c = "Comparator", n = "Participants",
                    e.attach = "n.e", c.attach = "n.c",
                    left = "Favours treatment", right = "Favours comparator",
                    test.overall.common = "COMMON_TEST",
                    test.overall.random = "RANDOM_TEST")
  for (legacy in c(FALSE, TRUE)) {
    if (legacy)
      options <- setNames(settings, paste0("label.", names(settings)))
    else
      options <- list(label = settings)
    drawn <- do.call(forest_label_plot,
                     c(list(x = x, leftcols = c("studlab", "n.e", "n.c", "effect", "ci"),
                            test = list(overall = TRUE)), options))
    expect_true(drawn$axis)
    expect_equal(drawn$result$leftlabs[2:3], rep("Participants", 2))
    expect_identical(drawn$args$col.label.e$labels[[1]]$label, "Treatment")
    expect_identical(drawn$args$col.label.c$labels[[1]]$label, "Comparator")
    labels <- lapply(drawn$args$cols$col.studlab$labels, `[[`, "label")
    tags <- vapply(Filter(is.call, labels), function(z) as.character(z[[2]]), "")
    expect_true(all(c("COMMON_TEST", "RANDOM_TEST") %in% tags))
  }
})

test_that("logical and custom axis labels remain independent of label settings", {
  x <- forest_label_fixture()
  expect_true(forest_label_plot(x)$axis)
  expect_false(forest_label_plot(x, label = FALSE)$axis)
  expect_warning(old <- forest_label_plot(x, labels = FALSE), "instead of 'labels'")
  expect_false(old$axis)
  expect_warning(modern <- forest_label_plot(x, label = list(n = "Participants"),
                                              labels = FALSE), "ignored")
  expect_true(modern$axis)
  ticks <- c("Low", "Middle", "High")
  modern <- forest_label_plot(x, label = ticks, at = c(-1, 0, 1),
                              xlim = c(-1, 1), backtransf = FALSE)
  expect_identical(modern$axis, ticks)
  expect_warning(old <- forest_label_plot(x, labels = ticks, at = c(-1, 0, 1),
                                           xlim = c(-1, 1), backtransf = FALSE),
                 "instead of 'labels'")
  expect_identical(old$axis, ticks)
})

test_that("deprecated treatment labels are resolved before layout processing", {
  x <- forest_label_fixture()
  drawn <- forest_label_plot(x, lab.e = "Legacy treatment", lab.c = "Legacy comparator",
                              lab.e.attach.to.col = "n.e", lab.c.attach.to.col = "n.c",
                              leftcols = c("studlab", "n.e", "n.c", "effect", "ci"),
                              warn.deprecated = FALSE)
  expect_identical(drawn$args$col.label.e$labels[[1]]$label, "Legacy treatment")
  expect_identical(drawn$args$col.label.c$labels[[1]]$label, "Legacy comparator")
  expect_warning(drawn <- forest_label_plot(x, label = list(e = "Modern treatment"),
                                            lab.e = "Legacy treatment"), "ignored")
  expect_identical(drawn$args$col.label.e$labels[[1]]$label, "Modern treatment")
  expect_error(forest_label_plot(x, label = list(e = "Modern"), label.e = "Legacy"),
               "cannot both be specified")
})

test_that("generated test labels use the resolved model selection", {
  x <- forest_label_fixture()
  for (both in c(FALSE, TRUE)) {
    drawn <- forest_label_plot(x, random = both, test = list(overall = TRUE))
    labels <- lapply(drawn$args$cols$col.studlab$labels, `[[`, "label")
    labels <- Filter(function(z) is.call(z) &&
                       grepl("Test for overall effect", as.character(z[[2]]), fixed = TRUE),
                     labels)
    expect_length(labels, if (both) 2 else 1)
    expect_identical(grepl("(common effect)", labels[[1]][[2]], fixed = TRUE), both)
  }
})

test_that("short heading vectors label additional columns on either side", {
  data(Olkin1995, package = "meta")
  x <- metabin(ev.exp, n.exp, ev.cont, n.cont,
                data = Olkin1995, subset = c(41, 47, 51, 59),
                sm = "RR", method = "I", studlab = paste(author, year))
  newcols <- c("author", "year")
  #
  for (side in c("left", "right")) {
    options <- if (side == "left") list() else
      list(leftcols = "studlab", rightcols = c("effect", "ci"))
    baseline <- do.call(forest_label_plot, c(list(x = x), options))
    cols <- paste0(side, "cols")
    labs <- paste0(side, "labs")
    options[[cols]] <- c(baseline$result[[cols]], newcols)
    #
    for (missing.label in c(FALSE, TRUE)) {
      options[[labs]] <- c(if (missing.label) NA_character_ else "Author",
                           "Year of publication")
      expected <- c(if (missing.label) "author" else "Author",
                     "Year of publication")
      drawn <- do.call(forest_label_plot, c(list(x = x), options))
      #
      expect_identical(drawn$args[[paste0(labs, ".new")]], expected)
      expect_identical(tail(drawn$result[[labs]], 2), expected)
      expect_identical(head(drawn$result[[labs]], -2), baseline$result[[labs]])
      #
      headings <- vapply(drawn$args$cols[paste0("col.", newcols)],
                          function(z) z$labels[[1]]$label, character(1),
                          USE.NAMES = FALSE)
      expect_identical(headings, expected)
    }
  }
})

test_that("unequal multiline favour labels are padded rather than repeated", {
  cases <- list(list(left = c("A", "B"), right = "C"),
                 list(left = "A", right = c("B", "C")),
                 list(left = c("A", "B", "C"), right = c("D", "E")),
                 list(left = character(), right = c("C", "D")),
                 list(left = c("A", "B"), right = character()),
                 list(left = "A", right = "B"))
  for (options in list(list(layout = "meta", bottom.lr = TRUE),
                        list(layout = "BMJ", bottom.lr = TRUE),
                        list(layout = "meta", bottom.lr = FALSE))) {
    for (labels in cases) {
      x <- metagen(1:3, 3:1, label.left = paste(labels$left, collapse = "\n"),
                    label.right = paste(labels$right, collapse = "\n"))
      drawn <- do.call(forest_label_plot, c(list(x = x), options))
      rows <- max(length(labels$left), length(labels$right))
      for (side in c("left", "right")) {
        grob <- drawn$args[[paste0("grob.label.", side)]]
        actual <- vapply(grob$labels, function(z) z$label, character(1))
        expected <- labels[[side]]
        if (options$bottom.lr)
          expected <- c(expected, rep("", rows - length(expected)))
        expect_identical(actual, expected)
        expect_length(grob$rows, length(expected))
      }
      if (options$bottom.lr)
        expect_identical(drawn$args$grob.label.left$rows,
                         drawn$args$grob.label.right$rows)
    }
  }
})

forest_drawn_labels <- function(x, ...) {
  grDevices::pdf(NULL, width = 16, height = 12)
  on.exit(grDevices::dev.off(), add = TRUE)
  forest(x, ...)
  labels <- function(g)
    c(as.character(g$label), unlist(lapply(g$children, labels), use.names = FALSE))
  labels(grid::grid.grab())
}

test_that("forest layouts label distinct random effects interval methods", {
  x <- metagen(c(0.1, 0.3, 0.2, 0.6, 0.7, 0.5), c(0.12, 0.2, 0.19, 0.15, 0.28, 0.16),
               common = TRUE, method.random.ci = c("classic", "HK"))
  expected <- list(
    RevMan5 = c("Total (random effect, 95% CI)", "Total (random effect, HK, 95% CI)"),
    BMJ = c("Total (95% CI), random", "Total (95% CI), random (HK)"),
    JAMA = c("Total (random effect)", "Total (random effect, HK)"))

  for (layout in names(expected)) {
    labels <- forest_drawn_labels(x, layout = layout)
    expect_identical(grep("^Total.*random", labels, value = TRUE), expected[[layout]])
  }

  custom <- c("Custom classic", "Custom HK")
  labels <- forest_drawn_labels(x, layout = "BMJ", text = list(random = custom))
  expect_identical(labels[labels %in% custom], custom)
  first <- update(x, method.random.ci = "classic")
  second <- update(x, method.random.ci = "HK")
  merged <- metamerge(first, second, text.random1 = "Primary", text.random2 = "Sensitivity")
  labels <- forest_drawn_labels(merged, layout = "BMJ")
  expect_identical(labels[labels %in% c("Primary", "Sensitivity")],
                   c("Primary", "Sensitivity"))
})

test_that("forest uses t-based labels for GLMM and three-level intervals", {
  glmm <- metaprop(c(1, 5, 10, 3), c(50, 60, 70, 40), method = "GLMM",
                   common = TRUE, method.random.ci = c("classic", "HK"))
  mlm <- metagen(c(0.1, 0.3, 0.2, 0.6, 0.7, 0.5, 0.75, 0.9),
                 c(0.12, 0.2, 0.19, 0.15, 0.28, 0.16, 0.2, 0.19),
                 cluster = rep(letters[1:4], each = 2L), common = TRUE,
                 method.random.ci = c("classic", "HK"))
  for (x in list(glmm, mlm)) {
    expect_identical(x$text.random,
                     c("Random effects model", "Random effects model (t-based)"))
    labels <- forest_drawn_labels(x, layout = "BMJ")
    base <- if (x$common) "Total (95% CI), random" else "Total (95% CI)"
    expected <- c(base, paste0(base, " (t-based)"))
    expect_identical(labels[labels %in% expected], expected)
  }
})
