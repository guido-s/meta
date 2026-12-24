overall_effect_fixture <- function(methods = c("HK", "classic")) {
  data(Fleiss1993bin, package = "meta", envir = environment())
  x <- metabin(d.asp, n.asp, d.plac, n.plac, data = Fleiss1993bin,
               studlab = paste(study, year), sm = "OR", method.tau = "DL",
               method.random.ci = methods)
  naive <- metabin(sum(d.asp), sum(n.asp), sum(d.plac), sum(n.plac),
                   data = Fleiss1993bin, sm = "OR", random = FALSE,
                   text.common = "Naive pooling")
  x <- metaadd(x, data = naive)
  x$pval.common[] <- c(0.1234, 0.2345)
  x$statistic.common[] <- c(1.234, 2.345)
  x$pval.random[] <- c(0.3456, 0.4567)
  x$statistic.random[] <- c(3.456, 4.567)
  x$df.random[methods == "HK"] <- 5.75
  x
}

overall_effect_plot <- function(x, ...) {
  observed <- NULL
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      observed <<- list(...)
      do.call(draw, observed)
    }, .package = "meta")
  grDevices::pdf(NULL, width = 16, height = 16)
  on.exit(grDevices::dev.off(), add = TRUE)
  options <- utils::modifyList(
    list(x = x, layout = "meta", test = list(overall = TRUE),
         digits.stat = 3, digits.pval = 4, scientific.pval = FALSE,
         zero.pval = TRUE, JAMA.pval = FALSE), list(...))
  result <- do.call(forest, options)
  list(args = observed, result = result)
}

overall_effect_calls <- function(plot, prefix = "Test for overall effect",
                                 visible = TRUE) {
  column <- plot$args$cols$col.studlab
  labels <- lapply(column$labels, `[[`, "label")
  keep <- vapply(labels, function(z)
    is.call(z) && is.character(z[[2]]) &&
      any(startsWith(z[[2]], prefix)), logical(1))
  if (visible)
    keep <- keep & !is.na(column$rows)
  labels[keep]
}

expect_overall_effect <- function(label, pval, statistic, df = NULL,
                                  layout = "meta", print.stat = TRUE) {
  p <- meta:::rmSpace(meta:::formatPT(pval, lab = TRUE, labval = "", digits = 4,
                               zero = TRUE, JAMA = FALSE, scientific = FALSE,
                               lab.NA = "NA"), end = TRUE)
  stat <- meta:::formatN(statistic, 3, "NA", big.mark = "")
  expected <- meta:::format_effect_test(
    label[[2]], unname(stat), unname(p), use_t = !is.null(df),
    df = if (is.null(df)) NA_real_ else unname(df), print.stat = print.stat,
    bmj = layout == "BMJ", jama = layout == "JAMA",
    revman5 = layout == "RevMan5")
  expect_equal(label, expected)
}

test_that("overall tests use each common estimate and each random method", {
  for (methods in list(c("HK", "classic"), c("classic", "HK"))) {
    x <- overall_effect_fixture(methods)
    labels <- overall_effect_calls(overall_effect_plot(x))
    expect_length(labels, 4)
    for (i in 1:2) {
      expect_overall_effect(labels[[i]], x$pval.common[i], x$statistic.common[i])
      expect_overall_effect(labels[[2 + i]], x$pval.random[i],
                            x$statistic.random[i],
                            if (methods[i] == "HK") x$df.random[i])
    }
    expect_identical(vapply(labels, `[[`, "", 2),
                     c(paste0("Test for overall effect (common effect [", 1:2, "]): "),
                       paste0("Test for overall effect (random effects [", 1:2, "]): ")))
  }
})

test_that("missing overall test components do not borrow another estimate", {
  x <- overall_effect_fixture()
  x$pval.common[1] <- NA_real_
  x$statistic.common[2] <- NA_real_
  x$pval.random[1] <- NA_real_
  x$statistic.random[2] <- NA_real_
  x$df.random[1] <- NA_real_
  labels <- overall_effect_calls(overall_effect_plot(x))
  expect_length(labels, 4)
  for (i in 1:2) {
    expect_overall_effect(labels[[i]], x$pval.common[i], x$statistic.common[i])
    expect_overall_effect(labels[[2 + i]], x$pval.random[i],
                          x$statistic.random[i], if (i == 1) NA_real_)
  }
})

test_that("modern and legacy overall labels preserve vectors and number scalars", {
  x <- overall_effect_fixture()
  for (legacy in c(FALSE, TRUE)) {
    for (custom in list("CUSTOM", c("CUSTOM_FIRST", "CUSTOM_SECOND"),
                        c("CUSTOM", "CUSTOM"))) {
      settings <- list(test.overall.common = custom, test.overall.random = custom)
      options <- if (legacy) setNames(settings, paste0("label.", names(settings)))
                 else list(label = settings)
      plot <- do.call(overall_effect_plot, c(list(x = x), options))
      labels <- overall_effect_calls(plot, "CUSTOM")
      expect_length(labels, 4)
      if (length(custom) == 1)
        expected <- paste0(custom, " [", 1:2, "]")
      else
        expected <- custom
      expect_identical(vapply(labels, `[[`, "", 2), rep(expected, 2))
      for (i in 1:2) {
        expect_overall_effect(labels[[i]], x$pval.common[i], x$statistic.common[i])
        expect_overall_effect(labels[[2 + i]], x$pval.random[i],
                              x$statistic.random[i], if (i == 1) x$df.random[i])
      }
    }
  }
})

test_that("scalar test numbering preserves trailing separators and single estimates", {
  x <- overall_effect_fixture()
  cases <- list(
    list(label = "CUSTOM: ", expected = paste0("CUSTOM [", 1:2, "]: ")),
    list(label = "CUSTOM ", expected = paste0("CUSTOM [", 1:2, "] ")),
    list(label = "CUSTOM:   ", expected = paste0("CUSTOM [", 1:2, "]:   ")))
  for (case in cases) {
    plot <- overall_effect_plot(x, label = list(
      test.overall.common = case$label, test.overall.random = case$label))
    labels <- overall_effect_calls(plot, "CUSTOM")
    expect_identical(vapply(labels, `[[`, "", 2), rep(case$expected, 2))
  }

  x <- metagen(c(0.1, 0.2, 0.3), rep(0.1, 3))
  plot <- overall_effect_plot(x, label = list(
    test.overall.common = "CUSTOM: ", test.overall.random = "CUSTOM: "))
  labels <- overall_effect_calls(plot, "CUSTOM")
  expect_identical(vapply(labels, `[[`, "", 2), rep("CUSTOM: ", 2))
})

test_that("only inherited duplicate pooled labels receive model numbering", {
  x <- overall_effect_fixture()
  for (duplicate in c(FALSE, TRUE)) {
    x$text.common <- if (duplicate) rep("Shared common", 2) else c("Common one", "Common two")
    x$text.random <- if (duplicate) rep("Shared random", 2) else c("Random one", "Random two")
    plot <- overall_effect_plot(x)
    column <- plot$args$cols$col.studlab
    labels <- lapply(column$labels[2:5], `[[`, "label")
    expected <- c(x$text.common, x$text.random)
    if (duplicate)
      expected <- paste0(expected, " [", rep(1:2, 2), "]")
    expect_identical(unlist(labels, use.names = FALSE), expected)
    scalar <- overall_effect_plot(
      x, text = list(common = "Explicit common", random = "Explicit random"))
    labels <- lapply(scalar$args$cols$col.studlab$labels[2:5], `[[`, "label")
    expect_identical(unlist(labels, use.names = FALSE),
                     rep(c("Explicit common", "Explicit random"), each = 2))
    for (legacy in c(FALSE, TRUE)) {
      settings <- list(common = rep("Explicit common", 2),
                       random = rep("Explicit random", 2))
      options <- if (legacy) setNames(settings, paste0("text.", names(settings)))
                 else list(text = settings)
      explicit <- do.call(overall_effect_plot, c(list(x = x), options))
      labels <- lapply(explicit$args$cols$col.studlab$labels[2:5], `[[`, "label")
      expect_identical(unlist(labels, use.names = FALSE),
                       unlist(settings, use.names = FALSE))
    }
  }
})

test_that("overall test switches retain invisible placeholders for every estimate", {
  x <- overall_effect_fixture()
  for (model in c("common", "random")) {
    options <- list(overall.common = model == "common",
                    overall.random = model == "random")
    plot <- overall_effect_plot(x, test = options)
    labels <- overall_effect_calls(plot)
    expect_length(labels, 2)
    expect_true(all(grepl(paste0("(", model),
                          vapply(labels, `[[`, "", 2), fixed = TRUE)))
    expect_length(plot$args$cols$col.studlab$rows,
                  length(plot$args$cols$col.studlab$labels))
  }
  expect_length(overall_effect_calls(overall_effect_plot(x, test = list(overall = FALSE))), 0)
  expect_length(overall_effect_calls(overall_effect_plot(x, overall = FALSE)), 0)
})

test_that("pooled expression labels are preserved and custom test lengths are checked", {
  x <- overall_effect_fixture()
  x$text.common <- expression(alpha, alpha)
  plot <- overall_effect_plot(x)
  labels <- lapply(plot$args$cols$col.studlab$labels[2:3], `[[`, "label")
  expect_identical(labels, list(expression(alpha), expression(alpha)))
  expect_identical(x$text.common, expression(alpha, alpha))
  expect_error(overall_effect_plot(
    x, label = list(test.overall.common = c("One", "Two", "Three"))),
    "label.test.overall.common", fixed = TRUE)
})

test_that("all forest layouts align per-estimate tests and blank additional columns", {
  x <- overall_effect_fixture()
  x$data$custom <- paste0("Study ", seq_len(nrow(x$data)))
  for (layout in c("meta", "meta8", "BMJ", "JAMA", "RevMan5")) {
    for (print.stat in c(FALSE, TRUE)) {
      plot <- overall_effect_plot(x, layout = layout, print.stat = print.stat,
                                  leftcols = c("studlab", "custom"))
      labels <- overall_effect_calls(plot)
      expect_length(labels, 4)
      for (i in 1:2) {
        expect_overall_effect(labels[[i]], x$pval.common[i], x$statistic.common[i],
                              layout = layout, print.stat = print.stat)
        expect_overall_effect(labels[[2 + i]], x$pval.random[i],
                              x$statistic.random[i], if (i == 1) x$df.random[i],
                              layout = layout, print.stat = print.stat)
      }
      for (column in plot$args$cols[unique(c(plot$args$leftcols, plot$args$rightcols))])
        expect_length(column$rows, length(column$labels))
      column <- plot$args$cols$col.studlab
      test.rows <- column$rows[vapply(column$labels, function(z)
        is.call(z$label) && startsWith(z$label[[2]], "Test for overall effect"),
        logical(1))]
      extra <- plot$args$cols$col.custom
      expect_false(is.null(extra))
      expect_true(all(is.na(match(test.rows, extra$rows))))
    }
  }
})

test_that("automatic measurement and saved plots include every overall test", {
  x <- overall_effect_fixture()
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file), add = TRUE)
  plot <- overall_effect_plot(x, filename = file)
  expect_true(file.exists(file))
  expect_gt(file.info(file)$size, 0)
  expect_true(is.finite(plot$result$width))
  expect_true(is.finite(plot$result$height))
  expect_length(overall_effect_calls(plot), 4)
})

test_that("per-estimate overall tests leave heterogeneity text unchanged", {
  x <- overall_effect_fixture()
  shown <- overall_effect_plot(x, hetlab = "HETEROGENEITY")
  hidden <- overall_effect_plot(x, hetlab = "HETEROGENEITY",
                                test = list(overall = FALSE))
  labels <- overall_effect_calls(shown, "HETEROGENEITY")
  expect_length(labels, 1)
  expect_identical(labels, overall_effect_calls(hidden, "HETEROGENEITY"))
})
