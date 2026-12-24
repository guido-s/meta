subgroup_effect_fixture <- function(methods = c("classic", "HK"),
                                    groups = c("A", "B", "C")) {
  x <- metagen(seq(-0.3, 0.8, length.out = 12), rep(0.2, 12),
                subgroup = rep(groups, c(3, 4, 5)),
               method.tau = "DL", method.random.ci = methods)
  x$pval.common.w[] <- c(0.1111, 0.2222, 0.3333)
  x$statistic.common.w[] <- c(1.111, 2.222, 3.333)
  x$pval.random.w[] <- seq(0.1234, by = 0.1,
                           length.out = length(x$pval.random.w))
  x$statistic.random.w[] <- seq(11.111, by = 1.111,
                                length.out = length(x$statistic.random.w))
  x
}

subgroup_effect_labels <- function(x, ..., default.labels = FALSE) {
  observed <- NULL
  options <- list(...)
  tags <- list(common = "COMMON_EFFECT", random = "RANDOM_EFFECT")
  for (model in names(tags)) {
    field <- paste0("test.effect.subgroup.", model)
    if (!is.null(options[["label"]][[field]]))
      tags[[model]] <- options[["label"]][[field]]
    else if (!is.null(options[[paste0("label.", field)]]))
      tags[[model]] <- options[[paste0("label.", field)]]
    else if (!default.labels)
      options[[paste0("label.", field)]] <- tags[[model]]
    else {
      n <- if (model == "common") length(x$TE.common) else length(x$lower.random)
      tags[[model]] <- paste0("Test for overall effect (", model,
                              if (model == "common") " effect" else " effects",
                              if (n > 1) paste0(" [", seq_len(n), "]"), "): ")
    }
  }
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      args <- list(...)
      observed <<- args
      do.call(draw, args)
    }, .package = "meta")
  grDevices::pdf(NULL, width = 16, height = 16)
  on.exit(grDevices::dev.off(), add = TRUE)
  defaults <- list(x = x, layout = "meta", test.effect.subgroup = TRUE,
                   test = list(overall = FALSE),
                   digits.stat = 3, digits.pval = 4, scientific.pval = FALSE,
                   zero.pval = TRUE)
  do.call(forest, utils::modifyList(defaults, options))
  column <- observed$cols$col.studlab
  labels <- lapply(column$labels, `[[`, "label")
  slots <- lapply(tags, function(tag)
    which(vapply(labels, function(z) is.call(z) && is.character(z[[2]]) &&
                   (z[[2]] %in% tag || sub(
                     " \\[[0-9]+\\](:[[:space:]]*|[[:space:]]*)$", "\\1", z[[2]]) %in% tag),
                 logical(1))))
  result <- lapply(slots, function(i) labels[i[!is.na(column$rows[i])]])
  attr(result, "args") <- observed
  attr(result, "slots") <- slots
  result
}

expect_subgroup_effect <- function(label, pval, statistic, df = NULL) {
  expect_equal(unname(label[[5]]),
               unname(meta:::formatN(statistic, 3, "NA", big.mark = "")))
  expect_equal(trimws(unname(label[[8]])),
               trimws(unname(meta:::formatPT(pval, lab = TRUE, labval = "",
                                     digits = 4, zero = TRUE, JAMA = FALSE,
                                     scientific = FALSE, lab.NA = "NA"))))
  if (is.null(df))
    expect_equal(label[[3]], quote(italic(z)))
  else {
    expect_equal(label[[3]][[1]], as.name("["))
    expect_equal(label[[3]][[2]], quote(italic(t)))
    expect_equal(unname(label[[3]][[3]]), unname(round(df, 1)))
  }
}

test_that("each displayed random method has its own subgroup effect test", {
  for (methods in list(c("classic", "HK"), c("HK", "classic"))) {
    x <- subgroup_effect_fixture(methods)
    labels <- subgroup_effect_labels(x)
    expect_length(labels$common, 3)
    expect_length(labels$random, 6)
    for (i in 1:3) {
      expect_subgroup_effect(labels$common[[i]], x$pval.common.w[i],
                             x$statistic.common.w[i])
      for (j in 1:2)
        expect_subgroup_effect(labels$random[[(i - 1) * 2 + j]],
                               x$pval.random.w[i, j],
                               x$statistic.random.w[i, j],
                               if (methods[j] == "HK") x$df.random.w[i, j])
    }
  }
})

test_that("sparse displayed slots retain missing values without fallback", {
  x <- subgroup_effect_fixture()
  x$df.random.w[, 2] <- c(2.25, 3.5, 4.75)
  enabled <- matrix(c(FALSE, TRUE, TRUE, TRUE, FALSE, TRUE), 3, byrow = TRUE)
  x$pval.random.w[2, 1] <- NA_real_
  x$statistic.random.w[3, 2] <- NA_real_
  x$df.random.w[1, 2] <- NA_real_
  labels <- subgroup_effect_labels(x, random.subgroup = enabled)
  expect_length(labels$random, 4)
  slots <- which(t(enabled), arr.ind = TRUE)
  for (i in seq_len(nrow(slots))) {
    group <- slots[i, 2]
    method <- slots[i, 1]
    expect_subgroup_effect(labels$random[[i]], x$pval.random.w[group, method],
                           x$statistic.random.w[group, method],
                           if (method == 2) x$df.random.w[group, method])
  }

  # Both methods remain present, but different components enable different slots.
  enabled[2, ] <- c(FALSE, TRUE)
  enabled[3, ] <- c(TRUE, FALSE)
  labels <- subgroup_effect_labels(x, random.subgroup = enabled)
  expect_length(labels$random, 3)
  for (i in 1:3) {
    slot <- c(2, 2, 1)[i]
    expect_subgroup_effect(labels$random[[i]], x$pval.random.w[i, slot],
                           x$statistic.random.w[i, slot],
                           if (slot == 2) x$df.random.w[i, slot])
  }
})

test_that("merged subgroup analyses retain every common and random test", {
  first <- subgroup_effect_fixture()
  second <- subgroup_effect_fixture("classic")
  second$pval.common.w[] <- c(0.4111, 0.5222, 0.6333)
  second$statistic.common.w[] <- c(4.111, 5.222, 6.333)
  x <- metamerge(first, second)
  labels <- subgroup_effect_labels(x)
  expect_length(labels$common, 6)
  expect_length(labels$random, 9)
  for (i in 1:3) {
    expect_subgroup_effect(labels$common[[(i - 1) * 2 + 1]],
                           first$pval.common.w[i], first$statistic.common.w[i])
    expect_subgroup_effect(labels$common[[(i - 1) * 2 + 2]],
                           second$pval.common.w[i], second$statistic.common.w[i])
    for (j in 1:2)
      expect_subgroup_effect(labels$random[[(i - 1) * 3 + j]],
                             first$pval.random.w[i, j],
                             first$statistic.random.w[i, j],
                             if (j == 2) first$df.random.w[i, j])
    expect_subgroup_effect(labels$random[[(i - 1) * 3 + 3]],
                           second$pval.random.w[i], second$statistic.random.w[i])
  }
})

test_that("test masks remain aligned after empty subgroups are dropped", {
  x <- subgroup_effect_fixture()
  x <- update(x, exclude = x$subgroup == "B")
  labels <- subgroup_effect_labels(
    x, test.effect.subgroup.common = c(FALSE, TRUE, FALSE),
    test.effect.subgroup.random = c(FALSE, TRUE, FALSE))
  expect_length(labels$common, 0)
  expect_length(labels$random, 0)
})

test_that("added overall estimates do not shift stored subgroup tests", {
  x <- subgroup_effect_fixture()
  added <- metagen(c(0.1, 0.2, 0.3), rep(0.2, 3), random = FALSE)
  labels <- subgroup_effect_labels(metaadd(x, data = added))
  expect_length(labels$common, 6)
  for (i in 1:3) {
    expect_subgroup_effect(labels$common[[(i - 1) * 2 + 1]],
                           x$pval.common.w[i], x$statistic.common.w[i])
    expect_subgroup_effect(labels$common[[(i - 1) * 2 + 2]], NA_real_, NA_real_)
  }
})

test_that("subgroup and test masks hide rows without removing method slots", {
  x <- subgroup_effect_fixture()
  cases <- list(
    list(random.subgroup = FALSE),
    list(random.subgroup = c(TRUE, FALSE, TRUE)),
    list(random.subgroup = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE)))
  expected <- list(rep(FALSE, 6), c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE),
                   c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE))
  for (i in seq_along(cases)) {
    labels <- do.call(subgroup_effect_labels, c(list(x = x), cases[[i]]))
    column <- attr(labels, "args")$cols$col.studlab
    slots <- attr(labels, "slots")$random
    expect_length(slots, 6)
    expect_identical(!is.na(column$rows[slots]), expected[[i]])
    expect_length(labels$random, sum(expected[[i]]))
  }
  labels <- subgroup_effect_labels(
    x, subgroup = c(TRUE, TRUE, FALSE),
    test.effect.subgroup.common = c(FALSE, TRUE, TRUE),
    test.effect.subgroup.random = c(TRUE, FALSE, TRUE))
  expect_length(labels$common, 1)
  expect_length(labels$random, 2)
  expect_subgroup_effect(labels$common[[1]], x$pval.common.w[2],
                         x$statistic.common.w[2])
  for (j in 1:2)
    expect_subgroup_effect(labels$random[[j]], x$pval.random.w[1, j],
                           x$statistic.random.w[1, j],
                           if (j == 2) x$df.random.w[1, j])
  labels <- subgroup_effect_labels(x, test.effect.subgroup = c(FALSE, TRUE, FALSE))
  expect_length(labels$common, 1)
  expect_length(labels$random, 2)
})

test_that("explicit per-group test masks follow sorted subgroup results", {
  x <- subgroup_effect_fixture(groups = c("C", "B", "A"))
  expect_identical(x$subgroup.levels, c("C", "B", "A"))
  for (sort.groups in c(FALSE, TRUE)) {
    labels <- subgroup_effect_labels(
      x, sort.subgroup = sort.groups,
      test.effect.subgroup.common = c(TRUE, TRUE, FALSE),
      test.effect.subgroup.random = c(TRUE, TRUE, FALSE))
    groups <- if (sort.groups) c(2, 1) else c(1, 2)
    expect_length(labels$common, 2)
    expect_length(labels$random, 4)
    for (i in seq_along(groups)) {
      g <- groups[i]
      expect_subgroup_effect(labels$common[[i]], x$pval.common.w[g],
                             x$statistic.common.w[g])
      for (j in 1:2)
        expect_subgroup_effect(labels$random[[(i - 1) * 2 + j]],
                               x$pval.random.w[g, j],
                               x$statistic.random.w[g, j],
                               if (j == 2) x$df.random.w[g, j])
    }
  }
})

test_that("sorted flattened random masks stay paired with their group and method", {
  x <- subgroup_effect_fixture(groups = c("C", "B", "A"))
  labels <- subgroup_effect_labels(
    x, sort.subgroup = TRUE,
    random.subgroup = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_length(labels$random, 4)
  groups <- c(3, 3, 2, 1)
  methods <- c(1, 2, 2, 1)
  for (i in seq_along(groups)) {
    g <- groups[i]
    j <- methods[i]
    expect_subgroup_effect(labels$random[[i]], x$pval.random.w[g, j],
                           x$statistic.random.w[g, j],
                           if (j == 2) x$df.random.w[g, j])
  }
})

test_that("default subgroup labels number methods rather than groups", {
  x <- subgroup_effect_fixture()
  labels <- subgroup_effect_labels(x, default.labels = TRUE)
  expect_length(labels$common, 3)
  expect_length(labels$random, 6)
  expect_identical(vapply(labels$common, `[[`, "", 2),
                   rep("Test for overall effect (common effect): ", 3))
  expect_identical(vapply(labels$random, `[[`, "", 2),
                   rep(paste0("Test for overall effect (random effects [",
                              1:2, "]): "), 3))
})

test_that("custom subgroup test labels number scalars and preserve vectors", {
  x <- subgroup_effect_fixture()
  for (legacy in c(FALSE, TRUE)) {
    for (custom in list("CUSTOM", "CUSTOM: ", c("CUSTOM_CLASSIC", "CUSTOM_HK"),
                        c("CUSTOM", "CUSTOM"))) {
      settings <- list(test.effect.subgroup.common = "CUSTOM_COMMON",
                       test.effect.subgroup.random = custom)
      options <- if (legacy) setNames(settings, paste0("label.", names(settings)))
                 else list(label = settings)
      labels <- do.call(subgroup_effect_labels, c(list(x = x), options))
      expect_identical(vapply(labels$common, `[[`, "", 2),
                       rep("CUSTOM_COMMON", 3))
      if (identical(custom, "CUSTOM: "))
        expected <- paste0("CUSTOM [", 1:2, "]: ")
      else if (length(custom) == 1)
        expected <- paste0(custom, " [", 1:2, "]")
      else
        expected <- custom
      expect_identical(vapply(labels$random, `[[`, "", 2), rep(expected, 3))
    }
  }
})

test_that("single-method subgroup test text is unchanged", {
  for (method in c("classic", "HK")) {
    x <- subgroup_effect_fixture(method)
    labels <- subgroup_effect_labels(x)
    expect_length(labels$random, 3)
    for (i in 1:3)
      expect_subgroup_effect(labels$random[[i]], x$pval.random.w[i],
                             x$statistic.random.w[i],
                             if (method == "HK") x$df.random.w[i])
  }
})

test_that("p-value-only rows use the selected random slot", {
  x <- subgroup_effect_fixture()
  enabled <- matrix(c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE), 3, byrow = TRUE)
  labels <- subgroup_effect_labels(x, random.subgroup = enabled,
                                   print.stat = FALSE)
  expect_length(labels$random, 3)
  for (i in 1:3) {
    pval <- x$pval.random.w[i, c(2, 1, 2)[i]]
    expect_equal(trimws(unname(labels$random[[i]][[5]])),
                 trimws(meta:::formatPT(pval, lab = TRUE, labval = "",
                                       digits = 4, zero = TRUE, JAMA = FALSE,
                                       scientific = FALSE, lab.NA = "NA")))
  }
})

test_that("subgroup effect rows align across layouts and blank custom columns", {
  x <- subgroup_effect_fixture()
  x$data$custom <- paste0("Study ", seq_len(nrow(x$data)))
  for (layout in c("meta", "meta8", "BMJ", "JAMA", "RevMan5")) {
    labels <- subgroup_effect_labels(
      x, layout = layout, leftcols = c("studlab", "custom"),
      random.subgroup = c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE))
    expect_length(labels$common, 3)
    expect_length(labels$random, 4)
    args <- attr(labels, "args")
    for (column in args$cols[unique(c(args$leftcols, args$rightcols))])
      expect_length(column$rows, length(column$labels))
    column <- args$cols$col.studlab
    slots <- unlist(attr(labels, "slots"), use.names = FALSE)
    expect_length(attr(labels, "slots")$common, 3)
    expect_length(attr(labels, "slots")$random, 6)
    rows <- column$rows[slots]
    rows <- rows[!is.na(rows)]
    extra <- args$cols$col.custom
    expect_false(is.null(extra))
    blank <- lapply(extra$labels[match(rows, extra$rows)], `[[`, "label")
    expect_identical(unlist(blank, use.names = FALSE), rep("", 7))
  }
})

test_that("continuous study-data columns are blank for every subgroup summary", {
  x <- metacont(
    rep(100, 10), 1:10, rep(0.5, 10),
    rep(200, 10), rep(21:17, 2), rep(0.25, 10),
    subgroup = rep(LETTERS[1:2], each = 5),
    method.random.ci = c("classic", "HK"))
  columns <- c("mean.e", "sd.e", "mean.c", "sd.c")
  for (layout in c("meta", "meta8", "BMJ", "JAMA", "RevMan5")) {
    for (side in c("left", "right")) {
      options <- list(x = x, layout = layout, lab.NA = "MISSING",
                       test = list(overall = TRUE))
      if (side == "left")
        options$leftcols <- c("studlab", columns)
      else {
        options$leftcols <- "studlab"
        options$rightcols <- columns
      }
      labels <- do.call(subgroup_effect_labels, options)
      args <- attr(labels, "args")
      for (name in columns) {
        column <- args$cols[[paste0("col.", name)]]
        values <- vapply(column$labels, `[[`, "", "label")
        pooled <- seq.int(2, length(values) - length(x$TE))
        studies <- tail(values, length(x$TE))
        expect_identical(values[pooled], rep("", length(pooled)))
        expect_true(all(nzchar(studies)))
        expect_false(any(studies == "MISSING"))
      }
    }
  }
})
