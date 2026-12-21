metabind_prediction_selection_models <- function() {
  data(Fleiss1993bin)
  ma <- metabin(d.asp, n.asp, d.plac, n.plac, data = Fleiss1993bin,
                studlab = study, sm = "RR",
                subgroup = c("A", "A", "B", "B", "A", "B", "A"),
                subgroup.name = "First classification", prediction = TRUE,
                prediction.subgroup = FALSE)
  mb <- update(ma, subgroup = c("X", "Y", "X", "Y", "X", "Y", "X"),
                subgroup.name = "Second classification", prediction = FALSE,
                prediction.subgroup = TRUE)
  list(overall = ma, subgroup = mb)
}

test_that("metabind retains overall and subgroup prediction settings", {
  mas <- metabind_prediction_selection_models()
  mb <- metabind(mas$overall, mas$subgroup)
  expect_equal(unique(mb$predict$id), 1)
  expect_equal(unique(mb$subgroup$predict$id), 2)

  tab <- as.data.frame(mb, drop_all_NA = FALSE)
  pi <- tab[tab$type == "Prediction interval", ]
  subgroup <- pi[!is.na(pi$subgroup.levels), ]
  pooled <- pi[is.na(pi$subgroup.levels), ]
  expect_equal(subgroup$id, c(2, 2))
  expect_equal(as.numeric(subgroup$lower.w),
                as.numeric(mas$subgroup$lower.predict.w))
  expect_equal(subgroup$method.interval,
                rep(unname(mas$subgroup$method.predict), 2))
  expect_true(all(is.na(subgroup$lower)))
  expect_equal(pooled$id, 1)
  expect_equal(pooled$lower, unname(mas$overall$lower.predict))
  expect_true(is.na(pooled$lower.w))
  pooled.only <- subset(as.data.frame(mb, subgroup = FALSE),
                         type == "Prediction interval")
  expect_equal(pooled.only$id, pooled$id)
  expect_equal(pooled.only$lower, pooled$lower)

  overridden <- metabind(mas$overall, mas$subgroup, prediction = FALSE)
  expect_null(overridden$predict)
  expect_null(overridden$subgroup$predict)

  selected <- metabind(mas$overall, mas$subgroup, prediction = c(TRUE, FALSE))
  expect_equal(unique(selected$predict$id), 1)
  expect_equal(unique(selected$subgroup$predict$id), 1)

  mas$subgroup[["prediction"]] <- NULL
  legacy <- metabind(mas$subgroup, mas$subgroup)
  expect_null(legacy$predict)
  expect_equal(nrow(legacy$subgroup$predict), 4)
})

test_that("subgroup-only prediction intervals reach tables and forest plots", {
  mas <- metabind_prediction_selection_models()
  subgroup <- metabind(mas$subgroup, mas$subgroup)
  overall <- metabind(mas$overall, mas$overall)
  has.section <- function(x, ...) {
    any(capture.output(print(x, details.methods = FALSE, ...)) ==
        "Prediction interval")
  }
  expect_true(has.section(subgroup))
  expect_true(has.section(summary(subgroup)))
  expect_false(has.section(subgroup, prediction = FALSE))
  expect_false(has.section(overall))

  plotted <- function(x, ...) {
    draw <- issue_forest_draw(x, details = FALSE, ...)
    labels <- unlist(lapply(draw$cols$col.studlab$labels,
                             function(g) as.character(g$label)))
    grep(" \\(prediction\\)$", labels, value = TRUE)
  }
  expect_length(plotted(subgroup), 4)
  expect_length(plotted(subgroup, prediction = FALSE), 0)
  expect_length(plotted(overall), 0)

  only.pi <- metabind(mas$subgroup, mas$subgroup, common = FALSE, random = FALSE)
  expect_true(has.section(only.pi))
  expect_equal(nrow(as.data.frame(only.pi)), 4)
  draw <- issue_forest_draw(only.pi, details = FALSE)
  labels <- unlist(lapply(draw$cols$col.studlab$labels,
                           function(g) as.character(g$label)))
  expect_equal(sum(labels %in% c("X", "Y")), 4)
})

test_that("overall prediction intervals plot without selected subgroup rows", {
  mas <- metabind_prediction_selection_models()
  overall <- metabind(mas$overall, mas$overall, common = FALSE, random = FALSE)
  pooled <- as.data.frame(overall, subgroup = FALSE)
  expect_equal(nrow(pooled), 2)
  expect_silent(tab <- as.data.frame(overall))
  expect_equal(tab, pooled)
  expect_equal(pooled$lower, rep(unname(mas$overall$lower.predict), 2))

  expected <- capture.output(print(overall, overall = TRUE, details.methods = FALSE))
  actual <- capture.output(print(summary(overall), overall = TRUE,
                                 details.methods = FALSE))
  expect_true("Overall results" %in% expected)
  expect_false("Subgroup meta-analysis results" %in% expected)
  expect_identical(actual, expected)

  draw <- issue_forest_draw(overall, details = FALSE)
  labels <- unlist(lapply(draw$cols$col.studlab$labels,
                           function(g) as.character(g$label)))
  expect_true("First classification" %in% labels)
  expect_false(any(labels %in% c("A", "B")))
  expect_warning(forest(overall, overall = FALSE), "Nothing to show")
})

test_that("details include prediction methods from both scopes", {
  mas <- metabind_prediction_selection_models()
  ma <- update(mas$subgroup, method.predict = "HK")
  mb <- metabind(mas$overall, ma)
  output <- capture.output(print(mb, details.methods = TRUE))
  expect_true(any(grepl("t-distribution", output, fixed = TRUE)))
  expect_true(any(grepl("Hartung-Knapp.*prediction interval", output)))
})

test_that("forest plots retain pooled-only analyses with different study sets", {
  mas <- metabind_prediction_selection_models()
  other <- update(mas$subgroup, subset = seq_len(6))
  mb <- metabind(mas$overall, other, common = FALSE, random = FALSE)
  expect_false(mb$samedata)

  draw <- metabind_render_pdf(mb, overall = TRUE, backtransf = FALSE)
  rows <- draw$result$data$id == 1
  expect_equal(sum(rows), 1)
  expect_equal(draw$result$data$lower.orig[rows],
                unname(mas$overall$lower.predict))
  expect_equal(draw$args$x$studlab[rows], "Prediction interval")
  expect_equal(sum(draw$result$data$id == 2), 2)

  subgroup <- metabind_render_pdf(mb, overall = FALSE, backtransf = FALSE)
  expect_equal(subgroup$result$data$id, c(2, 2))
})

test_that("overall metabind output uses one statistic column for z and t", {
  mas <- metabind_prediction_selection_models()
  ma <- update(mas$overall, prediction = FALSE, method.random.ci = "HK")
  output <- capture.output(print(metabind(ma, ma), details.methods = FALSE))
  expect_match(output[3], "z\\|t +p-value +df")
})

test_that("metabind summary inherits the overall selection from print", {
  mas <- metabind_prediction_selection_models()
  ma <- update(mas$overall, subset = seq_len(6), prediction = FALSE)
  mb <- metabind(mas$overall, ma)
  output <- function(x, ...) capture.output(print(x, details.methods = FALSE, ...))
  expect_false(mb$samedata)
  expect_identical(output(summary(mb)), output(mb))
  expect_true("Overall results" %in% output(summary(mb), overall = TRUE))

  shared <- metabind(mas$overall, mas$overall)
  expect_true("Overall results" %in% output(summary(shared)))
  expect_false("Overall results" %in% output(summary(shared), overall = NULL))
  expect_error(output(summary(shared), prediction = NULL), "prediction")
})
