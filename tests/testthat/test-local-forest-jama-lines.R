jama_lines_fixture <- function(subgroup = NULL) {
  metagen(c(-0.3, 0.2, 0.5, 0.1), c(0.15, 0.2, 0.25, 0.18),
          studlab = paste("Study", 1:4), subgroup = subgroup,
          method.tau = "DL", method.random.ci = "classic",
          common = TRUE, random = TRUE, prediction = FALSE)
}

capture_jama_lines <- function(x, ..., layout = "JAMA", header.line = TRUE) {
  observed <- NULL
  lines <- list(jama = list(), header = list())
  draw <- meta:::forest_meta_internal
  testthat::local_mocked_bindings(
    forest_meta_internal = function(...) {
      observed <<- list(...)
      do.call(draw, observed)
    },
    grid.lines = function(...) {
      args <- list(...)
      kind <- if (identical(args$gp$col, "magenta")) "jama" else
        if (identical(args$gp$col, "cyan")) "header" else NULL
      if (!is.null(kind)) {
        # A viewport may describe one column as either i or c(i, i).
        cols <- unique(grid::current.viewport()$layout.pos.col)
        lines[[kind]][[length(lines[[kind]]) + 1L]] <<- cols
      }
      grid::grid.lines(...)
    }, .package = "meta")

  grDevices::pdf(NULL, width = 12, height = 10)
  withr::defer(grDevices::dev.off())
  result <- forest(x, layout = layout, header.line = header.line,
                   col = list(jama.line = "magenta", header.line = "cyan"),
                   ...)
  list(args = observed, lines = lines,
       gap.mm = grid::convertWidth(result$colgap.forest.left,
                                  "mm", valueOnly = TRUE))
}

expect_jama_line_coverage <- function(captured) {
  args <- captured$args
  covered <- if (args$lsel) seq_len(2L * length(args$leftcols) - 1L) else
    integer(0)
  n.header <- if (!args$header.line) 0L else
    if (args$header.line.pos == "both") 2L else 1L
  n.rows <- if (args$header.line && !args$by)
    args$k.all + args$n.pooled else 0L

  for (kind in c("jama", "header")) {
    calls <- captured$lines[[kind]]
    expect_true(all(lengths(calls) == 1L), info = kind)
    columns <- as.integer(unlist(calls))
    n <- if (kind == "jama") n.rows else n.header
    expect_length(calls, length(covered) * n)
    expect_equal(sort(columns), rep(covered, each = n), info = kind)
    if (length(columns)) {
      expect_equal(max(columns), 2L * length(args$leftcols) - 1L)
      expect_false((2L * length(args$leftcols)) %in% columns)
      expect_false((2L * length(args$leftcols) + 1L) %in% columns)
    }
  }
}

for (explicit in c(FALSE, TRUE)) {
  for (legacy in c(FALSE, TRUE)) {
    test_that(paste("JAMA rules exclude the forest gap with",
                    if (explicit) "explicit" else "default", "columns and",
                    if (legacy) "legacy" else "named-list", "gaps"), {
      x <- jama_lines_fixture()
      for (gap in c("0mm", "3mm", "20mm")) {
        options <- if (legacy) list(colgap.forest.left = gap) else
          list(colgap = list(forest.left = gap))
        if (explicit)
          options <- c(options,
                       list(leftcols = c("studlab", "effect", "ci"),
                            rightcols = FALSE))
        captured <- do.call(capture_jama_lines, c(list(x = x), options))
        expect_true(captured$args$jama)
        expect_equal(captured$args$k.all, 4)
        expect_equal(captured$args$n.pooled, 2)
        if (explicit) {
          expect_identical(captured$args$leftcols,
                           c("col.studlab", "col.effect", "col.ci"))
          expect_false(captured$args$rsel)
        }
        expect_equal(captured$gap.mm,
                     as.numeric(sub("mm", "", gap)))
        expect_jama_line_coverage(captured)
      }
    })
  }
}

test_that("JAMA rules follow displayed pooled models and both header positions", {
  x <- jama_lines_fixture()
  for (common in c(FALSE, TRUE)) {
    for (random in c(FALSE, TRUE)) {
      captured <- capture_jama_lines(
        x, common = common, random = random, header.line = "both",
        leftcols = c("studlab", "effect", "ci"), rightcols = FALSE,
        colgap = list(forest.left = "20mm"))
      expect_equal(captured$args$n.pooled, as.integer(common) + as.integer(random))
      expect_identical(captured$args$header.line.pos, "both")
      expect_jama_line_coverage(captured)
    }
  }
})

test_that("JAMA rules stop at the last left column even with right columns", {
  x <- jama_lines_fixture()
  for (leftcols in list("studlab", c("studlab", "w.common", "w.random"))) {
    captured <- capture_jama_lines(
      x, leftcols = leftcols, rightcols = c("effect", "ci"),
      colgap = list(forest.left = "20mm"))
    expect_true(captured$args$lsel)
    expect_true(captured$args$rsel)
    expect_identical(captured$args$leftcols, paste0("col.", leftcols))
    expect_identical(captured$args$rightcols, c("col.effect", "col.ci"))
    expect_jama_line_coverage(captured)
  }
})

test_that("JAMA rules are absent without left columns or header lines", {
  x <- jama_lines_fixture()
  no.left <- capture_jama_lines(x, leftcols = FALSE, rightcols = FALSE)
  expect_false(no.left$args$lsel)
  expect_jama_line_coverage(no.left)
  expect_length(no.left$lines$jama, 0)
  expect_length(no.left$lines$header, 0)

  no.header <- capture_jama_lines(x, header.line = FALSE)
  expect_false(no.header$args$header.line)
  expect_jama_line_coverage(no.header)
  expect_length(no.header$lines$jama, 0)
  expect_length(no.header$lines$header, 0)
})

test_that("subgroup JAMA plots retain headers but omit study row rules", {
  x <- jama_lines_fixture(rep(c("First", "Second"), each = 2))
  captured <- capture_jama_lines(
    x, leftcols = c("studlab", "effect", "ci"), rightcols = FALSE)
  expect_true(captured$args$by)
  expect_jama_line_coverage(captured)
  expect_length(captured$lines$jama, 0)
  expect_gt(length(captured$lines$header), 0)
})

test_that("non-JAMA header lines still cover the whole plot", {
  x <- jama_lines_fixture()
  for (layout in c("meta", "meta8", "BMJ", "RevMan5")) {
    for (right in c(FALSE, TRUE)) {
      captured <- capture_jama_lines(
        x, layout = layout, leftcols = "studlab",
        rightcols = if (right) c("effect", "ci") else FALSE)
      args <- captured$args
      expect_false(args$jama)
      expect_true(args$lsel)
      expect_identical(args$rsel, right)
      expect_length(captured$lines$jama, 0)
      covered <- seq_len(if (right) 7L else 3L)
      expect_equal(as.integer(unlist(captured$lines$header)), covered)
      expect_true((2L * length(args$leftcols)) %in% covered)
      expect_true((2L * length(args$leftcols) + 1L) %in% covered)
    }
  }
})
