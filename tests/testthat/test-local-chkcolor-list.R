test_that("chkcolor_list accepts NULL only for explicitly allowed elements", {
  values <- list(a = 1, b = 2, c = NULL)
  original <- values
  expect_error(meta:::chkcolor_list(values), "values.c", fixed = TRUE)
  expect_silent(meta:::chkcolor_list(values, NULL.ok = "c"))
  expect_error(meta:::chkcolor_list(values, NULL.ok = "a"), "values.c", fixed = TRUE)
  expect_identical(values, original)

  values <- list(a = NULL, b = "red", c = NULL)
  expect_silent(meta:::chkcolor_list(values, NULL.ok = c("a", "c")))
  expect_error(meta:::chkcolor_list(values, NULL.ok = "a"), "values.c", fixed = TRUE)
  expect_error(meta:::chkcolor_list(values, NULL.ok = "c"), "values.a", fixed = TRUE)
})

test_that("chkcolor_list skips length checks only for permitted NULL values", {
  expect_silent(meta:::chkcolor_list(list(a = NULL), length = list(a = 1),
                                    NULL.ok = "a"))
  for (value in list(character(), numeric(), c("red", "blue"))) {
    values <- list(a = value)
    expect_error(meta:::chkcolor_list(values, length = list(a = 1), NULL.ok = "a"),
                 "values.a", fixed = TRUE)
  }
  expect_silent(meta:::chkcolor_list(list(a = c("red", "blue"), b = NULL),
                                    length = list(a = 2), NULL.ok = "b"))
})

test_that("chkcolor_list still validates non-NULL colours and existing arguments", {
  for (value in list(TRUE, list("red"), function() "red")) {
    values <- list(a = value, b = NULL)
    expect_error(meta:::chkcolor_list(values, NULL.ok = c("a", "b")),
                 "values.a", fixed = TRUE)
  }
  expect_silent(meta:::chkcolor_list(list(a = 1, b = "red", c = NA_character_),
                                    list(a = 1, b = 1, c = 1), TRUE))
  expect_error(meta:::chkcolor_list(list(a = NULL), one = NA, NULL.ok = "a"),
               "logical")
})
