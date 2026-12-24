test_that("effect test expressions preserve every layout and statistic style", {
  cases <- expand.grid(layout = c("ordinary", "bmj", "revman5", "jama"),
                       use_t = c(FALSE, TRUE),
                       print.stat = c(FALSE, TRUE),
                       label = c("", "Overall effect: ", "Subgroup effect: "),
                       pval = c("= 0.05", "< 0.001"),
                       separator = c(" = ", " : "),
                       stringsAsFactors = FALSE)
  for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    values <- list(tl = x$label, tt = "-2.340", tp = x$pval,
                   sep = x$separator, df = 7.3)
    if (!x$print.stat)
      expected <- switch(x$layout,
        bmj = substitute(paste(tl, " P", tp), values),
        revman5 = substitute(paste(tl, " P", tp), values),
        jama = substitute(paste(tl, " ", italic(P), tp), values),
        ordinary = substitute(paste(tl, " ", italic(p), tp), values))
    else if (x$use_t)
      expected <- switch(x$layout,
        bmj = substitute(paste(tl, t[df], sep, tt, ", P", tp), values),
        revman5 = substitute(paste(tl, t[df], sep, tt, " (P", tp, ")"),
                             values),
        jama = substitute(paste(tl, italic(t)[df], sep, tt,
                                " (", italic(P), tp, ")"), values),
        ordinary = substitute(paste(tl, italic(t)[df], sep, tt,
                                    " (", italic(p), tp, ")"), values))
    else
      expected <- switch(x$layout,
        bmj = substitute(paste(tl, Z, sep, tt, ", P", tp), values),
        revman5 = substitute(paste(tl, Z, sep, tt, " (P", tp, ")"), values),
        jama = substitute(paste(tl, italic(z), sep, tt,
                                " (", italic(P), tp, ")"), values),
        ordinary = substitute(paste(tl, italic(z), sep, tt,
                                    " (", italic(p), tp, ")"), values))

    actual <- meta:::format_effect_test(
      x$label, "-2.340", x$pval, use_t = x$use_t, df = 7.26,
      print.stat = x$print.stat, bmj = x$layout == "bmj",
      jama = x$layout == "jama", revman5 = x$layout == "revman5",
      hetseparator = x$separator)
    expect_identical(actual, expected, info = paste("case", i))
  }
})

test_that("effect test defaults and missing degrees of freedom are preserved", {
  expect_identical(
    meta:::format_effect_test("Effect: ", "NA", "= NA"),
    substitute(paste("Effect: ", italic(z), " = ", "NA",
                     " (", italic(p), "= NA", ")")))
  expect_identical(
    meta:::format_effect_test("", "2.00", "< 0.001", use_t = TRUE),
    substitute(paste("", italic(t)[NA_real_], " = ", "2.00",
                     " (", italic(p), "< 0.001", ")")))
})

test_that("effect test layout flags retain existing precedence", {
  for (print.stat in c(FALSE, TRUE)) {
    expect_identical(
      meta:::format_effect_test("", "1.00", "= 0.05", use_t = TRUE,
                               df = 4, print.stat = print.stat,
                               bmj = TRUE, revman5 = TRUE, jama = TRUE),
      meta:::format_effect_test("", "1.00", "= 0.05", use_t = TRUE,
                               df = 4, print.stat = print.stat, bmj = TRUE))
    expect_identical(
      meta:::format_effect_test("", "1.00", "= 0.05",
                               print.stat = print.stat,
                               revman5 = TRUE, jama = TRUE),
      meta:::format_effect_test("", "1.00", "= 0.05",
                               print.stat = print.stat, revman5 = TRUE))
  }
})
