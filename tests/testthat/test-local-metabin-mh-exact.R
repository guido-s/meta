test_that("metabin() applies single-study MH.exact fallback with double-zero studies", {
  for (sm in c("OR", "DOR", "RR", "VE")) {
    m1 <- metabin(
      event.e = 0, n.e = 40, event.c = 4, n.c = 40,
      sm = sm, method = "MH"
    )
    m2 <- metabin(
      event.e = c(0, 0, 0), n.e = c(40, 40, 40),
      event.c = c(0, 4, 0), n.c = c(40, 40, 40),
      sm = sm, method = "MH"
    )
    expect_false(m2$MH.exact)
    expect_equal(m2$k, 1)
    expect_equal(m2$TE.common, m1$TE.common)
    expect_equal(m2$seTE.common, m1$seTE.common)
    expect_equal(m2$lower.common, m1$lower.common)
    expect_equal(m2$upper.common, m1$upper.common)
    expect_equal(m2$pval.common, m1$pval.common)
  }

  # Double all-event studies are also excluded for OR when allstudies = FALSE
  m1_or <- metabin(
    event.e = 0, n.e = 40, event.c = 4, n.c = 40,
    sm = "OR", method = "MH"
  )
  m_ae <- metabin(
    event.e = c(40, 0, 40), n.e = c(40, 40, 40),
    event.c = c(40, 4, 40), n.c = c(40, 40, 40),
    sm = "OR", method = "MH"
  )
  expect_false(m_ae$MH.exact)
  expect_equal(m_ae$k, 1)
  expect_equal(m_ae$TE.common, m1_or$TE.common)
  expect_equal(m_ae$seTE.common, m1_or$seTE.common)

  # When double-zero studies are retained (allstudies = TRUE or sm = "RD"),
  # k > 1 so MH.exact stays TRUE
  expect_warning(
    m_all <- metabin(
      event.e = c(0, 0, 0), n.e = c(40, 40, 40),
      event.c = c(0, 4, 0), n.c = c(40, 40, 40),
      sm = "OR", method = "MH", allstudies = TRUE
    ),
    "The Mantel-Haenszel confidence interval could not be calculated because no events",
    fixed = TRUE
  )
  expect_true(m_all$MH.exact)
  expect_equal(m_all$k, 3)

  m_rd <- metabin(
    event.e = c(0, 0, 0), n.e = c(40, 40, 40),
    event.c = c(0, 4, 0), n.c = c(40, 40, 40),
    sm = "RD", method = "MH"
  )
  expect_true(m_rd$MH.exact)
  expect_equal(m_rd$k, 3)
})

test_that("explicit Q.Cochrane follows the inherited pairwise method with DL", {
  make_pw <- function(method) {
    pairwise(
      treat = list(rep("A", 3), rep("B", 3)),
      event = list(c(3, 10, 25), c(8, 15, 6)),
      n = list(c(40, 50, 60), c(55, 40, 70)),
      studlab = 1:3, sm = "OR", method = method
    )
  }

  pw_mh <- make_pw("MH")
  expect_no_warning(
    mh <- metabin(pw_mh, method.tau = "DL", Q.Cochrane = TRUE)
  )
  expect_identical(mh$method, "MH")
  expect_true(mh$Q.Cochrane)
  expect_equal(mh$Q, sum(((mh$TE - mh$TE.common) / mh$seTE)^2))

  pw_iv <- make_pw("Inverse")
  expect_warning(
    iv <- metabin(pw_iv, method.tau = "DL", Q.Cochrane = TRUE),
    "Argument 'Q.Cochrane' only considered for Mantel-Haenszel method",
    fixed = TRUE
  )
  expect_identical(iv$method, "Inverse")
  expect_false(iv$Q.Cochrane)
  expect_gt(mh$Q, iv$Q)
})

test_that("Q.Cochrane falls back to ordinary DL for a nonfinite MH reference", {
  expect_warning(
    mh <- metabin(
      event.e = c(0, 0, 0), n.e = c(40, 50, 60),
      event.c = c(1, 4, 25), n.c = c(55, 40, 70),
      sm = "OR", method = "MH", method.tau = "DL",
      MH.exact = TRUE, Q.Cochrane = TRUE, warn = TRUE
    ),
    "The Mantel-Haenszel confidence interval could not be calculated because no events",
    fixed = TRUE
  )
  expect_identical(mh$TE.common, -Inf)
  expect_true(mh$Q.Cochrane)

  dl <- metagen(mh$TE, mh$seTE, sm = "OR", method.tau = "DL")
  expect_true(is.finite(mh$Q))
  expect_equal(mh$Q, dl$Q)
  expect_equal(mh$tau2, dl$tau2)
})
