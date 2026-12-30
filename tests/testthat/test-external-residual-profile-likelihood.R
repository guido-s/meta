test_that("three-level residual profile limits match a subgroup rma.mv fit", {
  dat <- data.frame(
    yi = c(0.1, 0.6, 12, -0.4, 0.4, 0.7, 1.5, 2, 2.7, 1.6, 2.6, 2.7, 3.8),
    se = c(0.1, 0.2, 0.1, rep(c(0.15, 0.1, 0.2), length.out = 10)),
    cluster = c(1, 1, 2, 2, 2, rep(3:6, each = 2)),
    group = rep(c("A", "B"), c(7, 6)), id = 1:13)
  rho <- 0.6
  ma <- metagen(yi, se, data = dat, cluster = cluster, subgroup = group,
                exclude = id == 3, rho = rho, tau.common = TRUE,
                method.tau = "REML", method.tau.ci = "PL", level.hetstat = 0.9)

  retained <- dat[-3L, ]
  V <- rho * tcrossprod(retained$se) *
    outer(retained$cluster, retained$cluster, FUN = "==")
  diag(V) <- retained$se^2
  reference <- metafor::rma.mv(yi, V = V, mods = ~ group,
                               random = ~ 1 | cluster / id, data = retained,
                               method = "REML")
  limits <- vapply(1:2, function(i) {
    ci <- confint(reference, sigma2 = i, level = 90)$random
    unname(ci[paste0("sigma^2.", i), c("ci.lb", "ci.ub")])
  }, numeric(2))

  expect_true(ma$three.level)
  expect_equal(unname(ma$tau2.resid), reference$sigma2)
  expect_true(all(is.finite(limits)))
  expect_equal(unname(ma$lower.tau2.resid), limits[1, ], tolerance = 1e-6)
  expect_equal(unname(ma$upper.tau2.resid), limits[2, ], tolerance = 1e-6)
})
