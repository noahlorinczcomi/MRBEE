make_cov <- function(sx, sy, rho = 0.2) {
  m <- length(sx)
  A <- array(0, c(m, 2, 2))
  for (i in seq_len(m)) A[i, , ] <- matrix(c(sx[i]^2, rho * sx[i] * sy[i],
    rho * sx[i] * sy[i], sy[i]^2), 2, 2)
  A
}

test_that("empirical detector matches the stated variance and Student t formulas", {
  x <- c(-1.4, -0.8, -0.1, 0.2, 0.7, 1.8)
  A <- make_cov(rep(0.2, 6), rep(0.3, 6))
  ref <- c(1L, 2L, 4L, 5L, 6L)
  z <- imrpdetect(x, 0.25, A, ref, var.est = "empirical", FDR = FALSE)
  df <- length(ref) - 1L
  s2 <- var(x[ref]) * (length(ref) - 1L) / df
  expect_equal(z$df, df)
  expect_equal(z$var.res, rep(s2, length(x)), tolerance = 1e-14)
  expect_equal(z$p.raw, 2 * pt(-abs(x / sqrt(s2)), df), tolerance = 1e-14)
  expect_identical(z$p.value, z$p.raw)
  expect_identical(z$reference, ref)
  expect_identical(z$scale.method, "moments")
  expect_false(z$fallback)
  expect_true(is.na(z$tau2))
  expect_equal(imrpdetect(x, 0.25, A, ref, var.est = "variance", FDR = FALSE)$p.raw,
    z$p.raw, tolerance = 0)
  set.seed(991)
  adj <- FDRestimation::p.fdr(z$p.raw, adjust.method = "Sidak")$fdrs
  set.seed(991)
  expect_equal(imrpdetect(x, 0.25, A, ref, var.est = "empirical",
    FDR = TRUE)$p.value, adj, tolerance = 0)
  expect_error(imrpdetect(x, 0.25, A, ref, var.est = "robust"), "empirical|formula")
})

test_that("formula detector uses the per-IV quadratic covariance and raw moment tau", {
  m <- 50L
  x <- seq(-1.8, 2.2, length.out = m)
  sy <- seq(0.04, 0.09, length.out = m)
  sx <- seq(0.02, 0.06, length.out = m)
  A <- make_cov(sx / sy, rep(1, m), rho = -0.25)
  theta <- 0.4
  ref <- seq_len(m)
  z <- imrpdetect(x, theta, A, ref, var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  eraw <- x * sy
  vraw <- sy^2 + theta^2 * sx^2 - 2 * theta * (-0.25 * sx * sy)
  df <- m - 1L
  tau2 <- max(0, var(eraw) * (m - 1L) / df - mean(vraw))
  vr <- (vraw + tau2) / sy^2
  expect_equal(z$tau2, tau2, tolerance = 1e-14)
  expect_equal(z$var.res, vr, tolerance = 1e-14)
  expect_gt(diff(range(z$var.res)), 0)
  expect_equal(z$p.raw, 2 * pt(-abs(x / sqrt(vr)), df), tolerance = 1e-14)
  expect_identical(z$reference, ref)
  expect_identical(z$scale.method, "moments")
})

test_that("formula covariance is evaluated per IV for multiple theta parameters", {
  x <- c(-0.8, -0.2, 0.4, 1.1)
  theta <- c(0.3, -0.2)
  A <- array(0, c(4, 3, 3))
  for (i in 1:4) {
    B <- matrix(c(0.4 + i / 20, 0.03, -0.02,
      0.03, 0.7 + i / 15, 0.04,
      -0.02, 0.04, 1 + i / 10), 3, 3)
    A[i, , ] <- B
  }
  z <- imrpdetect(x, theta, A, 1:4, var.est = "formula", FDR = FALSE)
  w <- c(theta, -1)
  v <- vapply(1:4, function(i) drop(w %*% A[i, , ] %*% w), numeric(1))
  tau2 <- max(0, var(x) * 3 / 2 - mean(v))
  expect_equal(z$df, 2)
  expect_equal(z$tau2, tau2, tolerance = 1e-14)
  expect_equal(z$var.res, v + tau2, tolerance = 1e-14)
})

test_that("raw-unit scaling preserves formula p-values and scales tau quadratically", {
  x <- c(-1.2, -0.5, 0.1, 0.7, 1.5, 2.1)
  sy <- c(0.04, 0.05, 0.06, 0.07, 0.08, 0.09)
  sx <- rev(sy) / 2
  A <- make_cov(sx / sy, rep(1, length(sy)), rho = 0.2)
  ref <- seq_along(x)
  z1 <- imrpdetect(x, 0.3, A, ref, var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  z7 <- imrpdetect(x, 0.3, A, ref, var.est = "formula", FDR = FALSE,
    residual.scale = sy * 7)
  expect_equal(z7$p.raw, z1$p.raw, tolerance = 1e-13)
  expect_equal(z7$var.res, z1$var.res, tolerance = 1e-13)
  expect_equal(z7$tau2, 49 * z1$tau2, tolerance = 1e-13)
})

test_that("low reference count uses deterministic half-sample MAD fallback", {
  x <- c(-2, -1.1, -0.3, 0.2, 0.8, 1.5, 2.4)
  sy <- rep(0.05, length(x))
  A <- make_cov(rep(0.03, length(x)), sy)
  set.seed(418)
  z1 <- imrpdetect(x, 0, A, c(2L, 5L), var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  set.seed(418)
  z2 <- imrpdetect(x, 0, A, c(2L, 5L), var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  expect_true(z1$fallback)
  expect_identical(z1$scale.method, "mad")
  expect_length(z1$reference, ceiling(length(x) / 2))
  expect_true(all(c(2L, 5L) %in% z1$reference))
  expect_false(anyDuplicated(z1$reference) > 0)
  expect_identical(z1$reference, z2$reference)
  expect_identical(z1$p.raw, z2$p.raw)
  eraw <- x[z1$reference] * sy[z1$reference]
  mad0 <- 1.4826 * median(abs(eraw - median(eraw)))
  expect_equal(z1$estimated.variance,
    mad0^2 * (length(eraw) - 1) / (length(eraw) - 1), tolerance = 1e-14)

  ref <- c(1L, 2L, 3L, 4L)
  set.seed(1)
  a <- imrpdetect(x, 0, A, ref, var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  set.seed(2)
  b <- imrpdetect(x, 0, A, ref, var.est = "formula", FDR = FALSE,
    residual.scale = sy)
  expect_false(a$fallback)
  expect_identical(a$reference, ref)
  expect_identical(a$p.raw, b$p.raw)
})

test_that("zero residual variance has the declared exact boundary", {
  x <- c(0, 0, 0, 1)
  A <- make_cov(rep(0.1, 4), rep(0.2, 4))
  z <- imrpdetect(x, 0, A, 1:3, var.est = "empirical", FDR = FALSE)
  expect_identical(z$p.raw, c(1, 1, 1, 0))
  expect_true(all(z$var.res == 0))

  zt <- imrpdetect(rep(0, 4), 0, A, 1:4, var.est = "formula", FDR = FALSE,
    residual.scale = rep(1, 4))
  expect_equal(zt$tau2, 0)
  expect_true(all(is.finite(zt$p.raw)))
})

test_that("invalid public inputs fail clearly", {
  x <- 1:5
  A <- make_cov(rep(0.1, 5), rep(0.2, 5))
  expect_error(imrpdetect(x, 0, A, c(1L, 1L, 2L)), "duplic")
  expect_error(imrpdetect(x, 0, A, c(0L, 2L)), "index|indices|range")
  expect_error(imrpdetect(c(1, 2, NA, 4, 5), 0, A, 1:5), "finite")
  expect_error(imrpdetect(x, 0, A[1:4, , ], 1:4), "dimension|length|slice")
  expect_equal(imrpdetect(x, 0, A, 1:5, var.est = "formula",
    FDR = FALSE)$reference, 1:5)
  A2 <- make_cov(rep(0.1, 2), rep(0.2, 2))
  expect_error(imrpdetect(1:2, 0, A2, 1L, var.est = "empirical"),
    "n-p|exceed|Reference")
  expect_error(imrpdetect(x, c(0, 0), A, 1:5), "theta|dimension")
})
