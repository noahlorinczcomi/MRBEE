test_that("all MR estimators report causal t inference and formula diagnostics", {
  set.seed(712)
  n <- 60L
  bX <- matrix(rnorm(n * 2, sd = 0.4), n, 2)
  byse <- seq(0.07, 0.13, length.out = n)
  bXse <- matrix(0.03, n, 2)
  by <- drop(bX %*% c(0.3, -0.2)) + rnorm(n, sd = byse)
  fits <- list(
    MRBEE.IMRP(by, bX, byse, bXse, diag(3), var.est = "formula", FDR = FALSE),
    MRBEE.IMRP.Egger(by, bX, byse, bXse, diag(3), var.est = "formula", FDR = FALSE),
    MRBEE.IMRP.UV(by, bX[, 1], byse, bXse[, 1], diag(2),
      var.est = "formula", FDR = FALSE)
  )
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    p <- c(2L, 3L, 1L)[i]
    expect_equal(fit$theta.df, sum(fit$delta == 0) - p)
    expect_equal(fit$p.value,
      2 * pt(-abs(fit$theta / fit$theta.se), fit$theta.df))
    expect_equal(unname(fit$theta.conf.int[, 1]),
      unname(c(fit$theta) - qt(0.975, fit$theta.df) * fit$theta.se))
    expect_equal(unname(fit$theta.conf.int[, 2]),
      unname(c(fit$theta) + qt(0.975, fit$theta.df) * fit$theta.se))
    expect_equal(fit$iv.df, length(fit$iv.reference) - p)
    expect_true(is.finite(fit$tau2) && fit$tau2 >= 0)
    expect_equal(fit$iv.p.value, fit$iv.p.raw)
    expect_length(fit$iv.var.res, n)
  }
})

test_that("the existing multivariable point equation is preserved", {
  set.seed(713)
  n <- 40L
  bX <- matrix(rnorm(n * 2, sd = 0.5), n, 2)
  bXse <- matrix(0.02, n, 2)
  byse <- seq(0.08, 0.12, length.out = n)
  by <- drop(bX %*% c(0.4, -0.2)) + rnorm(n, sd = byse)
  fit <- MRBEE.IMRP(by, bX, byse, bXse, diag(3), max.iter = 1,
    maxdiff = 1e6, FDR = FALSE)
  X <- bX / byse
  y <- by / byse
  A <- IVweight(rep(1, n), bXse / byse, diag(3))
  valid <- which(fit$iv.p.raw > 0.05)
  C <- biasterm(A, valid)
  H <- crossprod(X[valid, ]) - C[1:2, 1:2]
  expected <- solve(H, crossprod(X[valid, ], y[valid]) - C[3, 1:2])
  expect_equal(unname(fit$theta), unname(expected), tolerance = 1e-12)
  expect_true(is.na(fit$tau2))
})

test_that("only the previous detected valid set supplies the next reference", {
  set.seed(714)
  n <- 40L
  bx <- rnorm(n, sd = 0.5)
  by <- 0.3 * bx + rnorm(n, sd = 0.1)
  original <- imrpdetect
  refs <- list()
  local_mocked_bindings(imrpdetect = function(...) {
    args <- list(...)
    refs[[length(refs) + 1L]] <<- args$indvalid
    ans <- original(...)
    ans$p.value <- c(rep(1, 15), rep(0, 25))
    ans
  }, .package = "MRBEE")
  fit <- MRBEE.IMRP.UV(by, bx, rep(0.1, n), rep(0.02, n), diag(2),
    max.iter = 2, FDR = FALSE)
  expect_identical(refs[[2]], 1:15)
  expect_true(fit$iv.fallback)
  expect_length(fit$iv.reference, 20)
  expect_equal(sum(fit$delta == 0), 15)
})

test_that("residuals outside a sufficient valid set cannot inflate tau", {
  x <- c(-2, -1, -0.3, 0.2, 0.8, 1.5, 2, 3, 4, 5)
  A <- IVweight(rep(0.2, 10), rep(0.1, 10), diag(2))
  first <- imrpdetect(x, 0.3, A, 1:6, "formula", FDR = FALSE)
  x[7:10] <- 1e6
  second <- imrpdetect(x, 0.3, A, 1:6, "formula", FDR = FALSE)
  expect_identical(first$tau2, second$tau2)
  expect_identical(first$p.raw[1:6], second$p.raw[1:6])
  expect_equal(imrpdetect(x, 0.3, A, 1:6, "ordinal", FDR = FALSE)$tau2,
    second$tau2)
})
