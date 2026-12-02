test_that("multi_model_rss equals fitting each model's full design", {
  set.seed(1)
  nT <- 120; V <- 25; nK <- 3; nP <- 5
  X <- array(rnorm(nT * nK * nP), c(nT, nK, nP))
  y <- matrix(rnorm(nT * V, 10), nT)
  for (X2 in list(NULL, matrix(rnorm(nT * 4), nT), cbind(matrix(rnorm(nT * 4), nT), diag(nT)[, c(5, 60)]))) {
    rss <- multi_model_rss(y, X, X2)
    for (pp in seq_len(nP)) {
      full <- cbind(X[, , pp], 1, X2)
      resid <- qr.resid(qr(full), y)
      expect_equal(rss[, pp], sqrt(colSums(resid^2) / (nT - ncol(full))), tolerance = 1e-10)
    }
  }
})

test_that("GLM_multi picks the first minimum and NA when every model ties", {
  set.seed(2)
  nT <- 80
  X <- array(rnorm(nT * 2 * 3), c(nT, 2, 3))
  X[, , 3] <- X[, , 1]  # models 1 and 3 identical: ties go to model 1
  y <- matrix(rnorm(nT * 10), nT)
  fit <- GLM_multi(y, X, X2 = NULL, verbose = 0)
  expect_true(all(fit$bestmodel %in% c(1, 2)))
  one <- GLM_multi(y, X[, , 1, drop = FALSE], X2 = NULL, verbose = 0)
  expect_identical(one$bestmodel, rep(NA, ncol(y)))
})
