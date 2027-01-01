test_that("native complex gtf CP & Tucker recover ranks, missing entries, and validate_terms", {
  set.seed(44)
  dims <- c(14L, 12L, 10L)
  f1 <- matrix(complex(real = rnorm(14 * 2), imaginary = rnorm(14 * 2)), 14, 2)
  f2 <- matrix(complex(real = rnorm(12 * 2), imaginary = rnorm(12 * 2)), 12, 2)
  f3 <- matrix(abs(rnorm(10 * 2)) + 0.5, 10, 2)
  Y0 <- array(0 + 0i, dim = dims)
  for (q in 1:2) Y0 <- Y0 + 7 * outer(outer(f1[, q], f2[, q]), f3[, q])
  Y <- Y0 + array(complex(real = rnorm(prod(dims), 0, 0.35),
                          imaginary = rnorm(prod(dims), 0, 0.35)), dim = dims)

  # 1. Complex CP (automatic rank)
  fit_cp <- gtf(Y, model = "cp", ic = "prediction", max_rank = 5L, sweeps = 6L, ncores = 1L)
  expect_s3_class(fit_cp, "autoGTF")
  expect_true(isTRUE(fit_cp$is_complex))
  expect_equal(fit_cp$k, 2L)
  expect_lt(sqrt(sum(Mod(predict(fit_cp) - Y0)^2) / sum(Mod(Y0)^2)), 0.12)

  # 2. Mixed real-nonnegative mode 3 + complex modes 1, 2
  fit_mix <- gtf(Y, model = "cp", nonnegative = c(FALSE, FALSE, TRUE),
                 ic = "prediction", max_rank = 5L, sweeps = 6L, ncores = 1L)
  expect_equal(fit_mix$k, 2L)
  expect_true(all(abs(Im(fit_mix$factors[[3L]])) < 1e-12))
  expect_true(all(Re(fit_mix$factors[[3L]]) >= 0))

  # 3. Complex Masked EM-HOOI Tucker with 30% missing entries
  Y_na <- Y
  Y_na[sample.int(length(Y), round(0.30 * length(Y)))] <- NA_complex_
  fit_tk <- gtf(Y_na, model = "tucker", ic = "prediction", ncores = 1L)
  expect_equal(fit_tk$ranks, c(2L, 2L, 2L))
  expect_lt(sqrt(sum(Mod(fit_tk$mu - Y0)^2) / sum(Mod(Y0)^2)), 0.18)

  # 4. Complex split-sample universal inference confirms both components
  Y_val <- Y0 + array(complex(real = rnorm(prod(dims), 0, 0.35),
                              imaginary = rnorm(prod(dims), 0, 0.35)), dim = dims)
  vt <- validate_terms(fit_cp, Y_val, control = "FWER", alpha = 0.05)
  expect_equal(nrow(vt), 2L)
  expect_true(all(vt$confirmed))
})
