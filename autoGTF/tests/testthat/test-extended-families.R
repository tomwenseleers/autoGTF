test_that("Harmonised ZIP, ZINB, DM, Student-t, sparse_tensor, and confirm_thinning work in autoGTF", {
  set.seed(101)
  dims <- c(18L, 14L, 10L)
  U1 <- matrix(rnorm(dims[1] * 2), dims[1], 2)
  U2 <- matrix(rnorm(dims[2] * 2), dims[2], 2)
  U3 <- matrix(rnorm(dims[3] * 2), dims[3], 2)
  eta <- array(0, dims)
  for (q in 1:2) eta <- eta + outer(outer(U1[, q], U2[, q]), U3[, q])

  # 1. ZINB 3-way tensor with 35% dropout + NAs
  Y_zinb <- array(rnbinom(prod(dims), mu = exp(1.0 + 0.5 * eta), size = 2.5), dims)
  Y_zinb[runif(prod(dims)) < 0.35] <- 0
  Y_zinb[sample.int(prod(dims), 40)] <- NA
  f_z <- gtf(Y_zinb, family = gtf_zinb(), max_rank = 4, ncores = 2)
  expect_s3_class(f_z, "autoGTF")
  expect_gte(f_z$k, 1L)
  expect_true(!is.null(f_z$pi0))

  # 2. ZIP
  Y_zip <- array(rpois(prod(dims), exp(0.9 + 0.5 * eta)), dims)
  Y_zip[runif(prod(dims)) < 0.3] <- 0
  f_zip <- gtf(Y_zip, family = gtf_zip(), max_rank = 4, ncores = 2)
  expect_gte(f_zip$k, 1L)

  # 3. Overdispersed Dirichlet-Multinomial along mode 3
  A_dm <- exp(0.5 + 0.4 * eta)
  Y_dm <- array(0, dims)
  for (i in seq_len(dims[1])) for (j in seq_len(dims[2])) {
    g <- rgamma(dims[3], shape = A_dm[i, j, ], rate = 1)
    Y_dm[i, j, ] <- as.numeric(rmultinom(1, 300, g / sum(g)))
  }
  f_dm <- gtf(Y_dm, family = gtf_dm(mode = 3L), max_rank = 4, ncores = 2)
  expect_gte(f_dm$k, 1L)

  # 4. Student-t robust tensor
  Y_t <- 2.0 * eta + array(rnorm(prod(dims), sd = 0.4), dims)
  Y_t[sample.int(prod(dims), 40)] <- Y_t[sample.int(prod(dims), 40)] + 25
  f_t <- gtf(Y_t, family = gtf_student_t(df = 4), max_rank = 4, ncores = 2)
  expect_equal(f_t$k, 2L)

  # 5. Sparse COO tensor input (sparse_tensor)
  nz <- which(Y_zip > 0, arr.ind = TRUE)
  st <- sparse_tensor(nz, Y_zip[nz], dims, missing_as_na = FALSE)
  f_sp <- gtf(st, family = poisson("log"), max_rank = 3, ncores = 2)
  expect_s3_class(f_sp, "autoGTF")

  # 6. Single-tensor Poisson count thinning
  Y_p <- array(rpois(prod(dims), exp(1.5 + 0.6 * eta)), dims)
  ct <- confirm_thinning(Y_p, train_frac = 0.5, family = poisson("log"), max_rank = 3, ncores = 2)
  expect_gte(length(ct$confirmed_terms), 1L)
})
