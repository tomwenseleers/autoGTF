test_that("autoGTF masked EM-HOOI Tucker completion and ordered_mode NA completion work cleanly", {
  # 1. Masked EM-HOOI Tucker recovery at 25% MCAR missingness
  set.seed(201)
  dims <- c(18L, 16L, 20L)
  U1 <- qr.Q(qr(matrix(rnorm(dims[1] * 2L), dims[1], 2L)))
  U2 <- qr.Q(qr(matrix(rnorm(dims[2] * 2L), dims[2], 2L)))
  U3 <- qr.Q(qr(matrix(rnorm(dims[3] * 3L), dims[3], 3L)))
  G <- array(0, dim = c(2L, 2L, 3L))
  G[1, 1, 1] <- 28; G[2, 2, 2] <- 25; G[1, 2, 3] <- 22; G[2, 1, 3] <- 20
  # Reconstruct true tensor
  unfold <- function(A, m) {
    d <- dim(A); p <- c(m, seq_along(d)[-m])
    B <- aperm(A, p); dim(B) <- c(d[m], length(A) / d[m]); B
  }
  fold <- function(mat, m, d) {
    p <- c(m, seq_along(d)[-m]); aperm(array(mat, dim = d[p]), order(p))
  }
  mprod <- function(A, M, m) {
    d <- dim(A); dn <- d; dn[m] <- nrow(M); fold(M %*% unfold(A, m), m, dn)
  }
  T0 <- mprod(mprod(mprod(G, U1, 1L), U2, 2L), U3, 3L)
  Y <- T0 + array(rnorm(prod(dims), sd = 0.8), dim = dims)
  mask <- array(runif(prod(dims)) < 0.25, dim = dims)
  Y_na <- Y; Y_na[mask] <- NA_real_

  fit_tk <- gtf(Y_na, model = "tucker", ic = "prediction", ncores = 1L)
  expect_true(fit_tk$has_na)
  expect_equal(fit_tk$solver, "EM-HOOI")
  expect_equal(fit_tk$ranks, c(2L, 2L, 3L))
  pred_tk <- predict(fit_tk)
  expect_true(all(is.finite(pred_tk)))
  r2_held <- 1 - sum((T0[mask] - pred_tk[mask])^2) / sum((T0[mask] - mean(T0[mask]))^2)
  expect_gt(r2_held, 0.90)

  # Null tensor with 25% NA returns rank (0,0,0)
  Y_null <- array(rnorm(prod(dims)), dim = dims)
  Y_null[mask] <- NA_real_
  fit_null <- gtf(Y_null, model = "tucker", dispersion = 1, ic = "prediction", ncores = 1L)
  expect_equal(fit_null$ranks, c(0L, 0L, 0L))

  # 2. Ordered 3-way PARAFAC with 15% NA (regression test for 0 * NA bug)
  set.seed(202)
  nt <- 60L; nc <- 12L; ns <- 6L
  t1 <- exp(-0.5 * ((seq_len(nt) - 20) / 2.5)^2)
  t2 <- exp(-0.5 * ((seq_len(nt) - 42) / 2.5)^2)
  c1 <- c(1, 1, 1, rep(0, nc - 3))
  c2 <- c(rep(0, 6), 1, 1, 1, rep(0, nc - 9))
  s1 <- seq(0.8, 1.5, length.out = ns)
  s2 <- seq(1.5, 0.8, length.out = ns)
  M_ord <- 0.5 + 60 * outer(outer(t1, c1), s1) + 60 * outer(outer(t2, c2), s2)
  Y_ord <- array(rpois(nt * nc * ns, lambda = M_ord), dim = c(nt, nc, ns))
  mask_o <- array(runif(nt * nc * ns) < 0.15, dim = c(nt, nc, ns))
  Y_ord_na <- Y_ord; Y_ord_na[mask_o] <- NA_real_

  fit_ord <- gtf(Y_ord_na, family = poisson("identity"), nonnegative = TRUE,
                 ordered_mode = 1L, radius = 10L, ic = "prediction", ncores = 1L)
  expect_true(fit_ord$has_na)
  expect_equal(fit_ord$k, 2L)
  pred_ord <- predict(fit_ord)
  expect_true(all(is.finite(pred_ord)))
  expect_gt(cor(M_ord[mask_o], pred_ord[mask_o]), 0.95)
})
