make_cp_test <- function(dims, k, d, nn = FALSE, sparse_modes = rep(FALSE, length(dims)), sparsity = 0.25) {
  M <- length(dims)
  factors <- lapply(seq_len(M), function(m) {
    U <- matrix(if (nn) abs(rnorm(dims[m] * k)) + 0.1 else rnorm(dims[m] * k), dims[m], k)
    if (sparse_modes[m]) {
      s <- max(3L, round(dims[m] * sparsity))
      for (q in seq_len(k)) {
        idx <- sample.int(dims[m], s)
        v <- rep(0, dims[m])
        v[idx] <- if (nn) runif(s, 0.5, 1.5) else rnorm(s)
        U[, q] <- v
      }
    }
    sweep(U, 2L, sqrt(colSums(U^2)), "/")
  })
  eta <- array(0, dim = dims)
  for (q in seq_len(k)) {
    t1 <- factors[[1L]][, q]
    for (m in 2:M) t1 <- outer(t1, factors[[m]][, q])
    eta <- eta + d[q] * t1
  }
  list(eta = eta, factors = factors, d = d)
}

test_that("Gaussian CP recovers null and true rank for orders M = 2, 3, 4 and centred tensors", {
  set.seed(202)
  # Null M=3 and M=4
  E3 <- array(rnorm(16 * 18 * 20), dim = c(16, 18, 20))
  expect_identical(bestrankGTF(E3, ic = "prediction", ncores = 2L)$k, 0L)
  expect_identical(bestrankGTF(E3, ic = "support", ncores = 2L)$k, 0L)
  E4 <- array(rnorm(9 * 9 * 9 * 9), dim = c(9, 9, 9, 9))
  expect_identical(bestrankGTF(E4, ic = "prediction", ncores = 2L)$k, 0L)

  # M=2 matrix special case
  s2 <- make_cp_test(c(40, 50), 3L, c(35, 28, 22))
  Y2 <- s2$eta + matrix(rnorm(2000), 40, 50)
  f2 <- bestrankGTF(Y2, ic = "prediction", ncores = 2L)
  expect_identical(f2$k, 3L)

  # M=3 CP + centring + BIC / Chen-Li
  s3 <- make_cp_test(c(18, 20, 22), 3L, c(38, 32, 26))
  Y3 <- s3$eta + array(rnorm(length(s3$eta)), dim = dim(s3$eta))
  f3 <- bestrankGTF(Y3, ic = "prediction", ncores = 2L)
  expect_identical(f3$k, 3L)
  expect_gt(1 - sum((s3$eta - f3$mu)^2) / sum((s3$eta - mean(s3$eta))^2), 0.90)
  expect_identical(bestrankGTF(Y3, ic = "bic", ncores = 2L)$k, 3L)
  expect_identical(bestrankGTF(Y3, ic = "support", ncores = 2L)$k, 3L)
  f_cl <- bestrankGTF(Y3, ic = "chen_li", ncores = 2L)
  expect_s3_class(f_cl, "bestrankGTF")
  expect_true(f_cl$k >= 3L)

  # Across-mode centring along modes 1 and 2
  sh1 <- array(rnorm(20 * 22, sd = 3), dim = c(1, 20, 22))
  Y3c <- Y3 + array(rep(sh1, each = 18), dim = c(18, 20, 22))
  f3c <- bestrankGTF(Y3c, center = c(1L), ic = "prediction", ncores = 2L)
  expect_identical(f3c$k, 3L)
  expect_equal(predict(f3c), f3c$mu, tolerance = 1e-10)
  expect_equal(predict(f3c, indices = list(1:4, 2:6, NULL)),
               f3c$mu[1:4, 2:6, , drop = FALSE], tolerance = 1e-10)

  # M=4 CP
  s4 <- make_cp_test(c(10, 10, 10, 10), 3L, c(40, 34, 28))
  Y4 <- s4$eta + array(rnorm(length(s4$eta)), dim = dim(s4$eta))
  f4 <- bestrankGTF(Y4, ic = "prediction", ncores = 2L)
  expect_identical(f4$k, 3L)
  expect_gt(1 - sum((s4$eta - f4$mu)^2) / sum((s4$eta - mean(s4$eta))^2), 0.92)
})

test_that("Sparse CP recovers exact rank and improves accuracy over dense CP", {
  set.seed(203)
  ssp <- make_cp_test(c(20, 32, 32), 3L, c(34, 29, 25),
                      sparse_modes = c(FALSE, TRUE, TRUE), sparsity = 0.25)
  Y <- ssp$eta + array(rnorm(length(ssp$eta)), dim = dim(ssp$eta))
  f_sp <- bestrankGTF(Y, sparse = c(2L, 3L), ic = "prediction", ncores = 2L)
  f_dn <- bestrankGTF(Y, sparse = FALSE, ic = "prediction", ncores = 2L)
  expect_identical(f_sp$k, 3L)
  expect_lt(sum((ssp$eta - f_sp$mu)^2), sum((ssp$eta - f_dn$mu)^2))
  expect_true(all(colSums(f_sp$factors[[2L]] != 0) <= 12L))
  expect_true(all(colSums(f_sp$factors[[3L]] != 0) <= 12L))
})

test_that("Exponential-family GCP works across Poisson, Binomial, NB2, Gamma, main_effects, and R fallback", {
  set.seed(204)
  # Poisson log with additive main effects
  sp_p <- make_cp_test(c(18, 20, 22), 2L, c(40, 34))
  b1 <- rnorm(18, sd = 0.4)
  eta_p <- 1.2 + sp_p$eta / 3 + array(rep(b1, times = 20 * 22), dim = c(18, 20, 22))
  Yp <- array(rpois(length(eta_p), exp(eta_p)), dim = dim(eta_p))
  fp <- bestrankGTF(Yp, family = poisson("log"), main_effects = 1L, ic = "prediction", ncores = 2L)
  expect_identical(fp$k, 2L)
  expect_gt(cor(as.numeric(eta_p), as.numeric(fp$eta)), 0.90)

  # Binomial logit
  sp_b <- make_cp_test(c(16, 18, 20), 2L, c(34, 28))
  eta_b <- sp_b$eta / 2.5
  Yb <- array(rbinom(length(eta_b), 10L, plogis(eta_b)) / 10, dim = dim(eta_b))
  fb <- bestrankGTF(Yb, family = binomial("logit"), trials = 10L, ic = "prediction", ncores = 2L)
  expect_identical(fb$k, 2L)
  expect_gt(cor(as.numeric(plogis(eta_b)), as.numeric(fb$mu)), 0.88)

  # NB2 auto-theta
  sp_nb <- make_cp_test(c(18, 18, 20), 2L, c(44, 36))
  eta_nb <- 1.5 + sp_nb$eta / 3
  Ynb <- array(rnbinom(length(eta_nb), mu = exp(eta_nb), size = 10), dim = dim(eta_nb))
  fnb <- bestrankGTF(Ynb, family = gtf_nb(), ic = "prediction", ncores = 2L)
  expect_identical(fnb$k, 2L)
  expect_true(fnb$theta > 4 && fnb$theta < 25)

  # Gamma log
  sp_g <- make_cp_test(c(16, 18, 18), 2L, c(24, 20))
  eta_g <- 1.0 + sp_g$eta / 4
  Yg <- array(rgamma(length(eta_g), shape = 25, scale = exp(eta_g) / 25), dim = dim(eta_g))
  fg <- bestrankGTF(Yg, family = Gamma("log"), ic = "prediction", ncores = 2L)
  expect_identical(fg$k, 2L)
  expect_gt(cor(as.numeric(eta_g), as.numeric(fg$eta)), 0.90)

  # Pure R fallback (compiled = FALSE) matches compiled path on small Poisson tensor
  Ysmall <- Yp[1:10, 1:10, 1:10]
  fc1 <- bestrankGTF(Ysmall, family = poisson("log"), ic = "prediction", compiled = TRUE, ncores = 1L)
  fc0 <- bestrankGTF(Ysmall, family = poisson("log"), ic = "prediction", compiled = FALSE, ncores = 1L)
  expect_identical(fc1$k, fc0$k)
  expect_equal(fc1$gic, fc0$gic, tolerance = 1e-2)
})
