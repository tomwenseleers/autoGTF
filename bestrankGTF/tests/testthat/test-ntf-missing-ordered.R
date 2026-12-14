make_nn_cp <- function(dims, k, d, sparsity = 0.45) {
  M <- length(dims)
  factors <- lapply(seq_len(M), function(m) {
    U <- matrix(0, dims[m], k)
    s <- max(3L, round(dims[m] * sparsity))
    for (q in seq_len(k)) {
      idx <- if (m < M) sample.int(dims[m], s) else seq_len(dims[m])
      U[idx, q] <- runif(length(idx), 0.4, 1.4)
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

test_that("Bregman NTF recovers exact rank across Euclidean, Poisson-KL, Gamma-IS, and NB2", {
  set.seed(301)
  # Euclidean NTF
  s1 <- make_nn_cp(c(18, 20, 20), 3L, c(55, 48, 42))
  Y1 <- s1$eta + array(rnorm(length(s1$eta)), dim = dim(s1$eta))
  f1 <- bestrankGTF(Y1, family = gaussian("identity"), nonnegative = TRUE, ic = "prediction", ncores = 2L)
  expect_identical(f1$k, 3L)
  expect_true(all(vapply(f1$factors, function(U) min(U) >= 0, logical(1L))))

  # Poisson-KL NTF
  s2 <- make_nn_cp(c(18, 20, 20), 3L, c(350, 300, 260))
  Y2 <- array(rpois(length(s2$eta), s2$eta + 0.5), dim = dim(s2$eta))
  f2 <- bestrankGTF(Y2, family = poisson("identity"), nonnegative = TRUE, offset = 0.5, ic = "prediction", ncores = 2L)
  expect_identical(f2$k, 3L)
  expect_gt(1 - sum((s2$eta + 0.5 - f2$mu)^2) / sum((s2$eta - mean(s2$eta))^2), 0.98)

  # Gamma Itakura-Saito NTF
  s3 <- make_nn_cp(c(16, 18, 18), 3L, c(70, 60, 52))
  mu3 <- s3$eta + 0.5
  Y3 <- array(rgamma(length(mu3), shape = 25, scale = mu3 / 25), dim = dim(mu3))
  f3 <- bestrankGTF(Y3, family = Gamma("identity"), nonnegative = TRUE, offset = 0.5,
                    dispersion = 1 / 25, ic = "prediction", ncores = 2L)
  expect_identical(f3$k, 3L)
  expect_gt(1 - sum((mu3 - f3$mu)^2) / sum((mu3 - mean(mu3))^2), 0.98)

  # NB2 identity NTF
  Y4 <- array(rnbinom(length(s2$eta), mu = s2$eta + 0.5, size = 30), dim = dim(s2$eta))
  f4 <- bestrankGTF(Y4, family = gtf_nb(theta = 30, link = "identity"), nonnegative = TRUE,
                    offset = 0.5, ic = "prediction", ncores = 2L)
  expect_identical(f4$k, 3L)
})

test_that("Missing-data tensor completion handles NA natively across Gaussian, Poisson, and NTF", {
  set.seed(302)
  # Gaussian CP with 25% NA
  s <- make_nn_cp(c(18, 20, 22), 3L, c(55, 48, 42))
  Y <- s$eta + array(rnorm(length(s$eta)), dim = dim(s$eta))
  mask <- sample.int(length(Y), round(0.25 * length(Y)))
  Y_na <- Y; Y_na[mask] <- NA
  f_g <- bestrankGTF(Y_na, ic = "prediction", ncores = 2L)
  expect_identical(f_g$k, 3L)
  expect_gt(1 - sum((s$eta[mask] - f_g$mu[mask])^2) / sum((s$eta[mask] - mean(s$eta[mask]))^2), 0.85)
  expect_equal(f_g$missing_fraction, 0.25, tolerance = 1e-3)

  # KL-NTF with 20% NA
  Yp <- array(rpois(length(s$eta), 5 * s$eta + 0.5), dim = dim(s$eta))
  mask_p <- sample.int(length(Yp), round(0.20 * length(Yp)))
  Yp_na <- Yp; Yp_na[mask_p] <- NA
  f_kl <- bestrankGTF(Yp_na, family = poisson("identity"), nonnegative = TRUE,
                      offset = 0.5, ic = "prediction", ncores = 2L)
  expect_identical(f_kl$k, 3L)
  expect_gt(cor(5 * s$eta[mask_p] + 0.5, f_kl$mu[mask_p]), 0.95)
})

test_that("Ordered 3-way multi-sample PARAFAC recovers exact compounds and respects mode permutation", {
  set.seed(303)
  nt <- 160L; nc <- 24L; ns <- 5L; K <- 10L
  apices <- round(seq(14, 146, length.out = K))
  T_tr <- matrix(0, nt, K); C_tr <- matrix(0, nc, K)
  S_tr <- matrix(runif(ns * K, 0.5, 1.8), ns, K)
  for (q in seq_len(K)) {
    T_tr[, q] <- exp(-0.5 * ((seq_len(nt) - apices[q]) / 2.8)^2)
    T_tr[T_tr[, q] < 1e-3, q] <- 0
    C_tr[sample.int(nc, 4L), q] <- runif(4L, 25, 70)
  }
  mu <- array(0.5, dim = c(nt, nc, ns))
  for (q in seq_len(K)) {
    mu <- mu + array(as.numeric(outer(as.numeric(outer(T_tr[, q], C_tr[, q])), S_tr[, q])),
                     dim = c(nt, nc, ns))
  }
  Y <- array(rpois(length(mu), mu), dim = c(nt, nc, ns))
  f_m1 <- bestrankGTF(Y, family = poisson("identity"), nonnegative = TRUE,
                      ordered_mode = 1L, radius = 14L, ic = "prediction",
                      scope = "local", ncores = 2L)
  expect_identical(f_m1$k, K)
  expect_gt(1 - sum((mu - f_m1$mu)^2) / sum((mu - mean(mu))^2), 0.99)
  # Permutation invariance: move time mode to mode 2 (samples x scans x channels)
  Y_p <- aperm(Y, c(3L, 1L, 2L))
  f_m2 <- bestrankGTF(Y_p, family = poisson("identity"), nonnegative = TRUE,
                      ordered_mode = 2L, radius = 14L, ic = "prediction",
                      scope = "local", ncores = 2L)
  expect_identical(f_m2$k, K)
  expect_equal(dim(f_m2$mu), dim(Y_p))
})

test_that("OpenMP determinism, validate_terms, print, summary, and error checks work", {
  set.seed(304)
  s <- make_nn_cp(c(16, 18, 20), 3L, c(50, 42, 36))
  Y <- s$eta + array(rnorm(length(s$eta)), dim = dim(s$eta))
  f1 <- bestrankGTF(Y, ic = "prediction", ncores = 1L)
  f2 <- bestrankGTF(Y, ic = "prediction", ncores = 2L)
  expect_equal(f1$mu, f2$mu, tolerance = 1e-12)
  expect_identical(f1$k, f2$k)

  # Split-sample validation with missing entries in held-out tensor
  Y_val <- s$eta + array(rnorm(length(s$eta)), dim = dim(s$eta))
  Y_val[sample.int(length(Y_val), 200L)] <- NA
  vt <- validate_terms(f1, Y_val)
  expect_equal(nrow(vt), f1$k)
  expect_true(all(vt$confirmed))

  # Print and summary run cleanly
  expect_output(print(f1), "bestrankGTF")
  expect_output(summary(f1), "Dispersion")

  # Input guards
  expect_error(bestrankGTF(1:10), "array")
  expect_error(bestrankGTF(Y, ncores = 0L), "ncores")
  expect_error(bestrankGTF(Y, ic = "support", null_draws = 5L, alpha = 0.05), "null_draws")
})
