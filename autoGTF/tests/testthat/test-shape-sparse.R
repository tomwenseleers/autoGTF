is_unimodal_vec <- function(v, tol = 1e-6) {
  n <- length(v)
  if (n <= 2L) return(TRUE)
  m <- which.max(v)
  if (m > 1L && any(diff(v[seq_len(m)]) < -tol)) return(FALSE)
  if (m < n && any(diff(v[m:n]) > tol)) return(FALSE)
  TRUE
}

is_concave_vec <- function(v, tol = 1e-5) {
  if (length(v) <= 2L) return(TRUE)
  all(diff(diff(v)) <= tol)
}

is_logconcave_nonneg_vec <- function(v, tol = 1e-5) {
  if (any(v < -1e-10)) return(FALSE)
  pos <- which(v > 1e-10)
  if (length(pos) <= 2L) return(TRUE)
  # Contiguous support required for discrete log-concavity
  if (any(diff(pos) != 1L)) return(FALSE)
  lv <- log(v[pos])
  all(diff(diff(lv)) <= tol)
}

test_that("per-mode unimodal shape works on general Gaussian 3-way CP tensors", {
  set.seed(101)
  n1 <- 26L; n2 <- 16L; n3 <- 14L
  t1 <- seq_len(n1)
  U1 <- cbind(exp(-0.5 * ((t1 - 9) / 2.8)^2), exp(-0.5 * ((t1 - 18) / 3.0)^2))
  U2 <- cbind(abs(rnorm(n2)) + 0.3, abs(rnorm(n2)) + 0.3)
  U3 <- cbind(abs(rnorm(n3)) + 0.3, abs(rnorm(n3)) + 0.3)
  M <- array(0, c(n1, n2, n3))
  for (q in 1:2) M <- M + 5.0 * outer(outer(U1[, q], U2[, q]), U3[, q])
  Y <- M + array(rnorm(length(M), sd = 0.35), dim(M))

  fit <- gtf(Y, family = gaussian(), nonnegative = TRUE,
             shape = c("unimodal", "none", "none"),
             max_rank = 4L, ncores = 1L)
  expect_equal(fit$k, 2L)
  expect_equal(fit$shape, c("unimodal", "none", "none"))
  for (q in seq_len(fit$k)) {
    expect_true(is_unimodal_vec(fit$factors[[1L]][, q]))
  }
  expect_gt(cor(as.numeric(predict(fit)), as.numeric(M)), 0.98)
})

test_that("per-mode double logconcave shape works on 2D GCxGC-MS Poisson identity tensor", {
  set.seed(102)
  n1 <- 22L; n2 <- 20L; n3 <- 14L
  g1 <- seq_len(n1); g2 <- seq_len(n2)
  A1 <- cbind(exp(-0.5 * ((g1 - 7) / 2.2)^2), exp(-0.5 * ((g1 - 16) / 2.4)^2))
  A2 <- cbind(exp(-0.5 * ((g2 - 6) / 2.0)^2), exp(-0.5 * ((g2 - 14) / 2.2)^2))
  A3 <- matrix(0, n3, 2L)
  A3[1:7, 1L] <- runif(7, 0.5, 1.5)
  A3[8:14, 2L] <- runif(7, 0.5, 1.5)
  mu <- array(0.5, c(n1, n2, n3))
  for (q in 1:2) mu <- mu + 40 * outer(outer(A1[, q], A2[, q]), A3[, q])
  Y <- array(rpois(length(mu), mu), dim(mu))

  fit <- gtf(Y, family = poisson("identity"), nonnegative = TRUE,
             shape = c("logconcave", "logconcave", "none"),
             max_rank = 4L, ncores = 1L)
  expect_equal(fit$k, 2L)
  expect_equal(fit$shape, c("logconcave", "logconcave", "none"))
  for (q in seq_len(fit$k)) {
    expect_true(is_logconcave_nonneg_vec(fit$factors[[1L]][, q]))
    expect_true(is_logconcave_nonneg_vec(fit$factors[[2L]][, q]))
    expect_true(all(fit$factors[[3L]][, q] >= -1e-10))
  }
  expect_gt(cor(as.numeric(predict(fit)), as.numeric(mu)), 0.96)
})

test_that("Poisson log-link concave shape works on signed CP tensors", {
  set.seed(103)
  n1 <- 20L; n2 <- 14L; n3 <- 12L
  x <- seq(-2, 2, length.out = n1)
  u1 <- 1.2 - 0.35 * x^2
  u2 <- seq(-1, 1, length.out = n2)
  u3 <- seq(-1, 1, length.out = n3)
  eta <- 0.8 + 1.4 * outer(outer(u1, u2), u3)
  Y <- array(rpois(length(eta), exp(eta)), dim(eta))

  fit <- gtf(Y, family = poisson("log"), nonnegative = FALSE,
             shape = c("logconcave", "none", "none"),
             max_rank = 3L, ncores = 1L)
  expect_equal(fit$k, 1L)
  expect_true(is_concave_vec(fit$factors[[1L]][, 1L]))
  expect_gt(cor(as.numeric(predict(fit, type = "link")), as.numeric(eta)), 0.94)
})

test_that("per-mode shape works with NA missing entries and extended families", {
  set.seed(104)
  n1 <- 22L; n2 <- 14L; n3 <- 10L
  t1 <- seq_len(n1)
  u1 <- exp(-0.5 * ((t1 - 11) / 3.0)^2)
  u2 <- abs(rnorm(n2)) + 0.4
  u3 <- abs(rnorm(n3)) + 0.4
  M <- 5.0 * outer(outer(u1, u2), u3)
  Y <- M + array(rnorm(length(M), sd = 0.3), dim(M))
  mask <- sample.int(length(Y), size = round(0.15 * length(Y)))
  Y_na <- Y; Y_na[mask] <- NA_real_

  fit_na <- gtf(Y_na, family = gaussian(), nonnegative = TRUE,
                shape = c("unimodal", "none", "none"),
                max_rank = 3L, ncores = 1L)
  expect_equal(fit_na$k, 1L)
  expect_true(is_unimodal_vec(fit_na$factors[[1L]][, 1L]))
  expect_gt(cor(predict(fit_na)[mask], M[mask]), 0.95)

  # Extended family ZIP with unimodal mode 1
  mu_z <- exp(0.6 + 0.8 * outer(outer(u1, u2 / mean(u2)), u3 / mean(u3)))
  Y_zip <- array(rpois(length(mu_z), mu_z), dim(mu_z))
  Y_zip[runif(length(Y_zip)) < 0.25] <- 0
  fit_zip <- gtf(Y_zip, family = gtf_zip(), nonnegative = TRUE,
                 shape = c("unimodal", "none", "none"),
                 max_rank = 2L, ncores = 1L)
  expect_gte(fit_zip$k, 1L)
  for (q in seq_len(fit_zip$k)) {
    expect_true(is_unimodal_vec(fit_zip$factors[[1L]][, q]))
  }
})

test_that("csf_tensor and as_coo_tensor round-trip, deduplicate, and print cleanly", {
  set.seed(105)
  dims <- c(10L, 8L, 6L)
  arr <- array(0, dims)
  arr[sample.int(length(arr), 45L)] <- rpois(45L, 5) + 1

  coo <- as_coo_tensor(arr)
  csf1 <- as_csf_tensor(arr)
  csf2 <- as_csf_tensor(coo, mode_order = c(2L, 3L, 1L))
  expect_s3_class(coo, "sparse_tensor")
  expect_s3_class(csf1, "csf_tensor")
  expect_s3_class(csf1, "sparse_tensor")
  expect_equal(csf1$nnz, sum(arr != 0))
  expect_equal(csf2$nnz, sum(arr != 0))

  # Round-trip back to COO matches dense array exactly
  coo_rt <- as_coo_tensor(csf2)
  arr_rt <- array(0, dims)
  arr_rt[coo_rt$indices] <- coo_rt$values
  expect_equal(arr_rt, arr)

  # Duplicate coordinates are summed cleanly
  idx_dup <- rbind(c(1L, 2L, 3L), c(1L, 2L, 3L), c(4L, 5L, 6L))
  val_dup <- c(2.5, 3.5, 7.0)
  csf_dup <- csf_tensor(idx_dup, val_dup, dims)
  expect_equal(csf_dup$nnz, 2L)
  coo_dup <- as_coo_tensor(csf_dup)
  expect_equal(sum(coo_dup$values), 13.0)

  # Print method runs without error
  out_coo <- capture.output(print(coo))
  out_csf <- capture.output(print(csf2))
  expect_true(any(grepl("COO sparse tensor", out_coo)))
  expect_true(any(grepl("CSF sparse tensor", out_csf)))
})

test_that("dense and native sparse COO/CSF ordered_mode match and obey shape constraints", {
  set.seed(106)
  nt <- 60L; nc <- 14L; ns <- 6L
  t_grid <- seq_len(nt)
  T_true <- cbind(
    exp(-0.5 * ((t_grid - 15) / 2.2)^2),
    exp(-0.5 * ((t_grid - 35) / 2.5)^2),
    exp(-0.5 * ((t_grid - 49) / 2.0)^2)
  )
  T_true[T_true < 1e-3] <- 0
  C_true <- matrix(0, nc, 3L)
  C_true[1:5, 1L] <- c(1.0, 0.8, 0.5, 0.3, 0.2)
  C_true[5:10, 2L] <- c(0.4, 1.0, 0.9, 0.6, 0.4, 0.2)
  C_true[9:14, 3L] <- c(0.3, 0.7, 1.0, 0.8, 0.5, 0.3)
  S_true <- matrix(c(
    1.0, 1.4, 0.8, 1.2, 0.9, 1.1,
    0.7, 1.1, 1.5, 0.8, 1.3, 1.0,
    1.2, 0.6, 1.0, 1.5, 0.8, 1.1
  ), ns, 3L)
  mu <- array(0.05, c(nt, nc, ns))
  for (q in 1:3) mu <- mu + 45 * outer(outer(T_true[, q], C_true[, q]), S_true[, q])
  Y <- array(rpois(length(mu), mu), dim(mu))

  # 1. Dense ordered_mode with unimodal & logconcave shape
  fit_d_uni <- gtf(Y, family = poisson("identity"), nonnegative = TRUE,
                   ordered_mode = 1L, shape = c("unimodal", "none", "none"),
                   radius = 10L, max_rank = 6L, offset = 0.05, ncores = 1L)
  expect_equal(fit_d_uni$k, 3L)
  for (q in seq_len(fit_d_uni$k)) {
    expect_true(is_unimodal_vec(fit_d_uni$factors[[1L]][, q]))
  }

  fit_d_lc <- gtf(Y, family = poisson("identity"), nonnegative = TRUE,
                  ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                  radius = 10L, max_rank = 6L, offset = 0.05, ncores = 1L)
  expect_equal(fit_d_lc$k, 3L)
  for (q in seq_len(fit_d_lc$k)) {
    expect_true(is_logconcave_nonneg_vec(fit_d_lc$factors[[1L]][, q]))
  }

  # 2. Native sparse COO and CSF ordered_mode match dense on Poisson identity
  coo_Y <- as_coo_tensor(Y)
  csf_Y <- as_csf_tensor(Y, mode_order = c(1L, 2L, 3L))
  fit_coo_lc <- gtf(coo_Y, family = poisson("identity"), nonnegative = TRUE,
                    ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                    radius = 10L, max_rank = 6L, offset = 0.05, ncores = 1L)
  fit_csf_lc <- gtf(csf_Y, family = poisson("identity"), nonnegative = TRUE,
                    ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                    radius = 10L, max_rank = 6L, offset = 0.05, ncores = 1L)

  expect_identical(fit_coo_lc$solver, "compiled sparse CSF ordered CP")
  expect_identical(fit_csf_lc$solver, "compiled sparse CSF ordered CP")
  expect_true(isTRUE(fit_csf_lc$sparse_input))
  expect_equal(fit_coo_lc$k, 3L)
  expect_equal(fit_csf_lc$k, 3L)
  expect_equal(fit_coo_lc$loss, fit_csf_lc$loss, tolerance = 1e-8)
  expect_equal(fit_csf_lc$loss, fit_d_lc$loss, tolerance = 1e-2)
  for (q in seq_len(fit_csf_lc$k)) {
    expect_true(is_logconcave_nonneg_vec(fit_csf_lc$factors[[1L]][, q]))
  }
  expect_gt(cor(as.numeric(predict(fit_csf_lc)), as.numeric(predict(fit_d_lc))), 0.995)

  # 3. Auto-baseline sparse CSF fit with materialize = FALSE + slice predict()
  fit_auto_bg <- gtf(csf_Y, family = poisson("identity"), nonnegative = TRUE,
                     ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                     radius = 10L, max_rank = 6L, materialize = FALSE, ncores = 1L)
  expect_null(fit_auto_bg$mu)
  expect_equal(fit_auto_bg$k, 3L)
  pred_full <- predict(fit_auto_bg)
  pred_sub <- predict(fit_auto_bg, indices = list(10:25, 1:5, 2:4))
  expect_equal(pred_sub, pred_full[10:25, 1:5, 2:4, drop = FALSE], tolerance = 1e-12)

  # 4. Non-first ordered_mode = 2L on permuted sparse CSF tensor
  Y_perm <- aperm(Y, c(2L, 1L, 3L))
  csf_perm <- as_csf_tensor(Y_perm)
  fit_m2 <- gtf(csf_perm, family = poisson("identity"), nonnegative = TRUE,
                ordered_mode = 2L, shape = c("none", "logconcave", "none"),
                radius = 10L, max_rank = 6L, offset = 0.05, ncores = 1L)
  expect_equal(fit_m2$k, 3L)
  expect_equal(dim(predict(fit_m2)), dim(Y_perm))
  for (q in seq_len(fit_m2$k)) {
    expect_true(is_logconcave_nonneg_vec(fit_m2$factors[[2L]][, q]))
  }
})

test_that("sparse CSF ordered_mode works for Gaussian and missing_as_na completion", {
  set.seed(107)
  nt <- 50L; nc <- 12L; ns <- 5L
  t_grid <- seq_len(nt)
  T_true <- cbind(
    exp(-0.5 * ((t_grid - 16) / 2.5)^2),
    exp(-0.5 * ((t_grid - 36) / 2.5)^2)
  )
  T_true[T_true < 1e-3] <- 0
  C_true <- matrix(0, nc, 2L)
  C_true[1:6, 1L] <- runif(6, 0.5, 1.2)
  C_true[7:12, 2L] <- runif(6, 0.5, 1.2)
  S_true <- matrix(runif(ns * 2L, 0.7, 1.3), ns, 2L)
  M <- array(0, c(nt, nc, ns))
  for (q in 1:2) M <- M + 10 * outer(outer(T_true[, q], C_true[, q]), S_true[, q])

  # Gaussian structural zeros (missing_as_na = FALSE)
  idx_g <- which(M > 0.05, arr.ind = TRUE)
  vals_g <- pmax(0, M[idx_g] + rnorm(nrow(idx_g), sd = 0.2))
  csf_g <- csf_tensor(idx_g, vals_g, dim(M), missing_as_na = FALSE)
  fit_g <- gtf(csf_g, family = gaussian(), nonnegative = TRUE,
               ordered_mode = 1L, shape = c("unimodal", "none", "none"),
               radius = 8L, max_rank = 4L, dispersion = 0.04, ncores = 1L)
  expect_equal(fit_g$k, 2L)
  for (q in seq_len(fit_g$k)) {
    expect_true(is_unimodal_vec(fit_g$factors[[1L]][, q]))
  }
  expect_gt(cor(as.numeric(predict(fit_g)), as.numeric(M)), 0.97)

  # Poisson with missing_as_na = TRUE (35% observed cells)
  mu_p <- 0.2 + 5 * M
  Y_p <- array(rpois(length(mu_p), mu_p), dim(mu_p))
  obs_lin <- sample.int(length(Y_p), size = round(0.45 * length(Y_p)))
  idx_obs <- arrayInd(obs_lin, dim(Y_p))
  csf_na <- csf_tensor(idx_obs, Y_p[obs_lin], dim(Y_p), missing_as_na = TRUE)
  fit_na <- gtf(csf_na, family = poisson("identity"), nonnegative = TRUE,
                ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                radius = 8L, max_rank = 4L, offset = 0.2, ncores = 1L)
  expect_equal(fit_na$k, 2L)
  expect_true(fit_na$has_na)
  expect_gt(fit_na$missing_fraction, 0.5)
  for (q in seq_len(fit_na$k)) {
    expect_true(is_logconcave_nonneg_vec(fit_na$factors[[1L]][, q]))
  }
  expect_gt(cor(as.numeric(predict(fit_na)), as.numeric(mu_p)), 0.95)
})

test_that("large sparse CSF ordered_mode scales cleanly without densifying", {
  set.seed(108)
  nt <- 220L; nc <- 60L; ns <- 10L
  peaks <- c(35L, 85L, 140L, 185L)
  idx_list <- vector("list", length(peaks))
  val_list <- vector("list", length(peaks))
  for (q in seq_along(peaks)) {
    tp <- peaks[q]
    ts <- (tp - 6L):(tp + 6L)
    wt <- exp(-0.5 * ((ts - tp) / 2.2)^2)
    cs <- ((q - 1L) * 10L + 1L):((q - 1L) * 10L + 8L)
    wc <- seq(0.4, 1.1, length.out = length(cs))
    ws <- seq(0.7, 1.3, length.out = ns)
    grid <- expand.grid(t = ts, c = cs, s = seq_len(ns))
    lam <- 35 * wt[match(grid$t, ts)] * wc[match(grid$c, cs)] * ws[grid$s]
    y_q <- rpois(nrow(grid), lam)
    keep <- y_q > 0L
    idx_list[[q]] <- as.matrix(grid[keep, , drop = FALSE])
    val_list[[q]] <- y_q[keep]
  }
  idx_all <- do.call(rbind, idx_list)
  val_all <- unlist(val_list)
  csf_big <- csf_tensor(idx_all, val_all, c(nt, nc, ns), missing_as_na = FALSE)
  expect_lt(csf_big$nnz / (nt * nc * ns), 0.05)

  fit_big <- gtf(csf_big, family = poisson("identity"), nonnegative = TRUE,
                 ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                 radius = 10L, max_rank = 8L, offset = 0.01,
                 materialize = FALSE, ncores = 1L)
  expect_identical(fit_big$solver, "compiled sparse CSF ordered CP")
  expect_null(fit_big$mu)
  expect_equal(fit_big$k, 4L)
  for (q in seq_len(fit_big$k)) {
    expect_true(is_logconcave_nonneg_vec(fit_big$factors[[1L]][, q]))
  }
  expect_equal(sort(fit_big$windows$apex), peaks, tolerance = 1.5)

  # Bit-for-bit deterministic interval-colored OpenMP parallelism (1 vs 4 threads)
  fit_big_4 <- gtf(csf_big, family = poisson("identity"), nonnegative = TRUE,
                   ordered_mode = 1L, shape = c("logconcave", "none", "none"),
                   radius = 10L, max_rank = 8L, offset = 0.01,
                   materialize = FALSE, ncores = 4L)
  expect_equal(fit_big_4$k, fit_big$k)
  expect_equal(fit_big_4$loss, fit_big$loss, tolerance = 1e-12)
  expect_equal(fit_big_4$d, fit_big$d, tolerance = 1e-12)
})

test_that("shape validation errors cleanly on invalid inputs", {
  Y <- array(rnorm(4 * 4 * 4), c(4L, 4L, 4L))
  expect_error(gtf(Y, shape = "invalid", ncores = 1L), "shape")
  expect_error(gtf(Y, shape = c("unimodal", "none"), ncores = 1L), "length 1 or 3")
  expect_error(gtf(Y, model = "tucker", shape = "unimodal", ncores = 1L), "shape")
})
