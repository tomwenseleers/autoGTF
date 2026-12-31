# Universal composite rank-cap testing on independent replicate arrays
set.seed(13)

# 1. 3-way neuroimaging tensor (12 channels x 10 frequencies x 8 epochs, rank = 2)
dims <- c(12L, 10L, 8L)
U1 <- qr.Q(qr(matrix(rnorm(dims[1] * 2L), dims[1], 2L)))
U2 <- qr.Q(qr(matrix(rnorm(dims[2] * 2L), dims[2], 2L)))
U3 <- qr.Q(qr(matrix(rnorm(dims[3] * 2L), dims[3], 2L)))
sig_3d <- 18 * outer(outer(U1[, 1L], U2[, 1L]), U3[, 1L]) +
          13 * outer(outer(U1[, 2L], U2[, 2L]), U3[, 2L])

Y_tr  <- sig_3d + array(rnorm(prod(dims), sd = 1), dims)
Y_val <- sig_3d + array(rnorm(prod(dims), sd = 1), dims)

# Fit strictly on training replicate, then certify CP rank caps 0..3 on validation
fit <- gtf(Y_tr, ic = "prediction", max_rank = 4L, ncores = 1L)
vr_tensor <- validate_rank(Y_val, predict(fit), ranks = 0:3,
                           dispersion = fit$dispersion,
                           unknown_scale = TRUE, control = "FWER", alpha = 0.05)
print(vr_tensor[, c("rank", "rss_lower", "log_e", "p_value", "confirmed")],
      digits = 3, row.names = FALSE)

# 2. Multi-response reduced-rank regression with design & nuisance intercept
n <- 24L; p <- 6L; q <- 8L
X_tr  <- matrix(rnorm(n * p), n, p)
X_val <- matrix(rnorm(n * p), n, p)
B_true <- tcrossprod(matrix(rnorm(p * 2L), p, 2L), matrix(rnorm(q * 2L), q, 2L)) * 1.4
mu0 <- seq(-1, 1, length.out = q)
Y_reg_val <- matrix(rep(mu0, each = n), n, q) + X_val %*% B_true +
  matrix(rnorm(n * q, sd = 0.8), n, q)
pred_val  <- matrix(rep(mu0, each = n), n, q) + X_val %*% B_true

vr_reg <- validate_rank(Y_reg_val, pred_val, ranks = 0:3, dispersion = 0.64,
                        design = X_val, nuisance = matrix(1, n, 1L),
                        control = "FDR", alpha = 0.05)
print(vr_reg[, c("rank", "rss_lower", "log_e", "adjusted", "confirmed")],
      digits = 3, row.names = FALSE)
