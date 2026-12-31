# On-demand sub-tensor prediction & missing-survey imputation with predict()
set.seed(42)

# Spatio-temporal ecological abundance tensor: 12 sites x 10 months x 14 species
dims <- c(12L, 10L, 14L)
site_grad  <- seq(-1.4, 1.4, length.out = dims[1])
month_wave <- sin(seq(0, 2 * pi, length.out = dims[2]))
sp_load1   <- c(rep(1.0, 7L), rep(-0.6, 7L))
sp_load2   <- rep(c(0.9, -0.8), length.out = dims[3])
sp_base    <- rnorm(dims[3], mean = 1.6, sd = 0.4)

eta_true <- array(rep(sp_base, each = dims[1] * dims[2]), dims) +
  0.65 * outer(outer(site_grad, month_wave), sp_load1) +
  0.50 * outer(outer(rev(site_grad), cos(seq(0, pi, length.out = dims[2]))), sp_load2)
mu_true <- exp(eta_true)
Y_eco <- array(rpois(prod(dims), mu_true), dims)

# Hold out 12% random cells plus one full site-month survey as NA
held <- array(runif(prod(dims)) < 0.12, dims)
held[2L, 6L, ] <- TRUE
Y_obs <- Y_eco
Y_obs[held] <- NA

# Fit without materialising full arrays in memory (useful for huge tensors)
fit_cp <- gtf(Y_obs, family = poisson("log"), main_effects = 3L,
              ic = "prediction", max_rank = 4L, materialize = FALSE, ncores = 1L)
cat("Stored mu is NULL when materialize = FALSE:", is.null(fit_cp$mu), "\n")

# Full prediction on both response (expected count) and link (log-rate) scales
mu_hat  <- predict(fit_cp, type = "response")
eta_hat <- predict(fit_cp, type = "link")
cat(sprintf("Held-out log-rate r = %.3f | count R^2 = %.3f\n",
            cor(eta_hat[held], eta_true[held]),
            cor(mu_hat[held], mu_true[held])^2))

# Memory-efficient slice query: first 3 sites, all months, 3 focal species
focal_counts <- predict(fit_cp, indices = list(1:3, NULL, c(1L, 5L, 12L)),
                        type = "response")
dim(focal_counts)  # 3 x 10 x 3
stopifnot(max(abs(focal_counts - mu_hat[1:3, , c(1L, 5L, 12L)])) < 1e-10)

# Sub-tensor prediction also works identically on Masked EM-HOOI Tucker fits
Y_gauss <- eta_true + array(rnorm(prod(dims), sd = 0.35), dims)
Y_gauss[held] <- NA
fit_tk <- gtf(Y_gauss, model = "tucker", ic = "prediction",
              max_rank = c(3L, 3L, 3L), materialize = FALSE, ncores = 1L)
slice_tk <- predict(fit_tk, indices = list(2L, 6L, NULL))
cat(sprintf("Tucker imputation: held-out r = %.3f | missing site-2 month-6 slice r = %.3f\n",
            cor(predict(fit_tk)[held], eta_true[held]),
            cor(as.numeric(slice_tk), eta_true[2L, 6L, ])))
