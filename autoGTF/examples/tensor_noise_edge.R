# Analytic Sudakov-Fernique vs white-tensor Monte Carlo calibration
set.seed(2026)
dims <- c(8L, 10L, 12L)

# 1. Analytic Sudakov-Fernique / Borell-TIS squared injective-norm envelope
edge_sf <- tensor_noise_edge(dims, alpha = 0.05, draws = 0L, ncores = 1L)

# 2. Finite-sample white-tensor Monte Carlo calibration (compiled rank-1 ALS)
edge_mc <- tensor_noise_edge(dims, alpha = 0.05, draws = 40L,
                             n_starts = 4L, seed = 42L, ncores = 1L)

cat(sprintf("Analytic SF edge = %.1f | 95%% support threshold = %.1f\n",
            edge_sf$edge, edge_sf$support_threshold))
cat(sprintf("Monte Carlo median = %.1f | 95%% support threshold = %.1f\n",
            edge_mc$edge, edge_mc$support_threshold))

# 3. Pure-noise control check: gtf(..., ic = "support", null_draws = 39L)
Y_null <- array(rnorm(prod(dims)), dims)
fit_null <- gtf(Y_null, dispersion = 1, ic = "support", alpha = 0.05,
                null_draws = 39L, max_rank = 2L, ncores = 1L)
cat("Selected rank on pure white-noise tensor:", fit_null$k, "\n")

# Plot simulated white-tensor squared norms against calibrated thresholds
op <- par(mar = c(4, 4, 2.5, 1))
hist(edge_mc$draws, breaks = 12L, col = "#d9edf2", border = "#00798c",
     xlim = range(c(edge_mc$draws, edge_sf$support_threshold)),
     xlab = "Squared rank-1 injective norm",
     main = "White-Tensor Calibration (8 x 10 x 12)")
abline(v = c(edge_mc$edge, edge_mc$support_threshold, edge_sf$support_threshold),
       col = c("#00798c", "#edae49", "#d1495b"), lwd = 2, lty = c(2, 1, 1))
legend("topright", bty = "n", lwd = 2, lty = c(2, 1, 1),
       col = c("#00798c", "#edae49", "#d1495b"),
       legend = c("MC median", "MC 95% threshold", "Analytic SF/Borell 95%"))
par(op)
