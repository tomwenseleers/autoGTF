# Native complex-valued 3-way tensor CP & Tucker factorisation
set.seed(42)
dims <- c(16L, 14L, 12L)
# Build rank-2 complex 3-way tensor (e.g. EEG cross-spectral / neuroimaging)
f1 <- matrix(complex(real = rnorm(16 * 2), imaginary = rnorm(16 * 2)), 16, 2)
f2 <- matrix(complex(real = rnorm(14 * 2), imaginary = rnorm(14 * 2)), 14, 2)
f3 <- matrix(complex(real = rnorm(12 * 2), imaginary = rnorm(12 * 2)), 12, 2)
Y_clean <- array(0 + 0i, dim = dims)
for (q in 1:2) Y_clean <- Y_clean + 6 * outer(outer(f1[, q], f2[, q]), f3[, q])
Y_noisy <- Y_clean + array(complex(real = rnorm(prod(dims), 0, 0.4),
                                   imaginary = rnorm(prod(dims), 0, 0.4)), dim = dims)

# 1. Automatic-rank Complex CP
fit_cp <- gtf(Y_noisy, model = "cp", ic = "prediction", ncores = 2L)
print(fit_cp)

# 2. Automatic multilinear-rank Complex Tucker (with 30% missing entries!)
Y_na <- Y_noisy
Y_na[sample.int(length(Y_na), round(0.3 * length(Y_na)))] <- NA_complex_
fit_tk <- gtf(Y_na, model = "tucker", ic = "prediction", ncores = 2L)
print(fit_tk)
