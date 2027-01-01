library(autoGTF)

# Probe cross-platform OpenCL GPU availability (zero SDK dependency)
cat("GPU available:", gpu_available(), "\n")
info <- gpu_info()
print(info$devices)
cat("Setup note:", info$setup_hint, "\n")

# Safe cross-platform tensor factorisation with automatic CPU fallback
set.seed(1)
dims <- c(30L, 25L, 12L)
A <- matrix(rnorm(dims[1] * 2, sd = 0.5), dims[1], 2)
B <- matrix(rnorm(dims[2] * 2, sd = 0.5), dims[2], 2)
C <- matrix(rnorm(dims[3] * 2, sd = 0.5), dims[3], 2)
eta <- array(0, dims)
for (k in 1:2) eta <- eta + outer(outer(A[, k], B[, k]), C[, k])
Y <- array(rpois(prod(dims), exp(0.5 + eta)), dims)
fit <- gtf(Y, family = poisson("log"), max_rank = 3L, gpu = "auto", ncores = 2L)
print(fit)
