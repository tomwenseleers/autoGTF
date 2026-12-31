# Multi-cut unfolding certificates for CP approximation error and signal rank
set.seed(31)

# 1. 4-way crossed factorial interaction tensor (2 x 2 x 2 x 2):
# Every single-mode unfolding has rank <= 2, yet paired cut (1,2)|(3,4) proves CP rank = 4!
Y_crossed <- array(10 * diag(4L), dim = c(2L, 2L, 2L, 2L))
all_cuts  <- list(1L, 2L, 3L, 4L, 1:2, c(1L, 3L), c(1L, 4L))

# Deterministic lower bound on squared error for any CP approximation of rank r
eb_exact <- cp_error_bound(Y_crossed, ranks = 0:4, cuts = all_cuts)
print(eb_exact)

# Simultaneous 95% lower confidence bound on CP rank under unit Gaussian noise
rl_crossed <- cp_rank_lower(Y_crossed + rnorm(length(Y_crossed)),
                            sigma = 1, alpha = 0.05, cuts = all_cuts)
cat(sprintf("Crossed 4-way tensor: certified CP rank >= %d (%.0f%% confidence)\n",
            rl_crossed$lower, 100 * rl_crossed$confidence))
print(rl_crossed$details, digits = 3, row.names = FALSE)

# 2. Noisy 3-way fluorescence/chemometrics cube (12 x 10 x 10, true CP rank = 3)
dims <- c(12L, 10L, 10L)
U1 <- qr.Q(qr(matrix(rnorm(dims[1] * 3L), dims[1], 3L)))
U2 <- qr.Q(qr(matrix(rnorm(dims[2] * 3L), dims[2], 3L)))
U3 <- qr.Q(qr(matrix(rnorm(dims[3] * 3L), dims[3], 3L)))
S3 <- array(0, dims)
weights <- c(28, 22, 18)
for (q in 1:3) S3 <- S3 + weights[q] * outer(outer(U1[, q], U2[, q]), U3[, q])

Y_noisy <- S3 + array(rnorm(prod(dims), sd = 1), dims)
print(cp_error_bound(Y_noisy, ranks = 0:5))
rl_3way <- cp_rank_lower(Y_noisy, sigma = 1, alpha = 0.05)
cat(sprintf("3-way rank-3 cube: certified CP rank >= %d (per-cut lower bounds: %s)\n",
            rl_3way$lower, paste(rl_3way$details$lower, collapse = ", ")))
