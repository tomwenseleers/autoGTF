# Printing fitted CP and Masked EM-HOOI Tucker neuroimaging tensors
set.seed(7)

# Multi-subject oscillatory EEG tensor: 10 channels x 8 freq bands x 12 subjects
dims <- c(10L, 8L, 12L)
U1 <- qr.Q(qr(matrix(rnorm(dims[1] * 2L), dims[1], 2L)))
U2 <- qr.Q(qr(matrix(rnorm(dims[2] * 2L), dims[2], 2L)))
U3 <- qr.Q(qr(matrix(rnorm(dims[3] * 3L), dims[3], 3L)))
G  <- array(c(12, -5, 4, 10, -7, 6, 5, 8, -4, 9, 3, -6), c(2L, 2L, 3L))

tmp <- array(U1 %*% matrix(G, nrow = 2L), c(dims[1], 2L, 3L))
tmp <- aperm(array(U2 %*% matrix(aperm(tmp, c(2L, 1L, 3L)), nrow = 2L),
                   c(dims[2], dims[1], 3L)), c(2L, 1L, 3L))
EEG_sig <- aperm(array(U3 %*% matrix(aperm(tmp, c(3L, 1L, 2L)), nrow = 3L),
                       c(dims[3], dims[1], dims[2])), c(2L, 3L, 1L))
Y_eeg <- EEG_sig + array(rnorm(prod(dims), sd = 0.6), dims)

# 15% artefact-contaminated epochs masked as NA
Y_eeg[sample.int(prod(dims), round(0.15 * prod(dims)))] <- NA

# Fit Masked EM-HOOI Tucker vs Gaussian CP and inspect print() output
fit_tucker <- gtf(Y_eeg, model = "tucker", ic = "prediction",
                  max_rank = c(4L, 4L, 4L), ncores = 1L)
print(fit_tucker)

fit_cp <- gtf(Y_eeg, model = "cp", ic = "prediction",
              max_rank = 4L, ncores = 1L)
print(fit_cp)

# Reaching max_rank prints an informative ceiling notice
fit_capped <- gtf(Y_eeg, model = "cp", ic = "prediction",
                  max_rank = 1L, ncores = 1L)
print(fit_capped)
