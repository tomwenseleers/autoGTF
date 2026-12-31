# Harmonised extended noise families & COO/CSF sparse tensor containers:
# ZIP, ZINB, mode-wise Dirichlet-Multinomial, Student-t, sparse_tensor & csf_tensor
set.seed(11)
dims <- c(12L, 8L, 10L)
u1 <- scale(seq_len(dims[1]))[, 1]
u2 <- rep(c(-1, 1), length.out = dims[2])
u3 <- scale(cos(seq(0, pi, length.out = dims[3])))[, 1]
M_sig <- outer(outer(u1, u2), u3)

# 1. Multi-donor scRNA-seq technical dropout: gtf_zinb() & gtf_zip()
Y_zinb <- array(rnbinom(prod(dims), mu = exp(1.4 + 0.65 * M_sig), size = 3.5), dims)
Y_zinb[runif(prod(dims)) < 0.30] <- 0
f_zinb <- gtf(Y_zinb, family = gtf_zinb(), max_rank = 2L, ncores = 1L)
cat(sprintf("ZINB: k = %d | pi0 = %.2f (true 0.30) | theta = %.2f | eta r = %.3f\n",
            f_zinb$k, f_zinb$pi0, f_zinb$theta,
            cor(as.numeric(f_zinb$eta), as.numeric(M_sig))))

Y_zip <- array(rpois(prod(dims), exp(1.3 + 0.55 * M_sig)), dims)
Y_zip[runif(prod(dims)) < 0.25] <- 0
f_zip <- gtf(Y_zip, family = gtf_zip(), max_rank = 2L, ncores = 1L)
cat(sprintf("ZIP:  k = %d | pi0 = %.2f (true 0.25)\n", f_zip$k, f_zip$pi0))

# 2. Longitudinal microbiome compositional tensor: gtf_dm(mode = 3L) (no pseudocounts)
Alpha_true <- exp(0.8 + 0.6 * M_sig)
P_true <- sweep(Alpha_true, c(1L, 2L), apply(Alpha_true, c(1L, 2L), sum), "/")
Y_dm <- array(0, dims)
for (i in seq_len(dims[1])) {
  for (j in seq_len(dims[2])) {
    g <- rgamma(dims[3], shape = Alpha_true[i, j, ], rate = 1)
    Y_dm[i, j, ] <- as.numeric(rmultinom(1L, size = 350L, prob = g / sum(g)))
  }
}
f_dm <- gtf(Y_dm, family = gtf_dm(mode = 3L), max_rank = 2L, ncores = 1L)
cat(sprintf("DM (mode %d): k = %d | simplex composition r = %.3f\n",
            f_dm$compositional_mode, f_dm$k,
            cor(as.numeric(f_dm$mu), as.numeric(P_true))))

# 3. Outlier-robust sensor tensor: gtf_student_t(df = 4) vs standard Gaussian
Y_rob <- 2.2 * M_sig + array(rnorm(prod(dims), sd = 0.35), dims)
outliers <- sample.int(prod(dims), 24L)
Y_rob[outliers] <- Y_rob[outliers] + sample(c(-20, 20), 24L, replace = TRUE)
f_t <- gtf(Y_rob, family = gtf_student_t(df = 4), max_rank = 2L, ncores = 1L)
cat(sprintf("Student-t (df=4): k = %d | clean-signal r = %.4f\n",
            f_t$k, cor(as.numeric(f_t$mu), as.numeric(M_sig))))

# 4. Sparse COO & CSF containers (sparse_tensor, csf_tensor, as_csf_tensor, as_coo_tensor)
obs_idx <- which(array(runif(prod(dims)) < 0.45, dims), arr.ind = TRUE)
st <- sparse_tensor(obs_idx, 2.0 * M_sig[obs_idx] + rnorm(nrow(obs_idx), sd = 0.2),
                    dims = dims, missing_as_na = TRUE)
print(st)
csf_st <- as_csf_tensor(st, mode_order = c(1L, 3L, 2L))
print(csf_st)
stopifnot(identical(as_coo_tensor(csf_st)$dims, st$dims))
f_coo <- gtf(st, family = gaussian(), max_rank = 2L, ncores = 1L)
cat(sprintf("Sparse COO completion: k = %d | full-cube r = %.4f\n",
            f_coo$k, cor(as.numeric(f_coo$mu), as.numeric(M_sig))))

# 5. Zero-copy O(nnz) sparse CSF 3-way GC-MS PARAFAC (no dense allocation!)
gc_dims <- c(60L, 20L, 6L)
scans <- seq_len(gc_dims[1])
mu_sp <- array(0, gc_dims)
mu_sp <- mu_sp + outer(outer(exp(-0.5 * ((scans - 18) / 2.2)^2),
                             replace(numeric(20), c(3, 8, 15), c(1, 0.8, 0.5))),
                       c(35, 50, 25, 45, 30, 40))
mu_sp <- mu_sp + outer(outer(exp(-0.5 * ((scans - 42) / 2.5)^2),
                             replace(numeric(20), c(5, 11, 18), c(0.7, 1, 0.6))),
                       c(40, 20, 55, 30, 45, 25))
Y_gc <- array(rpois(prod(gc_dims), mu_sp), gc_dims)
nz <- which(Y_gc > 0, arr.ind = TRUE)
csf_gc <- csf_tensor(nz, Y_gc[nz], dims = gc_dims)
print(csf_gc)
f_sp_gc <- gtf(csf_gc, family = poisson("identity"), nonnegative = TRUE,
               ordered_mode = 1L, shape = c("unimodal", "none", "none"),
               radius = 10L, ic = "support", max_rank = 4L,
               materialize = FALSE, ncores = 1L)
cat(sprintf("Zero-copy CSF GC-MS: k = %d | apexes = %s\n",
            f_sp_gc$k, paste(f_sp_gc$windows$apex, collapse = ", ")))
