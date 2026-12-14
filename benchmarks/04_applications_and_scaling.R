# Benchmark 4: Realistic Tensor Applications & OpenMP Scaling
# 4A: 3-Way Multi-Sample GC/MS Simultaneous Automatic-Rank PARAFAC (12 x 1200 x 100, 60 peaks)
# 4B: 3-Way Fluorescence EEM Spectroscopy with Masked Rayleigh/Raman Scatter (30 x 45 x 30, 4 fluorophores)
# 4C: OpenMP Multi-Core Scaling (1, 2, 4, 8 threads) & Bit-for-Bit Determinism
library(bestrankGTF)
set.seed(4004)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== Benchmark 4A: 3-Way Multi-Sample GC/MS PARAFAC (12 samples x 1200 scans x 100 m/z, 60 peaks) ===\n")
ns <- 12L; nt <- 1200L; nc <- 100L; K_gc <- 60L
# Include well-separated AND closely co-eluting compound pairs (separation 4-7 scans!)
base_apices <- round(seq(25, nt - 25, length.out = 48L))
coelute_apices <- base_apices[seq(3, 47, by = 4)] + sample(c(-5L, 5L), 12L, replace = TRUE)
apices <- sort(c(base_apices, coelute_apices))
K_gc <- length(apices)

T_tr <- matrix(0, nt, K_gc)
C_tr <- matrix(0, nc, K_gc)
S_tr <- matrix(0, ns, K_gc)
for (q in seq_len(K_gc)) {
  sig_t <- runif(1, 2.2, 3.8)
  # Mildly asymmetric exponentially-modified Gaussian peak
  dt <- seq_len(nt) - apices[q]
  prof <- ifelse(dt >= 0, exp(-0.5 * (dt / (1.25 * sig_t))^2), exp(-0.5 * (dt / sig_t)^2))
  prof[prof < 1e-3] <- 0
  T_tr[, q] <- prof / sqrt(sum(prof^2))
  # Sparse characteristic mass spectrum (5 to 10 m/z ions)
  n_ions <- sample(5:10, 1L)
  ions <- sample.int(nc, n_ions)
  sp_v <- rep(0, nc)
  sp_v[ions] <- runif(n_ions, 15, 90)
  C_tr[, q] <- sp_v / sqrt(sum(sp_v^2))
  # Biological sample abundances (including two sample groups + varying dynamic range)
  ab <- runif(ns, 0.3, 2.5) * runif(1, 800, 2200)
  S_tr[, q] <- ab
}

# Build true 3-way tensor: samples x scans x channels (ordered_mode = 2!)
mu_gc <- array(0.5, dim = c(ns, nt, nc))
for (q in seq_len(K_gc)) {
  r0 <- max(1L, apices[q] - 18L); r1 <- min(nt, apices[q] + 18L)
  tq <- T_tr[r0:r1, q]
  # outer(S, tq, C) -> dims (ns, len, nc)
  blk <- array(as.numeric(outer(as.numeric(outer(S_tr[, q], tq)), C_tr[, q])),
               dim = c(ns, r1 - r0 + 1L, nc))
  mu_gc[, r0:r1, ] <- mu_gc[, r0:r1, ] + blk
}
Y_gc <- array(rpois(length(mu_gc), mu_gc), dim = c(ns, nt, nc))

t0 <- proc.time()[3]
fit_gc <- bestrankGTF(Y_gc, family = poisson("identity"), nonnegative = TRUE,
                      ordered_mode = 2L, radius = 16L, rounds = 2L,
                      ic = "prediction", scope = "local", ncores = 8L)
time_gc <- proc.time()[3] - t0

# Match recovered compounds to ground truth by retention apex & spectral cosine
T_hat <- fit_gc$factors[[2L]]
C_hat <- fit_gc$factors[[3L]]
S_hat <- sweep(fit_gc$factors[[1L]], 2L, fit_gc$d, "*")
matched <- 0L; cos_spec <- numeric(K_gc); cor_ab <- numeric(K_gc)
used <- rep(FALSE, fit_gc$k)
for (q in seq_len(K_gc)) {
  if (fit_gc$k == 0L) break
  sim_t <- as.numeric(crossprod(T_tr[, q], T_hat))
  sim_c <- as.numeric(crossprod(C_tr[, q], C_hat))
  score <- sim_t * sim_c
  score[used] <- -1
  j <- which.max(score)
  if (length(j) == 1L && sim_t[j] > 0.7 && sim_c[j] > 0.8) {
    used[j] <- TRUE
    matched <- matched + 1L
    cos_spec[q] <- sim_c[j]
    cor_ab[q] <- cor(S_tr[, q], S_hat[, j])
  }
}
gc_r2 <- 1 - sum((mu_gc - fit_gc$mu)^2) / sum((mu_gc - mean(mu_gc))^2)
gc_summary <- data.frame(
  samples = ns, scans = nt, channels = nc, total_cells = length(Y_gc),
  k_true = K_gc, k_hat = fit_gc$k, matched = matched,
  recall = matched / K_gc, precision = matched / max(1L, fit_gc$k),
  mean_spec_cos = mean(cos_spec[cos_spec > 0]),
  mean_abund_cor = mean(cor_ab[cor_ab != 0]),
  recon_r2 = gc_r2, time_s = time_gc
)
print(gc_summary, digits = 4, row.names = FALSE)
write.csv(gc_summary, file.path(res_dir, "gcms_parafac.csv"), row.names = FALSE)
# Save slices for Figure 3
saveRDS(list(Y_gc = Y_gc, mu_gc = mu_gc, fit_gc = fit_gc,
             T_tr = T_tr, C_tr = C_tr, S_tr = S_tr, apices = apices),
        file.path(res_dir, "gcms_parafac_obj.rds"))

cat("\n=== Benchmark 4B: 3-Way Fluorescence EEM with Masked Rayleigh/Raman Scatter (30x45x30, 4 fluorophores) ===\n")
n_samp <- 30L; n_em <- 45L; n_ex <- 30L; K_eem <- 4L
em_wl <- seq(290, 510, length.out = n_em)
ex_wl <- seq(240, 385, length.out = n_ex)

# 4 smooth realistic fluorophore excitation & emission spectra (tryptophan, tyrosine, humic-like, fulvic-like)
em_centers <- c(330, 365, 420, 465)
em_widths  <- c(20, 26, 30, 28)
ex_centers <- c(275, 295, 325, 355)
ex_widths  <- c(14, 18, 22, 20)

Em_tr <- sapply(seq_len(K_eem), function(q) {
  v <- exp(-0.5 * ((em_wl - em_centers[q]) / em_widths[q])^2)
  v / sqrt(sum(v^2))
})
Ex_tr <- sapply(seq_len(K_eem), function(q) {
  v <- exp(-0.5 * ((ex_wl - ex_centers[q]) / ex_widths[q])^2) +
    0.35 * exp(-0.5 * ((ex_wl - (ex_centers[q] - 35)) / (ex_widths[q] * 0.9))^2)
  v / sqrt(sum(v^2))
})
Conc_tr <- matrix(runif(n_samp * K_eem, 5, 45), n_samp, K_eem)
# Make fluorophore concentrations mildly correlated across samples
Conc_tr[, 4] <- 0.4 * Conc_tr[, 3] + runif(n_samp, 4, 30)

mu_eem <- bestrankGTF:::tensor_reconstruct(list(Conc_tr, Em_tr, Ex_tr), rep(1, K_eem),
                                           c(n_samp, n_em, n_ex), 1L)
# Add Gaussian measurement noise (SNR ~ 25)
Y_eem_full <- mu_eem + array(rnorm(length(mu_eem), sd = 0.25), dim = c(n_samp, n_em, n_ex))
# Mask physical Rayleigh scatter (em <= ex + 15 nm) AND second-order scatter (em >= 2*ex - 15 nm) as NA!
scatter_mask <- matrix(FALSE, n_em, n_ex)
for (ie in seq_len(n_em)) for (ix in seq_len(n_ex)) {
  if (em_wl[ie] <= ex_wl[ix] + 15 || em_wl[ie] >= 2 * ex_wl[ix] - 15) scatter_mask[ie, ix] <- TRUE
}
Y_eem <- Y_eem_full
for (s in seq_len(n_samp)) {
  sl <- Y_eem[s, , ]
  sl[scatter_mask] <- NA
  Y_eem[s, , ] <- sl
}
miss_pct <- mean(is.na(Y_eem))

t0 <- proc.time()[3]
fit_eem <- bestrankGTF(Y_eem, family = gaussian("identity"), nonnegative = TRUE,
                       ic = "prediction", max_rank = 8L, ncores = 8L)
time_eem <- proc.time()[3] - t0

# Match recovered fluorophores to true 4
Em_hat <- fit_eem$factors[[2L]]; Ex_hat <- fit_eem$factors[[3L]]
Conc_hat <- sweep(fit_eem$factors[[1L]], 2L, fit_eem$d, "*")
em_cos <- numeric(K_eem); ex_cos <- numeric(K_eem); conc_cor <- numeric(K_eem)
used_e <- rep(FALSE, fit_eem$k)
for (q in seq_len(K_eem)) {
  sc <- as.numeric(crossprod(Em_tr[, q], Em_hat) * crossprod(Ex_tr[, q], Ex_hat))
  sc[used_e] <- -1
  j <- which.max(sc)
  used_e[j] <- TRUE
  em_cos[q] <- sum(Em_tr[, q] * Em_hat[, j])
  ex_cos[q] <- sum(Ex_tr[, q] * Ex_hat[, j])
  conc_cor[q] <- cor(Conc_tr[, q], Conc_hat[, j])
}
mask_3d <- is.na(Y_eem)
eem_r2_all <- 1 - sum((mu_eem - fit_eem$mu)^2) / sum((mu_eem - mean(mu_eem))^2)
eem_r2_na  <- 1 - sum((mu_eem[mask_3d] - fit_eem$mu[mask_3d])^2) / sum((mu_eem[mask_3d] - mean(mu_eem[mask_3d]))^2)
eem_summary <- data.frame(
  k_true = K_eem, k_hat = fit_eem$k, missing_pct = 100 * miss_pct,
  mean_em_cos = mean(em_cos), mean_ex_cos = mean(ex_cos), mean_conc_cor = mean(conc_cor),
  r2_all = eem_r2_all, r2_masked = eem_r2_na, time_s = time_eem
)
print(eem_summary, digits = 4, row.names = FALSE)
write.csv(eem_summary, file.path(res_dir, "eem_fluorescence.csv"), row.names = FALSE)
saveRDS(list(em_wl = em_wl, ex_wl = ex_wl, Y_eem = Y_eem, mu_eem = mu_eem,
             fit_eem = fit_eem, Em_tr = Em_tr, Ex_tr = Ex_tr, Conc_tr = Conc_tr,
             scatter_mask = scatter_mask),
        file.path(res_dir, "eem_obj.rds"))

cat("\n=== Benchmark 4C: OpenMP Multi-Core Scaling (1, 2, 4, 8 threads) ===\n")
dims_sc <- c(40L, 45L, 50L) # 90,000 cells
f_sc <- lapply(dims_sc, function(nm) {
  U <- matrix(rnorm(nm * 4L), nm, 4L); sweep(U, 2L, sqrt(colSums(U^2)), "/")
})
S_sc <- bestrankGTF:::tensor_reconstruct(f_sc, c(80, 70, 60, 50), dims_sc, 8L)
Y_g_sc <- S_sc + array(rnorm(length(S_sc)), dim = dims_sc)
eta_p_sc <- 1.2 + S_sc / 3.5
Y_p_sc <- array(rpois(length(eta_p_sc), exp(eta_p_sc)), dim = dims_sc)

f_nn_sc <- lapply(dims_sc, function(nm) {
  U <- matrix(runif(nm * 4L, 0.05, 1.0), nm, 4L); sweep(U, 2L, sqrt(colSums(U^2)), "/")
})
mu_nn_sc <- 0.5 + bestrankGTF:::tensor_reconstruct(f_nn_sc, c(900, 800, 700, 600), dims_sc, 8L)
Y_kl_sc <- array(rpois(length(mu_nn_sc), mu_nn_sc), dim = dims_sc)
mu_is_sc <- 0.5 + bestrankGTF:::tensor_reconstruct(f_nn_sc, c(180, 160, 140, 120), dims_sc, 8L)
Y_is_sc <- array(rgamma(length(mu_is_sc), shape = 25, scale = mu_is_sc / 25), dim = dims_sc)

threads <- c(1L, 2L, 4L, 8L)
sc_rows <- list()
for (nc_t in threads) {
  run_one <- function(lbl, expr) {
    t0 <- proc.time()[3]
    fit <- eval(expr)
    el <- proc.time()[3] - t0
    data.frame(task = lbl, ncores = nc_t, k_hat = fit$k, time_s = el)
  }
  sc_rows[[length(sc_rows) + 1L]] <- run_one("Gaussian CP (40x45x50)",
    quote(bestrankGTF(Y_g_sc, ic = "prediction", max_rank = 6L, ncores = nc_t)))
  sc_rows[[length(sc_rows) + 1L]] <- run_one("Poisson-log GCP (40x45x50)",
    quote(bestrankGTF(Y_p_sc, family = poisson("log"), ic = "prediction", max_rank = 6L, ncores = nc_t)))
  sc_rows[[length(sc_rows) + 1L]] <- run_one("Poisson-KL NTF (40x45x50)",
    quote(bestrankGTF(Y_kl_sc, family = poisson("identity"), nonnegative = TRUE, offset = 0.5, ic = "prediction", max_rank = 6L, ncores = nc_t)))
  sc_rows[[length(sc_rows) + 1L]] <- run_one("Gamma-IS NTF (40x45x50)",
    quote(bestrankGTF(Y_is_sc, family = Gamma("identity"), nonnegative = TRUE, offset = 0.5, dispersion = 1/25, ic = "prediction", max_rank = 6L, ncores = nc_t)))
  sc_rows[[length(sc_rows) + 1L]] <- run_one("Ordered GC/MS PARAFAC (12x1200x100)",
    quote(bestrankGTF(Y_gc, family = poisson("identity"), nonnegative = TRUE, ordered_mode = 2L, radius = 16L, rounds = 2L, ic = "prediction", scope = "local", ncores = nc_t)))
}
sc_df <- do.call(rbind, sc_rows)
# Add speedup relative to 1 thread
t1_map <- setNames(sc_df$time_s[sc_df$ncores == 1L], sc_df$task[sc_df$ncores == 1L])
sc_df$speedup <- t1_map[sc_df$task] / sc_df$time_s
print(sc_df, digits = 3, row.names = FALSE)
write.csv(sc_df, file.path(res_dir, "openmp_scaling.csv"), row.names = FALSE)
