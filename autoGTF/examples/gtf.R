# Unified autoGTF showcase:
# (1) Fluorescence EEM PARAFAC with Rayleigh-scatter NA masking (Nonnegative CP)
# (2) Ecological site x week x species completion via Masked EM-HOOI Tucker
# (3) Ordered-mode log-concave 3-way GC-MS PARAFAC deconvolution
set.seed(2026)

# --- 1. Fluorescence EEM PARAFAC with masked Rayleigh scatter band ------------
n_samp <- 14L; n_em <- 18L; n_ex <- 14L
em_nm <- seq(300, 470, length.out = n_em)
ex_nm <- seq(240, 370, length.out = n_ex)

# Two realistic fluorophores: tryptophan-like (UV) and humic-like (visible)
Em_true <- cbind(
  exp(-0.5 * ((em_nm - 345) / 20)^2),
  exp(-0.5 * ((em_nm - 425) / 26)^2)
)
Ex_true <- cbind(
  exp(-0.5 * ((ex_nm - 280) / 16)^2),
  exp(-0.5 * ((ex_nm - 325) / 22)^2)
)
Conc_true <- cbind(
  rgamma(n_samp, shape = 5, rate = 0.8),
  rgamma(n_samp, shape = 4, rate = 0.7)
)

EEM_clean <- array(0, c(n_samp, n_em, n_ex))
for (q in 1:2) {
  EEM_clean <- EEM_clean +
    outer(outer(Conc_true[, q], Em_true[, q]), Ex_true[, q])
}
Y_eem <- EEM_clean + array(rnorm(length(EEM_clean), sd = 0.15), dim(EEM_clean))

# Mask diagonal Rayleigh-scatter region (em_nm near ex_nm) as NA
rayleigh_2d <- abs(outer(em_nm, ex_nm, "-")) <= 22
rayleigh_mask <- array(rep(rayleigh_2d, each = n_samp), dim(Y_eem))
Y_eem[rayleigh_mask] <- NA

fit_eem <- gtf(Y_eem, family = gaussian(), nonnegative = TRUE,
               ic = "prediction", max_rank = 4L, ncores = 1L)
cat(sprintf("Fluorescence EEM: recovered %d fluorophores (masked R^2 = %.3f)\n",
            fit_eem$k,
            cor(fit_eem$mu[rayleigh_mask], EEM_clean[rayleigh_mask])^2))

# --- 2. Ecological site x week x species Masked EM-HOOI Tucker completion -----
n_site <- 14L; n_wk <- 12L; n_sp <- 16L
U1 <- qr.Q(qr(matrix(rnorm(n_site * 2L), n_site, 2L)))
U2 <- qr.Q(qr(matrix(rnorm(n_wk * 2L), n_wk, 2L)))
U3 <- qr.Q(qr(matrix(rnorm(n_sp * 3L), n_sp, 3L)))
G_core <- array(c(14, -6, 5, 11, -8, 7, 6, 9, -5, 10, 4, -7), c(2L, 2L, 3L))

# Construct multilinear Tucker signal G x1 U1 x2 U2 x3 U3
tmp <- array(U1 %*% matrix(G_core, nrow = 2L), c(n_site, 2L, 3L))
tmp <- aperm(array(U2 %*% matrix(aperm(tmp, c(2L, 1L, 3L)), nrow = 2L),
                   c(n_wk, n_site, 3L)), c(2L, 1L, 3L))
Eco_clean <- aperm(array(U3 %*% matrix(aperm(tmp, c(3L, 1L, 2L)), nrow = 3L),
                         c(n_sp, n_site, n_wk)), c(2L, 3L, 1L))
Y_eco <- Eco_clean + array(rnorm(length(Eco_clean), sd = 0.4), dim(Eco_clean))

# Hold out 15% sporadic counts + 1 entire missing site-week survey
miss_eco <- array(runif(length(Y_eco)) < 0.15, dim(Y_eco))
miss_eco[1L, 5L, ] <- TRUE
Y_eco[miss_eco] <- NA

fit_tucker <- gtf(Y_eco, model = "tucker", ic = "prediction",
                  max_rank = c(5L, 5L, 5L), ncores = 1L)
cat(sprintf("Ecological Tucker: ranks = (%s), held-out R^2 = %.3f\n",
            paste(fit_tucker$ranks, collapse = ", "),
            cor(fit_tucker$mu[miss_eco], Eco_clean[miss_eco])^2))

# --- 3. Ordered-mode log-concave 3-way GC-MS PARAFAC deconvolution ------------
n_scan <- 60L; n_mz <- 18L; n_run <- 6L
scans <- seq_len(n_scan)
apex_true <- c(15L, 24L, 44L)   # first two peaks partially co-elute!
T_gc <- sapply(apex_true, function(a) exp(-0.5 * ((scans - a) / 2.6)^2))
C_gc <- matrix(0, n_mz, 3L)
C_gc[c(2, 5, 9, 14), 1L]  <- c(0.6, 1.0, 0.4, 0.3)
C_gc[c(3, 6, 11, 16), 2L] <- c(0.5, 0.9, 1.0, 0.3)
C_gc[c(1, 7, 12, 17), 3L] <- c(0.8, 0.4, 1.0, 0.6)
S_gc <- matrix(c(45, 30, 55, 20, 40, 50,
                 25, 50, 35, 60, 15, 45,
                 40, 20, 45, 35, 55, 30), nrow = n_run, ncol = 3L)

mu_gc <- array(0.5, c(n_scan, n_mz, n_run))
for (q in 1:3) {
  mu_gc <- mu_gc + outer(outer(T_gc[, q], C_gc[, q]), S_gc[, q])
}
Y_gc <- array(rpois(length(mu_gc), mu_gc), dim(mu_gc))

fit_gc <- gtf(Y_gc, family = poisson("identity"), nonnegative = TRUE,
              ordered_mode = 1L, shape = c("logconcave", "none", "none"),
              radius = 10L, ic = "support", max_rank = 5L, ncores = 1L)
print(fit_gc$windows)

# Visualise resolved fluorescence emission spectra and GC-MS elution peaks
op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
matplot(em_nm, fit_eem$factors[[2L]], type = "l", lwd = 2, lty = 1,
        col = c("#00798c", "#d1495b"), xlab = "Emission (nm)",
        ylab = "Normalised loading", main = "Resolved EEM Fluorophores")
matplot(scans, fit_gc$factors[[1L]], type = "l", lwd = 2, lty = 1,
        col = c("#00798c", "#edae49", "#d1495b"), xlab = "Retention scan",
        ylab = "Elution profile", main = "Log-Concave GC-MS PARAFAC")
abline(v = apex_true, lty = 3, col = "grey50")
par(op)
