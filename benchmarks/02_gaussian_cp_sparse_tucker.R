# Benchmark 2: Gaussian CP SNR sweep (vs BIC, Chen-Li, 3-fold CV),
# High-dimensional Sparse CP vs Dense CP, 4-way CP, and Multilinear Tucker.
library(bestrankGTF)
set.seed(2002)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

make_cp <- function(dims, k, d, sparse_modes = rep(FALSE, length(dims)), sparsity = 0.15) {
  M <- length(dims)
  factors <- lapply(seq_len(M), function(m) {
    U <- matrix(rnorm(dims[m] * k), dims[m], k)
    if (sparse_modes[m]) {
      s <- max(4L, round(dims[m] * sparsity))
      for (q in seq_len(k)) {
        v <- rep(0, dims[m])
        v[sample.int(dims[m], s)] <- rnorm(s)
        U[, q] <- v
      }
    }
    sweep(U, 2L, sqrt(colSums(U^2)), "/")
  })
  eta <- bestrankGTF:::tensor_reconstruct(factors, d, as.integer(dims), 1L)
  list(eta = eta, factors = factors, d = d)
}

# Fast 3-fold CV baseline for Gaussian CP over k = 0..Kmax using compiled missing-data CP
cv_cp_gaussian <- function(Y, Kmax = 6L, folds = 3L, ncores = 8L) {
  dims <- dim(Y)
  N <- length(Y)
  fold_id <- sample(rep(seq_len(folds), length.out = N))
  cv_err <- numeric(Kmax + 1L)
  for (f in seq_len(folds)) {
    val_idx <- which(fold_id == f)
    Y_tr <- Y; Y_tr[val_idx] <- NA
    cv_err[1L] <- cv_err[1L] + sum(Y[val_idx]^2)
    # Fit rank k = 1..Kmax with zero penalty (forced rank via tiny penalty / BIC=0)
    # Using our exact compiled missing-data solver with warm starts
    w_tr <- array(1, dim = dims); w_tr[val_idx] <- 0
    y_num <- as.numeric(Y_tr); y_num[val_idx] <- 0
    cfg <- c(0, 0, 1, -Inf, Inf, 1)
    factors <- lapply(dims, function(nm) matrix(0, nm, 0L))
    eta <- rep(0, N)
    for (k in seq_len(Kmax)) {
      # Simple HOSVD start on residual
      res_arr <- array((y_num - eta) * as.numeric(w_tr), dim = dims)
      u_new <- lapply(seq_along(dims), function(m) {
        Rm <- bestrankGTF:::.unfold(res_arr, m)
        eg <- eigen(tcrossprod(Rm), symmetric = TRUE)
        matrix(eg$vectors[, 1L], ncol = 1L)
      })
      u_new[[1L]][] <- 0
      factors <- mapply(cbind, factors, u_new, SIMPLIFY = FALSE)
      # Fit mode 1 first then 6 full cycles
      s0 <- bestrankGTF:::tensor_coordinate_sweep(y_num, as.numeric(w_tr), eta, factors,
                                                  as.integer(dims), cfg, rep(0, length(dims)),
                                                  FALSE, 1L, 1L, as.integer(ncores))
      s1 <- bestrankGTF:::tensor_coordinate_sweep(y_num, as.numeric(w_tr), s0$eta, s0$factors,
                                                  as.integer(dims), cfg, rep(0, length(dims)),
                                                  FALSE, 6L, 0L, as.integer(ncores))
      factors <- s1$factors; eta <- s1$eta
      cv_err[k + 1L] <- cv_err[k + 1L] + sum((Y[val_idx] - eta[val_idx])^2)
    }
  }
  k_hat <- which.min(cv_err) - 1L
  list(k = as.integer(k_hat), cv_err = cv_err)
}

cat("=== Benchmark 2A: 3-Way Gaussian CP SNR Sweep (20x22x24, true k=3, 15 reps) ===\n")
dims_a <- c(20L, 22L, 24L)
snrs <- c(0, 14, 18, 22, 28, 36)
nrep_a <- 15L
rows_a <- list()

for (d0 in snrs) {
  k_true <- if (d0 == 0) 0L else 3L
  for (rep in seq_len(nrep_a)) {
    if (k_true > 0L) {
      sig <- make_cp(dims_a, k_true, d0 * c(1.15, 1.0, 0.85))
      S_true <- sig$eta
    } else {
      S_true <- array(0, dim = dims_a)
    }
    Y <- S_true + array(rnorm(prod(dims_a)), dim = dims_a)
    methods <- list(
      prediction = function() bestrankGTF(Y, ic = "prediction", max_rank = 7L),
      support_an = function() bestrankGTF(Y, ic = "support", max_rank = 7L),
      support_mc = function() bestrankGTF(Y, ic = "support", null_draws = 39L, max_rank = 7L),
      bic = function() bestrankGTF(Y, ic = "bic", max_rank = 7L),
      chen_li = function() bestrankGTF(Y, ic = "chen_li", max_rank = 7L)
    )
    for (nm in names(methods)) {
      t0 <- proc.time()[3]
      fit <- methods[[nm]]()
      el <- proc.time()[3] - t0
      mse <- mean((S_true - fit$mu)^2)
      rows_a[[length(rows_a) + 1L]] <- data.frame(
        d0 = d0, k_true = k_true, rep = rep, method = nm,
        k_hat = fit$k, exact = as.numeric(fit$k == k_true),
        mse = mse, time_s = el
      )
    }
    # 3-fold CV baseline on first 8 reps per SNR (to keep runtime crisp)
    if (rep <= 8L) {
      t0 <- proc.time()[3]
      cv <- cv_cp_gaussian(Y, Kmax = 6L, folds = 3L)
      # Refit full tensor at selected rank cv$k
      if (cv$k > 0L) {
        # Fit with tiny penalty via pilot-like forced rank or exact bestrankGTF
        w1 <- rep(1, length(Y)); y1 <- as.numeric(Y); cfg <- c(0, 0, 1, -Inf, Inf, 1)
        f_cv <- lapply(dims_a, function(nm) matrix(0, nm, 0L))
        eta_cv <- rep(0, length(Y))
        for (kk in seq_len(cv$k)) {
          res_arr <- array(y1 - eta_cv, dim = dims_a)
          u_new <- lapply(seq_along(dims_a), function(m) {
            Rm <- bestrankGTF:::.unfold(res_arr, m)
            matrix(eigen(tcrossprod(Rm), symmetric = TRUE)$vectors[, 1L], ncol = 1L)
          })
          u_new[[1L]][] <- 0
          f_cv <- mapply(cbind, f_cv, u_new, SIMPLIFY = FALSE)
          s0 <- bestrankGTF:::tensor_coordinate_sweep(y1, w1, eta_cv, f_cv, as.integer(dims_a), cfg, rep(0, 3), FALSE, 1L, 1L, 8L)
          s1 <- bestrankGTF:::tensor_coordinate_sweep(y1, w1, s0$eta, s0$factors, as.integer(dims_a), cfg, rep(0, 3), FALSE, 8L, 0L, 8L)
          f_cv <- s1$factors; eta_cv <- s1$eta
        }
        mu_cv <- array(eta_cv, dim = dims_a)
      } else mu_cv <- array(0, dim = dims_a)
      el <- proc.time()[3] - t0
      rows_a[[length(rows_a) + 1L]] <- data.frame(
        d0 = d0, k_true = k_true, rep = rep, method = "cv_3fold",
        k_hat = cv$k, exact = as.numeric(cv$k == k_true),
        mse = mean((S_true - mu_cv)^2), time_s = el
      )
    }
  }
}
df_a <- do.call(rbind, rows_a)
agg_a <- aggregate(cbind(exact, k_hat, mse, time_s) ~ d0 + method, df_a, mean)
print(agg_a, digits = 3, row.names = FALSE)
write.csv(agg_a, file.path(res_dir, "gaussian_cp_snr.csv"), row.names = FALSE)

cat("\n=== Benchmark 2B: Sparse CP Breaking the Dense Noise Barrier (24x50x50, true k=3, 12 reps) ===\n")
# Dense Sudakov-Fernique edge: (sqrt(24) + 2*sqrt(50))^2 = (4.90 + 14.14)^2 = 362.5 (d_edge = 19.04)
# Dense prediction threshold S* ~ 460 (d* ~ 21.5). Sparse mode supports s2 = s3 = 6 out of 50!
dims_sp <- c(24L, 50L, 50L)
d_sp_grid <- c(14, 17, 20, 24, 30)
nrep_sp <- 12L
rows_sp <- list()
for (d0 in d_sp_grid) {
  for (rep in seq_len(nrep_sp)) {
    sig <- make_cp(dims_sp, 3L, rep(d0, 3L), sparse_modes = c(FALSE, TRUE, TRUE), sparsity = 0.12)
    Y <- sig$eta + array(rnorm(prod(dims_sp)), dim = dims_sp)
    f_sp <- bestrankGTF(Y, sparse = c(2L, 3L), ic = "prediction", max_rank = 6L)
    f_dn <- bestrankGTF(Y, sparse = FALSE, ic = "prediction", max_rank = 6L)
    rows_sp[[length(rows_sp) + 1L]] <- data.frame(
      d0 = d0, method = "sparse_cp", rep = rep, k_hat = f_sp$k,
      exact = as.numeric(f_sp$k == 3L),
      mse = mean((sig$eta - f_sp$mu)^2),
      r2 = 1 - sum((sig$eta - f_sp$mu)^2) / sum(sig$eta^2)
    )
    rows_sp[[length(rows_sp) + 1L]] <- data.frame(
      d0 = d0, method = "dense_cp", rep = rep, k_hat = f_dn$k,
      exact = as.numeric(f_dn$k == 3L),
      mse = mean((sig$eta - f_dn$mu)^2),
      r2 = 1 - sum((sig$eta - f_dn$mu)^2) / sum(sig$eta^2)
    )
  }
}
df_sp <- do.call(rbind, rows_sp)
agg_sp <- aggregate(cbind(exact, k_hat, mse, r2) ~ d0 + method, df_sp, mean)
print(agg_sp, digits = 3, row.names = FALSE)
write.csv(agg_sp, file.path(res_dir, "sparse_cp.csv"), row.names = FALSE)

cat("\n=== Benchmark 2C: Multilinear Tucker Recovery (25x20x30, true (3,2,4) & null, 20 reps) ===\n")
nrep_t <- 20L
rows_t <- list()
for (setting in c("null", "signal")) {
  for (rep in seq_len(nrep_t)) {
    if (setting == "null") {
      S <- array(0, dim = c(25L, 20L, 30L))
      r_true <- c(0L, 0L, 0L)
    } else {
      U1 <- qr.Q(qr(matrix(rnorm(25 * 3), 25, 3)))
      U2 <- qr.Q(qr(matrix(rnorm(20 * 2), 20, 2)))
      U3 <- qr.Q(qr(matrix(rnorm(30 * 4), 30, 4)))
      G <- array(0, dim = c(3, 2, 4))
      G[1, 1, 1] <- 42; G[2, 1, 2] <- 38; G[3, 1, 3] <- 36
      G[1, 2, 4] <- 35; G[2, 2, 1] <- 32; G[3, 2, 2] <- 30
      S <- bestrankGTF:::.tucker_reconstruct(G, list(U1, U2, U3))
      r_true <- c(3L, 2L, 4L)
    }
    Y <- S + array(rnorm(length(S)), dim = dim(S))
    for (crit in c("prediction", "support", "bic")) {
      ft <- bestrankGTF(Y, model = "tucker", ic = crit)
      rows_t[[length(rows_t) + 1L]] <- data.frame(
        setting = setting, criterion = crit, rep = rep,
        exact = as.numeric(identical(ft$ranks, r_true)),
        r2 = if (setting == "signal") 1 - sum((S - ft$mu)^2) / sum(S^2) else NA_real_,
        mse = mean((S - ft$mu)^2)
      )
    }
  }
}
df_t <- do.call(rbind, rows_t)
agg_t <- aggregate(cbind(exact, mse) ~ setting + criterion, df_t, mean)
print(agg_t, digits = 3, row.names = FALSE)
write.csv(agg_t, file.path(res_dir, "tucker_recovery.csv"), row.names = FALSE)
