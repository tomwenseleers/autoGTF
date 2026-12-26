# Large-scale 3-way trilinear GC/MS benchmark:
#   10,000 retention scans x 550 m/z channels x 16 samples = 88,000,000 cells
#   (671 MB dense -> ~45 MB zero-copy sparse CSF)
#   K = 1,000 compounds, each present in exactly 8 of the 16 samples (absent in half),
#   total 8,000 compound-sample instances, strictly trilinear (zero RT drift, zero
#   concentration-dependent broadening), asymmetric EMG elution profiles (log-concave),
#   closely co-eluting clusters with shared EI fragment ions, wide dynamic range
#   (25% trace peaks), and heterogeneous column-bleed background.
#
# Compares elution-profile shape constraints ("none", "unimodal", "logconcave")
# under ic = "prediction" and ic = "support".

suppressPackageStartupMessages({
  library(autoGTF)
})

set.seed(20261226L)
res_dir <- "C:/Users/bherr/Documents/Github/autoGTF/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

nt <- 10000L
nc <- 550L
ns <- 16L
N_total <- as.double(nt) * as.double(nc) * as.double(ns)
K <- 1000L

cat(sprintf("=== Simulating 1,000-compound trilinear GC/MS tensor: %d scans x %d m/z x %d samples (%.1fM cells, %.0f MB dense) ===\n",
            nt, nc, ns, N_total / 1e6, N_total * 8 / 1024^2))

# Place 1,000 compounds across scans 35..9965 with realistic crowding:
# 600 jittered regular compounds + 200 closely co-eluting doublets (400 compounds separated by 2-5 scans)
n_iso <- 600L
n_pairs <- 200L
n_clusters <- n_iso + n_pairs # 800 clusters -> 1,000 compounds
centers <- round(seq(38, nt - 38, length.out = n_clusters) + runif(n_clusters, -3, 3))
co_clusters <- sort(sample.int(n_clusters, n_pairs))
apices <- numeric(0)
is_coeluting <- logical(0)
for (cl in seq_len(n_clusters)) {
  if (cl %in% co_clusters) {
    sep <- sample(c(2L, 3L, 4L, 5L), 1L)
    apices <- c(apices, centers[cl] - floor(sep / 2), centers[cl] + ceiling(sep / 2))
    is_coeluting <- c(is_coeluting, TRUE, TRUE)
  } else {
    apices <- c(apices, centers[cl])
    is_coeluting <- c(is_coeluting, FALSE)
  }
}
ord_ap <- order(apices)
apices <- apices[ord_ap]
is_coeluting <- is_coeluting[ord_ap]
stopifnot(length(apices) == K)

# Realistic asymmetric EMG (Exponentially Modified Gaussian) elution profiles (strictly log-concave!)
emg_profile <- function(t_grid, mu_t, sigma, tau) {
  z <- t_grid - mu_t
  w <- exp(-z / tau + 0.5 * (sigma / tau)^2 + pnorm(z / sigma - sigma / tau, log.p = TRUE) - log(tau))
  w[!is.finite(w)] <- 0
  w
}

T_true <- matrix(0, nt, K)
C_true <- matrix(0, nc, K)
S_true <- matrix(0, ns, K)
true_st <- integer(K)
true_en <- integer(K)
is_trace <- logical(K)

# Shared common EI-MS backbone ions
common_ions <- c(15L, 27L, 29L, 39L, 41L, 43L, 55L, 57L, 67L, 69L, 73L, 77L, 79L, 81L, 91L, 105L, 119L, 147L, 207L, 281L)

for (q in seq_len(K)) {
  sig_q <- runif(1, 1.6, 2.8)
  tau_q <- runif(1, 0.7, 1.8)
  r0 <- max(1L, as.integer(floor(apices[q] - 5 * sig_q)))
  r1 <- min(nt, as.integer(ceiling(apices[q] + 4 * sig_q + 6 * tau_q)))
  idx_t <- r0:r1
  prof <- emg_profile(idx_t, apices[q], sig_q, tau_q)
  prof[prof < 1e-4 * max(prof)] <- 0
  nz_t <- which(prof > 0)
  r0 <- idx_t[min(nz_t)]; r1 <- idx_t[max(nz_t)]
  prof_full <- prof[min(nz_t):max(nz_t)]
  T_true[r0:r1, q] <- prof_full / sum(prof_full)
  true_st[q] <- r0; true_en[q] <- r1

  # Sparse EI-MS spectrum: 3-5 shared backbone ions + 7-15 compound-specific ions
  n_sh <- sample(3:5, 1L)
  n_sp <- sample(7:15, 1L)
  ions <- unique(c(sample(common_ions, n_sh), sample.int(nc, n_sp)))
  w_ion <- rexp(length(ions), rate = 1.0)^1.4 + 0.05
  C_true[ions, q] <- w_ion / sum(w_ion)

  # Present in EXACTLY half (8 of 16) of the samples, absent (0) in the other 8!
  pres <- sample.int(ns, ns %/% 2L)
  trace_q <- (runif(1) < 0.25)
  is_trace[q] <- trace_q
  base_area <- if (trace_q) exp(runif(1, log(450), log(1800))) else exp(runif(1, log(3000), log(35000)))
  S_true[pres, q] <- base_area * exp(rnorm(length(pres), 0, 0.55))
}
stopifnot(all(colSums(S_true > 0) == 8L))

# Heterogeneous column-bleed background bg_cs (nc x ns)
bg_c <- exp(rnorm(nc, log(0.004), 0.7))
bg_c[common_ions] <- bg_c[common_ions] * 2.5
bg_cs <- outer(bg_c, runif(ns, 0.85, 1.15))

# Draw exact sparse Poisson counts in O(nnz) without allocating 88M dense array
t_sim0 <- proc.time()[3]
bg_tot_rate <- nt * bg_cs
n_bg_ev <- matrix(rpois(nc * ns, bg_tot_rate), nc, ns)
tot_bg <- sum(n_bg_ev)
bg_t <- sample.int(nt, tot_bg, replace = TRUE)
cs_rep <- rep.int(seq_len(nc * ns), as.integer(n_bg_ev))
bg_idx <- cbind(bg_t, ((cs_rep - 1L) %% nc) + 1L, ((cs_rep - 1L) %/% nc) + 1L)
bg_val <- rep(1.0, tot_bg)

sig_idx_list <- vector("list", K)
sig_val_list <- vector("list", K)
for (q in seq_len(K)) {
  ts <- true_st[q]:true_en[q]
  tq <- T_true[ts, q]; nz_t <- which(tq > 0)
  ts <- ts[nz_t]; tq <- tq[nz_t]
  cs <- which(C_true[, q] > 0); cq <- C_true[cs, q]
  ss <- which(S_true[, q] > 0); sq <- S_true[ss, q]
  lam <- as.numeric(outer(as.numeric(outer(tq, cq)), sq))
  yq <- rpois(length(lam), lam)
  keep <- which(yq > 0L)
  if (length(keep)) {
    n_t <- length(ts); n_c <- length(cs); k0 <- keep - 1L
    sig_idx_list[[q]] <- cbind(ts[(k0 %% n_t) + 1L],
                               cs[((k0 %/% n_t) %% n_c) + 1L],
                               ss[(k0 %/% n_t) %/% n_c + 1L])
    sig_val_list[[q]] <- as.numeric(yq[keep])
  }
}
all_idx <- rbind(bg_idx, do.call(rbind, sig_idx_list))
all_val <- c(bg_val, unlist(sig_val_list))
rm(bg_idx, bg_val, sig_idx_list, sig_val_list); gc(FALSE)

csf_gc <- csf_tensor(all_idx, all_val, dims = c(nt, nc, ns),
                     mode_order = c(1L, 2L, 3L), missing_as_na = FALSE)
rm(all_idx, all_val); gc(FALSE)
sim_sec <- proc.time()[3] - t_sim0
csf_mb <- as.numeric(object.size(csf_gc)) / 1024^2
cat(sprintf("Built 1,000-compound CSF tensor in %.2f s: nnz = %d (%.2f%% nonzero), RAM = %.1f MB (vs %.0f MB dense!)\n\n",
            sim_sec, csf_gc$nnz, 100 * csf_gc$nnz / N_total, csf_mb, N_total * 8 / 1024^2))

# Analytical exact 88M-cell Frobenius signal R^2 & RMSE (zero dense allocation!)
exact_full_r2 <- function(T1, C1, S1, st1, en1, bg1, T2, C2, S2, st2, en2, bg2) {
  k1 <- ncol(T1); k2 <- ncol(T2)
  if (length(bg2) == 1L) bg2 <- matrix(bg2, nc, ns)
  ten_norm2 <- function(Tm, Cm, Sm, st, en, bgm) {
    km <- ncol(Tm); val <- nt * sum(bgm^2)
    if (km == 0L) return(val)
    for (q in seq_len(km)) {
      r0 <- st[q]; r1 <- en[q]; sT <- sum(Tm[r0:r1, q])
      val <- val + 2 * sT * sum(bgm * outer(Cm[, q], Sm[, q]))
      cand <- which(st[q:km] <= r1 & en[q:km] >= r0) + q - 1L
      for (q2 in cand) {
        o0 <- max(r0, st[q2]); o1 <- min(r1, en[q2])
        tt <- sum(Tm[o0:o1, q] * Tm[o0:o1, q2]); if (tt == 0) next
        val <- val + (if (q == q2) 1 else 2) * tt * sum(Cm[, q] * Cm[, q2]) * sum(Sm[, q] * Sm[, q2])
      }
    }
    val
  }
  cross_ip <- function() {
    val <- nt * sum(bg1 * bg2)
    if (k2 > 0L) for (q2 in seq_len(k2)) val <- val + sum(T2[st2[q2]:en2[q2], q2]) * sum(bg1 * outer(C2[, q2], S2[, q2]))
    if (k1 > 0L) for (q1 in seq_len(k1)) val <- val + sum(T1[st1[q1]:en1[q1], q1]) * sum(bg2 * outer(C1[, q1], S1[, q1]))
    if (k1 > 0L && k2 > 0L) {
      for (q1 in seq_len(k1)) {
        r0 <- st1[q1]; r1 <- en1[q1]
        for (q2 in which(st2 <= r1 & en2 >= r0)) {
          o0 <- max(r0, st2[q2]); o1 <- min(r1, en2[q2])
          tt <- sum(T1[o0:o1, q1] * T2[o0:o1, q2]); if (tt == 0) next
          val <- val + tt * sum(C1[, q1] * C2[, q2]) * sum(S1[, q1] * S2[, q2])
        }
      }
    }
    val
  }
  n1 <- ten_norm2(T1, C1, S1, st1, en1, bg1)
  n2 <- ten_norm2(T2, C2, S2, st2, en2, bg2)
  sse <- max(0, n1 + n2 - 2 * cross_ip())
  sum1 <- nt * sum(bg1) + sum(colSums(T1) * colSums(C1) * colSums(S1))
  list(r2 = 1 - sse / max(1e-12, n1 - (sum1^2) / N_total), rmse = sqrt(sse / N_total))
}

is_unimodal_v <- function(v, tol = 1e-6) {
  pos <- which(v > 1e-10)
  if (length(pos) <= 2L) return(TRUE)
  m <- which.max(v)
  if (m > 1L && any(diff(v[seq_len(m)]) < -tol * max(v))) return(FALSE)
  if (m < length(v) && any(diff(v[m:length(v)]) > tol * max(v))) return(FALSE)
  TRUE
}

is_logconcave_v <- function(v, tol = 1e-5) {
  pos <- which(v > 1e-10 * max(v, 1e-12))
  if (length(pos) <= 2L) return(TRUE)
  if (any(diff(pos) != 1L)) return(FALSE)
  all(diff(diff(log(v[pos]))) <= tol)
}

count_local_maxima <- function(v) {
  mx <- max(v); if (mx <= 0) return(0L)
  vn <- v / mx; n <- length(vn); cnt <- 0L
  for (i in seq_len(n)) {
    if (vn[i] < 0.02) next
    if ((i == 1L || vn[i] > vn[i - 1L] + 1e-6) && (i == n || vn[i] > vn[i + 1L] + 1e-6)) cnt <- cnt + 1L
  }
  max(1L, cnt)
}

match_components <- function(T_tr, C_tr, S_tr, fit) {
  k_hat <- fit$k
  if (k_hat == 0L) return(list(matched = integer(0), j_hat = integer(0)))
  T_h <- fit$factors[[1L]]; C_h <- fit$factors[[2L]]
  S_h <- sweep(fit$factors[[3L]], 2L, fit$d, "*")
  cosT <- crossprod(T_tr, T_h) / outer(pmax(sqrt(colSums(T_tr^2)), 1e-12), pmax(sqrt(colSums(T_h^2)), 1e-12))
  cosC <- crossprod(C_tr, C_h) / outer(pmax(sqrt(colSums(C_tr^2)), 1e-12), pmax(sqrt(colSums(C_h^2)), 1e-12))
  elig <- (cosT >= 0.70) & (cosC >= 0.70)
  if (requireNamespace("clue", quietly = TRUE)) {
    m_dim <- max(K, k_hat); W <- matrix(0, m_dim, m_dim)
    W[seq_len(K), seq_len(k_hat)] <- (K + 1 + cosT * cosC) * elig
    sel <- as.integer(clue::solve_LSAP(W, maximum = TRUE))[seq_len(K)]
    ok <- which(W[cbind(seq_len(K), sel)] > 0); j_ok <- sel[ok]
  } else {
    cand <- which(elig, arr.ind = TRUE)
    if (nrow(cand) == 0L) return(list(matched = integer(0), j_hat = integer(0)))
    ord <- order(cosT[cand] * cosC[cand], decreasing = TRUE)
    used_r <- rep(FALSE, K); used_c <- rep(FALSE, k_hat); ok <- integer(0); j_ok <- integer(0)
    for (ii in ord) {
      r <- cand[ii, 1L]; c_ <- cand[ii, 2L]
      if (!used_r[r] && !used_c[c_]) { used_r[r] <- TRUE; used_c[c_] <- TRUE; ok <- c(ok, r); j_ok <- c(j_ok, c_) }
    }
  }
  area_tr <- colSums(T_tr) * colSums(C_tr) * colSums(S_tr)
  area_h  <- colSums(T_h) * colSums(C_h) * colSums(S_h)
  ab_cor <- vapply(seq_along(ok), function(ii) cor(S_tr[, ok[ii]], S_h[, j_ok[ii]]), 0.)
  # Also measure absent-sample specificity: fraction of true absent samples with < 1% of mean present abundance
  abs_clean <- vapply(seq_along(ok), function(ii) {
    s_tr <- S_tr[, ok[ii]]; s_h <- S_h[, j_ok[ii]]
    mean_pres <- mean(s_h[s_tr > 0])
    mean(s_h[s_tr == 0] <= 0.01 * max(mean_pres, 1e-12))
  }, 0.)
  list(matched = ok, j_hat = j_ok, cosT = cosT[cbind(ok, j_ok)], cosC = cosC[cbind(ok, j_ok)],
       ab_cor = ab_cor, abs_clean = abs_clean, rel_err = abs(area_h[j_ok] / area_tr[ok] - 1))
}

configs <- list(
  list(ic = "prediction", shape = "none"),
  list(ic = "prediction", shape = "unimodal"),
  list(ic = "prediction", shape = "logconcave"),
  list(ic = "support",    shape = "none"),
  list(ic = "support",    shape = "unimodal"),
  list(ic = "support",    shape = "logconcave")
)

rows <- list()
saved_profiles <- list()

for (cf in configs) {
  cat(sprintf("--- Fitting ic='%s' shape='%s' (1,000 compounds, 10,000 x 550 x 16 CSF, 6 threads) ---\n",
              cf$ic, cf$shape))
  gc(FALSE)
  t0 <- proc.time()[3]
  fit <- gtf(csf_gc,
             family = poisson("identity"),
             nonnegative = TRUE,
             ordered_mode = 1L,
             shape = c(cf$shape, "none", "none"),
             radius = 15L,
             rounds = 2L,
             sweeps = 10L,
             max_rank = 1400L,
             ic = cf$ic,
             scope = "local",
             materialize = FALSE,
             ncores = 6L)
  el <- proc.time()[3] - t0

  m <- match_components(T_true, C_true, S_true, fit)
  n_m <- length(m$matched); fp <- fit$k - n_m; fn <- K - n_m
  in_co <- is_coeluting[m$matched]; in_tr <- is_trace[m$matched]

  T_h <- fit$factors[[1L]]; C_h <- fit$factors[[2L]]; S_h <- sweep(fit$factors[[3L]], 2L, fit$d, "*")
  st_h <- fit$windows$start; en_h <- fit$windows$end
  bg_h <- if (inherits(fit$offset, "autoGTF_slice_offset")) unclass(fit$offset) else fit$offset
  r2_out <- exact_full_r2(T_true, C_true, S_true, true_st, true_en, bg_cs,
                          T_h, C_h, S_h, st_h, en_h, bg_h)

  pct_uni <- 100 * mean(vapply(seq_len(fit$k), function(q) is_unimodal_v(T_h[st_h[q]:en_h[q], q]), FALSE))
  pct_lc  <- 100 * mean(vapply(seq_len(fit$k), function(q) is_logconcave_v(T_h[st_h[q]:en_h[q], q]), FALSE))
  n_modes <- vapply(seq_len(fit$k), function(q) count_local_maxima(T_h[st_h[q]:en_h[q], q]), 0L)
  pct_multi <- 100 * mean(n_modes > 1L)

  row <- data.frame(
    ic = cf$ic, shape = cf$shape, time_s = el,
    k_true = K, k_hat = fit$k, matched = n_m, FP = fp, FN = fn,
    precision = n_m / max(1L, fit$k), recall = n_m / K, F1 = 2 * n_m / (K + fit$k),
    rec_isolated = sum(!in_co) / sum(!is_coeluting),
    rec_coelute = sum(in_co) / sum(is_coeluting),
    rec_trace = sum(in_tr) / sum(is_trace),
    mean_cosT = mean(m$cosT), med_cosT = median(m$cosT),
    mean_cosT_coelute = mean(m$cosT[in_co]), mean_cosT_trace = mean(m$cosT[in_tr]),
    mean_cosC = mean(m$cosC), med_cosC = median(m$cosC),
    mean_ab_cor = mean(m$ab_cor), absent_spec = mean(m$abs_clean),
    med_rel_err = median(m$rel_err),
    full_88M_R2 = r2_out$r2, full_88M_RMSE = r2_out$rmse,
    pct_unimodal = pct_uni, pct_logconcave = pct_lc, pct_multimodal = pct_multi,
    loss = fit$loss, gic = fit$gic, nnz = csf_gc$nnz, csf_mb = csf_mb
  )
  rows[[length(rows) + 1L]] <- row
  cat(sprintf("  time=%.1fs | k=%d (matched=%d/1000, FP=%d, FN=%d, prec=%.4f, rec=%.4f, F1=%.4f) | R2=%.5f | cosT=%.5f (co=%.5f, trace=%.5f) | ab_r=%.5f | abs_spec=%.3f | multiPeak=%.1f%%\n\n",
              el, fit$k, n_m, fp, fn, row$precision, row$recall, row$F1,
              row$full_88M_R2, row$mean_cosT, row$mean_cosT_coelute, row$mean_cosT_trace,
              row$mean_ab_cor, row$absent_spec, row$pct_multimodal))

  if (cf$ic == "support") {
    saved_profiles[[cf$shape]] <- list(T_h = T_h, match = m, st_h = st_h, en_h = en_h)
  }
}

df_res <- do.call(rbind, rows)
rownames(df_res) <- NULL
cat("=== SUMMARY TABLE (1,000 Compounds, Half Absent/Sample, 10,000 x 550 x 16 GC/MS) ===\n")
print(df_res[, c("ic", "shape", "time_s", "k_hat", "matched", "FP", "FN", "F1",
                 "mean_cosT", "mean_cosT_coelute", "mean_cosT_trace",
                 "mean_ab_cor", "med_rel_err", "full_88M_R2", "pct_multimodal")],
      digits = 4, row.names = FALSE)
write.csv(df_res, file.path(res_dir, "gcms_shape_1000_10000x550x16.csv"), row.names = FALSE)

# Save compact plotting slice (one illustrative co-eluting doublet + one trace peak)
co_idx <- which(is_coeluting)
tr_idx <- which(is_trace & !is_coeluting)
# Pick a co-eluting doublet where both are matched across all 3 shapes and 'none' has lower cosT than 'logconcave'
m_none <- saved_profiles$none$match
m_uni  <- saved_profiles$unimodal$match
m_lc   <- saved_profiles$logconcave$match
common_m <- Reduce(intersect, list(m_none$matched, m_uni$matched, m_lc$matched))
co_common <- intersect(co_idx, common_m)
gain_co <- vapply(co_common, function(q) {
  c_lc <- m_lc$cosT[match(q, m_lc$matched)]
  c_no <- m_none$cosT[match(q, m_none$matched)]
  c_lc - c_no
}, 0.)
best_co <- co_common[which.max(gain_co)]
# Find its doublet partner
partner_co <- co_idx[which.min(abs(apices[co_idx] - apices[best_co]) + ifelse(co_idx == best_co, 1e6, 0))]
tr_common <- intersect(tr_idx, common_m)
gain_tr <- vapply(tr_common, function(q) {
  m_lc$cosT[match(q, m_lc$matched)] - m_none$cosT[match(q, m_none$matched)]
}, 0.)
best_tr <- tr_common[which.max(gain_tr)]

extract_slice <- function(q_vec) {
  r0 <- max(1L, min(true_st[q_vec]) - 3L)
  r1 <- min(nt, max(true_en[q_vec]) + 3L)
  scans <- r0:r1
  out <- list(scans = scans, q_vec = q_vec, true = T_true[scans, q_vec, drop = FALSE])
  for (sh in c("none", "unimodal", "logconcave")) {
    sp <- saved_profiles[[sh]]
    js <- sp$match$j_hat[match(q_vec, sp$match$matched)]
    mat <- matrix(0, length(scans), length(q_vec))
    for (ii in seq_along(q_vec)) {
      if (!is.na(js[ii])) {
        v <- sp$T_h[scans, js[ii]]
        mat[, ii] <- v / max(1e-12, sum(v))
      }
    }
    out[[sh]] <- mat
  }
  out
}

plot_data <- list(
  df_res = df_res,
  doublet = extract_slice(sort(c(best_co, partner_co))),
  trace_peak = extract_slice(best_tr)
)
saveRDS(plot_data, file.path(res_dir, "gcms_shape_1000_plotdata.rds"))
cat("Saved benchmark CSV and compact plot data.\n")
