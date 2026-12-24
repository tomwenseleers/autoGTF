# Masked EM-HOOI Tucker completion benchmark + Real 3-way ecological tensor
# analysis and completion (vegan::pyrifos: 12 ditches x 11 weeks x species).
.libPaths("C:/R/R-4.5.0/library")
suppressPackageStartupMessages({
  library(autoGTF)
  library(vegan)
  library(ggplot2)
  library(patchwork)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoGTF/benchmarks/results"
fig_dir <- "c:/Users/bherr/Documents/Github/autoGTF/autoGTF-paper/source/figures"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

r2_score <- function(truth, pred) 1 - sum((truth - pred)^2) / sum((truth - mean(truth))^2)

unfold <- function(A, m) {
  d <- dim(A); p <- c(m, seq_along(d)[-m])
  B <- aperm(A, p); dim(B) <- c(d[m], length(A) / d[m]); B
}
fold <- function(mat, m, d) {
  p <- c(m, seq_along(d)[-m]); aperm(array(mat, dim = d[p]), order(p))
}
mprod <- function(A, M, m) {
  d <- dim(A); dn <- d; dn[m] <- nrow(M); fold(M %*% unfold(A, m), m, dn)
}

# ==============================================================================
# PART A: Masked EM-HOOI Tucker Completion vs CP Completion (0-50% MCAR NA)
# ==============================================================================
cat("=== Part A: Masked EM-HOOI Tucker Completion Benchmark ===\n")
dims <- c(20L, 18L, 24L)
true_r <- c(3L, 2L, 4L)
nrep <- 10L
tk_rows <- list()

for (mf in c(0.0, 0.20, 0.40, 0.50)) {
  tk_exact <- 0L; tk_null <- 0L; cp_null <- 0L
  r2_tk <- numeric(nrep); r2_cp <- numeric(nrep); k_cp <- numeric(nrep)
  tm_tk <- numeric(nrep); tm_cp <- numeric(nrep)
  for (rep in seq_len(nrep)) {
    set.seed(81000L + round(mf * 100) * 50L + rep)
    U1 <- qr.Q(qr(matrix(rnorm(dims[1] * true_r[1]), dims[1], true_r[1])))
    U2 <- qr.Q(qr(matrix(rnorm(dims[2] * true_r[2]), dims[2], true_r[2])))
    U3 <- qr.Q(qr(matrix(rnorm(dims[3] * true_r[3]), dims[3], true_r[3])))
    G <- array(0, dim = true_r)
    G[1,1,1] <- 36; G[2,2,2] <- 34; G[3,1,3] <- 32; G[1,2,4] <- 30; G[2,1,4] <- 28; G[3,2,1] <- 26
    T0 <- mprod(mprod(mprod(G, U1, 1L), U2, 2L), U3, 3L)
    Y <- T0 + array(rnorm(prod(dims)), dim = dims)
    mask <- if (mf > 0) array(runif(prod(dims)) < mf, dim = dims) else array(FALSE, dim = dims)
    Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
    idx <- if (mf > 0) mask else array(TRUE, dim = dims)

    t0 <- proc.time()[3]
    ftk <- gtf(Y_in, model = "tucker", ic = "prediction", ncores = 4L)
    tm_tk[rep] <- proc.time()[3] - t0
    tk_exact <- tk_exact + as.integer(identical(as.integer(ftk$ranks), true_r))
    r2_tk[rep] <- r2_score(T0[idx], predict(ftk)[idx])

    t0 <- proc.time()[3]
    fcp <- gtf(Y_in, model = "cp", ic = "prediction", max_rank = 10L, ncores = 4L)
    tm_cp[rep] <- proc.time()[3] - t0
    k_cp[rep] <- fcp$k
    r2_cp[rep] <- r2_score(T0[idx], predict(fcp)[idx])

    if (rep <= 5L) {
      Yn <- array(rnorm(prod(dims)), dim = dims)
      if (mf > 0) Yn[mask] <- NA_real_
      fn_tk <- gtf(Yn, model = "tucker", dispersion = 1, ic = "prediction", ncores = 4L)
      fn_cp <- gtf(Yn, model = "cp", dispersion = 1, ic = "prediction", max_rank = 4L, ncores = 4L)
      tk_null <- tk_null + as.integer(all(fn_tk$ranks == 0L))
      cp_null <- cp_null + as.integer(fn_cp$k == 0L)
    }
  }
  tk_rows[[length(tk_rows) + 1L]] <- data.frame(
    missing_pct = 100 * mf,
    tucker_exact_rate = tk_exact / nrep,
    tucker_null_exact = tk_null / 5,
    cp_null_exact = cp_null / 5,
    tucker_r2 = mean(r2_tk), tucker_r2_sd = sd(r2_tk), tucker_time_s = mean(tm_tk),
    cp_mean_k = mean(k_cp), cp_r2 = mean(r2_cp), cp_r2_sd = sd(r2_cp), cp_time_s = mean(tm_cp)
  )
  cat(sprintf("  %2.0f%% NA: Tucker exact=%3.0f%% (null=%3.0f%%) R2=%.4f (%.2fs) | CP k=%.1f R2=%.4f (%.2fs)\n",
              100 * mf, 100 * tk_exact / nrep, 100 * tk_null / 5, mean(r2_tk), mean(tm_tk),
              mean(k_cp), mean(r2_cp), mean(tm_cp)))
}
df_tk <- do.call(rbind, tk_rows)
write.csv(df_tk, file.path(res_dir, "tucker_completion.csv"), row.names = FALSE)

# ==============================================================================
# PART B: Real 3-Way Ecological Tensor (vegan::pyrifos: 12 ditches x 11 weeks x species)
# ==============================================================================
cat("=== Part B: Real 3-Way Ecological Community Tensor (vegan::pyrifos) ===\n")
data(pyrifos, package = "vegan")
# Structure from ?vegan::pyrifos: 11 weeks (-4, -1, 0.1, 1, 2, 4, 8, 12, 15, 19, 24) x 12 ditches
weeks <- c(-4, -1, 0.1, 1, 2, 4, 8, 12, 15, 19, 24)
# Chlorpyrifos dose (ug/L) for ditches 1..12 (canonical van den Brink & ter Braak 1999 design):
dose <- c(0.1, 0, 0, 0.9, 0, 44, 6, 0.1, 44, 0.9, 0, 6)
# Retain prevalent species occurring in >= 12 of 132 ditch-weeks
Y_mat <- as.matrix(pyrifos)
keep_sp <- colSums(Y_mat > 0) >= 12L
Y_sub <- Y_mat[, keep_sp, drop = FALSE]
n_sp <- ncol(Y_sub)
cat(sprintf("Retained %d prevalent invertebrate taxa (12 ditches x 11 weeks x %d species = %d cells, %.1f%% zeros)\n",
            n_sp, n_sp, 12L * 11L * n_sp, 100 * mean(Y_sub == 0)))

# Arrange into 3-way tensor: mode 1 = ditch (12), mode 2 = week (11), mode 3 = species (n_sp)
# Note row order in pyrifos is w.4.c1..w.4.c12, w.1.c1..w.1.c12, ... (ditch varies fastest, then week!)
T_eco <- array(NA_real_, dim = c(12L, 11L, n_sp),
               dimnames = list(paste0("D", 1:12), paste0("W", weeks), colnames(Y_sub)))
for (w in 1:11) {
  rows_w <- ((w - 1L) * 12L + 1L):(w * 12L)
  T_eco[, w, ] <- Y_sub[rows_w, ]
}

# Full-tensor fits on log-abundance scale (plus species baseline mean & NTF)
fit_cp_p <- gtf(T_eco, family = gaussian(), model = "cp", ic = "prediction", max_rank = 12L, ncores = 4L)
fit_cp_s <- gtf(T_eco, family = gaussian(), model = "cp", ic = "support", max_rank = 12L, ncores = 4L)
fit_ntf  <- gtf(T_eco, family = gaussian(), model = "cp", nonnegative = TRUE, ic = "prediction", max_rank = 12L, ncores = 4L)
fit_tuck <- gtf(T_eco, family = gaussian(), model = "tucker", ic = "prediction", ncores = 4L)

# Also fit CP with species main effects so components directly isolate spatiotemporal dose-response!
fit_cp_me <- gtf(T_eco, family = gaussian(), model = "cp", main_effects = 3L, ic = "prediction", max_rank = 12L, ncores = 4L)

cat(sprintf("Full pyrifos fits: CP(pred) k=%d | CP(sup) k=%d | CP+spME k=%d | NTF k=%d | Tucker ranks=(%s)\n",
            fit_cp_p$k, fit_cp_s$k, fit_cp_me$k, fit_ntf$k, paste(fit_tuck$ranks, collapse=",")))

# Check correlation of CP+main_effects ditch factor with log1p(dose)
ditch_cors <- abs(cor(fit_cp_me$factors[[1L]], log1p(dose)))
best_dose_comp <- which.max(ditch_cors)
cat(sprintf("Strongest dose-response component in CP+spME: comp %d, |r(ditch, log1p(dose))| = %.3f\n",
            best_dose_comp, ditch_cors[best_dose_comp]))
# Orient so positive ditch score = higher dose
sgn <- sign(cor(fit_cp_me$factors[[1L]][, best_dose_comp], log1p(dose)))
ditch_score <- fit_cp_me$factors[[1L]][, best_dose_comp] * sgn
# Orient week score so post-treatment weeks (w=3..7) are negative (crash) or positive (effect)
week_score <- fit_cp_me$factors[[2L]][, best_dose_comp]
sp_score   <- fit_cp_me$factors[[3L]][, best_dose_comp]
if (mean(week_score[3:6]) < 0) { week_score <- -week_score; sp_score <- -sp_score }

df_ditch <- data.frame(ditch = 1:12, dose = dose, log_dose = log1p(dose), score = ditch_score)
df_week  <- data.frame(week_idx = 1:11, week = weeks, score = week_score)
df_sp    <- data.frame(species = colnames(Y_sub), loading = sp_score)
df_sp    <- df_sp[order(df_sp$loading), ]
write.csv(df_ditch, file.path(res_dir, "pyrifos_ditch.csv"), row.names = FALSE)
write.csv(df_week,  file.path(res_dir, "pyrifos_week.csv"),  row.names = FALSE)
write.csv(df_sp,    file.path(res_dir, "pyrifos_species.csv"), row.names = FALSE)

# 5-fold ecological tensor completion:
# (B1) 20% random missing entries AND (B2) Whole ditch-week survey missing (20% of 132 ditch-weeks masked!)
eco_cv <- list()
set.seed(82001)
# B1: 5-fold random entry completion
entry_folds <- array(sample(rep(1:5, length.out = length(T_eco))), dim = dim(T_eco))
for (fd in 1:5) {
  mk <- (entry_folds == fd)
  Tm <- T_eco; Tm[mk] <- NA_real_
  f1 <- gtf(Tm, model = "cp", main_effects = 3L, ic = "prediction", max_rank = 12L, ncores = 4L)
  f2 <- gtf(Tm, model = "cp", nonnegative = TRUE, ic = "prediction", max_rank = 12L, ncores = 4L)
  f3 <- gtf(Tm, model = "tucker", ic = "prediction", ncores = 4L)
  # Species-mean baseline
  sp_m <- apply(Tm, 3L, mean, na.rm = TRUE)
  base_sp <- array(rep(sp_m, each = 12L * 11L), dim = dim(T_eco))
  # Additive ditch+week+species mean baseline
  dw_m <- apply(Tm, c(2L, 3L), mean, na.rm = TRUE)
  base_ws <- array(NA_real_, dim = dim(T_eco))
  for (d in 1:12) base_ws[d, , ] <- dw_m
  base_ws[is.na(base_ws)] <- base_sp[is.na(base_ws)]

  for (it in list(list("CP + species effects", f1$k, predict(f1)),
                  list("Nonnegative CP (NTF)", f2$k, predict(f2)),
                  list("Masked EM-HOOI Tucker", paste(f3$ranks, collapse=","), predict(f3)),
                  list("Week x species mean", "0", base_ws),
                  list("Species mean", "0", base_sp))) {
    eco_cv[[length(eco_cv) + 1L]] <- data.frame(
      task = "20% random entries", fold = fd, method = it[[1]], rank_str = as.character(it[[2]]),
      r2 = r2_score(T_eco[mk], it[[3]][mk]), rmse = sqrt(mean((T_eco[mk] - it[[3]][mk])^2))
    )
  }
}

# B2: 5-fold WHOLE DITCH-WEEK SURVEY missing (masking entire 1 x 1 x n_sp community samples!)
set.seed(82002)
survey_folds <- matrix(sample(rep(1:5, length.out = 12L * 11L)), 12L, 11L)
for (fd in 1:5) {
  mk <- array(FALSE, dim = dim(T_eco))
  for (sp in seq_len(n_sp)) mk[, , sp] <- (survey_folds == fd)
  Tm <- T_eco; Tm[mk] <- NA_real_
  f1 <- gtf(Tm, model = "cp", main_effects = 3L, ic = "prediction", max_rank = 12L, ncores = 4L)
  f2 <- gtf(Tm, model = "cp", nonnegative = TRUE, ic = "prediction", max_rank = 12L, ncores = 4L)
  f3 <- gtf(Tm, model = "tucker", ic = "prediction", ncores = 4L)
  sp_m <- apply(Tm, 3L, mean, na.rm = TRUE)
  base_sp <- array(rep(sp_m, each = 12L * 11L), dim = dim(T_eco))
  dw_m <- apply(Tm, c(2L, 3L), mean, na.rm = TRUE)
  base_ws <- array(NA_real_, dim = dim(T_eco))
  for (d in 1:12) base_ws[d, , ] <- dw_m
  base_ws[is.na(base_ws)] <- base_sp[is.na(base_ws)]

  for (it in list(list("CP + species effects", f1$k, predict(f1)),
                  list("Nonnegative CP (NTF)", f2$k, predict(f2)),
                  list("Masked EM-HOOI Tucker", paste(f3$ranks, collapse=","), predict(f3)),
                  list("Week x species mean", "0", base_ws),
                  list("Species mean", "0", base_sp))) {
    eco_cv[[length(eco_cv) + 1L]] <- data.frame(
      task = "Missing ditch-week surveys", fold = fd, method = it[[1]], rank_str = as.character(it[[2]]),
      r2 = r2_score(T_eco[mk], it[[3]][mk]), rmse = sqrt(mean((T_eco[mk] - it[[3]][mk])^2))
    )
  }
}
df_eco_cv <- aggregate(cbind(r2, rmse) ~ task + method, data = do.call(rbind, eco_cv), FUN = mean)
write.csv(df_eco_cv, file.path(res_dir, "pyrifos_completion.csv"), row.names = FALSE)
print(df_eco_cv)

# ==============================================================================
# FIGURE: Masked Tucker Completion & Real 3-Way Ecological Tensor (eco_tensor_tucker.pdf)
# ==============================================================================
INK <- "#0F2537"; MUTED <- "#4A6074"; GRID <- "#E5ECF1"
TEAL <- "#00798C"; CORAL <- "#C84B31"; INDIGO <- "#3B3F9E"; GOLD <- "#D98A1A"; GREEN <- "#2A9D8F"; SLATE <- "#5E7180"

theme_jmlr <- function(base_size = 9.2) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = INK),
      plot.title = element_text(face = "bold", size = base_size + 0.5, colour = INK, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.1, colour = MUTED, margin = margin(b = 5)),
      axis.title = element_text(size = base_size - 0.3, colour = INK, face = "bold"),
      axis.text = element_text(size = base_size - 1.0, colour = MUTED),
      axis.line = element_line(colour = "#C8D5DF", linewidth = 0.45),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.2, colour = INK),
      legend.position = "bottom",
      plot.margin = margin(5, 7, 5, 5)
    )
}

df_tk_long <- rbind(
  data.frame(missing_pct = df_tk$missing_pct, r2 = df_tk$tucker_r2, method = "EM-HOOI Tucker (auto rank)",
             lbl = sprintf("%.0f%%", 100 * df_tk$tucker_exact_rate), vj = -0.9),
  data.frame(missing_pct = df_tk$missing_pct, r2 = df_tk$cp_r2, method = "Gaussian CP (auto rank)",
             lbl = sprintf("k=%.1f", df_tk$cp_mean_k), vj = 1.9)
)
pA <- ggplot(df_tk_long, aes(x = missing_pct, y = r2, colour = method, shape = method)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.4) +
  geom_text(aes(label = lbl, vjust = vj), size = 2.55, show.legend = FALSE) +
  scale_colour_manual(values = c("EM-HOOI Tucker (auto rank)" = TEAL, "Gaussian CP (auto rank)" = CORAL)) +
  scale_x_continuous(breaks = c(0, 20, 40, 50)) +
  coord_cartesian(ylim = c(0.86, 1.02)) +
  labs(title = "A. Masked Tucker vs. CP completion (20x18x24)",
       subtitle = "True Tucker rank (3,2,4); labels: exact Tucker % / mean CP k",
       x = "Missing entries (%)", y = expression("Held-out reconstruction " * R^2)) +
  theme_jmlr()

pB <- ggplot(df_ditch, aes(x = factor(dose), y = score, fill = factor(dose))) +
  geom_boxplot(alpha = 0.25, outlier.shape = NA, show.legend = FALSE) +
  geom_jitter(width = 0.12, size = 2.6, shape = 21, colour = INK, show.legend = FALSE) +
  scale_fill_manual(values = c("#2A9D8F", "#52B788", "#E9C46A", "#F4A261", "#C84B31")) +
  labs(title = "B. Pyrifos ditch factor vs. insecticide dose",
       subtitle = sprintf("Component %d ditch loading (|r| = %.2f with log1p dose)", best_dose_comp, ditch_cors[best_dose_comp]),
       x = expression("Chlorpyrifos concentration (" * mu * "g/L)"), y = "Ditch factor score") +
  theme_jmlr()

pC <- ggplot(df_week, aes(x = week, y = score)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = CORAL, linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = MUTED, linewidth = 0.45) +
  geom_line(colour = TEAL, linewidth = 0.9) +
  geom_point(colour = INK, fill = TEAL, shape = 21, size = 2.5) +
  annotate("text", x = 0.7, y = 0.04, label = "Treatment (week 0)", hjust = 0, size = 2.6, colour = CORAL, fontface = "bold") +
  labs(title = "C. Temporal impact & recovery profile",
       subtitle = "Mode-2 time factor across weeks -4 to +24",
       x = "Weeks relative to insecticide application", y = "Temporal factor loading") +
  theme_jmlr()

df_eco_cv$method <- factor(df_eco_cv$method,
  levels = c("Masked EM-HOOI Tucker", "CP + species effects", "Nonnegative CP (NTF)", "Week x species mean", "Species mean"))
pD <- ggplot(df_eco_cv, aes(x = task, y = r2, fill = method)) +
  geom_col(position = position_dodge(0.78), width = 0.72) +
  scale_fill_manual(values = c("Masked EM-HOOI Tucker" = INDIGO, "CP + species effects" = TEAL,
                               "Nonnegative CP (NTF)" = GREEN, "Week x species mean" = GOLD,
                               "Species mean" = SLATE)) +
  labs(title = "D. Ecological tensor completion (5-fold CV)",
       subtitle = sprintf("12 ditches x 11 weeks x %d aquatic invertebrate taxa", n_sp),
       x = NULL, y = expression("Held-out " * R^2)) +
  theme_jmlr() + guides(fill = guide_legend(nrow = 2))

fig_eco <- (pA | pB) / (pC | pD)
ggsave(file.path(fig_dir, "eco_tensor_tucker.pdf"), fig_eco, width = 9.2, height = 6.8, device = cairo_pdf, bg = "white")
ggsave(file.path(fig_dir, "eco_tensor_tucker.png"), fig_eco, width = 9.2, height = 6.8, dpi = 300, bg = "white")
cat("Saved eco_tensor_tucker.pdf/.png successfully.\n")
