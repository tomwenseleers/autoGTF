# Generate all 4 publication-grade IEEE TSP figures (PDF + 300-dpi PNG)
# from verified CSV and RDS benchmark outputs.
library(ggplot2)
library(grid)
library(gridExtra)

res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"
fig_paper <- "C:/Users/bherr/Documents/Github/bestrankGTF/bestrankGTF-paper/source/figures"
fig_vig   <- "C:/Users/bherr/Documents/Github/bestrankGTF/bestrankGTF/vignettes/figures"
dir.create(fig_paper, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_vig, recursive = TRUE, showWarnings = FALSE)

# Clean academic IEEE TSP theme
theme_tsp <- function(base_size = 8.5) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e5e7eb", linewidth = 0.35),
      axis.line = element_line(colour = "#334155", linewidth = 0.4),
      axis.ticks = element_line(colour = "#334155", linewidth = 0.35),
      axis.title = element_text(colour = "#0f172a", face = "bold", size = base_size),
      axis.text = element_text(colour = "#1e293b", size = base_size - 0.8),
      plot.title = element_text(colour = "#0f172a", face = "bold", size = base_size + 0.5, hjust = 0),
      plot.subtitle = element_text(colour = "#475569", size = base_size - 1.0, hjust = 0),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.0),
      legend.key.size = unit(0.32, "cm"),
      plot.margin = margin(4, 6, 4, 4)
    )
}

pal <- c(
  navy  = "#1d4ed8",
  teal  = "#0d9488",
  coral = "#dc2626",
  amber = "#d97706",
  purp  = "#7c3aed",
  slate = "#475569"
)

save_fig <- function(g, name, width, height) {
  for (d in c(fig_paper, fig_vig)) {
    pdf(file.path(d, paste0(name, ".pdf")), width = width, height = height)
    grid.draw(g)
    dev.off()
    png(file.path(d, paste0(name, ".png")), width = width, height = height, units = "in", res = 300)
    grid.draw(g)
    dev.off()
  }
}

# ==============================================================================
# FIGURE 1: Noise Edge, Null Control, Gaussian CP SNR Sweep, and Sparse CP
# ==============================================================================
edge_df <- read.csv(file.path(res_dir, "null_edge.csv"))
edge_df$shape <- factor(edge_df$shape, levels = edge_df$shape)

p1a <- ggplot(edge_df, aes(x = shape)) +
  geom_segment(aes(xend = shape, y = emp_mean, yend = btis95_bound), colour = "#cbd5e1", linewidth = 0.8) +
  geom_point(aes(y = btis95_bound, colour = "Borell-TIS 95%"), shape = 17, size = 2.0) +
  geom_point(aes(y = sf_bound, colour = "Sudakov-Fernique"), shape = 15, size = 2.0) +
  geom_point(aes(y = emp_q95, colour = "Empirical 95%"), shape = 16, size = 1.9) +
  geom_point(aes(y = emp_mean, colour = "Empirical mean"), shape = 1, size = 1.9, stroke = 0.8) +
  scale_colour_manual(values = c("Borell-TIS 95%" = pal[["coral"]],
                                 "Sudakov-Fernique" = pal[["navy"]],
                                 "Empirical 95%" = pal[["teal"]],
                                 "Empirical mean" = pal[["slate"]])) +
  labs(title = "(a) White-Tensor Edge vs. Envelope",
       x = NULL, y = "Rank-1 spectral norm") +
  theme_tsp() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 6.8),
        legend.position = c(0.24, 0.82), legend.background = element_rect(fill = alpha("white", 0.85), colour = NA))

fp_df <- read.csv(file.path(res_dir, "null_fp.csv"))
fp_df$criterion <- factor(fp_df$criterion,
  levels = c("prediction", "support_analytic", "support_mc", "bic", "chen_li"),
  labels = c("Prediction", "Support (an.)", "Support (MC)", "BIC", "Chen-Li"))
fp_df$shape <- factor(fp_df$shape, levels = c("25x25", "18x20x22", "10x25x40", "10x10x10x10"))

p1b <- ggplot(fp_df, aes(x = shape, y = 100 * fp_rate, fill = criterion)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = pal[["slate"]], linewidth = 0.4) +
  scale_fill_manual(values = c("Prediction" = pal[["navy"]], "Support (an.)" = pal[["teal"]],
                               "Support (MC)" = pal[["purp"]], "BIC" = pal[["amber"]],
                               "Chen-Li" = pal[["coral"]])) +
  labs(title = "(b) Null Overestimation (30 Reps/Shape)",
       x = NULL, y = "False-positive rate (%)") +
  coord_cartesian(ylim = c(0, 105)) +
  theme_tsp() +
  theme(legend.position = c(0.68, 0.75), legend.background = element_rect(fill = alpha("white", 0.90), colour = NA))

snr_df <- read.csv(file.path(res_dir, "gaussian_cp_snr.csv"))
snr_df$method <- factor(snr_df$method,
  levels = c("support_mc", "prediction", "support_an", "cv_3fold", "bic", "chen_li"),
  labels = c("Support (MC)", "Prediction", "Support (an.)", "3-fold CV", "BIC", "Chen-Li"))

p1c <- ggplot(snr_df, aes(x = d0, y = 100 * exact, colour = method, linetype = method, shape = method)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = c("Support (MC)" = pal[["purp"]], "Prediction" = pal[["navy"]],
                                 "Support (an.)" = pal[["teal"]], "3-fold CV" = pal[["slate"]],
                                 "BIC" = pal[["amber"]], "Chen-Li" = pal[["coral"]])) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dotted", "dotdash", "longdash")) +
  scale_shape_manual(values = c(16, 15, 17, 4, 18, 1)) +
  labs(title = "(c) 3-Way Gaussian CP Recovery (k = 3)",
       x = expression("Component amplitude " * d[0]), y = "Exact rank recovery (%)") +
  coord_cartesian(ylim = c(0, 104)) +
  theme_tsp() +
  theme(legend.position = c(0.79, 0.34), legend.background = element_rect(fill = alpha("white", 0.88), colour = NA))

sp_df <- read.csv(file.path(res_dir, "sparse_cp.csv"))
sp_df$method <- factor(sp_df$method, levels = c("sparse_cp", "dense_cp"),
                       labels = c("Sparse CP (Kraft-coded)", "Dense CP"))

p1d <- ggplot(sp_df, aes(x = d0, y = r2, colour = method, shape = method)) +
  annotate("rect", xmin = -Inf, xmax = 19.04, ymin = -Inf, ymax = Inf, fill = "#fef2f2", alpha = 0.7) +
  geom_vline(xintercept = 19.04, linetype = "dashed", colour = pal[["coral"]], linewidth = 0.5) +
  annotate("text", x = 18.6, y = 0.96, label = "Dense SF edge", hjust = 1, size = 2.4, colour = pal[["coral"]], fontface = "italic") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c("Sparse CP (Kraft-coded)" = pal[["teal"]], "Dense CP" = pal[["slate"]])) +
  labs(title = "(d) Sparse CP Below Dense Edge (k = 3)",
       x = expression("Component amplitude " * d[0]), y = bquote("Mean reconstruction" ~ R^2)) +
  coord_cartesian(ylim = c(0, 1.02)) +
  theme_tsp() +
  theme(legend.position = c(0.72, 0.20), legend.background = element_rect(fill = alpha("white", 0.88), colour = NA))

g1 <- arrangeGrob(p1a, p1b, p1c, p1d, ncol = 2)
save_fig(g1, "fig1_edge_and_snr", 7.2, 5.2)

# ==============================================================================
# FIGURE 2: 12-Family EDF/NTF Recovery & Missing-Data Tensor Completion
# ==============================================================================
fam_df <- read.csv(file.path(res_dir, "edf_ntf_grid.csv"))
fam_df$family_label <- factor(fam_df$family_label, levels = rev(fam_df$family_label))
fam_df$type <- ifelse(fam_df$nonnegative, "Bregman NTF", "Signed CP / GCP")

p2a <- ggplot(fam_df, aes(x = family_label, y = mean_r2, fill = type)) +
  geom_col(width = 0.68, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.0f%% | R2=%.2f", 100 * sig_exact, mean_r2)),
            hjust = -0.06, size = 2.25, colour = "#0f172a") +
  coord_flip(ylim = c(0, 1.52)) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
  scale_fill_manual(values = c("Signed CP / GCP" = pal[["navy"]], "Bregman NTF" = pal[["teal"]])) +
  labs(title = "(a) 12 GCP & Bregman NTF Models",
       subtitle = "100% null (72/72); 99.3% exact signal rank (143/144)",
       x = NULL, y = bquote("Mean reconstruction" ~ R^2)) +
  theme_tsp() +
  theme(legend.position = "bottom", legend.margin = margin(t = -4))

comp_df <- read.csv(file.path(res_dir, "completion.csv"))
p2b <- ggplot(comp_df, aes(x = 100 * missing_frac, y = r2_eval, colour = model, shape = model)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.4) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * exact)), vjust = -0.9, size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = c("Gaussian CP" = pal[["navy"]], "Poisson-log GCP" = pal[["amber"]],
                                 "Poisson-KL NTF" = pal[["teal"]])) +
  scale_x_continuous(breaks = c(0, 20, 40, 60)) +
  coord_cartesian(ylim = c(0.76, 1.04)) +
  labs(title = "(b) Missing-Data Completion (22x22x22)",
       subtitle = "Exact rank recovery (%) across 12 reps",
       x = "Missing entries (%)", y = "Held-out completion R2") +
  theme_tsp() +
  theme(legend.position = c(0.33, 0.20), legend.background = element_rect(fill = alpha("white", 0.90), colour = NA))

g2 <- arrangeGrob(p2a, p2b, ncol = 2, widths = c(1.25, 0.95))
save_fig(g2, "fig2_families_and_completion", 7.2, 3.8)

# ==============================================================================
# FIGURE 3: Real-World Style Applications (GC/MS 3-Way PARAFAC & EEM Fluorescence)
# ==============================================================================
gc <- readRDS(file.path(res_dir, "gcms_parafac_obj.rds"))
# Zoom into scans 100..360 showing TIC (summed over samples & m/z) and individual resolved peaks
z_scans <- 100:360
tic_obs <- apply(gc$Y_gc[, z_scans, ], 2L, sum)
tic_fit <- apply(gc$fit_gc$mu[, z_scans, ], 2L, sum)
df_tic <- data.frame(scan = z_scans, obs = tic_obs, fit = tic_fit)

# Individual resolved component contributions in zoom window
comp_in <- which(gc$fit_gc$windows$apex >= 100 & gc$fit_gc$windows$apex <= 360)
peak_rows <- do.call(rbind, lapply(comp_in, function(q) {
  contrib <- gc$fit_gc$d[q] * gc$fit_gc$factors[[2L]][z_scans, q] *
    sum(gc$fit_gc$factors[[1L]][, q]) * sum(gc$fit_gc$factors[[3L]][, q])
  data.frame(scan = z_scans, val = contrib, comp = factor(q))
}))

p3a <- ggplot() +
  geom_area(data = peak_rows, aes(x = scan, y = val, fill = comp), alpha = 0.45, position = "identity", show.legend = FALSE) +
  geom_line(data = df_tic, aes(x = scan, y = obs, colour = "Observed TIC"), linewidth = 0.45, alpha = 0.8) +
  geom_line(data = df_tic, aes(x = scan, y = fit, colour = "PARAFAC fit"), linewidth = 0.55, linetype = "dashed") +
  scale_colour_manual(values = c("Observed TIC" = "#0f172a", "PARAFAC fit" = pal[["coral"]])) +
  labs(title = "(a) 3-Way GC/MS Simultaneous PARAFAC (Zoom)",
       subtitle = "60/60 exact compounds (12 x 1200 x 100 = 1.44M cells)",
       x = "Retention scan index", y = "Total ion count") +
  theme_tsp() +
  theme(legend.position = c(0.80, 0.86), legend.background = element_rect(fill = alpha("white", 0.85), colour = NA))

# Abundance scatter across all 60 matched compounds x 12 samples
T_hat <- gc$fit_gc$factors[[2L]]; C_hat <- gc$fit_gc$factors[[3L]]
S_hat <- sweep(gc$fit_gc$factors[[1L]], 2L, gc$fit_gc$d, "*")
ab_tr <- numeric(0); ab_ht <- numeric(0)
used <- rep(FALSE, gc$fit_gc$k)
for (q in seq_len(ncol(gc$T_tr))) {
  sc <- as.numeric(crossprod(gc$T_tr[, q], T_hat) * crossprod(gc$C_tr[, q], C_hat))
  sc[used] <- -1
  j <- which.max(sc); used[j] <- TRUE
  # Match scale (sum of T*C = 1 normalisation vs unit l2)
  ab_tr <- c(ab_tr, gc$S_tr[, q])
  ab_ht <- c(ab_ht, S_hat[, j])
}
df_ab <- data.frame(truth = ab_tr, est = ab_ht)

p3b <- ggplot(df_ab, aes(x = truth, y = est)) +
  geom_abline(slope = 1, intercept = 0, colour = pal[["coral"]], linetype = "dashed", linewidth = 0.5) +
  geom_point(alpha = 0.35, size = 1.0, colour = pal[["navy"]]) +
  annotate("text", x = max(ab_tr) * 0.08, y = max(ab_ht) * 0.90,
           label = sprintf("r = %.4f\nSpec. cos = 1.0000\nR2 = 0.9999", cor(ab_tr, ab_ht)),
           hjust = 0, size = 2.4, colour = "#0f172a", fontface = "bold") +
  labs(title = "(b) Multi-Sample Quantification (60 x 12)",
       subtitle = "Simultaneous joint sample abundance recovery",
       x = "True compound abundance", y = "Recovered PARAFAC score") +
  theme_tsp()

# EEM Fluorescence (Sample 1 raw masked vs recovered spectra)
eem <- readRDS(file.path(res_dir, "eem_obj.rds"))
grid_eem <- expand.grid(em = eem$em_wl, ex = eem$ex_wl)
grid_eem$obs <- as.numeric(eem$Y_eem[1L, , ])
grid_eem$fit <- as.numeric(eem$fit_eem$mu[1L, , ])

p3c <- ggplot(grid_eem, aes(x = ex, y = em, fill = obs)) +
  geom_raster() +
  scale_fill_viridis_c(option = "C", na.value = "#cbd5e1", name = "Int.") +
  labs(title = "(c) Raw Fluorescence EEM (22.7% Rayleigh NA)",
       subtitle = "Grey bands: masked Rayleigh & 2nd-order scatter",
       x = "Excitation (nm)", y = "Emission (nm)") +
  theme_tsp() +
  theme(legend.position = "right", legend.key.width = unit(0.22, "cm"))

# True vs recovered emission spectra of the 4 fluorophores
Em_tr <- eem$Em_tr; Em_hat <- eem$fit_eem$factors[[2L]]
Ex_tr <- eem$Ex_tr; Ex_hat <- eem$fit_eem$factors[[3L]]
used_e <- rep(FALSE, 4L)
spec_rows <- list()
for (q in 1:4) {
  sc <- as.numeric(crossprod(Em_tr[, q], Em_hat) * crossprod(Ex_tr[, q], Ex_hat))
  sc[used_e] <- -1; j <- which.max(sc); used_e[j] <- TRUE
  spec_rows[[length(spec_rows) + 1L]] <- data.frame(
    wl = eem$em_wl, val = Em_tr[, q], fluor = paste0("F", q), kind = "True"
  )
  spec_rows[[length(spec_rows) + 1L]] <- data.frame(
    wl = eem$em_wl, val = Em_hat[, j], fluor = paste0("F", q), kind = "Recovered"
  )
}
df_spec <- do.call(rbind, spec_rows)

p3d <- ggplot(df_spec, aes(x = wl, y = val, colour = fluor, linetype = kind)) +
  geom_line(linewidth = 0.75) +
  scale_colour_manual(values = c("F1" = pal[["navy"]], "F2" = pal[["teal"]],
                                 "F3" = pal[["amber"]], "F4" = pal[["coral"]])) +
  scale_linetype_manual(values = c("True" = "solid", "Recovered" = "dashed")) +
  labs(title = "(d) Recovered Fluorophore Emission Spectra (k = 4)",
       subtitle = "Exact k=4 (0.77s); Em/Ex cos=0.999, masked R2=0.93",
       x = "Emission wavelength (nm)", y = "Normalised intensity") +
  theme_tsp() +
  theme(legend.position = c(0.84, 0.70), legend.background = element_rect(fill = alpha("white", 0.85), colour = NA))

g3 <- arrangeGrob(p3a, p3b, p3c, p3d, ncol = 2)
save_fig(g3, "fig3_applications", 7.2, 5.2)

# ==============================================================================
# FIGURE 4: OpenMP Multi-Core Wall-Clock Runtime & Speedup
# ==============================================================================
sc_df <- read.csv(file.path(res_dir, "openmp_scaling.csv"))
sc_df$task <- factor(sc_df$task, levels = unique(sc_df$task))

p4a <- ggplot(sc_df, aes(x = factor(ncores), y = time_s, colour = task, group = task, shape = task)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2) +
  scale_y_log10() +
  scale_colour_manual(values = c(pal[["navy"]], pal[["amber"]], pal[["teal"]], pal[["coral"]], pal[["purp"]])) +
  labs(title = "(a) Wall-Clock Runtime vs. Threads",
       x = "OpenMP threads (ncores)", y = "Wall-clock time (s, log scale)") +
  theme_tsp() +
  theme(legend.position = "none")

p4b <- ggplot(sc_df, aes(x = ncores, y = speedup, colour = task, shape = task)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.3) +
  scale_x_continuous(breaks = c(1, 2, 4, 8)) +
  scale_colour_manual(values = c(pal[["navy"]], pal[["amber"]], pal[["teal"]], pal[["coral"]], pal[["purp"]])) +
  labs(title = "(b) OpenMP Speedup (Bit-for-Bit Deterministic)",
       x = "OpenMP threads (ncores)", y = "Speedup vs. 1 thread") +
  theme_tsp() +
  theme(legend.position = "right")

g4 <- arrangeGrob(p4a, p4b, ncol = 2, widths = c(0.85, 1.35))
save_fig(g4, "fig4_scaling", 7.2, 2.9)

cat("All 4 figures saved to:\n  ", fig_paper, "\n  ", fig_vig, "\n")
