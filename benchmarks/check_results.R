# Reproducible verification script asserting all paper/website benchmark claims.
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"

edge <- read.csv(file.path(res_dir, "null_edge.csv"))
stopifnot(all(edge$emp_mean < edge$sf_bound))
stopifnot(all(edge$emp_q95 < edge$btis95_bound))

fp <- read.csv(file.path(res_dir, "null_fp.csv"))
stopifnot(all(fp$fp_rate[fp$criterion == "prediction"] == 0))
stopifnot(all(fp$fp_rate[fp$criterion == "support_analytic"] == 0))
stopifnot(mean(fp$fp_rate[fp$criterion == "support_mc"]) <= 0.05)

snr <- read.csv(file.path(res_dir, "gaussian_cp_snr.csv"))
stopifnot(all(snr$exact[snr$method == "prediction" & snr$d0 >= 22] == 1))
stopifnot(snr$exact[snr$method == "support_mc" & snr$d0 == 14] >= 0.90)

sp <- read.csv(file.path(res_dir, "sparse_cp.csv"))
stopifnot(sp$r2[sp$method == "sparse_cp" & sp$d0 == 17] > 0.75)
stopifnot(sp$r2[sp$method == "dense_cp" & sp$d0 == 17] < 0.15)

tk <- read.csv(file.path(res_dir, "tucker_recovery.csv"))
stopifnot(all(tk$exact[tk$criterion %in% c("prediction", "support")] == 1))

fam <- read.csv(file.path(res_dir, "edf_ntf_grid.csv"))
stopifnot(all(fam$null_exact == 1))
stopifnot(mean(fam$sig_exact) >= 0.99)

comp <- read.csv(file.path(res_dir, "completion.csv"))
stopifnot(all(comp$exact == 1))
stopifnot(all(comp$r2_eval >= 0.84))

gc <- read.csv(file.path(res_dir, "gcms_parafac.csv"))
stopifnot(gc$k_hat == gc$k_true, gc$matched == gc$k_true, gc$recon_r2 > 0.999)

eem <- read.csv(file.path(res_dir, "eem_fluorescence.csv"))
stopifnot(eem$k_hat == eem$k_true, eem$r2_all > 0.99, eem$r2_masked > 0.90)

sc <- read.csv(file.path(res_dir, "openmp_scaling.csv"))
stopifnot(max(sc$speedup) >= 3.5)
for (t in unique(sc$task)) {
  stopifnot(length(unique(sc$k_hat[sc$task == t])) == 1L)
}

cat("ALL BENCHMARK ASSERTIONS PASSED.\n")
