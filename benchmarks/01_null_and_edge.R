# Benchmark 1: White-tensor injective norm edge vs Sudakov-Fernique / Borell-TIS
# and null false-positive calibration across orders M = 2, 3, 4 and 5 criteria.
library(bestrankGTF)
set.seed(1001)
dir.create("C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results",
           recursive = TRUE, showWarnings = FALSE)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"

shapes <- list(
  c(30L, 30L),
  c(20L, 60L),
  c(15L, 15L, 15L),
  c(25L, 25L, 25L),
  c(40L, 40L, 40L),
  c(10L, 30L, 60L),
  c(8L, 20L, 100L),
  c(12L, 12L, 12L, 12L),
  c(8L, 10L, 15L, 20L)
)

cat("=== Benchmark 1A: White-Tensor Injective Norm vs Sudakov-Fernique ===\n")
edge_df <- do.call(rbind, lapply(seq_along(shapes), function(idx) {
  dims <- shapes[[idx]]
  ne <- tensor_noise_edge(dims, alpha = 0.05, draws = 60L, n_starts = 10L, seed = 100L + idx)
  d_vals <- sqrt(ne$draws)
  sf <- sum(sqrt(dims))
  btis95 <- sf + sqrt(2 * log(20))
  data.frame(
    shape = paste(dims, collapse = "x"),
    order = length(dims),
    sum_dims = sum(dims),
    total_cells = prod(dims),
    emp_mean = mean(d_vals),
    emp_q95 = as.numeric(quantile(d_vals, 0.95)),
    emp_max = max(d_vals),
    sf_bound = sf,
    btis95_bound = btis95,
    ratio_mean_sf = mean(d_vals) / sf,
    ratio_q95_btis = as.numeric(quantile(d_vals, 0.95)) / btis95
  )
}))
print(edge_df, digits = 3, row.names = FALSE)
write.csv(edge_df, file.path(res_dir, "null_edge.csv"), row.names = FALSE)

cat("\n=== Benchmark 1B: Pure White-Noise False-Positive Rates (30 reps per shape) ===\n")
fp_shapes <- list(c(25L, 25L), c(18L, 20L, 22L), c(10L, 25L, 40L), c(10L, 10L, 10L, 10L))
nrep <- 30L
fp_rows <- list()
for (dims in fp_shapes) {
  sh <- paste(dims, collapse = "x")
  res <- replicate(nrep, {
    E <- array(rnorm(prod(dims)), dim = dims)
    c(
      prediction = bestrankGTF(E, ic = "prediction", dispersion = 1, max_rank = 4L)$k > 0L,
      support_analytic = bestrankGTF(E, ic = "support", dispersion = 1, max_rank = 4L)$k > 0L,
      support_mc = bestrankGTF(E, ic = "support", dispersion = 1, null_draws = 39L, max_rank = 4L)$k > 0L,
      bic = bestrankGTF(E, ic = "bic", dispersion = 1, max_rank = 4L)$k > 0L,
      chen_li = bestrankGTF(E, ic = "chen_li", dispersion = 1, max_rank = 4L)$k > 0L
    )
  })
  for (crit in rownames(res)) {
    fp_rows[[length(fp_rows) + 1L]] <- data.frame(
      shape = sh, order = length(dims), criterion = crit,
      fp_rate = mean(res[crit, ]), nrep = nrep
    )
  }
}
fp_df <- do.call(rbind, fp_rows)
print(fp_df, digits = 3, row.names = FALSE)
write.csv(fp_df, file.path(res_dir, "null_fp.csv"), row.names = FALSE)
