# Benchmark 3: Multi-family Exponential-Family GCP & Bregman NTF (12 families,
# null + signal) and Missing-Data Tensor Completion (0% to 60% NA).
library(bestrankGTF)
set.seed(3003)
res_dir <- "C:/Users/bherr/Documents/Github/bestrankGTF/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

make_cp_gen <- function(dims, k, d, nn = FALSE, sparsity = 0.45) {
  M <- length(dims)
  factors <- lapply(seq_len(M), function(m) {
    if (nn) {
      U <- matrix(0, dims[m], k)
      s <- max(3L, round(dims[m] * sparsity))
      for (q in seq_len(k)) {
        idx <- if (m < M) sample.int(dims[m], s) else seq_len(dims[m])
        U[idx, q] <- runif(length(idx), 0.4, 1.4)
      }
    } else {
      U <- matrix(rnorm(dims[m] * k), dims[m], k)
    }
    sweep(U, 2L, sqrt(colSums(U^2)), "/")
  })
  eta <- bestrankGTF:::tensor_reconstruct(factors, d, as.integer(dims), 1L)
  list(eta = eta, factors = factors, d = d)
}

cat("=== Benchmark 3A: 12-Family Exponential-Family GCP & Bregman NTF (12 reps each) ===\n")
nrep <- 12L
dims3 <- c(18L, 20L, 22L)
dims4 <- c(10L, 10L, 10L, 10L)

run_fam <- function(label, family, nn = FALSE, dims = dims3, k_true = 3L, gen_fn, fit_args = list()) {
  null_ok <- 0L; sig_ok <- 0L; r2s <- numeric(nrep); times <- numeric(nrep)
  for (rep in seq_len(nrep)) {
    # Null check (first 6 reps)
    if (rep <= 6L) {
      g0 <- gen_fn(0L)
      f0 <- do.call(bestrankGTF, c(list(y = g0$Y, family = family, nonnegative = nn,
                                        ic = "prediction", max_rank = 6L), fit_args))
      if (f0$k == 0L) null_ok <- null_ok + 1L
    }
    # Signal check
    gs <- gen_fn(k_true)
    t0 <- proc.time()[3]
    fs <- do.call(bestrankGTF, c(list(y = gs$Y, family = family, nonnegative = nn,
                                      ic = "prediction", max_rank = 6L), fit_args))
    times[rep] <- proc.time()[3] - t0
    if (fs$k == k_true) sig_ok <- sig_ok + 1L
    pred_t <- if (isTRUE(gs$eval_on_eta)) fs$eta else fs$mu
    r2s[rep] <- 1 - sum((gs$truth - pred_t)^2) / sum((gs$truth - mean(gs$truth))^2)
  }
  data.frame(
    family_label = label,
    order = length(dims),
    nonnegative = nn,
    k_true = k_true,
    null_exact = null_ok / 6,
    sig_exact = sig_ok / nrep,
    mean_r2 = mean(r2s),
    mean_time_s = mean(times)
  )
}

fam_rows <- list(
  run_fam("Gaussian CP (M=3)", gaussian("identity"), FALSE, dims3, 3L, function(k) {
    S <- if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(36, 31, 27))$eta
    list(Y = S + array(rnorm(length(S)), dim = dims3), truth = S, eval_on_eta = FALSE)
  }),
  run_fam("Gaussian CP (M=4)", gaussian("identity"), FALSE, dims4, 3L, function(k) {
    S <- if (k == 0L) array(0, dim = dims4) else make_cp_gen(dims4, k, c(40, 35, 30))$eta
    list(Y = S + array(rnorm(length(S)), dim = dims4), truth = S, eval_on_eta = FALSE)
  }),
  run_fam("Centred Gaussian CP", gaussian("identity"), FALSE, dims3, 3L, function(k) {
    sh <- array(rep(rnorm(dims3[2]*dims3[3], sd = 3), each = dims3[1]), dim = dims3)
    S <- sh + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(36, 31, 27))$eta)
    list(Y = S + array(rnorm(length(S)), dim = dims3), truth = S, eval_on_eta = FALSE)
  }, list(center = 1L)),
  run_fam("Poisson-log GCP", poisson("log"), FALSE, dims3, 3L, function(k) {
    eta <- 1.3 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(42, 36, 32))$eta / 3)
    list(Y = array(rpois(length(eta), exp(eta)), dim = dims3), truth = eta, eval_on_eta = TRUE)
  }),
  run_fam("Poisson-log + Main Eff.", poisson("log"), FALSE, dims3, 2L, function(k) {
    b1 <- rnorm(dims3[1], sd = 0.4)
    eta <- 1.3 + array(rep(b1, times = dims3[2]*dims3[3]), dim = dims3) +
      (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(42, 36))$eta / 3)
    list(Y = array(rpois(length(eta), exp(eta)), dim = dims3), truth = eta, eval_on_eta = TRUE)
  }, list(main_effects = 1L)),
  run_fam("Binomial-logit GCP", binomial("logit"), FALSE, dims3, 3L, function(k) {
    eta <- 0.1 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(38, 33, 29))$eta / 2.5)
    p <- plogis(eta)
    list(Y = array(rbinom(length(p), 10L, p) / 10, dim = dims3), truth = p, eval_on_eta = FALSE)
  }, list(trials = 10L)),
  run_fam("Bernoulli-logit GCP", binomial("logit"), FALSE, c(22L, 22L, 22L), 2L, function(k) {
    d_b <- c(22L, 22L, 22L)
    eta <- if (k == 0L) array(0, dim = d_b) else make_cp_gen(d_b, k, c(95, 85))$eta / 2
    p <- plogis(eta)
    list(Y = array(rbinom(length(p), 1L, p), dim = d_b), truth = p, eval_on_eta = FALSE)
  }),
  run_fam("NB2-log GCP (auto theta)", gtf_nb(), FALSE, dims3, 3L, function(k) {
    eta <- 1.5 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(48, 42, 36))$eta / 3)
    list(Y = array(rnbinom(length(eta), mu = exp(eta), size = 10), dim = dims3), truth = eta, eval_on_eta = TRUE)
  }),
  run_fam("Gamma-log GCP", Gamma("log"), FALSE, dims3, 3L, function(k) {
    eta <- 1.0 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(26, 22, 19))$eta / 4)
    list(Y = array(rgamma(length(eta), shape = 25, scale = exp(eta) / 25), dim = dims3), truth = eta, eval_on_eta = TRUE)
  }),
  run_fam("Euclidean NTF", gaussian("identity"), TRUE, dims3, 3L, function(k) {
    S <- if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(55, 48, 42), nn = TRUE)$eta
    list(Y = S + array(rnorm(length(S)), dim = dims3), truth = S, eval_on_eta = FALSE)
  }),
  run_fam("Poisson-KL NTF", poisson("identity"), TRUE, dims3, 3L, function(k) {
    mu <- 0.5 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(360, 310, 270), nn = TRUE)$eta)
    list(Y = array(rpois(length(mu), mu), dim = dims3), truth = mu, eval_on_eta = FALSE)
  }, list(offset = 0.5)),
  run_fam("Gamma Itakura-Saito NTF", Gamma("identity"), TRUE, dims3, 3L, function(k) {
    mu <- 0.5 + (if (k == 0L) array(0, dim = dims3) else make_cp_gen(dims3, k, c(75, 65, 55), nn = TRUE)$eta)
    list(Y = array(rgamma(length(mu), shape = 25, scale = mu / 25), dim = dims3), truth = mu, eval_on_eta = FALSE)
  }, list(offset = 0.5, dispersion = 1 / 25))
)
fam_df <- do.call(rbind, fam_rows)
print(fam_df, digits = 3, row.names = FALSE)
write.csv(fam_df, file.path(res_dir, "edf_ntf_grid.csv"), row.names = FALSE)

cat("\n=== Benchmark 3B: Missing-Data Tensor Completion (0% to 60% NA, 12 reps each) ===\n")
miss_grid <- c(0.0, 0.2, 0.4, 0.6)
dims_c <- c(22L, 22L, 22L)
nrep_c <- 12L
comp_rows <- list()

for (mf in miss_grid) {
  for (rep in seq_len(nrep_c)) {
    mask <- if (mf > 0) sample.int(prod(dims_c), round(mf * prod(dims_c))) else integer(0)

    # 1. Gaussian CP
    sg <- make_cp_gen(dims_c, 3L, c(55, 48, 42))
    Yg <- sg$eta + array(rnorm(prod(dims_c)), dim = dims_c)
    Yg_na <- Yg; if (length(mask)) Yg_na[mask] <- NA
    fg <- bestrankGTF(Yg_na, ic = "prediction", max_rank = 6L)
    eval_idx <- if (length(mask)) mask else seq_along(Yg)
    comp_rows[[length(comp_rows) + 1L]] <- data.frame(
      model = "Gaussian CP", missing_frac = mf, rep = rep,
      k_hat = fg$k, exact = as.numeric(fg$k == 3L),
      r2_eval = 1 - sum((sg$eta[eval_idx] - fg$mu[eval_idx])^2) / sum((sg$eta[eval_idx] - mean(sg$eta[eval_idx]))^2)
    )

    # 2. Poisson-log GCP
    sp <- make_cp_gen(dims_c, 3L, c(62, 54, 48))
    eta_p <- 1.3 + sp$eta / 3
    Yp <- array(rpois(length(eta_p), exp(eta_p)), dim = dims_c)
    Yp_na <- Yp; if (length(mask)) Yp_na[mask] <- NA
    fp <- bestrankGTF(Yp_na, family = poisson("log"), ic = "prediction", max_rank = 6L)
    comp_rows[[length(comp_rows) + 1L]] <- data.frame(
      model = "Poisson-log GCP", missing_frac = mf, rep = rep,
      k_hat = fp$k, exact = as.numeric(fp$k == 3L),
      r2_eval = 1 - sum((eta_p[eval_idx] - fp$eta[eval_idx])^2) / sum((eta_p[eval_idx] - mean(eta_p[eval_idx]))^2)
    )

    # 3. Poisson-KL NTF
    sn <- make_cp_gen(dims_c, 3L, c(480, 420, 370), nn = TRUE)
    mu_n <- sn$eta + 0.5
    Yn <- array(rpois(length(mu_n), mu_n), dim = dims_c)
    Yn_na <- Yn; if (length(mask)) Yn_na[mask] <- NA
    fn <- bestrankGTF(Yn_na, family = poisson("identity"), nonnegative = TRUE,
                      offset = 0.5, ic = "prediction", max_rank = 6L)
    comp_rows[[length(comp_rows) + 1L]] <- data.frame(
      model = "Poisson-KL NTF", missing_frac = mf, rep = rep,
      k_hat = fn$k, exact = as.numeric(fn$k == 3L),
      r2_eval = 1 - sum((mu_n[eval_idx] - fn$mu[eval_idx])^2) / sum((mu_n[eval_idx] - mean(mu_n[eval_idx]))^2)
    )
  }
}
comp_df <- do.call(rbind, comp_rows)
agg_c <- aggregate(cbind(exact, k_hat, r2_eval) ~ model + missing_frac, comp_df, mean)
print(agg_c, digits = 3, row.names = FALSE)
write.csv(agg_c, file.path(res_dir, "completion.csv"), row.names = FALSE)
