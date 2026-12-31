# Single-tensor Poisson count thinning confirmation (no external replicate needed!)
set.seed(42)

# Spatio-temporal ecological count tensor: 14 sites x 10 seasons x 12 species
dims <- c(14L, 10L, 12L)
site1 <- scale(seq_len(dims[1]))[, 1]
seas1 <- sin(seq(0, 2 * pi, length.out = dims[2]))
spec1 <- c(rep(1.0, 6L), rep(-0.8, 6L))

site2 <- rep(c(-1, 1), length.out = dims[1])
seas2 <- cos(seq(0, pi, length.out = dims[2]))
spec2 <- rep(c(0.9, -0.9), length.out = dims[3])

eta_eco <- 2.0 +
  0.55 * outer(outer(site1, seas1), spec1) +
  0.45 * outer(outer(site2, seas2), spec2)
Y_eco <- array(rpois(prod(dims), exp(eta_eco)), dims)

# Sporadic missing survey cells are supported natively
Y_eco[sample.int(length(Y_eco), 50L)] <- NA

# 1. Binomial 50/50 count thinning splits Y into strictly independent Y_tr and Y_val
res <- confirm_thinning(Y_eco, train_frac = 0.5, family = poisson("log"),
                        control = "FWER", alpha = 0.05, seed = 7L,
                        ic = "prediction", max_rank = 4L, ncores = 1L)
cat("Discovered rank on thinned training half:", res$fit$k, "\n")
cat("Confirmed terms on independent complement:", res$confirmed_terms, "\n")
print(res$validation[, c("component", "gain", "log_e", "p_value", "confirmed")],
      digits = 3, row.names = FALSE)

# 2. Pure homogeneous Poisson noise control check (zero false confirmations)
Y_null <- array(rpois(prod(dims), lambda = 6), dims)
res_null <- confirm_thinning(Y_null, train_frac = 0.5, control = "FWER",
                             alpha = 0.05, seed = 9L, max_rank = 2L, ncores = 1L)
cat("False confirmations on homogeneous Poisson noise:",
    length(res_null$confirmed_terms), "\n")
