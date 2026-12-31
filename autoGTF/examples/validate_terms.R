# Split-replicate universal inference for CP components via validate_terms()
set.seed(23)

# Two independent replicate cohorts: 12 donors x 10 cell types x 8 gene modules
dims <- c(12L, 10L, 8L)
U1 <- qr.Q(qr(matrix(rnorm(dims[1] * 2L), dims[1], 2L)))
U2 <- qr.Q(qr(matrix(rnorm(dims[2] * 2L), dims[2], 2L)))
U3 <- qr.Q(qr(matrix(rnorm(dims[3] * 2L), dims[3], 2L)))
signal <- 16 * outer(outer(U1[, 1L], U2[, 1L]), U3[, 1L]) +
          12 * outer(outer(U1[, 2L], U2[, 2L]), U3[, 2L])

Y_train <- signal + array(rnorm(prod(dims), sd = 1), dims)
Y_val   <- signal + array(rnorm(prod(dims), sd = 1), dims)

# Train strictly on cohort 1 (estimating dispersion automatically)
fit <- gtf(Y_train, ic = "prediction", max_rank = 4L, ncores = 1L)

# 1. Default composite scale null ("auto") under FWER (Bonferroni) & FDR (e-BH)
val_fwer <- validate_terms(fit, Y_val, control = "FWER", alpha = 0.05)
val_fdr  <- validate_terms(fit, Y_val, control = "FDR",  alpha = 0.05)
print(val_fwer[, c("component", "gain", "log_e", "p_value", "method", "confirmed")],
      digits = 3, row.names = FALSE)

# 2. Composite subspace null: allows all remaining directions to re-weight freely
val_sub <- validate_terms(fit, Y_val, null = "subspace", control = "FWER")
print(val_sub[, c("component", "log_e", "adjusted", "method", "confirmed")],
      digits = 3, row.names = FALSE)

# 3. Missing validation cells (NA) + preassigned priority weights
Y_val_na <- Y_val
Y_val_na[sample.int(length(Y_val_na), 40L)] <- NA
w_prior <- seq(fit$k, 1L)
w_prior <- w_prior / sum(w_prior)
val_wt <- validate_terms(fit, Y_val_na, weights = w_prior, control = "FWER")
cat("Confirmed under missingness & priority weights:", sum(val_wt$confirmed),
    "of", fit$k, "\n")

# 4. Poisson count replicate tensor (subspace count-profile composite null)
eta_p <- 1.6 + 0.45 * signal
P_tr  <- array(rpois(prod(dims), exp(eta_p)), dims)
P_val <- array(rpois(prod(dims), exp(eta_p)), dims)
fit_p <- gtf(P_tr, family = poisson("log"), max_rank = 3L, ncores = 1L)
print(validate_terms(fit_p, P_val, null = "subspace", control = "FWER")[,
      c("component", "log_e", "method", "confirmed")],
      digits = 3, row.names = FALSE)
