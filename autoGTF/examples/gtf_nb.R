# Overdispersed Negative Binomial (NB2) tensor factorisation with gtf_nb():
# Multi-donor scRNA-seq pseudobulk tensor (donors x cell types x genes)
set.seed(104)

n_donor <- 10L; n_cell <- 6L; n_gene <- 20L
dims <- c(n_donor, n_cell, n_gene)

# Programme 1: pan-lineage interferon response across all cell types
u_donor1 <- seq(-1.3, 1.3, length.out = n_donor)
u_cell1  <- c(1.0, 0.9, 1.1, 0.8, 1.0, 0.9)
u_gene1  <- c(rep(1.1, 7L), rep(0.0, 13L))

# Programme 2: myeloid/monocyte-specific chemokine module
u_donor2 <- c(-1.1, 0.9, -0.8, 1.2, -0.6, 0.7, -1.0, 1.1, -0.5, 1.1)
u_cell2  <- c(1.4, 1.2, -0.2, -0.3, -0.2, -0.3)
u_gene2  <- c(rep(0.0, 7L), rep(1.2, 6L), rep(0.0, 7L))

gene_base <- rnorm(n_gene, mean = 2.0, sd = 0.5)
eta_true <- array(rep(gene_base, each = n_donor * n_cell), dims) +
  0.55 * outer(outer(u_donor1, u_cell1), u_gene1) +
  0.50 * outer(outer(u_donor2, u_cell2), u_gene2)

theta_true <- 3.5
Y_sc <- array(rnbinom(prod(dims), mu = exp(eta_true), size = theta_true), dims)

# 1. Automatic pilot NB2 size estimation (theta = NULL) + gene main effects
fit_auto <- gtf(Y_sc, family = gtf_nb(), main_effects = 3L,
                ic = "prediction", max_rank = 4L, ncores = 1L)
cat(sprintf("Auto NB2: k = %d | estimated theta = %.2f (true %.2f) | eta r = %.3f\n",
            fit_auto$k, fit_auto$theta, theta_true,
            cor(as.numeric(fit_auto$eta), as.numeric(eta_true))))

# 2. Known NB2 dispersion size supplied explicitly
fit_fixed <- gtf(Y_sc, family = gtf_nb(theta = theta_true), main_effects = 3L,
                 ic = "prediction", max_rank = 4L, ncores = 1L)
cat(sprintf("Fixed NB2: k = %d | eta r = %.3f\n",
            fit_fixed$k, cor(as.numeric(fit_fixed$eta), as.numeric(eta_true))))

# 3. Nonnegative additive NB2-NTF on the identity link (ecological abundance guilds)
g_dims <- c(10L, 8L, 12L)
A1 <- outer(outer(runif(10, 0.5, 2.5), runif(8, 0.5, 2.0)), c(rep(2.5, 6), rep(0.1, 6)))
A2 <- outer(outer(runif(10, 0.5, 2.5), runif(8, 0.5, 2.0)), c(rep(0.1, 6), rep(2.5, 6)))
mu_ntf <- 1.0 + 3.5 * A1 + 3.5 * A2
Y_ntf <- array(rnbinom(prod(g_dims), mu = mu_ntf, size = 4), g_dims)

fit_ntf <- gtf(Y_ntf, family = gtf_nb(theta = 4, link = "identity"),
               nonnegative = TRUE, intercept = FALSE, offset = 1.0,
               max_rank = 4L, ncores = 1L)
cat(sprintf("Identity-link NB2 NTF: k = %d | mean R^2 = %.3f\n",
            fit_ntf$k, cor(as.numeric(fit_ntf$mu), as.numeric(mu_ntf))^2))
