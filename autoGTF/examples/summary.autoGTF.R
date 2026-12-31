# Summarising sparse multi-tissue gene co-clustering modules with summary()
set.seed(19)

# Multi-tissue transcriptomics tensor: 14 donors x 10 tissues x 20 genes
dims <- c(14L, 10L, 20L)

# Two localised tissue-specific gene modules (active only on subsets of modes 2 & 3)
d1 <- scale(rnorm(dims[1]))[, 1]
t1 <- c(1.2, 1.0, 0.9, rep(0, 7L))                      # 3 active tissues
g1 <- c(rep(1.1, 5L), rep(0, 15L))                      # 5 active genes

d2 <- scale(rnorm(dims[1]))[, 1]
t2 <- c(rep(0, 6L), 1.1, 1.0, 0.8, 0.9)                 # 4 active tissues
g2 <- c(rep(0, 10L), rep(1.0, 6L), rep(0, 4L))          # 6 active genes

signal <- 2.2 * outer(outer(d1, t1), g1) + 2.0 * outer(outer(d2, t2), g2)
Y_expr <- signal + array(rnorm(prod(dims), sd = 0.5), dims)

# Mode-wise l0 sparsity on tissues (mode 2) and genes (mode 3)
fit_sparse <- gtf(Y_expr, family = gaussian(),
                  sparse = c(FALSE, TRUE, TRUE),
                  ic = "prediction", max_rank = 4L, ncores = 1L)

# summary() reports dispersion method, OpenMP threads, active nonzeros per mode,
# squared Fisher strength, and adaptive Kraft-coded penalty per component
summary(fit_sparse)

# Visualise recovered sparse gene-module loadings across modes 2 and 3
if (fit_sparse$k > 0L) {
  op <- par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1))
  image(seq_len(dims[2]), seq_len(fit_sparse$k), abs(fit_sparse$factors[[2L]]),
        col = hcl.colors(12, "YlGnBu", rev = TRUE),
        xlab = "Tissue index", ylab = "Component",
        main = "Sparse Tissue Support")
  image(seq_len(dims[3]), seq_len(fit_sparse$k), abs(fit_sparse$factors[[3L]]),
        col = hcl.colors(12, "YlGnBu", rev = TRUE),
        xlab = "Gene index", ylab = "Component",
        main = "Sparse Gene Support")
  par(op)
}
