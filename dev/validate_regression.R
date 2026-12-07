# Regression check: package output must match the benchmark implementation
# (methods_spatmed_fixed.R :: f.Medt_boot_fixed) bit for bit under the same seed.
# Run from anywhere: Rscript dev/validate_regression.R

suppressPackageStartupMessages(library(GeoMedDE))
suppressPackageStartupMessages(library(Gmedian))  # f.Medt_boot_fixed calls Weiszfeld unqualified

prod_file <- "E:/1spatial_median/codes/real_data_analysis/exp1_TPR_FPR/methods_spatmed_fixed.R"
source(prod_file)

set.seed(20261121)
p <- 80; n1 <- 15; n2 <- 12
X1 <- matrix(rnorm(n1 * p), nrow = n1)
X2 <- matrix(rnorm(n2 * p), nrow = n2)
X2[, 1:10] <- X2[, 1:10] + 1.2
nb <- 300L
seed <- 42L

# ---- package path (cells x genes) ----
f_pkg <- GeoMedDETest(X1, X2, n_boot = nb, seed = seed)

# ---- benchmark path (genes x cells, normalize=none, log_trans=FALSE) ----
DATA <- cbind(t(X1), t(X2))                # p x (n1+n2)
group <- factor(rep(c("A", "B"), c(n1, n2)))
set.seed(seed)
f_prod <- f.Medt_boot_fixed(DATA, group, n_boot = nb,
                            normalize = "none", log_trans = FALSE)

d_p <- max(abs(f_pkg$pvalue - f_prod$pvalue))
d_a <- max(abs(f_pkg$padj  - f_prod$padj))
cat(sprintf("max |pvalue diff| = %.3e\n", d_p))
cat(sprintf("max |padj   diff| = %.3e\n", d_a))
cat(sprintf("identical pvalue = %s ; identical padj = %s\n",
            identical(f_pkg$pvalue, f_prod$pvalue),
            identical(f_pkg$padj,  f_prod$padj)))

# ---- normalisation equivalence: package "library-size" == benchmark "cpm" ----
set.seed(7)
cnt <- matrix(rnbinom(2000, mu = 8, size = 2), nrow = 100)
np <- normalizeCounts(cnt, "library-size", log = TRUE)
bp <- f.Medt_boot_fixed  # no-op; normalise inline to compare
Dcpm <- t(t(cnt) / colSums(cnt)) * 1e6
Dcpm <- log1p(Dcpm)
d_n <- max(abs(np - Dcpm))
cat(sprintf("max |library-size vs cpm diff| = %.3e\n", d_n))

if (d_p > 1e-12 || d_a > 1e-12 || d_n > 1e-12) {
  stop("REGRESSION FAILED: package output differs from benchmark")
}
cat("REGRESSION OK\n")
