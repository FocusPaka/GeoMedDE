# Generate a small, fixed test problem: null genes plus a block of shifted genes
make_sim <- function(p = 200, n1 = 20, n2 = 20, shift = 4, n_de = 20) {
  set.seed(20261121)
  counts <- matrix(rnbinom(p * (n1 + n2), mu = 10, size = 2), nrow = p)
  idx2 <- (n1 + 1):(n1 + n2)
  counts[1:n_de, idx2] <- counts[1:n_de, idx2] * shift
  group <- factor(rep(c("A", "B"), c(n1, n2)))
  rownames(counts) <- paste0("gene", seq_len(p))
  list(counts = counts, group = group, de = seq_len(n_de))
}

test_that("GeoMedDE(): shifted genes get the smallest adjusted p-values", {
  sim <- make_sim()
  fit <- GeoMedDE(sim$counts, sim$group, n_boot = 500, seed = 1)
  expect_false(anyNA(fit$padj))
  expect_true(all(fit$padj >= fit$pvalue))
  expect_true(all(fit$padj >= 1 / 501))
  expect_true(all(fit$padj <= 1))
  # the planted genes should be ranked well below the null genes; the exact
  # top-k overlap depends on the bootstrap resolution (1/(n_boot+1)), so test
  # the ranking by a robust location comparison instead of a fixed threshold
  expect_lt(median(fit$padj[sim$de]), median(fit$padj[-sim$de]))
  top <- head(order(fit$padj, fit$pvalue), 20)
  expect_true(mean(top %in% sim$de) >= 0.5)
})

test_that("GeoMedDE(): seed gives reproducible results", {
  sim <- make_sim()
  f1 <- GeoMedDE(sim$counts, sim$group, n_boot = 200, seed = 7)
  f2 <- GeoMedDE(sim$counts, sim$group, n_boot = 200, seed = 7)
  expect_identical(f1$pvalue, f2$pvalue)
  expect_identical(f1$padj, f2$padj)
})

test_that("GeoMedDETest(): null data give conservative, bounded p-values", {
  set.seed(11)
  p <- 100; n <- 20
  X1 <- matrix(rnorm(n * p), nrow = n)
  fit <- GeoMedDETest(X1, X1, n_boot = 300, seed = 1)
  expect_true(all(fit$pvalue >= 1 / 301))
  expect_true(mean(fit$pvalue <= 0.05) < 0.15)
})

test_that("GeoMedDE(): input validation works", {
  sim <- make_sim()
  expect_error(GeoMedDE(sim$counts, rep("A", ncol(sim$counts))),
               "exactly two levels")
  expect_error(GeoMedDE(sim$counts, sim$group[-1]),
               "length\\(group\\)")
})

test_that("normalizeCounts(): library-size scaling matches CPM", {
  set.seed(3)
  counts <- matrix(rnbinom(500, mu = 10, size = 2), nrow = 50)
  lib <- colSums(counts)
  expected <- log1p(t(t(counts) / lib) * 1e6)
  got <- normalizeCounts(counts, "library-size", log = TRUE)
  expect_equal(got, expected)
  got0 <- normalizeCounts(counts, "none", log = FALSE)
  expect_equal(got0, counts)
})
