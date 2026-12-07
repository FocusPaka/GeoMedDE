# Core test ---------------------------------------------------------------
# Exact port of the benchmark implementation (f.Medt_boot_fixed, steps 1-4).
# The order of the arithmetic is kept identical so that, under the same seed,
# the package reproduces the published results bit for bit.

#' @importFrom Gmedian Weiszfeld
#' @keywords internal
geomed_stat_std <- function(X1, X2) {
  n1 <- nrow(X1); n2 <- nrow(X2); kp <- sqrt(n1 * n2 / (n1 + n2))
  m1 <- drop(Gmedian::Weiszfeld(X1)$median)
  m2 <- drop(Gmedian::Weiszfeld(X2)$median)
  d1 <- geomed_var_diag(X1 - rep(1, n1) %o% m1)
  d2 <- geomed_var_diag(X2 - rep(1, n2) %o% m2)
  se <- sqrt(pmax((n2 * d1 + n1 * d2) / (n1 + n2), 1e-12))
  kp * abs(m1 - m2) / se
}

#' @keywords internal
geomed_var_diag <- function(Xc) {
  nm <- pmax(sqrt(rowSums(Xc^2)), 1e-8)   # guard against division by zero
  w  <- 1 / nm
  cc <- mean(w)
  colSums((Xc * w)^2) / nrow(Xc) / cc^2
}

#' @keywords internal
geomed_core <- function(X1, X2, n_boot = 2000) {
  X1 <- as.matrix(X1); X2 <- as.matrix(X2)
  storage.mode(X1) <- "numeric"; storage.mode(X2) <- "numeric"
  if (ncol(X1) != ncol(X2)) stop("GeoMedDE: X1 and X2 must have the same number of genes (columns).")
  p <- ncol(X1)

  # 1. Observed statistic
  T_obs <- geomed_stat_std(X1, X2)

  # 2. Wild bootstrap (Rademacher sign-flipping of the centred data)
  m1 <- drop(Gmedian::Weiszfeld(X1)$median); m2 <- drop(Gmedian::Weiszfeld(X2)$median)
  N1 <- nrow(X1); N2 <- nrow(X2)
  X1c <- X1 - rep(1, N1) %o% m1
  X2c <- X2 - rep(1, N2) %o% m2

  boot <- sapply(seq_len(n_boot), function(b) {
    z1 <- sample(c(-1, 1), N1, replace = TRUE)
    z2 <- sample(c(-1, 1), N2, replace = TRUE)
    geomed_stat_std(X1c * z1, X2c * z2)
  })                                        # p x n_boot

  # 3. p-values with the Monte Carlo (+1) correction; drop non-finite replicates
  keep <- colSums(!is.finite(boot)) == 0
  if (any(!keep)) {
    warning(sprintf("GeoMedDE: dropped %d/%d non-finite bootstrap replicates",
                    sum(!keep), n_boot))
    boot <- boot[, keep, drop = FALSE]
  }
  B <- ncol(boot)
  cnt <- rowSums(boot >= T_obs)
  p_val <- (1 + cnt) / (B + 1)
  bad_obs <- !is.finite(T_obs)
  if (any(bad_obs)) p_val[bad_obs] <- 1

  p_adj <- p.adjust(p_val, method = "BH", n = p)

  list(statistic = T_obs, pvalue = p_val, padj = p_adj, n_boot_used = B)
}

#' Two-sample geometric median test on pre-processed matrices
#'
#' Tests, for every gene (column), whether the geometric median of the gene
#' differs between two groups of cells. Both matrices must already be on the
#' scale on which the test should run (e.g. library-size normalised and
#' \eqn{\log(1+x)}-transformed counts); use [GeoMedDE()] to include
#' normalisation.
#'
#' The test statistic of gene \eqn{g} is
#' \deqn{T_g=\sqrt{n_1n_2/(n_1+n_2)}\,|\hat\mu^{X}_g-\hat\mu^{Y}_g|/\hat{se}_g,}
#' where \eqn{\hat\mu} are the geometric medians and \eqn{\hat{se}_g} is derived
#' from the asymptotic covariance of the geometric median. Its null distribution
#' is approximated by \code{n_boot} wild bootstrap replicates: the centred data
#' are multiplied by independent Rademacher weights, and both the medians and
#' the dispersion are re-estimated in every replicate. The \eqn{p}-value uses
#' the Monte Carlo correction \eqn{(1+\#\{b:T_g^{*(b)}\ge T_g\})/(B+1)}, which
#' guarantees a strictly positive resolution, and the values are adjusted with
#' the Benjamini-Hochberg procedure.
#'
#' @param X1 numeric matrix (\eqn{n_1 \times p}): cells of group 1 in rows,
#'   genes in columns.
#' @param X2 numeric matrix (\eqn{n_2 \times p}): cells of group 2 in rows,
#'   genes in columns, same columns as `X1`.
#' @param n_boot integer; number of wild bootstrap replicates (default 2000).
#' @param seed integer or `NULL`; if not `NULL`, the random seed is set to this
#'   value before the bootstrap, so the results are reproducible.
#'
#' @return A list with components
#' \item{statistic}{the standardised test statistic \eqn{T_g} for each gene;}
#' \item{pvalue}{bootstrap \eqn{p}-value for each gene;}
#' \item{padj}{Benjamini-Hochberg adjusted \eqn{p}-value;}
#' \item{n_boot_used}{number of bootstrap replicates actually used after
#'   dropping non-finite replicates.}
#' @export
#'
#' @examples
#' set.seed(1)
#' p <- 100; n <- 20
#' X1 <- matrix(rnorm(n * p), nrow = n)              # null genes
#' X2 <- X1
#' X2[, 1:5] <- X2[, 1:5] + 1.5                      # shifted genes
#' fit <- GeoMedDETest(X1, X2, n_boot = 500, seed = 1)
#' head(fit$padj)
GeoMedDETest <- function(X1, X2, n_boot = 2000, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  geomed_core(X1, X2, n_boot = n_boot)
}

#' Differential expression testing with the geometric median
#'
#' Performs the geometric median two-sample test on a gene \eqn{\times} cell
#' count matrix from a single-cell RNA sequencing experiment. Counts are
#' normalised (library-size scaling by default, optionally median-of-ratios
#' size factors) and \eqn{\log(1+x)}-transformed before the test; see
#' [GeoMedDETest()] for the test itself.
#'
#' @param counts gene \eqn{\times} cell count matrix (rows = genes, columns =
#'   cells), or an object coercible to a numeric matrix.
#' @param group a factor (or vector coercible to factor) of length equal to
#'   `ncol(counts)`, with exactly two levels; cells of the first level form
#'   group 1 and cells of the second level group 2.
#' @param n_boot integer; number of wild bootstrap replicates (default 2000,
#'   the value used in the reference publication).
#' @param normalize character; `"library-size"` (default; divide each cell by
#'   its library size, i.e. CPM scaling), `"median-ratio"` (DESeq2-style
#'   median-of-ratios size factors with a library-size fallback for sparse
#'   cells) or `"none"`.
#' @param log logical; apply the \eqn{\log(1+x)} transform after scaling
#'   (default `TRUE`).
#' @param alpha numeric; significance level used only for the convenience
#'   vector `rejected` in the output (default 0.05).
#' @param seed integer or `NULL`; if not `NULL`, the random seed is set before
#'   the bootstrap so that the result is reproducible.
#'
#' @return A list with components
#' \item{pvalue}{bootstrap \eqn{p}-value for each gene;}
#' \item{padj}{Benjamini-Hochberg adjusted \eqn{p}-value;}
#' \item{statistic}{the standardised test statistic for each gene;}
#' \item{rejected}{logical vector, `padj < alpha`;}
#' \item{normalize, log}{the normalisation actually used;}
#' \item{group}{the two group levels, in the order used.}
#'
#' @export
#'
#' @references
#' Zhu J., Du Y., Zhang X., Zhou Y., Tian D. A geometric median test for
#' differential expression in single-cell RNA sequencing data with outlier
#' cells.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' p <- 200; n1 <- 20; n2 <- 20
#' counts <- matrix(rnbinom(p * (n1 + n2), mu = 10, size = 2), nrow = p)
#' counts[1:20, (n1 + 1):(n1 + n2)] <- counts[1:20, (n1 + 1):(n1 + n2)] * 4
#' group <- factor(rep(c("A", "B"), c(n1, n2)))
#' fit <- GeoMedDE(counts, group, n_boot = 500, seed = 1)
#' sum(fit$rejected)          # the shifted genes should be found
#' head(sort(fit$padj))       # shifted genes have small adjusted p-values
#' }
GeoMedDE <- function(counts, group,
                       n_boot = 2000,
                       normalize = c("library-size", "median-ratio", "none"),
                       log = TRUE,
                       alpha = 0.05,
                       seed = NULL) {
  normalize <- match.arg(normalize)
  group <- as.factor(group)
  if (nlevels(group) != 2L) {
    stop("GeoMedDE: 'group' must have exactly two levels.")
  }
  if (length(group) != ncol(counts)) {
    stop("GeoMedDE: length(group) must equal ncol(counts).")
  }
  D <- normalizeCounts(counts, normalize = normalize, log = log)

  X1 <- t(D[, group == levels(group)[1]])
  X2 <- t(D[, group == levels(group)[2]])
  if (!is.null(seed)) set.seed(seed)
  res <- geomed_core(X1, X2, n_boot = n_boot)

  out <- c(res, list(
    rejected = res$padj < alpha,
    normalize = normalize,
    log = log,
    group = levels(group)
  ))
  out
}
