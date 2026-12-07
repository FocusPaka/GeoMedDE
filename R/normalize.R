# Normalisation helpers ----------------------------------------------------
# Ported from the benchmark implementation (mpr_size_factors /
# f.Medt_boot_fixed), kept numerically identical.

#' Median-of-ratios size factors with a library-size fallback
#'
#' DESeq2-style median-of-ratios size factors, with a fallback to effective
#' library sizes for the cells in which the median ratio is not usable (more
#' than half of the genes detected as zero). This is an internal helper; most
#' users should call [GeoMedDE()] instead.
#'
#' @param D gene \eqn{\times} cell count matrix (raw counts).
#' @param pseudo pseudo-count added when computing the geometric mean
#'   reference.
#'
#' @return Numeric vector of size factors, one per cell (column of `D`).
#' @keywords internal
mpr_size_factors <- function(D, pseudo = 0.5) {
  ref <- exp(rowMeans(log(D + pseudo)))          # pseudo reference: row geometric mean
  sf <- apply(D, 2, function(x) {
    r <- x / ref
    median(r[is.finite(r) & ref > 0], na.rm = TRUE)
  })
  bad <- !is.finite(sf) | sf <= 0
  if (any(bad)) {
    # TMM can return NaN as a whole on data with degenerate cells, so the most
    # reliable fallback is the raw library size (colSums is positive and finite).
    alt  <- colSums(D)
    base <- if (any(!bad)) exp(mean(log(sf[!bad]))) else exp(mean(log(alt)))
    alt  <- alt / exp(mean(log(alt))) * base      # align scale with median-of-ratios
    sf[bad] <- alt[bad]
    warning(sprintf(
      "median-ratio: %d/%d size factors were not positive (sparse cells); library sizes used instead",
      sum(bad), length(sf)
    ))
  }
  sf
}

#' Normalise a count matrix
#'
#' Scales a gene \eqn{\times} cell count matrix by per-cell size factors and,
#' optionally, applies the \eqn{\log(1+x)} transform.
#'
#' @param counts gene \eqn{\times} cell count matrix (or any matrix that can
#'   be coerced to numeric).
#' @param normalize character; one of `"library-size"` (divide by the cell's
#'   library size), `"median-ratio"` (DESeq2-style median-of-ratios factors,
#'   with a library-size fallback for sparse cells) or `"none"`.
#' @param log logical; if `TRUE` (default) apply the \eqn{\log(1+x)}
#'   transform after scaling.
#'
#' @return A numeric matrix of the same dimension as `counts`.
#' @export
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(2000, mu = 5, size = 2), nrow = 200)
#' norm <- normalizeCounts(counts, normalize = "library-size", log = TRUE)
normalizeCounts <- function(counts,
                            normalize = c("library-size", "median-ratio", "none"),
                            log = TRUE) {
  normalize <- match.arg(normalize)
  D <- as.matrix(counts)
  storage.mode(D) <- "numeric"
  if (normalize == "library-size") {
    lib <- colSums(D)
    if (any(!is.finite(lib)) || any(lib <= 0)) {
      stop("GeoMedDE: every column of 'counts' must have a positive, finite library size.")
    }
    D <- t(t(D) / lib) * 1e6
  } else if (normalize == "median-ratio") {
    sf <- mpr_size_factors(D)
    D <- t(t(D) / sf)
  } # "none": keep raw counts
  if (log) D <- log1p(D)
  if (any(!is.finite(D))) {
    warning(sprintf(
      "GeoMedDE: %d non-finite values after normalisation; set to 0",
      sum(!is.finite(D))
    ))
    D[!is.finite(D)] <- 0
  }
  D
}
