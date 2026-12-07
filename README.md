# GeoMedDE

**GeoMedDE** is an R package that tests, for every gene, whether its
expression differs between two groups of single-cell RNA sequencing (scRNA-seq)
cells by comparing the **geometric median** of the two groups
instead of the mean.

A small number of atypical cells — doublets, cells with ambient RNA, cycling,
stressed or dying cells — are present in every droplet-based experiment and
behave, gene by gene, exactly like outliers. Means and dispersion estimates are
nearly linear in the data, so such cells displace them together and the
calibration of mean-based and parametric tests breaks down. The geometric median
is computed from the joint *p*-dimensional profile of each cell and has a
**bounded influence function**, so a cell that is extreme for one gene enters
the estimate only through the direction of its profile.

## How the test works

For each gene *g*, the statistic

$$T_g=\sqrt{n_1n_2/(n_1+n_2)}\;|\hat\mu^X_g-\hat\mu^Y_g|/\widehat{se}_g$$

compares the two geometric medians, standardised by a dispersion estimate derived
from the asymptotic covariance of the geometric median. The null distribution is
approximated by a **wild bootstrap** (Rademacher sign-flipping of the centred
data) in which both the medians and the dispersion are re-estimated in every
replicate; the *p*-value uses the Monte Carlo correction
$(1+\#\{b:T_g^{*(b)}\ge T_g\})/(B+1)$, and the values are adjusted with the
Benjamini–Hochberg procedure. No distributional assumption beyond symmetry is
required.

## Installation

```r
library("devtools")
devtools::install_github("FocusPaka/GeoMedDE")
```

The only dependency beyond base R is
[Gmedian](https://CRAN.R-project.org/package=Gmedian) (Weiszfeld iterations
for the geometric median).

## Quick start

```r
library(GeoMedDE)

## counts: genes x cells matrix; group: factor with two levels
fit <- GeoMedDE(counts, group, n_boot = 2000, seed = 1)

head(fit$pvalue)     # bootstrap p-value per gene
head(fit$padj)       # Benjamini-Hochberg adjusted p-value
sum(fit$rejected)    # genes with padj < 0.05
```

`GeoMedDE()` performs library-size normalisation (CPM scaling) and the
log(1+x) transform by default; pass `normalize = "median-ratio"` for
DESeq2-style median-of-ratios size factors, `normalize = "none"` to skip
normalisation, and `log = FALSE` to skip the transform. If your matrices are
already pre-processed, call the low-level entry point directly:

```r
fit <- GeoMedDETest(X1, X2, n_boot = 2000, seed = 1)  # cells x genes, log-scale
```

## Reference

Zhu J., Wu Z., Cheng G., Zhou Y. *A geometric median test for
differential expression in single-cell RNA sequencing data with outlier
cells.*

## License

GPL (>= 3)
