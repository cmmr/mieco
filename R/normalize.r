# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Normalize a Count Table
#'
#' Applies one of the transformations that [beta_div()], [pca()], and
#' [envfit()] offer through their `norm` argument, and returns the result.
#' The values are exactly those that these functions compute internally.
#'
#' @inheritParams documentation
#'
#' @param norm  The transformation:
#'
#'   * `'percent'`: Relative abundance: each sample's counts divided by
#'     their sum (so they sum to 1).
#'   * `'chord'`: Each sample's counts divided by their Euclidean norm
#'     (so their squares sum to 1).
#'   * `'hellinger'`: The square root of each count divided by the sample's
#'     sum (the Hellinger transformation). Euclidean distances between the
#'     results are Hellinger distances.
#'   * `'binary'`: Presence/absence: 1 for each non-zero count.
#'   * `'clr'`: Centered log ratio: \eqn{\log(x + pseudocount)} minus the
#'     sample's mean of those logs, over every feature. Zeros get a value
#'     too, so the result is dense. See **Pseudocount** below.
#'   * `'rclr'`: Robust centered log ratio: \eqn{\log(x)} minus the mean
#'     log of the sample's non-zero counts, for non-zero counts only; zeros
#'     stay 0.
#'   * `'log'`: Log relative abundance (log-TSS): \eqn{\log} of each
#'     sample's proportions after adding `pseudocount` to every value,
#'     \eqn{\log((x + pseudocount) / \sum (x + pseudocount))}. It is the
#'     clr shifted by one constant per sample. Zeros get a value too, so the
#'     result is dense. See **Pseudocount** below.
#'   * `'chisq'`: The chi-square transformation (Legendre & Gallagher
#'     2001; vegan's `decostand(x, "chi.square")`):
#'     \eqn{\sqrt{T} x_{ij} / (r_i \sqrt{c_j})}, with \eqn{r_i} the sample's
#'     total, \eqn{c_j} the feature's total over all samples, and \eqn{T}
#'     the grand total. Euclidean distances between the results are
#'     chi-square distances ([chisq_distance()]). It depends on the whole
#'     table: the same sample gets other values in another table. Features
#'     that are absent from every sample, and samples that are empty, stay
#'     zero (vegan gives `NaN` for them).
#'   * `'css'`: Cumulative-sum scaling (Paulson et al. 2013;
#'     \pkg{metagenomeSeq}'s `MRcounts(norm = TRUE)`): each sample's counts
#'     divided by its sum up to a data-chosen percentile, over 1000.
#'   * `'tmm'`: The trimmed mean of M-values (Robinson & Oshlack 2010):
#'     counts per million of each sample's TMM-normalized library size, as
#'     \pkg{edgeR}'s `cpm()`.
#'   * `'rle'`: Relative log expression (Anders & Huber 2010; \pkg{DESeq2}'s
#'     median-of-ratios size factors, `counts(dds, normalized = TRUE)`).
#'     Not run-length encoding (that is `base::rle()`).
#'   * `'rle_poscounts'`: RLE with \pkg{DESeq2}'s `type = "poscounts"`
#'     geometric means, for tables where every feature has a zero.
#'   * `'gmpr'`: The geometric mean of pairwise ratios (Chen et al. 2018;
#'     \pkg{GUniFrac}'s `GMPR()`).
#'   * `'none'`: No transformation.
#'
#'   The last five divide each sample by a size factor that depends on every
#'   sample in the table; [size_factors()] returns them, and describes the
#'   methods and when a factor is undefined.
#'
#' @return The normalized table, with the same orientation (samples in rows
#'   or columns, as given by `margin`) and dimnames as `counts`, and in the
#'   same form where zeros stay zero:
#'
#'   * A base `matrix` gives a numeric `matrix`.
#'   * A \pkg{Matrix} `dgCMatrix`, `dgTMatrix`, or `dgeMatrix` gives the
#'     same class, and a \pkg{slam} `simple_triplet_matrix` gives a
#'     `simple_triplet_matrix`. Zeros are not stored.
#'   * A `phyloseq`, `rbiom`, `SummarizedExperiment` or `moxi` object gives its
#'     normalized count matrix (not the object), with the samples in rows,
#'     however the object stores them.
#'
#'   `norm = 'clr'` (and `'log'`) always gives a dense base `matrix`, since every zero
#'   becomes a (usually negative) value, which can take far more memory than
#'   a sparse input. [beta_div()], [pca()], and [envfit()] accept `norm =
#'   'clr'` themselves and never make that dense copy, so prefer them where
#'   you can. `normalize()` warns when the result would have more than
#'   \eqn{10^8} values (800 MB).
#'
#'   The result records `norm` in `attr(x, ".mieco")$norm` (nothing for
#'   `'none'`), after what `counts` recorded, and mieco refuses to transform
#'   it again in a way that would distort it: see [mieco_norm]. A base
#'   `matrix` result has the class `c("mieco", "matrix", "array")`, and
#'   prints as a plain matrix.
#'
#' @inheritSection pseudocount_section Pseudocount
#' @inheritSection ml_section Machine learning
#'
#' @details
#' **Size factors.** With `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`
#' and `'gmpr'`, a sample's values depend on the other samples in `counts`,
#' so adding or removing samples changes them, as with `'chisq'`. Zeros
#' stay zero, so sparse tables stay sparse. `normalize(counts, norm)` is
#' `identical()` to dividing each sample by `size_factors(counts, norm)`.
#'
#' Samples whose counts are already proportions (summing to 1, within
#' \eqn{10^{-6}}) are left as they are by `norm = 'percent'`, as in the
#' functions with a `norm` argument. Stored zeros in sparse input are
#' dropped, and repeated entries of a `dgTMatrix` are summed.
#'
#' **Masking**: \pkg{BiocGenerics}, which is attached along with
#' \pkg{phyloseq} or \pkg{SummarizedExperiment}, also has a `normalize()`.
#' Whichever package was attached last masks the other's, so call
#' `mieco::normalize()` to be sure of getting this one.
#'
#' @references
#' `r mieco_refs('paulson2013', 'robinson2010b', 'anders2010', 'chen2018', 'yerke2024')`
#'
#' @seealso [size_factors()], [beta_div()], [pca()], [envfit()], [rarefy()],
#'   [qmp_scale()], [mieco_norm]
#'
#' @export
#' @examples
#'     # Relative abundances
#'     normalize(ex_counts, 'percent')[, 1:4]
#'
#'     # Centered log ratios, with a pseudocount of 1 for the zeros
#'     clr <- normalize(ex_counts, 'clr', pseudocount = 1)
#'     rowSums(clr)  # 0 for every sample
#'
#'     # The same values as pca()'s own normalization
#'     a <- pca(ex_counts, norm = 'clr', pseudocount = 1, n_axes = 2)
#'     b <- pca(clr, n_axes = 2)
#'     all.equal(as.matrix(a), as.matrix(b))
#'
#'     # The table records what was done to it (see ?mieco_norm).
#'     attr(clr, '.mieco')$norm
#'
normalize <- function (
    counts, norm, margin = 1L, pseudocount = 'auto', cpus = n_cpus() ) {
  native_fn('normalize')
}
