# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Double Principal Coordinate Analysis
#'
#' Ordinates samples and taxa in one space, using the phylogeny (or any
#' Euclidean dissimilarity) among the taxa: DPCoA (Pavoine, Dufour & Chessel
#' 2004). The taxa are placed by a principal coordinate analysis of their
#' dissimilarities, each sample sits at the abundance-weighted centre of its
#' taxa, and the axes are the samples' principal axes. Distances between
#' samples are those of Rao's quadratic entropy, a phylogenetic diversity.
#' This is ade4's `dpcoa()` and phyloseq's `ordinate(method = "DPCoA")`.
#'
#' @inheritParams documentation
#' @inheritParams split_ordination
#'
#' @param counts   A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} taxa, see `margin`), or any of the other objects
#'        listed in "Input Types". Values need not be integers. Every sample
#'        must have a positive total. The taxa must have names, to match
#'        them to the tips of `tree` or the labels of `taxa_dm`.
#'
#' @param tree   A `phylo` object with branch lengths, whose tips include
#'        every taxon of `counts` (see [read_tree()]). Tips that aren't taxa
#'        of `counts` are dropped. Can be omitted if a tree is embedded with
#'        the `counts` object or as `attr(counts, 'tree')`. The taxa
#'        dissimilarities are the square roots of the distances along the
#'        tree (patristic distances), which are always Euclidean.
#'
#' @param taxa_dm   Instead of `tree`: the dissimilarities among the taxa, as
#'        a `dist` object or symmetric matrix, used as given. They must be
#'        Euclidean (for instance, the square roots of patristic distances,
#'        or Euclidean distances between trait values). Labels are matched to
#'        the taxa of `counts`, and taxa not in `counts` are dropped; without
#'        labels, rows are taken in the order of `counts`' taxa. An embedded
#'        tree is ignored when `taxa_dm` is given.
#'
#' @param n_axes   The number of axes to return. Default: `3`
#'
#' @return A numeric matrix with one row per sample and one column per axis,
#'   named `"DPCoA1"`, `"DPCoA2"`, etc., a mieco result of kind `ord` (see
#'   "Ordination result" below), with attributes:
#'
#'   * `method`: `"dpcoa"`.
#'   * `eig`: The eigenvalues: each axis's weighted variance of the samples,
#'     as ade4's `eig`.
#'   * `prop`: Each axis's share of the total inertia, `trace`.
#'   * `taxa`: The taxa coordinates on the same axes (taxa \eqn{\times} axes,
#'     ade4's `dls`), named by taxon. A taxon absent from every sample
#'     doesn't shape the axes (its weight is 0), but is placed on them too.
#'   * `rao`: Each sample's Rao quadratic entropy (ade4's `RaoDiv`), named
#'     by sample.
#'   * `trace`: The total inertia: the weighted sum of the samples' squared
#'     distances from their centre. It is the among-sample part of Rao's
#'     apportionment of diversity: the Rao entropy of all samples pooled,
#'     less the weighted mean of `rao`.
#'
#' @details
#'
#' **Method**
#'
#' With \eqn{n_i} the total of sample \eqn{i}, the samples have weights
#' \eqn{w_i = n_i / \sum n} and relative abundances \eqn{p_{ik}}, and the
#' taxa have weights \eqn{\bar{p}_k = \sum_i w_i p_{ik}}, their shares of
#' the grand total. With \eqn{\delta_{kl}} the dissimilarity between taxa
#' \eqn{k} and \eqn{l}:
#'
#' 1. The taxa are placed at points \eqn{x_k} with
#'    \eqn{|x_k - x_l| = \delta_{kl}}, centred on their \eqn{\bar{p}}-weighted
#'    mean: a PCoA of \eqn{\delta} weighted by \eqn{\bar{p}}, with every
#'    axis kept.
#' 2. Sample \eqn{i} is placed at \eqn{y_i = \sum_k p_{ik} x_k}.
#' 3. The axes are the principal axes of the \eqn{y_i}, weighted by
#'    \eqn{w}: the eigenvectors of \eqn{\sum_i w_i y_i y_i'}, whose
#'    eigenvalues are `eig`. The samples' coordinates are their
#'    \eqn{y_i}, and the taxa's their \eqn{x_k}, projected on the axes.
#'
#' Rao's quadratic entropy of sample \eqn{i} is
#' \eqn{\frac{1}{2} \sum_{k,l} p_{ik} p_{il} \delta_{kl}^2}, and the
#' squared distance between samples \eqn{i} and \eqn{j} (over all axes) is
#' \eqn{\sum_{k,l} p_{ik} p_{jl} \delta_{kl}^2 - \mathrm{rao}_i -
#' \mathrm{rao}_j}.
#'
#' With a tree, \eqn{\delta_{kl}^2} is the length of the path between tips
#' \eqn{k} and \eqn{l}. So Rao's entropy is half the expected path length
#' between two reads drawn at random from the sample, and is computed over
#' the branches: for a branch of length \eqn{L} with a share \eqn{a} of
#' the sample below it, \eqn{L a (1 - a)}, summed over the branches.
#' Polytomies, the root's position and nodes with one child don't change
#' path lengths, so the tree may be unrooted or not binary.
#'
#' `dpcoa()` can also be run as `count_ord(counts, 'dpcoa', tree = tree)`.
#'
#'
#' **Speed and memory**
#'
#' No taxa \eqn{\times} taxa matrix is formed, and with a tree, nor are the
#' taxa's points: block Lanczos finds the top `n_axes` eigenpairs of the
#' samples' (weighted) inner products from products computed from the
#' sparse table. With a tree, each product takes time proportional to the
#' table's non-zero values plus the tree's size, from sums up and down the
#' tree. With `taxa_dm`, each product passes over the packed distances, and
#' they are first checked to be Euclidean in the same way (their smallest
#' PCoA eigenvalue may not fall below \eqn{-\sqrt{\epsilon}} times their
#' trace). Results are identical from run to run and for any number of
#' `cpus`.
#'
#'
#' **Differences from ade4**
#'
#' The sample and taxa coordinates, eigenvalues and Rao entropies agree with
#' ade4 1.7-24's `dpcoa(df, dis)` (with `dis` the square roots of the
#' patristic distances, for a tree) to about \eqn{10^{-12}}, up to each
#' axis's sign. Differences:
#'
#' * ade4 stops with an error when a taxon is absent from every sample;
#'   `dpcoa()` keeps it, with weight 0 (the results for the other taxa are
#'   ade4's without it), and gives its coordinates too.
#' * Axes with eigenvalues at rounding-error level, below
#'   `sqrt(.Machine$double.eps)` times the first, are dropped with a warning.
#'   `n_axes` is reduced to at most one less than the number of samples, or
#'   of taxa.
#' * ade4's taxa scores on its taxa PCoA axes (`c1`), its dissimilarities
#'   between samples (`RaoDis`) and its diversity table (`RaoDecodiv`) are
#'   not returned; `trace` is the table's between-samples diversity, and
#'   the within-samples diversity is `weighted.mean(rao, w)`.
#' * phyloseq's DPCoA applies a Cailliez correction to the distances when
#'   `ade4::is.euclid()` finds them non-Euclidean. The square roots of
#'   patristic distances are always Euclidean, so that only happens through
#'   rounding error; `dpcoa()` never corrects them.
#'
#'
#' **Same names in other packages**
#'
#' `ade4::dpcoa()` shares its name with `dpcoa()`; whichever package was
#' attached last masks the other's. Write `mieco::dpcoa()`, or use
#' [count_ord()], to be sure.
#'
#' @references
#' `r mieco_refs('pavoine2004', 'rao1982', 'purdom2011')`
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @inheritSection mieco_split Splitting an ordination
#'
#' @seealso [count_ord()]; [pcoa()] of a UniFrac distance
#'   ([weighted_unifrac()]) for another phylogeny-aware ordination;
#'   [rpca_phylo()]; [read_tree()].
#'
#' @export
#' @examples
#'     ord <- dpcoa(ex_counts, ex_tree, n_axes = 2)
#'     ord
#'     plot(ord)
#'     str(ord)
#'
#'     # Taxa on the same axes, and each sample's Rao entropy.
#'     attr(ord, 'taxa')
#'     attr(ord, 'rao')
#'
#'     # A Euclidean dissimilarity among the taxa instead of a tree:
#'     # distances between (made-up) trait values.
#'     traits <- data.frame(
#'       row.names = colnames(ex_counts),
#'       gram_pos  = c(1, 0, 1, 0, 1, 1),
#'       aerobic   = c(0, 0, 1, 1, 0, 1),
#'       size      = c(0.8, 1.5, 0.7, 1.2, 0.9, 1.0) )
#'     ord <- dpcoa(ex_counts, taxa_dm = dist(traits), n_axes = 2)
#'
dpcoa <- function (
    counts,
    tree    = NULL,
    taxa_dm = NULL,
    margin  = 1L,
    n_axes  = 3L,
    data    = NULL,
    split   = NULL,
    cpus    = n_cpus() ) {
  native_fn('dpcoa')
}
