# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Mean Pairwise and Mean Nearest Taxon Distance
#'
#' How closely related the taxa in each sample are, along a phylogeny (or
#' any dissimilarity among the taxa): the mean phylogenetic distance between
#' pairs of the sample's taxa (MPD), or from each taxon to its nearest
#' relative in the sample (MNTD) (Webb 2000; Webb et al. 2002). MPD responds
#' to structure deep in the tree, MNTD to structure near its tips. The
#' `weighted_*` forms weight each taxon by its abundance. To test them
#' against a null model (NRI and NTI), see [mpd_ses()].
#'
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} taxa, see `margin`), or any of the other objects
#'        listed in "Input Types". Values need not be integers: `mpd()` and
#'        `mntd()` use only presence, and the weighted forms only relative
#'        abundances. The taxa must have names, to match them to the tips of
#'        `tree` or the labels of `taxa_dm`.
#'
#' @param tree   A `phylo` object with branch lengths (none negative or
#'        missing), whose tips include every taxon of `counts` (see
#'        [read_tree()]). Tips that aren't taxa of `counts` are ignored.
#'        Can be omitted if a tree is embedded with the `counts` object or
#'        as `attr(counts, 'tree')`. Distances are path lengths along the
#'        tree (patristic distances), as from `ape::cophenetic.phylo()`.
#'        The tree may be unrooted, or have polytomies or nodes with one
#'        child: none of these change path lengths.
#'
#' @param taxa_dm   Instead of `tree`: the dissimilarities among the taxa,
#'        as a `dist` object or symmetric matrix (picante's `dis`, which may
#'        be functional-trait distances, for instance). Labels are matched to
#'        the taxa of `counts`; without labels, rows are taken in the order
#'        of `counts`' taxa. An embedded tree is ignored when `taxa_dm` is
#'        given.
#'
#' @return A numeric vector with one value per sample, named by sample.
#'   A sample with fewer than two taxa is `NA`.
#'
#' @details
#'
#' For a sample with taxa \eqn{i = 1 \ldots S}, abundances \eqn{x_i}
#' (total \eqn{W}), and distances \eqn{d_{ij}}:
#'
#' * **MPD:** \eqn{\sum_{i<j} d_{ij} / (S(S-1)/2)}, the mean over
#'   pairs of distinct taxa.
#' * **Weighted MPD:** \eqn{\sum_{i,j} x_i x_j d_{ij} / W^2}, the
#'   mean distance between two individuals drawn at random, with
#'   replacement, so that pairs within a taxon count too (at distance 0).
#'   This is picante's and phylocom's definition.
#' * **MNTD:** \eqn{\sum_i m_i / S}, with \eqn{m_i = \min_{j \ne i}
#'   d_{ij}}.
#' * **Weighted MNTD:** \eqn{\sum_i x_i m_i / W}.
#'
#' The weighted forms are unchanged by scaling a sample, so counts and
#' proportions give the same values. "Weighted" here means weighting by
#' abundance; it is not the weighting of [weighted_unifrac()].
#'
#' These are also alpha diversity metrics: `alpha_div(counts, 'mpd', tree =
#' tree)`, and likewise `'weighted_mpd'`, `'mntd'` and `'weighted_mntd'`.
#'
#'
#' **Rao's quadratic entropy**
#'
#' Weighted MPD is Rao's (1982) quadratic entropy,
#' \eqn{Q = \sum_{i,j} p_i p_j d_{ij}} (Botta-Dukát 2005 with trait
#' distances), so `alpha_div()` also finds it as `'raoq'`, `"Rao's
#' quadratic entropy"` or `'quadratic entropy'`, with a `tree` or a
#' `taxa_dm`. One difference: a sample with a single taxon is `NA` here
#' (picante's convention for MPD), where \eqn{Q} is 0.
#'
#' Other packages scale it differently:
#'
#' * picante's `raoD()` gives \eqn{Q/2} (its `Dkk`, from the tree's
#'   distances to the most recent common ancestor), for an ultrametric
#'   tree.
#' * ade4's `divc(df, dis)`, and FD's `RaoQ` (from `dbFD()`, which calls
#'   it), give \eqn{\sum_{i,j} p_i p_j d_{ij}^2 / 2}: they square the
#'   distances. So `divc(df, sqrt(d))` is \eqn{Q/2}, and `divc(df, d)` is
#'   `weighted_mpd(counts, taxa_dm = d^2) / 2`.
#'
#' With a tree, \eqn{Q} is tied to the phylogenetic Hill number of order 2:
#' \eqn{{}^2PD = \bar{T}^2 / (\bar{T} - Q/2)} (see [hill_phylo()]).
#'
#'
#' **Speed and memory**
#'
#' With a tree, no taxa \eqn{\times} taxa matrix is formed. Each sample's
#' taxa are sorted into the tree's preorder, and the tree's lowest common
#' ancestors of neighbours (found in constant time from a table built once)
#' give the part of the tree that spans them, with at most \eqn{2S - 1}
#' nodes; MPD and MNTD are one or two passes over it. Each sample takes
#' time proportional to \eqn{S \log S}, however large the tree. With
#' `taxa_dm`, each sample reads its \eqn{S^2} distances. Results are
#' identical for any number of `cpus`.
#'
#'
#' **Differences from picante**
#'
#' Values agree with picante 1.8.4's `mpd()` and `mntd()` (with `dis =
#' cophenetic(tree)` and `abundance.weighted` set to match) to about
#' \eqn{10^{-12}}. picante computes `cophenetic(tree)` first, a dense
#' matrix of every pair of tips (3.2 GB for 20,000 tips); `mpd()` reads the
#' tree directly. phylocom's `comstruct` gives MNTD 0, not NA, for a sample
#' with one taxon.
#'
#'
#' **Same names in other packages**
#'
#' `picante::mpd()` and `picante::mntd()` share these names (taking `samp`,
#' `dis` and `abundance.weighted`); whichever package was attached last
#' masks the other's. Write `mieco::mpd()` to be sure.
#' `PhyloMeasures::mpd.query()` computes the unweighted MPD.
#'
#' @references
#' `r mieco_refs('webb2000', 'webb2002', 'rao1982', 'bottadukat2005', 'kembel2010')`
#'
#' @inheritSection documentation Input Types
#'
#' @family Phylogenetic metrics
#' @seealso [mpd_ses()] for NRI and NTI; [faith()]; [alpha_div()];
#'   [read_tree()].
#'
#' @export
#' @examples
#'     mpd(ex_counts, ex_tree)
#'     weighted_mpd(ex_counts, ex_tree)
#'     mntd(ex_counts, ex_tree)
#'     weighted_mntd(ex_counts, ex_tree)
#'
#'     # The same through alpha_div().
#'     alpha_div(ex_counts, 'weighted_mntd', tree = ex_tree)
#'
#'     # Distances between (made-up) trait values instead of a tree.
#'     traits <- data.frame(
#'       row.names = colnames(ex_counts),
#'       gram_pos  = c(1, 0, 1, 0, 1, 1),
#'       size      = c(0.8, 1.5, 0.7, 1.2, 0.9, 1.0) )
#'     mpd(ex_counts, taxa_dm = dist(traits))
#'
mpd <- function (counts, tree = NULL, taxa_dm = NULL, margin = 1L, cpus = n_cpus()) {
  native_fn('mpd')
}

#' @rdname mpd
#' @export
weighted_mpd <- function (counts, tree = NULL, taxa_dm = NULL, margin = 1L, cpus = n_cpus()) {
  native_fn('weighted_mpd')
}

#' @rdname mpd
#' @export
mntd <- function (counts, tree = NULL, taxa_dm = NULL, margin = 1L, cpus = n_cpus()) {
  native_fn('mntd')
}

#' @rdname mpd
#' @export
weighted_mntd <- function (counts, tree = NULL, taxa_dm = NULL, margin = 1L, cpus = n_cpus()) {
  native_fn('weighted_mntd')
}



#' Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD)
#'
#' Tests whether the taxa in each sample are more closely related
#' (phylogenetic clustering) or more distantly related (overdispersion)
#' than in random communities: the standardized effect sizes of [mpd()]
#' and [mntd()] against a null model. Their negatives are Webb's Net
#' Relatedness Index (**NRI**, from MPD) and Nearest Taxon Index (**NTI**,
#' from MNTD), so positive values mean clustering. This is picante's
#' `ses.mpd()` and `ses.mntd()`, and phylocom's `comstruct`.
#'
#' @inheritParams mpd
#' @inheritParams documentation
#'
#' @param weighted   Weight each taxon by its abundance: [weighted_mpd()]
#'        and [weighted_mntd()] (picante's `abundance.weighted`, phylocom's
#'        `-a`). Default: `FALSE`
#'
#' @param null_model   How the random communities are made. One of
#'        `"taxa_labels"` (the default), `"richness"`, `"frequency"`,
#'        `"sample_pool"`, `"phylogeny_pool"`, `"independent_swap"`,
#'        `"trial_swap"`, or (for `mpd_ses()` only) `"exact"`; see "Null
#'        models". picante's spellings (`"taxa.labels"`, `"independentswap"`,
#'        ...) are accepted too.
#'
#' @param n_draws   The number of random communities per sample (picante's
#'        `runs`). Default: `999`
#'
#' @param n_swaps   For the two swap models: the number of swaps that make
#'        each random table from the observed one (picante's `iterations`).
#'        Ignored otherwise. Default: `1000`
#'
#' @param seed   An integer seed for the random communities. The same `seed`
#'        gives identical results, for any number of `cpus`. Default: `0`
#'
#' @return A data frame with one row per sample, a mieco result (see
#'   [mieco]) of kind `mpd_ses` (`mntd_ses`) that [plot_dotchart()] draws (see
#'   "Plots" below), with columns:
#'
#'   * `sample`: The sample's name.
#'   * `n_taxa`: Its number of taxa (non-zero values).
#'   * `obs`: Its MPD (MNTD).
#'   * `null_mean`, `null_sd`: The mean and standard deviation (divisor
#'     \eqn{n - 1}) of MPD (MNTD) over the random communities.
#'   * `z`: The standardized effect size, `(obs - null_mean) / null_sd`
#'     (picante's `mpd.obs.z`).
#'   * `nri` (`nti`): `-z`.
#'   * `rank`: The rank of `obs` among itself and the random values, ties
#'     averaged.
#'   * `p_value`: `rank / (n_draws + 1)`: the lower tail, so a small
#'     `p_value` means clustering, and one near 1 overdispersion (picante's
#'     `mpd.obs.p`).
#'   * `n_draws`: The random communities used: those where MPD (MNTD) is
#'     defined (with `"frequency"`, a random sample can have fewer than two
#'     taxa).
#'
#'   With `null_model = "exact"`, `null_mean` and `null_sd` are exact, and
#'   `rank`, `p_value` and `n_draws` are `NA`.
#'
#'   Attributes: `method` (`"mpd_ses"` or `"mntd_ses"`), `null_model`,
#'   `n_draws` (as given), `n_swaps` (the swap models only) and `weighted`.
#'
#' @details
#'
#' **Null models**
#'
#' | `null_model` | Each random community | Keeps |
#' |:-------------|:----------------------|:------|
#' | `"taxa_labels"` | the tips' labels shuffled: the table's taxa are moved to tips drawn at random from **every** tip of `tree` (or label of `taxa_dm`) | the table |
#' | `"richness"` | each sample's values moved to taxa drawn at random from all the table's taxa | each sample's richness and values |
#' | `"frequency"` | each taxon's values moved to samples drawn at random | each taxon's frequency and values |
#' | `"sample_pool"` | as `"richness"`, from the taxa present in at least one sample | richness |
#' | `"phylogeny_pool"` | as `"richness"`, from every tip of `tree` (or label of `taxa_dm`) | richness |
#' | `"independent_swap"` | `n_swaps` swaps of 2 \eqn{\times} 2 checkerboards (Gotelli 2000) | each sample's richness and each taxon's frequency |
#' | `"trial_swap"` | `n_swaps` attempted swaps (Miklós & Podani 2004) | as above |
#' | `"exact"` | (no draws) the exact mean and standard deviation of MPD over random sets of tips, as `"phylogeny_pool"` | richness |
#'
#' A sample's abundances go with its taxa: under the pool models and
#' `"richness"` they are given in random order to the drawn taxa, and in
#' the swaps each taxon keeps its values (as in picante and phylocom). They
#' matter only with `weighted = TRUE`.
#'
#' Which null model answers which question is discussed by Kembel (2009)
#' and Hardy (2008): `"taxa_labels"` and `"phylogeny_pool"` ask whether the
#' sample is a random draw from the tree, `"richness"` and `"sample_pool"`
#' whether it is a random draw from the taxa observed, and the swaps also
#' hold how common each taxon is. Because `"taxa_labels"` and
#' `"phylogeny_pool"` draw from **every tip**, a tree with many taxa that
#' could never occur in the study makes every sample look clustered: prune
#' the tree to the study's species pool first (picante gives the same
#' advice).
#'
#' **Exact moments** (`null_model = "exact"`, `mpd_ses()` only). For
#' \eqn{S} tips drawn at random from all \eqn{T} without replacement (the
#' `"phylogeny_pool"` model; per sample, also `"taxa_labels"`), with the
#' sample's abundances given to them at random, MPD is a sum over pairs of
#' positions. Its mean is the mean distance \eqn{\mu} between two distinct
#' tips, and its variance follows from three sums over the tips: of the
#' squared deviations \eqn{(d_{ab} - \mu)^2}, and of the squares of each
#' tip's total deviation \eqn{\sum_b (d_{ab} - \mu)}, weighted by how many
#' pairs of sample positions share two, one or no positions. With a tree,
#' all three take one pass over its branches, so no draws are needed (as
#' in Tsirogiannis, Sandel & Cheliotis 2012, for the unweighted MPD). Then
#' `z` is exact, but has no rank or p-value; `pnorm(z)` is a normal
#' approximation to the lower-tail p-value. No exact form is implemented
#' for MNTD.
#'
#'
#' **Speed and memory**
#'
#' Each random community's MPD (MNTD) is computed from the tree as in
#' [mpd()], in time proportional to \eqn{S \log S}, with no taxa
#' \eqn{\times} taxa matrix. Draws run in parallel, each from its own
#' random-number stream, and are summed in a fixed order, so results are
#' identical for any number of `cpus`. The swap models keep one samples
#' \eqn{\times} taxa map per thread (4 bytes per cell), and use fewer
#' threads when the maps would take more than 1 GB.
#'
#'
#' **Differences from picante**
#'
#' picante 1.8.4's `ses.mpd()` and `ses.mntd()` draw with R's random
#' numbers, mieco with its own (PCG), so the null values differ draw by
#' draw; given the same random communities, the results agree to about
#' \eqn{10^{-12}}. Other differences:
#'
#' * picante's `"sample.pool"` makes the same communities as its
#'   `"richness"`, drawing from every column of the table, including taxa
#'   absent from every sample; mieco's `"sample_pool"` draws only from
#'   taxa present in some sample. They agree when no taxon is absent from
#'   every sample.
#' * picante's shuffles for `"richness"` and `"frequency"` are not quite
#'   uniform (each position's chance of holding a value varies by a few
#'   percent); mieco's are.
#' * With `"frequency"`, a random sample can have fewer than two taxa.
#'   picante leaves those draws out of the mean and standard deviation but
#'   still divides the rank by `runs + 1`; mieco divides by the number of
#'   draws used plus one.
#' * When a sample has fewer than two taxa, picante gives `NaN` for
#'   `mpd.rand.mean` (all draws `NA`) and an arbitrary rank and p-value if
#'   it isn't `NA`; mieco gives `NA`.
#' * Random values within \eqn{10^{-12}} (relative) of `obs` count as ties.
#' * Each swap-model draw is a chain of its own from the observed table, as
#'   in picante (phylocom instead continues one chain). When no swap is
#'   possible (every pair of samples nested), picante's independent swap
#'   never ends; mieco warns and uses the observed table.
#'
#'
#' **Same names in other packages**
#'
#' picante calls these `ses.mpd()` and `ses.mntd()`; there are no
#' functions named `nri()` or `nti()`.
#'
#' @references
#' `r mieco_refs('webb2002', 'webb2008', 'kembel2009', 'hardy2008', 'gotelli2000', 'miklos2004', 'tsirogiannis2012')`
#'
#' @section Plots:
#' `plot()` of a result draws [plot_dotchart()]: a dot chart of each sample's
#' NRI (NTI), sorted, with dashed lines at \eqn{\pm 1.96}; samples with a
#' `p_value` below 0.05 or above 0.95 are filled and highlighted. The title
#' is the result's (see [mieco]); the caption names the null model. Given
#' to `plot()` or to [plot_dotchart()], after `x`:
#'
#' * `groups`: optional groups of the samples (one value per row of `x`),
#'   which split and colour the dot chart.
#' * `...`: graphical parameters for [graphics::dotchart()], such as
#'   `main`, `xlab` or `cex`.
#'
#' @inheritSection documentation Input Types
#'
#' @family Phylogenetic metrics
#' @seealso [mpd()], [mntd()]; [faith()]; [mieco_plots].
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # Net Relatedness Index, against shuffled tip labels.
#'     res <- mpd_ses(ex_counts, ex_tree, n_draws = 99)
#'     res
#'     plot(res)
#'
#'     # Nearest Taxon Index, abundance-weighted, holding richness.
#'     mntd_ses(ex_counts, ex_tree, weighted = TRUE,
#'              null_model = 'richness', n_draws = 99)
#'
#'     # Exact null moments for MPD: no draws.
#'     mpd_ses(ex_counts, ex_tree, null_model = 'exact')
#'
mpd_ses <- function (
    counts, tree = NULL, taxa_dm = NULL, weighted = FALSE,
    null_model = 'taxa_labels', n_draws = 999L, n_swaps = 1000L,
    margin = 1L, seed = 0L, cpus = n_cpus() ) {
  native_fn('mpd_ses')
}

#' @rdname mpd_ses
#' @export
mntd_ses <- function (
    counts, tree = NULL, taxa_dm = NULL, weighted = FALSE,
    null_model = 'taxa_labels', n_draws = 999L, n_swaps = 1000L,
    margin = 1L, seed = 0L, cpus = n_cpus() ) {
  native_fn('mntd_ses')
}



#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------



#------------------------------------------------------------------------------
# plot()
#------------------------------------------------------------------------------

# Draw an mpd_ses() or mntd_ses() result (see "Plots" in ?mpd_ses).
plot_mieco_mpd_ses <- function (x, groups = NULL, ...) {
  phylo_ses_plot(x, groups, 'nri', 'Net Relatedness Index (NRI)', ...)
}

plot_mieco_mntd_ses <- function (x, groups = NULL, ...) {
  phylo_ses_plot(x, groups, 'nti', 'Nearest Taxon Index (NTI)', ...)
}


phylo_ses_plot <- function (x, groups, col, fallback, ...) {

  args <- list(...)
  if (!col %in% names(x) || nrow(x) == 0)
    stop_input('`x` has no `', col, '` values to plot.', arg = 'x')

  v   <- x[[col]]
  lab <- if ('sample' %in% names(x)) as.character(x$sample) else as.character(seq_along(v))
  p   <- if ('p_value' %in% names(x)) x$p_value else rep(NA_real_, length(v))
  sig <- (p < 0.05 | p > 0.95) %in% TRUE

  ord <- order(v, na.last = NA)
  if (!is.null(groups)) {
    if (length(groups) != nrow(x))
      stop_input('`groups` must have one value per row of `x`.', arg = 'groups')
    g   <- sorted_factor(groups)
    ord <- ord[order(g[ord], v[ord])]
  }
  if (length(ord) == 0)
    stop_input('`x` has no finite `', col, '` values to plot.', arg = 'x')

  model <- attr(x, 'null_model', exact = TRUE)
  nd    <- attr(x, 'n_draws', exact = TRUE)
  cap   <- if (is.null(model)) NULL else if (identical(model, 'exact'))
    'Null model: exact moments' else sprintf('Null model: %s, %s draws', model, plot_num(nd, 6L))

  cols <- if (is.null(groups)) ifelse(sig[ord], PLOT_HIGHLIGHT, PLOT_MUTED)
          else plot_palette(nlevels(g))[as.integer(g[ord])]

  # The null model is a caption; a subtitle only when the user gives one.
  plot_do(
    graphics::dotchart, c(list(v[ord]), plot_dot_args(args), if ('sub' %in% names(args)) args['sub']),
    list(
      labels = lab[ord], groups = if (is.null(groups)) NULL else droplevels(g[ord]),
      pch    = ifelse(sig[ord], 19, 1),
      color  = cols,
      xlim   = range(c(-1.96, 1.96, v[ord]), finite = TRUE),
      main   = plot_title(x, fallback),
      xlab   = paste0(toupper(col), ' (positive: clustered)'),
      caption = cap ))

  graphics::abline(v = c(-1.96, 0, 1.96), lty = c(2, 3, 2), col = PLOT_MUTED)
  invisible(x)
}
