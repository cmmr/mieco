# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Ternary Plot
#'
#' Draws three-part compositions in a ternary diagram: an equilateral
#' triangle whose vertices are the pure parts, where each point's distance
#' from an edge is its share of the part at the opposite vertex. It has two
#' modes:
#'
#' * **Samples mode** (`parts` given): one point per sample, at its
#'   three-part subcomposition, such as three phyla, or Bacteroidota,
#'   Bacillota and everything else. The points can be **centred**
#'   (`center = TRUE`) and given **confidence or prediction regions**
#'   (`ellipses`), per group.
#' * **Features mode** (`parts = NULL`): one point per feature, at its mean
#'   relative abundance in each of three sample groups (`groups`), sized by
#'   its overall abundance, to show where each feature is enriched.
#'
#' The plot is drawn at once, and the drawn coordinates are returned
#' invisibly, as [graphics::barplot()] returns its bars' positions.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (samples \eqn{\times} features), or
#'        proportions; see **Input Types**.
#'
#' @param parts  Samples mode's three parts, in vertex order (bottom left,
#'        bottom right, top):
#'   * a vector selecting exactly 3 features, by name, 1-based index, or a
#'     logical vector with one value per feature; or
#'   * a list of 3 such selectors, whose features are summed into each
#'     part (amalgamation). One element may be `NA`, for every feature in
#'     neither of the other two.
#'
#'   The parts are labelled with the list's names, else the features'
#'   names (`"Other"` for an `NA` part, `"Part 2"` for an unnamed part of
#'   several features). No feature may be in two parts. Default `NULL`:
#'   features mode.
#'
#' @param groups  The samples' groups: the name of a column of `data`, or a
#'        vector with one value per sample (matched to the samples by name
#'        when both are named, as for [permanova()]). In samples mode they
#'        colour the points, with a legend, and give one ellipse each; a
#'        numeric vector gives a colour gradient, and no ellipses. In
#'        features mode, required, with exactly 3 values among the samples
#'        (`NA` is in none; a factor's levels without samples don't count):
#'        the vertices, in the order of a factor's levels, else sorted.
#'
#' @param data  A data frame of sample metadata, with one row per sample
#'        (matched by row name, else in order), when `groups` names one of
#'        its columns.
#'        Samples with a missing group (`NA`) are drawn as a group of their
#'        own: see [mieco_missing].
#'
#' @param pseudocount  Samples mode, with `center = TRUE` or `ellipses`:
#'        added to each of the three part sums before taking logs.
#'        `"auto"` (the default) adds nothing when `counts` has no zeros, else
#'        half the smallest value above zero, to two significant digits (0.5
#'        for counts), and says so (see [mieco_conditions]); `NULL` is the
#'        same. It is added to the points too, so that they
#'        match the ellipses. Not used otherwise: zeros are then drawn on
#'        the edges.
#'
#' @param center  Samples mode: whether to centre the points, perturbing
#'        each by the inverse of their geometric mean so that it moves to
#'        the middle of the triangle (see **Centring**). The gridlines are
#'        perturbed alike, and still read in the original proportions.
#'        Default `FALSE`.
#'
#' @param ellipses  Samples mode: `"none"` (the default), `"confidence"`
#'        for a confidence region of each group's mean, or `"prediction"`
#'        for a region that holds a new sample of the group, at
#'        `conf_level` (see **Ellipses**); or any other kind that an
#'        ordination's plots draw ([ord_plots]): `"data"`, `"data_t"`, `"sd"`, `"se"`
#'        or `"ehull"`. Names may be abbreviated. Without `groups`, one for
#'        all the samples.
#'
#' @param conf_level  The confidence level of `ellipses`, strictly between
#'        0 and 1, or `NULL` with `"sd"` and `"se"` for one standard
#'        deviation or error (see [ord_plots]). Default `0.95`.
#'
#' @param grid  Whether to draw gridlines at proportions 0.2, 0.4, 0.6 and
#'        0.8 of each part, labelled on the edge they meet. Default `TRUE`.
#'
#' @param labels  Features mode: how many features to name, the most
#'        abundant first: a number, `Inf` (or `TRUE`) for all, or `0` (or
#'        `FALSE`) for none. Default `10`. Not used in samples mode.
#'
#' @param legend  Where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for none.
#'
#' @param col  The points' colours. Samples mode: as for an
#'        ordination's plots ([ord_plots]); without `groups`, one colour or one per
#'        sample; with them, one per group (in order, or named by group),
#'        or the colours of a numeric gradient. Features mode: one colour
#'        for all, one per feature of `counts`, or colours named by feature
#'        to replace those features' defaults (to mark the results of
#'        [da_test()], say). With `col`, features mode draws no legend.
#'
#' @param pch  The points' symbols, as for `plot()`. Default `1` (open
#'        circles), or `16` (filled circles) with `groups` and in features
#'        mode.
#'
#' @param hulls  Samples mode: whether to draw each group's convex hull,
#'        in ilr coordinates (see **Ellipses**). Default `FALSE`.
#'
#' @param spiders  Samples mode: whether to join each sample to its group's
#'        centre, in ilr coordinates: `FALSE` (the default), `TRUE` or
#'        `"centroid"` for the centre of the log ratios (the closed
#'        geometric mean), or `"median"` for their spatial median.
#'
#' @param fill  Samples mode: the opacity of the group's colour that fills
#'        the ellipses and hulls, under the points: from 0 (the default: no
#'        fill) to 1. `TRUE` is 0.25, and `FALSE` is 0.
#'
#' @param ...  Passed on to [graphics::plot.default()], which sets up the
#'        plot, such as `main`, `sub` or `caption` (the notes under the
#'        plot); `cex`, `lwd` and `bg` are passed to [graphics::points()]
#'        instead. They replace the defaults.
#'
#' @details
#' **Coordinates.** Each point is a composition \eqn{(p_1, p_2, p_3)},
#' closed to sum 1, drawn at
#' \deqn{x = p_2 + p_3 / 2, \quad y = \frac{\sqrt 3}{2} p_3,}
#' so that part 1's vertex is at \eqn{(0, 0)}, part 2's at \eqn{(1, 0)} and
#' part 3's at \eqn{(1/2, \sqrt 3 / 2)}. A gridline is a line of constant
#' share of one part: the labels along the bottom edge read part 2 (rising
#' to the right), those along the right edge part 3 (rising upwards), and
#' those along the left edge part 1 (rising downwards).
#'
#' **Samples mode.** Each sample's counts are summed over each part's
#' features, and the three sums closed: \eqn{p_{ik} = y_{ik} / \sum_k
#' y_{ik}}. Summing features (amalgamation) is not a log-ratio operation:
#' the log ratios of a sum are not those of its members. But it is what a
#' plot of phyla means, and the other parts' proportions are unchanged by
#' it. Samples whose three parts are all zero have no point, and are left
#' out with a warning.
#'
#' **Centring.** Microbiome subcompositions crowd against one vertex or
#' edge, where the triangle's geometry hides their differences. Centring
#' (von Eynatten, Pawlowsky-Glahn & Egozcue 2002) perturbs every sample by
#' the inverse of the samples' centre \eqn{g}, the closed geometric mean of
#' each part,
#' \deqn{p'_i = C(p_{i1} / g_1, \; p_{i2} / g_2, \; p_{i3} / g_3),
#'   \quad g_k \propto \exp\left(\frac{1}{n} \sum_i \log p_{ik}\right),}
#' with \eqn{C} the closure. This moves the centre to the middle of the
#' triangle, and spreads the points, without changing any difference
#' between two samples' log ratios: in Aitchison's geometry, perturbation is
#' a translation. The gridlines are perturbed by the same \eqn{g^{-1}}, so
#' they become curves, which keep their ends on the edges and still mark
#' the **original** proportions. The caption gives \eqn{g}.
#'
#' **Ellipses.** In the isometric log-ratio (ilr) coordinates
#' \deqn{z_i = V \log p_i, \quad
#'   V = \begin{pmatrix} 1/\sqrt 2 & -1/\sqrt 2 & 0 \\
#'   1/\sqrt 6 & 1/\sqrt 6 & -2/\sqrt 6 \end{pmatrix}}
#' (Egozcue et al. 2003), each group of \eqn{m \ge 3} samples, with mean
#' \eqn{\bar z} and covariance \eqn{S} (divisor \eqn{m - 1}), gets the
#' ellipse \eqn{(z - \bar z)^\top S^{-1} (z - \bar z) = r^2}, with
#' \eqn{F} the `conf_level` quantile of the F distribution on 2 and \eqn{m
#' - 2} degrees of freedom and
#' * `"confidence"`: \eqn{r^2 = \frac{2 (m - 1)}{m (m - 2)} F}, Hotelling's
#'   \eqn{T^2} region for the mean;
#' * `"prediction"`: \eqn{r^2 = \frac{2 (m + 1)(m - 1)}{m (m - 2)} F}, a
#'   region for one new sample.
#'
#' These assume that the log ratios are multivariate normal. The ellipse
#' is drawn back in the triangle, \eqn{p = C(\exp(V^\top z))} at 200
#' points, centred as the points are. Straight lines in ilr coordinates are
#' curves in the triangle, so the regions are closed curves, not ellipses,
#' there. The choice of ilr basis does not change them. A group with fewer
#' than 3 samples, or whose log ratios are collinear, gets none, with one
#' warning naming them.
#'
#' The other kinds of `ellipses` are those of [ord_plots], drawn
#' in the same ilr coordinates. So are `hulls` (the convex hull of each
#' group's ilr points) and `spiders` (lines from each point to the group's
#' centre); their edges are straight lines in ilr coordinates, which are
#' curves in the triangle, as are the ellipses. They need logs, so they
#' use `pseudocount` as `ellipses` do.
#'
#' ggtern's `geom_confidence_tern()` draws a different curve: the
#' \eqn{\chi^2_2} contour of the samples, \eqn{r^2 =} `qchisq(level, 2)`
#' whatever \eqn{m} (checked from its output). That is the large-sample
#' limit of the prediction region, smaller for small groups, and not a region
#' for the mean. `compositions::ellipses()` draws the same quadratic form
#' with a radius the caller gives.
#'
#' **Features mode.** Every sample is closed over all the features
#' (relative abundances). For feature \eqn{j}, \eqn{m_{jg}} is its mean
#' relative abundance over the samples of group \eqn{g}, and its point is
#' \eqn{C(m_{j1}, m_{j2}, m_{j3})}: its share of the three groups' means.
#' Features absent from all three groups are left out (the caption counts
#' them), as are samples with no counts, and those whose group is `NA`.
#' Each point's size is proportional to the square root of the feature's
#' mean relative abundance over the three groups' samples (`cex` from 0.4
#' to 3). A point takes its group's colour when at least half its share is
#' in that group ("mostly in" it), and is grey otherwise. This is a visual
#' convention, not a test: give `col` to colour by differential abundance
#' instead. The `labels` most abundant features are named.
#'
#' @inheritSection documentation Input Types
#'
#' @section Same names in other packages:
#' `vcd::ternaryplot()`, `Ternary::TernaryPlot()`,
#' `robCompositions::ternaryDiag()`, `compositions::plot.acomp()` and the
#' ggtern package draw ternary diagrams too. None of them is called
#' `plot_ternary()`, so none is masked.
#'
#' @return Invisibly, a data frame with one row per point (sample or
#'   feature): the three closed proportions as drawn (centred, with `center =
#'   TRUE`), named after the parts or groups; `x` and `y`, the point's
#'   coordinates; and `group` (samples mode, with `groups`) or `abundance`
#'   (features mode: the mean relative abundance that sizes the point). Its
#'   attributes:
#'
#'   * `mode`: `"samples"` or `"features"`.
#'   * `center`: the centre \eqn{g} that was removed, named by part, or
#'     `NULL`.
#'   * `pseudocount`: the pseudocount added to the part sums (`0` for none).
#'   * `ellipses`: a list with one matrix per drawn region, named by group
#'     (`"all"` without `groups`): 200 points with the three proportions,
#'     `x` and `y` as columns. Empty without ellipses.
#'   * `hulls`: the same for the drawn hulls: 50 points per edge (a hull of
#'     two points is 51 points along its one edge).
#'   * `spiders`: a list with a one-row matrix per group, the centre its spiders
#'     join, with the same five columns.
#'
#' @references
#' `r mieco_refs('aitchison1986', 'eynatten2002', 'egozcue2003', 'hamilton2018')`
#'
#' @seealso [plot_composition()], [ilr()], [balance()], [log_ratio()],
#'   [mieco_plots]
#'
#' @export
#' @examples
#'     # Three genera of ex_counts (samples in rows).
#'     plot_ternary(ex_counts, parts = c('Streptococcus', 'Bacteroides', 'Corynebacterium'))
#'
#'     # Two genera against everything else, in 30 samples of two groups,
#'     # centred, with 95% confidence regions of each group's mean.
#'     n <- 30; p <- 12
#'     grp    <- rep(c('A', 'B'), each = n / 2)
#'     counts <- sapply(seq_len(p), function (j)
#'       round(1000 * exp(-j / 3) * ifelse(grp == 'A', 1, j / 4) *
#'             exp(sin(seq_len(n) * j) / 2)))
#'     dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
#'     res <- plot_ternary(
#'       counts, parts = list(G1 = 'Genus1', G2 = 'Genus2', Rest = NA),
#'       groups = grp, center = TRUE, ellipses = 'confidence' )
#'     head(res)
#'
#'     # Features mode: where each genus is most abundant, among 3 groups.
#'     site <- rep(c('Gut', 'Skin', 'Oral'), each = n / 3)
#'     plot_ternary(counts, groups = site)
plot_ternary <- function (
    counts, parts = NULL, groups = NULL, data = NULL, margin = 1L,
    pseudocount = 'auto', center = FALSE, ellipses = 'none',
    conf_level = 0.95, grid = TRUE, labels = 10, legend = 'right',
    col = NULL, pch = NULL, hulls = FALSE, spiders = FALSE, fill = 0, ... ) {
  native_fn('plot_ternary')
}
