# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Plots of an Ordination
#'
#' `plot()` of an ordination calls [plot_scatter()]: the samples on two axes,
#' with the title, axis labels, subtitle and caption taken from the
#' result's attributes. An ordination with feature loadings (those of
#' [pca()], [rpca()], [rpca_phylo()], [rpca_joint()], [ctf()], [rda()], [cca()],
#' [ca()], [dca()], [plsda()], [oplsda()] and [splsda()]) also has [plot_rank()], a rank plot of the
#' loadings on one axis (see **Rank plots** below), and one of
#' [rpca_joint()] or [ctf()] also [plot_curve()] (see **Several tables**
#' and **Repeated measures**); the plots a result has
#' are listed in `attr(x, ".mieco")$plots` (see [mieco]). That is the plot
#' of every ordination: from [dist_ord()], [count_ord()], [pcoa()], [mds()],
#' [nmds()], [isomap()], [tsne()], [umap()], [pacmap()], [phate()], [largevis()],
#' [diffusion_map()], [dbrda()], [capscale()], [capda()], [rda()], [cca()],
#' [ca()], [dca()], [pca()], [rpca()], [rpca_phylo()], [rpca_joint()], [ctf()],
#' [dpcoa()], [lda()], [plsda()], [oplsda()], or [procrustes()].
#'
#' The overlays the result holds are drawn on top of the samples: feature
#' loadings, the arrows of numeric constraints, factor or group centroids,
#' and the target of a Procrustes rotation. Groups of samples can be
#' outlined with ellipses, convex hulls or spiders. Nothing else is
#' recomputed: this is a quick look at results already in hand.
#'
#' An ordination of each level of a column (`split`, see [mieco_split]) is
#' drawn as a panel per level: `groups`, `data` and the other arguments are for
#' the samples of all the levels, as without a split, and so are the colours
#' and the legend. A level whose ordination has fewer axes than are drawn says
#' so in its panel. `arrows` are then the [ord_biplot()] of the split
#' ordination.
#'
#' [plot_scatter()] also draws a numeric matrix from anywhere, with a row
#' per sample and two or more columns, as an ordination.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `groups`: Colours the samples by group, with a legend: the name of a
#'   column of `data`, or a vector with one value per sample (matched to the
#'   samples by name when both are named, as for [permanova()]). A factor,
#'   character or logical vector gives each value its own colour, in the
#'   order of a factor's levels; a numeric vector gives a colour gradient
#'   (convert it with `factor()` for one colour per value). A factor's
#'   unused levels keep their colours, so that plots of subsets match, but
#'   are left out of the legend. By default, the groups that [lda()],
#'   [plsda()] and [oplsda()] store in their `groups` attribute, if any.
#'   `plot(ord, "Species", iris)` gives it as the first argument after `x`.
#' * `data`: A data frame of sample metadata, with one row per sample
#'   (matched by row name, else in order), when `groups` names one of its
#'   columns. rbiom's metadata (`biom$metadata`) is matched by its
#'   `.sample` column, and an rbiom, phyloseq or moxi object gives its metadata
#'   (see **Input Types** in [bray()]). Samples with a missing group (`NA`)
#'   are drawn as a group of their own: see [mieco_missing].
#' * `axes`: Which two axes to plot, by number, as in [envfit()]. Default
#'   `c(1, 2)`. A result with only one axis (such as [lda()] of two groups)
#'   is drawn as a strip chart, with one strip per group (in which case
#'   `axes` is not used). For [plot_rank()], the axis whose loadings are
#'   ranked: `axes[1]`.
#' * `loadings`: How many of the features in the `loadings` attribute to
#'   draw, those furthest from the origin on the plotted axes first: a
#'   number, `Inf` (or `TRUE`) for all, or `0` (or `FALSE`) for none.
#'   Default `10`. In a rank plot, how many features to name, those with the
#'   largest loadings (among `numerator` and `denominator`, when given).
#'   Drawn as arrows for [pca()], [rpca()], [rpca_phylo()], [rda()],
#'   [plsda()] and [oplsda()], and as labelled points for the species scores
#'   of [ca()], [cca()] and [dca()]. With `scaling = 'contribution'`, those
#'   contributing most to the plane first. With `arrows`, how many of them
#'   to draw.
#'   In the panels of a split ordination, the default is those among the
#'   first 10 whose names have room in the panel, beside their arrows and
#'   clear of each other; a number draws that many.
#'   Names stay inside the plot and are moved to clear each other (a thin
#'   line leads back to the arrow); long ones are drawn on two lines, or
#'   smaller, or cut short.
#' * `arrows`: Features of a table to draw as arrows in place of the
#'   loadings: the result of [ord_biplot()] for this
#'   ordination, such as `ord_biplot(ord, count_rollup(counts, "Genus"))`
#'   for genera over an ordination of OTUs. The `loadings` longest on the
#'   plotted axes (in the plotted `scaling`) are drawn, labelled with the
#'   features' names and scaled to fit among the samples, and the caption
#'   says "arrows: features fitted to the axes". They show which features
#'   change along the axes, and which way; they are not the
#'   decomposition's loadings, and don't change the ordination (see
#'   [ord_biplot()]). Not with `links`, `scaling = 'contribution'` or a
#'   rank plot; not drawn on one axis. Default `NULL`: the loadings, if
#'   any.
#' * `biplot`: Whether to draw the arrows of the constraints in the `biplot`
#'   attribute of [dbrda()], [capscale()], [rda()] and [cca()]. Those of
#'   factor levels are left out when `centroids` are drawn. Default `TRUE`.
#' * `centroids`: Whether to label the points in the `centroids` attribute:
#'   the centroid of each factor level of a constrained ordination, or of
#'   each group of [plsda()] and [oplsda()]. Default `TRUE`. Those of the
#'   plotted `groups` are labelled with the group and drawn in its colour.
#' * `target`: For [procrustes()], whether to draw an arrow from each sample
#'   to its place in the `target` attribute, the ordination it was fitted
#'   to. Default `TRUE`.
#' * `legend`: Where to draw the legend of `groups` (or, in a rank plot, of
#'   `numerator` and `denominator`), outside the plot, as
#'   [plot_composition()] draws its own: `"right"` (the default; below
#'   instead when it is too wide, as with long names) or `"bottom"`, or
#'   `NULL` (or `FALSE`) for none. Its keys are the points alone.
#' * `col`: The points' colours. Without `groups`, passed to `plot()` as
#'   given, so that `col = iris$Species` works as for any matrix. With
#'   `groups`, one colour per group (in order, or named by group); for
#'   numeric `groups`, the colours of the gradient, from low to high.
#'   Defaults to the Okabe-Ito palette (see [mieco_plots]) for groups
#'   and its `"Viridis"` palette for a gradient.
#' * `pch`: The points' symbols, as for `plot()`. Default `1` (open
#'   circles), or `16` (filled circles) with `groups`.
#' * `scaling`: How the samples and features of a biplot are scaled against
#'   each other (see "Compositional biplots" and "Scalings of rda(), cca()
#'   and ca()" below). For [pca()], [rpca()] and [rpca_phylo()]: `'form'`
#'   (or `1`), the default; `'covariance'` (or `2`); or `'contribution'`.
#'   For [rda()], [cca()] and [ca()]: `vegan`'s scaling `1` (or `'sites'`),
#'   `2` (or `'species'`), the default, as the result is stored, or `3` (or
#'   `'symmetric'`). Default `NULL`: the default of the method, which draws
#'   the result as it is stored. Other ordinations take no `scaling`. Names
#'   may be abbreviated (`'cov'`), and `'form'` and `'covariance'` also
#'   stand for 1 and 2 with [rda()], [cca()] and [ca()].
#' * `links`: Features to join with dashed links in a covariance biplot
#'   (`scaling = 'covariance'`) of [pca()], [rpca()] or [rpca_phylo()]: a
#'   vector of at least two features (names or positions in the
#'   `loadings`), every pair of which is linked, or a two-column matrix of
#'   pairs of them. Each link is labelled with its length, which
#'   approximates the standard deviation of the log ratio of its two
#'   features (see "Compositional biplots"). The linked features are drawn
#'   whatever `loadings` is. Default `NULL`, for none.
#' * `numerator`, `denominator`: For [plot_rank()]: the features to
#'   highlight as the numerator (red) and denominator (blue) of a log ratio,
#'   such as those that [log_ratio_features()] picks: names (rows of
#'   `loadings`), indices, or a logical vector, as for [log_ratio()]. They
#'   must not overlap.
#' * `ellipses`: An ellipse around each group of samples (see "Ellipses,
#'   hulls and spiders" below): `"none"` (the default), `"confidence"` (a
#'   region for the group's mean), `"prediction"` (for one new sample),
#'   `"data"` (most of the group's samples: what most papers call "95%
#'   confidence ellipses"), `"data_t"` (the same, robust), `"sd"` or `"se"`
#'   (`vegan`'s standard deviation and standard error ellipses), or
#'   `"ehull"` (the smallest ellipse holding them all). Names may be
#'   abbreviated (`"conf"`, `"pred"`). On a strip chart (one axis), an
#'   interval of the same kind beside each strip.
#' * `conf_level`: The level of `ellipses`, strictly between 0 and 1: the
#'   confidence level of `"confidence"` and `"prediction"` regions, the
#'   share of the samples within a `"data"`, `"data_t"` or `"sd"` ellipse (a
#'   coverage level, under normality), and of the means within an `"se"`
#'   one. `NULL` with `"sd"` or `"se"` draws one standard deviation or
#'   error, as `vegan` does without `conf`. Not used by `"ehull"`. Default
#'   `0.95`.
#' * `hulls`: Whether to draw each group's convex hull, the smallest convex
#'   polygon holding its samples. Default `FALSE`.
#' * `spiders`: Whether to join each sample to its group's centre: `FALSE`
#'   (the default), `TRUE` or `"centroid"` for the mean, or `"median"` for
#'   the spatial median.
#' * `fill`: The opacity of the group's colour that fills the ellipses and
#'   hulls, under the samples: from 0 (the default: no fill) to 1. `TRUE`
#'   is 0.25, and `FALSE` is 0.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`,
#'   `xlab`, `xlim`, `asp` or `cex`; and `caption`, the notes under the
#'   plot. They replace the defaults made from `x` (`caption = ""` leaves
#'   the caption out). To leave out the axes, use `xaxt = "n"` and
#'   `yaxt = "n"`, since `axes` chooses which axes to plot. A `type` that
#'   isn't one of the plots, such as `plot(ord, type = "n")`, is
#'   `plot.default()`'s: it sets up the plot without drawing the samples,
#'   as for any matrix.
#'
#' @details
#' The plot is made of what `x` holds:
#'
#' * **Title**: the ordination's title (see [mieco]): the
#'   method's name, as [list_dist_ords()] and [list_count_ords()] give it,
#'   and for an ordination of distances, the distances' metric, such as
#'   "Principal Coordinates Analysis of Bray-Curtis Dissimilarity".
#' * **Axis labels**: the axes' names, with the percentage of the variance
#'   each explains (the `prop` attribute), for methods that have one.
#' * **Subtitle**: how well the method fit, for methods that measure it (and
#'   for [dca()], its gradient lengths): the
#'   `stress` of [mds()], [nmds()] and [phate()], the `kl_divergence` of [tsne()], the
#'   \eqn{R^2} (`r_squared` and `adj_r_squared`) of a constrained
#'   ordination, `r2x` and `r2y` of [oplsda()], and the `ss` of
#'   [procrustes()]; and for a covariance biplot, the share of the variance
#'   the plane explains.
#' * **Caption**, under the plot: the method's settings, for [pcoa()],
#'   [isomap()], [tsne()], [umap()], [pacmap()], [phate()] and [largevis()]; the biplot's `scaling`,
#'   when one is given; and the `ellipses`, `hulls` and `spiders` drawn.
#'
#' The axes have the same scale (`asp = 1`), so that distances on the plot
#' are true to the ordination; give `asp = NA` to let each axis fill the
#' plot.
#'
#' Arrows (loadings and constraints) are scaled to fit among the samples, as
#' in any biplot: only their directions and relative lengths have meaning.
#' Loadings and constraints are scaled separately. Centroids, and the
#' species scores of [ca()] and [cca()] (`vegan`'s scaling 2) and [dca()], are drawn
#' where they are. The covariance and contribution biplots below draw the
#' features as rays from the origin, at their own coordinates.
#'
#' **Compositional biplots**
#'
#' A PCA of clr-transformed counts, `pca(counts, norm = 'clr')`, is
#' Aitchison and Greenacre's (2002) biplot of compositional data, which
#' Gloor et al. (2017) recommend for microbiome tables. With \eqn{S} the
#' scores, \eqn{V} the unit `loadings` and \eqn{\lambda} each axis's
#' variance (`eig`), each `scaling` draws the samples (rows) and features
#' (columns) on the plotted axes as:
#'
#' | `scaling` | Samples | Features | What reads off the plot |
#' |:----------|:--------|:---------|:------------------------|
#' | `'form'` | \eqn{S} | \eqn{V}, scaled to fit | distances between samples approximate their Aitchison distances |
#' | `'covariance'` | \eqn{S / \sqrt{\lambda}} (unit variance) | \eqn{V \sqrt{\lambda}} | rays' lengths approximate the clr values' standard deviations; links, the log ratios' |
#' | `'contribution'` | \eqn{S} | \eqn{V}, times a round number | features far from the origin contribute most to the plane |
#'
#' In each, a sample's coordinates times a feature's (divided by the
#' features' multiplier) are what the PCA fits for that sample and feature,
#' \eqn{S V^T}. Aitchison and Greenacre's rules for the covariance biplot,
#' which hold for clr data (`norm = 'clr'`, `scale = FALSE`):
#'
#' * A **link** between the tips of two rays approximates the standard
#'   deviation of the log ratio of those two features, \eqn{\log(x_j /
#'   x_k)}; the label on each link drawn by `links` is its length on the
#'   plane. Over all axes the lengths are exact, so the plane approximates
#'   them **from below**: a short link can hide a large standard deviation
#'   on the other axes, and a long one cannot. With [vlr()],
#'   `sqrt(vlr(counts))` gives the exact values.
#' * Links are least-squares fits of the log ratios, as rays are of the clr
#'   values, and explain the same share of their variance. The subtitle
#'   gives that share (the plane's percentage of the variance). When it is
#'   under 50%, drawing `links` warns that their lengths may greatly
#'   underestimate the standard deviations.
#' * The cosine of the angle between two links approximates the
#'   correlation of their log ratios: perpendicular links are uncorrelated
#'   log ratios, and parallel ones correlated.
#' * Three features whose tips lie on a line, at distances \eqn{\lambda}
#'   (A to B) and \eqn{\mu} (B to C), suggest that the log contrast
#'   \eqn{\mu \log A + \lambda \log C - (\lambda + \mu) \log B} is
#'   nearly constant across samples; four that form a parallelogram A, B,
#'   C, D, that \eqn{\log A - \log B + \log C - \log D} is.
#'
#' Links are log ratios only for clr data. Of a `pca()` with another `norm`,
#' or with `scale = TRUE`, they show standard deviations of differences of
#' the transformed values, and drawing them warns so. [rpca()]'s and
#' [rpca_phylo()]'s completed rclr tables are row-centred as clr data are,
#' so their links are log ratios, of the completed values; for
#' [rpca_phylo()], those of the tree's nodes (branch-length-weighted
#' counts). Their `prop`, and so the subtitle's share, is relative to the
#' completed low-rank table, which overstates the fit to the data.
#'
#' The **contribution biplot** (Greenacre 2013) draws each feature at its
#' contribution coordinates, which for an unweighted PCA such as
#' `pca()`'s are the unit loadings \eqn{V} themselves: the squared
#' coordinate on an axis is the feature's share of that axis's variance. It
#' differs from `'form'` only in using a fixed, round multiplier, given in
#' the caption ("feature coordinates \eqn{\times} 20"), so that lengths
#' can be compared between plots, and in highlighting and labelling the
#' features whose contribution to either plotted axis is above the average,
#' \eqn{1/p} for \eqn{p} features. `loadings` then counts features by
#' their contribution to the plane, \eqn{(\lambda_a v_{ja}^2 + \lambda_b
#' v_{jb}^2) / (\lambda_a + \lambda_b)}, rather than by length.
#'
#' **Scalings of `rda()`, `cca()` and `ca()`**
#'
#' [rda()], [cca()] and [ca()] store `vegan`'s scaling 2 (species scaled by
#' their eigenvalues), drawn by default. `scaling = 1` scales the sites by
#' the eigenvalues instead (so that distances between sites approximate
#' their Euclidean or chi-square distances), and `scaling = 3` splits the
#' scaling between the two, as `vegan::scores(x, scaling = 1)` and `3` do:
#' each axis's site scores, centroids and constraints are multiplied by
#' \eqn{f} or \eqn{\sqrt{f}}, and its species scores divided by them,
#' where \eqn{f = \sqrt{\lambda / \mathrm{trace}}} for [rda()] and
#' \eqn{\sqrt{\lambda}} for [cca()] and [ca()]. The caption names the
#' scaling when one is given.
#'
#' Base graphics draw on the current device, so further points, text or
#' arrows can be added on top. Use [envfit()]'s plot method, `plot(fit, add =
#' TRUE)`, to add fitted variables.
#'
#' **Ellipses, hulls and spiders**
#'
#' `ellipses`, `hulls` and `spiders` outline each group of `groups` (or,
#' without groups, all the samples) on the plotted axes, in the plotted
#' `scaling`, in the group's colour. Samples whose group is `NA` get none,
#' nor do unused factor levels or numeric `groups` (a gradient, with a
#' warning). Spiders are drawn first, then hulls, then ellipses; `fill`
#' puts translucent ellipses and hulls under the samples. The caption says
#' which were drawn.
#'
#' For a group of \eqn{m} samples \eqn{z_i} on the two axes, with mean
#' \eqn{\bar z} and covariance \eqn{S} (divisor \eqn{m - 1}), each ellipse
#' is the curve \eqn{(z - \bar z)^\top S^{-1} (z - \bar z) = r^2}, where,
#' with \eqn{\gamma} = `conf_level`, \eqn{F_{a,b}} the \eqn{\gamma}
#' quantile of the F distribution and \eqn{\chi^2_2} that of the
#' chi-square distribution on 2 degrees of freedom:
#'
#' | `ellipses` | \eqn{r^2} | The region | As |
#' |:-----------|:-----------|:-----------|:---|
#' | `"confidence"` | \eqn{\frac{2(m-1)}{m(m-2)} F_{2,m-2}} | Hotelling's \eqn{T^2} region for the group's mean | [plot_ternary()] |
#' | `"prediction"` | \eqn{\frac{2(m+1)(m-1)}{m(m-2)} F_{2,m-2}} | holds a new sample of the group with probability \eqn{\gamma} | [plot_ternary()] |
#' | `"data"` | \eqn{2 F_{2,m-1}} | holds about \eqn{\gamma} of the group's samples | `ggplot2::stat_ellipse(type = "norm")`, `car::dataEllipse()` |
#' | `"data_t"` | \eqn{2 F_{2,m-1}} | the same, about a robust centre and scatter | `ggplot2::stat_ellipse()` (its default, `type = "t"`), `car::dataEllipse(robust = TRUE)` |
#' | `"sd"` | \eqn{\chi^2_2}, or 1 with `conf_level = NULL` | the large-sample form of `"data"` | `vegan::ordiellipse(kind = "sd")` |
#' | `"se"` | \eqn{\chi^2_2 / m}, or \eqn{1/m} | the large-sample form of `"confidence"` | `vegan::ordiellipse(kind = "se")` |
#' | `"ehull"` | 2, about another centre and scatter | the smallest ellipse holding the samples | `vegan::ordiellipse(kind = "ehull")` |
#'
#' * `"data_t"` uses the location and scatter of a multivariate t
#'   distribution with 5 degrees of freedom (Kent, Tyler & Vardi 1994), as
#'   `MASS::cov.trob()` computes them for `ggplot2` and `car` (with its
#'   iteration and stopping rule: no sample's weight moves by 0.01 or more,
#'   or 25 steps), so that outlying samples count for less.
#' * `"ehull"` is Titterington's (1976) spanning ellipse, as
#'   `cluster::ellipsoidhull()` computes it for `vegan` (with its default
#'   tolerance, 0.01): the smallest-area ellipse holding the samples, to
#'   within that tolerance, so samples on its edge may lie just outside
#'   it.
#' * Every kind but `"ehull"` assumes the samples are roughly bivariate
#'   normal in the plane, which ordination scores often aren't.
#' * Most papers' "95% confidence ellipses" are `ggplot2::stat_ellipse()`'s
#'   defaults: **data** ellipses (`"data_t"`, or `"data"` without the
#'   robust fit), which show where a group's samples lie, not where its
#'   mean lies. `"confidence"` is the region for the mean, which shrinks as
#'   the group grows.
#' * Neither is a test: use [permanova()] for differences between groups'
#'   centroids, and [permdisp()] for differences in their spread.
#' * An ellipse needs at least 3 samples that are not collinear (a smaller
#'   eigenvalue of \eqn{S} above \eqn{10^{-10}} times the larger); groups
#'   with fewer get none, with one warning naming them.
#'
#' A **hull** of two samples, or of collinear ones, is the segment between
#' the two furthest apart; one sample has none. A **spider** joins each
#' sample to its group's mean (`"centroid"`), or to its spatial median
#' (`"median"`), the point with the smallest sum of distances to the
#' group's samples (Vardi & Zhang 2000), found to full precision as in
#' [permdisp()]. The centre itself is not marked: the `centroids` of a
#' constrained ordination are different points (fitted, not averaged in
#' the plane).
#'
#' **Weights.** The results of [cca()], [ca()] and [dca()] carry each sample's
#' `weights`, its share of the table's total, and `vegan` uses them by
#' default: so do the means, covariances and medians here, for every kind
#' but `"data_t"` and `"ehull"` (and for hulls, which have none). The
#' weighted covariance is `stats::cov.wt()`'s, of divisor \eqn{1 - \sum
#' w_i^2} for weights \eqn{w_i} summing to 1 within the group, and `"se"`
#' uses \eqn{\sum w_i^2} in place of \eqn{1/m}; the other kinds keep
#' \eqn{m}. The caption then says "weighted by sample totals". Remove the
#' attribute, `attr(x, "weights") <- NULL`, for unweighted ones.
#'
#' **One axis.** On a strip chart, each group's interval of the same kind
#' is drawn beside its strip, with \eqn{p = 1} in place of 2 (the
#' confidence interval \eqn{\bar z \pm t_{m-1} s / \sqrt m}, the
#' prediction interval \eqn{\bar z \pm t_{m-1} s \sqrt{1 + 1/m}}, the
#' data interval \eqn{\bar z \pm t_{m-1} s}, and \eqn{\chi^2_1} for `"sd"`
#' and `"se"`; `"ehull"` gives the range); hulls are boxes around the
#' strip's samples, and spiders join them to a tick at the centre. An
#' interval needs 2 samples that are not all equal.
#'
#' **Differences from `vegan` and `ggplot2`:** mieco's spatial medians
#' are exact, where `vegan`'s stop early (about 1e-4 apart here);
#' `"data"` and `"data_t"` ellipses are drawn from 3 samples, where
#' `ggplot2` needs 4. ade4's `s.class(cellipse = 1.5)` draws an sd ellipse
#' of radius 1.5 with a covariance of divisor \eqn{m}, and matplotlib's
#' `confidence_ellipse()` an sd ellipse of radius `n_std` (3 by default).
#'
#' **Rank plots**
#'
#' In [plot_rank()] (`plot(x, type = "rank")`), each feature is a bar from 0 to
#' its loading on axis `axes[1]`, sorted from the smallest at the left to
#' the largest at the right (ties in the order of `loadings`), as Qurro's
#' rank plot of feature loadings (Fedarko et al. 2020,
#' \doi{10.1093/nargab/lqaa023}). For a compositional ordination such as
#' [rpca()], the features at the two ends pull the samples apart along the
#' axis, and their log ratio (Morton et al. 2019,
#' \doi{10.1038/s41467-019-10656-5}) follows the axis without depending on
#' the samples' totals: pick them with [log_ratio_features()] and plot it
#' with [plot_log_ratio()]. The bars are grey; `numerator` and
#' `denominator` colour theirs, with a legend outside the plot, on the
#' right (`legend = "bottom"` moves it, and `NULL` leaves it out). The title is "Rank plot
#' of" the ordination's title. The loadings of [rpca_phylo()] include the
#' tree's internal nodes. For [splsda()], the bars are the weights of the
#' features that the component keeps (its `selected` features). `scaling` and `links` don't apply: each scaling
#' multiplies an axis's loadings by one positive number, which leaves their
#' ranking unchanged.
#'
#' **Several tables:** [rpca_joint()]
#'
#' Its scatter plot draws the test samples, projected onto the axes, as
#' triangles (open, or filled with `groups`) unless `pch` is given (they
#' are on a scale of their own: see "Method" in [rpca_joint()]), and
#' draws the loadings' arrows with one line type per table (solid, dashed,
#' dotted, ...), which the caption names. It also has [plot_curve()]
#' (`plot(x, type = "curve")`): the cross-validation error after each
#' iteration, the mean over the tables with bars of one standard deviation;
#' the arguments other than `...` don't apply to it.
#'
#' **Repeated measures:** [ctf()]
#'
#' Its rows are subjects, so `groups` has one value per subject (named by
#' subject, or in the rows' order), or is a column of `data` with a row per
#' subject; or else one value per sample, or a column of `data` with a row
#' per sample (the samples of its `trajectories`), when each subject takes
#' its first sample's value. Its [plot_curve()] (`plot(x, type = "curve")`)
#' draws each subject's trajectory on component `axes[[1]]` of the
#' factorization (a column of `trajectories`, not an axis of the subject
#' biplot): its samples against their states, joined in order of state,
#' coloured by `groups`; numeric states are placed at their values, others
#' in order. `col` and `legend` apply as to the scatter plot.
#'
#' @return `x`, invisibly.
#'
#' @references
#' `r mieco_refs('friendly2013', 'hotelling1931', 'kent1994', 'titterington1976', 'vardi2000', 'aitchison2002', 'greenacre2013', 'gloor2017')`
#'
#' @seealso [envfit()] and its plot, `plot(fit, add = TRUE)`, to add
#'   fitted variables to an ordination plot; [mieco_plots], [plot.mieco()].
#'
#' @name ord_plots
#' @examples
#'     # Colour by a column of metadata, with a legend.
#'     ord <- pcoa(bray(iris[, 1:4]))
#'     plot(ord, 'Species', iris)
#'
#'     # The third axis instead of the second.
#'     plot(ord, 'Species', iris, axes = c(1, 3))
#'
#'     # A PCA biplot: the loadings as arrows.
#'     plot(pca(iris[, 1:4], scale = TRUE), iris$Species)
#'
#'     # A compositional (covariance) biplot, with links whose lengths
#'     # approximate the standard deviations of log ratios.
#'     ord <- pca(ex_counts, norm = 'clr', pseudocount = 1)
#'     plot(ord, scaling = 'covariance',
#'          links = c('Streptococcus', 'Bacteroides', 'Corynebacterium'))
#'
#'     # The features that contribute most to the plane.
#'     plot(ord, scaling = 'contribution')
#'
#'     # vegan's scaling 1 of an RDA.
#'     plot(rda(iris[, 1:4]), iris$Species, scaling = 1)
#'
#'     # A constrained ordination: centroids of each species, and an arrow
#'     # for the numeric constraint.
#'     ord <- rda(iris[, 1:4], data = iris, formula = ~ Species + Sepal.Width)
#'     plot(ord, 'Species', iris)
#'
#'     # Supervised methods colour by their own groups.
#'     plot(lda(iris[, 1:4], 'Species', iris))
#'
#'     # Group outlines: 95% confidence regions for each species' mean,
#'     # convex hulls, and spiders to spatial medians.
#'     ord <- pcoa(bray(iris[, 1:4]))
#'     plot(ord, 'Species', iris, ellipses = 'confidence')
#'     plot(ord, 'Species', iris, hulls = TRUE, fill = TRUE)
#'     plot(ord, 'Species', iris, spiders = 'median', ellipses = 'data')
#'
#'     # The features ranked by their loadings on the first axis.
#'     ord <- pca(iris[, 1:4], scale = TRUE)
#'     attr(ord, '.mieco')$plots
#'     plot(ord, type = 'rank')
#'     plot_rank(ord, axes = 2)
#'
#'     # Any argument of plot() still works.
#'     plot(nmds(bray(iris[, 1:4]), seed = 1), col = 'grey40', main = 'NMDS')
#'
#'     # A matrix from anywhere.
#'     plot_scatter(stats::cmdscale(dist(iris[, 1:4])), iris$Species)
NULL


# Draws an ordination: plot_scatter() (the samples, with the overlays), or
# plot_rank() (the loadings on axes[[1]], for an ordination that has them).
# Any other `type`, such as "n", is plot.default()'s.
plot_mieco_ord <- function (
    x, groups = NULL, data = NULL, axes = c(1, 2), loadings = 10,
    biplot = TRUE, centroids = TRUE, target = TRUE, legend = 'right',
    col = NULL, pch = NULL, scaling = NULL, links = NULL, type = c('scatter', 'rank', 'curve'),
    numerator = NULL, denominator = NULL, ellipses = 'none',
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, arrows = NULL, ... ) drawn_by_core()


# The method's name for the title: from the tables behind list_dist_ords()
# and list_count_ords().
ord_method_name <- function (method) {
  if (is.null(method)) return (NULL)
  tab <- rbind(ORDINATIONS[c('id', 'name')], COUNT_ORDS[c('id', 'name')])
  i   <- match(method, tab$id)
  if (!is.na(i)) return (tab$name[[i]])
  if (identical(method, 'procrustes')) return ('Procrustes Rotation')
  if (identical(method, 'coinertia')) return ('Co-inertia Analysis')
  if (identical(method, 'rpca_joint')) return ('Joint Robust Aitchison PCA')
  if (identical(method, 'ctf')) return ('Compositional Tensor Factorization')
  as.character(method)
}


# Why the levels whose ordination has `k` axes (NA for one not drawn) can't
# be drawn on `axes`, or NA: plot_panels()'s `skip`.
split_few_axes <- function (k, info, axes) {
  axes <- axes %||% c(1, 2)
  out  <- rep(NA_character_, length(k))
  if (!is.numeric(axes)) return (out)  # the drawing function's error
  few  <- !is.na(k) & k < max(axes, 2, na.rm = TRUE)
  out[few] <- sprintf(
    'Not drawn: its %d samples give %d ax%s.', info$levels$n_samples, k, ifelse(k == 1L, 'is', 'es') )[few]
  out
}


# The groups of `n` samples named `labels` (or NULL), from `groups` and
# `data` (by per_sample()'s rule), or else `stored`. As ord_plot_groups().
draw_groups <- function (n, labels, groups, data, stored = NULL, ref = '`x`') {

  if (inherits(groups, 'mieco_draw_groups')) return (groups)  # a panel's (split_sample_groups())

  title <- NULL

  if (is.null(groups)) {
    v <- stored
    if (is.null(v)) return (list(f = NULL, values = NULL, numeric = FALSE, title = NULL))
  }
  else {
    idx <- NULL
    if (!is.null(data)) {
      if (!is.data.frame(data) && !is.matrix(data))
        stop_input('`data` must be a data.frame.', arg = 'data')
      data <- as.data.frame(data, stringsAsFactors = FALSE)
      dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
      idx  <- match_rows(labels, n, dn, nrow(data), ref = ref)
      if (is.character(groups) && length(groups) == 1 && groups %in% names(data))
        title <- groups
    }
    v <- per_sample(groups, 'groups', data, idx, labels, n, ref = ref)
  }

  if (is.numeric(v) && !is.factor(v))
    return (list(f = NULL, values = as.double(v), numeric = TRUE, title = title))

  # A factor keeps its unused levels, for their colours.
  f <- if (is.factor(v)) v else sorted_factor(v)
  if (anyNA(f)) f <- addNA(f, ifany = TRUE)

  list(f = f, values = NULL, numeric = FALSE, title = title)
}


# Colours and symbols of the points, and of the legend. Returns list(col,
# pch (the points'), pal (one colour per level), used (which levels have
# samples), legend, legend_col, legend_pch). The legend has the used levels
# only.
ord_plot_look <- function (g, col, pch) {

  # No groups: the user's col and pch, as plot() takes them.
  if (is.null(g$f) && is.null(g$values))
    return (list(
      col = if (is.null(col)) graphics::par('fg') else col,
      pch = if (is.null(pch)) 1 else pch ))

  if (is.null(pch)) pch <- 16

  # A gradient for numeric groups, in 100 steps. Its legend shows a few
  # round values within the range.
  if (!is.null(g$values)) {
    v    <- g$values
    ramp <- if (is.null(col)) grDevices::hcl.colors(100, 'Viridis')
            else gradient_colors(col, 100L)
    if (!any(is.finite(v)))
      return (list(col = rep(PLOT_MUTED, length(v)), pch = pch, legend = NULL))
    rng  <- g$range %||% range(v[is.finite(v)])
    wide <- rng[2] > rng[1]
    step <- if (wide) (v - rng[1]) / (rng[2] - rng[1]) else v * 0 + 0.5
    pcol <- ramp[1 + round(99 * step)]
    pcol[is.na(pcol)] <- PLOT_MUTED
    at   <- rng[1]
    if (wide) {
      at <- pretty(rng, 4)
      at <- at[at >= rng[1] & at <= rng[2]]
      if (length(at) < 2) at <- rng
    }
    lcol <- ramp[1 + round(99 * (if (wide) (at - rng[1]) / (rng[2] - rng[1]) else 0.5))]
    return (list(
      col = pcol, pch = pch,
      legend = format(at, trim = TRUE), legend_col = lcol, legend_pch = pch[[1]] ))
  }

  lev <- levels(g$f)
  k   <- length(lev)
  pal <- if (is.null(col)) plot_palette(k)
         else if (!is.null(names(col)) && all(lev[!is.na(lev)] %in% names(col)))
           col[ifelse(is.na(lev), NA, lev)]
         else rep_len(col, k)
  pal[is.na(pal)] <- PLOT_MUTED
  pal <- unname(pal)

  used <- g$used %||% (tabulate(as.integer(g$f), k) > 0)
  lpch <- if (length(pch) == k) pch[used] else pch[[1]]
  list(
    col = pal[as.integer(g$f)], pch = if (length(pch) == k) pch[as.integer(g$f)] else pch,
    pal = pal, used = used, legend = ifelse(is.na(lev), 'NA', lev)[used],
    legend_col = pal[used], legend_pch = lpch )
}


#--------------------------------------------------
# Biplot scalings and links (see "Compositional biplots" in
# ?ord_plots).
#--------------------------------------------------

# The methods whose results take each kind of `scaling`: unweighted PCAs
# (scores U S, unit loadings V, eig = s^2 / (n - 1)), and vegan's methods,
# stored in its scaling 2.
ORD_PCA_FAMILY   <- c('pca', 'rpca', 'rpca_phylo')
ORD_VEGAN_FAMILY <- c('rda', 'cca', 'ca')


# Checks `scaling`: NULL, a name, or vegan's number. Returns NULL, or the
# canonical name: 'form' (vegan's 1, "sites"), 'covariance' (2, "species"),
# 'symmetric' (3) or 'contribution'.
ord_scaling_arg <- function (scaling) {

  if (is.null(scaling)) return (NULL)

  canon <- c(
    form = 'form', covariance = 'covariance', contribution = 'contribution',
    symmetric = 'symmetric', sites = 'form', species = 'covariance' )

  if (is.numeric(scaling) && length(scaling) == 1 && isTRUE(scaling %in% 1:3))
    return (c('form', 'covariance', 'symmetric')[[scaling]])

  if (is.character(scaling) && length(scaling) == 1 && !is.na(scaling)) {
    i <- pmatch(tolower(scaling), names(canon))
    if (!is.na(i)) return (canon[[i]])
  }

  stop_input(
    "`scaling` must be 'form', 'covariance', 'contribution' or 'symmetric', ",
    "or vegan's scaling 1, 2 or 3 ('sites', 'species' or 'symmetric').", arg = 'scaling' )
}
