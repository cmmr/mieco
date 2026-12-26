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
    conf_level = 0.95, hulls = FALSE, spiders = FALSE, fill = 0, arrows = NULL, ... ) {

  if (identical(type, c('scatter', 'rank', 'curve')) || identical(type, c('scatter', 'rank'))) type <- 'scatter'

  # The core draws the scatter (R/plot_core.r). The rest of this function is what
  # it replaces, for options(mieco.old_plots = TRUE), and the other plots.
  if (!identical(type, 'rank') && !identical(type, 'curve')) {
    own <- core_given(environment())
    own['type'] <- if (!identical(type, 'scatter')) list(type)
    if (core_draws(x, 'scatter', own)) return (core_plot(x, 'scatter', own))
  }
  args     <- list(...)
  att      <- attributes(x)
  # (In a panel, of the 10, those whose names have room: ord_loading_room().)
  few      <- missing(loadings) && plot_in_panel()
  loadings <- plot_count(loadings, 'loadings')
  kind     <- plot_ellipses_arg(ellipses, conf_level)
  hulls    <- plot_hulls_arg(hulls)
  spiders  <- plot_spiders_arg(spiders)
  fill     <- plot_fill_arg(fill)
  overlays <- kind != 'none' || hulls || !is.null(spiders)

  # ctf()'s trajectories, or rpca_joint()'s cross-validation error.
  if (identical(type, 'curve')) {
    if (is.data.frame(att$trajectories))
      return (ord_plot_trajectories(x, groups, data, axes, col, legend, args))
    return (ord_plot_cv(x, args))
  }

  # The rank plot of the loadings on axes[[1]], or else any other `type`
  # is plot.default()'s, such as type = "n".
  if (identical(type, 'rank')) {
    if (!is.null(arrows))
      stop_input('`arrows` are drawn over the samples, not in a rank plot.', arg = 'arrows')
    if (overlays)
      stop_input('`ellipses`, `hulls` and `spiders` are drawn around samples, not in a rank plot.', arg = 'ellipses')
    if (!is.numeric(axes) || length(axes) < 1L)
      stop_input('`axes` must be an axis number.', arg = 'axes')
    pos <- plot_legend_pos(legend)
    ord_plot_rank(x, axes, loadings, args, numerator, denominator, pos)
    return (invisible(x))
  }
  side <- plot_legend_side(legend)
  rank_only(type, numerator, denominator)
  if (!identical(type, 'scatter')) args$type <- type
  for (arg in c('biplot', 'centroids', 'target'))
    if (!isTRUE(get(arg)) && !isFALSE(get(arg)))
      stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)

  if (ncol(x) > 1) axes <- plot_axes(axes, ncol(x))
  else if (ncol(x) == 0) stop_input('`x` has no axes to plot.', arg = 'x')
  ord_scaling_arg(scaling)
  xy   <- unclass(x)
  attributes(xy) <- att[c('dim', 'dimnames')]

  g    <- ord_plot_groups(x, groups, data)
  look <- ord_plot_look(g, col, pch)
  test <- ord_plot_test(x, look, pch)
  look <- test$look
  # The legend, outside the plot: of the groups, or of a gradient's values.
  # (In a panel of a split result's figure, the figure's: NULL here.) The
  # strips of one axis name their groups themselves.
  lay  <- if (!is.null(g$f) && ncol(x) > 1 || !is.null(g$values))
    plot_legend_layout(side, look$legend, g$title)
  if (!is.null(lay)) lay$keys <- list(col = look$legend_col, pch = look$legend_pch)
  lay  <- panel_legend(lay)

  main <- plot_title(x, ord_method_name(att$method))
  sub  <- ord_subtitle(x)
  cap  <- plot_join_notes(c(ord_caption(x), test$caption))
  labs <- ord_axis_labels(x)

  # The weights of the samples (cca(), ca() and dca(): their shares of the
  # total), for the centres and covariances of groups, as in vegan.
  w <- ord_plot_weights(x, kind, spiders)


  #--------------------------------------------------
  # One axis: a strip chart, one strip per group.
  #--------------------------------------------------
  if (ncol(x) == 1) {
    strip <- if (is.null(g$f)) rep(1L, nrow(x)) else match(as.integer(g$f), which(look$used))
    ov    <- plot_overlays(
      matrix(xy[, 1], ncol = 1L), g, look, col, kind, conf_level, hulls, spiders, w )
    at    <- if (is.null(g$f)) c(all = 1L) else
      stats::setNames(match(match(names(ov), levels(g$f)), which(look$used)), names(ov))
    cap   <- plot_join_notes(c(cap, plot_overlay_caption(
      kind, conf_level, hulls, spiders, !is.null(w), 'intervals')))
    plot_do(
      graphics::plot.default, c(list(strip, xy[, 1]), args),
      list(
        col = look$col, pch = look$pch, xaxt = if (is.null(g$f)) 'n' else 's',
        xlim = c(0.5, max(strip, 1L) + 0.5),
        ylim = range(c(xy[, 1], plot_overlay_xy(ov)), finite = TRUE),
        main = main, sub = sub, caption = cap, xlab = '', ylab = labs[[1]] ),
      xcat = if (!is.null(g$f)) list(at = seq_along(look$legend), labels = look$legend),
      frame = TRUE,
      right  = if (!is.null(g$values) && identical(lay$side, 'right')) lay$w else 0,
      bottom = if (!is.null(g$values) && identical(lay$side, 'bottom')) lay$h else 0 )
    plot_overlay_strips(ov, xy[, 1], at, fill)
    if (!is.null(g$values)) plot_legend_outside(lay)
    return (invisible(x))
  }


  #--------------------------------------------------
  # Two axes: the samples, then the overlays.
  #--------------------------------------------------
  # The samples and features in the chosen scaling (see
  # ord_plot_scaling()): `load` holds the features to draw, in the plot's
  # coordinates.
  sc   <- ord_plot_scaling(x, axes, scaling, loadings, links, arrows)
  pts  <- sc$rows
  load <- sc$cols
  ov   <- plot_overlays(pts, g, look, col, kind, conf_level, hulls, spiders, w)
  sub  <- plot_join_notes(c(sub, sc$sub))
  tl   <- if (sc$style == 'arrows' && !is.null(load) && nrow(load)) ord_plot_table_lty(x, rownames(load))
  cap  <- plot_join_notes(c(cap, sc$caption, tl$caption, plot_overlay_caption(
    kind, conf_level, hulls, spiders, !is.null(w))))

  arr_con  <- if (biplot) ord_plot_biplot(att$biplot, axes, if (centroids) att$centroids)
  cen      <- if (centroids && !is.null(att$centroids) && nrow(att$centroids))
    sweep(att$centroids[, axes, drop = FALSE], 2, sc$row_mul, '*')
  tgt      <- if (target && !is.null(att$target))
    att$target[, axes, drop = FALSE]
  if (!is.null(arr_con)) arr_con <- sweep(arr_con, 2, sc$row_mul, '*')

  # The plot holds the samples, centroids, Procrustes targets, and the
  # features drawn where they are (species scores, and the rays of the
  # covariance and contribution biplots).
  all_xy <- rbind(
    pts, cen, tgt,
    if (sc$style == 'points') load,
    if (sc$style == 'rays') load * 1.1,    # with room for the labels
    plot_overlay_xy(ov) )
  yl <- range(all_xy[, 2], finite = TRUE)
  # In a small panel, names above the highest points would reach its title.
  if (plot_in_panel() && (NROW(cen) || NROW(load) || NROW(arr_con))) yl[[2]] <- yl[[2]] + 0.12 * diff(yl)

  # Fills go under the points: set up the plot, fill, then draw them.
  under <- fill > 0 && !'type' %in% names(args) &&
    any(vapply(ov, function (o) !is.null(o$ellipse) || NROW(o$hull) >= 3L, TRUE))

  plot_do(
    graphics::plot.default, c(list(pts[, 1], pts[, 2]), args, if (under) list(type = 'n')),
    list(
      col = look$col, pch = look$pch, asp = 1, main = main, sub = sub,
      caption = cap, xlab = labs[[axes[[1]]]], ylab = labs[[axes[[2]]]],
      xlim = range(all_xy[, 1], finite = TRUE), ylim = yl ),
    frame  = TRUE,
    right  = if (identical(lay$side, 'right')) lay$w else 0,
    bottom = if (identical(lay$side, 'bottom')) lay$h else 0 )

  if (under) {
    plot_overlay_fills(ov, fill)
    # (`args` has neither `col` nor `pch`, which are this function's own.)
    do.call(graphics::points, c(
      list(pts[, 1], pts[, 2], col = look$col, pch = look$pch), args[intersect(names(args), c('cex', 'lwd', 'bg'))] ))
  }
  else if (fill > 0) {
    plot_overlay_fills(ov, fill)
  }

  if (!is.null(tgt))
    ord_plot_target(pts, tgt)

  plot_overlay_lines(ov, pts)

  ext <- plot_arrow_ext(pts)

  # The names, each clear of the others: the centroids' first, then the
  # constraints', then the features', where these leave room.
  pl_cen <- pl_con <- NULL
  if (!is.null(cen)) {
    lc     <- ord_centroid_labels(rownames(cen), g, look, ord_formula_vars(x))
    pl_cen <- plot_place_labels(cen[, 1], cen[, 2], lc$labels, font = 2)
  }
  taken <- if (!is.null(cen)) rbind(pl_cen$boxes, plot_mark_boxes(cen[, 1], cen[, 2]))
  if (!is.null(arr_con) && nrow(arr_con)) {
    arr_con <- arr_con * plot_arrow_mul(arr_con, ext)
    arr_con <- arr_con[plot_arrow_keep(0, 0, arr_con[, 1], arr_con[, 2]), , drop = FALSE]
    pl_con  <- plot_place_labels(arr_con[, 1], arr_con[, 2], rownames(arr_con), 0.8, tips = TRUE, taken = taken)
  }
  taken <- rbind(taken, pl_con$boxes)

  if (!is.null(load) && nrow(load))
    ord_plot_loadings(load, sc, if (is.null(tl)) 1 else tl$lty, taken, few)

  if (!is.null(sc$links))
    ord_plot_links(load, sc$links)

  if (!is.null(pl_con)) {
    if (nrow(arr_con)) graphics::arrows(0, 0, arr_con[, 1], arr_con[, 2], length = 0.08, col = PLOT_HIGHLIGHT)
    plot_draw_placed(pl_con, PLOT_HIGHLIGHT)
  }
  if (!is.null(pl_cen)) {
    graphics::points(cen[, 1], cen[, 2], pch = 3, col = lc$col, cex = 1.2, lwd = 2)
    plot_draw_placed(pl_cen, lc$col)
  }

  plot_legend_outside(lay)

  invisible(x)
}



# The test samples of an rpca_joint() result (attribute `test`): drawn as
# triangles (open, or filled with groups) unless `pch` is given, with a
# caption. Returns list(look, caption).
ord_plot_test <- function (x, look, pch) {
  test <- attr(x, 'test', exact = TRUE)
  if (!is.logical(test) || length(test) != nrow(x) || !any(test, na.rm = TRUE) || !is.null(pch))
    return (list(look = look))
  p <- rep_len(look$pch, nrow(x))
  p[test & p == 1]  <- 2
  p[test & p == 16] <- 17
  look$pch <- p
  list(look = look, caption = sprintf(
    'Triangles: the %d test samples, projected on a scale of their own', sum(test)))
}


# The line types of the arrows of the loadings `rows` of an ordination
# whose loadings carry a `table` attribute (rpca_joint(): the table of each
# feature), one per table, and the caption that names them (the legend
# outside the plot is the samples'). NULL when there is one table or none,
# or when `rows` aren't the loadings (`arrows`). Returns list(lty, caption).
ORD_TABLE_LTY <- c('solid', 'dashed', 'dotted', 'dotdash', 'longdash', 'twodash')
ord_plot_table_lty <- function (x, rows) {
  ld  <- attr(x, 'loadings', exact = TRUE)
  tab <- attr(ld, 'table', exact = TRUE)
  if (!is.factor(tab) || nlevels(tab) < 2L || length(tab) != NROW(ld)) return (NULL)
  i <- match(rows, rownames(ld))
  if (anyNA(i)) return (NULL)
  t <- as.integer(tab)[i]
  lty <- ORD_TABLE_LTY[(t - 1L) %% length(ORD_TABLE_LTY) + 1L]
  u <- sort(unique(t))
  list(lty = lty, caption = paste0(
    'Arrows: ', paste0(levels(tab)[u], ' (', ORD_TABLE_LTY[(u - 1L) %% length(ORD_TABLE_LTY) + 1L], ')', collapse = ', ')))
}


# The trajectories of a ctf() result's subjects on component axes[[1]]:
# each subject's samples against their states, joined in state order,
# coloured by `groups` (one value per subject, or per sample: see
# ctf_subject_groups()).
ord_plot_trajectories <- function (x, groups, data, axes, col, legend, args) {

  tr  <- attr(x, 'trajectories', exact = TRUE)
  sl  <- attr(x, 'state_loadings', exact = TRUE)
  pcs <- colnames(sl)
  if (!is.numeric(axes) || length(axes) < 1L || !is.finite(axes[[1]]) ||
      !axes[[1]] %in% seq_along(pcs))
    stop_input(sprintf('`axes` must be a component number from 1 to %d.', length(pcs)), arg = 'axes')
  pc <- pcs[[axes[[1]]]]

  side <- plot_legend_side(legend)
  g    <- ord_plot_groups(x, groups, data)
  look <- ord_plot_look(g, col, NULL)
  lay  <- if (!is.null(g$f) || !is.null(g$values))
    plot_legend_layout(side, look$legend, g$title)

  lev  <- rownames(sl)
  num  <- is.numeric(tr$state) && !is.factor(tr$state)
  xs   <- if (num) as.double(tr$state) else match(as.character(tr$state), lev)
  ys   <- tr[[pc]]
  si   <- match(as.character(tr$subject), rownames(x))
  cols <- rep_len(look$col, nrow(x))[si]

  plot_do(
    graphics::plot.default, c(list(xs, ys), args),
    list(
      type = 'n', las = 1,
      main = sub('Compositional Tensor Factorization', 'CTF Subject Trajectories',
                 plot_title(x, 'CTF Subject Trajectories'), fixed = TRUE),
      caption = sprintf(
        'One line per subject (%d), through its samples in order of state; component %s of the factorization, not the biplot\'s axis',
        nrow(x), pc ),
      xlab = 'State', ylab = sprintf('%s trajectory', pc) ),
    xcat  = if (!num) list(at = seq_along(lev), labels = lev),
    frame = TRUE,
    right  = if (identical(lay$side, 'right')) lay$w else 0,
    bottom = if (identical(lay$side, 'bottom')) lay$h else 0 )

  for (s in unique(si)) {
    w <- which(si == s)
    w <- w[order(xs[w])]
    graphics::lines(xs[w], ys[w], col = cols[w[[1]]])
  }
  graphics::points(xs, ys, col = cols, pch = 16, cex = 0.7)
  plot_legend_outside(lay, look$legend_col, look$legend_pch)

  invisible(x)
}


# The curve of rpca_joint()'s cross-validation error (attribute
# `cv_error`): its mean over the tables after each iteration, with bars of
# one standard deviation.
ord_plot_cv <- function (x, args) {

  cv <- attr(x, 'cv_error', exact = TRUE)
  if (!is.data.frame(cv) || !nrow(cv))
    stop_input('plot_curve() draws the cross-validation error of rpca_joint(); this ordination has none.', arg = 'x')
  if (!any(is.finite(cv$mean)))
    stop_input('There were no test samples, so there is no cross-validation error to draw.', arg = 'x')

  it <- cv$iteration
  lo <- cv$mean - ifelse(is.na(cv$sd), 0, cv$sd)
  hi <- cv$mean + ifelse(is.na(cv$sd), 0, cv$sd)
  nt <- nlevels(attr(attr(x, 'loadings', exact = TRUE), 'table', exact = TRUE))
  last <- utils::tail(which(is.finite(cv$mean)), 1L)

  plot_do(
    graphics::plot.default, c(list(it, cv$mean), args),
    list(
      type = 'b', pch = 16, xaxt = 'n', las = 1,
      ylim = range(c(lo, hi), finite = TRUE),
      main = sprintf('Cross-validation error of %s', plot_title(x, 'Joint-RPCA')),
      sub  = sprintf('After iteration %d: %s', it[[last]], plot_num(cv$mean[[last]])),
      caption = paste0(
        'Root mean squared error of the test samples\' reconstruction',
        if (nt > 1L) sprintf(', mean over %d tables with bars of 1 SD', nt), '; ',
        sum(attr(x, 'test', exact = TRUE)), ' test samples, ', ncol(x), ' axes'),
      xlab = 'Iteration', ylab = 'Cross-validation error' ))

  if (plot_x_axis(args)) graphics::axis(1, at = it)
  if (nt > 1L) {
    ok <- is.finite(lo) & is.finite(hi) & hi > lo
    if (any(ok))
      graphics::arrows(it[ok], lo[ok], it[ok], hi[ok], angle = 90, code = 3, length = 0.04, col = PLOT_MUTED)
  }

  invisible(x)
}



# The `arrows` of an ordination plot, from ord_biplot()
# (or any numeric matrix of features by axes): the columns of the plotted
# `axes` of `x`, by name (by position when `arrows` has no column names),
# with a row name for each feature, and without rows that aren't finite.
ord_plot_arrows <- function (arrows, x, axes) {
  a  <- arrows
  if (is.data.frame(a) && all(vapply(a, is.numeric, logical(1)))) a <- as.matrix(a)
  if (!is.matrix(a) || !is.numeric(a) || nrow(a) == 0L)
    stop_input(
      '`arrows` must be the result of ord_biplot() for ',
      'this ordination: a numeric matrix of features by axes.', arg = 'arrows' )
  cn <- colnames(x)[axes]
  if (!is.null(colnames(a))) {
    miss <- setdiff(cn, colnames(a))
    if (length(miss))
      stop_input(
        '`arrows` has no column for the axes ', name_list(miss), ': give ',
        'ord_biplot() this ordination, with those axes.', arg = 'arrows' )
    a <- a[, cn, drop = FALSE]
  }
  else {
    if (ncol(a) < max(axes))
      stop_input('`arrows` must have a column for each axis of the ordination.', arg = 'arrows')
    a <- a[, axes, drop = FALSE]
  }
  rn <- rownames(a)
  a  <- unclass(a)
  attributes(a) <- list(dim = dim(a), dimnames = list(rn, cn))
  if (is.null(rownames(a))) rownames(a) <- as.character(seq_len(nrow(a)))
  a[rowSums(!is.finite(a)) == 0L, , drop = FALSE]
}


# The samples' weights for the overlays: the `weights` attribute (cca()'s
# and ca()'s), when it is valid and an ellipse of the moment kinds or a
# spider uses it, else NULL.
ord_plot_weights <- function (x, kind, spiders) {
  w <- attr(x, 'weights', exact = TRUE)
  if (!kind %in% c('confidence', 'prediction', 'data', 'sd', 'se') && is.null(spiders))
    return (NULL)
  if (!is.numeric(w) || length(w) != nrow(x) || !all(is.finite(w)) || any(w <= 0))
    return (NULL)
  as.vector(w)
}


# The group overlays of an ordination plot: the ellipses, hulls and spiders
# that plot(x, groups, data, ..., ellipses =, conf_level =, hulls =,
# spiders =) draws, in the plot's coordinates (`axes`, `scaling`). For the
# tests. See plot_overlays().
ord_overlays <- function (
    x, groups = NULL, data = NULL, axes = c(1, 2), scaling = NULL,
    ellipses = 'none', conf_level = 0.95, hulls = FALSE, spiders = FALSE ) {
  kind    <- plot_ellipses_arg(ellipses, conf_level)
  hulls   <- plot_hulls_arg(hulls)
  spiders <- plot_spiders_arg(spiders)
  g       <- ord_plot_groups(x, groups, data)
  look    <- ord_plot_look(g, NULL, NULL)
  Z       <- if (ncol(x) == 1) matrix(unclass(x)[, 1], ncol = 1L)
             else ord_plot_scaling(x, plot_axes(axes, ncol(x)), scaling, 0)$rows
  plot_overlays(Z, g, look, NULL, kind, conf_level, hulls, spiders, ord_plot_weights(x, kind, spiders))
}


# Marks each centroid with a cross, and labels it (see
# ord_centroid_labels()), the labels spread so that none covers another.
# The labels and colours of centroids named `nms`. The centroids of the
# plotted groups are labelled with the group and coloured as its samples:
# those of plsda() and oplsda() (named by group), and those of a
# constrained ordination's factor when `groups` names the same column of
# `data` (named by the column and the level pasted together, as in vegan).
# Others are shown as "variable = level" when they start with one of the
# formula's variables `vars` (the longest that fits), else as term_label()
# shows them. Returns list(labels, col).
ord_centroid_labels <- function (nms, g, look, vars = NULL) {

  lab  <- nms
  col  <- rep(PLOT_HIGHLIGHT, length(nms))
  done <- rep(FALSE, length(nms))

  if (!is.null(g$f)) {
    lev <- levels(g$f)
    i   <- match(lab, lev)
    if (!is.null(g$title) && all(is.na(i)))
      i <- match(lab, paste0(g$title, lev))
    if (!is.null(g$title) && all(is.na(i)))
      i <- match(lab, paste0('`', g$title, '`', lev))
    done     <- !is.na(i)
    lab[done] <- lev[i[done]]
    col[done] <- look$pal[i[done]]
  }

  for (v in vars[order(-nchar(vars))]) {
    i <- which(!done & startsWith(lab, v) & nchar(lab) > nchar(v))
    lab[i]  <- paste(v, '=', substring(lab[i], nchar(v) + 1L))
    done[i] <- TRUE
  }

  list(labels = term_label(lab), col = col)
}


# The variables of the formula a constrained ordination `x` was fit with,
# from its history, or NULL.
ord_formula_vars <- function (x) {
  for (h in rev(attr(x, '.mieco', exact = TRUE)$history)) {
    f <- h$args$formula
    # Text without "~" that doesn't parse is a column's name, as `groups`
    # ("Body Site").
    if (is.character(f) && length(f) == 1L) {
      v <- tryCatch(all.vars(str2lang(f)), error = function (e) NULL)
      return (if (is.null(v) && !grepl('~', f, fixed = TRUE)) f else v)
    }
  }
  NULL
}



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


# Axis labels: the column names, with each axis's percentage of the variance
# (`prop`) when known.
ord_axis_labels <- function (x) {
  labs <- colnames(x)
  if (is.null(labs)) labs <- paste('Axis', seq_len(ncol(x)))
  prop <- attr(x, 'prop', exact = TRUE)
  if (length(prop) == length(labs)) {
    ok <- !is.na(prop)
    labs[ok] <- sprintf('%s (%s%%)', labs[ok], format(round(100 * prop[ok], 1), nsmall = 1, trim = TRUE))
  }
  labs
}


# The subtitle: how well the method fit, from attributes; NULL for
# methods that measure no fit.
ord_subtitle <- function (x) {

  a <- function (nm) attr(x, nm, exact = TRUE)

  method <- a('method')
  if (!is.character(method) || length(method) != 1L || is.na(method)) return (NULL)

  switch(
    method,

    mds   = ,
    phate = ,
    nmds  = sprintf('Stress = %s', plot_num(a('stress'))),

    tsne = sprintf('KL divergence = %s', plot_num(a('kl_divergence'))),

    dbrda    = ,
    capscale = ,
    rda      = ,
    cca      = if (length(a('constrained_eig')))
      sprintf(
        'R-squared = %s, adj. R-squared = %s',
        plot_num(a('r_squared')), plot_num(a('adj_r_squared')) ),

    dca = sprintf('Gradient lengths = %s SD', ord_lengths(a('axis_lengths'))),

    oplsda = sprintf('R2X = %s, R2Y = %s', plot_num(a('r2x')), plot_num(a('r2y'))),

    procrustes = sprintf(
      'Procrustes sum of squares = %s%s', plot_num(a('ss')),
      if (isTRUE(a('symmetric'))) ' (symmetric)' else '' ),

    coinertia = if (!is.null(a('rv'))) sprintf('RV = %s', plot_num(a('rv'))),

    NULL )
}


# The caption's note of the method's settings, from attributes; NULL for
# methods with none to note.
ord_caption <- function (x) {

  a <- function (nm) attr(x, nm, exact = TRUE)

  method <- a('method')
  if (!is.character(method) || length(method) != 1L || is.na(method)) return (NULL)

  switch(
    method,

    pcoa = if (!is.null(a('correction')) && !identical(a('correction'), 'none'))
      sprintf('%s correction, constant %s', plot_cap(a('correction')), plot_num(a('constant'))),

    dca = if (!is.null(a('downweights'))) 'Rare features downweighted',

    # plot_scatter() of a coinertia() result (plot_mieco_coinertia()).
    coinertia = if (!is.null(a('target')))
      'Arrows: from each sample\'s place in the first table to its place in the second, at unit variance'
    else if (isTRUE(a('unit_variance')))
      'Each sample\'s place in the first table, at unit variance',

    isomap = if (!is.null(a('radius')) && !is.na(a('radius')))
      sprintf('Neighbours within a radius of %s', plot_num(a('radius')))
    else if (!is.null(a('n_neighbors')))
      sprintf('%d nearest neighbours', a('n_neighbors')),

    tsne = if (!is.null(a('perplexity'))) sprintf('Perplexity = %s', plot_num(a('perplexity'))),

    largevis = if (!is.null(a('perplexity')))
      sprintf('Perplexity = %s, %d nearest neighbours', plot_num(a('perplexity')), a('n_neighbors')),

    umap = if (!is.null(a('n_neighbors')))
      sprintf('%d nearest neighbours', a('n_neighbors')),

    pacmap = if (!is.null(a('n_neighbors')))
      sprintf(
        '%d nearest neighbours, %d mid-near and %d further pairs',
        a('n_neighbors'), a('n_mid_near'), a('n_further') ),

    phate = if (!is.null(a('n_neighbors')))
      sprintf(
        '%d nearest neighbours, decay %s, %s diffusion steps',
        a('n_neighbors'), plot_num(a('decay')), a('t') ),

    NULL )
}



# The samples' groups, from `groups` and `data` (by per_sample()'s rule), or
# else from the `groups` attribute. Returns list(f = a factor (with NA as a
# level, if any), or NULL; values = numeric values, for a gradient, or NULL;
# numeric; title = the legend's title, or NULL).
ord_plot_groups <- function (x, groups, data) {
  sg <- ctf_subject_groups(x, groups, data)
  if (!is.null(sg)) { groups <- sg; data <- NULL }
  draw_groups(nrow(x), rownames(x), groups, data, attr(x, 'groups', exact = TRUE))
}


# The arguments of plot_mieco_ord() for the panels of the split ordination
# `x` (plot_split()): each level's samples' part of what the user gives for
# all of them, with one colour for each group in every panel.
split_args_mieco_ord <- function (x, levels, args) {

  info <- split_info(x)
  nms  <- split_names(info)
  fits <- attr(x, 'fits', exact = TRUE)
  ids  <- as.character(levels)
  ok   <- info$levels$tested[levels]
  smp  <- info$samples
  labs <- names(smp)
  each <- stats::setNames(rep(list(list()), length(ids)), ids)

  # Each level's rows among all the samples, in its ordination's order.
  rows <- split_sample_rows(x, levels, rownames)

  g <- split_ord_groups(x, args$groups, args$data, rows)
  for (i in names(g)) each[[i]]$groups <- g[[i]]

  # `col`, ... with a value per sample, as plot() takes them.
  for (nm in intersect(c('col', 'pch', 'cex', 'bg', 'lwd'), names(args))) {
    v <- args[[nm]]
    if (length(g) || length(smp) < 2L || length(v) != length(smp)) next
    for (i in names(rows)) each[[i]][[nm]] <- v[rows[[i]]]
    args[[nm]] <- NULL
  }

  if (!is.null(args$arrows)) {
    if (!is_mieco(args$arrows, 'split'))
      stop_input(
        '`arrows` must be the result of ord_biplot() for this split ordination: ',
        'arrows for the axes of each level.', arg = 'arrows' )
    own <- attr(args$arrows, 'fits', exact = TRUE)
    for (i in ids) each[[i]]['arrows'] <- list(own[[nms[[as.integer(i)]]]])
  }

  # (Of one axis each, every level is drawn as strips.)
  k <- rep(NA_integer_, length(nms))
  k[levels[ok]] <- vapply(fits[nms[levels[ok]]], ncol, 0L)
  list(
    args = args[!names(args) %in% c('groups', 'data')], each = each,
    skip = if (any(k > 1L, na.rm = TRUE)) split_few_axes(k, info, args$axes) )
}


# Each of `levels`' rows among all the samples of the split result `x`, in the
# order of its own result, whose samples ids(fit) names: a list named by the
# levels' numbers, without those that have no result.
split_sample_rows <- function (x, levels, ids) {
  info <- split_info(x)
  nms  <- split_names(info)
  fits <- attr(x, 'fits', exact = TRUE)
  labs <- names(info$samples)
  ok   <- levels[info$levels$tested[levels]]
  rows <- lapply(ok, function (i) {
    own <- ids(fits[[nms[[i]]]])
    if (!is.null(labs) && !is.null(own)) match(own, labs) else which(info$samples %in% nms[[i]])
  })
  stats::setNames(rows, as.character(ok))
}


# The arguments of the panels of a plot that colours samples by `groups` (and
# `data`), given for all of them: each level's own part, with one colour for
# each group in every panel (plot_split()). `ids`: as split_sample_rows()'s.
split_group_args <- function (x, levels, args, ids) {
  if (is.null(args$groups)) return (list(args = args))
  g <- split_ord_groups(x, args$groups, args$data, split_sample_rows(x, levels, ids))
  # (These plots take numbers as groups.)
  v <- sort(unique(unlist(lapply(g, `[[`, 'values'))))
  if (length(v)) g <- lapply(g, function (h) {
    h$f      <- factor(h$values, levels = v)
    h$values <- h$used <- NULL
    h
  })
  list(args = args[!names(args) %in% c('groups', 'data')], each = lapply(g, function (v) list(groups = v)))
}

split_args_mieco_rarefaction_curve <- function (x, levels, args) split_group_args(x, levels, args, function (f) names(attr(f, 'totals', exact = TRUE)))
split_args_mieco_cohesion          <- function (x, levels, args) split_group_args(x, levels, args, function (f) f$sample)
split_args_mieco_beta_partition    <- function (x, levels, args) split_group_args(x, levels, args, function (f) attr(f[[3L]], 'Labels', exact = TRUE))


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


# The groups of the samples of each level (`rows`, their places among all
# the samples) of the split ordination `x`, as draw_groups() reads them for
# all: with every group's level and which are drawn in any panel (`used`),
# or the range of all the numbers (`range`). An empty list without groups.
split_ord_groups <- function (x, groups, data, rows) {

  info <- split_info(x)
  smp  <- info$samples
  labs <- names(smp)

  if (is.null(groups)) {
    # The method's own: capda()'s, lda()'s, ...
    own <- lapply(attr(x, 'fits', exact = TRUE), attr, 'groups', exact = TRUE)
    own <- Filter(is.factor, own)
    if (!length(own)) return (list())
    v <- rep(NA_character_, length(smp))
    nms <- split_names(info)
    for (i in names(rows)) v[rows[[i]]] <- as.character(own[[nms[[as.integer(i)]]]])
    all <- list(f = factor(v, panel_union(lapply(own, levels), info$orders)), values = NULL, numeric = FALSE, title = NULL)
  }
  else {
    # For every sample there was; else for those the analysis used.
    all <- tryCatch(draw_groups(length(smp), labs, groups, data), mieco_input_error = identity)
    if (inherits(all, 'error')) {
      kept <- which(!is.na(smp))
      if (length(kept) == length(smp)) stop(all)
      got <- tryCatch(draw_groups(length(kept), labs[kept], groups, data), mieco_input_error = function (e) stop(all))
      all <- got
      at  <- match(seq_along(smp), kept)
      all$f      <- got$f[at]
      all$values <- got$values[at]
    }
  }

  drawn <- unlist(rows, use.names = FALSE)
  if (!is.null(all$f)) {
    all$used <- tabulate(as.integer(all$f)[drawn], nlevels(all$f)) > 0L
  }
  else {
    v <- all$values[drawn]
    if (any(is.finite(v))) all$range <- range(v[is.finite(v)])
  }
  lapply(rows, function (r) {
    g <- all
    g$f      <- all$f[r]
    g$values <- all$values[r]
    structure(g, class = 'mieco_draw_groups')
  })
}


# The groups of a ctf() result's subjects (its rows) given per sample:
# `groups` with a value per sample of its trajectories (by name, or in
# their order), or a column of `data` whose rows are those samples. Each
# subject takes its first sample's value. NULL when `groups` is not per
# sample (or not of a ctf() result): draw_groups() then reads it per
# subject.
ctf_subject_groups <- function (x, groups, data) {
  tr <- attr(x, 'trajectories', exact = TRUE)
  if (!is.data.frame(tr) || is.null(groups)) return (NULL)
  subj <- rownames(x)
  smp  <- as.character(tr$sample)
  n    <- length(smp)
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data)) return (NULL)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data)
    if (is.null(rn) || all(subj %in% rn) || !all(smp %in% rn)) return (NULL)
    v <- per_sample(groups, 'groups', data, match(smp, rn), smp, n, ref = '`x`')
  }
  else {
    if (!is.atomic(groups) || !is.null(dim(groups)) || length(groups) != n || n == nrow(x))
      return (NULL)
    nms <- names(groups)
    if (!is.null(nms) && all(subj %in% nms)) return (NULL)
    v <- if (!is.null(nms) && all(smp %in% nms)) groups[smp] else groups
  }
  v <- v[match(subj, as.character(tr$subject))]
  names(v) <- subj
  v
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



# The constraints' arrows on the plotted axes, leaving out those of factor
# levels when their centroids are drawn (vegan names both alike), or NULL.
ord_plot_biplot <- function (bp, axes, cen) {
  if (is.null(bp) || !is.matrix(bp) || nrow(bp) == 0 || ncol(bp) < max(axes))
    return (NULL)
  a <- bp[, axes, drop = FALSE]
  if (!is.null(cen))
    a <- a[!(rownames(a) %in% rownames(cen) |
             gsub('`', '', rownames(a), fixed = TRUE) %in% rownames(cen)), , drop = FALSE]
  rownames(a) <- term_label(rownames(a))
  a
}


# procrustes(): an arrow from each sample to its place in the target (if
# far enough away to draw one).
ord_plot_target <- function (pts, tgt) {
  keep <- plot_arrow_keep(pts[, 1], pts[, 2], tgt[, 1], tgt[, 2])
  if (any(keep))
    graphics::arrows(
      pts[keep, 1], pts[keep, 2], tgt[keep, 1], tgt[keep, 2],
      length = 0.05, col = PLOT_MUTED )
  invisible()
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


# The samples and features of a biplot on `axes` in the chosen `scaling`,
# with the `n_load` features to draw and the pairs of `links`. Returns
# list(
#   rows     = the samples' coordinates,
#   cols     = the features to draw, in the plot's coordinates (times
#              `mult`), or NULL,
#   mult     = the multiplier of `cols` (1 when drawn where they are),
#   style    = 'arrows' (scaled to fit), 'rays' (from the origin, where they
#              are) or 'points' (species scores),
#   col      = each drawn feature's colour, label = whether it is labelled,
#   row_mul  = the per-axis multiplier of the rows (for centroids and
#              constraints), col_mul = the same for the features,
#   sub      = the subtitle's part (the plane's share of the variance),
#              or NULL,
#   caption  = the caption's part (the scaling), or NULL,
#   scaling  = the canonical scaling,
#   links    = NULL, or a data frame of the drawn links: `from` and `to`
#              (rows of `cols`) and `length` (planar) ).
#
# For pca(), rpca() and rpca_phylo(), with S the scores, V the unit
# loadings and l = sqrt(eig) on `axes`:
#   'form':         rows S,     cols V, times a factor that fits them in;
#   'covariance':   rows S / l, cols V l (true coordinates);
#   'contribution': rows S,     cols V, times a round factor (1, 2 or 5
#                   times a power of 10).
# so that rows %*% t(cols) / mult = S %*% t(V) in each. For rda(), cca()
# and ca(), stored in vegan's scaling 2, with f = sqrt(eig / trace) for rda
# and sqrt(eig) for cca and ca, vegan's scaling 1 multiplies the sites
# (and centroids and constraints) by f and the species by 1 / f, and its
# scaling 3 by sqrt(f) and 1 / sqrt(f).
ord_plot_scaling <- function (x, axes, scaling = NULL, n_load = 10, links = NULL, arrows = NULL) {

  att    <- attributes(x)
  method <- as.character(att$method)
  s      <- ord_scaling_arg(scaling)
  given  <- !is.null(s)
  pca_f  <- length(method) == 1 && method %in% ORD_PCA_FAMILY
  veg_f  <- length(method) == 1 && method %in% ORD_VEGAN_FAMILY

  if (given && !pca_f && !veg_f)
    stop_input(
      '`scaling` applies to the results of pca(), rpca(), rpca_phylo(), rda(), ',
      'cca() and ca(), not ', if (length(method) == 1) paste0(method, '()') else 'this one', '.', arg = 'scaling' )
  if (pca_f && identical(s, 'symmetric'))
    stop_input(
      "`scaling = 'symmetric'` (vegan's 3) is for rda(), cca() and ca(). ",
      "A ", method, "() biplot takes 'form', 'covariance' or 'contribution'.", arg = 'scaling' )
  if (veg_f && identical(s, 'contribution'))
    stop_input(
      "`scaling = 'contribution'` is for pca(), rpca() and rpca_phylo(). ",
      "An ", method, "() result takes vegan's scaling 1, 2 or 3.", arg = 'scaling' )
  if (!is.null(links) && !is.null(arrows))
    stop_input('`links` join the loadings, which `arrows` replace: give one or the other.', arg = 'links')
  if (!is.null(links)) {
    if (!pca_f)
      stop_input('`links` are drawn only for the results of pca(), rpca() and rpca_phylo().', arg = 'links')
    if (!identical(s, 'covariance'))
      stop_input(
        "`links` needs `scaling = 'covariance'`: only there do link lengths ",
        "approximate the standard deviations of log ratios.", arg = 'links' )
  }

  # What the result holds is vegan's scaling 2, or else a form biplot.
  if (!given) s <- if (veg_f) 'covariance' else 'form'

  xy <- unclass(x)
  attributes(xy) <- att[c('dim', 'dimnames')]
  rows <- xy[, axes, drop = FALSE]
  eig  <- att$eig[axes]

  # Per-axis multipliers of the rows and of the features.
  rmul <- cmul <- c(1, 1)
  if (veg_f) {
    f    <- sqrt(if (method == 'rda') eig / att$trace else eig)
    rmul <- switch(s, form = f, covariance = c(1, 1), symmetric = sqrt(f))
    cmul <- 1 / rmul
  }
  else if (pca_f && s == 'covariance') {
    rmul <- 1 / sqrt(eig)
    cmul <- sqrt(eig)
  }
  rows <- sweep(rows, 2, rmul, '*')

  style <- if (!is.null(arrows)) 'arrows'
           else if ((veg_f && method != 'rda') || identical(method, 'dca')) 'points'
           else if (pca_f && s != 'form') 'rays'
           else 'arrows'

  # The features: those furthest from the origin (or, for 'contribution',
  # those contributing most to the plane), and those that `links` names.
  load <- att$loadings
  if (is.null(load) || !is.matrix(load) || nrow(load) == 0 || ncol(load) < max(axes))
    load <- NULL
  # Arrows given (ord_biplot()): slopes per unit of each axis as stored,
  # so per unit of the axis as drawn, divided by its multiplier.
  if (!is.null(arrows)) {
    if (s == 'contribution')
      stop_input(
        "`scaling = 'contribution'` draws the loadings' contributions, which ",
        "`arrows` replace: use 'form' or 'covariance'.", arg = 'scaling' )
    load <- ord_plot_arrows(arrows, x, axes)
    cmul <- 1 / rmul
  }
  pairs <- NULL
  cols  <- NULL
  sel   <- integer(0)
  if (!is.null(load)) {
    v <- if (is.null(arrows)) load[, axes, drop = FALSE] else load
    if (is.null(rownames(v))) rownames(v) <- as.character(seq_len(nrow(v)))
    if (!is.null(links)) pairs <- ord_link_pairs(links, rownames(v))
    v <- sweep(v, 2, cmul, '*')
    score <- if (s == 'contribution') as.vector(v ^ 2 %*% eig) / sum(eig) else rowSums(v ^ 2)
    if (n_load > 0) sel <- utils::head(order(score, decreasing = TRUE), n_load)
    sel  <- c(sel, setdiff(unique(as.vector(pairs)), sel))
    cols <- v[sel, , drop = FALSE]
  }

  # Arrows scaled to fit among the samples; contribution coordinates, by a
  # round factor that fits them.
  mult <- 1
  if (!is.null(cols) && nrow(cols) && (style == 'arrows' || s == 'contribution')) {
    ext  <- plot_arrow_ext(rows)
    mult <- plot_arrow_mul(cols, ext)
    if (s == 'contribution') mult <- ord_round_mult(mult)
    cols <- cols * mult
  }

  # Colours and labels: in a contribution biplot, the features above the
  # average contribution (1/p) to either axis are highlighted and labelled.
  nc    <- if (is.null(cols)) 0L else nrow(cols)
  colv  <- rep(PLOT_MUTED, nc)
  label <- rep(TRUE, nc)
  if (s == 'contribution' && nc && is.null(arrows)) {
    hi <- unname(rowSums(load[sel, axes, drop = FALSE] ^ 2 > 1 / nrow(load)) > 0)
    colv[hi] <- PLOT_HIGHLIGHT
    label    <- hi
  }

  # Links: their planar lengths, and the warnings about their meaning.
  lk <- NULL
  if (!is.null(pairs)) {
    from <- match(pairs[, 1], sel)
    to   <- match(pairs[, 2], sel)
    lk   <- data.frame(
      from   = from,
      to     = to,
      length = sqrt(rowSums((cols[from, , drop = FALSE] - cols[to, , drop = FALSE]) ^ 2)) )
    if (method == 'pca') {
      msg <- ord_links_norm_msg(att$norm, att$scale)
      if (!is.null(msg)) warning(msg, call. = FALSE)
    }
    plane <- sum(att$prop[axes])
    if (isTRUE(plane < 0.5))
      warning(
        sprintf('The two axes explain %s%% of the variance, ', format(round(100 * plane))),
        'so link lengths may greatly underestimate the log-ratio standard deviations.',
        call. = FALSE )
  }

  sub <- cap <- NULL
  if (given && pca_f) {
    plane <- sum(att$prop[axes])
    cap   <- switch(
      s,
      form         = 'form biplot',
      covariance   = 'covariance biplot',
      contribution = sprintf(
        'contribution biplot, feature coordinates %s %s', print_sym()$times,
        format(mult, scientific = mult < 1e-4 || mult >= 1e5)) )
    if (s == 'covariance' && !is.na(plane))
      sub <- sprintf('plane explains %s%% of the variance', format(round(100 * plane)))
  }
  else if (given && veg_f) {
    cap <- sprintf('scaling %d', match(s, c('form', 'covariance', 'symmetric')))
  }
  if (!is.null(arrows))
    cap <- plot_join_notes(c(cap, 'arrows: features fitted to the axes'))

  list(
    rows = rows, cols = cols, mult = mult, style = style, col = colv, label = label,
    row_mul = rmul, col_mul = cmul, sub = sub, caption = cap, scaling = s, links = lk )
}


# `m` rounded down to 1, 2 or 5 times a power of 10.
ord_round_mult <- function (m) {
  if (!is.finite(m) || m <= 0) return (1)
  k <- floor(log10(m))
  d <- m / 10 ^ k
  d <- if (d >= 5 - 1e-9) 5 else if (d >= 2 - 1e-9) 2 else 1
  as.numeric(format(d * 10 ^ k, digits = 1))
}


# Why the links of a pca() result in the transform `norm` (scaled or not)
# are not log ratios, or NULL when they are.
ord_links_norm_msg <- function (norm, scale) {
  scaled <- isTRUE(scale)
  if (identical(norm, 'clr') && !scaled) return (NULL)
  if (!is.character(norm) || length(norm) != 1)
    return ('links of this pca() result may not show standard deviations of log ratios.')
  what <- if (scaled) paste('standardized', norm, 'values')
          else switch(
            norm,
            none    = 'the untransformed values',
            percent = 'relative abundances',
            rclr    = 'rclr values, whose zeros stay 0',
            paste(norm, 'values') )
  sprintf(
    "links of `pca(norm = '%s'%s)` show standard deviations of differences of %s, not of log ratios.",
    norm, if (scaled) ', scale = TRUE' else '', what )
}


# The pairs of features that `links` names, among `nms`: every pair of a
# vector of features (names or positions), or the rows of a two-column
# matrix of pairs. Returns a two-column integer matrix of positions.
ord_link_pairs <- function (links, nms) {

  bad <- function ()
    stop_input(
      '`links` must be a vector of at least two features (names or positions ',
      'in the loadings), or a two-column matrix of pairs of them.', arg = 'links' )

  is_mat <- is.matrix(links) || is.data.frame(links)
  if (is.data.frame(links)) links <- as.matrix(links)
  if (is_mat && (ncol(links) != 2 || nrow(links) == 0)) bad()
  v <- if (is.factor(links)) as.character(links) else as.vector(links)
  if (!(is.character(v) || is.numeric(v)) || anyNA(v)) bad()

  p   <- length(nms)
  idx <- if (is.character(v)) match(v, nms)
         else ifelse(v == round(v) & v >= 1 & v <= p, as.integer(v), NA_integer_)
  if (anyNA(idx))
    stop_input('`links` names features not in the loadings: ', name_list(unique(v[is.na(idx)])), '.', arg = 'links')

  if (is_mat) {
    pairs <- matrix(idx, ncol = 2)
  }
  else {
    u <- unique(idx)
    if (length(u) < 2)
      stop_input('`links` needs at least two features: every pair among them is linked.', arg = 'links')
    pairs <- t(utils::combn(u, 2))
  }

  if (any(pairs[, 1] == pairs[, 2]))
    stop_input('`links` pairs a feature with itself.', arg = 'links')

  pairs
}


# The features `load` of a scatter (their coordinates, the most important
# first), as `sc` (ord_plot_scaling()) draws them: points, or arrows from the
# origin of line types `lty`, coloured by `sc$col` and named where `sc$label`.
# Their names clear the labels whose boxes are `taken`. With `few`, only the
# features whose names have room are drawn.
ord_plot_loadings <- function (load, sc, lty, taken, few) {
  tips <- sc$style != 'points'
  lty  <- rep_len(lty, nrow(load))
  keep <- !tips | plot_arrow_keep(0, 0, load[, 1], load[, 2])
  at   <- which(keep & sc$label)
  pl   <- plot_place_labels(load[at, 1], load[at, 2], rownames(load)[at], 0.8, tips = tips, taken = taken)
  if (few) {
    ok <- ord_loading_room(pl)
    keep[at[!ok]] <- FALSE
    at <- at[ok]
    for (nm in c('px', 'py', 'x', 'y', 'labels', 'far')) pl[[nm]] <- pl[[nm]][ok]
  }
  if (any(keep)) {
    if (tips) graphics::arrows(0, 0, load[keep, 1], load[keep, 2], length = if (sc$style == 'rays') 0.06 else 0.08, col = sc$col[keep], lty = lty[keep])
    else graphics::points(load[keep, 1], load[keep, 2], pch = 4, col = sc$col[keep])
  }
  plot_draw_placed(pl, sc$col[at])
  invisible()
}

# Which of the features placed in `pl` (plot_place_labels()), the most
# important first, a small panel has room for: those whose names clear the
# others, beside their arrows' tips, and fill up to a fifth of the plot region
# between them.
ord_loading_room <- function (pl) {
  area <- (pl$boxes[, 2] - pl$boxes[, 1]) * (pl$boxes[, 4] - pl$boxes[, 3])
  ok   <- pl$clear & !pl$far
  ok & cumsum(ifelse(ok, area, 0)) <= 0.2 * prod(graphics::par('pin'))
}


# Dashed links between the tips of `cols`, each labelled at its midpoint
# with its length on the plane.
ord_plot_links <- function (cols, lk) {
  x0 <- cols[lk$from, 1]; y0 <- cols[lk$from, 2]
  x1 <- cols[lk$to,   1]; y1 <- cols[lk$to,   2]
  graphics::segments(x0, y0, x1, y1, lty = 2, col = PLOT_HIGHLIGHT)
  plot_label(
    (x0 + x1) / 2, (y0 + y1) / 2, vapply(lk$length, plot_num, '', digits = 2L),
    col = PLOT_HIGHLIGHT, cex = 0.75 )
  invisible()
}
