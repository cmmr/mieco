# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Plotting and Printing."""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence, Union

from .._call import native
from .._plot import Figure
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Distances, Features, Matrix, Metadata, Samples, Table, Tree

__all__ = [
    "coda_dendrogram",
    "plot_abundance",
    "plot_composition",
    "plot_ternary",
    "split_level",
]


@native
def coda_dendrogram(
    counts: Counts,
    basis: Union[Matrix, Tree, None] = None,
    tree: Union[Tree, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    limits: Union[float, Sequence[float], None] = None,
    type: Literal["boxplot", "mean"] = "boxplot",
    horiz: bool = True,
    labels: Union[int, bool] = True,
    legend: Union[Literal["right", "bottom"], bool, None] = "right",
    col: Union[str, Mapping[str, str], Sequence[str], None] = None,
    cpus: int = DEFAULT,
    *,
    width: float = 7,
    height: float = 7,
    **kwargs: Any,
) -> Figure:
    """CoDa-Dendrogram.

    Draws the balances of a sequential binary partition of the features as a dendrogram (Egozcue &
    Pawlowsky-Glahn 2005; Pawlowsky-Glahn & Egozcue 2011). For each balance it shows where the partition
    splits the features, the balance's mean, its variance, and optionally box plots of its distribution,
    for all samples or for several groups at once.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features, see `margin`), or proportions, or an object of one of the
        types in Input Types.
    basis : Result or array or Result, Newick text or a path, or Dataset, default None
        The partition, as a sequential binary partition: a (D - 1) × D matrix of `1`, `-1` and `0`, one
        row per balance (`1` for the numerator's features, `-1` for the denominator's), as `ilr()` takes
        it. `None`: From `tree`, else from clustering the log-ratio variances (Ward linkage).
    tree : Result, Newick text or a path, or Dataset, default None
        The partition, as a `phylo` object whose tips include every feature: each internal node is one
        balance, its first child (in `tree$edge`) the numerator, as in `philr()`. `None` (the default)
        uses the tree inside `counts` (a phyloseq, rbiom, TreeSummarizedExperiment or moxi object, or
        `counts.attrs["tree"]`) when it has one; `False`, or `None` with no tree to be found, clusters
        the features instead (see The partition).
    groups : name of a column of the metadata, or one value per sample, default None
        The samples' groups, overlaid in one colour each: the name of a column of `data`, or a vector
        with one value per sample (matched to the samples by name when both are named). `None`: Default
        `None`: all samples together.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched by row name, else in order),
        when `groups` names one of its columns. `None`: No metadata: variables are given as values, one
        per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    limits : float, or several, default None
        The interval (-u, u) that every balance's axis stands for, as `c(-u, u)`. `None`: Default
        `None`: u is the largest absolute 5% or 95% quantile of any balance (in any group), rounded up
        to a round number by `pretty()`.
    type : {"boxplot", "mean"}, default "boxplot"
        `"boxplot"` (the default) draws, on each balance's axis, a box from the first to the third
        quartile, whiskers to the 5% and 95% quantiles, and a tick at the median.
    horiz : bool, default True
        `True` (the default) draws the paper's orientation: the features as rows, labelled on the left,
        the balances' axes vertical and their variances horizontal, growing to the right.
    labels : int or bool, default True
        Whether to label the features: `True` (the default), `False`, or a number, to label only the
        first that many (from the numerator end). At least 0.
    legend : {"right", "bottom"} or bool, default "right"
        Where to put the legend of the groups, outside the plot: `"right"` (the default) or `"bottom"`,
        or `None` (or `False`) for none. `None`: No legend.
    col : str or a dict of them by name, or several, default None
        The colours: one per group, in the order of the groups' levels (or named by level), else one for
        everything. `None`: Default `None`: the palette of mieco's other plots for groups, and the
        foreground colour without.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    width, height : float, default 7
        The size of the page, in inches.
    **kwargs
        Passed to `graphics::plot.default()`: `main`, `sub`, `xlab`, `ylab`, `cex`, ...

    Returns
    -------
    Figure
        The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. A
        `data.frame` with one row per balance (in preorder, the root first) and group (in level order),
        with columns

        - `balance`: the balance's name (see **The partition**);
        - `numerator`, `denominator`: its two groups of features, joined by `", "`;
        - `group`: the group (`NA` without `groups`);
        - `n`: the group's number of samples;
        - `mean`, `var`: the balance's mean and variance (divisor n - 1; `NA` for a group of one
          sample);
        - `var_prop`: `var` as a share of the group's total variance, the sum of `var` over the
          balances;
        - `q05`, `q25`, `q50`, `q75`, `q95`: the balance's 5%, 25%, 50%, 75% and 95% quantiles
          (`stats::quantile()`'s type 7);
        - `x`, `y`: where the group's mean is drawn, in the plot's coordinates.

        Attributes: `sbp`, the partition used (one row per balance, in the table's order, one column per
        feature); `limits`, the axes' (-u, u); `layout_group`, the group that placed the axes (`NA`
        without groups); and `pseudocount`, the pseudocount used (`0` for none).

    References
    ----------
    Egozcue, J. J., & Pawlowsky-Glahn, V. (2005). Groups of parts and their balances in compositional
    data analysis. *Mathematical Geology*, 37, 795–828. https://doi.org/10.1007/s11004-005-7381-9

    Pawlowsky-Glahn, V., & Egozcue, J. J. (2011). Exploring compositional data with the CoDa-dendrogram.
    *Austrian Journal of Statistics*, 40, 103–113. https://doi.org/10.17713/ajs.v40i1&2.202

    Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., & Barceló-Vidal, C. (2003). Isometric
    logratio transformations for compositional data analysis. *Mathematical Geology*, 35, 279-300.
    https://doi.org/10.1023/A:1023818214614

    Morton, J. T., Sanders, J., Quinn, R. A., et al. (2017). Balance trees reveal microbial niche
    differentiation. *mSystems*, 2, e00162-16. https://doi.org/10.1128/mSystems.00162-16

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> figure = mieco.coda_dendrogram(study)
    >>> text = figure.svg()
    >>> table = figure.table.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/coda_dendrogram.html
    """


@native
def plot_abundance(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    annotations: Union[Columns, Table, None] = None,
    feature_groups: Union[Samples, None] = None,
    n_features: Union[int, bool, Features] = 30,
    rank: Literal["mean", "median", "max", "prevalence"] = "mean",
    metric: str = "bray",
    dm: Union[Distances, None] = None,
    clust: Union[Literal["average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"], bool] = "average",
    norm: str = "percent",
    col_scale: Literal["log", "sqrt", "linear"] = "log",
    dendrogram: bool = True,
    group_means: bool = False,
    cell_values: bool = False,
    other: bool = False,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    legend: Union[Literal["right", "bottom"], bool] = "right",
    col: Union[str, None] = None,
    key: bool = True,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
    *,
    width: float = 7,
    height: float = 7,
    **kwargs: Any,
) -> Figure:
    """Abundance Heatmap.

    A heatmap of the most abundant features (rows) across samples (columns), coloured by relative
    abundance on a log scale, with the samples clustered by their community distances (Bray-Curtis by
    default, or any distance matrix such as UniFrac through `dm`), the features clustered by their drawn
    values, and colour bars for sample metadata above the columns: the second most common microbiome
    figure, after stacked bars.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features), or proportions.
    groups : name of a column of the metadata, or one value per sample, default None
        Sorts the samples into panels, one per group, separated by a gap and labelled beneath, and draws
        the groups as the top annotation bar: the name of a column of `data`, or a vector with one value
        per sample (matched by name when both are named, as for `permanova()`). `None`: no panels.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample, when `groups` or `annotations` names
        its columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    annotations : str or list of str or DataFrame or array, default None
        Colour bars above the columns, one per variable: the names of columns of `data`, or a data frame
        with one row per sample (matched by row name when both have names, else in order). `None`: No
        colour bars.
    feature_groups : name of a column of the metadata, or one value per sample, default None
        Each feature's higher-level group, such as its phylum, drawn as a colour bar left of the rows: a
        vector with one value per feature, matched to the features by name when its values are named by
        every feature of `counts`, else by position. `None`: No feature groups.
    n_features : int or bool or names or positions of features, default 30
        How many features to draw: the `n_features` ranked highest by `rank` (a whole number of at least
        1, or `Inf` or `True` for all), or a character vector of feature names to draw those. At least
        1.
    rank : {"mean", "median", "max", "prevalence"}, default "mean"
        How the features are ranked, on each sample's proportions over the drawn samples: `"mean"` (the
        default), `"median"` or `"max"` relative abundance, or `"prevalence"` (the fraction of samples
        where it is present; ties broken by the mean).
    metric : str, default "bray"
        The `beta_div()` metric whose distances order the samples, computed over all features.
    dm : Result or square array, default None
        Optional distances between the samples that order them, such as `unweighted_unifrac(counts,
        tree)`: any `dist`, matched to the samples by its labels when both have names, else by position.
        `None`: from `metric`.
    clust : {"average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "pcoa"} or bool, default "average"
        How to order the samples (within each group, with `groups`) and the features: one of
        `stats::hclust()`'s linkage methods (`"average"`, the default, `"complete"`, `"single"`,
        `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or `"centroid"`) for its leaf order; `"pcoa"`
        along the first axis of `pcoa()`; or `"none"`, `False` or `None` to keep the samples' input
        order and the features' rank order.
    norm : {"percent", "clr"}, default "percent"
        What the colours show: `"percent"` (the default), each sample's relative abundances in percent;
        or `"clr"`, the centred log ratios of `plot_composition()`'s heatmap.
    col_scale : {"log", "sqrt", "linear"}, default "log"
        How percentages map to colours: `"log"` (the default, log10), `"sqrt"` or `"linear"`.
    dendrogram : bool, default True
        Draw the trees of the clustered axes (when `clust` is a linkage method).
    group_means : bool, default False
        With `groups`, draw one column per group, the mean of its samples' values (ampvis2's
        `group_by`), in the groups' order, instead of one column per sample.
    cell_values : bool, default False
        Print each cell's value in it (ampvis2's `plot_values`), to 2 significant digits.
    other : bool, default False
        Add a row `"Other"` at the bottom: the total of the features not drawn (ampvis2's
        `showRemainingTaxa`).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every count before taking logs: for `norm="clr"`, and for a log-ratio `metric` such as
        `"aitchison"`. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    legend : {"right", "bottom"} or bool, default "right"
        Where to draw the annotation bars' legends: `"right"` (the default), `"bottom"`, or `None` (or
        `False`) for none.
    col : str, default None
        The colour scale, from the smallest value to the largest: a gradient's name (`list_gradients()`,
        such as `"roma"`; `"-roma"` reverses it) or colours. `None`: The plot's default gradient.
    key : bool, default True
        Draw the colour key on the right.
    split : name of a column of the metadata, or one value per sample, default None
        Draws a block of columns per level of a column of `data` (each body site, say), named beneath
        it: its name, or one value per sample, as `groups`, which then orders and colours the samples
        within each block. `None` (the default) for no blocks.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    width, height : float, default 7
        The size of the page, in inches.
    **kwargs
        Passed on to `graphics::image()`, such as `useRaster`.

    Returns
    -------
    Figure
        The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. A list of
        what was drawn:

        - `values`: the drawn values, features (and `"Other"`) by sample columns (or groups, with
          `group_means=True`), in their drawn order: percent, or centred clr. Gaps are not included.
        - `features`: the drawn features' names, from the top.
        - `samples`: the drawn samples' positions in `counts` (counting those left out), in their drawn
          order.
        - `breaks`: the colour scale's breaks, in the units mapped to colours: log10 percent for
          `col_scale="log"`, the square root of percent for `"sqrt"`, percent for `"linear"`, or clr.
        - `col`: the colours between the `breaks`.
        - `hclust_samples`, `hclust_features`: the `stats::hclust()` trees that ordered the samples and
          the features, or `None`.
        - `level` and `split` (with `split`): each drawn sample's level, a factor, and what was split
          (`by`, `levels` and `samples`, as in mieco_split).

    References
    ----------
    Andersen, K. S., Kirkegaard, R. H., Karst, S. M., & Albertsen, M. (2018). ampvis2: an R package to
    analyse and visualise 16S rRNA amplicon data. *bioRxiv*, 299537. https://doi.org/10.1101/299537

    Gu, Z., Eils, R., & Schlesner, M. (2016). Complex heatmaps reveal patterns and correlations in
    multidimensional genomic data. *Bioinformatics*, 32(18), 2847-2849.
    https://doi.org/10.1093/bioinformatics/btw313

    McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for reproducible interactive analysis
    and graphics of microbiome census data. *PLoS ONE*, 8(4), e61217.
    https://doi.org/10.1371/journal.pone.0061217

    Rajaram, S., & Oono, Y. (2010). NeatMap: non-clustering heat map alternatives in R. *BMC
    Bioinformatics*, 11, 45. https://doi.org/10.1186/1471-2105-11-45

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> figure = mieco.plot_abundance(study, groups="diet", n_features=12)
    >>> text = figure.svg()
    >>> table = figure.table.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/plot_abundance.html
    """


@native
def plot_composition(
    counts: Counts,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    feature_groups: Union[Samples, None] = None,
    n_features: Union[int, None] = None,
    n_feature_groups: int = 5,
    clust: Literal["pcoa", "average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "none"] = "pcoa",
    heatmap: bool = False,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    legend: Union[Literal["right", "bottom"], bool] = "right",
    col: Union[str, Mapping[str, str], Sequence[str], None] = None,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
    *,
    width: float = 7,
    height: float = 7,
    **kwargs: Any,
) -> Figure:
    """Composition Barplot.

    Stacked bars of relative abundance, one per sample, drawn so that they can be read: the samples
    ordered by their compositions (neighbouring bars are similar), the most abundant features on the
    common baseline, and, with `feature_groups`, one hue per higher-level group (such as a phylum) with
    shades for its most abundant members (microshades' idea; Dahl et al. 2022). An optional heatmap of
    centred log ratios below the bars gives every drawn feature its own aligned row.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features), or proportions.
    groups : name of a column of the metadata, or one value per sample, default None
        Draws the samples in panels, one per group, separated by a gap and labelled beneath: the name of
        a column of `data`, or a vector with one value per sample (matched by name when both are named,
        as for `permanova()`). `None`: no panels.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample, when `groups` names one of its
        columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    feature_groups : name of a column of the metadata, or one value per sample, default None
        Each feature's higher-level group, such as its phylum: a vector with one value per feature,
        matched to the features by name when its values are named by every feature of `counts`, else by
        position. `None`: no grouping.
    n_features : int, default None
        How many features to draw: without `feature_groups`, the `n_features` with the largest mean
        proportion (default `12`); with them, the `n_features` most abundant members of each drawn group
        (default `4`, microshades' maximum). `None`: The 12 most abundant features; with
        `feature_groups`, the 4 most abundant of each group. At least 1.
    n_feature_groups : int, default 5
        With `feature_groups`, how many groups to draw in colour: those with the largest mean
        proportion. At least 1.
    clust : {"pcoa", "average", "complete", "single", "ward.D", "ward.D2", "mcquitty", "median", "centroid", "none"}, default "pcoa"
        How to order the samples (within each group, with `groups`), from their `aitchison()` distances:
        `"pcoa"` (the default) along the first axis of `pcoa()`, which is the first principal component
        of their centred log ratios; one of `stats::hclust()`'s linkage methods (`"average"`,
        `"complete"`, `"single"`, `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or `"centroid"`) for
        its leaf order; or `"none"`, `False` or `None` for their input order.
    heatmap : bool, default False
        Also draw, below the bars, a heatmap of the drawn features' centred log ratios (see Details).
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every count before taking logs, for the ordering and the heatmap only: the bars show
        the proportions themselves. `"auto"` (the default) adds nothing when `counts` has no zeros, else
        half the smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    legend : {"right", "bottom"} or bool, default "right"
        Where to draw the legend, outside the plot: `"right"` (the default), `"bottom"`, or `None` (or
        `False`) for none.
    col : str or a dict of them by name, or several, default None
        Colours to replace the defaults: one per drawn segment, in stack order (bottom to top), or named
        by segment (see Value) to replace only those. `None`: The built-in colors.
    split : name of a column of the metadata, or one value per sample, default None
        Draws a panel per level of a column of `data` (each body site, say), with one legend: its name,
        or one value per sample, as `groups`, which can then arrange the bars within each panel. `None`
        (the default) for one plot.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.
    width, height : float, default 7
        The size of the page, in inches.
    **kwargs
        Passed on to `graphics::barplot()`, such as `ylab` or `cex.names`.

    Returns
    -------
    Figure
        The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. A list of
        what was drawn:

        - `proportions`: a matrix of the segments (rows, in stack order from the bottom, named by
          feature, `"Other <group>"` or `"Other"`) by the drawn samples (columns, in their drawn order).
          Each column sums to 1.
        - `col`: the segments' colours, named by segment.
        - `order`: the drawn samples' positions in `counts`, in their drawn order.
        - `x`: the bars' positions on the x axis, as `graphics::barplot()` returns them.
        - `table`: the same as a data frame, a row per drawn sample and segment: `sample`, `group` (with
          `groups`), `feature` (the segment) and `proportion`; with `split`, after the split column.
        - `level` and `split` (with `split`): each drawn sample's level, a factor, and what was split
          (`by`, `levels` and `samples`, as in mieco_split). The samples are in the order of the levels,
          and `x` is within each one's panel (`NA` for a level that wasn't drawn).
        - `clr`: with `heatmap=True`, the heatmap's values (drawn features by drawn samples).

    References
    ----------
    Dahl, E. M., Neer, E., Bowie, K. R., Leung, E. T., & Karstens, L. (2022). microshades: an R package
    for improving color accessibility and organization of microbiome data. *Microbiology Resource
    Announcements*, 11, e00795-22. https://doi.org/10.1128/mra.00795-22

    Peeters, J., Bot, D. M., Rovelo Ruiz, G., & Aerts, J. (2024). Snowflake: visualizing microbiome
    abundance tables as multivariate bipartite graphs. *Frontiers in Bioinformatics*, 4, 1331043.
    https://doi.org/10.3389/fbinf.2024.1331043

    Cuisiniere, T., & Santos, M. M. (2024). StackbarExtended: a user-friendly stacked bar-plot
    representation incorporating phylogenetic information and microbiota differential abundance
    analysis. *F1000Research*. https://doi.org/10.12688/f1000research.151662.1

    Gloor, G. B., Macklaim, J. M., Pawlowsky-Glahn, V., & Egozcue, J. J. (2017). Microbiome datasets are
    compositional: and this is not optional. *Frontiers in Microbiology*, 8, 2224.
    https://doi.org/10.3389/fmicb.2017.02224

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> figure = mieco.plot_composition(
    ...     study, groups="diet", feature_groups="Family", n_feature_groups=6
    ... )
    >>> text = figure.svg()
    >>> table = figure.table.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/plot_composition.html
    """


@native
def plot_ternary(
    counts: Counts,
    parts: Union[Features, Union[float, Sequence[Any], Mapping[str, Any]], None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    center: bool = False,
    ellipses: Literal["none", "confidence", "prediction", "data", "data_t", "sd", "se", "ehull"] = "none",
    conf_level: Union[float, None] = 0.95,
    grid: bool = True,
    labels: Union[int, bool] = 10,
    legend: Union[Literal["right", "bottom"], bool, None] = "right",
    col: Union[str, Mapping[str, str], Sequence[str], None] = None,
    pch: Union[int, str, Sequence[int], Sequence[str], None] = None,
    hulls: bool = False,
    spiders: Union[Literal["centroid", "median"], bool] = False,
    fill: Union[float, bool] = 0,
    *,
    width: float = 7,
    height: float = 7,
    **kwargs: Any,
) -> Figure:
    """Ternary Plot.

    Draws three-part compositions in a ternary diagram: an equilateral triangle whose vertices are the
    pure parts, where each point's distance from an edge is its share of the part at the opposite
    vertex. It has two modes:

    - **Samples mode** (`parts` given): one point per sample, at its three-part subcomposition, such as
      three phyla, or Bacteroidota, Bacillota and everything else. The points can be **centred**
      (`center=True`) and given **confidence or prediction regions** (`ellipses`), per group.
    - **Features mode** (`parts=None`): one point per feature, at its mean relative abundance in each of
      three sample groups (`groups`), sized by its overall abundance, to show where each feature is
      enriched.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A count table (samples × features), or proportions.
    parts : names or positions of features or one value, or a list or dict of them, default None
        Samples mode's three parts, in vertex order (bottom left, bottom right, top): a vector selecting
        exactly 3 features, by name, 1-based index, or a logical vector with one value per feature; or a
        list of 3 such selectors, whose features are summed into each part (amalgamation). `None`:
        Default `None`: features mode.
    groups : name of a column of the metadata, or one value per sample, default None
        The samples' groups: the name of a column of `data`, or a vector with one value per sample
        (matched to the samples by name when both are named, as for `permanova()`). `None`: Samples
        mode: one colour and one ellipse for all. Features mode needs groups.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with one row per sample (matched by row name, else in order),
        when `groups` names one of its columns. `None`: No metadata: variables are given as values, one
        per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Samples mode, with `center=True` or `ellipses`: added to each of the three part sums before
        taking logs. `"auto"` (the default) adds nothing when `counts` has no zeros, else half the
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    center : bool, default False
        Samples mode: whether to centre the points, perturbing each by the inverse of their geometric
        mean so that it moves to the middle of the triangle (see Centring).
    ellipses : {"none", "confidence", "prediction", "data", "data_t", "sd", "se", "ehull"}, default "none"
        Samples mode: `"none"` (the default), `"confidence"` for a confidence region of each group's
        mean, or `"prediction"` for a region that holds a new sample of the group, at `conf_level` (see
        Ellipses); or any other kind that an ordination's plots draw (ord_plots): `"data"`, `"data_t"`,
        `"sd"`, `"se"` or `"ehull"`.
    conf_level : float, default 0.95
        The confidence level of `ellipses`, strictly between 0 and 1, or `None` with `"sd"` and `"se"`
        for one standard deviation or error (see ord_plots). `None`: One standard deviation or error,
        for "sd" and "se". Above 0 and below 1.
    grid : bool, default True
        Whether to draw gridlines at proportions 0.2, 0.4, 0.6 and 0.8 of each part, labelled on the
        edge they meet.
    labels : int or bool, default 10
        Features mode: how many features to name, the most abundant first: a number, `Inf` (or `True`)
        for all, or `0` (or `False`) for none. At least 0.
    legend : {"right", "bottom"} or bool, default "right"
        Where to put the legend, outside the plot: `"right"` (the default) or `"bottom"`, or `None` (or
        `False`) for none. `None`: No legend.
    col : str or a dict of them by name, or several, default None
        The points' colours. `None`: The built-in colors.
    pch : int or str, or several, default None
        The points' symbols, as for `plot()`. `None`: Open circles; filled circles with groups and in
        features mode.
    hulls : bool, default False
        Samples mode: whether to draw each group's convex hull, in ilr coordinates (see Ellipses).
    spiders : {"centroid", "median"} or bool, default False
        Samples mode: whether to join each sample to its group's centre, in ilr coordinates: `False`
        (the default), `True` or `"centroid"` for the centre of the log ratios (the closed geometric
        mean), or `"median"` for their spatial median.
    fill : float or bool, default 0
        Samples mode: the opacity of the group's colour that fills the ellipses and hulls, under the
        points: from 0 (the default: no fill) to 1. At least 0 and at most 1.
    width, height : float, default 7
        The size of the page, in inches.
    **kwargs
        Passed on to `graphics::plot.default()`, which sets up the plot, such as `main`, `sub` or
        `caption` (the notes under the plot); `cex`, `lwd` and `bg` are passed to `graphics::points()`
        instead.

    Returns
    -------
    Figure
        The figure, a `mieco.Figure`. Its `table` is what R's function returns, a `Result`. A data frame
        with one row per point (sample or feature): the three closed proportions as drawn (centred, with
        `center=True`), named after the parts or groups; `x` and `y`, the point's coordinates; and
        `group` (samples mode, with `groups`) or `abundance` (features mode: the mean relative abundance
        that sizes the point). Its attributes:

        - `mode`: `"samples"` or `"features"`.
        - `center`: the centre g that was removed, named by part, or `None`.
        - `pseudocount`: the pseudocount added to the part sums (`0` for none).
        - `ellipses`: a list with one matrix per drawn region, named by group (`"all"` without
          `groups`): 200 points with the three proportions, `x` and `y` as columns. Empty without
          ellipses.
        - `hulls`: the same for the drawn hulls: 50 points per edge (a hull of two points is 51 points
          along its one edge).
        - `spiders`: a list with a one-row matrix per group, the centre its spiders join, with the same
          five columns.

    References
    ----------
    Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*. Chapman & Hall, London.

    von Eynatten, H., Pawlowsky-Glahn, V., & Egozcue, J. J. (2002). Understanding perturbation on the
    simplex: a simple method to better visualize and interpret compositional data in ternary diagrams.
    *Mathematical Geology*, 34, 249-257. https://doi.org/10.1023/A:1014826205533

    Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., & Barceló-Vidal, C. (2003). Isometric
    logratio transformations for compositional data analysis. *Mathematical Geology*, 35, 279-300.
    https://doi.org/10.1023/A:1023818214614

    Hamilton, N. E., & Ferry, M. (2018). ggtern: ternary diagrams using ggplot2. *Journal of Statistical
    Software*, 87(3). https://doi.org/10.18637/jss.v087.c03

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> figure = mieco.plot_ternary(
    ...     study, parts=["Bacteroides", "Faecalibacterium", "Blautia"], groups="diet"
    ... )
    >>> text = figure.svg()
    >>> table = figure.table.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/plot_ternary.html
    """


@native
def split_level(
    x: Result,
    level: Union[str, int],
) -> Result:
    """Splitting an Analysis by a Column.

    With `split`, a function runs its analysis once within each level of a column of the sample metadata
    (each body site, each sex, each time point), on that level's samples alone, and returns the results
    together: one table, with p-values adjusted over all the levels, and plots with a panel per level.
    `split_level()` takes one level's result back out.

    Parameters
    ----------
    x : Result
        A result made with `split`.
    level : str or int
        The level: its name (a value of the split column), or its number, in the order of
        `to_frame("levels")`.

    Returns
    -------
    Result
        Of kind `alpha_kruskal`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`.

        `split_level()`: the level's own result, as the function returns it without `split`, for this
        level's samples: its p-values are adjusted within the level only, if at all. An error for a
        level that couldn't be tested, with the reason.

    References
    ----------
    Gelman, A., & Stern, H. (2006). The difference between "significant" and "not significant" is not
    itself statistically significant. *The American Statistician*, 60(4), 328-331.
    https://doi.org/10.1198/000313006X152649

    Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011). Erroneous analyses of interactions
    in neuroscience: a problem of significance. *Nature Neuroscience*, 14(9), 1105-1107.
    https://doi.org/10.1038/nn.2886

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> by_diet = mieco.alpha_kruskal(adiv, groups="visit", data=study, split="diet")
    >>> r = mieco.split_level(by_diet, level="control")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mieco_split.html
    """
