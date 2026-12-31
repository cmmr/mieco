# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Utilities & Helpers."""

from __future__ import annotations

from typing import Literal, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT

__all__ = [
    "list_gradients",
    "list_methods",
    "list_metrics",
    "list_norms",
    "list_references",
    "list_wrappers",
    "match_metric",
    "match_norm",
    "methods_text",
]


@native
def list_gradients(
    kind: Union[Literal["sequential", "diverging"], Sequence[Literal["sequential", "diverging"]], None] = None,
) -> Result:
    """Colour Gradients for Continuous Scales.

    The named colour gradients that the plots' continuous scales take as `col`: heat maps
    (`plot_heatmap()`, `plot_abundance()`), numeric values on a tree (`plot_tree()`) and a numeric
    gradient of points (`plot_scatter()`). Give a name, such as `col="roma"`, or the name with a `"-"`
    before it to reverse it (`"-roma"`); a vector of colours is still taken as a ramp.

    Parameters
    ----------
    kind : {"sequential", "diverging"}, or several, default None
        `"sequential"`, `"diverging"`, both (the default, `None`).

    Returns
    -------
    Result
        What the function gives, as R has it.

        A data frame with a row per gradient: `id` (its name, as `col` takes it), `name`, `kind`
        (`"sequential"` or `"diverging"`) and `colors`, its ramp of hex colours, from the smallest value
        to the largest, separated by commas. The defaults come first in each kind.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_gradients()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/list_gradients.html
    """


@native
def list_methods(
    wrapper: str,
) -> Result:
    """Find and Browse the Wrappers and Their Methods.

    Programmatic access to mieco's wrapper functions, each of which runs any of a family of methods by
    name, and to the methods of each. A package that builds on mieco can ask the installed version what
    it offers rather than keep its own list, so that a method added to mieco is available to it without
    a change to its code.

    Parameters
    ----------
    wrapper : {"alpha_div", "beta_div", "normalize", "replace_zeros", "batch_correct", "feature_assoc", "dist_ord", "count_ord", "dist_test", "alpha_test", "da_test"}
        The name of a wrapper function, such as `"dist_ord"`: one of `list_wrappers()$wrapper`.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`list_wrappers()`**

        A data.frame with a row per wrapper.

        - `wrapper` : The wrapper function's name, e.g. `"da_test"`
        - `input` : Its first argument: `"counts"` (a count table), `"dm"` (distances), or `"x"` (alpha
          diversity values)
        - `selector` : The argument that names the method: `"method"`, `"test"`, `"metric"`, or `"norm"`
        - `design` : Whether it takes `groups`, `data` and `given`, as described below
        - `result` : The kind every method's result has (see mieco_kinds)
        - `lister`, `matcher` : The functions that list its methods and find one by name

        **`list_methods()`**

        A data.frame with a row per method of `wrapper`: what its `lister` returns (with the columns
        below added, for `alpha_div`, `beta_div` and `normalize`). For every wrapper it has these
        columns, with the wrapper's own columns between `design` and `seed`.

        - `id` : The value to give the wrapper, e.g. `"pcoa"`
        - `name` : The method's name, for display
        - `design` : What the method needs to know about the samples (below)
        - `seed` : Whether its result depends on `seed`
        - `tree` : Whether it takes a phylogenetic `tree`
        - `added` : The version of mieco that added it

        Before `seed`, every lister (and `list_metrics()` and `list_norms()`) also has these columns,
        for a program that offers the methods:

        - `input` : What values the method takes: `"counts"` (whole-number counts only), `"abundances"`
          (any non-negative values, read as they are), `"proportions"` (any non-negative values, of
          which only each sample's relative abundances matter), `"absolute"` (absolute abundances, whose
          totals matter), `"distances"` or `"values"` (alpha diversity values). It generalises
          `list_metrics()`'s `int_only` and `list_da_tests()`'s `zero_free_ok`.
        - `continuous` : Whether it takes a numeric variable to test or constrain by, as well as groups
        - `covariates` : Whether it adjusts for covariates (`given`)
        - `blocked` : Whether it takes blocks of samples (`strata`, or `subjects`)
        - `random` : The random effects its `formula` may have: `"none"`, `"intercept"` or `"slopes"`
        - `cost` : How its run time grows with the samples (n) and the features (p), such as `"n^2 p"`,
          measured at sizes up to a few thousand
        - `draws` : Whether its run time also grows with permutations, draws or bootstraps
        - `cpus` : Whether it takes `cpus`
        - `citation` : Keys of its references in `list_references()`, space separated (empty for
          textbook statistics)
        - `tier` : Where to start, for a newcomer: `"recommended"` (a good first choice, widely used and
          well understood), `"standard"` (established, for when its particular property is wanted) or
          `"specialist"` (for a particular question, or for comparison with other software and older
          studies)
        - `use_when` : One plain sentence on what the method is for

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_methods("da_test")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/wrappers.html
    """


@native
def list_metrics(
    div: Union[Literal["alpha", "beta"], None] = None,
    val: Literal["data.frame", "list", "func", "id", "name", "div", "phylo", "weighted", "int_only", "true_metric"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
    phylo: Union[bool, None] = None,
    weighted: Union[bool, None] = None,
    int_only: Union[bool, None] = None,
    true_metric: Union[bool, None] = None,
) -> Result:
    """Find and Browse Available Metrics.

    Programmatic access to the lists of available metrics, and their associated functions.

    Parameters
    ----------
    div : {"alpha", "beta"}, default None
        Filter by diversity type.
    val : {"data.frame", "list", "func", "id", "name", "div", "phylo", "weighted", "int_only", "true_metric"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.
    phylo : bool, default None
        Filter by whether a phylogenetic tree is required. `None`: Default: `None` (no filtering).
    weighted : bool, default None
        Filter by whether relative abundance is used. `None`: Default: `None` (no filtering).
    int_only : bool, default None
        Filter by whether integer counts are required. `None`: Default: `None` (no filtering).
    true_metric : bool, default None
        Filter by whether the metric satisfies the triangle inequality. `None`: Default: `None` (no
        filtering).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_metric()`**

        A `list` with the following elements.

        - `name` : Metric name, e.g. `"Faith's Phylogenetic Diversity"`
        - `id` : Metric ID - also the name of the function, e.g. `"faith"`
        - `div` : Either `"alpha"` or `"beta"`.
        - `phylo` : `True` if metric requires a phylogenetic tree; `False` otherwise.
        - `weighted` : `True` if metric takes relative abundance into account; `False` if it only uses
          presence/absence.
        - `int_only` : `True` if metric requires integer counts; `False` otherwise.
        - `true_metric` : `True` if metric is a true metric and satisfies the triangle inequality;
          `False` if it is a non-metric dissimilarity; `NA` for alpha diversity metrics.
        - `values` : The values the metric is defined for: `"counts"` (whole numbers), `"presence"` (it
          reads only which features are present), `"nonneg"` (abundances, none below 0, as its sums,
          ratios, square roots or logs need) or `"any"` (any real values: Euclidean, Manhattan,
          Chebyshev, Minkowski, Gower, Lorentzian, chord and Mahalanobis distances). A `"nonneg"` metric
          refuses a `norm` that gives negative values (`"clr"`, `"rclr"`, `"log"`; see `list_norms()`),
          and a table with negative values: for log ratios, use Euclidean distance (the Aitchison
          distance, on CLR values), or `metric="aitchison"` or `"robust_aitchison"`.
        - `func` : The function for this metric, e.g. `mieco::faith`
        - `params` : Formal args for `func`, e.g. `["counts", "norm", "tree", "cpus"]`

        **`list_metrics()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_metric()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of metric IDs.
        - `val="name"` : A character vector of metric names.
        - `val="div"` : A character vector `"alpha"` and/or `"beta"`.
        - `val="phylo"` : A logical vector indicating which metrics require a tree.
        - `val="weighted"` : A logical vector indicating which metrics take relative abundance into
          account (as opposed to just presence/absence).
        - `val="int_only"` : A logical vector indicating which metrics require integer counts.
        - `val="true_metric"` : A logical vector indicating which metrics are true metrics and satisfy
          the triangle inequality, which work better for ordinations such as PCoA.

        If `nm` is set, then the names of the vector or list will be the metric ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.table`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_metrics()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/metrics.html
    """


@native
def list_norms(
    val: Literal["data.frame", "list", "id", "name"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
    kind: Union[Literal["scaling", "presence", "log_ratio", "size_factor", "none"], None] = None,
) -> Result:
    """Find and Browse the Normalizations.

    Programmatic access to the transformations that `norm` names, in `normalize()` and in every function
    with a `norm` argument.

    Parameters
    ----------
    val : {"data.frame", "list", "id", "name"}, default "data.frame"
        Sets the return value for `list_norms()`.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object: `NA` (no names), `"id"`, or `"name"`.
        `None`: No names.
    kind : {"scaling", "presence", "log_ratio", "size_factor", "none"}, default None
        Limit `list_norms()` to one kind of normalization: `"scaling"`, `"presence"`, `"log_ratio"`,
        `"size_factor"`, or `"none"`. `None`: Default: `None` (all).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_norm()`**

        A `list` with the following elements.

        - `id` : Its ID, the value `norm` takes, e.g. `"clr"`
        - `name` : The normalization's name, e.g. `"Centered Log Ratio"`
        - `kind` : `"scaling"` (each sample's values divided by one number), `"presence"`,
          `"log_ratio"`, `"size_factor"` (each sample's counts divided by a library-size factor; see
          `size_factors()`), or `"none"`
        - `pseudocount` : Whether it uses `pseudocount`
        - `dense` : Whether zeros get a value, so that a sparse table becomes dense
        - `negative` : Whether it can give negative values (`"clr"`, `"rclr"` and `"log"`), which the
          metrics for abundances (see `list_metrics()`'s `values`) can't take

        **`list_norms()`**

        - `val="data.frame"` : A data.frame with the columns above.
        - `val="list"` : A list of objects as returned by `match_norm()`.
        - `val="id"` : A character vector of IDs.
        - `val="name"` : A character vector of names.

        Not every function takes every normalization: each function's `norm` argument says which it
        accepts, as do its choices in `mieco_schema()`. `normalize()` takes them all.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_norms()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/norms.html
    """


@native
def list_references(
    keys: Union[str, Sequence[str], None] = None,
) -> Result:
    """The References mieco Cites.

    Every reference cited in mieco's help pages and in the `citation` column of its method registries
    (`list_methods()`), once, with the key that cites it. A program can show a method's references from
    its registry row; the help pages print theirs from the same table.

    Parameters
    ----------
    keys : str, or several, default None
        Keys to look up, such as `"bray1957"`. `None` (the default) for all.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A data frame with a row per reference, in the order of `keys` (or sorted by key):

        - `key`: the key: the first author's surname and the year, with a letter when that is not enough
          (`"chao2014a"`), or a name for software (`"vegan"`).
        - `authors`, `year`, `title`, `source`: read from the text: the authors as written, the year
          (`NA` for undated software), the title, and the journal or publisher (`NA` where the text has
          none).
        - `doi`: the DOI, or `NA`.
        - `text`: the whole reference, as the help pages print it, in markdown with Rd's `\\doi{}` and
          `\\url{}`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_references(["bray1957", "zhou2022b"])
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/list_references.html
    """


@native
def list_wrappers(

) -> Result:
    """Find and Browse the Wrappers and Their Methods.

    Programmatic access to mieco's wrapper functions, each of which runs any of a family of methods by
    name, and to the methods of each. A package that builds on mieco can ask the installed version what
    it offers rather than keep its own list, so that a method added to mieco is available to it without
    a change to its code.

    Parameters
    ----------

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`list_wrappers()`**

        A data.frame with a row per wrapper.

        - `wrapper` : The wrapper function's name, e.g. `"da_test"`
        - `input` : Its first argument: `"counts"` (a count table), `"dm"` (distances), or `"x"` (alpha
          diversity values)
        - `selector` : The argument that names the method: `"method"`, `"test"`, `"metric"`, or `"norm"`
        - `design` : Whether it takes `groups`, `data` and `given`, as described below
        - `result` : The kind every method's result has (see mieco_kinds)
        - `lister`, `matcher` : The functions that list its methods and find one by name

        **`list_methods()`**

        A data.frame with a row per method of `wrapper`: what its `lister` returns (with the columns
        below added, for `alpha_div`, `beta_div` and `normalize`). For every wrapper it has these
        columns, with the wrapper's own columns between `design` and `seed`.

        - `id` : The value to give the wrapper, e.g. `"pcoa"`
        - `name` : The method's name, for display
        - `design` : What the method needs to know about the samples (below)
        - `seed` : Whether its result depends on `seed`
        - `tree` : Whether it takes a phylogenetic `tree`
        - `added` : The version of mieco that added it

        Before `seed`, every lister (and `list_metrics()` and `list_norms()`) also has these columns,
        for a program that offers the methods:

        - `input` : What values the method takes: `"counts"` (whole-number counts only), `"abundances"`
          (any non-negative values, read as they are), `"proportions"` (any non-negative values, of
          which only each sample's relative abundances matter), `"absolute"` (absolute abundances, whose
          totals matter), `"distances"` or `"values"` (alpha diversity values). It generalises
          `list_metrics()`'s `int_only` and `list_da_tests()`'s `zero_free_ok`.
        - `continuous` : Whether it takes a numeric variable to test or constrain by, as well as groups
        - `covariates` : Whether it adjusts for covariates (`given`)
        - `blocked` : Whether it takes blocks of samples (`strata`, or `subjects`)
        - `random` : The random effects its `formula` may have: `"none"`, `"intercept"` or `"slopes"`
        - `cost` : How its run time grows with the samples (n) and the features (p), such as `"n^2 p"`,
          measured at sizes up to a few thousand
        - `draws` : Whether its run time also grows with permutations, draws or bootstraps
        - `cpus` : Whether it takes `cpus`
        - `citation` : Keys of its references in `list_references()`, space separated (empty for
          textbook statistics)
        - `tier` : Where to start, for a newcomer: `"recommended"` (a good first choice, widely used and
          well understood), `"standard"` (established, for when its particular property is wanted) or
          `"specialist"` (for a particular question, or for comparison with other software and older
          studies)
        - `use_when` : One plain sentence on what the method is for

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_wrappers()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/wrappers.html
    """


@native
def match_metric(
    metric: str,
    div: Union[Literal["alpha", "beta"], None] = None,
    phylo: Union[bool, None] = None,
    weighted: Union[bool, None] = None,
    int_only: Union[bool, None] = None,
    true_metric: Union[bool, None] = None,
) -> Result:
    """Find and Browse Available Metrics.

    Programmatic access to the lists of available metrics, and their associated functions.

    Parameters
    ----------
    metric : str
        The name of an alpha/beta diversity metric to search for.
    div : {"alpha", "beta"}, default None
        Filter by diversity type. `None`: Alpha and beta diversity metrics both.
    phylo : bool, default None
        Filter by whether a phylogenetic tree is required. `None`: Default: `None` (no filtering).
    weighted : bool, default None
        Filter by whether relative abundance is used. `None`: Default: `None` (no filtering).
    int_only : bool, default None
        Filter by whether integer counts are required. `None`: Default: `None` (no filtering).
    true_metric : bool, default None
        Filter by whether the metric satisfies the triangle inequality. `None`: Default: `None` (no
        filtering).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_metric()`**

        A `list` with the following elements.

        - `name` : Metric name, e.g. `"Faith's Phylogenetic Diversity"`
        - `id` : Metric ID - also the name of the function, e.g. `"faith"`
        - `div` : Either `"alpha"` or `"beta"`.
        - `phylo` : `True` if metric requires a phylogenetic tree; `False` otherwise.
        - `weighted` : `True` if metric takes relative abundance into account; `False` if it only uses
          presence/absence.
        - `int_only` : `True` if metric requires integer counts; `False` otherwise.
        - `true_metric` : `True` if metric is a true metric and satisfies the triangle inequality;
          `False` if it is a non-metric dissimilarity; `NA` for alpha diversity metrics.
        - `values` : The values the metric is defined for: `"counts"` (whole numbers), `"presence"` (it
          reads only which features are present), `"nonneg"` (abundances, none below 0, as its sums,
          ratios, square roots or logs need) or `"any"` (any real values: Euclidean, Manhattan,
          Chebyshev, Minkowski, Gower, Lorentzian, chord and Mahalanobis distances). A `"nonneg"` metric
          refuses a `norm` that gives negative values (`"clr"`, `"rclr"`, `"log"`; see `list_norms()`),
          and a table with negative values: for log ratios, use Euclidean distance (the Aitchison
          distance, on CLR values), or `metric="aitchison"` or `"robust_aitchison"`.
        - `func` : The function for this metric, e.g. `mieco::faith`
        - `params` : Formal args for `func`, e.g. `["counts", "norm", "tree", "cpus"]`

        **`list_metrics()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_metric()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of metric IDs.
        - `val="name"` : A character vector of metric names.
        - `val="div"` : A character vector `"alpha"` and/or `"beta"`.
        - `val="phylo"` : A logical vector indicating which metrics require a tree.
        - `val="weighted"` : A logical vector indicating which metrics take relative abundance into
          account (as opposed to just presence/absence).
        - `val="int_only"` : A logical vector indicating which metrics require integer counts.
        - `val="true_metric"` : A logical vector indicating which metrics are true metrics and satisfy
          the triangle inequality, which work better for ordinations such as PCoA.

        If `nm` is set, then the names of the vector or list will be the metric ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.table`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_metric("otus")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/metrics.html
    """


@native
def match_norm(
    norm: str,
) -> Result:
    """Find and Browse the Normalizations.

    Programmatic access to the transformations that `norm` names, in `normalize()` and in every function
    with a `norm` argument.

    Parameters
    ----------
    norm : str
        The name of a normalization to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_norm()`**

        A `list` with the following elements.

        - `id` : Its ID, the value `norm` takes, e.g. `"clr"`
        - `name` : The normalization's name, e.g. `"Centered Log Ratio"`
        - `kind` : `"scaling"` (each sample's values divided by one number), `"presence"`,
          `"log_ratio"`, `"size_factor"` (each sample's counts divided by a library-size factor; see
          `size_factors()`), or `"none"`
        - `pseudocount` : Whether it uses `pseudocount`
        - `dense` : Whether zeros get a value, so that a sparse table becomes dense
        - `negative` : Whether it can give negative values (`"clr"`, `"rclr"` and `"log"`), which the
          metrics for abundances (see `list_metrics()`'s `values`) can't take

        **`list_norms()`**

        - `val="data.frame"` : A data.frame with the columns above.
        - `val="list"` : A list of objects as returned by `match_norm()`.
        - `val="id"` : A character vector of IDs.
        - `val="name"` : A character vector of names.

        Not every function takes every normalization: each function's `norm` argument says which it
        accepts, as do its choices in `mieco_schema()`. `normalize()` takes them all.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_norm("TSS")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/norms.html
    """


@native
def methods_text(
    x: Result,
    format: Literal["text", "markdown"] = "text",
) -> Result:
    """A Methods Paragraph for a Result.

    Describes how a result was made, as text for the methods section of a manuscript: one sentence per
    mieco function in the result's history (see mieco), each with the method's name, the call with the
    arguments that were given a value other than the default, and the method's references, followed by
    those references in full.

    Parameters
    ----------
    x : Result
        A mieco result (or a count table that mieco transformed).
    format : {"text", "markdown"}, default "text"
        `"text"` (the default) for plain text, or `"markdown"`, which marks code with backticks, sets
        journal names in italics and writes DOIs as links.

    Returns
    -------
    Result
        Of kind `methods_text`.

        A character vector of class `mieco` (kind `methods_text`). Its first value, named `text`, is the
        paragraph. The others are the references it cites, in full, sorted and named by their keys in
        `list_references()`. `print()` wraps it to the width of the console; `writeLines()` writes one
        value per line.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> ord = mieco.pcoa(dm, n_axes=3)
    >>> r = mieco.methods_text(ord)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/methods_text.html
    """
