# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' How mieco's Functions Fit Together
#'
#' Almost every function in mieco takes one of a few kinds of object and
#' returns one of a few kinds. Knowing a function's kinds tells you what
#' can come before it and after it, and which functions can stand in for
#' each other.
#'
#' @details
#'
#' **The kinds**
#'
#' | Kind | What it is | `kind` | Made by |
#' | :--- | :--------- | :----- | :------ |
#' | Count table | Samples by features: a matrix or any of the **Input Types** | none, or `table` | you; [rarefy()], [normalize()], [replace_zeros()], [batch_correct()] return one |
#' | Sample values | One number per sample (per metric) | `alpha` (a numeric vector) | [alpha_div()] and the metrics' functions, such as [shannon()] |
#' | Distances | A value for each pair of samples, or of features | `dist` (a `dist`) | [beta_div()] and the metrics' functions; [feature_assoc()]; [nmit()] |
#' | Ordination | Coordinates of the samples on a few axes | `ord` (a matrix) | [dist_ord()], [count_ord()] and their methods |
#' | Test | One hypothesis, tested by permutation | `test` (a list) | [dist_test()] and its methods; [moran_i()], [nodf_test()], [procrustes_test()] |
#' | Alpha test | A row per metric (and comparison) | `alpha_test` (a data frame) | [alpha_test()] and its tests |
#' | Feature table | A row per feature, with a `feature` column | `features` (a data frame) | [da_test()] and its methods (also `da`); [simper()], [core_features()], [core_occupancy()], [decontam()], [niche_breadth()], [neutral_model()], [coda_lasso()], [elastic_net()] |
#' | Types | A community type for each sample | `types` (a data frame) | [dmm()], [enterotype()] |
#' | Network | Features joined by their associations | `network` (a list) | [assoc_network()] |
#' | Model | A fitted predictor, for `predict()` | `model` | [random_forest()], [coda_lasso()], [elastic_net()], [splsda()], [diablo()] |
#'
#' Some results are of a kind of their own, outside these: [mantel_correlogram()]
#' (a row per distance class; [phylo_signal()]'s is one too), [distance_decay()] (a row per group's fit,
#' so not a `test`, which promises one row) and [coinertia()] (a list holding two ordinations and
#' an RV test, kind `rv_test`), among others.
#'
#' A result made with `split` (one analysis per level of a column, see
#' [mieco_split]) keeps the kinds that it has without, and has a last one,
#' `split`.
#'
#' Every result has the one class `mieco`, ahead of the class of what it
#' is (`matrix`, `dist`, `data.frame`). Its kinds are in its `.mieco`
#' attribute (see [mieco]), the most specific first: the function or
#' method that made it, such as `permanova`, then the kinds above. Test
#' for a kind with `is_mieco(x, "test")`. The same attribute lists the
#' plots that draw the result (see [plot.mieco()] and [mieco_plots]).
#'
#' **What follows what**
#'
#' ```
#' count table --+-- alpha_div() ----> sample values --- alpha_test() --> alpha test
#'               |
#'               +-- beta_div() -----> distances --+---- dist_ord() ----> ordination
#'               |                                 +---- dist_test() ---> test
#'               |
#'               +-- count_ord() ----> ordination
#'               +-- da_test() ------> feature table
#'               +-- feature_assoc() > distances ------- assoc_network() > network
#'               +-- dmm(), enterotype() --------------> types
#'               +-- random_forest(), coda_lasso() ----> model
#' ```
#'
#' A count table can first pass through [rarefy()], [normalize()],
#' [replace_zeros()] or [batch_correct()], each of which returns another
#' count table. Functions that describe the samples take the sample
#' metadata as `groups` and `data` (see [list_wrappers()]).
#'
#' **The same table from any method**
#'
#' Within a kind, methods report different columns. Three functions return
#' the columns they share, under the same names, so that results can be
#' compared or stacked:
#'
#' * `as.data.frame()` on a test: `test`, `stat_name`, `statistic`,
#'   `p_value`, `z`, `n_perm`.
#' * [alpha_table()] on an alpha test: `metric`, `comparison`, `effect`,
#'   `statistic`, `p_value`, `p_adjusted`.
#' * [da_table()] on a differential abundance result: `feature`,
#'   `covariate`, `effect`, `p_value`, `p_adjusted`, `reject`.
#'
#' **Names**
#'
#' * A published method keeps its name: [pcoa()], [linda()], [sparcc()],
#'   [combat()].
#' * A general procedure applied to one kind is named for the kind:
#'   [alpha_kruskal()], [da_ttest()], [replace_zeros_czm()].
#' * A wrapper is named for what goes in and what comes out
#'   ([dist_ord()], [count_ord()], [dist_test()], [alpha_test()]), or for
#'   what it does to a count table ([normalize()], [replace_zeros()],
#'   [batch_correct()]).
#' * A statistic and its test are a pair: [nodf()] and [nodf_test()].
#' * A named variant of a method is a function of its own, `<method>_<variant>`
#'   ([edger_lrt()], [mantel_partial()], [secom_dcor()]), so that every
#'   entry of a wrapper's list is a function. An argument chooses among
#'   options the method's references also treat as an option
#'   (`mantel(method = )`, `permdisp(type = )`).
#' * A metric is named without a suffix ([bray()], [euclidean()]). The
#'   `_distance` suffix is only for a bare name that is taken or would
#'   mislead: [philr_distance()] ([philr()] is the transform),
#'   [mahalanobis_distance()] (`stats::mahalanobis()` is in R), and
#'   [chisq_distance()] (which is not the square root of
#'   [squared_chisq()]).
#' * Functions that draw start with `plot_` and name the figure:
#'   [plot_heatmap()], [plot_scatter()], [plot_volcano()] (see
#'   [mieco_plots]); likewise those that draw a table of counts or a tree,
#'   [plot_abundance()], [plot_composition()], [plot_ternary()],
#'   [plot_tree()].
#' * No name is one that R itself exports (base, stats, graphics, utils
#'   and the other packages that come with R). Names shared with other
#'   packages, such as vegan's `rda()` and `mantel()`, are kept: they are
#'   the methods' names.
#'
#' @seealso [list_wrappers()] and [list_methods()] for the wrappers and
#'   their methods.
#'
#' @name mieco_kinds
#' @aliases kinds
NULL
