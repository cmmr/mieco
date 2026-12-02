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
#' | Kind | What it is | Class | Made by |
#' | :--- | :--------- | :---- | :------ |
#' | Count table | Samples by features: a matrix or any of the **Input Types** | none | you; [rarefy()], [normalize()], [replace_zeros()], [batch_correct()] return one |
#' | Sample values | One number per sample (per metric) | none (numeric) | [alpha_div()] and the metrics' functions, such as [shannon()] |
#' | Distances | A value for each pair of samples, or of features | `mieco_dist` (a `dist`) | [beta_div()] and the metrics' functions; [feature_assoc()]; [nmit()] |
#' | Ordination | Coordinates of the samples on a few axes | `mieco_ord` (a matrix) | [dist_ord()], [count_ord()] and their methods |
#' | Test | One hypothesis, tested by permutation | `mieco_test` (a list) | [dist_test()] and its methods; [moran_i()], [nodf_test()], [procrustes_test()] |
#' | Alpha test | A row per metric (and comparison) | `mieco_alpha_test` (a data frame) | [alpha_test()] and its tests |
#' | Feature table | A row per feature, with a `feature` column | `mieco_features` (a data frame) | [da_test()] and its methods (also `mieco_da`); [simper()], [core_features()], [decontam()], [niche_breadth()], [neutral_model()], [coda_lasso()] |
#' | Types | A community type for each sample | `mieco_types` (a data frame) | [dmm()], [enterotype()] |
#' | Network | Features joined by their associations | `mieco_network` | [assoc_network()] |
#' | Model | A fitted predictor, with a `predict()` method | `mieco_model` | [random_forest()], [coda_lasso()], [splsda()], [diablo()] |
#'
#' Each result also has its own class first, such as `mieco_permanova`,
#' for its `print()` and `plot()` methods. Test for the kind with
#' `inherits(x, 'mieco_test')`.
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
#' * Functions that only draw end in `_plot`: [tree_plot()],
#'   [ternary_plot()], [composition_plot()], [abundance_plot()],
#'   [frequency_plot()].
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
