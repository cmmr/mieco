# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Splitting an Analysis by a Column
#'
#' With `split`, a function runs its analysis once within each level of a
#' column of the sample metadata (each body site, each sex, each time
#' point), on that level's samples alone, and returns the results together:
#' one table, with p-values adjusted over all the levels, and plots with a
#' panel per level. `split_level()` takes one level's result back out.
#'
#' What takes `split`, and which plots of its result show the levels, is in the
#' table under "What can be split": tests of diversity, of distances and of
#' differential abundance, ordinations, curves, models of the features and of
#' the samples, source tracking, random forests, and two plots of a count
#' table. [mieco_schema()]'s entries say so for a program (`split`).
#'
#' @section What can be split:
#'
#' Every function that takes `split` (or, of [envfit()], [ord_surface()] and
#' [ord_biplot()], that goes through the levels of a split ordination). A plot
#' in the column "For one level only" is an error for a split result: take the
#' level out with `split_level()`.
#'
#' `r split_help_md()`
#'
#' [alpha_table()], [da_table()] and [pairwise_letters()] read every level of
#' a split result. Any other function that is given one stops, and names
#' `split_level()`.
#'
#' @section Splitting:
#'
#' `split = "Body Site"` runs the function within each level of that column,
#' as if it were called on each level's samples alone, and combines what
#' it returns:
#'
#' * **One result, of the same kind.** Every table has the split column
#'   first, a factor in the order of the levels (a factor's own, else
#'   sorted), and a column `reason` last. [split_level()] gives one level's
#'   ordinary result.
#' * **P-values are adjusted over all the levels** (`split_adjust = "all"`,
#'   by `p_adjust`): `p_adjusted` corrects for every level tested, within
#'   each metric (and model term), and for differential abundance for every
#'   feature of every level. Where a pairwise test compares several
#'   pairs, over every pair of every level. With `split_adjust = "level"`,
#'   each level is adjusted alone. `p_value` is never adjusted.
#' * **A level that can't be tested** (one group only, too few samples) is a
#'   row of `NA`s, with the `reason`, and doesn't count in the adjustment.
#' * **Plots** draw a panel per level, or one figure with the levels inside
#'   it. A plot that can do neither is an error that names those that can.
#'
#' **`split` is not `strata`.** `strata` belongs to one test of all the
#' samples, which compares only samples of the same block (a subject, a
#' study): one p-value, for "does the effect hold, given that the blocks
#' differ?". `split` makes a separate analysis in each level: a p-value per
#' level, for "what is the effect in each level?". Both can be given, for
#' different columns.
#'
#' **Separate tests don't compare the levels.** An effect that is
#' significant in the gut and not in the mouth is not evidence that the two
#' sites differ: the difference between significant and not significant may
#' itself be far from significant. To ask whether the effect differs
#' between levels, fit one model with the interaction, such as `alpha_lm(x,
#' ~ diet * site, data)`, `permanova(dm, ~ diet * site, data, by =
#' "margin")` or `da_lm(counts, ~ diet * site, data)`. [print()] ends with
#' that call, in your columns' names. See [mieco_split] for an example.
#'
#' @section Details of the split:
#'
#' **Levels.** `split` takes the name of a column of `data`, or one value
#' per sample, as `groups` does: a factor, text, logicals, or numbers with
#' few different values (time points). Samples with a missing value in it, or in any
#' other variable of the call, are left out with one warning, before the
#' split (see [mieco_missing]). It can't be a column that the call uses
#' otherwise (`groups`, `strata`, `subjects`, a term of the model). To split
#' by two columns, combine them: `split = interaction(meta$site, meta$sex)`.
#'
#' **Each level's numbers** are exactly those of the same call on its samples
#' alone, whatever the other levels are: levels of `groups` that a level of
#' the split doesn't have are dropped there, and every level uses the call's
#' own `seed`. Levels run one after another, each with all the threads of
#' `cpus`; results are the same for any number.
#'
#' **Adjustment.** Which tests are adjusted together: each metric's, over all
#' levels, apart from the other metrics; of a model, each term's; the pairs
#' of groups apart from the overall tests; for differential abundance, the
#' features of all levels, for each coefficient (as each method does within
#' one table: [maaslin2()] and [maaslin3()] over the coefficients too). Adjusting over the levels keeps the
#' chance of any false positive in the figure as low as promised;
#' adjusting within each level suits levels that are separate studies, each
#' read by itself. With `p_adjust = "none"`, nothing is adjusted.
#'
#' **Warnings** that several levels give are given once, naming the levels.
#' When no level can be tested, that is an error, the function's own.
#'
#' **The result's attributes** are those of the unsplit function that hold
#' for every level (its settings and its other tables, such as `pairwise`),
#' and:
#'
#' * `split`: a list of `by` (the column's name, or `NULL` for values),
#'   `column` (its name in the tables: `by`, with `split_` before it when a
#'   table has a column of that name; `"split"` for values), `levels` (a data
#'   frame with a row per level: its number of samples, `n_samples`, whether
#'   it was `tested`, and the `reason` when not), `adjust` (`"all"` or
#'   `"level"`) and `p_adjust` (the method), both `NULL` for an analysis without
#'   p-values, `samples` (each sample's level, in the order of the input, `NA`
#'   for those left out), `fn` (the function), and, for a function whose
#'   decisions or adjustment stay each level's own, `own` (why).
#' * `fits`: the levels' own results, named by level.
#'
#' `as.data.frame(x, part = "levels")` gives the levels' table;
#' [result_parts()] lists the others.
#'
#' @section Tests of distances:
#'
#' Each level's test is of the distances between its own samples, a part of
#' `dm`: an ordinary test of that level. `strata` and `plots` keep their
#' meaning within it: `permanova(dm, 'treatment', meta, plots = 'subject',
#' split = 'site')` permutes whole subjects in each site.
#'
#' The result of a test is a list, but a split result is a data frame, with
#' a row per level: the columns that `as.data.frame()` gives of the test,
#' `p_adjusted`, and the effect size where it isn't the statistic
#' (`r_squared` of [permanova()], `a` of [mrpp()]). `as.data.frame(x, part =
#' )` gives the other tables of all levels, `"table"` (the model's terms, each
#' adjusted over the levels), `"pairwise"` and [mirkat()]'s `"kernels"`; other
#' fields, such as [anosim()]'s `ranks`, are in each level's own result
#' ([split_level()]).
#'
#' **Permutations.** The smallest p-value that a permutation test can give
#' is 1 / (`permutations` + 1), so that adjusted (by Holm's method or
#' Bonferroni's) over `m` tests, nothing is below `m` / (`permutations` + 1):
#' with the default 999, more than 50 tests can't reach 0.05, and ten levels
#' of four groups already have 60 pairs. A warning then says how many
#' permutations are needed. A `permutations` matrix, which is for all the
#' samples, can't be split.
#'
#' **Levels of different sizes.** An \eqn{R^2} is larger by chance in a level
#' of few samples. The chart of a split test shows, behind each level's dot,
#' the range that 95% of its permutations are in: compare the dot with that
#' before comparing it with another level's.
#'
#' @section Differential abundance:
#'
#' **Over all levels, or within each?** The two answer different questions.
#' Over all levels (the default), the table is one list of findings, of
#' which a share of at most `alpha` is expected to be false: "which features
#' differ somewhere?". One threshold then serves every level, and one line
#' every volcano plot. But the Benjamini-Hochberg adjustment (the default
#' `p_adjust`) shares it out: a level full of real differences lowers the bar
#' for the others, among whose findings more than `alpha` may be false, and a
#' level without any raises it. `split_adjust = "level"` keeps the promise
#' within each level, "which features differ in the gut?", as if it were a
#' study of its own, and says nothing of the whole: over many levels without
#' any true difference, some will have findings. Choose before looking at
#' the results. (Holm's and Bonferroni's methods don't share out: over all
#' levels, they are only stricter.)
#'
#' **Features that a level lacks.** A feature with no counts in any of a
#' level's samples is left out of its analysis, as it is not in the table of
#' a study of that level alone. (A method that replaces zeros would test it,
#' on nothing but the samples' depths.) It has a row all the same, last among
#' the level's, with `NA`s and the `reason`, as have the features that the
#' method itself couldn't test there, or filtered. A level's result
#' ([split_level()]) is therefore that of the same call on its samples and the
#' features they have. A `pseudocount` of `"auto"`, size factors, dispersions
#' and the like are each level's own.
#'
#' **What a coefficient compares.** Models take the first group as the
#' reference; in a level that has no sample of it, that is the next one, and
#' the coefficients of that level are other comparisons than those of the
#' rest. A warning says so. Tests of two groups compare the first with the
#' others, or the two of a level: give `contrast` to compare the same two
#' everywhere.
#'
#' **Methods whose decisions are not an adjusted p-value.** [ancom()] counts
#' rejected log ratios, so it decides within each level, and `split_adjust =
#' "all"` is an error. The `reject` of [fastancom()] and [lefse()] is each
#' level's own too, while `p_adjusted` is adjusted as you ask.
#' [dirmult_ttest()], whose interval must also exclude 0, [maaslin3()] and
#' the sensitivity analysis of [ancombc2()] decide again from the p-values
#' adjusted over the levels. The features that [deseq2()]'s independent
#' filter leaves out, by a cutoff that it chooses in each level, stay out.
#' [ancombc_pairwise()] and the other post-hoc tests take one level's result.
#'
#' **What it takes.** One fit of the method per level, one after another,
#' each with all the threads of `cpus`. A level has fewer samples than the
#' whole, so that a split takes less than as many times longer as there are
#' levels for most methods: with 200 samples of 300 features in 5 levels, up
#' to about 5 times the unsplit analysis, and still a second or less. The
#' slow methods are slow here too: [dirmult_lm()] (1.5 times), and above all
#' [rademu()], whose fits are harder with few samples (8 times). Rare
#' features, of which a level has more, cost time and power: leave them out
#' first ([filter_features()]). The result keeps every level's own fit.
#'
#' @section Splitting other analyses:
#'
#' `split = "Body Site"` runs the function within each level of that column,
#' as if it were called on each level's samples alone, and combines what it
#' returns.
#'
#' * **The result** is a table of every level's rows, with the split column
#'   first, a factor in the order of the levels (a factor's own, else
#'   sorted), and a column `reason` last. `as.data.frame(x, part = )` gives
#'   its other tables in the same way ([result_parts()] lists them), and
#'   `part = "levels"` the levels with their numbers of samples. A result
#'   that is a list or a matrix without `split` is a table with it.
#' * **[split_level()]** gives one level's ordinary result: exactly that of the
#'   same call on its samples. What the function chooses from the data
#'   (`"auto"`, the depths of a curve, the detection limits) or draws from
#'   it (a null model's pool) is each level's own.
#' * **A level that can't be analysed** (too few samples, one group) is a row
#'   of `NA`s, with the `reason`.
#' * **Samples with a missing value** in the split column are left out, with a
#'   warning.
#' * **Plots** draw a panel per level, on shared axes, or one figure with the
#'   levels inside it. A plot that can do neither is an error that names those
#'   that can (see [mieco_split]).
#'
#' `split` or `groups`? `groups` are compared within one analysis and one plot
#' (a curve for each); `split` makes an analysis, and a panel, for each level.
#' Both can be given, for different columns.
#'
#' @section Splitting an ordination:
#'
#' `split = "Body Site"` ordinates each level of that column of `data` on its
#' own: the distances between the level's samples, or its part of the count
#' table, as if there were no others. (A feature that none of its samples has
#' stays in the table, as zeros.)
#'
#' * **The result** is a table of every level's scores, with the split
#'   column first. `as.data.frame(x, part = )` gives the other tables of
#'   every level too: the `axes` and their share of the variance, the
#'   `loadings`, the constraints (`biplot`), and `fit`, which has a row per
#'   level (R-squared, stress, ...). [split_level()] gives one level's
#'   ordination.
#' * **The axes of different levels are not the same axes.** Each ordination
#'   finds the directions in which its own samples differ, and their signs
#'   and (for [nmds()], [tsne()], [umap()] and the like) rotation are
#'   arbitrary. What can be compared is the picture: how well groups separate,
#'   which samples stand apart, how much the first axes explain. To place the
#'   samples of every level on the same axes, ordinate them together, without
#'   `split`, and colour them by it.
#' * **A level with too few samples** for the method, or whose samples don't
#'   differ, has the `reason` in place of scores.
#' * **What is fitted to it follows.** [envfit()], [ord_surface()] and
#'   [ord_biplot()] of a split ordination fit each level's variables or
#'   features to that level's axes, and give a split result, with p-values
#'   adjusted over the levels.
#' * **The plot** ([plot_scatter()]) is a panel per level, with axes of its
#'   own, one colour per group in all, and one legend. `ellipses`, `hulls`,
#'   `spiders` and biplot arrows are each level's, and [plot_envfit()] and
#'   [plot_contour()] with `add = TRUE` draw over the panels.
#'
#' @section Plots:
#'
#' A split result's plots are those of the ordinary result, in one figure
#' with one title, legend and caption:
#'
#' * [plot_box()], [plot_scatter()] and [plot_curve()] draw a panel per
#'   level, titled with it. Panels share their axes, so that they can be
#'   compared: every panel keeps a place for every group. A level that
#'   couldn't be tested has a panel too, with the reason.
#' * [plot_forest()] draws one forest, with the pairs of each level under
#'   its name.
#' * [plot_dotchart()], the default for tests of distances, draws a row per
#'   level, with its effect size and adjusted p-value (see [test_plots]).
#'   [plot_bar()] and [plot_null()] draw a panel per level.
#' * [plot_volcano()] and [plot_ma()] of differential abundance draw a panel
#'   per level, with `alpha`'s line in each. They name the 3 most significant
#'   features of each panel (`labels`), as many as have room. A model's panels
#'   show one coefficient (`covariate`), by default the first of the term of
#'   interest. Their other plots, with a row per feature, are for one level.
#' * [plot_scatter()] of an ordination, [plot_envfit()] and [plot_contour()]
#'   draw a panel per level, each with axes of its own. The functions' other
#'   plot, [plot_rank()], is for one level: it names features, by loadings on
#'   axes that differ between the levels.
#' * [plot_curve()] of the accumulation curves and the like, [plot_correlogram()]
#'   and [plot_volatility()] draw a panel per level, on shared axes, with a
#'   colour for each group throughout.
#' * Bars, and strips of points: [plot_bar()], [plot_box()] and [plot_scatter()]
#'   of [stochasticity_ratio()], [assembly_processes()], [icamp()] and
#'   [core_features()] draw a panel per level when the result has `groups`;
#'   without, one figure with a bar (box, strip) per level. [plot_curve()] of
#'   [core_features()] without `groups` has a curve per level, at `detection`.
#' * [plot_roc()] and [plot_pr()] of [random_forest()] draw one curve per level:
#'   of two classes, that of the second; of more, the macro-average ROC
#'   curve and the micro-average precision-recall curve.
#' * [plot_partition()] of [beta_partition_multi()] draws a bar per level.
#' * [plot_composition()] with `split` draws its bars in a panel per level;
#'   [plot_abundance()], a block of columns per level of one heatmap.
#'
#' P-values shown are the adjusted ones, over all the levels, as the caption
#' says. A single level is drawn as an ordinary plot.
#'
#' The figure takes the whole page. Beside the plot's own arguments:
#'
#' * `panels`: which levels to draw, by name or by number. `NULL` (the
#'   default) for all.
#' * `max_panels`: the most levels to draw, the first ones; the caption
#'   says how many are left out. Fewer are drawn where the page is too
#'   small for that many. Default: `12` (`50` for [plot_dotchart()], which
#'   takes a row per level, and for figures with a bar per level).
#' * `shared_axes`: which axes the panels share: `"both"`, `"x"`, `"y"` or
#'   `"none"`. `NULL` (the default) for the plot's own choice: `"both"`, but
#'   `"none"` for ordinations, and `"y"` for power curves, whose sample sizes
#'   are chosen from each level's.
#'
#' @param x  A result made with `split`.
#'
#' @param level  The level: its name (a value of the split column), or its
#'        number, in the order of `as.data.frame(x, part = "levels")`. A
#'        number that is a level's name (day `7`) is read as the name.
#'
#' @return `split_level()`: the level's own result, as the function returns
#'   it without `split`, for this level's samples: its p-values are
#'   adjusted within the level only, if at all. An error for a level that
#'   couldn't be tested, with the reason.
#'
#' @seealso [alpha_test()], [dist_test()], [da_test()], [mieco_plots]
#'
#' @references
#' `r mieco_refs('gelman2006', 'nieuwenhuis2011')`
#'
#' @name mieco_split
#' @export
#' @examples
#'     set.seed(1)
#'     meta <- data.frame(
#'       site = rep(c('gut', 'oral', 'skin'), each = 24),
#'       diet = rep(c('high', 'low'), 36) )
#'     shannon <- rnorm(72, 3, 0.4) + ifelse(meta$site == 'gut' & meta$diet == 'high', 0.6, 0)
#'
#'     # Does diet matter, in each body site?
#'     res <- alpha_wilcoxon(shannon, 'diet', meta, split = 'site')
#'     res
#'     plot_box(res)
#'
#'     # One body site's result.
#'     split_level(res, 'gut')
#'
#'     # Does the effect of diet differ between the sites? One model, with the
#'     # interaction: its row `diet:site`.
#'     alpha_lm(shannon, ~ diet * site, meta)
#'
#'     # Every pair of groups of every site is one family of tests.
#'     meta$dose <- rep(c('none', 'some', 'much'), 24)
#'     res <- alpha_kruskal(shannon, 'dose', meta, pairwise = TRUE, split = 'site')
#'     as.data.frame(res, part = 'pairwise')
#'     plot_forest(res)
#'
#'     # Do the communities differ with diet, in each site? Tests of the
#'     # distances, a row per site.
#'     counts <- matrix(rpois(72 * 20, 20), 72, 20, dimnames = list(NULL, paste0('f', 1:20)))
#'     gut_high <- meta$site == 'gut' & meta$diet == 'high'
#'     counts[gut_high, 1:4] <- counts[gut_high, 1:4] * 3
#'     res <- permanova(bray(counts), 'diet', meta, split = 'site')
#'     res
#'     plot(res)
#'
#'     # Which features? A volcano plot per site.
#'     res <- linda(counts, groups = 'diet', data = meta, split = 'site')
#'     head(res)
#'     plot_volcano(res)
#'
#'     # How many features would more samples of each site find?
#'     plot_curve(species_accumulation(counts, groups = 'diet', data = meta, split = 'site'))
#'
#'     # A heatmap with a block of columns per site.
#'     plot_abundance(counts, 'diet', meta, split = 'site')
#'
#'     # An ordination of each site's samples, in panels.
#'     counts <- matrix(rpois(72 * 10, 20), 72)
#'     counts[meta$diet == 'high', 1:3] <- 2 * counts[meta$diet == 'high', 1:3]
#'     ord <- pcoa(bray(counts), data = meta, split = 'site')
#'     plot_scatter(ord, 'diet', meta, ellipses = 'data')
#'     as.data.frame(ord, part = 'axes')
#'
split_level <- function (x, level) {

  stop_if_data(x)
  if (!is_mieco(x, 'split'))
    stop_input('`x` was not made with `split`: it has no levels to choose from.', arg = 'x')
  info <- split_info(x)
  i    <- split_pick(level, info, 'level', 1L)
  why  <- info$levels$reason[[i]]
  if (!info$levels$tested[[i]])
    stop_input(
      split_level_name(info, i), ' has no result', if (split_untested(info) == 'Not tested') ': it could not be tested', '. ', why, arg = 'level' )
  attr(x, 'fits', exact = TRUE)[[split_names(info)[[i]]]]
}



#' Splitting an Ordination
#'
#' @name split_ordination
#' @keywords internal
#'
#' @param split  To make a separate ordination of each level of a column of
#'        `data` (each body site, say): its name, or one value per sample. The
#'        result then has the scores of every level, and its plot a panel per
#'        level: see "Splitting an ordination" below. `NULL` (the default) for
#'        one ordination of all the samples.
#'
#' @param data  Only for `split`: a data frame of sample metadata with the
#'        column that it names, whose rows are matched to the samples by row
#'        name (else in their order).
#'
NULL


#------------------------------------------------------------------------------
# The functions that take `split`, and what split_run() needs to know of
# each. To make a function splittable (plans/facets.md, "How to add `split`
# to a family"): the arguments `split` and `split_adjust`, one line after
# mieco_begin(),
#
#   if (split_given(split, split_adjust)) return (split_run(environment()))
#
# and a row here:
#
#   input    The argument that holds the samples, as na_rule()'s `input`.
#   vars     The per-sample arguments, as na_rule()'s `vars`.
#   main     The name of the result's own table among its parts.
#   unit     The column that names the rows of a level: a level that can't be
#            tested gets a row for each of the units of the others (each
#            metric). NULL for one row.
#   tables   The tables with p-values, by part: the columns that tell apart
#            the families of the function's own adjustment, which are pooled
#            over the levels. (The others are only stacked.)
#   p_always Whether the function always takes `p_adjust`; else only with
#            `pairwise = TRUE`.
#   keep     The attributes that hold for every level: settings, which the
#            arguments decide.
#   draws    The argument that counts the draws behind a p-value (a
#            permutation or bootstrap test), and what they are called.
#   model    The function of the family that tests an interaction.
#   columns  By part, the columns that the adjustment fills, where they
#            aren't SPLIT_P_COLUMNS: a list of c(<p-values>, <adjusted>,
#            <decisions, or none>).
#   decide   A function (tables, fits, column, method) that makes again the
#            columns of the pooled tables that are neither.
#   own      Why the function's decisions can't be made from pooled p-values,
#            for one that has no adjusted p-values to pool.
#   more     A function (fit) that gives columns to add to the function's own
#            table, after its statistic.
#   absent   TRUE to leave the features that are 0 throughout a level out of
#            its count table, with rows that say so (R/split_da.r).
#
# And, for some functions only:
#
#   repeats  For a table in which one test fills several rows (envfit()'s
#            factors, a row per level of the factor): by part, the column
#            whose rows of one level of the split are one test.
#   refuse   The name of a function of a level's result that returns why the
#            level counts as untested after all, or NULL.
#   follows  TRUE for a function that has no `split` of its own: its `input`
#            is a split result, whose levels it goes through (split_follow()).
#   named    An argument by whose expression the function names its result.
#   rows     For a matrix as the result, what its row names are: a column of
#            the main table.
#   alone    A function (env) that names the arguments that this call takes for
#            `split` alone (`data`, of a function that refuses it otherwise):
#            they aren't passed on.
#   na_ok    The per-sample arguments in which a missing value says something
#            (sourcetracker()'s sinks), or which the function checks itself.
#   whole    The arguments that are for all the samples, and can't be split:
#            a list of what each is, by name.
#   empty    TRUE when a level whose table has no rows counts as untested, for
#            the reason that the function gave as its last warning.
#   makes    The name of a function (fit) that makes the result's own table (`main`), for a
#            result that has none with a row per level.
#   show     The further tables that print() shows, without p-values.
#   adjusts  The name of the function that reads `p_adjust`, for one that takes
#            other methods than p.adjust()'s.
#   floor    The tables whose p-values `draws` are behind, where not all.
#
# `input`, `own` and `keep` can be functions of the call (env).
#
# A function without p-values has no `tables`, and takes `split` alone:
#
#   if (!is.null(split)) return (split_run(environment()))
#------------------------------------------------------------------------------
split_fn <- function (vars, tables, input = 'x', main = 'tests', unit = 'metric', p_always = FALSE,  # nocov start: run when the package is built
                      keep = character(0), draws = NULL, model = 'alpha_lm',
                      columns = NULL, decide = NULL, own = NULL, more = NULL, absent = FALSE, ...)
  list(input = input, vars = vars, main = main, unit = unit, tables = tables,
       p_always = p_always, keep = keep, draws = draws, model = model,
       columns = columns, decide = decide, own = own, more = more, absent = absent, ...)

# An ordination, of distances or of counts.
split_ord <- function (input, vars = character(0), keep = character(0), tables = list(), model = NULL, ...)
  split_fn(vars, tables, input = input, main = 'scores', unit = NULL, keep = keep, model = model, refuse = 'split_no_axes', ...)  # nocov end

# A function of a count table (or `input`) without p-values.
split_plain <- function (vars, main, keep = character(0), ..., input = 'counts', tables = list())  # nocov start: run when the package is built
  split_fn(vars, tables, input = input, main = main, unit = NULL, keep = keep, model = NULL, ...)

# volatility(), first_differences(): `x` can name a column of `data`, whose rows
# are then the samples.
split_x_input <- function (env)
  if (is.character(env$x) && length(env$x) == 1L && !is.null(na_env_value(env, 'data'))) 'data' else 'x'  # nocov end

SPLIT_P_COLUMNS <- c('p_value', 'p_adjusted', 'reject')

SPLIT_FNS <- list(
  alpha_wilcoxon = split_fn(
    c('groups', 'subjects', 'strata'), list(tests = 'metric'),
    keep = c('paired', 'strata_method', 'conf_level') ),
  alpha_ttest    = split_fn(
    c('groups', 'subjects'), list(tests = 'metric'),
    keep = c('var_equal', 'paired', 'conf_level') ),
  alpha_kruskal  = split_fn('groups', list(tests = 'metric', pairwise = 'metric'), keep = 'posthoc'),
  alpha_cor      = split_fn('groups', list(tests = 'metric'), keep = c('correlation', 'conf_level')),
  alpha_lm       = split_fn(
    c('formula', 'groups'),
    list(tests = c('metric', 'term', 'covariate'), pairwise = 'metric', means = 'metric'),
    keep = c('formula', 'term', 'by', 'statistic', 'conf_level', 'mu', 'alternative', 'trend', 'random', 'reml') ),
  alpha_gam      = split_fn(
    c('formula', 'groups'),
    list(tests = c('metric', 'covariate'), smooths = c('metric', 'term'), pairwise = 'metric'),
    keep = c('formula', 'term', 'family', 'link', 'smoothing_method', 'select', 'gamma', 'conf_level') ),
  alpha_clme     = split_fn(
    c('formula', 'groups'), list(tests = 'metric', constraints = 'metric'), p_always = TRUE,
    keep = c('formula', 'term', 'statistic', 'n_bootstraps', 'p_value_bound', 'seed', 'conf_level', 'var_equal', 'random'),
    draws = c('n_bootstraps', 'bootstrap samples') ),

  # Ordinations of distances.
  capda         = split_ord('dm', c('groups', 'strata'), keep = 'n_perm', tables = list(fit = character(0)),
                            draws = c('permutations', 'permutations'), model = 'permanova'),
  capscale      = split_ord('dm', c('groups', 'formula')),
  dbrda         = split_ord('dm', c('groups', 'formula')),
  diffusion_map = split_ord('dm', keep = c('kernel', 'alpha')),
  isomap        = split_ord('dm'),
  largevis      = split_ord('dm', keep = 'init'),
  mds           = split_ord('dm', keep = 'n_starts'),
  nmds          = split_ord('dm', keep = c('n_starts', 'ties')),
  pacmap        = split_ord('dm', keep = c('init', 'mn_ratio', 'fp_ratio')),
  pcoa          = split_ord('dm', keep = 'correction'),
  phate         = split_ord('dm', keep = c('decay', 'gamma')),
  tsne          = split_ord('dm', keep = 'init'),
  umap          = split_ord('dm', keep = c('a', 'b', 'init')),

  # Ordinations of count tables.
  ca            = split_ord('counts'),
  cca           = split_ord('counts', c('groups', 'formula')),
  dca           = split_ord('counts'),
  dpcoa         = split_ord('counts'),
  lda           = split_ord('counts', 'groups'),
  oplsda        = split_ord('counts', 'groups'),
  pca           = split_ord('counts', keep = c('norm', 'scale')),
  plsda         = split_ord('counts', 'groups'),
  rda           = split_ord('counts', c('groups', 'formula')),
  rpca          = split_ord('counts'),
  rpca_phylo    = split_ord('counts'),
  splsda        = split_ord('counts', 'groups', keep = 'norm'),

  # What is fitted to an ordination: each level's, to its own.
  envfit        = split_fn('strata', list(variables = 'variable'), input = 'ord', main = 'variables', unit = NULL,
                           keep = 'n_perm', draws = c('permutations', 'permutations'), model = NULL,
                           repeats = list(variables = 'variable'), follows = TRUE),
  ord_surface   = split_fn(c('y', 'weights'), list(surfaces = 'variable'), input = 'ord', main = 'surfaces', unit = NULL,
                           keep = c('family', 'method', 'n_knots', 'bs', 'isotropic', 'select', 'fx', 'formula', 'n_grid', 'hull'),
                           model = NULL, follows = TRUE, named = 'y'),
  ord_biplot    = split_fn(character(0), list(), input = 'ord', main = 'arrows', unit = NULL, model = NULL, follows = TRUE, rows = 'feature') )


# Tests of distances: the overall tests over the levels, the terms of a
# model apart, the pairs of groups together (plans/facets.md).
SPLIT_FNS <- c(SPLIT_FNS, local({
  dist <- function (vars, tables = list(), ..., keep = character(0))  # nocov start: run when the package is built
    split_fn(vars, c(list(test = character(0)), tables), input = 'dm', main = 'test', unit = NULL,
             keep = c('permutation', keep), draws = c('permutations', 'permutations'), model = 'permanova', ...)
  pairs <- list(pairwise = character(0))
  list(
    permanova = dist(c('formula', 'groups', 'strata', 'plots'), c(list(table = 'term'), pairs), keep = 'by',
                     more = function (fit) list(r_squared = fit$r2)),
    anosim    = dist(c('groups', 'strata'), pairs),
    mrpp      = dist(c('groups', 'strata'), pairs, keep = 'weights', more = function (fit) list(a = fit$A)),
    permdisp  = dist(c('groups', 'strata'), c(list(table = 'term'), pairs), keep = c('type', 'bias_adjust'),
                     columns = list(pairwise = list(c('p_value', 'p_adjusted'), c('p_value_perm', 'p_adjusted_perm')))),
    mirkat    = dist(c('groups', 'formula', 'strata'), list(kernels = 'metric'), keep = c('p_method', 'omnibus')),
    mantel    = dist(c('y', 'strata'), keep = c(correlation = 'method', 'alternative')),
    mantel_partial = dist(c('y', 'given', 'strata'), keep = c(correlation = 'method', 'alternative')) )  # nocov end
}))


# Comparisons of two configurations of the same samples: a statistic and a
# p-value per level, as the tests of distances.
SPLIT_FNS <- c(SPLIT_FNS, list(
  procrustes_test = split_fn(
    c('target', 'strata'), list(test = character(0)), input = 'ord', main = 'test', unit = NULL,
    keep = 'permutation', draws = c('permutations', 'permutations'), model = NULL ),
  procrustes = split_ord('ord', 'target', keep = 'symmetric'),
  coinertia  = split_fn(
    'y', list(test = character(0)), main = 'test', unit = NULL, keep = c('x_method', 'y_method'),
    draws = c('permutations', 'permutations'), model = NULL, makes = 'split_rv_row' ) ))


# Correlograms: the distance classes of each level. The progressive
# adjustment (each class with the nearer ones) isn't p.adjust() of a column.
SPLIT_FNS <- c(SPLIT_FNS, local({
  own <- function (env) if (!isFALSE(env$progressive)) 'each class is adjusted with the nearer classes of its level (`progressive = TRUE`)'
  classes <- function (vars, input, ...) split_fn(  # nocov start: run when the package is built
    vars, list(classes = character(0)), input = input, main = 'classes', unit = NULL, p_always = TRUE,
    draws = c('permutations', 'permutations'), model = NULL, own = own, adjusts = 'correlogram_p_adjust', ... )
  list(
    mantel_correlogram = classes(c('y', 'strata'), 'dm', keep = c('method', 'alternative', 'progressive', 'n_perm', 'permutation')),
    phylo_signal       = classes('formula', 'counts', keep = c('method', 'alternative', 'progressive', 'n_perm', 'permutation', 'scale')) )  # nocov end
}))


# Curves, and models of features and of samples (plans/facets.md, "Phase 4").
SPLIT_FNS <- c(SPLIT_FNS, list(

  # Sampling effort.
  rarefaction_curve = split_plain(character(0), 'curves', c('analytic', 'times', 'average'), empty = TRUE),
  species_accumulation = split_plain('groups', 'curves', c('accumulator', 'conditioned', 'gamma', 'n_perm')),
  species_pool_accumulation = split_plain('groups', 'curves', c('n_perm', 'conf_level'), empty = TRUE),
  hill_extrapolation = split_plain(
    'groups', 'size', c('conf_level', 'n_bootstraps', 'incidence'), empty = TRUE, show = 'asymptotic',
    alone = function (env) if (!isTRUE(env$incidence)) 'data' ),
  permanova_power = split_plain(
    'groups', 'power', c('alpha', 'n_draws', 'permutations', 'replace', 'conf_level'), input = 'dm' ),
  alpha_power = split_plain(
    'groups', 'power', c('test', 'analytic', 'alpha', 'n_draws', 'conf_level', 'effect_type', 'power_target'), input = 'x' ),

  # Features against abundance.
  core_features     = split_plain('groups', 'features', c('detection', 'prevalence')),
  abundance_classes = split_plain('groups', 'features', c('abundant', 'rare', 'rule')),
  core_occupancy    = split_plain('groups', 'features', c('rule', 'increase')),
  neutral_model     = split_plain('groups', 'features', 'conf_level', show = 'fit'),

  # Samples and pairs of samples.
  assoc_cohesion    = split_plain(character(0), 'samples', c('null_model', 'n_draws')),
  beta_partition    = split_plain(
    character(0), 'pairs', 'index',
    whole = list(pairs = 'pairs of all the samples') ),
  beta_partition_multi = split_plain(character(0), 'value', c('index', 'n_sites', 'n_draws')),
  distance_decay    = split_fn(
    c('space', 'groups', 'strata'), list(fits = character(0), comparisons = character(0)), input = 'dm', main = 'fits',
    unit = NULL, p_always = TRUE,
    keep = c('model', 'fit', 'log_space', 'similarity', 'units', 'n_perm', 'permutation', 'n_draws'),
    draws = c('permutations', 'permutations'), floor = 'fits', model = NULL ),
  stochasticity_ratio = split_fn(
    'groups', list(comparisons = 'index'), input = 'counts', main = 'groups', unit = NULL, p_always = TRUE,
    keep = c('metric', 'null_model', 'abundance_weighted', 'n_draws', 'n_bootstraps'), model = NULL ),
  assembly_processes = split_plain(
    c('groups', 'beta_nti', 'rc_bray'), 'pairs', c('nti_threshold', 'rc_threshold', 'n_draws'), show = 'proportions',
    input = function (env) if (is.null(na_env_value(env, 'counts')) && !is.null(na_env_value(env, 'beta_nti'))) 'beta_nti' else 'counts' ),
  icamp = split_plain(
    'groups', 'pairs', c('index', 'max_distance', 'min_bin_size', 'nti_threshold', 'rc_threshold', 'conf_threshold', 'n_draws'),
    show = 'groups' ),

  # Sources and sinks: `NA` in `sources` marks a sink.
  sourcetracker = split_plain(
    'sources', 'proportions', c('depth', 'sink_depth', 'alpha1', 'alpha2', 'beta', 'n_draws', 'loo'), na_ok = 'sources' ),
  feast = split_plain('sources', 'proportions', na_ok = 'sources'),

  # Values that feed tests, and time.
  dysbiosis_score   = split_plain(
    c('groups', 'subjects'), 'samples', c('quantile', 'average', 'control'), input = 'dm',
    more = 'split_dysbiosis_columns' ),
  first_differences = split_plain(
    c('subjects', 'states'), 'differences', 'baseline', input = split_x_input,
    na_ok = c('subjects', 'states'), table_x = TRUE ),
  first_distances   = split_plain(
    c('subjects', 'states'), 'differences', 'baseline', input = 'dm', na_ok = c('subjects', 'states') ),
  volatility        = split_plain(
    c('subjects', 'states', 'groups'), 'means', c('conf_level', 'n_bootstraps'), input = split_x_input ),

  # Prediction.
  random_forest     = split_plain(
    c('y', 'folds'), 'importance',
    c('type', 'n_trees', 'max_features', 'min_samples_leaf', 'criterion', 'class_weight', 'n_folds'),
    show = 'performance' ) ))


# Differential abundance: over the levels and the features, for each
# coefficient of a model (R/split_da.r).
SPLIT_FNS <- c(SPLIT_FNS, local({
  da <- function (vars, tables = list(tests = character(0)), ..., keep = character(0), model = 'da_lm')  # nocov start: run when the package is built
    split_fn(vars, tables, input = 'counts', unit = c('feature', 'covariate', 'term'), p_always = TRUE, absent = TRUE,
             keep = c('alpha', 'log_base', keep), model = model, ...)
  lm <- function (id, ..., vars = NULL, tables = NULL, keep = character(0))
    da(c('formula', 'groups', vars), c(list(tests = 'covariate'), tables), ..., keep = c('formula', 'term', keep), model = id)
  all  <- character(0)
  each <- function (tb) setdiff(names(tb), SPLIT_PAIR_COLUMNS)
  tests_of <- function (...) list(tests = list(...))
  list(
    da_wilcoxon = da(c('groups', 'subjects', 'strata'), keep = c('contrast', 'paired', 'strata_method', 'norm')),
    da_ttest    = da(c('groups', 'subjects'), keep = c('contrast', 'paired', 'norm', 'var_equal', 'conf_level')),
    da_lm       = da(c('formula', 'groups'), list(tests = c('covariate', 'term'), pairwise = each, means = each),
                     keep = c('formula', 'term', 'by', 'statistic', 'norm', 'conf_level', 'mu', 'alternative', 'trend', 'random', 'reml')),
    linda       = lm('linda', keep = c('zero_handling', 'outlier_pct', 'random')),
    limma       = lm('limma', tables = list(f_test = all), keep = c('contrast', 'norm', 'conf_level')),
    limma_voom  = lm('limma_voom', tables = list(f_test = all), keep = c('contrast', 'norm')),
    edger       = lm('edger', tables = list(f_test = all), keep = c('contrast', 'norm', 'robust')),
    edger_lrt   = lm('edger_lrt', tables = list(lr_test = all), keep = c('contrast', 'norm')),
    edger_exact = da('groups', keep = c('contrast', 'norm')),
    deseq2      = lm('deseq2', keep = c('contrast', 'norm', 'test')),
    deseq2_lrt  = lm('deseq2', keep = c('contrast', 'norm', 'test')),
    maaslin2    = da(c('formula', 'groups'), keep = c('formula', 'term', 'norm', 'transform', 'analysis_method', 'random'), model = 'maaslin2'),
    maaslin3    = da(c('formula', 'groups'), keep = c('formula', 'term', 'norm', 'transform', 'random'), model = 'maaslin3',
                     columns = tests_of(c('p_value', 'p_adjusted')), decide = 'split_decide_maaslin3'),
    ancombc     = lm('ancombc', columns = tests_of(c('p_value', 'p_adjusted')), decide = 'split_decide_ancombc'),
    ancombc2    = lm('ancombc2', columns = tests_of(c('p_value', 'p_adjusted')), decide = 'split_decide_ancombc'),
    corncob     = lm('corncob', vars = 'phi_formula', keep = c('phi_formula', 'test', 'variability', 'seed'),
                     columns = tests_of(SPLIT_P_COLUMNS, c('phi_p_value', 'phi_p_adjusted', 'phi_reject'))),
    rademu      = lm('rademu', vars = 'subjects', keep = c('test', 'penalize', 'conf_level')),
    dirmult_lm  = lm('dirmult_lm', vars = c('load', 'load_sd'), keep = c('scale_model', 'scale_sd', 'se_type', 'n_draws', 'seed', 'random')),
    dirmult_ttest = da('groups', keep = c('contrast', 'scale_sd', 'conf_level', 'n_draws', 'seed'),
                       columns = tests_of(c('p_value', 'p_adjusted')), decide = 'split_decide_dirmult_ttest'),
    metagenomeseq = da('groups', keep = c('contrast', 'norm')),
    metagenomeseq_zig = lm('metagenomeseq_zig'),
    indicator_species = da(c('groups', 'strata'), keep = c('index', 'permutation'), draws = c('permutations', 'permutations')),
    # Decided by W, or the LDA score: `reject` stays each level's own.
    # (fastancom() tests a variable of its formula, not an interaction.)
    fastancom   = lm('da_lm', columns = tests_of(c('p_value', 'p_adjusted')), keep = c('detect_rate', 'ref_rate')),
    lefse       = da(c('groups', 'subgroups'), keep = c('lda_threshold', 'wilcoxon_alpha', 'seed'),
                     columns = tests_of(c('p_value', 'p_adjusted'))),
    ancom       = da('groups', list(), keep = c('sig_test', 'tau', 'theta'),
                     own = 'ANCOM counts, for each feature, its rejected log ratios (W)') )  # nocov end
}))

# The columns of da_lm()'s pairs and means that aren't what sets one pair or
# mean apart from the others: the groups, and the variables that `at` sets.
SPLIT_PAIR_COLUMNS <- c('feature', 'estimate', 'se', 'dof', 't', 'z', 'ci_lower', 'ci_upper', 'cohen_d',
                        'p_value', 'p_adjusted', 'reject')


# Whether a function was asked to split: its `split` isn't NULL. An error
# for a `split_adjust` with nothing to split.
split_given <- function (split, split_adjust) {
  if (!is.null(split)) return (TRUE)
  if (!identical(split_adjust, c('all', 'level')) && !identical(split_adjust, 'all'))
    stop_input('`split_adjust` is only used with `split`.', arg = 'split_adjust')
  FALSE
}


# For a function that goes through the levels of its input `ord`: whether it
# is a split result. `p_adjust` and `split_adjust` are only for one.
split_follows <- function (ord, no_method, split_adjust) {
  if (is_mieco(ord, 'split')) return (TRUE)
  what <- if (!no_method) 'p_adjust' else if (!identical(split_adjust, c('all', 'level'))) 'split_adjust'
  if (!is.null(what))
    stop_input('`', what, '` is only used with an `ord` made with `split`.', arg = what)
  FALSE
}


# `split_adjust`: 'all' (the default) or 'level'. Of a function whose
# decisions can't be pooled (`own`, why), the default is 'level', and 'all'
# an error.
split_scope <- function (v, own = NULL, fn = NULL) {
  if (identical(v, c('all', 'level'))) return (if (is.null(own)) 'all' else 'level')
  if (!is.null(own) && identical(v, 'all'))
    stop_input(
      fn, "() decides within each level, so `split_adjust` can't be \"all\": ", own,
      ', which is not an adjustment of p-values that can be pooled.', arg = 'split_adjust' )
  if (!is.character(v) || length(v) != 1L || is.na(v) || !v %in% c('all', 'level'))
    stop_input("`split_adjust` must be 'all' (over all the levels) or 'level' (within each).", arg = 'split_adjust')
  v
}



#------------------------------------------------------------------------------
# Runs the exported function whose environment is `env` once for each level
# of its argument `split`, on that level's samples, and combines the
# results into one of the same kind (see ?mieco_split).
#------------------------------------------------------------------------------
split_run <- function (env) {

  fn     <- get('.mieco_step', envir = env, inherits = FALSE)$fn
  spec   <- split_resolve(SPLIT_FNS[[fn]], env)
  split_lhs(env, fn, spec$input)
  rec    <- get('.mieco_step', envir = env, inherits = FALSE)
  args   <- setdiff(names(formals(get(fn, ENV))), c('split', 'split_adjust'))
  # (NULL, both, for a function without p-values.)
  tests  <- length(spec$tables) || !is.null(spec$own)
  scope  <- if (tests) split_scope(env$split_adjust, spec$own, fn)
  method <- if (tests) { if (is.null(spec$adjusts)) pairwise_method(TRUE, env$p_adjust, TRUE) else get(spec$adjusts, ENV)(env$p_adjust) }
  no_tree <- 'tree' %in% args && eval(quote(missing(tree)), env)

  # A vector is labelled by its variable's name, which each level's call
  # must have too (alpha_label()).
  label <- eval(call('substitute', as.name(spec$input)), env)
  named <- if (!is.null(spec$named) && !eval(call('missing', as.name(spec$named)), env))
    stats::setNames(surface_label(eval(call('substitute', as.name(spec$named)), env)), spec$named)


  #--------------------------------------------------------
  # The levels; the samples with a missing value left out.
  #--------------------------------------------------------
  src    <- if (isTRUE(spec$follows)) split_follow(env, spec$input)
  split_check(env, spec)
  tables_in <- isTRUE(spec$absent)
  # (One value for all the samples isn't a per-sample argument.)
  one    <- function (v) is.numeric(v) && length(v) == 1L
  vars   <- c(Filter(function (nm) !one(na_env_value(env, nm)), spec$vars), 'split')
  # (An `x` that is a table may have its samples in columns.)
  mrg    <- if (isTRUE(spec$table_x) && spec$input == 'x' && !(is.atomic(env$x) && is.null(dim(env$x)))) env$margin
  taxa   <- if (tables_in) split_taxonomy(env)  # (split_values() reads an object's table alone)
  before <- split_values(env, spec, mrg)
  kept   <- if (is.null(src)) na_rule(env, spec$input, setdiff(vars, spec$na_ok), margin = mrg)
  scan   <- sample_scan(env, spec$input, vars, margin = mrg)
  sv     <- split_values(env, spec, mrg)
  lev    <- if (is.null(src)) levels(before) else split_names(src$info)

  # The arguments to pass on: those given, and what reading `counts` has set
  # (a phyloseq object's margin and tree; a table's own tree, which goes with
  # its attributes).
  embedded <- if ('tree' %in% args && is.null(na_env_value(env, 'tree'))) attr(env$counts, 'tree', exact = TRUE)
  if (!is.null(embedded)) env$tree <- embedded
  given <- args[!vapply(args, function (nm) eval(call('missing', as.name(nm)), env), logical(1))]
  if (!spec$p_always && !isTRUE(env$pairwise)) given <- setdiff(given, 'p_adjust')
  if (no_tree && !is.null(na_env_value(env, 'taxa_dm'))) given <- setdiff(given, 'tree')
  if (!is.null(spec$alone)) given <- setdiff(given, spec$alone(env))
  if (is.null(scan) && is.null(src)) return (split_unread(env, fn, given))
  split_check_levels(lev, length(before))


  # A count table: its features, and in which levels each has any counts.
  # `margin` is that of the table as read.
  gone <- NULL
  if (tables_in) {
    scan  <- split_name_features(scan)
    gone  <- split_absent(scan, match(sv, lev), length(lev))
    given <- union(given, 'margin')
    env$margin <- scan$xs[[1L]]$margin
    if (!is.null(taxa)) env$taxonomy <- taxa(rownames(gone))
    split_bias_counts(env, scan)
  }


  #--------------------------------------------------------
  # Each level's own run.
  #--------------------------------------------------------
  runs <- lapply(seq_along(lev), function (i) {
    l    <- lev[[i]]
    kept <- sv %in% l
    n    <- sum(kept)
    if (!is.null(src) && is.null(src$fits[[l]]))
      return (split_error(src$info$levels$reason[[match(l, lev)]], src$info$levels$n_samples[[match(l, lev)]]))
    if (!n) return (split_error('None of its samples are left: each has a missing value.', 0L))
    run <- split_one(env, fn, given, scan, kept, spec$input, label, gone[, i], named, split_own(src, l, kept))
    why <- if (!is.null(spec$refuse) && is.null(run$error)) get(spec$refuse, ENV)(run$fit)
    if (is.null(why)) c(run, list(n = n)) else split_error(why, n)
  })
  if (spec$main == 'test')    runs <- lapply(runs, split_untestable)
  else if (isTRUE(spec$empty)) runs <- lapply(runs, split_empty, main = spec$main)
  by   <- if (!is.null(src)) src$info$by
          else if (is.character(env$split) && length(env$split) == 1L && !is.null(scan$df) && env$split %in% names(scan$df)) env$split
  what <- if (is.null(by)) '`split`' else paste0("'", by, "'")
  split_signal(runs, lev, what)

  ok <- vapply(runs, function (r) is.null(r$error), logical(1))
  if (!any(ok)) split_stop(runs, lev, what, if (is.null(method)) 'has a result' else 'could be tested')


  #--------------------------------------------------------
  # The tables, one level under the other.
  #--------------------------------------------------------
  fits   <- stats::setNames(lapply(runs[ok], `[[`, 'fit'), lev[ok])
  why    <- rep(NA_character_, length(lev))
  why[!ok] <- vapply(which(!ok), function (i)
    split_why(conditionMessage(runs[[i]]$error), split_facts(env, spec$vars, scan, sv %in% lev[[i]])), '')
  parts  <- unique(c(spec$main, unlist(lapply(fits, result_parts))))
  tables <- lapply(stats::setNames(parts, parts), function (p) lapply(fits, split_table, part = p, main = spec$main, more = spec$more, rows = spec$rows, makes = spec$makes))
  # (A level without a test still says which one it is.)
  if (spec$main == 'test') const <- tables$test[[1L]][c('test', 'stat_name')]
  if (tables_in) tables[[spec$main]] <- split_da_rows(tables[[spec$main]], fits, rownames(gone), !is.null(taxa))

  column <- split_column(by, unlist(lapply(tables, function (tb) lapply(tb, names))))
  tables <- lapply(names(tables), function (p) {
    tb <- split_stack(tables[[p]], lev, column, why, spec$unit)
    fam <- spec$tables[[p]]
    if (is.null(fam)) tb
    else split_p_adjust(tb, fam, column, scope, method, split_columns(spec, p), DA_REJECTS_BELOW[[fn]] %||% FALSE, fits, spec$repeats[[p]])
  })
  names(tables) <- parts
  if (!is.null(spec$decide) && scope == 'all')
    tables[[spec$main]] <- get(spec$decide, ENV)(tables[[spec$main]], fits, column, method)
  if (spec$main == 'test') tables$test[names(const)] <- lapply(const, rep, nrow(tables$test))

  info <- list(
    fn       = fn,
    by       = by,
    column   = column,
    levels   = split_levels_table(lev, column, vapply(runs, function (r) as.integer(r$n), 1L), ok, why),
    adjust   = scope,
    p_adjust = method,
    orders   = split_orders(scan),
    samples  = if (is.null(src)) split_samples(before, kept, names(before)) else src$info$samples )
  info$own <- spec$own  # (left out when NULL)
  if (length(spec$tables)) split_floor_warning(env, spec, tables, column, scope, method, fits)
  if (tables_in) split_reference_warning(fits, what)


  #--------------------------------------------------------
  # The result: the kind's own table and attributes.
  #--------------------------------------------------------
  first <- fits[[1L]]
  out   <- tables[[spec$main]]
  attr(out, 'method')    <- attr(first, 'method', exact = TRUE) %||% fn
  attr(out, 'n_samples') <- sum(info$levels$n_samples)
  # (A test's settings are fields of its list, not attributes.)
  field <- function (f, a) (if (is.list(f) && !is.data.frame(f)) unclass(f)[[a]]) %||% attr(f, a, exact = TRUE)
  as    <- names(spec$keep) %||% rep('', length(spec$keep))
  as    <- ifelse(nzchar(as), as, spec$keep)
  for (k in seq_along(spec$keep)) attr(out, as[[k]]) <- field(first, spec$keep[[k]])
  # The two groups that a level compares, when `contrast` doesn't name
  # them, are its own.
  if (length(unique(lapply(fits, attr, 'contrast', exact = TRUE))) > 1L) attr(out, 'contrast') <- NULL
  if (!is.null(method)) attr(out, 'p_adjust') <- method
  for (p in setdiff(parts, spec$main)) attr(out, p) <- tables[[p]]
  attr(out, 'split')     <- info

  # Each level's history says which level it is; the result's, how many
  # there were.
  attr(out, 'fits') <- lapply(stats::setNames(names(fits), names(fits)), function (l) {
    m <- attr(fits[[l]], '.mieco', exact = TRUE)
    m$history[[length(m$history)]]$split <- list(by = by, level = l)
    attr(fits[[l]], '.mieco') <- m
    fits[[l]]
  })
  same <- unique(lapply(fits, function (f) utils::tail(get_mieco(f, 'history'), 1L)[[1L]]$levels))
  if (length(same) == 1L) rec$step$levels <- same[[1L]]  # alpha_clme()'s order
  rec$step$split <- list(
    by = by, n_levels = length(lev), n_tested = sum(ok), adjust = scope, p_adjust = method )
  assign('.mieco_step', rec, envir = env)

  kind  <- mieco_kind(first)
  plots <- unique(c(split_own_plots(kind), unlist(lapply(fits, mieco_plots))))
  plots <- plots[vapply(plots, function (p) split_plot_tier(kind, p) != 'none', logical(1))]
  title <- mieco_info(first)$title
  new_mieco(out, c(kind, 'split'), plots = plots, base = 'data.frame',
            auto_title = if (!is.null(title)) split_title(title, info))
}


# What a level must hold for each function of SPLIT_FNS to give it a result,
# as far as it can be said before the run (split_outlook()): the fewest samples
# with which it can, whatever its other arguments (2 where it isn't listed; a
# model has more coefficients than one), and whether one value of `groups` (or
# `y`) in the whole level will do (alpha_cor()'s correlation is then NaN, not
# refused). Observed by
# tests/full/validation/test-schema_needs.r.
SPLIT_LEAST <- c(
  stats::setNames(rep(1L, 7L), c(
    'rarefaction_curve', 'species_accumulation', 'hill_extrapolation', 'core_features', 'abundance_classes',
    'plot_composition', 'plot_abundance' )),
  stats::setNames(rep(3L, 31L), c(
    'alpha_lm', 'alpha_gam', 'alpha_clme', 'permanova', 'anosim', 'mrpp', 'permdisp', 'mirkat', 'mantel', 'mantel_partial',
    'mantel_correlogram', 'species_pool_accumulation', 'assoc_cohesion', 'distance_decay', 'da_lm', 'linda', 'limma', 'limma_voom',
    'edger', 'edger_lrt', 'edger_exact', 'deseq2', 'deseq2_lrt', 'maaslin2', 'maaslin3', 'ancombc', 'ancombc2', 'rademu', 'dirmult_lm',
    'fastancom', 'ancom' )),
  corncob = 4L, metagenomeseq = 4L, metagenomeseq_zig = 4L )
SPLIT_ONE_GROUP <- c(
  'alpha_cor',
  'species_accumulation', 'species_pool_accumulation', 'hill_extrapolation', 'core_features', 'abundance_classes', 'core_occupancy',
  'neutral_model', 'distance_decay', 'stochasticity_ratio', 'assembly_processes', 'icamp', 'dysbiosis_score', 'volatility',
  'plot_composition', 'plot_abundance' )


# What SPLIT_FNS says of a function, for the call whose environment is `env`.
split_resolve <- function (spec, env) {
  for (nm in c('input', 'own')) if (is.function(spec[[nm]])) spec[nm] <- list(spec[[nm]](env))
  spec$vars <- setdiff(spec$vars, spec$input)
  spec
}


# An input error for a `split` that isn't one variable, or that is a
# column the call uses otherwise (the function's per-sample arguments, or
# its model).
split_check <- function (env, spec) {

  if (is.matrix(na_env_value(env, 'permutations')))
    stop_input(
      '`permutations` is a matrix for all the samples, which can\'t follow the split: ',
      'give the number of permutations.', arg = 'permutations' )
  for (nm in names(spec$whole)) if (!is.null(na_env_value(env, nm)))
    stop_input('`', nm, '` names ', spec$whole[[nm]], ", which can't follow the split: leave it out.", arg = nm)

  s <- env$split
  if (!is.atomic(s) || !is.null(dim(s)))
    stop_input('`split` must be the name of a column of `data`, or a vector with one value per sample.', arg = 'split')
  cols <- data_cols(env$data)
  if (is.character(s) && length(s) > 1L && !anyNA(s) && !is.null(cols) && all(s %in% cols) && length(s) != NROW(env$data))
    stop_input(
      '`split` takes one column. To split by the combinations of several, give ',
      '`split = interaction(', paste0('data[["', s, '"]]', collapse = ', '), ')`.', arg = 'split' )
  if (!is.character(s) || length(s) != 1L || is.na(s) || !s %in% cols) return (invisible())

  for (v in setdiff(spec$vars, 'term')) {
    a <- na_env_value(env, v)
    if (is_formula_string(a)) a <- tryCatch(eval(str2lang(a)), error = function (e) NULL)
    used <- if (inherits(a, 'formula')) all.vars(a)
            else if (is.character(a) && length(a) == 1L) a
    if (!s %in% used) next
    stop_input(
      '`split` and `', v, '` both use the column ', name_list(s), ', which has one value in ',
      'each level of the split. ',
      if (v == 'strata')
        paste0('`strata` makes one test of all the samples, compared within its blocks; ',
               '`split` makes a separate test in each level (see ?mieco_split). Give one of them.')
      else 'Give another column to one of them.', arg = 'split' )
  }
  invisible()
}


# An error for more levels, `lev`, than half the `n` samples.
split_check_levels <- function (lev, n) {
  if (length(lev) < 2L || !few_per_level(length(lev), n)) return (invisible())
  stop_input(
    '`split` has ', length(lev), ' different values among ', n, ' samples, ',
    'fewer than two samples each. Give a column of categories, such as a body site ',
    '(cut() makes them from numbers).', arg = 'split' )
}


# Each sample's level of `split`, a factor, as the group tests read
# `groups`: a factor's own levels (those with samples), else the sorted
# values.
split_values <- function (env, spec, margin = NULL) {
  s <- na_input_samples(env[[spec$input]], spec$input, env, margin)
  if (is.null(s))
    # Not an input of samples: the function's own error for it.
    stop_input('`', spec$input, '` can\'t be split: it must hold values of the samples.', arg = spec$input)
  v <- sample_values(env$split, 'split', env$data, s$n, s$labels, paste0('`', spec$input, '`'))
  if (all(is.na(v))) stop_input('`split` has no values: all are missing (NA).', arg = 'split')
  stats::setNames(alpha_factor(alpha_na_level(v)), s$labels)
}


# A model given as R's modelling functions take one, `dm ~ terms` (or
# `counts ~ terms`), perhaps with `data` second, where `groups` or `formula`
# is: made the arguments `input`, `formula` and `data`.
split_lhs <- function (env, fn, input) {
  f <- na_env_value(env, input)
  if (!inherits(f, 'formula') || length(f) != 3L) return (invisible())
  g <- na_env_value(env, 'groups')
  if (is.data.frame(g) && is.null(na_env_value(env, 'data'))) {
    env$data <- g
    assign('groups', NULL, envir = env)
    g <- NULL
  }
  ord_formula_check(fn, input, g, env$data)
  fd <- formula_dm(f, na_env_value(env, 'formula'))
  env[[input]] <- fd$dm
  env$formula  <- fd$formula
  invisible()
}


# Each sample's level, in the order of the function's input and named by
# sample: NA for the samples left out (those not `kept`, by na_rule()).
split_samples <- function (v, kept, labels) {
  if (!is.null(kept)) v[!kept] <- NA
  stats::setNames(v, labels)
}


# A level without a result: list(error, n).
split_error <- function (why, n) list(error = mieco_condition(
  why, c('mieco_input_error', 'mieco_error', 'error', 'condition') ), n = n)


# An ordination of one sample, or without axes, shows nothing: why (`refuse`,
# above).
split_no_axes <- function (fit) {
  if (nrow(fit) < 2L) return ('It has one sample, and an ordination needs at least two.')
  if (!ncol(fit)) 'Its samples don\'t differ, so the ordination has no axes.'
}


# For a function whose `input` is a split result (`follows`): the levels'
# own inputs, `fits`, and split_info(). In `env`, `input` becomes a table with
# a row per sample, by which the other arguments are matched, `split` the
# samples' levels, and `data` loses the split column, which has one value in
# each level.
split_follow <- function (env, input) {
  x    <- env[[input]]
  info <- split_info(x)
  s    <- info$samples
  env[[input]] <- matrix(0, length(s), 1L, dimnames = if (!is.null(names(s))) list(names(s), NULL))
  env$split    <- s
  if (!is.null(info$by) && info$by %in% data_cols(env$data) && !info$by %in% env$y)
    env$data <- env$data[, setdiff(colnames(env$data), info$by), drop = FALSE]
  tab <- if (!is.null(na_env_value(env, 'counts'))) na_input_samples(env$counts, 'counts', env, NULL)
  list(fits = attr(x, 'fits', exact = TRUE), info = info, input = input, counts = tab, n = length(s))
}

# Level `l`'s own input, of split_follow()'s `src`, and its samples' part of a
# count table, matched to them by name, else by position. NULL for a
# function that splits its input itself.
split_own <- function (src, l, kept) {
  if (is.null(src)) return (NULL)
  own <- stats::setNames(list(src$fits[[l]]), src$input)
  tab <- src$counts
  if (is.null(tab)) return (own)
  ids <- rownames(own[[1L]])
  if (!is.null(ids) && all(ids %in% tab$labels)) kept <- tab$labels %in% ids
  # (Another number of samples: the function's own error for it.)
  own$counts <- if (length(kept) == tab$n) na_input_subset(tab, kept) else tab$x
  own$margin <- tab$margin
  own
}


# The function `fn` run on the samples `kept`: list(fit) or list(error),
# with the warnings and messages it gave (`said`, conditions). `label` and
# `named`: how the caller wrote `input`, and another argument that the
# function labels its result by (`c(y = "ph")`). `gone` says which features of
# a count table have no counts in the level: they are left out of it. `own`:
# the level's own values of some arguments (split_own()), or NULL.
split_one <- function (env, fn, given, scan, kept, input, label, gone = NULL, named = NULL, own = NULL) {

  # The samples' arguments, in an environment of their own.
  sub <- new.env(parent = emptyenv())
  for (nm in given) assign(nm, get(nm, envir = env, inherits = FALSE), envir = sub)
  sample_subset(sub, scan, kept)
  split_droplevels(sub, scan)
  if (!is.null(gone)) split_drop_features(sub, scan, gone)
  for (nm in names(own)) assign(nm, own[[nm]], envir = sub)
  given <- union(given, names(own))

  # The call: fn(x = <x's own name>, groups = .groups, ...).
  ev  <- new.env(parent = ENV)
  xnm <- if (is.name(label)) as.character(label) else '.input'
  var <- stats::setNames(paste0('.arg_', given), given)
  if (length(named) && names(named) %in% given && !named %in% c(xnm, '')) var[[names(named)]] <- named
  for (nm in given) assign(if (nm == input) xnm else var[[nm]], get(nm, envir = sub), envir = ev)
  as  <- lapply(given, function (nm)
    if (nm != input) as.name(var[[nm]]) else if (is.name(label)) label else quote((.input)) )
  cl  <- as.call(c(list(as.name(fn)), stats::setNames(as, given)))

  .mieco_split_level <- TRUE  # for say_auto(): a call of its own
  said <- list()
  hear <- function (restart) function (cnd) {
    said[[length(said) + 1L]] <<- cnd
    invokeRestart(restart)
  }
  res <- withCallingHandlers(
    tryCatch(eval(cl, ev), error = identity),
    warning = hear('muffleWarning'), message = hear('muffleMessage') )
  if (!inherits(res, 'error')) return (list(fit = res, said = said))
  # An error that isn't mieco's (of poly() in a formula, with too few
  # values) is a warning too.
  if (!inherits(res, 'mieco_error')) said <- c(said, list(simpleWarning(conditionMessage(res))))
  list(error = res, said = said)
}


# A level's run of a distance test that returned a result with nothing in
# it (one group only, distances that are all alike), with a warning that says
# why: a level that couldn't be tested, with that as its reason.
split_untestable <- function (run) {
  fit <- run$fit
  if (is.null(fit$statistic) || !(is.na(fit$statistic[[1L]]) || length(fit$class_n) == 1L)) return (run)
  split_said_why(run, 'Its statistic is undefined.')
}

# A level's run whose table has no rows (its samples are empty, or too few to
# start a curve): one without a result, for the same reason.
split_empty <- function (run, main) {
  # (as.data.frame() of a result of several tables is the first with rows.)
  tb <- if (is.data.frame(run$fit)) run$fit else unclass(run$fit)[[main]]
  if (is.null(run$fit) || nrow(tb)) return (run)
  split_said_why(run, 'It has nothing to compute from.')
}

# A run as one that failed, for the reason that its last warning gave, or `why`.
split_said_why <- function (run, why) {
  heard <- vapply(run$said, inherits, logical(1), 'warning')
  said  <- vapply(run$said[heard], conditionMessage, '')
  c(split_error(if (length(said)) said[[length(said)]] else why, run$n), list(said = run$said[!heard]))
}


# The factors that the call uses, without the levels that the samples left
# don't have, as droplevels() would leave them.
split_droplevels <- function (sub, scan) {
  drop <- function (v) if (is.factor(v) && any(tabulate(v, nlevels(v)) == 0L)) droplevels(v) else v
  d <- scan$data
  if (is.data.frame(sub[[d]]))
    for (col in scan$datacols) sub[[d]][[col]] <- drop(sub[[d]][[col]])
  for (nm in intersect(names(scan$values), ls(sub, all.names = TRUE))) sub[[nm]] <- drop(sub[[nm]])
  invisible()
}


# The warnings and messages of the levels' runs, each different one given
# once, naming the levels it came from.
split_signal <- function (runs, lev, what) {
  said <- unlist(lapply(runs, `[[`, 'said'), recursive = FALSE)
  if (!length(said) || all(vapply(runs, function (r) !is.null(r$error), logical(1)))) return (invisible())
  from <- rep(lev, lengths(lapply(runs, `[[`, 'said')))
  text <- vapply(said, function (cnd) sub('\n$', '', conditionMessage(cnd)), '')
  key  <- paste(vapply(said, inherits, logical(1), 'message'), text, sep = '\r')
  for (k in unique(key)) {
    i   <- which(key == k)
    cnd <- said[[i[[1L]]]]
    at  <- unique(from[i])
    line <- paste0(split_where(at, length(lev), what), ': ', text[[i[[1L]]]])
    cnd$call <- NULL
    cnd$message <- line
    if (inherits(cnd, 'warning')) warning(cnd)
    else {
      cnd$message <- paste0(line, '\n')
      message(cnd)
    }
  }
  invisible()
}

# "In 2 of the 5 levels of 'Body Site' ('gut', 'skin')", or "In every level
# of ...".
split_where <- function (at, n, what) {
  if (length(at) == n && n > 1L) return (paste('In every level of', what))
  paste0('In ', if (n > 1L) paste0(length(at), ' of the ', n, ' levels') else 'the level', ' of ', what, ' (', name_list(at), ')')
}


# No level could be tested: the error of the first, as the function raises
# it; when they failed for different reasons, saying so.
split_stop <- function (runs, lev, what, could) {
  e   <- runs[[1L]]$error
  msg <- vapply(runs, function (r) conditionMessage(r$error), '')
  if (length(unique(msg)) > 1L)
    e$message <- paste0('None of the ', length(lev), ' levels of ', what, ' ', could, ". In '", lev[[1L]], "': ", msg[[1L]])
  stop(e)
}


# A table of one level's result, as as.data.frame() gives it, without the
# result's attributes; NULL when it has no such part. `main` is the name
# of the result's own table, which gets the columns that `more` gives; `rows`,
# if any, the column that its row names become; `makes` names the function that
# makes this table instead.
split_table <- function (fit, part, main, more = NULL, rows = NULL, makes = NULL) {
  own <- result_parts(fit)
  tb  <- if (part == main && !is.null(makes)) get(makes, ENV)(fit)
         else if (part %in% own) as.data.frame(fit, part = part)
         else if (part == main && !is.null(rows)) id_frame(unclass(mieco_plain(fit)), rows)
         else if (part == main) as.data.frame(fit)
  if (is.null(tb)) return (NULL)
  attributes(tb) <- attributes(tb)[c('names', 'row.names')]
  class(tb) <- 'data.frame'
  if (!is.null(more) && part == main) {
    if (is.character(more)) more <- get(more, ENV)
    at <- seq_len(match('statistic', names(tb), length(tb)))
    tb <- cbind(tb[at], more(fit), tb[-at], stringsAsFactors = FALSE)
  }
  # (What p-values of 0 are below is worked out again, over the levels.)
  tb[!endsWith(names(tb), '_bound')]
}


# What the tables of some functions get (`makes` and `more` of SPLIT_FNS).
# coinertia()'s RV test as as.data.frame() gives a test; without permutations,
# its RV alone.
split_rv_row <- function (fit) {
  if (!is.null(fit$test)) return (as.data.frame(fit$test))
  data.frame(
    test = 'rv_test', stat_name = 'RV', statistic = fit$rv, p_value = NA_real_, z = NA_real_, n_perm = 0L,
    n_samples = fit$n, stringsAsFactors = FALSE )
}

# Beside each sample's dysbiosis score: the cut-off, of this level's
# controls.
split_dysbiosis_columns <- function (fit) list(
  cutoff = attr(fit, 'cutoff', exact = TRUE) )


# The split column's name in the tables: the column's own, or, when a table
# has a column of that name, with "split_" before it.
split_column <- function (by, taken) {
  nm    <- if (is.null(by)) 'split' else by
  taken <- c(taken, 'reason', 'p_adjusted', 'n_samples', 'tested')
  while (nm %in% taken) nm <- paste0('split_', nm)
  nm
}


# The levels' tables `tabs` (named by level; NULL for a level without one)
# as one: the split column first, `reason` last. A level that wasn't tested
# (`why`, by level, isn't NA) has a row of NA for each of the others'
# `unit`s (several columns: each combination that a level has). A table's
# own column `reason` is that of its rows.
split_stack <- function (tabs, lev, column, why, unit) {

  cols  <- setdiff(unique(unlist(lapply(tabs, names))), 'reason')
  first <- Filter(Negate(is.null), tabs)[[1L]]
  unit  <- intersect(unit, cols)
  units <- if (length(unit)) unique(do.call(rbind, lapply(unname(Filter(Negate(is.null), tabs)), function (tb) {
    for (nm in setdiff(unit, names(tb))) tb[[nm]] <- NA_character_
    data.frame(lapply(tb[unit], as.character), stringsAsFactors = FALSE, check.names = FALSE)
  })))

  rows <- lapply(seq_along(lev), function (i) {
    tb <- tabs[[lev[[i]]]]
    if (!is.na(why[[i]])) {
      tb <- first[rep(NA_integer_, max(1L, nrow(units))), , drop = FALSE]
      for (nm in names(units)) tb[[nm]] <- units[[nm]]
      tb$reason <- NULL
    }
    if (is.null(tb)) return (NULL)
    for (nm in setdiff(cols, names(tb))) tb[[nm]] <- NA
    id <- data.frame(factor(rep(lev[[i]], nrow(tb)), levels = lev))
    names(id) <- column
    cbind(id, tb[cols], reason = tb$reason %||% rep(why[[i]], nrow(tb)), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# The adjusted p-values of each family (the rows that agree in the columns
# `family`, or those it gives of the table), over all the levels (`scope`
# 'all'); or, by 'level', the function's own, which adjusts within the family
# of one level, and where it has none (one test per level and family), the
# p-values themselves. Missing p-values don't count, nor those that the
# function itself left out of its adjustment (DESeq2's independent
# filtering). `columns` are the table's (split_columns()). Decisions
# (`reject`) are made again: adjusted p-values up to the function's `alpha`,
# or `below` it. With `repeats`, the rows of one level that agree in this
# column are one test, which counts once.
split_p_adjust <- function (tb, family, column, scope, method, columns = list(SPLIT_P_COLUMNS), below = FALSE, fits = NULL, repeats = NULL) {
  test <- if (is.null(repeats)) seq_len(nrow(tb)) else split_families(tb, c(column, repeats))
  one  <- !duplicated(test)
  for (cl in columns) {
    pv <- cl[[1L]]
    pa <- cl[[2L]]
    if (!pv %in% names(tb)) next
    own <- pa %in% names(tb)
    p   <- tb[[pv]]
    if (scope == 'all') {
      if (own) p[is.na(tb[[pa]])] <- NA
      fam <- if (is.function(family)) setdiff(family(tb), c(column, 'reason')) else family
      adj <- alpha_adjust(p[one], split_families(tb, fam)[one], method)[match(test, test[one])]
      if (own) adj[is.na(p)] <- tb[[pa]][is.na(p)]
      if (length(cl) > 2L && cl[[3L]] %in% names(tb))
        tb[[cl[[3L]]]] <- split_reject(tb, adj, attr(fits[[1L]], 'alpha', exact = TRUE), below)
    }
    else adj <- if (own) tb[[pa]] else p
    if (own) tb[[pa]] <- adj
    else {
      at <- match(pv, names(tb))
      tb <- cbind(tb[seq_len(at)], stats::setNames(data.frame(adj), pa), tb[-seq_len(at)])
    }
  }
  tb
}

# Decisions from the adjusted p-values `adj`: NA in a level that wasn't
# tested, or that lacks the feature, FALSE for one it couldn't test.
split_reject <- function (tb, adj, alpha, below = FALSE) {
  yes <- !is.na(adj) & (if (below) adj < alpha else adj <= alpha)
  yes[is.na(tb$reject)] <- NA
  yes
}

# The columns that the adjustment of the part `part` fills.
split_columns <- function (spec, part) spec$columns[[part]] %||% list(SPLIT_P_COLUMNS)

# Each row's family, a number: one for all without `family` columns.
split_families <- function (tb, family) {
  family <- intersect(family, names(tb))
  if (!length(family)) return (rep(1L, nrow(tb)))
  key <- do.call(paste, c(lapply(family, function (v) as.character(tb[[v]])), sep = '\r'))
  match(key, unique(key))
}


# The table of the levels: the split column, n_samples, tested, reason.
split_levels_table <- function (lev, column, n, ok, why) {
  out <- data.frame(
    level = factor(lev, levels = lev), n_samples = n, tested = ok, reason = why, stringsAsFactors = FALSE )
  names(out)[[1L]] <- column
  out
}


# The values, in order, of each categorical variable that the call uses:
# in what order the plots put groups that are not in every level.
split_orders <- function (scan) {
  vars <- c(lapply(scan$datacols, function (col) scan$df[[col]][scan$idx]), unname(scan$values))
  # Numbers are no groups: their text would also differ in its last digits
  # between platforms.
  vars <- Filter(function (v) (is.factor(v) || is.character(v) || is.logical(v)) && length(unique(v)) <= 100L, vars)
  unique(lapply(vars, function (v) levels(alpha_factor(v))))
}


# With too few draws behind each p-value, no p-value above 0 that the
# test can give is small enough once adjusted over the levels: a warning
# that names the draws needed. (Holm's and Bonferroni's smallest adjusted
# p-value is the smallest p-value times the number of tests.) A permutation
# test's smallest p-value is 1 / (permutations + 1), as the data are one of
# the permutations; a bootstrap's above 0, 1 / draws.
split_floor_warning <- function (env, spec, tables, column, scope, method, fits = NULL) {
  if (is.null(spec$draws) || scope != 'all' || !method %in% c('holm', 'bonferroni')) return (invisible())
  perm <- spec$draws[[1L]] == 'permutations'
  B    <- env[[spec$draws[[1L]]]]
  if (!is.numeric(B) || length(B) != 1L) return (invisible())  # nocov: a matrix of permutations is refused above
  # A test without permutations (none asked for, or mirkat()'s p-values from
  # a distribution).
  if (perm && !isTRUE(split_n_perm(fits[[1L]]) > 0)) return (invisible())
  m <- max(vapply(intersect(spec$floor %||% names(spec$tables), names(tables)), function (p) {
    tb   <- tables[[p]]
    same <- spec$repeats[[p]]
    once <- if (is.null(same)) TRUE else !duplicated(split_families(tb, c(column, same)))
    max(tabulate(split_families(tb, spec$tables[[p]])[once & !is.na(tb$p_value)]), 0L)
  }, 0L))
  low <- 1 / (B + perm)
  if (m * low <= 0.05 * (1 + 1e-9)) return (invisible())
  need <- ceiling(m / 0.05 - 1e-9) - perm
  warning(
    'With ', B, ' ', spec$draws[[2L]], ', p-values are known to ', format(low, digits = 2),
    ' at best: adjusted over ', m, ' tests, none ', if (!perm) 'above 0 ', 'is below 0.05. Give at least `',
    spec$draws[[1L]], ' = ', format(need, scientific = FALSE), '`, or `split_adjust = "level"`.', call. = FALSE )
}

# The number of permutations behind a result's p-values.
split_n_perm <- function (fit) if (is.list(fit) && !is.data.frame(fit)) fit$n_perm %||% fit$test$n_perm else attr(fit, 'n_perm', exact = TRUE)


# The error of an input that can't be read by sample (values that are not
# one per sample): the function's own, for the whole of it.
split_unread <- function (env, fn, given) {
  args <- stats::setNames(lapply(given, function (nm) get(nm, envir = env, inherits = FALSE)), given)
  do.call(fn, args, quote = TRUE, envir = ENV)
  stop_input('The arguments that describe the samples can\'t be split: give one value per sample.', arg = 'split')  # nocov: the function has refused them
}



#------------------------------------------------------------------------------
# The table of what can be split, in ?mieco_split: made from the registries
# (SPLIT_FNS, SPLIT_PLOTS, SPLIT_DRAWERS) when the help is, and compared with
# them by tests/full/build/test-split_contract.r. A row for the functions
# whose results have the same plots for every level, with what the others of
# their plots, for one level, are.
#------------------------------------------------------------------------------
split_help_table <- function () {

  wraps <- c(alpha_test = 'tests', dist_test = 'test', da_test = 'tests', dist_ord = 'scores', count_ord = 'scores')
  fns   <- c(names(wraps), names(SPLIT_FNS), names(SPLIT_DRAWERS))
  rows  <- lapply(stats::setNames(nm = fns), function (fn) {
    if (fn %in% names(SPLIT_DRAWERS)) {
      own <- stats::setNames(SPLIT_DRAWERS[[fn]], sub('^plot_', '', fn))
      return (list(tiers = own, p = '', main = fn))
    }
    kind  <- mieco_schema(fn)$returns$kind
    plots <- c(split_own_plots(kind), plots_of(kind))
    tiers <- vapply(stats::setNames(nm = plots), function (p) split_plot_tier(kind, p), '')
    spec  <- SPLIT_FNS[[fn]]
    list(tiers = tiers, main = if (is.null(spec)) wraps[[fn]] else spec$main,
         p = if (is.null(spec)) (if (endsWith(fn, '_test')) 'all' else '')
             else if (is.function(spec$own)) 'own_or_all' else if (!is.null(spec$own)) 'own' else if (length(spec$tables)) 'all' else '')
  })

  # Functions of one row: the same table, and the same plots of each tier but
  # 'none'.
  of  <- function (r, tier) names(r$tiers)[r$tiers == tier]
  key <- vapply(rows, function (r) paste(paste(of(r, 'panels'), collapse = ','), paste(of(r, 'combined'), collapse = ','), r$p, r$main, sep = '|'), '')
  link <- function (fn) if (length(fn)) paste0('[', fn, '()]', collapse = ', ') else ''
  do.call(rbind, lapply(unique(key), function (k) {
    at <- which(key == k)
    r  <- rows[at]
    p  <- r[[1L]]$p
    data.frame(
      functions = link(fns[at]),
      panels    = link(sprintf('plot_%s', of(r[[1L]], 'panels'))),
      combined  = link(sprintf('plot_%s', of(r[[1L]], 'combined'))),
      one_level = link(sprintf('plot_%s', unique(unlist(lapply(r, of, 'none'))))),
      p_values  = c('over all levels', 'within each level', 'within each level, unless `progressive = FALSE`', 'none')[[match(p, c('all', 'own', 'own_or_all', ''))]],
      stringsAsFactors = FALSE )
  }))
}

# The same as lines of markdown, for the help page.
split_help_md <- function () {
  tb <- split_help_table()
  paste(c('| Functions | A panel per level | One figure with the levels in it | For one level only | P-values adjusted |',
    '|:--|:--|:--|:--|:--|',
    sprintf('| %s | %s | %s | %s | %s |', tb$functions, tb$panels, tb$combined, tb$one_level, tb$p_values)), collapse = '\n')
}


#------------------------------------------------------------------------------
# Reading a split result.
#------------------------------------------------------------------------------

# The functions that take a split result as an input, and read each of its
# levels. mieco_begin() stops the others with stop_split_input(), as does
# rank_source() for those that don't begin with it.
SPLIT_READERS <- c('alpha_table', 'da_table', 'pairwise_letters', names(SPLIT_FNS)[vapply(SPLIT_FNS, function (s) isTRUE(s$follows), logical(1))])

# How an exported function takes a split result: 'follows' (it goes through the
# levels, and returns a split result), 'reads', or NULL (it stops).
takes_split <- function (fn) {
  if (isTRUE(SPLIT_FNS[[fn]]$follows)) 'follows' else if (fn %in% c(SPLIT_READERS, 'split_level')) 'reads'
}

stop_split_input <- function (x, arg) {
  info <- split_info(x)
  stop_input(
    '`', arg, '` is a split result, with ', nrow(info$levels), ' levels of ', name_list(split_label(info)),
    ': give one level\'s, such as split_level(', arg, ', "', split_names(info)[info$levels$tested][[1L]], '").', arg = arg )
}

# Its attribute `split`; an error for a result that lost it (rows taken
# with `[`).
split_info <- function (x) {
  info <- attr(x, 'split', exact = TRUE)
  if (!is.list(info))
    stop_input('`x` has lost its `split` attribute: use the result as returned.', arg = 'x')
  info
}

# What split_run() knows of the function that made it.
split_spec <- function (x) SPLIT_FNS[[split_info(x)$fn]]

# The levels' names.
split_names <- function (info) as.character(info$levels[[1L]])

# "Level 'gut' of 'Body Site'".
split_level_name <- function (info, i) {
  paste0("Level '", split_names(info)[[i]], "' of ", if (is.null(info$by)) '`split`' else paste0("'", info$by, "'"))
}

# How the split is named in a title or caption.
split_label <- function (info) if (is.null(info$by)) 'split' else info$by

split_title <- function (title, info) {
  paste0(title, if (is.null(info$by)) ', Split' else paste(', Split by', info$by))
}


# Levels chosen by name, or by number when no level has that name; at
# most `max_n`. Their positions.
split_pick <- function (v, info, arg, max_n = Inf) {
  nms <- split_names(info)
  bad <- function () stop_input(
    '`', arg, '` must be ', if (max_n == 1L) 'a level' else 'levels', ' of ', name_list(split_label(info)), ' (',
    name_list(nms, 10), '), by name or by number.', arg = arg )
  if (is.factor(v)) v <- as.character(v)
  if (!is.atomic(v) || !length(v) || length(v) > max_n || anyNA(v)) bad()
  i <- match(as.character(v), nms)
  if (anyNA(i) && is.numeric(v) && all(v %in% seq_along(nms))) i <- as.integer(v)
  if (anyNA(i)) bad()
  unique(i)
}


# A level's own result with the p-values that the split result has for it
# (adjusted over the levels), for its plot and its letters.
split_fit <- function (x, i) {
  info <- split_info(x)
  lev  <- split_names(info)[[i]]
  fit  <- attr(x, 'fits', exact = TRUE)[[lev]]
  spec <- split_spec(x)
  list <- is.list(fit) && !is.data.frame(fit)
  for (p in names(spec$tables)) {
    main <- p == spec$main
    tb   <- if (main) x else attr(x, p, exact = TRUE)
    own  <- if (main) fit else if (list) unclass(fit)[[p]] else attr(fit, p, exact = TRUE)
    if (is.null(tb) || is.null(own)) next
    # (The features that the level lacks are rows after its own.)
    at   <- which(as.character(tb[[info$column]]) == lev)
    if (is.data.frame(own)) at <- at[seq_len(nrow(own))]
    done <- unlist(lapply(split_columns(spec, p), `[`, -1L))
    if (!is.null(spec$decide)) done <- c(done, SPLIT_DECIDED)
    for (nm in intersect(done, names(tb))) if (nm != 'reject' || nm %in% names(own)) own[[nm]] <- tb[[nm]][at]
    bound <- clme_p_bounds(x, tb)$p_adjusted
    if (!is.null(bound)) own$p_adjusted_bound <- bound[at]
    if (main) fit <- own
    else if (list) fit[[p]] <- own
    else attr(fit, p) <- own
  }
  fit
}

# The columns that a method's `decide` makes again.
SPLIT_DECIDED <- c('reject', 'reject_robust', 'passed_ss', 'q_abundance', 'q_prevalence', 'reject_abundance', 'reject_prevalence')


# What the adjustment spans, for captions and print(): "p-values adjusted
# by Holm's method over the 4 levels tested".
split_adjust_text <- function (info) {
  if (is.null(info$p_adjust)) return (NULL)  # no p-values
  if (info$p_adjust == 'none') return ('p-values not adjusted')
  k <- sum(info$levels$tested)
  if (!is.null(info$own) && !is.null(SPLIT_FNS[[info$fn]]$adjusts))
    return (paste('p-values adjusted progressively, by', p_adjust_name(info$p_adjust), 'within each level'))
  if (info$adjust == 'level')
    return (paste('p-values adjusted by', p_adjust_name(info$p_adjust), 'within each level'))
  paste0('p-values adjusted by ', p_adjust_name(info$p_adjust), ' over the ',
         if (k != 1L) paste0(k, ' levels') else 'level', if (k < nrow(info$levels)) ' tested')
}


# What a level without a result is called: "Not tested", or, of a function
# that tests nothing, "No result".
split_untested <- function (info) if (is.null(info$p_adjust)) 'No result' else 'Not tested'


# The header line of a printed split result.
print_split_label <- function (info) {
  if (is.null(info)) return (NULL)
  k <- nrow(info$levels)
  paste0('Split by ', if (is.null(info$by)) '`split`' else info$by, ': ', k, ' level', if (k != 1L) 's')
}


# What a printed split result is called: as print() calls the plain result, or
# else its title. (A kind whose label counts or fits something gets the title.)
split_print_label <- function (x) {
  counted <- c('core_features', 'abundance_classes', 'core_occupancy', 'neutral_model', 'cohesion')
  kind    <- mieco_kind(x)[[1L]]
  label   <- if (!kind %in% counted) print_df_label(x)
  if (length(label)) return (label)
  one <- attr(x, 'fits', exact = TRUE)[[1L]]
  plot_title(one, switch(kind,
    neutral_model        = 'Neutral Community Model',
    hill_extrapolation   = 'Interpolated and extrapolated Hill numbers',
    beta_partition       = paste('Partition of', part_index(attr(one, 'index', exact = TRUE))$name),
    beta_partition_multi = paste('Multiple-site partition of', part_index(attr(one, 'index', exact = TRUE))$name),
    stochasticity_ratio  = 'Stochasticity Ratios',
    random_forest        = paste('Random forest', attr(one, 'type', exact = TRUE)),
    source               = paste0('Source contributions (', source_tracker_name(attr(one, 'method', exact = TRUE)), ')') ))
}


# A split result without the column `reason` of the tables where it says
# nothing, for print().
print_split_tables <- function (x) {
  quiet <- function (tb) is.data.frame(tb) && 'reason' %in% names(tb) && all(is.na(tb$reason))
  for (a in setdiff(names(attributes(x)), c('names', 'row.names', 'class', 'split', 'fits', '.mieco'))) {
    tb <- attr(x, a, exact = TRUE)
    if (quiet(tb)) { tb$reason <- NULL; attr(x, a) <- tb }
  }
  if (quiet(x)) x$reason <- NULL
  x
}


# The lines that end a printed split result: the adjustment, the levels
# left out, and the model that compares the levels.
print_split_notes <- function (x, width = NULL) {
  info  <- split_info(x)
  width <- print_width(width)
  bad   <- !info$levels$tested
  spec  <- split_spec(x)
  own   <- info$own
  txt   <- if (is.null(own)) split_adjust_text(info)
           else paste0(if (is.null(spec$draws)) 'decided' else 'p-values adjusted', ' within each level: ', own)
  lines <- if (!is.null(txt)) paste0(toupper(substr(txt, 1L, 1L)), substring(txt, 2L), '.')
  if (is.null(own) && identical(info$adjust, 'all') && is.null(spec$decide) && 'reject' %in% names(x) &&
      !'reject' %in% unlist(split_columns(spec, spec$main)))
    lines <- c(lines, '`reject` is not decided by `p_adjusted`, but by each level\'s own scores.')
  if (any(bad))
    lines <- c(lines, paste0(split_untested(info), ': ', name_list(split_names(info)[bad]), ' (see `reason`).'))
  # The features that a level lacks, or that it couldn't test.
  less <- if ('feature' %in% names(x)) sum(!is.na(x$reason) & x$reason != SPLIT_NOT_ASKED & !as.character(x[[info$column]]) %in% split_names(info)[bad]) else 0L
  if (less)
    lines <- c(lines, sprintf(
      '%d of the %d rows %s that %s level lacks, or has too little of to test (see `reason`).',
      less, nrow(x), if (less == 1L) 'is of a feature' else 'are of features', if (less == 1L) 'its' else 'their' ))
  lines <- c(lines, split_axes_text(x), split_interaction_text(x))
  if (!length(lines)) return (invisible())
  cat('\n')
  for (l in lines) cat(strwrap(l, width = width - 1L, exdent = 2L, prefix = '# '), sep = '\n')
  invisible()
}


# The arguments of the call that made `x`, as its history has them; and the
# column that it tests, or NULL when the call named none: `term`, `groups`,
# or a Mantel test's `y`.
split_args <- function (x) {
  h <- get_mieco(x, 'history')
  a <- h[[length(h)]]$args
  # permanova()'s second argument may name a variable.
  f <- a$formula
  if (is.character(f) && length(f) == 1L && !grepl('~', f, fixed = TRUE)) { a$groups <- f; a$formula <- NULL }
  a
}
split_variable <- function (x) {
  a <- split_args(x)
  for (v in a[c('term', 'groups', 'y')]) if (is.character(v) && length(v) == 1L) return (v)
  NULL
}


# The axes of separate ordinations are not comparable: for print() and the
# captions of their plots.
split_axes_text <- function (x) {
  if (!any(mieco_kind(x) %in% c(SPLIT_FREE_AXES, 'ord_biplot')) || nrow(split_info(x)$levels) < 2L) return (NULL)
  'Each level has an ordination of its own: axes can\'t be compared between levels, and their direction is arbitrary.'
}


# The model whose interaction tests whether the effect differs between
# the levels, as code with the user's columns where the call named them.
# NULL for a function whose family has none.
split_interaction_text <- function (x) {

  info <- split_info(x)
  if (nrow(info$levels) < 2L || is.null(split_spec(x)$model)) return (NULL)
  what <- if (is.null(info$by)) 'the levels' else paste('the levels of', info$by)
  text <- paste0("These tests don't say whether the effect differs between ", what, '. For that, test the interaction')
  gen  <- paste0(text, ', in one model of all the samples (see ?mieco_split).')
  spec <- split_spec(x)
  a    <- split_args(x)
  one  <- function (v) is.character(v) && length(v) == 1L
  g    <- split_variable(x)
  if (is.null(info$by) || is.null(g) || !is.null(attr(x, 'smooths', exact = TRUE))) return (gen)

  # The other terms: the model's, or the subjects or strata of a test.
  more <- extra <- NULL
  if (is.character(a$formula)) {
    f    <- tryCatch(stats::as.formula(a$formula, env = baseenv()), error = function (e) NULL)
    if (is.null(f) || g != label_name(g)) return (gen)  # nocov: the function has read the formula
    more <- setdiff(split_formula_terms(f[[2L]]), name_code(g))
  }
  # A permutation test of the interaction alone, its permutations as they were.
  if (spec$model == 'permanova') {
    extra <- ', by = "margin"'
    for (nm in c('strata', 'plots')) if (one(a[[nm]])) extra <- paste0(extra, ', ', nm, ' = "', a[[nm]], '"')
  }
  else if (one(a$subjects)) more <- c(more, if (attr(x, 'method', exact = TRUE) != 'rademu') paste0('(1 | ', name_code(a$subjects), ')'))
  else if (one(a$strata))   more <- name_code(a$strata)
  rhs <- paste(c(paste(name_code(g), '*', name_code(info$by)), more), collapse = ' + ')
  paste0(text, ': ', spec$model, '(', spec$input, ', ~ ', rhs, ', data', extra, ').')
}

# The terms of a formula's right-hand side that are joined by `+`, as code.
split_formula_terms <- function (e) {
  if (is.call(e) && identical(e[[1L]], as.name('+')) && length(e) == 3L)
    return (c(split_formula_terms(e[[2L]]), split_formula_terms(e[[3L]])))
  paste(deparse(e, width.cutoff = 500L), collapse = ' ')
}


# as.data.frame()'s parts of a split result: its own table, those beside
# it, and the levels.
split_parts <- function (x) {
  spec <- split_spec(x)
  more <- names(attributes(x))
  c(spec$main, intersect(kind_parts(mieco_kind(x)), setdiff(more, spec$main)), 'levels')
}

split_part <- function (x, part, ...) {
  if (part == 'levels') return (split_info(x)$levels)
  spec <- split_spec(x)
  tb   <- x
  if (part != spec$main) tb <- attr(x, part, exact = TRUE)
  else {
    attributes(tb) <- attributes(tb)[c('names', 'row.names')]
    class(tb) <- 'data.frame'
  }
  # alpha_clme()'s p-values of 0: what they are below, as in the parts of
  # the plain result, before `reason`.
  bounds <- if (part %in% names(spec$tables)) clme_p_bounds(x, tb)
  for (nm in names(bounds)) {
    n  <- length(tb)
    tb <- cbind(tb[-n], stats::setNames(data.frame(ifelse(is.na(tb$p_value), NA, bounds[[nm]])), paste0(nm, '_bound')), tb[n])
  }
  tb
}


#------------------------------------------------------------------------------
# Printing a split result of a data frame kind, or of a test: its table,
# those beside it (the parts with p-values, apart from the one-row tables of
# terms), and the notes.
#------------------------------------------------------------------------------
print_split_result <- function (x, label, n = NULL, width = NULL, digits = 3L, setting = NULL) {
  info <- split_info(x)
  spec <- split_spec(x)
  x    <- print_split_tables(x)
  sym  <- print_sym()
  show <- function (tb, ..., attrs = NULL) cat(
    print_table_lines(
      tb, c(sprintf('A data.frame: %d %s %d', nrow(tb), sym$times, length(tb)), ...),
      n = n, width = width, digits = digits, attrs = attrs ), sep = '\n' )
  df <- x
  class(df) <- 'data.frame'
  show(df, label, print_split_label(info), setting, attrs = print_attrs(x, c('names', 'row.names', 'class')))
  for (p in setdiff(c(names(spec$tables), spec$show), spec$main)) {
    tb <- attr(x, p, exact = TRUE)
    if (!is.data.frame(tb) || split_says_same(tb, p)) next
    cat('\n')
    show(tb, SPLIT_PART_NAMES[[p]])
  }
  print_split_notes(x, width)
  invisible(x)
}

SPLIT_PART_NAMES <- list(
  comparisons = 'Comparisons of the groups', asymptotic = 'Asymptotic estimates', proportions = 'Proportions of the processes',
  groups = 'Relative importance of the processes', performance = 'Performance',
  fit = 'Fit', table = 'Terms', pairwise = 'Pairwise comparisons', means = 'Model means', kernels = 'Each distance matrix',
  f_test = 'F-tests of all the contrasts together', lr_test = 'Likelihood-ratio tests of all the contrasts together' )

# Whether a further table only repeats the main one: the one term of a
# model, the one distance matrix, the joint test of one contrast.
split_says_same <- function (tb, part) {
  one <- function (v) length(unique(v[!is.na(tb$p_value)])) < 2L
  switch(part, table = one(tb$term), kernels = one(tb$metric), f_test = all(tb$df1 %in% c(1, NA)),
         lr_test = all(tb$df %in% c(1, NA)), FALSE)
}

# print() of a split test (print_mieco_test()).
print_split_test <- function (x, n = NULL, width = NULL, digits = 3L) {
  how <- attr(x, 'permutation', exact = TRUE)
  k   <- x$n_perm[!is.na(x$n_perm)][1L]
  print_split_result(x, mieco_info(x)$auto_title, n, width, digits,
                     if (isTRUE(k > 0)) paste0('Permutations: ', k, if (!is.null(how)) paste0(' (', how, ')')))
}
