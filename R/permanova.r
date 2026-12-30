# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Permutational Multivariate Analysis of Variance (PERMANOVA)
#'
#' Tests whether sample metadata, such as treatment groups, explain the
#' differences between samples in a distance matrix. Gives the same table as
#' `vegan::adonis2()`: degrees of freedom, sums of squares, \eqn{R^2}, and
#' pseudo-\eqn{F} statistics, with permutation p-values. Computes them in
#' parallel C, straight from the distances, without the \eqn{n \times n}
#' matrices that `adonis2()` builds for every permutation.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values. Alternatively, as in `vegan::adonis2()`, a formula
#'        with the distances on its left-hand side and the terms to test on
#'        its right, such as `dm ~ treatment`, in place of `dm` and
#'        `formula`; the metadata may then be given second, as in
#'        `permanova(dm ~ treatment, meta)`.
#'
#' @param formula  Instead of `groups`, for models of several variables: a one-sided
#'        formula naming the variables in `data` to test, such as
#'        `~ treatment` or `~ treatment * site + ph`. Factors, numeric
#'        covariates, and interactions are all allowed. Wrap variables in
#'        `Condition()` to remove their effect before the other terms are
#'        tested, as in `vegan::dbrda()`. A left-hand side, if given, is
#'        ignored. Give `groups` or `formula`: there is no default model (as
#'        in `vegan::adonis2()`). See [mieco_formula] for what a formula may
#'        hold. Default: `NULL`.
#'        As the second argument, one variable is also accepted (a column name
#'        of `data`, or one value per sample): the same as `groups`.
#'
#' @param data  Sample metadata: a data frame with one row per sample,
#'        holding the columns named in `groups`, `formula`, or `strata`.
#'        Rows are matched to the samples in `dm` by row name, and rows for
#'        other samples are ignored; without row names, they must be in the
#'        same order as `dm`. Default: `NULL`.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param groups  The one variable to test: a vector or factor with one value per
#'        sample, matched to the samples in `dm` by name when both are named,
#'        else in the same order as `dm`. Or, when `data` is given, the name of
#'        one of its columns (or a vector with one value per row of `data`).
#'        Categories (factor, character, or logical) or a numeric
#'        covariate. The same as `formula = ~ groups`. Give `groups` or
#'        `formula`, not both.
#'
#' @param by  How to test the terms of `formula`:
#'
#'   * `'overall'`: One test of all the terms together. The default, as in
#'     `adonis2()` since vegan 2.6-8; earlier versions of `adonis2()`
#'     defaulted to `by = "terms"`, so compare with those using
#'     `by = 'terms'`.
#'   * `'terms'`: Each term in turn, after the ones before it (sequential, or
#'     type I, sums of squares). Their order in `formula` matters.
#'   * `'margin'`: Each term after all the others (marginal sums of
#'     squares), for the terms that can be dropped without breaking
#'     marginality: in `~ a * b`, only `a:b`.
#'   * `'onedf'`: Each column of the model matrix in turn, such as each
#'     contrast of a factor.
#'
#' @param permutations  The number of permutations. Default: `999`.
#'        Alternatively, a matrix with one permutation of `1:n` per row, as
#'        from `permute::shuffleSet()`, to use instead of random ones.
#'
#' @param plots  Permute whole plots, the units that were sampled repeatedly
#'        (subjects, cages, ponds), in place of samples: the name of a column
#'        of `data`, such as `'subject'`, or one value per sample, given as
#'        `strata` is. For a variable that is the same in all the samples of a
#'        plot, such as each subject's treatment. Give at most one of
#'        `strata`, `plots` and a `permutations` matrix. A tested variable that
#'        changes within plots is an error. See **Repeated
#'        samples**. Default: `NULL`: samples are permuted, not whole plots. With
#'        [mieco_key_defaults] on, a moxi file's `subject_key` when neither
#'        this, `strata` nor a `permutations` matrix is given.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @param split  To run the test separately within each level of a column of
#'        `data` (each body site, say), on the distances between that level's
#'        samples: its name, or one value per sample, as `groups`. The result
#'        then has a row per level, with p-values adjusted over all of them,
#'        and a chart of them: see "Splitting" below, and [mieco_split] (which says how it differs from `strata`).
#'        `NULL` (the default) for one test of all the samples.
#'
#' @param split_adjust  With `split`: `'all'` (the default) adjusts the
#'        p-values by `p_adjust` over all the levels together, `'level'`
#'        within each level alone.
#'
#' @return A mieco result (see [mieco]) of kind `c("permanova", "test")`:
#'   a list, which prints as a summary and the table of terms. `as.data.frame()` gives its
#'   first four fields as one row, with the same columns as mieco's other
#'   permutation tests. The first four fields are for the model as a whole,
#'   whatever `by` is (the `"Model"` row of `by = 'overall'`):
#'
#'   * `statistic`: The model's pseudo-\eqn{F}, named `F`.
#'   * `p_value`: Its permutation p-value.
#'   * `z`: Its standardized effect size,
#'     `(F - mean(f_perm)) / sd(f_perm)`, as `summary(vegan::permustats())`.
#'   * `n_perm`: The number of permutations.
#'   * `r2`: The model's \eqn{R^2}: the proportion of the total sum of squares
#'     it explains.
#'   * `table`: The table of `vegan::adonis2()`: a data frame (of class
#'     `"anova"`, so it prints like `stats::anova()` tables) with one row per
#'     term tested (or one `"Model"` row when `by = 'overall'`), then
#'     `"Residual"` and `"Total"` rows. When `formula` has `Condition()`
#'     terms, a `"Conditional"` row comes first. Its columns are `Df`
#'     (degrees of freedom), `SumOfSqs` (sum of squares), `R2` (proportion of
#'     the total sum of squares), `F` (pseudo-\eqn{F}), and `Pr(>F)`
#'     (permutation p-value). Its attribute `f_perm` is a matrix of the
#'     \eqn{F} statistics of each permutation (rows) for each test (columns),
#'     as `adonis2()`'s `F.perm`.
#'   * `by`: The `by` used.
#'   * `pairwise`: With `pairwise = TRUE`, a data frame with one row per pair
#'     of groups, named like `"a-b"`, and columns `F`, `R2`, `z`, `n` (the
#'     pair's samples), `n_perm`, `p_value`, and `p_adjusted`. Pairs are
#'     the groups of one categorical variable: `groups`, or the only term of
#'     a `formula` with no `Condition()`. See **Pairwise comparisons**.
#'     Otherwise `NULL`.
#'   * `p_adjust`: With `pairwise = TRUE`, the `p_adjust` method used.
#'     Otherwise `NULL`.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     `'whole plots'`, or `'supplied matrix'`.
#'
#'   Attribute `f_perm` holds the model's \eqn{F} for each permutation,
#'   which `plot()` draws with [plot_null()] (see [test_plots]).
#'
#' @inheritSection pairwise_section Pairwise comparisons
#'
#' @details
#'
#' **Method**
#'
#' PERMANOVA (Anderson 2001) partitions the variation in the distances among
#' the terms of a linear model, following McArdle & Anderson (2001): with
#' \eqn{A} the squared distances, \eqn{G = -\frac{1}{2}JAJ} Gower's centred
#' matrix, and \eqn{H} the hat matrix of the (centred) model, a model's sum
#' of squares is \eqn{trace(HGH)}, out of a total \eqn{trace(G) =
#' \frac{1}{n}\sum_{i<j}d_{ij}^2}. The pseudo-\eqn{F} of a term with
#' \eqn{q} degrees of freedom is
#' \deqn{F = \frac{SS_{term} / q}{SS_{residual} / (n - 1 - p)}}
#' where \eqn{p} counts the degrees of freedom of the whole model. For each
#' permutation, the samples' distances are shuffled relative to the metadata
#' and \eqn{F} is recomputed. The p-value is the proportion of permutations,
#' counting the observed one, with an \eqn{F} at least as large:
#' \eqn{(1 + \#\{F_{perm} \ge F\}) / (1 + permutations)}. As in `adonis2()`,
#' permuted statistics within `sqrt(.Machine$double.eps)` of the observed one
#' count as ties.
#'
#' Partial models, with `Condition()` terms, follow `vegan::dbrda()` and
#' `vegan::anova.cca()`'s default "reduced" model: the conditions' effect is
#' removed from the distances, and the residuals are permuted.
#'
#' Every term is tested with the same permutations of the (conditioned)
#' distances, as in `adonis2()`. PERMANOVA+ for PRIMER instead permutes the
#' residuals of a separate reduced model for each term (Freedman & Lane
#' 1983), which can give slightly different p-values for terms after the
#' first.
#'
#'
#' **Repeated samples**
#'
#' Several samples of one subject are alike, and are not independent. Freely
#' permuted, they make groups of subjects look different when they are not:
#' with 5 samples of each of 20 subjects, a test at 5% can be wrong most of the
#' time. Which permutation is right depends on the variable tested:
#'
#' * *The same in all of a subject's samples* (treatment, sex, disease): the
#'   subjects are the replicates. `plots = 'subject'` exchanges whole
#'   subjects, each one's samples kept together and in their order in `dm`,
#'   as `permute::how(plots = Plots(strata = subject, type = "free"), within
#'   = Within(type = "none"))` does for `adonis2()`.
#' * *Changing within subjects* (time point, body site): `strata =
#'   'subject'` permutes the samples of each subject among themselves.
#'
#' Each call tests one kind of variable. With `plots`, a tested term whose
#' variables all change within plots is an error, as its p-value would mean
#' nothing: account for such a variable in `Condition()`, as in `~ treatment +
#' Condition(time)`. Its interaction with one that is the same within plots
#' can be tested: `~ treatment + treatment:time + Condition(time)`. Then sort
#' each subject's samples the same way (by time, say), as exchanged subjects
#' swap their first samples, their second ones, and so on. With `strata`,
#' nothing is checked: the p-value of a variable that is the same in all of
#' a subject's samples is 1.
#'
#' Only plots with the same number of samples can be exchanged. `permute`
#' refuses a design whose plots differ in that; `permanova()` exchanges each
#' plot with those of its own size, with a warning, as the test is then
#' still right, but has less power. With few plots, there are few different
#' permutations: two groups of 3 subjects can be split in 20 ways, of which
#' 2 are the observed one, so that p can't be below 0.1.
#'
#'
#' **Speed and memory**
#'
#' With \eqn{Q} an orthonormal basis of the model matrix, \eqn{trace(HGH) =
#' \sum_c q_c^T G q_c}, and each \eqn{q^T G q = -\sum_{i<j} q_i q_j
#' d_{ij}^2} is read straight from `dm`. A permutation of the samples
#' permutes the rows of \eqn{Q}, so each permutation costs one pass over the
#' distances, shared by many vectors at once, with no \eqn{n \times n}
#' matrix. For a single factor, the sum of squares within groups is summed
#' over the pairs of samples in the same group instead (Anderson 2001), which
#' is faster still. Permutations run in parallel.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect, and each permutation has a random number
#' stream of its own. P-values are identical from run to run and for any
#' number of `cpus`. The random permutations differ from `adonis2()`'s, so
#' p-values agree with it only up to sampling error, unless the same
#' `permutations` matrix is given to both.
#'
#'
#' **Differences from adonis2()**
#'
#' * `permanova()` takes distances, not a community table: compute them first
#'   with [beta_div()] or a metric function such as [bray()]. One variable
#'   can be given as `groups`, like mieco's other tests; several as
#'   `formula`, with `data`. `adonis2()`'s style, `permanova(dm ~ terms,
#'   data)`, also works.
#' * `adonis2()`'s table is the `table` field, and its permuted \eqn{F}
#'   statistics (`F.perm`) are `attr(res$table, 'f_perm')`.
#' * A term with no degrees of freedom left (aliased with the terms before
#'   it) has no \eqn{F} or p-value (`NA`), where `adonis2()` reports an
#'   infinite or undefined \eqn{F}.
#' * `strata` permutes freely within strata, and `plots` permutes whole
#'   plots. For other restricted designs, pass a `permutations` matrix from
#'   `permute::shuffleSet()`.
#' * When there are fewer possible permutations than requested, `adonis2()`
#'   (via `permute`) runs each of them once instead. `permanova()` always
#'   draws random permutations.
#'
#' @inheritSection mieco_split Splitting
#'
#' @references
#' `r mieco_refs('anderson2001', 'freedman1983', 'mcardle2001')`
#'
#' @seealso [dbrda()], [beta_div()], [pcoa()]
#'
#' @seealso [mieco_seed], on seeds and random numbers.
#'
#' @export
#' @examples
#'     # 30 samples in three treatment groups. The 'high' group has more
#'     # of the first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(30 * 20, 5), 30, 20)
#'     rownames(counts) <- paste0('S', 1:30)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       treatment = rep(c('ctrl', 'low', 'high'), each = 10),
#'       ph        = round(rnorm(30, 7, 0.3), 1) )
#'     high <- meta$treatment == 'high'
#'     counts[high, 1:5] <- counts[high, 1:5] + 5
#'
#'     dm <- bray(counts)
#'
#'     # Does treatment explain differences in community composition?
#'     res <- permanova(dm, 'treatment', meta)
#'     res
#'
#'     # The pseudo-F of each permutation, and the observed one.
#'     plot(res)
#'
#'     # The same, with the groups as a vector.
#'     permanova(dm, meta$treatment)
#'
#'     # F, p-value and z-score as one row, and adonis2()'s table.
#'     as.data.frame(res)
#'     res$table
#'
#'     # Several variables: a formula. Each term in turn, after the ones
#'     # before it.
#'     permanova(dm, ~ treatment + ph, meta, by = 'terms')
#'
#'     # The same, in adonis2()'s style.
#'     permanova(dm ~ treatment + ph, meta, by = 'terms')
#'
#'     # pH, after removing the effect of treatment.
#'     permanova(dm, ~ ph + Condition(treatment), meta)
#'
#'     # Two samples of each of 15 subjects: the treatment is the subjects',
#'     # so whole subjects are permuted.
#'     meta$subject <- rep(1:15, each = 2)
#'     meta$group   <- rep(c('a', 'b', 'c'), each = 10)
#'     permanova(dm, 'group', meta, plots = 'subject')
#'
#'     # Which treatments differ? Each pair of groups, with Holm-adjusted
#'     # p-values.
#'     res <- permanova(dm, 'treatment', meta, pairwise = TRUE)
#'     res$pairwise
#'
#'     # False discovery rate instead.
#'     permanova(dm, 'treatment', meta, pairwise = TRUE, p_adjust = 'BH')$pairwise
#'
permanova <- function (
    dm, formula = NULL, data = NULL, groups = NULL, by = 'overall',
    pairwise = FALSE, p_adjust = 'holm', permutations = 999L,
    strata = NULL, plots = NULL, seed = 0L,
    split = NULL, split_adjust = c('all', 'level'), cpus = n_cpus() ) {
  native_fn('permanova')
}



# Printed after the core results: the table of terms, as adonis2() prints it.
test_details_mieco_permanova <- function (x, digits) {

  tbl <- x$table
  attr(tbl, 'f_perm')  <- NULL
  attr(tbl, 'heading') <- NULL

  c(
    paste0('Model R2 = ', formatC(x$r2, digits = digits, format = 'g'), '. ',
      switch(x$by,
        overall = 'Model tested as a whole:',
        terms   = 'Terms added sequentially (first to last):',
        margin  = 'Marginal effects of terms:',
        onedf   = 'Sequential test for contrasts:' )),
    '',
    utils::capture.output(print(tbl, digits = digits)),
    pairwise_details(x, digits) )
}
