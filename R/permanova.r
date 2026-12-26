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
#'        samples**. Default: `NULL`: samples are permuted, not whole plots.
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
  mieco_begin('permanova')

  # The second argument takes a formula or, as shorthand, one variable
  # (the same as `groups`).
  if (!missing(formula) && !inherits(formula, 'formula') &&
      !(is.null(formula) && !missing(groups))) {
    if (is_formula_string(formula)) {
      formula <- text_formula(formula, data_cols(data), parent.frame(), FORMULA_MSG)
    } else {
      if (!missing(groups))
        stop_input('Give `groups` or `formula`, not both.')
      groups  <- formula
      formula <- NULL
    }
  }

  validate_seed()
  validate_cpus()

  by       <- match.arg(by, c('overall', 'terms', 'margin', 'onedf'))
  # adonis2()'s style, permanova(dm ~ terms, data): the metadata may come
  # second, where `groups` is.
  lhs <- inherits(dm, 'formula') && length(dm) == 3
  no_groups <- missing(groups)
  if (lhs && !no_groups && is.null(data) && is.data.frame(groups)) {
    data      <- groups
    no_groups <- TRUE
  }
  if (no_groups) groups <- NULL

  if (inherits(data, 'formula') || inherits(groups, 'formula'))
    stop_input(
      'The formula comes before the data: permanova(dm, ~ a + b, data = meta), ',
      'or one variable: permanova(dm, groups = "a", data = meta).' )

  fd <- formula_dm(dm, formula)
  dm <- fd$dm
  formula <- fd$formula

  if (split_given(split, split_adjust)) return (split_run(environment()))
  p_adjust <- pairwise_method(pairwise, p_adjust, !missing(p_adjust))

  na_rule(environment(), 'dm', c('groups', 'formula', 'strata', 'plots'))
  dv <- dist_vector(dm)
  n  <- dv$n


  if (n < 2)
    stop_input('`dm` must have at least 2 samples.', arg = 'dm')


  # Each sample's plot, as `strata` is given.
  if (!is.null(plots)) {
    if (!is.null(strata) || is.matrix(permutations))
      stop_input('Give only one of `strata`, `plots` and a `permutations` matrix.', arg = 'plots')
    df    <- if (!is.null(data)) as.data.frame(data, stringsAsFactors = FALSE)
    idx   <- if (!is.null(df)) match_rows(dv$labels, n, if (.row_names_info(df) > 0) rownames(df), nrow(df))
    plots <- per_sample(plots, 'plots', df, idx, dv$labels, n)
  }


  #--------------------------------------------------------
  # `groups` is the one-term model ~ groups. Otherwise
  # `formula`: there is no default (as in adonis2()), so
  # that a misspelled `groups` (NULL) can't test every
  # column of `data`.
  #--------------------------------------------------------
  formula <- fd$formula
  env     <- parent.frame()

  if (!is.null(groups)) {

    if (!is.null(formula))
      stop_input('Give `groups` or `formula`, not both.')

    g       <- test_groups(groups, data, n, dv$labels, strata)
    data    <- g$data
    strata  <- g$strata
    formula <- paste('~', name_code(g$col))
  }
  else if (is.null(formula)) {
    stop_input(
      if (no_groups) '`groups` is required: one value per sample, or a column name of `data`. '
      else '`groups` is NULL (a misspelled column, such as meta$tretment?). ',
      'Or give `data` and a `formula`, such as `formula = ~ a + b`.' )
  }
  else if (is.null(data)) {
    stop_input('`data` is required with `formula`: the sample metadata.', arg = 'data')
  }

  des <- model_design(data, formula, dv$labels, n, strata, env = env)
  pm  <- perm_matrix(permutations, n)

  if (!is.null(pm$perms) && !is.null(des$strata))
    stop_input('Give `strata` or a `permutations` matrix, not both.')
  if (!is.null(plots)) {
    vars <- des$data[des$terms$columns]
    # One string as `groups` is the name of a column (n is at least 2).
    if (is.null(groups)) check_whole_plots(vars, plots, 'formula', des$term_labels)
    else check_whole_plots(if (length(groups) == 1L) vars else unname(vars), plots, 'groups')
    pm <- plot_perms(plots, pm$n_perm, seed)
  }

  # pairwise = TRUE: the one categorical variable whose groups are compared.
  pair_groups <- NULL
  if (pairwise) {
    v <- if (length(des$term_labels) == 1 && is.null(des$z)) des$data[[label_name(des$term_labels)]]
    if (!(is.factor(v) || is.character(v) || is.logical(v)))
      stop_input(
        '`pairwise = TRUE` compares the groups of one categorical variable: ',
        'give it as `groups`, or as the only term of `formula`, with no ',
        '`Condition()`.', arg = 'pairwise' )
    pair_groups <- droplevels(sorted_factor(v, exclude = NULL))
  }


  #--------------------------------------------------------
  # Bases for the full model and, for by = 'margin', each
  # model without one of its droppable terms.
  #--------------------------------------------------------
  qz   <- condition_basis(des$z)
  rz   <- if (is.null(qz)) 0L else ncol(qz)
  full <- design_basis(des$x, qz)

  ass <- des$assign[full$keep]  # each basis column's term

  sets  <- list(full)
  scope <- character(0)

  if (by == 'margin' && full$rank > 0) {

    scope <- intersect(des$terms$droppable, des$term_labels[unique(ass)])

    for (lab in scope) {
      i <- match(lab, des$term_labels)
      sets[[length(sets) + 1]] <- design_basis(des$x[, des$assign != i, drop = FALSE], qz)
    }
  }


  # The table has rows of its own.
  own   <- c(if (rz > 0) 'Conditional', 'Residual', 'Total')
  taken <- intersect(own, if (full$rank > 0) switch(by, terms = des$term_labels, margin = scope, onedf = colnames(full$cols)))
  if (length(taken))
    stop_input(
      'A term of the model is called "', taken[[1L]], '", as a row of the result\'s own is. Give the column of ',
      '`data` another name.', arg = 'data', columns = taken[[1L]] )


  #--------------------------------------------------------
  # Sums of squares for the identity and each permutation.
  # One factor: the fast within-group path.
  #--------------------------------------------------------
  grp <- NULL
  if (is.null(qz) && by != 'onedf' && length(des$term_labels) == 1 && full$rank > 0) {
    v <- des$data[[label_name(des$term_labels)]]
    if (is.factor(v) || is.character(v) || is.logical(v))
      grp <- as.integer(sorted_factor(v, exclude = NULL)) - 1L
  }

  if (full$rank == 0) {
    res <- perm_ss(dv$dm, n, cols = matrix(0, n, 0), pm = perm_matrix(0L, n), cpus = cpus)
    res$ss <- matrix(0, pm$n_perm + 1L, 0)
  }
  else if (!is.null(grp)) {
    res <- perm_ss(dv$dm, n, grp = grp, pm = pm, strata = des$strata, seed = seed, cpus = cpus)
    sets[[1]]$set_ss <- res$ss[, 1]
    for (s in seq_along(sets)[-1]) sets[[s]]$set_ss <- numeric(pm$n_perm + 1L)
  }
  else {
    widths <- vapply(sets, `[[`, integer(1), 'rank')
    cols   <- do.call(cbind, lapply(sets, `[[`, 'cols'))
    res    <- perm_ss(
      dv$dm, n, cols = cols, sets = rep(seq_along(sets), widths), qz = qz,
      pm = pm, strata = des$strata, seed = seed, cpus = cpus )
    ends <- cumsum(widths)
    for (s in seq_along(sets)) {
      j <- seq_len(widths[[s]]) + ends[[s]] - widths[[s]]
      sets[[s]]$col_ss <- res$ss[, j, drop = FALSE]
      sets[[s]]$set_ss <- core_row_sums(res$ss[, j, drop = FALSE])
    }
  }

  total <- res$total

  # The conditions' sum of squares (observed only).
  ss_z <- 0
  if (!is.null(qz))
    ss_z <- core_sum(perm_ss(dv$dm, n, cols = qz, pm = perm_matrix(0L, n), cpus = cpus)$ss)

  ss_full <- if (full$rank > 0) sets[[1]]$set_ss else numeric(pm$n_perm + 1L)
  df_res  <- n - 1L - rz - full$rank
  ss_res  <- total - ss_z - ss_full  # per permutation


  #--------------------------------------------------------
  # Numerators: one column per test, one row per permutation.
  #--------------------------------------------------------
  if (full$rank == 0) {
    num <- matrix(0, pm$n_perm + 1L, 0)
    dfs <- integer(0)
  }
  else if (by == 'overall') {
    num <- matrix(ss_full, ncol = 1, dimnames = list(NULL, 'Model'))
    dfs <- full$rank
  }
  else if (by == 'terms') {
    if (is.null(grp)) {
      terms <- unique(ass)
      num   <- vapply(terms, function (t) core_row_sums(sets[[1]]$col_ss[, ass == t, drop = FALSE]),
                      numeric(pm$n_perm + 1L))
      num   <- matrix(num, ncol = length(terms))
      dfs   <- vapply(terms, function (t) sum(ass == t), integer(1))
    }
    else {
      terms <- 1L
      num   <- matrix(ss_full, ncol = 1)
      dfs   <- full$rank
    }
    colnames(num) <- des$term_labels[terms]
  }
  else if (by == 'onedf') {
    num <- sets[[1]]$col_ss
    dfs <- rep(1L, full$rank)
    colnames(num) <- colnames(full$cols)
  }
  else { # margin
    num <- vapply(sets[-1], function (s) ss_full - s$set_ss, numeric(pm$n_perm + 1L))
    # nrow: with no term in scope, vapply() gives a list, not a matrix.
    num <- matrix(unlist(num), nrow = pm$n_perm + 1L, ncol = length(scope), dimnames = list(NULL, scope))
    dfs <- vapply(sets[-1], function (s) full$rank - s$rank, integer(1))
  }


  #--------------------------------------------------------
  # F statistics and p-values.
  #--------------------------------------------------------
  f_all <- sweep(num, 2, dfs, '/') / (ss_res / df_res)
  f_all <- matrix(f_all, nrow = pm$n_perm + 1L, dimnames = list(NULL, colnames(num)))

  # Untestable: no residual degrees of freedom, no variation at all, or a
  # term with no degrees of freedom left (aliased).
  if (total <= 0)
    warning('All distances are 0, so there is nothing to test.', call. = FALSE)
  else if (df_res <= 0)
    warning('The model has no residual degrees of freedom, so it cannot be tested.', call. = FALSE)
  else if (full$rank == 0)
    warning('No terms to test: every column of the model is constant or aliased.', call. = FALSE)

  if (total <= 0 || df_res <= 0) f_all[] <- NA_real_
  f_all[, dfs == 0] <- NA_real_

  f_obs <- f_all[1, ]
  f_prm <- f_all[-1, , drop = FALSE]

  p <- perm_p(f_obs, f_prm)


  #--------------------------------------------------------
  # The table.
  #--------------------------------------------------------
  rows <- c(
    if (rz > 0) 'Conditional',
    colnames(num), 'Residual', 'Total' )

  tbl_df <- c(if (rz > 0) rz, dfs,      df_res,    n - 1L)
  tbl_ss <- c(if (rz > 0) ss_z, num[1, ], ss_res[[1]], total)
  tbl_f  <- c(if (rz > 0) NA, f_obs,    NA,        NA)
  tbl_p  <- c(if (rz > 0) NA, p,        NA,        NA)

  tbl <- data.frame(
    Df       = as.double(tbl_df),
    SumOfSqs = tbl_ss,
    R2       = if (total > 0) tbl_ss / total else NA_real_,
    F        = unname(tbl_f),
    P        = unname(tbl_p),
    row.names   = rows,
    check.names = FALSE )
  names(tbl)[5] <- 'Pr(>F)'

  rownames(f_prm) <- NULL

  permutation <- if (!is.null(plots)) 'whole plots'
                 else if (!is.null(pm$perms)) 'supplied matrix'
                 else if (!is.null(des$strata)) 'within strata'
                 else 'free'

  heading <- paste0(
    'Permutation test for PERMANOVA
',
    switch(by,
      overall = 'Model tested as a whole
',
      terms   = 'Terms added sequentially (first to last)
',
      margin  = 'Marginal effects of terms
',
      onedf   = 'Sequential test for contrasts
' ),
    'Permutation: ', if (permutation == 'within strata') 'free, within strata' else permutation, '
',
    'Number of permutations: ', pm$n_perm, '
' )

  table <- structure(
    .Data   = tbl,
    heading = heading,
    f_perm  = f_prm,
    class   = c('anova', 'data.frame') )


  #--------------------------------------------------------
  # The model as a whole, whatever `by` is: the same F and
  # p-value as by = 'overall'.
  #--------------------------------------------------------
  f_model <- if (full$rank > 0 && total > 0 && df_res > 0)
    (ss_full / full$rank) / (ss_res / df_res)
  else rep(NA_real_, pm$n_perm + 1L)

  f0     <- f_model[[1]]
  f_perm <- f_model[-1]

  p_model <- perm_p(f0, f_perm)


  #--------------------------------------------------------
  # Each pair of groups, tested on its own: the one factor
  # of `groups`, or of a formula with just that term.
  #--------------------------------------------------------
  pw <- NULL
  if (pairwise)
    pw <- pairwise_table(
      dv, pair_groups, if (is.null(plots)) des$strata else plots, permutations, seed, p_adjust,
      c('F', 'R2'),
      function (dm, g, s, p, sd) pair_result(permanova(
        dm, g, permutations = p, strata = if (is.null(plots)) s, plots = if (!is.null(plots)) s,
        seed = sd, cpus = cpus ), 'r2', 'R2') )

  new_mieco_test(
    kind        = 'permanova',
    from        = dv$title,
    title       = 'Permutational multivariate analysis of variance (PERMANOVA)',
    statistic   = c(F = f0),
    p_value     = p_model,
    z           = perm_z(f0, f_perm),
    n_perm      = pm$n_perm,
    n_samples   = n,
    r2          = if (total > 0) ss_full[[1]] / total else NA_real_,
    table       = table,
    by          = by,
    pairwise    = pw,
    p_adjust    = p_adjust,
    perm        = f_perm,
    permutation = permutation )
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
