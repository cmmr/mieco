# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# lefse() is a port of LEfSe 1.1.2 (lefse/lefse.py, lefse_run.py,
# lefse_format_input.py and, for the plot, lefse_plot_res.py), under this
# license:
#
#   Copyright (c) 2012, Nicola Segata and Curtis Huttenhower
#
#   Permission is hereby granted, free of charge, to any person obtaining a
#   copy of this software and associated documentation files (the
#   "Software"), to deal in the Software without restriction, including
#   without limitation the rights to use, copy, modify, merge, publish,
#   distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to
#   the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
#
# The statistics LEfSe gets from R's kruskal.test(), coin's wilcox_test()
# and MASS's lda() (GPL; their code was not read) are reproduced from their
# documentation and outputs: see src/core/lefse.c.
#
# From R/lefse.r, for the tests alone: README.md, here.

# lefse(), and the details behind it, for tests: `jitter` (n x p, the
# jittered values of the features that reach the LDA, in table order) and
# `boots` (m x n_bootstraps, 1-based samples of each bootstrap) replace the
# random draws. Returns list(result, features (the 1-based features scored),
# x (their jittered values), boots (the samples drawn, 1-based), lda (p x
# pairs of classes: each pair's averaged effect), pairs, wilcoxon (each
# comparison's p-value, n_kw x comparisons, NA where only medians were
# compared)).
lefse_details <- function (
    counts, groups, data = NULL, subgroups = NULL, taxonomy = NULL,
    margin = 1L, total = 1e6,
    alpha = 0.05, wilcoxon = TRUE, wilcoxon_alpha = 0.05, lda_threshold = 2,
    n_bootstraps = 30L, boot_fraction = 0.67, min_subgroup = 10L,
    one_against_one = FALSE, same_subgroups = FALSE, p_adjust = 'BH',
    seed = 0L, cpus = n_cpus(), jitter = NULL, boots = NULL ) {

  if (missing(groups)) groups <- NULL
  lefse_run(environment())
}

#------------------------------------------------------------------------------
# The checks, the three steps, and the result.
#------------------------------------------------------------------------------
lefse_run <- function (env) {

  orig <- env$counts
  info <- lefse_input(env)
  n    <- info$n
  cpus <- env$cpus

  #--------------------------------------------------------
  # Classes and subgroups.
  #--------------------------------------------------------
  des <- lefse_groups(env, n, info$samples)
  cls <- des$cls
  lev <- des$levels
  k   <- length(lev)
  sub <- des$sub

  m <- as.integer(n * env$boot_fraction)
  if (m <= k)
    stop_input(
      '`boot_fraction` leaves ', m, ' samples per bootstrap subsample: ',
      'it must leave more than the ', k, ' groups.', arg = 'boot_fraction' )

  total <- if (is.null(env$total)) NA_real_ else env$total

  # With a taxonomy, the clades are tested instead of the features: their
  # sums, each sample rescaled by its rank-1 clades' total.
  scl <- total
  tax <- NULL
  if (!is.null(env$taxonomy)) {
    tax  <- lefse_clades(env, info, orig)
    info$features <- tax$clades$label
    if (!is.na(total)) scl <- ifelse(tax$div == 0, 0, total / tax$div)
  }
  D <- length(info$features)

  #--------------------------------------------------------
  # Kruskal-Wallis.
  #--------------------------------------------------------
  kw <- .Call(C_lefse_kw, env$counts, env$margin, scl, cls - 1L, k, cpus)
  H  <- kw$stat
  H[is.na(H)] <- NaN
  p  <- core_pchisq(H, k - 1L, lower.tail = FALSE)
  p[is.na(p)] <- NaN

  padj <- p
  ok   <- !is.na(p)
  padj[ok] <- core_p_adjust(p[ok], env$p_adjust)
  kw_pass <- !is.na(padj) & padj < env$alpha

  means <- kw$means
  dimnames(means) <- list(lev, info$features)
  big      <- apply(means, 2L, max)
  enriched <- lev[max.col(t(means), ties.method = 'first')]
  if (anyNA(names(big))) names(big) <- NULL   # (They name the result's rows.)

  #--------------------------------------------------------
  # Wilcoxon.
  #--------------------------------------------------------
  wil  <- rep(NA, D)
  wdet <- NULL
  if (env$wilcoxon && any(kw_pass)) {
    fi   <- which(kw_pass)
    w    <- lefse_wilcoxon(env, info, des, fi, scl)
    wil[fi] <- w$pass
    wdet <- w$p
  }
  pass <- kw_pass & (!env$wilcoxon | wil %in% TRUE)

  #--------------------------------------------------------
  # LDA effect size.
  #--------------------------------------------------------
  score <- rep(NaN, D)
  lda   <- NULL
  fl    <- which(pass)
  pairs <- utils::combn(k, 2L)
  if (length(fl)) {

    x <- .Call(C_lefse_columns, env$counts, env$margin, scl, fl - 1L, cpus)
    jittered <- FALSE
    if (!is.null(env$jitter)) {
      x <- env$jitter
      if (!is.numeric(x) || !identical(dim(x), c(n, length(fl))) || any(!is.finite(x)))
        stop_input('`jitter` must be a finite ', n, ' x ', length(fl), ' matrix.', arg = 'jitter')
      storage.mode(x) <- 'double'
      dimnames(x) <- NULL
      jittered <- TRUE
    }

    bts <- env$boots
    if (!is.null(bts)) {
      if (!is.numeric(bts) || !identical(dim(bts), c(m, as.integer(env$n_bootstraps))) ||
          anyNA(bts) || any(bts < 1 | bts > n | bts %% 1 != 0))
        stop_input('`boots` must be a ', m, ' x ', env$n_bootstraps, ' matrix of sample indices.', arg = 'boots')
      bts <- matrix(as.integer(bts) - 1L, m)
    }

    min_cl <- max(as.integer(min(tabulate(cls, k)) * env$boot_fraction * env$boot_fraction * 0.5), 1L)

    lda <- .Call(
      C_lefse_lda, x, fl - 1L, jittered, cls - 1L, k,
      pairs[1L, ] - 1L, pairs[2L, ] - 1L, env$n_bootstraps, m, min_cl, bts,
      env$seed, cpus )

    mx <- apply(lda$means, 1L, max)
    score[fl] <- log10(1 + mx)
  }

  reject <- pass & !is.na(score) & score > env$lda_threshold

  out <- data.frame(
    feature      = info$features,
    enriched     = enriched,
    log_max_mean = log10(pmax(big, 1)),
    kw_stat      = H,
    p_value      = p,
    p_adjusted   = padj,
    wilcoxon     = wil,
    lda_score    = score,
    reject       = reject,
    stringsAsFactors = FALSE )

  if (!is.null(tax)) {
    ranks <- attr(tax$tree, 'ranks', exact = TRUE)
    out <- data.frame(
      out[1L],
      rank  = factor(ranks[tax$clades$rank], levels = ranks),
      clade = tax$clades$name,
      out[-1L],
      stringsAsFactors = FALSE )
  }

  attr(out, 'method')         <- 'lefse'
  attr(out, 'groups')         <- lev
  attr(out, 'subgroups')      <- des$sub_names
  attr(out, 'alpha')          <- env$alpha
  attr(out, 'wilcoxon_alpha') <- env$wilcoxon_alpha
  attr(out, 'lda_threshold')  <- env$lda_threshold
  attr(out, 'n_bootstraps')        <- env$n_bootstraps
  attr(out, 'boot_fraction')  <- env$boot_fraction
  attr(out, 'total')          <- total
  attr(out, 'p_adjust')       <- env$p_adjust
  attr(out, 'log_base')       <- NA_real_
  attr(out, 'means')          <- means
  if (!is.null(tax)) {
    attr(out, 'tree')  <- tax$tree
    attr(out, 'ranks') <- attr(tax$tree, 'ranks', exact = TRUE)
  }
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(
    out, c('lefse', 'da', 'features'), base = 'data.frame',
    plots = if (is.null(tax)) 'bar' else c('bar', 'tree') )

  list(
    result   = out,
    features = fl,
    x        = if (length(fl)) lda$x,
    boots    = if (length(fl)) lda$boots + 1L,
    lda      = if (length(fl)) lda$means,
    pairs    = pairs,
    wilcoxon = wdet )
}

#------------------------------------------------------------------------------
# The clade table for `taxonomy`: replaces env$counts (and env$margin) with
# the samples x clades sums (a simple_triplet_matrix, read by the C code
# without the slam package). Returns taxonomy_tree()'s list, plus `div`:
# each sample's total of its rank-1 clades and of its features with no
# rank-1 name, which LEfSe's numerical_values() divides by.
#------------------------------------------------------------------------------
lefse_clades <- function (env, info, orig) {

  tab <- taxonomy_table(env$taxonomy, info$features, orig)
  tt  <- taxonomy_tree(tab)
  C   <- nrow(tt$clades)

  cl <- tt$clade
  cl[is.na(cl)] <- 0L
  storage.mode(cl) <- 'integer'

  res <- .Call(
    C_lefse_clades, env$counts, env$margin, cl - 1L, C, tt$rank1 - 1L, env$cpus )

  env$counts <- structure(
    list(
      i = res$i, j = res$j, v = res$v, nrow = info$n, ncol = C,
      dimnames = list(info$samples, tt$clades$label) ),
    class = 'simple_triplet_matrix' )
  env$margin <- 1L

  tt$div <- res$div
  tt
}

#------------------------------------------------------------------------------
# The arguments' checks. Returns list(D, n, features, samples).
#------------------------------------------------------------------------------
lefse_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  na_rule(env, 'counts', c('groups', 'subgroups'))
  validate_cpus(env)
  validate_seed(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) {
    storage.mode(counts) <- 'double'
    env$counts <- counts
  }

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop_input('`counts` must be numeric.', arg = 'counts')
  if (!all(is.finite(vals)))
    stop_input('`counts` must not contain NA, NaN, or infinite values.', arg = 'counts')
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  remove('vals')

  num <- function (arg, lo, hi, lo_ok = FALSE, hi_ok = FALSE, what) {
    v <- env[[arg]]
    ok <- is.numeric(v) && length(v) == 1L && !is.na(v) && is.finite(v) &&
      (if (lo_ok) v >= lo else v > lo) && (if (hi_ok) v <= hi else v < hi)  # nocov: no check passes lo_ok = TRUE
    if (!ok) stop_input('`', arg, '` must be ', what, '.', arg = arg)
    env[[arg]] <- as.double(v)
  }
  num('alpha',          0, 1, what = 'a single number strictly between 0 and 1')
  num('wilcoxon_alpha', 0, 1, what = 'a single number strictly between 0 and 1')
  num('boot_fraction',  0, 1, hi_ok = TRUE, what = 'a single number above 0 and at most 1')
  num('lda_threshold', -Inf, Inf, what = 'a single finite number')

  if (!is.null(env$total))
    num('total', 0, Inf, what = 'NULL or a single positive number')

  int <- function (arg, lo) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || !is.finite(v) || v %% 1 != 0 || v < lo || v > .Machine$integer.max)
      stop_input('`', arg, '` must be a whole number of at least ', lo, '.', arg = arg)
    env[[arg]] <- as.integer(v)
  }
  int('n_bootstraps', 1L)
  int('min_subgroup', 0L)

  for (arg in c('wilcoxon', 'one_against_one', 'same_subgroups')) {
    if (!isTRUE(env[[arg]]) && !isFALSE(env[[arg]]))
      stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
    env[[arg]] <- isTRUE(env[[arg]])
  }

  env$p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  margin <- env$margin
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  if (D < 1L) stop_input('`counts` must have at least one feature.', arg = 'counts') # nocov: validate_counts() refuses empty tables

  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
  list(
    D        = D,
    n        = n,
    features = if (is.null(features)) as.character(seq_len(D)) else features,
    samples  = if (length(dn[[margin]])) as.character(dn[[margin]]) )
}

#------------------------------------------------------------------------------
# Classes and subgroups. Returns list(cls (1-based class of each sample),
# levels, sub (1-based subgroup of each sample), sub_class (each subgroup's
# class), sub_name (each subgroup's name, NA without subgroups), sub_names
# (NULL or the distinct names)).
#------------------------------------------------------------------------------
lefse_groups <- function (env, n, samples) {

  ref <- '`counts`'
  val <- test_group_values(env$groups, env$data, n, samples, ref = ref)$groups
  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  cls <- match(val, lev)
  lev <- as.character(lev)
  if (length(lev) < 2L)
    stop_input('`groups` must have at least two groups.', arg = 'groups')

  if (is.null(env$subgroups)) {
    return (list(
      cls = cls, levels = lev, sub = cls, sub_class = seq_along(lev),
      sub_name = rep(NA_character_, length(lev)), sub_names = NULL ))
  }

  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    dn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(samples, n, dn, nrow(data), ref = ref)
  }
  sv <- per_sample(env$subgroups, 'subgroups', data, idx, samples, n, ref = ref)
  if (anyNA(sv))
    stop_input('`subgroups` must not contain NAs.', arg = 'subgroups', class = 'mieco_na_error')  # nocov: na_rule() has left out samples with NA in `subgroups`

  slev <- if (is.factor(sv)) levels(droplevels(sv)) else sort(unique(sv), method = 'radix')
  scode <- match(sv, slev)
  slev  <- as.character(slev)
  slev[is.na(slev)] <- 'NA'   # (A factor's level NA, as `groups` has it.)

  # Subgroups: each class's subgroup values, in order.
  key  <- (cls - 1L) * length(slev) + scode
  keys <- sort(unique(key))
  list(
    cls       = cls,
    levels    = lev,
    sub       = match(key, keys),
    sub_class = (keys - 1L) %/% length(slev) + 1L,
    sub_name  = slev[(keys - 1L) %% length(slev) + 1L],
    sub_names = slev )
}

#------------------------------------------------------------------------------
# test_rep_wilcoxon_r(), for the features `fi` (1-based). Returns
# list(pass (logical, per feature), p (the comparisons' p-values, NA where
# only medians were compared)).
#------------------------------------------------------------------------------
lefse_wilcoxon <- function (env, info, des, fi, total) {

  k   <- length(des$levels)
  sc  <- des$sub_class
  ns  <- tabulate(des$sub, length(sc))
  nf  <- length(fi)
  has <- !is.null(des$sub_names)

  # Every comparison: pair of classes, subgroups, and whether it is made.
  cmp <- NULL
  for (a in seq_len(k - 1L)) for (b in (a + 1L):k)
    for (i in which(sc == a)) for (j in which(sc == b))
      cmp <- rbind(cmp, c(a, b, i, j, !(has && env$same_subgroups && des$sub_name[[i]] != des$sub_name[[j]])))

  made <- cmp[, 5L] == 1L
  st <- .Call(
    C_lefse_wilcoxon, env$counts, env$margin, total, fi - 1L, des$sub - 1L,
    length(sc), cmp[made, 3L] - 1L, cmp[made, 4L] - 1L, env$cpus )

  # The comparisons' p-values: coin::wilcox_test()'s asymptotic test.
  pv  <- st$p
  med <- ns[cmp[made, 3L]] < env$min_subgroup | ns[cmp[made, 4L]] < env$min_subgroup
  pv[, med] <- NA

  # The decisions, comparison by comparison, as LEfSe makes them.
  npair <- k * (k - 1L) / 2L
  diff  <- matrix(TRUE, nf, npair)
  pidx  <- 0L
  col   <- 0L
  for (a in seq_len(k - 1L)) for (b in (a + 1L):k) {
    pidx  <- pidx + 1L
    rows  <- which(cmp[, 1L] == a & cmp[, 2L] == b)
    brk   <- rep(FALSE, nf)
    first <- rep(TRUE, nf)
    dirn  <- rep(NA, nf)
    for (r in rows) {
      if (!made[[r]]) next
      col <- col + 1L
      sx  <- st$med1[, col]
      sy  <- st$med2[, col]
      lt  <- sx < sy
      eq  <- sx == sy
      live <- !brk
      # Both subgroups hold one and the same value: fails.
      same <- st$same[, col]
      brk[live & same] <- TRUE
      live <- live & !same
      tres <- if (med[[col]]) rep(TRUE, nf) else pv[, col] < 2 * env$wilcoxon_alpha
      tres[is.na(tres)] <- FALSE
      f1 <- live & first
      if (any(f1)) {
        dirn[f1 & tres] <- lt[f1 & tres]
        brk[f1 & !tres] <- TRUE
        first[f1] <- FALSE
      }
      later <- live & !f1
      brk[later & (!tres | lt != dirn | eq)] <- TRUE
    }
    diff[, pidx] <- !brk
  }

  pass <- if (k == 2L) diff[, 1L]
  else if (env$one_against_one) apply(diff, 1L, all)
  else {
    pr <- utils::combn(k, 2L)
    apply(diff, 1L, function (d) any(vapply(seq_len(k), function (cl) {
      all(d[pr[1L, ] == cl | pr[2L, ] == cl]) }, logical(1))))
  }

  colnames(pv) <- NULL
  list(pass = pass, p = pv)
}
