# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Hierarchical Partitioning
#'
#' How much of the variation in a community each of several sets of
#' explanatory variables explains, shared fractions included: the
#' hierarchical partitioning of Chevan & Sutherland (1991), generalized to
#' redundancy analysis ([rda()]), distance-based redundancy analysis
#' ([dbrda()]) and canonical correspondence analysis ([cca()]) by Lai et al.
#' (2022), with the same results as `rdacca.hp::rdacca.hp()`. Each set's
#' **individual** importance is the fraction it explains on its own plus an
#' equal share of every fraction it shares with other sets, so that the
#' individual importances add up to the adjusted \eqn{R^2} of all the sets
#' together, and can be compared as percentages. An optional permutation
#' test of each individual importance is that of `rdacca.hp::permu.hp()`.
#'
#' @inheritParams varpart
#' @inherit pseudocount_section
#' @inheritSection documentation Input Types
#'
#' @param ...  Two or more sets of explanatory variables, each one of:
#'   * a one-sided formula over the columns of `data`, such as
#'     `~ ph + temp`;
#'   * a data frame, whose factor and character columns are coded as dummy
#'     variables, as `model.matrix()` codes them;
#'   * a numeric matrix, used as it is (such as spatial eigenvectors); or
#'   * a vector or factor (one variable).
#'
#'   Or **one** formula, data frame or matrix alone, with two or more terms
#'   or columns: each term or column is then a set of its own (each
#'   variable's importance, as `rdacca.hp(iv = )` with a data frame), named
#'   by it. A factor is one set (all its levels together).
#'
#'   As in [varpart()], the kinds may be mixed, rows are matched to the
#'   samples of `x` by name, and sets given as named arguments take those
#'   names (otherwise they are `X1`, `X2`, and so on). At most 20 sets: the
#'   method fits all \eqn{2^k - 1} unions of \eqn{k} sets, and warns above
#'   13.
#'
#' @param sets  The sets instead of `...`, for a program that names columns
#'        rather than writing formulas: a named list of sets, each a
#'        character vector of column names of `data` (an additive model of
#'        them) or a one-sided formula, such as `list(env = c("ph",
#'        "temp"), space = c("x", "y"))`. A list of one set is split into
#'        one set per column or term, as for one formula in `...`. Default:
#'        `NULL`, the sets of `...`.
#'
#' @param adjusted  Partition the adjusted \eqn{R^2} (`TRUE`, as
#'        `rdacca.hp(type = "adjR2")`), or \eqn{R^2} itself (`FALSE`, as
#'        `type = "R2"`), which is biased upwards and grows with the
#'        number of variables in a set. Default: `TRUE`.
#'
#' @param test_permutations  Test each set's individual importance with
#'        this many permutations (as `rdacca.hp::permu.hp()`); `0` for no
#'        test. When the sets were split from one formula, data frame or
#'        matrix (each a variable), every permutation shuffles each set's
#'        values on its own; when they were given as separate sets, it
#'        shuffles the samples' rows of all the sets together. In the second
#'        case it may be a matrix with one permutation of the samples per
#'        row (such as from `permute::shuffleSet()`). For RDA and db-RDA
#'        only, and for at most 13 sets. Default: `0`.
#'
#' @param permutations  With `chisquare = TRUE` and `adjusted = TRUE`: the
#'        number of permutations for each adjusted \eqn{R^2} of CCA (at
#'        least 1), or a matrix with one permutation of the samples per row,
#'        as in [varpart()]. Not the test's: see `test_permutations`.
#'        Default: `1000`.
#'
#' @param seed  The random seed for the permutations of `permutations` and
#'        of `test_permutations`. Default: `0`.
#'
#' @return A mieco result (see [mieco]) of kind `varpart_hierarchical`: a
#'   data frame with one row per set, and columns:
#'
#'   * `set`: The set's name.
#'   * `df`: The number of model columns of the set (its rank).
#'   * `unique`: The fraction that the set explains on its own, given all
#'     the others (`varpart()`'s unique fraction).
#'   * `average_share`: Its share of the fractions it has in common with
#'     other sets: each such fraction divided by the number of sets that
#'     share it, summed. May be negative.
#'   * `individual`: `unique + average_share`, the set's individual
#'     importance.
#'   * `individual_percent`: `individual` as a percentage of the sum of
#'     all sets' individual importances, which is the \eqn{R^2} (or
#'     adjusted \eqn{R^2}) of all the sets together.
#'   * `p_value`: With `test_permutations`, the permutation p-value of
#'     `individual`: the share of permutations, counting the data as one,
#'     whose individual importance is at least the observed one.
#'
#'   Attributes:
#'
#'   * `explained`: The \eqn{R^2}, or adjusted \eqn{R^2}, of all the sets
#'     together (rdacca.hp's `Total_explained_variation`).
#'   * `commonalities`: A data frame of every fraction of the commonality
#'     analysis (rdacca.hp's `Var.part`), the \eqn{2^k - 1} regions of the
#'     Venn diagram of the sets: `sets` (the sets that share it, such as
#'     `"env & space"`), `n_sets`, `fraction` and `percent` (of
#'     `explained`). The fractions of one set are the unique ones. For two
#'     to four sets they are [varpart()]'s fractions.
#'   * `unions`: A data frame of every union of sets: `sets` (joined by
#'     `+`), `df` (its rank), `r_squared` and `adj_r_squared`.
#'   * `adjusted`: Whether the adjusted \eqn{R^2} was partitioned.
#'   * `method`: `'rda'`, `'dbrda'`, or `'cca'`.
#'   * `norm`: The normalization, for RDA.
#'   * `total`: The total inertia, as in [varpart()].
#'   * `n`: The number of samples.
#'   * `set_labels`: The sets as given, named by their names.
#'   * `n_perm`: For CCA with `adjusted`, the number of permutations per
#'     adjusted \eqn{R^2}.
#'   * With `test_permutations`: `n_perm_test`, the number of permutations;
#'     `permuted`, `"each set"` or `"all sets together"`; and
#'     `individual_perm`, the individual importances of every permutation
#'     (one row per permutation, one column per set).
#'
#'   `as.data.frame()` gives the sets' table, and with `part =
#'   "commonalities"` or `"unions"` the others. `plot()` draws [plot_bar()]
#'   of the individual importances, and, for two to four sets,
#'   [plot_venn()] of the commonalities (see [varpart_hierarchical_plots]).
#'
#' @details
#'
#' **Method**
#'
#' For each of the \eqn{2^k - 1} non-empty unions \eqn{S} of the \eqn{k}
#' sets, the constrained ordination of `x` on the union's model columns
#' gives \eqn{R^2(S)} and its adjusted value, exactly as in [varpart()]
#' (Ezekiel's adjustment for RDA and db-RDA, permutations for CCA;
#' Peres-Neto et al. 2006), with \eqn{R^2(\emptyset) = 0}. Commonality
#' analysis (Seibold & McPhee 1979) turns them into the fraction
#' \eqn{C_W} shared by exactly the sets of \eqn{W}: with \eqn{A} all the
#' sets and \eqn{g(T) = R^2(A) - R^2(A \setminus T)}, the variation lost
#' when the sets of \eqn{T} are dropped,
#' \deqn{C_W = \sum_{T \subseteq W} (-1)^{|W| - |T|} g(T),}{C_W = sum over T in W of (-1)^(|W| - |T|) g(T),}
#' computed as a Möbius inversion over the lattice of subsets in
#' \eqn{O(k 2^k)} steps. Set \eqn{j}'s unique fraction is
#' \eqn{C_{\{j\}}}, and its individual importance (Lai et al. 2022)
#' \deqn{I_j = \sum_{W \ni j} C_W / |W|,}{I_j = sum over W containing j of C_W / |W|,}
#' which equals the average, over every order in which the sets can enter
#' a model, of the increase in \eqn{R^2} when set \eqn{j} enters (Chevan &
#' Sutherland 1991). The \eqn{I_j} add up to \eqn{R^2(A)}.
#'
#' The test (`rdacca.hp::permu.hp()`'s, found from its documentation and
#' outputs) recomputes every individual importance for each permutation of
#' the sets' rows, and gives \eqn{p = (b + 1) / (N + 1)} for \eqn{b} of
#' the \eqn{N} permutations whose importance is at least the observed one.
#' Sets split from one formula, data frame or matrix are each permuted
#' separately (so the variables lose their correlations with each other as
#' well as with `x`); sets given separately are permuted together (as
#' permuting the samples of `x` would).
#'
#'
#' **Speed**
#'
#' For RDA and db-RDA, one pass over the table's non-zeros (or the
#' distances) gives the cross products of all the sets' columns, and every
#' union's \eqn{R^2} follows from a small QR decomposition of its columns,
#' without another pass, as in [varpart()]. The test makes one such pass
#' per permutation; when the sets are permuted together, the unions' QR
#' decompositions are the same in every permutation and are made once, and
#' when each set is permuted on its own they are made again for each
#' permutation, which is the slower case. For CCA, each union is a [cca()]
#' with its permutations. Results are identical for any number of `cpus`.
#'
#'
#' **Differences from rdacca.hp**
#'
#' * One function: the sets' table, the commonalities (`var.part = TRUE`)
#'   and the test (`permu.hp()`) are all in the result.
#' * rdacca.hp rounds its values to four decimals, and its test compares
#'   the rounded values (strictly greater); mieco keeps full precision, and
#'   counts permutations whose importance is at least the observed one.
#' * Permutations come from mieco's own generator (`seed`), so p-values
#'   differ by chance alone, unless sets permuted together are given a
#'   permutation matrix.
#' * Normalizations are mieco's (`norm`); there is no `scale`, no `add` and
#'   no `sqrt.dist` for distances, and no `dbrdatype = "capscale"`.
#' * The CCA test is not offered (it nests the adjusted \eqn{R^2}'s
#'   permutations in the test's).
#'
#'
#' **Same names in other packages**
#'
#' `rdacca.hp::rdacca.hp()` and `hier.part::hier.part()` compute the same
#' partition under other names.
#'
#' @references
#' `r mieco_refs('chevan1991', 'lai2022', 'seibold1979', 'peresneto2006')`
#'
#' @seealso [varpart()], [rda()], [dbrda()], [cca()], [forward_select()]
#'
#' @export
#' @examples
#'     # 40 samples: two environmental variables, and coordinates.
#'     set.seed(1)
#'     meta <- data.frame(
#'       ph   = runif(40, 5, 8),
#'       temp = runif(40, 10, 20),
#'       x    = runif(40),
#'       y    = runif(40) )
#'     counts <- matrix(rpois(40 * 15, 4), 40, 15)
#'     counts[, 1:5] <- counts[, 1:5] + round(3 * meta$ph + 4 * meta$x)
#'
#'     # Each variable's importance in a tb-RDA of the Hellinger table.
#'     hp <- varpart_hierarchical(
#'       counts, ~ ph + temp + x + y, data = meta, norm = 'hellinger' )
#'     hp
#'     plot(hp)
#'
#'     # Two sets of variables, on Bray-Curtis distances, with a test.
#'     hp <- varpart_hierarchical(
#'       bray(counts), env = ~ ph + temp, space = ~ x + y, data = meta,
#'       test_permutations = 99 )
#'     hp
#'     plot_venn(hp)
#'
varpart_hierarchical <- function (
    x, ..., data = NULL, sets = NULL, norm = 'none', pseudocount = 'auto', margin = 1L,
    chisquare = FALSE, adjusted = TRUE, test_permutations = 0L, permutations = 1000L,
    seed = 0L, cpus = n_cpus() ) {
  mieco_begin('varpart_hierarchical')

  env <- parent.frame()

  validate_cpus()
  validate_seed()
  if (!is.matrix(test_permutations)) check_limits(test_permutations, 'test_permutations', 'varpart_hierarchical')

  if (!isTRUE(chisquare) && !isFALSE(chisquare))
    stop_input('`chisquare` must be TRUE or FALSE.', arg = 'chisquare')
  if (!isTRUE(adjusted) && !isFALSE(adjusted))
    stop_input('`adjusted` must be TRUE or FALSE.', arg = 'adjusted')
  if (chisquare && adjusted && !is.matrix(permutations))
    check_limits(permutations, 'permutations', 'varpart_hierarchical')

  testing <- is.matrix(test_permutations) || test_permutations > 0
  if (testing && chisquare)
    stop_input(
      'The test of the individual importances is for RDA and db-RDA: with ',
      '`chisquare = TRUE`, set `test_permutations = 0`.', arg = 'test_permutations' )


  #--------------------------------------------------------
  # The response, the sets and their model columns.
  #--------------------------------------------------------
  s <- varpart_setup(
    x, list(...), as.list(substitute(list(...)))[-1], sets, data,
    norm, pseudocount, margin, chisquare, env, split = TRUE,
    check_k = function (k) {
      if (k < 2)
        stop_input(
          'Give two or more sets of explanatory variables in `...`, or one ',
          'formula, data frame or matrix with two or more terms or columns; got ',
          if (k == 1) 'one with one.' else 'none.' )
      if (k > 20)
        stop_input('Give at most 20 sets of explanatory variables (2^k - 1 unions are fitted); got ', k, '.')
      if (k > 13 && testing)
        stop_input(
          'The test of the individual importances is for at most 13 sets; got ', k,
          '. Set `test_permutations = 0`.', arg = 'test_permutations' )
      if (k > 13)
        warning(  # nocov start: 14 or more sets, 16,383 or more fits
          k, ' sets: ', format(2^k - 1, big.mark = ','), ' unions of sets are ',
          'fitted, which may take long.', call. = FALSE )  # nocov end
    })

  k     <- s$k
  y     <- s$y
  n     <- y$n
  X     <- s$X
  owner <- s$owner
  nms   <- s$nms
  masks <- seq_len(2^k - 1)


  #--------------------------------------------------------
  # Every union's R-squared, adjusted R-squared and rank,
  # indexed by bit mask (1 .. 2^k - 1).
  #--------------------------------------------------------
  if (y$kind == 'cca') {
    mask_cols <- function (mask) which(owner %in% which(bitwAnd(mask, 2^(seq_len(k) - 1)) > 0))
    fits  <- varpart_cca(y, X, masks, mask_cols, permutations, seed, cpus, adjusted, fixed = FALSE)
    r2    <- vapply(fits, `[[`, 0, 'r2')
    adj   <- vapply(fits, `[[`, 0, 'adj')
    rank  <- vapply(fits, `[[`, 0L, 'rank')
    total <- fits[[1]]$total
  }
  else {
    model <- response_cross(y, X, cpus)
    if (!(model$total > 0))
      stop_input('`x` has no variation to partition.', arg = 'x')
    total <- model$total
    fit   <- hp_unions(hp_reduce(model$xc), owner, k, matrix(model$cross, ncol = 1L))
    rank  <- fit$rank
    r2    <- drop(fit$inertia) / total
    adj   <- hp_adjust(r2, n, rank)
  }

  single <- 2^(seq_len(k) - 1)
  if (any(empty <- rank[single] == 0))
    stop_input('Set ', name_list(nms[empty]), ' has no variation among the samples.', arg = 'sets')

  if (sum(rank[single]) > rank[[2^k - 1]])
    warning(
      'Some sets are collinear (their columns are linear combinations of ',
      'each other\'s): ', sum(rank[single]) - rank[[2^k - 1]], ' of ',
      sum(rank[single]), ' model columns are shared, and are counted in ',
      'the shared fractions.', call. = FALSE )


  #--------------------------------------------------------
  # Commonalities and individual importances.
  #--------------------------------------------------------
  v     <- if (adjusted) adj else r2
  comm  <- drop(hp_commonality(matrix(v, ncol = 1L), k))
  ind   <- drop(hp_individual(matrix(comm, ncol = 1L), k))
  expl  <- v[[2^k - 1]]

  out <- data.frame(
    set                = nms,
    df                 = as.integer(rank[single]),
    unique             = comm[single],
    average_share      = ind - comm[single],
    individual         = ind,
    individual_percent = 100 * ind / expl,
    stringsAsFactors   = FALSE )


  #--------------------------------------------------------
  # The test.
  #--------------------------------------------------------
  if (testing) {
    perm <- hp_test(y, model, owner, k, n, adjusted, test_permutations, s$split, seed, cpus)
    out$p_value <- perm_p(ind, perm)
    colnames(perm) <- nms
  }


  #--------------------------------------------------------
  # The fractions and unions, by size, then in order.
  #--------------------------------------------------------
  subsets <- unlist(lapply(seq_len(k), function (j) utils::combn(k, j, simplify = FALSE)), recursive = FALSE)
  idx     <- vapply(subsets, function (s) as.integer(sum(2^(s - 1))), 0L)
  n_sets  <- lengths(subsets)

  attr(out, 'explained')     <- expl
  attr(out, 'commonalities') <- data.frame(
    sets     = vapply(subsets, function (s) paste(nms[s], collapse = ' & '), ''),
    n_sets   = n_sets,
    fraction = comm[idx],
    percent  = 100 * comm[idx] / expl,
    stringsAsFactors = FALSE )
  attr(out, 'unions') <- data.frame(
    sets          = vapply(subsets, function (s) paste(nms[s], collapse = '+'), ''),
    df            = as.integer(rank[idx]),
    r_squared     = r2[idx],
    adj_r_squared = adj[idx],
    stringsAsFactors = FALSE )
  attr(out, 'adjusted')   <- adjusted
  attr(out, 'method')     <- y$kind
  attr(out, 'norm')       <- if (y$kind == 'rda') y$norm_name
  attr(out, 'total')      <- total
  attr(out, 'n')          <- n
  attr(out, 'set_labels') <- s$set_labels
  if (y$kind == 'cca' && adjusted) attr(out, 'n_perm') <- fits[[1]]$n_perm
  if (testing) {
    attr(out, 'n_perm_test')     <- nrow(perm)
    attr(out, 'permuted')        <- if (s$split) 'each set' else 'all sets together'
    attr(out, 'individual_perm') <- perm
  }

  new_mieco(
    out, 'varpart_hierarchical', base = 'data.frame',
    plots = if (k <= 4) c('bar', 'venn') else 'bar',
    norm  = if (y$kind == 'rda' && !identical(y$norm_name, 'none')) y$norm_name )
}



#------------------------------------------------------------------------------
# A factor M of the centred design `xc` (n x m) with xc = Q M for Q with
# orthonormal columns: the R of a QR decomposition without pivoting
# (min(n, m) x m). The columns of M have the same lengths and inner products
# as those of xc, so a QR decomposition of any of its columns makes the same
# rank decisions and R factor (up to signs) as one of xc's columns, at the
# cost of an m-row matrix rather than an n-row one.
#------------------------------------------------------------------------------
hp_reduce <- function (xc) {
  q <- qr(xc, tol = 0)
  qr.R(q)[, order(q$pivot), drop = FALSE]
}



#------------------------------------------------------------------------------
# The inertia that every union of the k sets explains (rows, by bit mask
# 1 .. 2^k - 1), for each of the q cross-product matrices Xc' B Xc in the
# columns of `cross` (m^2 x q), and each union's rank. `M` is hp_reduce()'s
# factor of the design, and `owner` each column's set. For a union S with
# kept columns K and R^-1 of their QR decomposition (tolerance 1e-7, as
# vegan decides the rank), the inertia is trace(R^-T C_KK R^-1) =
# sum(C_KK * R^-1 R^-T): one weighted sum per union and permutation.
#------------------------------------------------------------------------------
hp_unions <- function (M, owner, k, cross) {

  m     <- ncol(M)
  q     <- ncol(cross)
  nmask <- 2^k - 1
  bits  <- 2^(seq_len(k) - 1)
  inertia <- matrix(0, nmask, q)
  rank    <- integer(nmask)

  for (mask in seq_len(nmask)) {
    cols <- which(owner %in% which(bitwAnd(mask, bits) > 0))
    qq   <- qr(M[, cols, drop = FALSE], tol = 1e-7)
    r    <- qq$rank
    rank[[mask]] <- r
    if (r == 0) next
    kept <- cols[qq$pivot[seq_len(r)]]
    ri   <- backsolve(qr.R(qq)[seq_len(r), seq_len(r), drop = FALSE], diag(r))
    at   <- rep(kept, times = r) + (rep(kept, each = r) - 1L) * m
    inertia[mask, ] <- crossprod(cross[at, , drop = FALSE], as.vector(tcrossprod(ri)))
  }

  list(inertia = inertia, rank = rank)
}



# Ezekiel's adjusted R-squared of every union (rows of `r2`, a vector or
# matrix), with ranks `rank`: NA without residual degrees of freedom.
hp_adjust <- function (r2, n, rank) {
  dfr <- n - rank - 1
  adj <- 1 - (1 - r2) * (n - 1) / ifelse(dfr > 0, dfr, NA_real_)
  adj[dfr <= 0] <- NA_real_
  adj
}



#------------------------------------------------------------------------------
# The commonalities of k sets: from the R-squared of every union (rows of
# `v`, by bit mask 1 .. 2^k - 1; one column per permutation), the fraction
# shared by exactly the sets of each mask, C_W = sum over T in W of
# (-1)^(|W| - |T|) g(T), with g(T) = v(all) - v(all \ T) and v(empty) = 0.
# The Möbius inversion of g over the subset lattice, one set at a time:
# O(k 2^k).
#------------------------------------------------------------------------------
hp_commonality <- function (v, k) {
  all_ <- 2^k - 1
  # Rows 1 .. 2^k are masks 0 .. 2^k - 1.
  v0 <- rbind(0, v)
  h  <- v0[rep(all_ + 1, all_ + 1), , drop = FALSE] - v0[(all_ - 0:all_) + 1, , drop = FALSE]
  for (b in 2^(seq_len(k) - 1)) {
    hit <- which(bitwAnd(0:all_, b) > 0)
    h[hit, ] <- h[hit, , drop = FALSE] - h[hit - b, , drop = FALSE]
  }
  h[-1, , drop = FALSE]
}



# Each set's individual importance (rows; one column per permutation): the
# sum of the commonalities it is part of (`comm`, from hp_commonality()),
# each divided by the number of sets that share it.
hp_individual <- function (comm, k) {
  masks <- seq_len(2^k - 1)
  size  <- integer(length(masks))
  for (b in 2^(seq_len(k) - 1)) size <- size + (bitwAnd(masks, b) > 0)
  share <- comm / size
  out   <- matrix(0, k, ncol(comm))
  for (j in seq_len(k)) {
    hit <- bitwAnd(masks, 2^(j - 1)) > 0
    out[j, ] <- colSums(share[hit, , drop = FALSE])
  }
  out
}



#------------------------------------------------------------------------------
# The permutation test's individual importances: one row per permutation,
# one column per set. `test_permutations` is a count (permutations from
# C_perm_indices() with `seed`) or, with the sets permuted together, a
# matrix of permutations (one per row). With `split` (the sets are the terms
# or columns of one formula, data frame or matrix), each set's rows are
# permuted with a permutation of its own, as rdacca.hp::permu.hp() permutes
# each column of `iv`; else all sets' rows together, as permu.hp() does with
# a list of tables. The permutations' cross products come from passes over
# the data (C_cord_cross()), each for many permutations; with the sets
# permuted together, the design's QR decompositions are those of the data,
# made once (hp_unions()), else they are made for each permutation.
#------------------------------------------------------------------------------
hp_test <- function (y, model, owner, k, n, adjusted, test_permutations, split, seed, cpus) {

  if (is.matrix(test_permutations) && split)
    stop_input(
      'A matrix of `test_permutations` permutes the rows of all the sets ',
      'together; the sets split from one formula, data frame or matrix are ',
      'each permuted on their own. Give a number of permutations.', arg = 'test_permutations' )

  pm     <- perm_matrix(test_permutations, n)
  n_perm <- pm$n_perm
  xc     <- model$xc
  m      <- ncol(xc)

  # The permutations, 1-based, one per column: n_perm of them, or
  # n_perm * k with each set permuted on its own (permutation i of set j
  # being column (i - 1) * k + j).
  perms <- if (!is.null(pm$perms)) pm$perms + 1L
           else .Call(C_perm_indices, n, n_perm * (if (split) k else 1L), NULL, seed)

  # Permutation i's design: the rows of the sets permuted together, or
  # each set's with its own permutation.
  design_of <- function (i) {
    if (!split) return (xc[perms[, i], , drop = FALSE])
    xp <- xc
    for (j in seq_len(k)) {
      cj <- owner == j
      xp[, cj] <- xc[perms[, (i - 1L) * k + j], cj, drop = FALSE]
    }
    xp
  }

  # Their cross products (m^2 x n_perm), the designs side by side in chunks
  # of at most about 2^22 values (n or the features, by columns), one pass
  # over the data per chunk.
  p_feat <- if (y$kind == 'rda') cca_dims(y$counts, y$margin)$p else n
  chunk  <- max(1L, floor(2^22 / (max(n, p_feat) * m)))
  cross  <- matrix(0, m * m, n_perm)
  for (c0 in seq(1L, n_perm, by = chunk)) {
    ids <- c0:min(n_perm, c0 + chunk - 1L)
    xb  <- do.call(cbind, lapply(ids, design_of))
    cross[, ids] <- cord_cross(y, xb, m, cpus)$cross
  }

  value_of <- function (inertia, rank) {
    r2 <- inertia / model$total
    if (adjusted) hp_adjust(r2, n, rank) else r2
  }

  # Permuted together, the design's QR decompositions don't change.
  if (!split) {
    fit <- hp_unions(hp_reduce(xc), owner, k, cross)
    v   <- value_of(fit$inertia, fit$rank)
    return (t(hp_individual(hp_commonality(v, k), k)))
  }

  out <- matrix(0, n_perm, k)
  for (i in seq_len(n_perm)) {
    fit <- hp_unions(hp_reduce(design_of(i)), owner, k, cross[, i, drop = FALSE])
    v   <- value_of(fit$inertia, fit$rank)
    out[i, ] <- hp_individual(hp_commonality(v, k), k)
  }
  out
}



print_mieco_varpart_hierarchical <- function (x, digits = 4L, ...) {

  method <- attr(x, 'method')
  n      <- attr(x, 'n')
  k      <- nrow(x)
  total  <- attr(x, 'total')
  what   <- if (isTRUE(attr(x, 'adjusted'))) 'adjusted R-squared' else 'R-squared'

  how <- switch(
    method,
    rda   = sprintf('RDA%s', if (!identical(attr(x, 'norm'), 'none')) sprintf(' (%s)', attr(x, 'norm')) else ''),
    dbrda = 'db-RDA',
    cca   = if (is.null(attr(x, 'n_perm'))) 'CCA'
            else sprintf('CCA (adjusted R-squared from %d permutations)', attr(x, 'n_perm')) )

  cat(sprintf('Hierarchical partitioning of the %s by %s: %d samples, %d sets\n', what, how, n, k))
  cat(sprintf(
    'Total inertia: %s%s\n', format(signif(total, 6)),
    if (method == 'rda') sprintf(' (sum of squares; variance %s)', format(signif(total / (n - 1), 6))) else '' ))
  fmt <- function (v) if (is.na(v)) 'NA' else formatC(v, format = 'f', digits = digits)
  cat(sprintf('Explained by all sets (%s): %s\n', what, fmt(attr(x, 'explained'))))
  if (!is.null(attr(x, 'n_perm_test')))
    cat(sprintf('Test: %d permutations of %s\n', attr(x, 'n_perm_test'), attr(x, 'permuted')))
  cat('\n')

  df <- as.data.frame(unclass(x)[names(x)], stringsAsFactors = FALSE)
  for (nm in c('unique', 'average_share', 'individual'))
    df[[nm]] <- round(df[[nm]], digits)
  df$individual_percent <- round(df$individual_percent, 2L)
  if ('p_value' %in% names(df)) df$p_value <- format.pval(df$p_value, digits = 3L)
  print(df, row.names = FALSE)

  invisible(x)
}



as_data_frame_mieco_varpart_hierarchical <- function (x, part = 'sets', ...) {
  part <- match.arg(part, c('sets', 'commonalities', 'unions'))
  if (part == 'sets') {
    out <- unclass(x)[names(x)]
    return (as.data.frame(out, stringsAsFactors = FALSE))
  }
  attr(x, part, exact = TRUE)
}



#' Plots of a Hierarchical Partitioning
#'
#' `plot()` of a [varpart_hierarchical()] result draws [plot_bar()]: a
#' horizontal bar of each set's individual importance, with its unique
#' fraction as a narrower, darker bar inside it, largest at the top, as
#' rdacca.hp's figures show them. For two to four sets, [plot_venn()]
#' draws the commonalities as a Venn diagram, as [varpart()]'s.
#'
#' @section Arguments:
#' Given to `plot()` or to the `plot_*()` function, after `x`:
#'
#' * `percent`: for [plot_bar()], show the individual importances as
#'   percentages of the variation that all the sets explain
#'   (`individual_percent`), as `rdacca.hp`'s `plot.perc = TRUE`.
#'   Default: `FALSE`.
#' * `digits`: for [plot_venn()], the number of decimal places of the
#'   fractions. Default `2`.
#' * `col`: the colour of the bars, or the sets' colours in the Venn
#'   diagram (one per set; by default the Okabe-Ito palette, see
#'   [mieco_plots]).
#' * `layout`: for [plot_venn()]: `"fixed"` (the default) draws the same diagram whatever
#'   the values, with every region about the same size; `"proportional"`
#'   sizes the regions to their fractions, as nearly as `shape` allows
#'   (an area-proportional Euler diagram: see *Areas in
#'   proportion* in [shared_features_plots]).
#' * `shape`: for `layout = "proportional"`: `"circle"` (the default) or
#'   `"ellipse"`, which fits more closely, and often exactly for three sets,
#'   but whose sizes are harder to judge by eye.
#' * `loss`: for `layout = "proportional"`: what the fit makes as small as
#'   it can, between the regions' areas and their values.
#'   `"sum_squared"` (the default): the sum of the squared differences, which
#'   the largest regions decide. `"sum_absolute"`: of the absolute
#'   differences. `"sum_squared_region_error"` and
#'   `"sum_absolute_region_error"`: the same, of shares of the total.
#'   `"stress"`: the sum of squares left by the best scaling of the values.
#'   `"log_sum_absolute"`: the absolute differences of the logarithms (of 1
#'   more), which counts small regions for more.
#' * `...`: Passed on to [graphics::plot.default()], such as `main`, `sub`
#'   or `cex`; and `caption`, which replaces the caption.
#'
#' @details
#' The bars' labels give each set's p-value when the result has a test.
#' A negative average share (sets that explain more together than apart)
#' makes a set's individual importance smaller than its unique fraction,
#' so its inner bar is the longer.
#'
#' With `layout = "proportional"`, the area of each region is in proportion to
#' its fraction (its commonality). A negative fraction can't have an area: it is taken as 0,
#' and named in the caption with its value. So is a set that has no fraction
#' above 0, which has no shape. The residuals are not drawn: their
#' value is in the corner, as in the fixed layout.
#'
#' @return `x`, invisibly; or, with `layout = "proportional"`, the data frame of
#'   the regions that [shared_features_plots] describes, whose `size` is the
#'   fraction.
#'
#' @seealso [varpart_hierarchical()], [varpart_plots], [mieco_plots]
#'
#' @name varpart_hierarchical_plots
#' @examples
#'     hp <- varpart_hierarchical(
#'       iris[, 1:2], ~ Species + Petal.Length + Petal.Width,
#'       data = iris, norm = 'hellinger' )
#'     plot(hp)
#'     plot_bar(hp, percent = TRUE)
#'     plot_venn(hp, digits = 3)
#'     plot_venn(hp, layout = 'proportional')
NULL


# Draws a varpart_hierarchical() result: plot_bar() or plot_venn()
# (?varpart_hierarchical_plots).
plot_mieco_varpart_hierarchical <- function (
    x, type = c('bar', 'venn'), percent = FALSE, digits = 2L, col = NULL,
    layout = c('fixed', 'proportional'), shape = c('circle', 'ellipse'), loss = c(
      'sum_squared', 'sum_absolute', 'sum_squared_region_error',
      'sum_absolute_region_error', 'stress', 'log_sum_absolute' ), ... ) {

  type <- match.arg(type)
  adj  <- isTRUE(attr(x, 'adjusted', exact = TRUE))
  what <- if (adj) 'Adjusted R-squared' else 'R-squared'
  lc   <- if (adj) 'adjusted R-squared' else 'R-squared'
  nms  <- x$set
  k    <- length(nms)

  if (type == 'venn') {
    comm <- attr(x, 'commonalities', exact = TRUE)
    if (k > 4)
      stop_input('plot_venn() draws two to four sets; `x` has ', k, '. Use plot_bar().', arg = 'x')
    regions <- varpart_regions(k)
    key     <- function (s) paste(nms[s], collapse = ' & ')
    vals    <- comm$fraction[match(vapply(regions, key, ''), comm$sets)]
    fit <- plot_venn_fractions(
      vals, 1 - attr(x, 'explained', exact = TRUE), nms, varpart_how(x),
      sprintf('%s of each fraction (commonality), %d samples', what, as.integer(attr(x, 'n', exact = TRUE))),
      digits, col, layout, shape, loss, ... )
    return (invisible(if (is.null(fit)) x else fit))
  }

  if (!isTRUE(percent) && !isFALSE(percent))
    stop_input('`percent` must be TRUE or FALSE.', arg = 'percent')

  args  <- list(...)
  scale <- if (percent) 100 / attr(x, 'explained', exact = TRUE) else 1
  ind   <- x$individual * scale
  uni   <- x$unique * scale
  rows  <- rev(order(-ind, seq_along(ind)))    # largest at the top
  y     <- seq_len(k)
  v     <- ind[rows]
  u     <- uni[rows]
  labs  <- nms[rows]
  if ('p_value' %in% names(x))
    labs <- sprintf('%s (p = %s)', labs, vapply(x$p_value[rows], plot_p, ''))

  lo <- min(0, v, u, na.rm = TRUE)
  hi <- max(0, v, u, na.rm = TRUE)
  if (!(hi > lo)) hi <- lo + 1

  col <- if (is.null(col)) PLOT_MUTED else col[[1L]]
  plot_do(
    graphics::plot.default, c(list(0, 0), args),
    list(
      type = 'n', xlim = c(lo, hi), ylim = c(0.5, k + 0.5),
      main = sprintf('Hierarchical partitioning by %s', varpart_how(x)),
      sub  = sprintf('%s of all sets: %s', what, plot_num(attr(x, 'explained', exact = TRUE))),
      xlab = if (percent) sprintf('Individual importance (%% of the %s explained)', lc)
             else sprintf('Individual importance (%s)', lc),
      ylab = '',
      caption = sprintf(
        'Inner bars: unique fractions; %d samples%s', as.integer(attr(x, 'n', exact = TRUE)),
        if (!is.null(attr(x, 'n_perm_test'))) sprintf('; p-values from %d permutations', attr(x, 'n_perm_test')) else '' )),
    ycat = list(at = y, labels = labs, cex = 0.8, tick = FALSE) )
  graphics::rect(0, y - 0.35, v, y + 0.35, col = grDevices::adjustcolor(col, alpha.f = 0.45), border = NA)
  graphics::rect(0, y - 0.15, u, y + 0.15, col = col, border = NA)
  graphics::abline(v = 0, col = PLOT_MUTED)

  invisible(x)
}
