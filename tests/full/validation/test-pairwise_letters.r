# (Validation tier. The build tier's tests/full/build/test-pairwise_letters.r has the rest.)

#test_that("pairwise_letters", {

  # Patterns and the letters of multcompView and multcomp, written by
  # data-raw/expected/pairwise_letters.r.
  ref <- readRDS(file.path('..', 'expected', 'pairwise_letters.rds'))

  # Letters named by group, from any input.
  lt <- function (x, ...) {
    r <- suppressWarnings(pairwise_letters(x, ...))
    stats::setNames(r$letters, r$group)
  }

  # A display as a groups x letters logical matrix (letters are one
  # character each here: at most 52 of them).
  as_matrix <- function (L) {
    s <- strsplit(L, '', fixed = TRUE)
    u <- sort(unique(unlist(s)))
    m <- vapply(u, function (l) vapply(s, function (x) l %in% x, NA), logical(length(L)))
    if (!is.matrix(m)) m <- matrix(m, nrow = length(L))
    rownames(m) <- names(L)
    m
  }
  # Its letters as sets of groups, in a canonical order: to compare
  # displays that name the same letters differently.
  as_sets <- function (L) {
    m <- as_matrix(L)
    sort(unname(apply(m, 2L, function (v) paste(sort(names(L)[v]), collapse = ','))))
  }

  # The pattern of a named "a-b" vector as a symmetric logical matrix.
  pattern <- function (d) {
    sp  <- strsplit(names(d), '-', fixed = TRUE)
    g1  <- vapply(sp, `[[`, '', 1L)
    g2  <- vapply(sp, `[[`, '', 2L)
    grp <- unique(c(g1, g2))
    D   <- matrix(FALSE, length(grp), length(grp), dimnames = list(grp, grp))
    D[cbind(g1, g2)] <- d
    D[cbind(g2, g1)] <- d
    D
  }

  # Valid: two groups share a letter iff they don't differ; every group has
  # a letter.
  valid <- function (L, D) {
    m <- as_matrix(L[rownames(D)])
    share <- m %*% t(m) > 0
    diag(share) <- FALSE
    all(rowSums(m) > 0) && identical(unname(share), unname(!D & row(D) != col(D)))
  }

  # Every letter of every group is needed: without it, some group that
  # shares it shares no other letter, or the group has no letter left.
  irredundant <- function (L, D) {
    m <- as_matrix(L[rownames(D)])
    for (g in seq_len(nrow(m))) for (l in which(m[g, ])) {
      others <- setdiff(which(m[, l]), g)
      rest   <- m[, -l, drop = FALSE]
      needed <- (!length(others) && !any(rest[g, ])) ||
                any(rest[others, , drop = FALSE] %*% rest[g, ] == 0)
      if (!needed) return (FALSE)
    }
    TRUE
  }

  # The maximal sets of groups no two of which differ, by brute force.
  maximal_cliques <- function (D) {
    k <- nrow(D)
    subsets <- lapply(seq_len(2^k - 1), function (s) as.logical(bitwAnd(s, 2^(seq_len(k) - 1L))))
    cl <- Filter(function (v) !any(D[v, v]), subsets)
    max <- Filter(function (v) !any(vapply(cl, function (w) all(w[v]) && sum(w) > sum(v), NA)), cl)
    sort(vapply(max, function (v) paste(sort(rownames(D)[v]), collapse = ','), ''))
  }

  # A random pattern of k groups.
  random_pattern <- function (k, dens) {
    D <- matrix(FALSE, k, k, dimnames = list(paste0('g', seq_len(k)), paste0('g', seq_len(k))))
    D[upper.tri(D)] <- stats::runif(k * (k - 1) / 2) < dens
    D | t(D)
  }



  # multcompView: the same letters without the sweep. ====

  # The documented algorithm without the sweep is deterministic up to the
  # order of the letters: the same letters on every case, and the same
  # names for 1320 of the 1360 (the other 40, of 6 to 12 groups, name the
  # same sets of groups in another order).
  same_sets <- same_strings <- 0L
  for (cs in ref$mcv) {
    m <- lt(cs$differs, sweep = FALSE)
    expect_identical(names(m), names(cs$letters))
    if (identical(as_sets(m), as_sets(cs$letters))) same_sets <- same_sets + 1L
    if (identical(m, cs$letters)) same_strings <- same_strings + 1L
  }
  expect_identical(same_sets, length(ref$mcv))
  expect_true(same_strings >= 1320L)

  # With the sweep: where multcompView's letters have nothing to sweep, the
  # same letters; elsewhere valid and irredundant (multcompView's are valid
  # but not always irredundant).
  swept <- 0L
  for (cs in ref$mcv) {
    D <- pattern(cs$differs)
    m <- lt(cs$differs)
    expect_true(valid(m, D))
    expect_true(valid(cs$letters, D))
    expect_true(irredundant(m, D))
    if (irredundant(cs$letters, D)) expect_identical(as_sets(m), as_sets(cs$letters))
    else swept <- swept + 1L
  }
  expect_true(swept > 100L)   # 150: the sweep is tested on these



  # multcomp: Tukey tests of simulated one-way ANOVAs. ====

  # multcomp's letters are irredundant too, named in its own order:
  # compared as sets of groups, mieco's letters (the levels' order) match
  # multcomp's in 71 of the 72 cases, and are named the same in 63; the
  # other is a different, equally valid, irredundant display (the sweep
  # took other letters).
  same_sets <- same_strings <- 0L
  for (cs in ref$mc) {
    D <- pattern(cs$differs)
    m <- lt(cs$differs, order_by = cs$levels)[cs$levels]
    expect_true(valid(m, D))
    expect_true(valid(cs$letters, D))
    expect_true(irredundant(m, D))
    if (identical(as_sets(m), as_sets(cs$letters))) same_sets <- same_sets + 1L
    if (identical(m, cs$letters[cs$levels])) same_strings <- same_strings + 1L
  }
  expect_true(same_sets >= 71L)
  expect_true(same_strings >= 63L)



  # Validity, exhaustively. ====

  # Every pattern of 2 to 5 groups.
  for (k in 2:5) {
    np <- k * (k - 1) / 2
    for (code in 0:(2^np - 1)) {
      D <- matrix(FALSE, k, k, dimnames = list(LETTERS[1:k], LETTERS[1:k]))
      D[upper.tri(D)] <- as.logical(bitwAnd(code, 2^(seq_len(np) - 1L)))
      D <- D | t(D)
      a <- lt(D)
      b <- lt(D, sweep = FALSE)
      expect_true(valid(a, D) && irredundant(a, D), info = paste(k, code))
      expect_true(valid(b, D), info = paste(k, code))
      expect_identical(unname(as_sets(b)), maximal_cliques(D), info = paste(k, code))
    }
  }

  # Random patterns of up to 10 groups, at every density (most are not
  # transitive).
  set.seed(1)
  for (i in 1:600) {
    k <- sample(2:10, 1)
    D <- random_pattern(k, stats::runif(1))
    a <- lt(D)
    b <- lt(D, sweep = FALSE)
    expect_true(valid(a, D) && irredundant(a, D), info = i)
    expect_true(valid(b, D), info = i)
    if (k <= 8) expect_identical(unname(as_sets(b)), maximal_cliques(D), info = i)
    # The letters are named in the groups' order: the first group has "a".
    expect_true(startsWith(a[[1]], 'a') && startsWith(b[[1]], 'a'), info = i)
  }

  # More than 52 letters continue as .a, .b, ... (multcompView's scheme).
  D <- random_pattern(60, 1)
  L <- lt(D)
  expect_identical(unname(L[c(1, 26, 27, 52, 53, 60)]), c('a', 'z', 'A', 'Z', '.a', '.h'))
  expect_identical(length(unique(L)), 60L)

#})
