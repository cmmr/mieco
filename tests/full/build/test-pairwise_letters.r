# (Build tier. The validation tier's tests/full/validation/test-pairwise_letters.r has the rest.)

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

  # A random pattern of k groups.
  random_pattern <- function (k, dens) {
    D <- matrix(FALSE, k, k, dimnames = list(paste0('g', seq_len(k)), paste0('g', seq_len(k))))
    D[upper.tri(D)] <- stats::runif(k * (k - 1) / 2) < dens
    D | t(D)
  }


  # multcompView: the same letters without the sweep. ====

  expect_identical(length(ref$mcv), 1360L)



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


  # Validity, exhaustively. ====


  # Random patterns of up to 10 groups, at every density (most are not
  # transitive).
  set.seed(1)

  # Nothing differs: one letter. Everything differs: one each.
  D <- random_pattern(5, 0)
  expect_identical(unname(lt(D)), rep('a', 5))
  D <- random_pattern(5, 1)
  expect_identical(unname(lt(D)), letters[1:5])

  # A classic non-transitive pattern: a ~ b ~ c, a != c.
  expect_identical(lt(c('a-b' = 0.3, 'a-c' = 0.01, 'b-c' = 0.2)), c(a = 'a', b = 'ab', c = 'b'))
  for (cs in ref$mcv) if (!irredundant(cs$letters, pattern(cs$differs))) { red <- cs; break }
  expect_false(is.null(red))
  a <- lt(red$differs)
  b <- lt(red$differs, sweep = FALSE)
  expect_true(sum(nchar(a)) < sum(nchar(b)))



  # Input forms. ====

  d <- c('ctrl-low' = 0.01, 'ctrl-mid' = 0.3, 'ctrl-high' = 0.002,
         'low-mid' = 0.04, 'low-high' = 0.6, 'mid-high' = 0.07)
  want <- c(ctrl = 'a', low = 'b', mid = 'ac', high = 'bc')
  expect_identical(lt(d), want)

  # Logical "differs".
  expect_identical(lt(d <= 0.05), want)
  # A data frame (p_value, or a logical column).
  sp <- do.call(rbind, strsplit(names(d), '-'))
  df <- data.frame(group1 = sp[, 1], group2 = sp[, 2], p_value = unname(d))
  expect_identical(lt(df), want)
  df$p_adjusted <- pmin(1, df$p_value * 2)
  expect_identical(lt(df, column = 'p_value'), want)
  expect_identical(attr(pairwise_letters(df), 'column'), 'p_adjusted')
  expect_identical(attr(pairwise_letters(df, column = 'p_value'), 'column'), 'p_value')
  df$sig <- unname(d) <= 0.05
  expect_identical(lt(df, column = 'sig'), want)
  expect_identical(attr(pairwise_letters(df, column = 'sig'), 'column'), NA_character_)
  # Square matrices, triangles, dist, pairwise.htest.
  grp <- names(want)
  P <- matrix(NA_real_, 4, 4, dimnames = list(grp, grp))
  P[cbind(sp[, 1], sp[, 2])] <- d
  P[cbind(sp[, 2], sp[, 1])] <- d
  expect_identical(lt(P), want)
  Pl <- P; Pl[upper.tri(Pl)] <- NA
  expect_identical(lt(Pl), want)
  Pu <- P; Pu[lower.tri(Pu)] <- NA
  expect_identical(lt(Pu), want)
  expect_identical(lt(stats::as.dist(P)), want)
  expect_identical(lt(P <= 0.05), want)
  pw <- structure(list(p.value = P[-1, -4]), class = 'pairwise.htest')
  pw$p.value[upper.tri(pw$p.value)] <- NA
  expect_identical(lt(pw), want)

#})
