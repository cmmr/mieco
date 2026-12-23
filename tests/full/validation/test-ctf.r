# (Validation tier. The build tier's tests/full/build/test-ctf.r has the rest.)

#test_that("ctf against gemelli 0.0.13", {

  # From data-raw/expected/ctf.py. In `repeats` and `cut`, gemelli was given
  # what ctf() makes of the table: repeated samples averaged, and samples
  # below min_sample_count removed.
  expected <- readRDS('../expected/ctf.rds')

  # numpy's RandomState(42).random_sample(), the source of the starts.
  expect_identical(.Call(C_rf_rng_test, 0L, 42, 0, 1000L), expected$mt)

  signs <- function (x, ref) sweep(x, 2, sign(colSums(x * ref)), '*')
  near  <- function (x, ref, info) expect_equal(
    unname(x), unname(ref), tolerance = 1e-10, check.attributes = FALSE, info = info )
  by_id <- function (m) m[order(rownames(m)), , drop = FALSE]

  for (case in setdiff(names(expected), 'mt')) {

    f   <- expected[[case]]
    ord <- suppressWarnings(do.call(ctf, c(list(f$counts, f$subject, f$state, cpus = 2), f$args)))
    fa  <- attr(ord, 'factors')
    R   <- length(fa$lambda)
    rv  <- R:1                      # gemelli's columns: increasing eigenvalue
    so  <- f$subject_order
    fo  <- f$feature_order
    to  <- as.character(f$state_order)

    # The power method, from the same tensor.
    tab <- .Call(
      C_rpca_joint_table, f$counts, 1L, NULL, NULL, f$args$min_sample_count,
      f$args$min_feature_count, f$args$min_feature_frequency, 2L, 1L )
    te  <- suppressWarnings(ctf_tensor(
      tab, f$subject[tab$samples], f$state[tab$samples],
      rownames(f$counts)[tab$samples], colnames(f$counts)[tab$features] ))
    expect_identical(te$subjects[order(te$ipos)], so, info = case)
    expect_identical(te$features[order(te$jpos)], fo, info = case)
    expect_identical(te$states[order(te$kpos)],   to, info = case)
    res <- .Call(
      C_ctf, te$ei, te$ej, te$ek, te$ev, c(te$I, te$J, te$K), R,
      as.integer(f$args$max_iters), as.integer(f$args$max_power_iters),
      as.integer(f$args$n_starts), 1e-7, TRUE, 1L )
    near(res$lambda0, f$rtpm_lambda, case)
    near(res$A0, f$rtpm_A, case)
    near(res$B0, f$rtpm_B, case)
    near(res$C0, f$rtpm_C, case)

    # The factorization.
    near(fa$lambda, f$lambda, case)
    near(fa$subjects[so, rv], f$A, case)
    near(fa$features[fo, rv], f$B, case)
    near(fa$states[to, rv],   f$C, case)
    near(attr(ord, 'cost')[[attr(ord, 'n_iters')]], f$error, case)

    # Trajectories and distances. gemelli has the first of repeated samples,
    # and a third column of zeros at rank 2.
    tr <- attr(ord, 'trajectories')
    pc <- paste0('PC', seq_len(R))
    gt <- f$gem$traj
    near(as.matrix(tr[match(rownames(gt), tr$sample), pc]), gt[, seq_len(R)], case)
    ft <- attr(ord, 'feature_trajectories')
    at <- match(paste(f$gem$ftraj_features, f$gem$ftraj_states), paste(ft$feature, ft$state))
    near(as.matrix(ft[at, pc]), f$gem$ftraj[, seq_len(R)], case)
    ids <- rownames(f$gem$dist)
    near(as.matrix(attr(ord, 'dm'))[ids, ids], f$gem$dist, case)

    # State loadings: gemelli's labels run the other way.
    gs <- f$gem$state_loadings
    near(attr(ord, 'state_loadings')[rownames(gs), rv], gs[, seq_len(R)], case)

    # The subject biplot, with the corrections applied to gemelli's factors.
    s <- sqrt(attr(ord, 'eig') * (nrow(ord) - 1))
    near(s, f$fix_s, case)
    near(attr(ord, 'prop'), f$fix_s^2 / sum(f$fix_s^2), case)
    near(signs(sweep(unclass(ord)[so, , drop = FALSE], 2, s, '/'), f$fix_u), f$fix_u, case)
    near(signs(attr(ord, 'loadings')[fo, , drop = FALSE], f$fix_v), f$fix_v, case)

    # And gemelli's own biplot, from ctf()'s factors with gemelli's mistakes:
    # rows sorted by the first column but not their labels, eigenvalues
    # paired with the components in reverse, s / sum(s). So these are the
    # only differences.
    center <- function (x) sweep(x, 2, colMeans(x))
    A  <- fa$subjects[so, rv]; A <- center(A[order(A[, 1]), ])
    B  <- fa$features[fo, rv]; B <- center(B[order(B[, 1]), ])
    sv <- svd(A %*% (fa$lambda * t(B)), R, R)
    near(sv$d[1:R], f$gem$eigvals[1:R], case)
    near(sv$d[1:R] / sum(sv$d), f$gem$prop[1:R], case)
    near(signs(sv$u, f$gem$samples[, 1:R]),  f$gem$samples[, 1:R],  case)
    near(signs(sv$v, f$gem$features[, 1:R]), f$gem$features[, 1:R], case)
    expect_identical(rownames(f$gem$samples), so, info = case)
  }



  # ====================================================================
  # Threads, on a larger table.
  # ====================================================================

  set.seed(3)
  n   <- 150 * 4
  big <- matrix(rpois(n * 400, 20) * rbinom(n * 400, 1, 0.4), n, 400)
  sub <- rep(seq_len(150), each = 4)
  st  <- rep(1:4, 150)
  b1  <- ctf(big, sub, st, n_axes = 4, cpus = 1)
  expect_identical(ctf(big, sub, st, n_axes = 4, cpus = 2), b1)
  expect_identical(ctf(big, sub, st, n_axes = 4, cpus = 4), b1)
  expect_identical(rownames(b1), as.character(1:150))    # numbers in number order

#})
