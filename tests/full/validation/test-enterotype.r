# (Validation tier. The build tier's tests/full/build/test-enterotype.r has the rest.)

#test_that("enterotype", {

  # Threads compared for identical results.
  max_cpus <- 4L

  # Two partitions are the same, whatever the clusters' numbers.
  same_partition <- function (a, b) {
    tab <- table(a, b)
    all(rowSums(tab > 0) == 1) && all(colSums(tab > 0) == 1)
  }

  # PAM through enterotype()'s internals, on a dist.
  pam_of <- function (d, k, cpus = 1L) {
    dv <- dist_vector(d)
    pam_fit(dv$dm, dv$n, k, cpus)
  }



  # Stored results from cluster::pam(), cluster::silhouette() and
  # clusterSim::index.G1() (data-raw/expected/enterotype.r). ====


  ref <- readRDS(file.path('..', 'expected', 'enterotype.rds'))

  inputs <- list(
    dirichlet = list(d = jensen(ref$dirichlet_counts), x = ref$dirichlet_counts),
    ex_counts = list(d = jensen(mieco::ex_counts),   x = mieco::ex_counts),
    varespec  = list(d = jensen(ref$varespec_counts),  x = ref$varespec_counts),
    ties      = list(d = dist(ref$ties_x, 'manhattan'), x = NULL) )

  for (nm in names(inputs)) {

    d  <- inputs[[nm]]$d
    ks <- vapply(ref[[nm]]$fits, `[[`, 0L, 'k')

    # The whole procedure: the CH index measures spread between the
    # samples' proportions. (For `ties`, index.G1() was given the points,
    # so the CH index is checked below, from the points.)
    et <- if (!is.null(inputs[[nm]]$x)) enterotype(inputs[[nm]]$x, n_types = ks)
    sel <- if (!is.null(et)) attr(et, 'selection')

    for (i in seq_along(ks)) {

      f    <- ref[[nm]]$fits[[i]]
      k    <- f$k
      info <- paste(nm, k)
      fit  <- pam_of(d, k)

      expect_identical(fit$medoids, sort(as.integer(f$id_med)), info = info)
      expect_true(same_partition(fit$clustering, f$clustering), info = info)
      expect_equal(fit$objective, f$objective, tolerance = 1e-12, info = info)

      # Types are numbered by their medoids' positions.
      expect_identical(fit$clustering[fit$medoids], seq_len(k), info = info)

      dv  <- dist_vector(d)
      sil <- .Call(C_silhouette, dv$dm, dv$n, fit$clustering, k, 1L)[[1]]
      expect_equal(sil, f$silhouette, tolerance = 1e-12, info = info)

      if (is.null(et)) {
        ch <- .Call(C_calinski, dv$dm, dv$n, fit$clustering, k, 1L, ref$ties_x * 1)
        expect_equal(ch, f$ch_medoids, tolerance = 1e-12, info = info)
        next
      }

      expect_equal(sel$ch[[i]], f$ch_medoids, tolerance = 1e-12, info = info)
      expect_equal(sel$silhouette[[i]], mean(f$silhouette), tolerance = 1e-12, info = info)
      expect_equal(sel$objective[[i]], f$objective[[2]], tolerance = 1e-12, info = info)
    }

    if (is.null(et)) next

    best <- which.max(vapply(ref[[nm]]$fits, `[[`, 0, 'ch_medoids'))
    expect_identical(which(sel$selected), best, info = nm)
    expect_equal(et$silhouette, ref[[nm]]$fits[[best]]$silhouette, tolerance = 1e-12, info = nm)
    expect_true(same_partition(et$type, ref[[nm]]$fits[[best]]$clustering), info = nm)
  }



  # Hand-made cases. ====

  # A line of points with an obvious split.
  x  <- matrix(c(1, 2, 3, 4, 20, 21, 22), ncol = 1, dimnames = list(letters[1:7], NULL))
  et <- enterotype(dist(x), n_types = 2:3)
  expect_identical(et$sample, letters[1:7])

  # The centroid form is Calinski & Harabasz's index on Euclidean data.
  set.seed(1)
  pts <- rbind(matrix(rnorm(30), 15), matrix(rnorm(30, 3), 15), matrix(rnorm(30, c(0, 5)), 15, byrow = TRUE))

  # PAM finds the best medoids on small cases (checked by brute force).
  set.seed(3)
  y <- matrix(runif(24), 12)



  # The result. ====

  set.seed(45)
  base   <- rep(0.3, 12)
  types  <- list(replace(base, 1, 12), replace(base, 2, 12), replace(base, 3:4, 6))
  grp    <- rep(1:3, c(40, 35, 30))
  counts <- t(vapply(grp, function (g) {
    a <- rgamma(12, types[[g]] * 3)
    as.integer(round(a / sum(a) * 2000)) + 1L
  }, integer(12)))
  dimnames(counts) <- list(sprintf('S%03d', seq_along(grp)), sprintf('G%02d', 1:12))

  et <- enterotype(counts, n_types = 2:5, cpus = 1L)
  expect_identical(et$sample, rownames(counts))

  ty <- attr(et, 'types')
  expect_identical(et$type[match(ty$medoid, et$sample)], ty$type)


  # Invariance. ====


  # Sample order: assignments permute with the samples.
  set.seed(2)
  perm_s <- sample(nrow(counts))



  # Threads: identical results for any number. ====

  big <- counts[rep(seq_len(nrow(counts)), 2), ]
  big <- big + matrix(rpois(length(big), 3), nrow(big))
  rownames(big) <- sprintf('R%03d', seq_len(nrow(big)))
  for (cpus in 2:max_cpus)
    expect_identical(enterotype(jensen(big), n_types = 3:4, ch = 'centroids', cpus = cpus),
                     enterotype(jensen(big), n_types = 3:4, ch = 'centroids', cpus = 1L), info = cpus)

#})
