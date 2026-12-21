# (Validation tier. The build tier's tests/full/build/test-diffusion_map.r has the rest.)

#test_that("diffusion_map", {

  # Threads for direct .Call()s: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  # Largest absolute difference between two coordinate matrices, relative to
  # the largest coordinate, after matching each axis's sign.
  coord_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # The coordinates alone.
  vals <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }

  # A kernel given as 1-based triplets (both triangles), by rows.
  csr <- function (i, j, x, n) {
    o <- order(i, j)
    list(p = c(0L, cumsum(tabulate(i, n))), j = j[o] - 1L, x = x[o])
  }

  eigen_stage <- function (g, alpha, k, cpus = 1L)
    .Call(C_diffmap_eigen, g$p, g$j, g$x, as.double(alpha), as.integer(k), as.integer(cpus))



  # pydiffmap and scanpy reference results (see data-raw/expected/diffusion_map.py). ====

  if (at_home()) {

    expected <- readRDS('../expected/diffusion_map.rds')

    for (fx in expected$cases) {

      name <- fx$case
      inp  <- expected$dm[[fx$data]]
      dm   <- if (is.matrix(inp)) dist(inp) else inp
      n    <- attr(dm, 'Size')
      k    <- fx$n_axes

      args <- list(
        dm, n_axes = k, n_neighbors = fx$n_neighbors, kernel = fx$kernel,
        alpha = fx$alpha, t = 0, cpus = 1 )
      if (fx$kernel == 'gaussian')
        args$epsilon <- if (is.na(fx$epsilon)) 'bgh' else fx$epsilon

      split <- name == 'clusters_eps'
      ord   <- if (split) suppressWarnings(do.call(diffusion_map, args))
               else       do.call(diffusion_map, args)

      expect_identical(ncol(ord), k, info = name)

      # The two clusters: eigenvalue 1 is double, and the reference's basis
      # of its eigenvectors arbitrary; compare the components after it.
      cols <- if (split) 2:k else 1:k

      if (fx$kernel == 'umap') {

        # umap-learn computes the fuzzy graph in single precision;
        # mieco's (uwot's) is in double precision.
        expect_true(max(abs(attr(ord, 'eig') - fx$eig)) < 1e-7, info = name)
        expect_true(coord_diff(vals(ord), fx$psi) < 1e-6, info = name)

      } else {

        expect_true(max(abs(attr(ord, 'eig') / fx$eig - 1)) < 1e-12, info = name)
        # swiss_eps's eigenvalues are within 1e-5 of 1, so nearly coincide,
        # and its eigenvectors magnify the kernel's last-bit differences
        # between math libraries: 2.7e-10 with glibc 2.28 (R 3.6.3 in
        # Docker), the other cases 1e-12 or less.
        tol <- if (name == 'swiss_eps') 1e-9 else 2e-10
        expect_true(coord_diff(vals(ord)[, cols], fx$psi[, cols]) < tol, info = name)
      }

      if (fx$kernel == 'gaussian') {

        # pydiffmap chose the same neighbours, and the same epsilon.
        expect_true(fx$knn_same, info = name)
        expect_identical(attr(ord, 'epsilon'), fx$eps_used, info = name)

        # The kernel's row sums.
        g <- .Call(C_diffmap_kernel, as.vector(dm), n, fx$n_neighbors, 1L, fx$eps_used, 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-13, info = name)

        # pydiffmap's own outputs: eigenvalues of L = (P - I) / eps, and
        # unit eigenvectors scaled by sqrt(-1 / evals). Compared as
        # 1 + eps * evals, since lambda - 1 loses most of its digits
        # when lambda is within 1e-5 of 1 (as for swiss_eps).
        if (!split) {
          eps <- fx$eps_used
          expect_true(max(abs(1 + eps * fx$pydiffmap_evals - attr(ord, 'eig'))) < 1e-13, info = name)
          unit <- sweep(vals(ord), 2, sqrt(colSums(vals(ord)^2)), '/')
          expect_true(coord_diff(sweep(unit, 2, sqrt(-1 / fx$pydiffmap_evals), '*'), fx$pydiffmap_dmap) < 2e-10, info = name)
        }

      } else if (fx$kernel == 'adaptive') {

        g <- .Call(C_diffmap_kernel, as.vector(dm), n, fx$n_neighbors, 2L, NA_real_, 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-13, info = name)

      } else {

        g <- .Call(C_umap_graph, as.vector(dm), n, fx$n_neighbors + 1L, c(1, 1, 1), 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-5, info = name)
      }

      # The eigen stage, on scanpy's own kernel.
      if (!is.null(fx$kernel_x)) {
        res <- eigen_stage(csr(fx$kernel_i, fx$kernel_j, fx$kernel_x, n), fx$alpha, k)
        expect_true(max(abs(res$values / fx$eig - 1)) < 1e-12, info = name)
        expect_true(coord_diff(res$vectors, fx$psi) < 2e-10, info = name)
      }

      # scanpy.tl.diffmap()'s own (single precision) components: phi,
      # trivial first, so psi = phi / sqrt(pi), and pi = phi_0^2.
      if (!is.null(fx$scanpy_dc)) {
        expect_true(max(abs(attr(ord, 'eig') - fx$scanpy_evals[-1])) < 1e-5, info = name)
        phi <- fx$scanpy_dc
        pi  <- phi[, 1]^2 / sum(phi[, 1]^2)
        psi <- phi[, -1, drop = FALSE] / sqrt(pi)
        psi <- sweep(psi, 2, sqrt(colSums(pi * psi^2)), '/')
        expect_true(coord_diff(vals(ord), psi) < 1e-4, info = name)
      }
    }
  }



  # Shared ordination result format. ====

  set.seed(1)
  pos <- sort(runif(80, 0, 10))
  m   <- outer(pos, seq(-1, 11, length.out = 30), function (p, o) 50 * exp(-(p - o)^2 / 4))
  m   <- matrix(rpois(length(m), m), nrow(m), dimnames = list(paste0('S', 1:80), NULL))

  # Plots, with the title.
  grDevices::pdf(NULL)
  grDevices::dev.off()



  # Identical results for any number of threads. ====

  set.seed(2)
  big <- dist(cbind(runif(700), runif(700), runif(700)))
  for (kern in c('gaussian', 'adaptive', 'umap')) {
    r1 <- diffusion_map(big, n_axes = 4, kernel = kern, cpus = 1)
    for (cpus in 2:max_cpus)
      expect_identical(diffusion_map(big, n_axes = 4, kernel = kern, cpus = cpus), r1, info = kern)
  }

#})
