# (Validation tier. The build tier's tests/full/build/test-lefse.r has the rest.)

#test_that("lefse", {

  # lefse(): LEfSe 1.1.2's tests and scores (with its own jitter and
  # subsamples injected), R's kruskal.test() and coin's wilcox_test(),
  # lefser 1.12.1; threads, input types, the wrapper, edge cases, errors,
  # printing and the plot. Fixture: data-raw/expected/lefse.r and .py.

  fx  <- readRDS(file.path('..', 'expected', 'lefse.rds'))
  rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))

  run <- function (nm, details = TRUE, ...) {
    cs  <- fx$cases[[nm]]
    st  <- cs$settings
    inp <- fx$inputs[[st$input]]
    args <- list(
      inp$counts, inp$class, subgroups = inp$subclass, p_adjust = 'none',
      wilcoxon = st$wilc == 1, one_against_one = st$multiclass == 1,
      same_subgroups = st$same_subcl == 1, min_subgroup = st$min_c,
      n_bootstraps = st$n_boots, boot_fraction = st$f, ... )
    if (details) do.call(lefse_details, c(args, list(jitter = cs$jitter, boots = cs$boots)))
    else do.call(lefse, args)
  }


  # -----------------------------------------------------------------------
  # LEfSe 1.1.2, with its jitter and subsamples.
  # -----------------------------------------------------------------------

  for (nm in names(fx$cases)) {
    cs  <- fx$cases[[nm]]
    inp <- fx$inputs[[cs$settings$input]]
    d   <- run(nm, cpus = 2L)
    r   <- d$result

    # The table scaled to 1e6, exactly as numerical_values().
    norm <- .Call(C_lefse_columns, inp$counts, 1L, 1e6, seq_len(ncol(inp$counts)) - 1L, 1L)
    expect_identical(unname(norm), unname(cs$norm), info = nm)

    # Class means, Kruskal-Wallis (LEfSe's, and R's on LEfSe's table).
    expect_true(rel(t(attr(r, 'means')), t(cs$means)) < 1e-12, info = nm)
    ok <- unname(!is.na(cs$kw_p))
    expect_identical(is.nan(r$p_value), !ok, info = nm)
    expect_true(rel(r$p_value[ok], cs$kw_p[ok]) < 1e-12, info = nm)
    expect_true(rel(r$p_value[ok], cs$kruskal[ok]) < 1e-12, info = nm)
    expect_identical(r$p_value, r$p_adjusted, info = nm)

    # Wilcoxon decisions, the features scored, and their scores.
    expect_identical(unname(r$wilcoxon), unname(cs$wilcoxon), info = nm)
    expect_identical(r$feature[d$features], names(cs$lda), info = nm)
    expect_true(rel(r$lda_score[d$features], cs$lda) < if (nm == 'wide') 1e-6 else 1e-10, info = nm)
    expect_identical(r$reject, r$feature %in% names(cs$lda)[cs$lda > 2], info = nm)
    expect_identical(is.nan(r$lda_score), !r$feature %in% names(cs$lda), info = nm)

    # enriched and log_max_mean, as LEfSe's output.
    m <- cs$means
    expect_identical(r$enriched, rownames(m)[max.col(t(m), 'first')], info = nm)
    expect_equal(r$log_max_mean, unname(log10(pmax(apply(m, 2, max), 1))), tolerance = 1e-12, info = nm)

    # With mieco's own draws: the same decisions, close scores.
    r2 <- run(nm, details = FALSE, cpus = 2L)
    expect_identical(r2[, 1:7], r[, 1:7], info = nm)
    expect_identical(r2$reject, r$reject, info = nm)
    expect_true(max(abs(r2$lda_score - r$lda_score) / r$lda_score, na.rm = TRUE) < if (cs$settings$n_boots == 1) 0.2 else 0.1, info = nm)
  }


  # -----------------------------------------------------------------------
  # Threads, input types, margin, the wrapper.
  # -----------------------------------------------------------------------

  x   <- fx$inputs$sub$counts
  grp <- fx$inputs$sub$class
  sg  <- fx$inputs$sub$subclass
  r1  <- lefse(x, grp, subgroups = sg, cpus = 1L)
  expect_identical(lefse(Matrix::Matrix(x, sparse = TRUE), grp, subgroups = sg, cpus = 2L), r1)

#})
