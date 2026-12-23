# (Validation tier. The build tier's tests/full/build/test-lefse_taxonomy.r has the rest.)

#test_that("lefse_taxonomy", {

  # lefse(taxonomy =) and the clade tree: LEfSe 1.1.2 on leaf-level tables
  # whose names are lineages (its add_missing_levels() builds the clades),
  # with its jitter and subsamples injected; taxonomy_tree() and
  # taxonomy_table() by hand; input forms, threads, the wrapper, errors.
  # Fixture: data-raw/expected/lefse_taxonomy.r and .py.

  fx  <- readRDS(file.path('..', 'expected', 'lefse_taxonomy.rds'))
  rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
  tax <- fx$taxonomy


  # -----------------------------------------------------------------------
  # LEfSe 1.1.2, with its jitter and subsamples.
  # -----------------------------------------------------------------------

  for (nm in names(fx$cases)) {
    cs  <- fx$cases[[nm]]
    st  <- cs$settings
    inp <- fx$inputs[[st$input]]

    r0 <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax,
                p_adjust = 'none', min_subgroup = st$min_c, cpus = 1L)
    sc <- r0$feature[r0$wilcoxon %in% TRUE]
    expect_true(setequal(sc, names(cs$lda)), info = nm)

    d <- lefse_details(
      inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax,
      p_adjust = 'none', min_subgroup = st$min_c, n_bootstraps = st$n_boots,
      boot_fraction = st$f, jitter = cs$jitter[, sc, drop = FALSE],
      boots = cs$boots, cpus = 2L )
    r <- d$result
    f <- r$feature

    # The same clades, every one tested.
    expect_true(setequal(f, names(cs$kw_p)), info = nm)
    expect_true(rel(attr(r, 'means')[, f], cs$means[, f]) < 1e-12, info = nm)
    ok <- !is.na(cs$kw_p[f])
    expect_identical(is.na(r$p_value), unname(!ok), info = nm)
    expect_true(rel(r$p_value[ok], cs$kw_p[f][ok]) < 1e-12, info = nm)
    expect_identical(unname(r$wilcoxon), unname(cs$wilcoxon[f]), info = nm)
    i <- match(names(cs$lda), f)
    expect_true(rel(r$lda_score[i], unname(cs$lda)) < 1e-6, info = nm)
    expect_identical(r$reject[i], unname(cs$lda) > 2, info = nm)
    expect_identical(sum(r$reject), sum(cs$lda > 2), info = nm)

    # Without injected draws, the tests agree; the scores are close.
    expect_identical(r0$p_value, r$p_value, info = nm)
    expect_identical(r0$wilcoxon, r$wilcoxon, info = nm)
  }


  # -----------------------------------------------------------------------
  # The result.
  # -----------------------------------------------------------------------

  inp <- fx$inputs$sub

  # Threads, and sparse input.
  r1 <- lefse(inp$counts, inp$class, subgroups = inp$subclass, taxonomy = tax, cpus = 1L)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    dg <- methods::as(t(inp$counts), 'CsparseMatrix')
    expect_identical(no_mieco(lefse(dg, inp$class, subgroups = inp$subclass, taxonomy = tax, margin = 2L, cpus = 2L)), no_mieco(r1))
  }

#})
