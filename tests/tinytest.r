if (requireNamespace("tinytest", quietly = TRUE)) {

  local({
    # Attach the namespace
    env_name <- "all_mieco"
    attach(loadNamespace("mieco"), name = env_name)

    # Guarantee detachment when this local block finishes or fails
    on.exit(detach(env_name, character.only = TRUE))

    # Two test suites.
    #  - cran/: the CRAN suite. It ships in the package and runs everywhere.
    #    Every exported function runs on a small input and returns a result
    #    of the right class and shape. It compares nothing with stored
    #    results or with references computed by R, whose BLAS/LAPACK and
    #    math library differ between CRAN's machines.
    #  - full/: the full suite, with the stored reference results in
    #    full/expected/. .Rbuildignore keeps it out of the package tarball,
    #    so CRAN never has it. It runs wherever it exists: from a source
    #    checkout, and on GitHub CI, whose workflows delete that
    #    .Rbuildignore line before building.
    test_dir <- if (dir.exists("cran")) "." else "tests"
    cran_dir <- file.path(test_dir, "cran")
    full_dir <- file.path(test_dir, "full")

    # The CRAN suite runs with at most 2 threads, as on CRAN, even off
    # CRAN's machines or without --as-cran (n_cpus() follows this variable).
    old_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA)
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
    results <- tinytest::run_test_dir(cran_dir, at_home = FALSE)
    if (is.na(old_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
    else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_limit)

    print(results)
    passed <- as.logical(results)

    if (dir.exists(full_dir)) {
      source(file = file.path(full_dir, 'helper.r'))
      # MIECO_TEST_SHARD = "i/n" runs every n-th test file of the full
      # suite, starting at the i-th in sorted order, so that n jobs
      # together run each file once. R-hub's valgrind builder is split this
      # way (.github/workflows/rhub.yaml): the whole suite takes about ten
      # hours under valgrind, and a GitHub job is stopped after six.
      pattern <- "^test.*\\.[rR]$"
      shard   <- Sys.getenv("MIECO_TEST_SHARD", "")
      if (nzchar(shard)) {
        if (!grepl("^[1-9][0-9]*/[1-9][0-9]*$", shard))
          stop("MIECO_TEST_SHARD must be like \"2/5\", not \"", shard, "\".")
        shard <- as.integer(strsplit(shard, "/", fixed = TRUE)[[1]])
        if (shard[1] > shard[2])
          stop("MIECO_TEST_SHARD: part ", shard[1], " of ", shard[2], ".")
        files <- sort(list.files(full_dir, pattern = pattern), method = "radix")
        files <- files[(seq_along(files) - 1L) %% shard[2] == shard[1] - 1L]
        cat("MIECO_TEST_SHARD ", shard[1], "/", shard[2], ": ",
            length(files), " test files\n", sep = "")
        if (!length(files)) stop("MIECO_TEST_SHARD: no test files to run.")
        pattern <- paste0(
          "^(", paste(gsub(".", "\\.", files, fixed = TRUE), collapse = "|"), ")$")
      }
      results <- tinytest::run_test_dir(full_dir, pattern = pattern, at_home = TRUE)
      print(results)
      passed <- c(passed, as.logical(results))
    }

    if (!all(passed)) {
      stop("One or more tinytest tests failed.")
    }
  })

}
