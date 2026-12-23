if (requireNamespace("tinytest", quietly = TRUE)) {

  local({
    # Attach the namespace
    env_name <- "all_mieco"
    attach(loadNamespace("mieco"), name = env_name)

    # Without the namespace's own record, by which R would take the copy
    # attached for a namespace: its byte compiler then stops at every
    # function of a test ("namespace found within global environments"),
    # each time one is called, with full garbage collections, whose time
    # grows with what the tests so far have left in memory.
    rm(list = ".__NAMESPACE__.", envir = as.environment(env_name))

    # Guarantee detachment when this local block finishes or fails
    on.exit(detach(env_name, character.only = TRUE))

    # Print every failure in full, not tinytest's first 7 (3 in full): R CMD
    # check shows only the end of the output, and CI logs are all there is
    # of a platform we can't run.
    op <- options(tt.pr.limit = 200L, tt.pr.nlong = 200L)
    on.exit(options(op), add = TRUE)

    # Three tiers (plans/testing.md):
    #  - cran/: the CRAN suite. It ships in the package and runs everywhere.
    #    Every exported function runs on a small input and returns a result
    #    of the right class and shape. It compares nothing with stored
    #    results or with references computed by R, whose BLAS/LAPACK and
    #    math library differ between CRAN's machines.
    #  - full/build/: runs on every push and pull request, on every
    #    platform: regression checks against small stored values, argument
    #    checks and their messages, the result contract, the schema, one
    #    threads-agree check per threaded method. With cran/, it covers all
    #    of R/ and src/. A few minutes in all.
    #  - full/validation/: the evidence that each method is right: parity
    #    with the reference implementations across datasets and options,
    #    option sweeps, large inputs, thread-count identity matrices. Runs
    #    only when MIECO_TESTS is "validation": on demand, weekly, before a
    #    release, and under R-hub's sanitizers and valgrind.
    # full/ also holds what both of its tiers share: helper.r (sourced
    # here), the fixtures in expected/ (a test reads them as
    # '../expected/<name>.rds') and the probe tables (schema_*.r).
    # .Rbuildignore keeps full/ out of the package tarball, so CRAN never
    # has it. It runs wherever it exists: from a source checkout, and on
    # GitHub CI, whose workflows delete that .Rbuildignore line before
    # building.
    #
    # MIECO_TESTS: "cran" runs cran/ alone; unset or "build", cran/ and
    # full/build/; "validation", all three.
    test_dir <- if (dir.exists("cran")) "." else "tests"
    cran_dir <- file.path(test_dir, "cran")
    full_dir <- file.path(test_dir, "full")

    tiers <- tolower(Sys.getenv("MIECO_TESTS", "build"))
    if (!nzchar(tiers)) tiers <- "build"
    if (!tiers %in% c("cran", "build", "validation"))
      stop("MIECO_TESTS must be \"cran\", \"build\" or \"validation\", not \"", tiers, "\".")

    # The CRAN suite runs with at most 2 threads, as on CRAN, even off
    # CRAN's machines or without --as-cran (n_cpus() follows this variable).
    old_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA)
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
    results <- tinytest::run_test_dir(cran_dir, at_home = FALSE)
    if (is.na(old_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
    else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_limit)

    print(results)
    passed <- as.logical(results)

    if (dir.exists(full_dir) && tiers != "cran") {
      pattern <- "^test.*\\.[rR]$"

      # A test file belongs to a tier: full/build/ or full/validation/.
      stray <- list.files(full_dir, pattern = pattern)
      if (length(stray))
        stop("Test files in tests/full/ itself: ", paste(stray, collapse = ", "),
             ". Split each into full/build/ and full/validation/ with ",
             "Rscript data-raw/split_tests.r tests/full/<file> (plans/testing.md).")

      source(file = file.path(full_dir, 'helper.r'))

      dirs <- file.path(full_dir, if (tiers == "validation") c("build", "validation") else "build")
      dirs <- dirs[dir.exists(dirs)]
      files <- unlist(lapply(dirs, function (d)
        file.path(basename(d), sort(list.files(d, pattern = pattern), method = "radix")) ))

      # MIECO_TEST_SHARD = "i/n" runs every n-th of these test files (build
      # first, then validation, each sorted), starting at the i-th, so that
      # n jobs together run each file once. R-hub's valgrind builder is
      # split this way (.github/workflows/rhub.yaml): a GitHub job is
      # stopped after six hours.
      shard <- Sys.getenv("MIECO_TEST_SHARD", "")
      if (nzchar(shard)) {
        if (!grepl("^[1-9][0-9]*/[1-9][0-9]*$", shard))
          stop("MIECO_TEST_SHARD must be like \"2/5\", not \"", shard, "\".")
        shard <- as.integer(strsplit(shard, "/", fixed = TRUE)[[1]])
        if (shard[1] > shard[2])
          stop("MIECO_TEST_SHARD: part ", shard[1], " of ", shard[2], ".")
        files <- files[(seq_along(files) - 1L) %% shard[2] == shard[1] - 1L]
        cat("MIECO_TEST_SHARD ", shard[1], "/", shard[2], ": ",
            length(files), " test files\n", sep = "")
        if (!length(files)) stop("MIECO_TEST_SHARD: no test files to run.")
      }

      # The build tier runs as CRAN's machines would see at_home() (FALSE);
      # the validation tier, at home.
      for (d in dirs) {
        mine <- basename(files[dirname(files) == basename(d)])
        if (!length(mine)) next
        results <- tinytest::run_test_dir(
          d, at_home = basename(d) == "validation",
          pattern = paste0("^(", paste(gsub(".", "\\.", mine, fixed = TRUE), collapse = "|"), ")$") )
        print(results)
        passed <- c(passed, as.logical(results))
      }
    }

    if (!all(passed)) {
      stop("One or more tinytest tests failed.")
    }
  })

}
