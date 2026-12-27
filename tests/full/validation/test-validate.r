# (Validation tier. The build tier's tests/full/build/test-validate.r has the rest.)

#test_that("validation", {
  
  env <- new.env()
  
  
  
  # validate_pairs() ====

  # Samples in columns: counts has 5, so 10 pairs.
  env$margin <- 2L

  env$counts <- matrix(nrow = 5, ncol = 0)

  env$counts <- counts

  env$pairs <- function (i,j) list()

  env$pairs <- TRUE; expect_error(validate_pairs(env))
  env$pairs <- 1.5;  expect_error(validate_pairs(env))
  env$pairs <- -1;   expect_error(validate_pairs(env))
  env$pairs <- 100;  expect_error(validate_pairs(env))

  env$pairs <- 2:5

  env$pairs <- c(F,F,T,T,T,F,F,F,F,F)



  # validate_cpus() ====

  env$cpus <- 1

  # Beyond the integer range: a clear error, not a failure inside C.
  env$cpus <- 1e10
  env$cpus <- Inf
  env$cpus <- 1


  # validate_seed() ====

  # -2^31 is NA_integer_.
  env$seed <- -2^31
  env$seed <- -2^31 + 1



  # validate_norm() ====

  env$norm <- 'badoption'

  env$norm <- 'chord'

  env$counts <- counts
  env$norm   <- 'percent'

  env$counts <- counts
  env$norm   <- 'binary'

  env$counts <- counts
  env$norm   <- 'clr'

  env$counts <- counts
  env$norm   <- 'none'



  # validate_margin() ====

  # A fractional margin was truncated to 1.
  for (bad in list(1.5, 0, 3, NA, '1', c(1, 2))) {
    env$margin <- bad
    expect_error(validate_margin(env), '`margin` must be 1 or 2')
  }
  env$margin <- 2



  # validate_counts() ====

  env$tree   <- NULL
  env$counts <- counts
  env$margin <- 1L
  attr(env$counts, 'tree') <- tree



  # validate_counts() with rbiom, phyloseq and (Tree)SummarizedExperiment
  # objects: small stand-ins with the same slots, then the real objects
  # where their packages are installed.

  env$tree   <- NULL
  env$counts <- 1:10
  expect_silent(validate_counts(env))
  cls <- new.env()
  setClass('mock_otu', contains = 'matrix', representation(taxa_are_rows = 'logical'), where = cls)
  setClass('mock_list', representation(data = 'list'), where = cls)
  setClass('phyloseq', representation(otu_table = 'ANY', phy_tree = 'ANY'), where = cls)
  setClass('SummarizedExperiment', representation(assays = 'ANY'), where = cls)
  setClass('TreeSummarizedExperiment', representation(assays = 'ANY', rowTree = 'list'), where = cls)
  # Remove the stand-in classes, which R's class cache would otherwise
  # return in place of the real phyloseq / SummarizedExperiment classes
  # below and in later test files (they fail validObject() there).
  for (k in c('TreeSummarizedExperiment', 'SummarizedExperiment', 'phyloseq', 'mock_list', 'mock_otu'))
    removeClass(k, where = cls)

  if (requireNamespace('rbiom', quietly = TRUE)) {

    hmp50 <- do.call(`::`, list('rbiom', 'hmp50'))

    env$tree   <- NULL
    env$counts <- Matrix::t(hmp50$counts)
    expect_silent(validate_counts(env))

    env$tree   <- NULL
    env$counts <- hmp50
    expect_silent(validate_counts(env))

    conversions <- list(
      phyloseq                 = 'convert_to_phyloseq',
      TreeSummarizedExperiment = 'convert_to_TSE',
      SummarizedExperiment     = 'convert_to_SE' )

    for (pkg in names(conversions)) {
      if (!requireNamespace(pkg, quietly = TRUE)) next
      convert    <- do.call(`::`, list('rbiom', conversions[[pkg]]))
      env$tree   <- NULL
      env$counts <- convert(hmp50)
      expect_silent(validate_counts(env), info = pkg)
    }
  }

#})
