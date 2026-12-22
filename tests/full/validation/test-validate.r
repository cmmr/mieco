# (Validation tier. The build tier's tests/full/build/test-validate.r has the rest.)

#test_that("validation", {
  
  env <- new.env()
  
  
  
  # assert_integer_counts() ====
  
  env$counts <- counts_p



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



  # validate_alpha() ====

  env$alpha <- 1L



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



  # validate_power() ====

  env$power <- 1L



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



  # validate_tree() ====

  env$counts <- counts[1:3,,drop=FALSE]
  env$margin <- 1L
  tree2      <- tree
  tree2$edge.length <- as.integer(tree$edge.length * 100)
  tree2$edge <- matrix(
    data     = as.numeric(tree$edge),
    nrow     = nrow(tree$edge),
    ncol     = ncol(tree$edge),
    dimnames = dimnames(tree$edge) )
  env$tree <- tree2
  
  env$counts <- t(counts[1:3,,drop=FALSE])
  env$margin <- 2L

  
  env$counts <- counts[,1:4,drop=FALSE]
  env$margin <- 1L
  env$tree   <- tree
  
  env$counts <- t(counts[,1:4,drop=FALSE])
  env$margin <- 2L

  

  # validate_counts() ====

  env$tree   <- NULL
  env$counts <- counts
  env$margin <- 1L
  attr(env$counts, 'tree') <- tree



  # validate_pseudocount() ====
  
  # Mock constants used in validate.r
  NORM_PERCENT <- 1L
  NORM_CLR     <- 2L
  
  # 1. Ignore when norm is NOT CLR
  # ----------------------------------------------------------------
  env$norm        <- NORM_PERCENT
  env$pseudocount <- 999
  env$counts      <- matrix(1:4, 2, 2)
  
  
  # 2. Explicit Pseudocount (Valid)
  # ----------------------------------------------------------------
  env$norm        <- NORM_CLR
  env$pseudocount <- 0.1
  
  
  # 3. Explicit Pseudocount (Invalid inputs)
  # ----------------------------------------------------------------
  env$norm <- NORM_CLR
  
  env$pseudocount <- -1
  
  env$pseudocount <- 0
  
  env$pseudocount <- c(1, 2)
  
  env$pseudocount <- NA_real_
  
  env$pseudocount <- "string"
  
  
  # 4. Data Validation: Negative / Infinite / NA values in counts
  # ----------------------------------------------------------------
  env$norm        <- NORM_CLR
  env$pseudocount <- NULL
  
  env$counts <- matrix(c(1, 2, -1, 4), 2, 2)
  
  env$counts <- matrix(c(1, 2, Inf, 4), 2, 2)
  
  env$counts <- matrix(c(1, 2, NA, 4), 2, 2)
  
  
  # 5. Auto-detection: Dense Matrix
  # ----------------------------------------------------------------
  env$norm <- NORM_CLR
  
  # Case: No zeros -> No change
  env$counts      <- matrix(1:4, 2, 2)
  env$pseudocount <- NULL
  
  # Case: Zeros present -> Message + Default (min/2)
  env$counts      <- matrix(c(0, 10, 20, 30), 2, 2) # min non-zero is 10
  env$pseudocount <- NULL
  
  # Case: All zeros -> Error
  env$counts      <- matrix(0, 2, 2)
  env$pseudocount <- NULL
  env$norm <- NORM_LOG
  env$norm <- NORM_CLR
  
  # Case: All same value -> Error
  env$counts      <- matrix(1, 2, 2)
  env$pseudocount <- NULL
  
  
  # 6. Auto-detection: Sparse Matrix (slam::simple_triplet_matrix)
  # ----------------------------------------------------------------
  
  if (requireNamespace("slam", quietly=TRUE)) {
  
  # Case: Implicit zeros (v has length < nrow*ncol)
  # Matrix: 10  0
  #          0 20
  stm <- slam::simple_triplet_matrix(i=c(1,2), j=c(1,2), v=c(10,20), nrow=2, ncol=2)
  
  env$counts      <- stm
  env$pseudocount <- NULL
  expect_message(validate_pseudocount(env), '^pseudocount = 5: ', class = 'mieco_auto')
  expect_equal(env$pseudocount, 5) # 10 / 2
  
  # Case: Explicit zeros in v
  stm_explicit <- slam::simple_triplet_matrix(i=c(1,1,2,2), j=c(1,2,1,2), v=c(10,0,0,20), nrow=2, ncol=2)
  
  env$counts      <- stm_explicit
  env$pseudocount <- NULL
  expect_message(validate_pseudocount(env), '^pseudocount = 5: ', class = 'mieco_auto')
  expect_equal(env$pseudocount, 5)
  }
  
  
  # 7. Auto-detection: Sparse Matrix (Matrix::dgCMatrix)
  # ----------------------------------------------------------------
  if (requireNamespace("Matrix", quietly=TRUE)) {
  
  # Case: Implicit zeros
  dgc <- Matrix::Matrix(c(10, 0, 0, 20), 2, 2, sparse=TRUE)
  
  env$counts      <- dgc
  env$pseudocount <- NULL
  expect_message(validate_pseudocount(env), '^pseudocount = 5: ', class = 'mieco_auto')
  expect_equal(env$pseudocount, 5) # 10 / 2
  
  # Case: Fully dense sparse matrix (no zeros)
  dgc_full <- Matrix::Matrix(c(1:4), 2, 2, sparse=TRUE)
  
  env$counts      <- dgc_full
  env$pseudocount <- NULL
  expect_silent(validate_pseudocount(env))
  expect_equal(env$pseudocount, 0)
  }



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
