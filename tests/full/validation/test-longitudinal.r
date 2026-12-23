# (Validation tier. The build tier's tests/full/build/test-longitudinal.r has the rest.)

# first_differences(), first_distances(), volatility() and nmit(), against
# q2-longitudinal 2026.10.0's own functions (fixtures from
# data-raw/expected/longitudinal.py) and direct R implementations.

E    <- readRDS(file.path('..', 'expected', 'longitudinal.rds'))
meta <- E$meta
rownames(meta) <- meta$sample
cnt  <- E$counts


#--------------------------------------------------
# first_differences(): q2's pairs and values, exactly.
#--------------------------------------------------


# Every feature of the count table at once, as relative abundances.
ft <- first_differences(cnt, 'subject', 'state', meta, replicates = 'drop', norm = 'percent')
if (requireNamespace('Matrix', quietly = TRUE))
  expect_identical(first_differences(as(cnt * 1, 'CsparseMatrix'), 'subject', 'state', meta, replicates = 'drop', norm = 'percent'), ft)
