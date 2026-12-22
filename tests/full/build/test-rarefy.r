# (Build tier. The validation tier's tests/full/validation/test-rarefy.r has the rest.)

#test_that("rarefaction", {
  
  # Basic return types
  expect_true(is.matrix(rarefy(counts)))
  expect_true(is.list(rarefy(counts, times = 2)))
  
  # Check reproducibility (seed) and default behavior
  expect_identical(
    current = as.vector(rarefy(counts, seed = 1, drop = FALSE, warn = FALSE)), 
    target  = c(0,0,0,0,0,4,3,10,5,4,5,3,2,0,0,0,6,5,5,0) )
  
  expect_identical(
    current = as.vector(rarefy(counts, seed = 2, drop = FALSE, warn = FALSE)), 
    target  = c(0,0,0,0,0,7,5,9,5,2,2,4,2,0,0,0,6,4,6,0) )
  
  # Test Auto-Depth Selection 
  # Default auto-selection (depth=13) retains all samples in this dataset 
  # (A=13, B=18, C=21, D=15), so NO warning is issued.
  expect_identical(
    current = no_mieco(rarefy(counts, depth = NULL, warn = TRUE)), 
    target  = no_mieco(rarefy(counts, depth = 13, warn = TRUE)) 
  )
  
  # Test Auto-Depth Fallback (Branch coverage for validate_depth fallback)
  # Create a matrix where 10% yield is impossible unless we pick max depth
  # e.g., one huge sample and many tiny ones.
  # This SHOULD warn because the tiny samples (1, 1) are < 100.
  tiny_counts <- matrix(c(100, 1, 1), ncol=1)
  expect_warning(
    res <- rarefy(tiny_counts, depth = NULL, warn = TRUE), 
    pattern = "dropped"
  )
  expect_equal(sum(res), 100) # Should pick max depth (100) and drop others
  
  
  expect_silent(m <- rarefy(big_mtx, 15, warn = FALSE))
  
  # Test times parameter
  r_list <- rarefy(counts, times = 3, seed = 42)
  expect_length(r_list, 3)
  expect_true(is.matrix(r_list[[1]]))
  expect_false(identical(r_list[[1]], r_list[[2]]))
  
  # -----------------------------------------------------------------------
  # Test drop parameter & Warning Logic
  # -----------------------------------------------------------------------
  
  # Case 1: drop = FALSE (Retain Original Counts)
  # Rarefy to depth 15. Sample A (13) < 15.
  # They should be returned UNMODIFIED.
  expect_warning(
    r_drop_F <- rarefy(counts, depth = 15, drop = FALSE, seed = 1, warn = TRUE),
    pattern = "returned unrarefied"
  )
  
  expect_equal(dim(r_drop_F), c(4, 5))
  expect_equal(unname(rowSums(r_drop_F)['A']), 13) # Original count (13)
  expect_equal(unname(rowSums(r_drop_F)['D']), 15) # Rarefied to 15 (Exact match)
  expect_equal(unname(rowSums(r_drop_F)['B']), 15) # Rarefied to 15
  
  # Case 2: drop = TRUE (Remove Samples)
  # A (13) < 15. B, C, D >= 15. Only A drops.
  expect_warning(
    r_drop_T <- rarefy(counts, depth = 15, drop = TRUE, seed = 1, warn = TRUE),
    pattern = "will be dropped"
  )
  expect_equal(dim(r_drop_T), c(3, 5)) # B, C, D remain
  expect_false("A" %in% rownames(r_drop_T))
  expect_true("D" %in% rownames(r_drop_T))
  
  # Case 3: warn = FALSE (Silent operation)
  expect_silent(rarefy(counts, depth = 15, drop = TRUE, warn = FALSE))
  
  
  # Test drop with times > 1
  expect_warning(
    r_list_drop <- rarefy(counts, depth = 15, times = 2, drop = TRUE, seed = 1, warn = TRUE),
    pattern = "will be dropped"
  )
  expect_length(r_list_drop, 2)
  expect_equal(dim(r_list_drop[[1]]), c(3, 5))
  expect_false("A" %in% rownames(r_list_drop[[1]]))
  
  # Test error on non-integer counts
  expect_error(rarefy(counts * 1.5))
