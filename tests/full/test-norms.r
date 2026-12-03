
# list_norms() and match_norm(): the registry of `norm` choices.

df <- list_norms()
expect_identical(names(df), c('id', 'name', 'kind', 'pseudocount', 'dense', METHOD_INFO_COLS))
expect_identical(sort(df$id), sort(mieco:::NORM_NAMES))
expect_false(anyDuplicated(df$id) > 0)
expect_identical(list_norms('id', kind = 'size_factor'), names(mieco:::SF_NORM_LABELS))
expect_identical(list_norms('id', kind = 'log_ratio'), c('clr', 'rclr', 'log'))
expect_identical(names(list_norms('list')), df$id)
expect_identical(rownames(list_norms(nm = 'id')), df$id)
expect_identical(list_norms('name', nm = 'id')[['clr']], 'Centered Log Ratio')
expect_error(list_norms(kind = 'nope'), '`kind` must be')

# Every id but 'none' is one normalize() takes.
set.seed(3)
x <- matrix(rpois(6 * 12, 20) + 2, 6, 12, dimnames = list(paste0('s', 1:6), paste0('f', 1:12)))
for (id in setdiff(df$id, 'none'))
  expect_true(is.numeric(as.matrix(suppressWarnings(normalize(x, id, cpus = 1)))), info = id)

expect_identical(match_norm('clr'), list(id = 'clr', name = 'Centered Log Ratio', kind = 'log_ratio', pseudocount = TRUE, dense = TRUE))
expect_identical(match_norm('TSS')$id, 'percent')
expect_identical(match_norm('Relative Abundance')$id, 'percent')
expect_identical(match_norm('hell')$id, 'hellinger')
expect_identical(match_norm('poscounts')$id, 'rle_poscounts')
expect_error(match_norm('r'), 'matches multiple options')
expect_error(match_norm('zzz'), 'does not match any option')
expect_error(match_norm(1), 'character vector')
expect_error(match_norm(c('a', 'b')), 'length 1')
expect_error(match_norm(NA_character_), 'must not be NA')
expect_error(match_norm('123'), 'alphabetic')
