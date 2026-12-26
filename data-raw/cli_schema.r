# Writes src/cli/schema_data.c, what the C command-line program knows of
# mieco's functions, from the schema of the R package (mieco_schema()), so
# that the two programs have the same flags, limits, choices and help; and
# src/cli/schema_json.c, what its `mieco schema` prints, which is the schema's
# entries as the R program prints them.
#
#   R_LIBS=<where mieco is installed> Rscript data-raw/cli_schema.r
#
# Run it with a package installed from the same sources, after a change to
# the schema of a native function, or to which functions are native.
# tests/full/build/test-cli_c.r fails while a file is stale.

# Native functions that the program in C does not run yet (plans/cli_native.md:
# splits that are not the basic one, the zeros' methods, a result as an input,
# tables as results, distances with metadata).
# tests/full/cli_c.r has the same list. Empty it as the program learns them.
CLI_C_LATER <- c('da_wilcoxon', 'da_ttest', 'alpha_cor', 'pairwise_letters', 'alpha_power',
                 'alpha_lm', 'da_lm', 'backward_select', 'alpha_clme', 'varpart', 'varpart_hierarchical', 'vif',
                 'normalize', 'rarefy', 'qmp_scale', 'qmp_rarefy', 'count_rollup', 'filter_features', 'percentile_norm', 'alr', 'ilr', 'philr',
                 'replace_zeros', 'replace_zeros_mult', 'replace_zeros_czm', 'replace_zeros_gbm', 'replace_zeros_sq', 'replace_zeros_bl',
                 'permanova', 'anosim', 'mrpp', 'permdisp', 'mantel', 'mantel_partial', 'mantel_correlogram', 'mantel_regression', 'bioenv',
                 'distance_decay', 'mirkat', 'dist_test',
                 # The ordinations: tables with a model or none, distances, and pairs of either.
                 'ca', 'capda', 'capscale', 'cca', 'coinertia', 'dbrda', 'dca', 'dpcoa', 'mds', 'nmds', 'ord_biplot', 'pca', 'pcoa', 'procrustes', 'procrustes_test', 'rda',
                 # Associations and networks, and the rest of family B7.
                 'vlr', 'rho_p', 'phi_s', 'sparcc', 'spiec_easi_mb', 'spiec_easi_glasso', 'secom_pearson', 'secom_spearman', 'secom_dcor', 'assoc_spearman', 'assoc_pearson',
                 'feature_assoc', 'assoc_pairs', 'cross_assoc', 'halla',
                 'assoc_network', 'assoc_network_compare', 'assoc_network_diff', 'assoc_network_random', 'assoc_network_robustness', 'assoc_network_vulnerability',
                 'assoc_cohesion', 'assoc_rmt',
                 # Log ratios of sets of features, and zeros.
                 'log_ratio', 'balance', 'log_ratio_features', 'variation_array', 'zero_pattern',
                 'first_differences', 'first_distances', 'volatility', 'nmit', 'dysbiosis_score', 'decontam', 'decontam_not', 'size_factors',
                 'batch_correct', 'combat', 'combat_seq', 'mmuphin', 'conqur', 'conqur_tune', 'principal_response_curves', 'envfit',
                 # Phylogenetic structure, trees.
                 'mpd_ses', 'mntd_ses', 'beta_nti', 'raup_crick_bray', 'raup_crick_null', 'assembly_processes', 'icamp', 'phylo_signal', 'read_tree', 'root_midpoint', 'prune_tree',
                 # Community ecology.
                 'nodf', 'weighted_nodf', 'nodf_test', 'niche_breadth', 'niche_breadth_test', 'niche_breadth_community', 'simper', 'indicator_species',
                 'core_features', 'core_abundance', 'abundance_classes', 'core_occupancy', 'shared_features', 'neutral_model', 'stochasticity_ratio', 'titan',
                 'species_accumulation', 'species_pool', 'species_pool_accumulation', 'hill_extrapolation', 'hill_standardize', 'rarefaction_curve', 'alpha_div_rarefied',
                 # Differential abundance by models of counts.
                 'deseq2', 'deseq2_lrt', 'edger', 'edger_lrt', 'edger_exact', 'limma', 'limma_voom',
                 'metagenomeseq', 'metagenomeseq_zig', 'corncob', 'linda', 'maaslin2', 'maaslin3', 'fastancom', 'ancom', 'ancombc', 'ancombc2',
                 'ancombc_global', 'ancombc_pairwise', 'ancombc_dunnett', 'ancombc_trend', 'structural_zeros', 'lefse',
                 # Their wrapper and the last of its methods; power, and selection by permutations.
                 'dirmult_ttest', 'dirmult_lm', 'rademu', 'da_test', 'alpha_test', 'permanova_power', 'forward_select', 'beta_div_rarefied',
                 # Embeddings.
                 'tsne', 'umap', 'largevis', 'pacmap', 'phate', 'diffusion_map', 'isomap', 'dist_ord', 'count_ord',
                 # Learning.
                 'lda', 'plsda', 'oplsda', 'splsda', 'splsda_tune', 'diablo', 'diablo_tune', 'dmm', 'enterotype', 'valencia', 'sourcetracker', 'feast',
                 'random_forest', 'elastic_net', 'coda_lasso', 'coda_lasso_pairwise')

cli_schema_c <- function () {

  ns    <- asNamespace('mieco')
  said_of <- ns$MSG_LABELS
  # The functions the program runs: the native ones, but those named in
  # CLI_C_LATER (below), which became native after its second stage.
  fns   <- setdiff(ns$native_functions(), CLI_C_LATER)
  str   <- function (x) if (is.null(x) || is.na(x)) 'NULL' else
    paste0('"', gsub('\n', '\\n', gsub('"', '\\"', gsub('\\', '\\\\', enc2utf8(x), fixed = TRUE), fixed = TRUE), fixed = TRUE), '"')
  num   <- function (x) if (is.null(x)) 'NONE' else ns$number_text(as.double(x))
  words <- function (x) str(paste(x, collapse = ' '))
  flag  <- function (x) as.integer(isTRUE(x))

  # The arguments, each kind of one once.
  TYPES <- c(counts = 'P_COUNTS', metadata = 'P_METADATA', tree = 'P_TREE', dist = 'P_DIST', alpha = 'P_ALPHA', choice = 'P_CHOICE',
             integer = 'P_INTEGER', number = 'P_NUMBER', logical = 'P_LOGICAL', samples = 'P_SAMPLES', levels = 'P_LEVELS')
  FROM  <- c(norms = 'FROM_NORMS', 'metrics:alpha' = 'FROM_ALPHA', 'metrics:beta' = 'FROM_BETA')
  param <- function (s) {
    if (!s$type %in% names(TYPES)) stop('src/cli has no type "', s$type, '", of `', s$name, '`')
    if (length(bad <- setdiff(s$forms, c('integer', 'choice', 'logical', 'function')))) stop('src/cli has no form ', bad)
    if (s$type %in% c('samples', 'levels') && (length(s$forms) || identical(s$class, 'numeric'))) stop('src/cli has no such `', s$name, '`')
    if (s$type == 'samples' && !is.null(s$max_n)) stop('src/cli has no such `', s$name, '`')
    ids  <- if (is.null(s$from)) s$choices else vapply(s$choices, `[[`, '', 'id')
    dflt <- s[['default']]
    # (`margin` is for matrices in R.)
    if (ns$cli_sided(s)) s$desc <- gsub('[,;]? [(]?see `margin`[)]?', '', s$desc)
    paste0('  { ', paste(c(
      str(s$name), TYPES[[s$type]], if (is.null(s$from)) 'FROM_NONE' else FROM[[s$from]],
      if (is.null(ids)) 'NULL' else words(ids), flag(is.numeric(ids)),
      num(s[['min']]), num(s[['max']]), flag(s$exclusive_min), flag(s$exclusive_max),
      flag('logical' %in% s$forms), if (is.null(s$max_n)) 0 else s$max_n, flag(s$required), flag(s$r_only),
      flag(!is.null(s$null)), flag(!is.null(s$auto)), str(s$of),
      if (!length(dflt)) 'NULL' else str(paste(if (is.logical(dflt)) tolower(dflt) else dflt, collapse = ' ')),
      paste0('\n    ', str(s$desc)) ), collapse = ', '), ' },')
  }

  # The rules between arguments: conditions, and what then can't be, with its
  # message.
  no_rule <- function () stop('src/cli has no such rule')
  only    <- function (c, ...) setequal(names(c), c('param', ...))
  rule    <- function (r) {
    if (length(setdiff(names(r), c('when', 'forbids', 'requires', 'why'))) || length(r$when) > 3L) no_rule()
    if (length(c(r$forbids, r$requires)) != 1L) no_rule()
    x    <- c(r$forbids, r$requires)[[1L]]
    arg  <- if (is.list(x)) x$param else x
    when <- vapply(r$when, function (c) paste0('{ ', str(c$param), ', ', paste(
      if (only(c, 'is')) c('WHEN_ONE_OF', words(if (is.logical(c$is)) tolower(c$is) else c$is))
      else if (only(c, 'not_null')) c('WHEN_GIVEN', 'NULL') else if (only(c, 'is_null')) c('WHEN_NULL', 'NULL') else no_rule(),
      collapse = ', '), ' }'), '')
    must <- if (length(r$requires)) { if (!only(x, 'n_levels')) no_rule(); c('RULE_N_LEVELS', str(arg), 'NULL', x$n_levels) }
            else if (!is.list(x)) c('RULE_NOT_GIVEN', str(arg), 'NULL', 0)
            else { if (!only(x, 'is')) no_rule(); c('RULE_NOT_ONE_OF', str(arg), words(if (is.logical(x$is)) tolower(x$is) else x$is), 0) }
    # Said of values that break it.
    broken <- list()
    for (c in r$when) broken[c$param] <- list(if (!is.null(c[['is']])) c[['is']][[1L]] else if (isTRUE(c[['is_null']])) NULL else 1)
    if (is.list(x)) broken[[arg]] <- if (is.null(x$is)) letters[seq_len(x$n_levels + 1L)] else x$is[[1L]]
    yes  <- function (nm) TRUE
    said <- ns$rule_problems(list(r), given = yes, set = yes, r_only = function (nm) FALSE, value = function (nm) broken[[nm]])
    said <- said[[1L]]$message
    if (length(r$requires)) said <- sub(': it has [0-9]+ levels[.]$', '', said)
    paste0('  { { ', paste(c(when, rep('{ 0 }', max(0L, 1L - length(when)))), collapse = ', '), ' }, ', paste(must, collapse = ', '), ',\n    ', str(said), ' },')
  }

  params <- character(0)
  rules  <- character(0)
  rows   <- character(0)
  for (fn in fns) {
    entry <- ns$schema_entry(fn)
    if (!is.null(ns$cli_selector(fn)) || !is.null(entry$plot) || 'min_samples' %in% names(entry$needs)) stop('src/cli can\'t run ', fn, '()')
    kind  <- entry$returns$kind
    kind  <- if (kind[[1L]] %in% c('alpha', 'dist')) kind[[1L]] else if ('alpha_test' %in% kind) 'test' else stop('src/cli has no table for ', fn, '()')
    parts <- if (kind == 'dist') 'matrix' else entry$returns$parts
    # What a level of a split needs (split_outlook()).
    least <- 0L
    if (!is.null(entry$split)) {
      own   <- vapply(entry$params, `[[`, '', 'name')
      other <- setdiff(intersect(ns$SPLIT_OTHER_ARGS, own), c('groups', 'strata', 'subjects'))
      if (length(other) || fn %in% ns$SPLIT_ONE_GROUP || length(ns$SPLIT_FNS[[fn]]$na_ok)) stop('src/cli has no such split, of ', fn, '()')
      least <- if (is.na(ns$SPLIT_LEAST[fn])) 2L else ns$SPLIT_LEAST[[fn]]
    }

    specs <- ns$cli_specs(fn)
    labs  <- as.list(stats::setNames(paste0('--', names(specs)), names(specs)))
    at    <- integer(0)
    for (s in specs) {
      p <- param(s)
      if (!p %in% params) params <- c(params, p)
      at <- c(at, match(p, params) - 1L)
    }
    # Rules that are the same for several functions, once.
    from <- length(rules)
    own  <- ns$with_msg_labels(labs, {
      said_of$specs <- specs
      vapply(entry$rules, rule, '')
    })
    if (length(own)) {
      if (length(own) == 1L && own %in% rules) from <- match(own, rules) - 1L else rules <- c(rules, own)
    }
    title <- Find(function (x) identical(attr(x, 'Rd_tag'), '\\title'), ns$rd_page(fn))
    title <- trimws(gsub('\\s+', ' ', ns$rd_text(title)))
    rows  <- c(rows, paste0('  { ', paste(c(
      str(fn), c(alpha = 'KIND_ALPHA', dist = 'KIND_DIST', test = 'KIND_TEST')[[kind]], length(at), paste0('{ ', paste(at, collapse = ', '), ' }'),
      if (length(own)) from else 0, length(own), if (length(parts)) words(parts) else 'NULL', least, str(title) ), collapse = ', '), ' },'))
  }

  norms  <- ns$NORMS
  # (In the order of the bytes, whatever the locale's.)
  others <- sort(setdiff(ns$schema_functions(), fns), method = 'radix')
  reason <- vapply(others, function (fn) if (is.null(ns$cli_reason(fn))) NA_character_ else ns$cli_reason(fn), '')

  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/cli_schema.r from mieco_schema(): do not edit.',
    '',
    '#include "schema.h"',
    '',
    '#define NONE NAN   // No limit.',
    '',
    '// The arguments: name, type, registry, choices and whether they are',
    '// numbers, limits and whether each is excluded, forms, most values,',
    '// required, a file (or not recorded), NULL allowed, "auto", whose levels,',
    '// default, description.',
    'const cli_param_t CLI_PARAMS[] = {', params, '};', '',
    '// When it holds; what then must be, or can\'t: the argument, its values or',
    '// number of levels; the message.',
    'const cli_rule_t CLI_RULES[] = {', rules, '};', '',
    'const cli_fn_t CLI_FNS[] = {', rows, '  { NULL, 0, 0, { 0 }, 0, 0, NULL, 0, NULL }', '};', '',
    '// Those that only the program on R runs, and why some have no command.',
    'const cli_other_t CLI_OTHERS[] = {',
    paste0('  { ', vapply(others, str, ''), ', ', vapply(reason, str, ''), ' },'), '  { NULL, NULL }', '};', '',
    '// NORMS (R/norms.r): id, name, other names.',
    'const cli_name_t CLI_NORMS[] = {',
    paste0('  { ', vapply(norms$id, str, ''), ', ', vapply(norms$name, str, ''), ', ', vapply(norms$alt_ids, str, ''), ' },'),
    '  { NULL, NULL, NULL }', '};')
}

# The entries of the functions that the program runs, as `mieco schema <fn>`
# prints each, in the order of CLI_FNS, with an ASCII record separator after
# each: a character that JSON's text never holds.
cli_schema_text <- function () {
  ns <- asNamespace('mieco')
  paste0(vapply(setdiff(ns$native_functions(), CLI_C_LATER), function (fn) enc2utf8(ns$json_text(ns$mieco_schema(fn), indent = TRUE)), ''), '\036', collapse = '')
}

# ... gzipped, as C's array. (The bytes are zlib's, and depend on its version:
# the test compares what is in them.)
cli_schema_json_c <- function (text = cli_schema_text()) {
  tmp <- tempfile()
  on.exit(unlink(tmp))
  con <- gzfile(tmp, 'wb', compression = 9L)
  writeBin(charToRaw(text), con)
  close(con)
  b    <- as.integer(readBin(tmp, 'raw', file.size(tmp)))
  rows <- split(b, (seq_along(b) - 1L) %/% 40L)
  c('// Copyright (c) 2026 mieco authors',
    '// Licensed under the MIT License: https://opensource.org/license/mit',
    '//',
    '// Written by data-raw/cli_schema.r from mieco_schema(): do not edit.',
    '',
    '#include "schema.h"',
    '',
    '// The entries of CLI_FNS as JSON, a separator (036) after each; gzipped.',
    'const unsigned char CLI_SCHEMA[] = {', vapply(rows, function (r) paste0(paste(r, collapse = ','), ','), '', USE.NAMES = FALSE), '};',
    paste0('const size_t CLI_SCHEMA_LEN = ', length(b), ';'))
}

# The text in such a file, from its lines.
cli_schema_unpack <- function (lines) {
  b <- unlist(strsplit(lines[grepl('^[0-9,]+$', lines)], ',', fixed = TRUE))
  rawToChar(.Call(asNamespace('mieco')$C_gunzip, as.raw(as.integer(b))))
}

if (sys.nframe() == 0L) {
  con <- file('src/cli/schema_data.c', 'wb')
  writeLines(cli_schema_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
  con <- file('src/cli/schema_json.c', 'wb')
  writeLines(cli_schema_json_c(), con, sep = '\n', useBytes = TRUE)
  close(con)
}
