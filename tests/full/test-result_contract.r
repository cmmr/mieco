# What every result gives a program that builds on mieco (such as atima):
# a methods sentence with references, a title, a history that re-runs the
# call, and a table from as.data.frame(). One block per gap that atima
# reported when building its pages (the item numbers are its report's).

set.seed(11)
rc_counts <- matrix(
  stats::rnbinom(30 * 40, mu = 30, size = 0.6), 30, 40,
  dimnames = list(sprintf('S%02d', 1:30), sprintf('OTU%02d', 1:40)) )
rc_counts[, 1:5] <- rc_counts[, 1:5] + 50L
rc_meta <- data.frame(
  row.names = rownames(rc_counts),
  site      = rep(c('gut', 'skin', 'oral'), each = 10),
  sex       = rep(c('F', 'M'), 15),
  ph        = seq(5, 8, length.out = 30),
  stringsAsFactors = FALSE )
rc_rare <- rarefy(rc_counts, depth = min(rowSums(rc_counts)), seed = 1)


#------------------------------------------------------------------------------
# Item 1: every function that returns a result has a methods sentence, and
# references from its help page.
#------------------------------------------------------------------------------
local({
  fr   <- FN_RETURNS
  fns  <- names(fr)[vapply(fr, function (r) 'mieco' %in% r$class && length(r$kind) > 0, logical(1))]
  fns  <- setdiff(intersect(fns, getNamespaceExports('mieco')), 'methods_text')
  reg  <- methods_registry()
  # The wrappers record the method they ran.
  wrappers <- names(METHODS_WRAPPER_LEADS)
  left <- setdiff(fns, c(reg$fn, names(METHODS_FNS), wrappers))
  expect_identical(left, character(0), info = paste(left, collapse = ', '))

  # Each key is a reference, and one that the function's help page cites.
  page_refs <- function (fn) {
    rd   <- rd_pages()[[fn]]
    tags <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    paste(vapply(rd[tags == '\\references'], rd_text, ''), collapse = ' ')
  }
  for (fn in names(METHODS_FNS)) {
    m    <- METHODS_FNS[[fn]]
    keys <- if (is.function(m$keys)) unique(unlist(lapply(
      list(list(), list(coverage = 0.9, method = 'random', index = 'hurlbert', method = 'kendall')),
      m$keys ))) else m$keys
    expect_true(all(keys %in% names(REFERENCES)), info = fn)
    txt  <- page_refs(fn)
    for (k in keys) {
      doi <- regmatches(REFERENCES[[k]], regexpr('(?<=\\\\doi\\{)[^}]+', REFERENCES[[k]], perl = TRUE))
      ok  <- if (length(doi)) grepl(doi, txt, fixed = TRUE)
             else grepl(substr(gsub('*', '', REFERENCES[[k]], fixed = TRUE), 1L, 25L), txt, fixed = TRUE)
      expect_true(ok, info = paste(fn, k))
    }
    expect_true(all(m$show %in% names(formals(get(fn, envir = asNamespace('mieco'))))), info = fn)
  }

  # SIMPER: a sentence naming the method, its reference, and its key
  # settings.
  s   <- simper(rc_rare, groups = rc_meta$site, permutations = 9, seed = 1)
  txt <- methods_text(s, format = 'text')
  expect_identical(names(txt), c('text', 'clarke1993a'))
  expect_true(grepl("similarity percentages (SIMPER; simper(p_adjust = 'BH', permutations = 9, seed = 1); Clarke 1993), with 9 permutations.",
                    txt[['text']], fixed = TRUE))
  expect_false(grepl('The step', txt[['text']], fixed = TRUE))

  # Settings shown whether given or not.
  h <- hill_extrapolation(rc_rare[1:4, ], n_bootstraps = 2, n_depths = 3)
  expect_true(grepl('hill_extrapolation(q = c(0, 1, 2), n_depths = 3, n_bootstraps = 2)', methods_text(h)[['text']], fixed = TRUE))
  expect_true(all(c('chao2014b', 'hsieh2016') %in% names(methods_text(h))))

  # References that follow the arguments.
  r1 <- rarefy(rc_counts, coverage = 0.9, seed = 1)
  expect_true('chao2012' %in% names(methods_text(r1)))
  expect_false('chao2012' %in% names(methods_text(rc_rare)))

  # An unnamed input of `...` is "an input".
  expect_true(grepl('an input from', methods_sentence(list(
    fn = 'mantel_regression', inputs = list(..1 = list(list(fn = 'bray'))) ))$tail, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 2: hill_standardize() describes standardization.
#------------------------------------------------------------------------------
local({
  hs  <- hill_standardize(rc_rare[1:4, ], n_bootstraps = 2)
  txt <- methods_text(hs)[['text']]
  expect_true(grepl('Hill numbers were standardized to a common sample coverage', txt, fixed = TRUE))
  expect_false(grepl('Interpolated and extrapolated', txt, fixed = TRUE))
  hs  <- hill_standardize(rc_rare[1:4, ], depth = 100, n_bootstraps = 2)
  expect_true(grepl('to a common sequencing depth', methods_text(hs)[['text']], fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 3: every result has a title. A default title (the method's name) is
# `auto_title` too, which plots don't use; one set by hand is used.
#------------------------------------------------------------------------------
local({
  fr  <- FN_RETURNS
  fns <- names(fr)[vapply(fr, function (r) 'mieco' %in% r$class && length(r$kind) > 0, logical(1))]
  fns <- setdiff(intersect(fns, getNamespaceExports('mieco')), c('methods_text', names(METHODS_WRAPPER_LEADS)))
  none <- fns[vapply(fns, function (f) is.null(default_title(f)), logical(1))]
  expect_identical(none, character(0), info = paste(none, collapse = ', '))

  adiv <- alpha_div(rc_rare, 'shannon')
  res  <- list(
    alpha_test   = alpha_test(adiv, 'alpha_kruskal', 'site', rc_meta),
    hill         = hill_extrapolation(rc_rare[1:3, ], n_bootstraps = 2, n_depths = 3),
    partition    = beta_partition(rc_rare),
    simper       = simper(rc_rare, groups = rc_meta$site, permutations = 0),
    fsel         = forward_select(rc_rare, ~ ph + site, rc_meta, permutations = 19, seed = 1),
    bioenv       = bioenv(bray(rc_rare), ~ ph, rc_meta),
    zero_pattern = zero_pattern(rc_counts),
    rarefied     = rc_rare )
  for (nm in names(res)) {
    title <- attr(res[[nm]], '.mieco')$title
    expect_true(is.character(title) && length(title) == 1L && nzchar(title), info = nm)
  }
  expect_identical(attr(res$simper, '.mieco')$title, 'SIMPER')
  expect_identical(attr(res$alpha_test, '.mieco')$title, 'Kruskal-Wallis Test of Shannon Diversity Index')

  # A default title is not the plots' or the next result's.
  s <- res$simper
  expect_null(mieco_title(s))
  attr(s, '.mieco')$title <- 'My SIMPER'
  expect_identical(mieco_title(s), 'My SIMPER')
  expect_identical(mieco_title(set_mieco(res$simper, title = 'Other')), 'Other')
  expect_null(attr(set_mieco(res$simper, title = 'Other'), '.mieco')$auto_title)
  # A function's own title is not a default one.
  d <- bray(rc_rare)
  expect_identical(mieco_title(d), 'Bray-Curtis Dissimilarity')
  expect_identical(mieco_title(pcoa(d)), 'Principal Coordinates Analysis of Bray-Curtis Dissimilarity')
  expect_null(attr(sqrt(d), '.mieco')$title)
})


#------------------------------------------------------------------------------
# Item 4: a history records the arguments `...` passes to a method, so that
# it re-runs the call.
#------------------------------------------------------------------------------
local({
  ds <- da_sensitivity(rc_counts, 'da_wilcoxon', groups = 'sex', data = rc_meta, pseudocounts = c(0.5, 1))
  h  <- attr(ds, '.mieco')$history
  st <- h[[length(h)]]
  expect_identical(st$fn, 'da_sensitivity')
  expect_identical(st$args$groups, 'sex')
  expect_identical(st$args$pseudocounts, c(0.5, 1))
  expect_true(all(c('counts', 'data') %in% st$omitted))

  # Re-running from the history gives the same result.
  again <- do.call(da_sensitivity, c(list(rc_counts), st$args, list(data = rc_meta)))
  expect_identical(as.data.frame(again), as.data.frame(ds))

  # mantel_regression()'s unnamed distance matrices are inputs.
  mr <- mantel_regression(bray(rc_rare), jaccard(rc_rare), permutations = 9, seed = 1)
  h  <- attr(mr, '.mieco')$history
  expect_true(length(h[[length(h)]]$inputs) >= 1L)
})


#------------------------------------------------------------------------------
# Item 5: core_abundance() returns a result, as core_features() does.
#------------------------------------------------------------------------------
local({
  ca <- core_abundance(rc_rare, prevalence = 0.8)
  expect_true(is_mieco(ca, 'core_abundance') && is_mieco(ca, 'alpha'))
  expect_identical(attr(ca, '.mieco')$fn, 'core_abundance')
  expect_identical(vapply(attr(ca, '.mieco')$history, `[[`, '', 'fn'), c('rarefy', 'core_abundance'))
  expect_identical(names(ca), rownames(rc_rare))
  expect_true(grepl('core features', methods_text(ca)[['text']], fixed = TRUE))
  # Sample values: alpha_test() takes them.
  expect_true(is_mieco(alpha_test(ca, 'alpha_kruskal', 'site', rc_meta), 'alpha_test'))
  expect_identical(mieco_schema('core_abundance')$returns$kind, c('core_abundance', 'alpha'))
})


#------------------------------------------------------------------------------
# Item 6: a table's columns are named for what they hold, with the samples'
# or features' ids as a column, not for the call that made them.
#------------------------------------------------------------------------------
local({
  a  <- shannon(rc_rare)
  d  <- as.data.frame(a)
  expect_identical(names(d), c('sample', 'shannon'))
  expect_identical(d$sample, rownames(rc_rare))
  expect_identical(rownames(d), as.character(seq_len(nrow(d))))
  ad <- as.data.frame(alpha_div(rc_rare, 'simpson'))
  expect_identical(names(ad)[[1]], 'sample')
  expect_false(any(grepl('(', names(ad), fixed = TRUE)))
  lr <- as.data.frame(log_ratio(rc_rare, 'OTU01', 'OTU02', pseudocount = 1))
  expect_identical(names(lr)[[1]], 'sample')
  expect_identical(ncol(lr), 2L)
  # In data.frame() and cbind(): one column, as before.
  df <- data.frame(shannon = a, site = rc_meta$site)
  expect_identical(names(df), c('shannon', 'site'))
  expect_identical(df$shannon, unname(alpha_plain(a)))
  expect_identical(rownames(df), names(a))
  expect_identical(names(cbind(rc_meta, shannon = a)), c(names(rc_meta), 'shannon'))
  # Ordination scores: a sample column, then the axes.
  o <- as.data.frame(pcoa(bray(rc_rare)))
  expect_identical(names(o)[[1]], 'sample')
  expect_identical(o$sample, rownames(rc_rare))
  # Zero patterns.
  zp <- zero_pattern(rc_counts)
  expect_identical(names(as.data.frame(zp)), c('sample', 'pattern'))
  expect_true(all(c('pattern', 'n_samples') %in% names(as.data.frame(zp, part = 'patterns'))))
  # Test tables: plain column names, no backticks in the terms.
  meta <- rc_meta; meta$`Body Site` <- meta$site
  p  <- permanova(bray(rc_rare), ~ `Body Site` + ph, meta, by = 'terms', permutations = 9, seed = 1)
  tb <- as.data.frame(p, part = 'table')
  expect_true(all(c('term', 'df', 'sum_sq', 'r_squared', 'f', 'p_value') %in% names(tb)))
  expect_true('Body Site' %in% tb$term)
  # Pairwise PERMANOVA on a column whose name has a space.
  pp <- permanova(bray(rc_rare), ~ `Body Site`, meta, permutations = 9, seed = 1, pairwise = TRUE)
  expect_identical(nrow(as.data.frame(pp, part = 'pairwise')), 3L)
  # The methods text.
  expect_identical(names(as.data.frame(methods_text(p))), c('key', 'text'))
})


#------------------------------------------------------------------------------
# Items 7 and 8: distances as a table of pairs.
#------------------------------------------------------------------------------
local({
  d  <- bray(rc_rare[1:5, ])
  pd <- as.data.frame(d)
  expect_identical(names(pd), c('item1', 'item2', 'bray'))
  expect_identical(nrow(pd), 10L)
  expect_identical(pd$item1[1:4], rep('S01', 4))
  expect_identical(pd$item2[1:4], c('S02', 'S03', 'S04', 'S05'))
  expect_equal(pd$bray[[2]], as.matrix(d)['S03', 'S01'])
  # Feature associations: their p values per pair too.
  fa <- feature_assoc(rc_rare[, 1:5], method = 'rho_p')
  fd <- as.data.frame(fa)
  expect_identical(names(fd)[1:2], c('item1', 'item2'))
  expect_identical(nrow(fd), 10L)
  expect_identical(names(fd)[[3]], 'rho_p')
  # beta_partition(): sample pairs and each component.
  bp <- as.data.frame(beta_partition(rc_rare[1:4, ]))
  expect_identical(names(bp)[1:2], c('item1', 'item2'))
  expect_identical(nrow(bp), 6L)
  expect_identical(ncol(bp), 5L)
  expect_identical(bp$item1[[1]], 'S01')
})


#------------------------------------------------------------------------------
# Item 9: nodf() is one row.
#------------------------------------------------------------------------------
local({
  nd <- as.data.frame(nodf(rc_rare > 0))
  expect_identical(nrow(nd), 1L)
  expect_identical(ncol(nd), length(nodf(rc_rare > 0)))
  bm <- as.data.frame(beta_partition_multi(rc_rare))
  expect_identical(nrow(bm), 1L)
})


#------------------------------------------------------------------------------
# Items 10 and 11: results of several tables have parts, listed by
# result_parts() and the schema's `returns`.
#------------------------------------------------------------------------------
local({
  rf <- random_forest(rc_rare, rc_meta$site, n_trees = 50, seed = 1)
  expect_identical(result_parts(rf)[[1]], 'importance')
  for (p in result_parts(rf)) {
    d <- as.data.frame(rf, part = p)
    expect_true(is.data.frame(d) && nrow(d) > 0L, info = p)
  }
  expect_identical(as.data.frame(rf), as.data.frame(rf, part = 'importance'))
  expect_identical(names(as.data.frame(rf))[[1]], 'feature')
  expect_true(all(c('observed', 'predicted', 'n') %in% names(as.data.frame(rf, part = 'confusion'))))
  rn <- random_forest(rc_rare, rc_meta$ph, n_trees = 50, seed = 1)
  expect_false('confusion' %in% result_parts(rn))
  expect_true(is.data.frame(as.data.frame(rn)))

  # A part the result does not have.
  expect_error(as.data.frame(rf, part = 'nope'), 'has no part "nope"')
  expect_error(as.data.frame(bray(rc_rare), part = 'scores'), 'leave `part` out')

  # Longitudinal results.
  lm <- data.frame(
    subject = rep(sprintf('p%d', 1:10), each = 3),
    time    = rep(1:3, 10),
    group   = rep(c('a', 'b'), each = 15),
    shannon = alpha_plain(shannon(rc_rare)) )
  v <- volatility('shannon', 'subject', 'time', groups = 'group', data = lm)
  expect_true(length(result_parts(v)) >= 2L)
  for (p in result_parts(v)) expect_true(is.data.frame(as.data.frame(v, part = p)), info = p)
  fv <- feature_volatility(rc_rare[, 1:10], 'subject', 'time', data = lm, n_trees = 20, seed = 1)
  expect_identical(result_parts(fv)[[1]], 'features')
  for (p in result_parts(fv)) expect_true(is.data.frame(as.data.frame(fv, part = p)), info = p)
  pr <- principal_response_curves(rc_rare[, 1:10], 'group', 'time', data = lm, permutations = 0)
  expect_identical(result_parts(pr)[[1]], 'coefficients')
  for (p in result_parts(pr)) expect_true(is.data.frame(as.data.frame(pr, part = p)), info = p)

  # The schema lists the parts.
  expect_identical(mieco_schema('random_forest')$returns$parts,
                   c('importance', 'predictions', 'performance', 'confusion', 'roc'))
  expect_identical(mieco_schema('volatility')$returns$parts, c('means', 'trajectories', 'global'))
  expect_null(mieco_schema('bray')$returns$parts)
})
