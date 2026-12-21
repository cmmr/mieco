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
  ds <- da_sensitivity(rc_counts, 'da_wilcoxon', groups = 'sex', data = rc_meta, pseudocount = c(0.5, 1))
  h  <- attr(ds, '.mieco')$history
  st <- h[[length(h)]]
  expect_identical(st$fn, 'da_sensitivity')
  expect_identical(st$args$groups, 'sex')
  expect_identical(st$args$pseudocount, c(0.5, 1))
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
                   c('importance', 'predictions', 'performance', 'confusion', 'roc', 'pr'))
  expect_identical(mieco_schema('volatility')$returns$parts, c('means', 'trajectories', 'global'))
  expect_null(mieco_schema('bray')$returns$parts)
})


#------------------------------------------------------------------------------
# Item 12: arguments that matter only with some settings say so (`when`),
# and the rules of a kind's plot arguments are checked.
#------------------------------------------------------------------------------
local({
  whens <- function (fn, nm, kind = NULL, plot = NULL) {
    ps <- if (is.null(kind)) mieco_schema(fn)$params else mieco_schema(plot)$kinds[[kind]]$args
    Filter(function (p) p$name == nm, ps)[[1]]$when
  }
  expect_identical(whens('alpha_div', 'bias_corrected'), list(list(param = 'metric', is = 'chao1')))
  expect_identical(whens('alpha_div_rarefied', 'bias_corrected'), list(list(param = 'metric', is = 'chao1')))
  expect_identical(whens('species_accumulation', 'permutations'), list(list(param = 'method', is = 'random')))
  expect_identical(whens('species_accumulation', 'gamma'),
                   list(list(param = 'method', is = 'exact'), list(param = 'conditioned', is = FALSE)))
  # (and the rule that forbids it with `by = "coverage"`, turned round)
  expect_identical(whens(kind = 'rarefaction_curve', plot = 'plot_curve', nm = 'depth'),
                   list(list(param = 'by', is = c('depth', 'completeness')), list(param = 'by', not = 'coverage')))
  # permutations: at least 1 when it is used.
  p <- Filter(function (p) p$name == 'permutations', mieco_schema('species_accumulation')$params)[[1]]
  expect_identical(p$min, 1)

  expect_error(mieco_check('plot_curve', list(by = 'coverage', depth = 1000), kind = 'rarefaction_curve'),
               '`depth` can\'t be given when `by` is "coverage"', class = 'mieco_input_error')
  expect_silent(mieco_check('plot_curve', list(by = 'depth', depth = 1000), kind = 'rarefaction_curve'))
  expect_identical(mieco_schema('plot_curve')$kinds$rarefaction_curve$rules, KIND_RULES$rarefaction_curve)
  expect_null(mieco_schema('plot_curve')$kinds$hill_extrapolation$rules)
  rc <- rarefaction_curve(rc_counts[1:4, ], 'observed', n_depths = 3)
  grDevices::pdf(NULL)
  expect_error(plot_curve(rc, by = 'coverage', depth = 10), class = 'mieco_input_error')
  grDevices::dev.off()
})


#------------------------------------------------------------------------------
# Item 13: plot_ternary()'s `fill` is a number, and features mode needs a
# grouping of exactly three levels.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'fill', mieco_schema('plot_ternary')$params)[[1]]
  expect_identical(p$type, 'number')
  expect_identical(p$default, 0)
  p <- Filter(function (p) p$name == 'fill', mieco_schema('plot_scatter')$kinds$ord$args)[[1]]
  expect_identical(p$default, 0)

  meta <- rc_meta
  meta$two <- rep(c('a', 'b'), 15)
  expect_silent(mieco_check('plot_ternary', list(groups = 'site'), meta))
  expect_error(mieco_check('plot_ternary', list(groups = 'two'), meta),
               '`groups` must have exactly 3 levels when `parts` is not given')
  expect_error(mieco_check('plot_ternary', list(), meta), '`groups` must have exactly 3 levels')
  expect_silent(mieco_check('plot_ternary', list(parts = c('OTU01', 'OTU02', 'OTU03'), groups = 'two'), meta))
  # Without `data`, a column name can't be counted: left to the function.
  expect_silent(mieco_check('plot_ternary', list(groups = 'two')))
  # As the data say it, from JSON.
  info <- list(columns = list(g = list(class = 'categorical', levels = c('a', 'b'))))
  expect_error(mieco_check('plot_ternary', list(groups = 'g'), info), 'exactly 3 levels')
})


#------------------------------------------------------------------------------
# Item 14: choices that are in the result drawn (`choices_in`).
#------------------------------------------------------------------------------
local({
  arg_of <- function (plot, kind, nm) Filter(function (p) p$name == nm, mieco_schema(plot)$kinds[[kind]]$args)[[1]]
  expect_identical(arg_of('plot_dotchart', 'simper', 'pairs')$choices_in, 'pair')
  expect_identical(arg_of('plot_box', 'alpha_test', 'metric')$choices_in, 'metric')
  expect_identical(arg_of('plot_volcano', 'deseq2', 'covariate')$choices_in, 'covariate')

  s <- simper(rc_rare, groups = rc_meta$site, permutations = 0)
  pairs <- unique(as.data.frame(s)$pair)
  expect_identical(length(pairs), 3L)
  grDevices::pdf(NULL)
  expect_silent(plot_dotchart(s, pairs = pairs[2]))
  grDevices::dev.off()

  # Every choices_in names a column of the kind's table, in its probe.
  source('schema_probes.r', local = TRUE)
  fx <- schema_fixtures()
  fx_res <- lapply(SCHEMA_PROBES, function (cl) tryCatch(suppressWarnings(eval(cl, fx)), error = function (e) NULL))
  checked <- 0L
  for (k in names(CHOICES_IN)) {
    for (nm in names(CHOICES_IN[[k]])) {
      col <- CHOICES_IN[[k]][[nm]]
      res <- Filter(function (r) is_mieco(r) && k %in% mieco_kind(r), fx_res)
      if (!length(res)) next
      expect_true(col %in% names(as.data.frame(res[[1]])), info = paste(k, nm))
      checked <- checked + 1L
    }
  }
  expect_true(checked >= 15L, info = paste(checked, 'checked'))

  # Every choices_attr names a list attribute of the kind's probe result,
  # whose names are among the argument's choices.
  checked <- 0L
  for (k in names(CHOICES_ATTR)) {
    for (nm in names(CHOICES_ATTR[[k]])) {
      res <- Filter(function (r) is_mieco(r) && k %in% mieco_kind(r), fx_res)
      expect_true(length(res) > 0L, info = paste(k, nm))
      if (!length(res)) next
      a  <- attr(res[[1]], CHOICES_ATTR[[k]][[nm]], exact = TRUE)
      sp <- Filter(function (p) p$name == nm, mieco_schema(paste0('plot_', mieco_plots(res[[1]])[[1]]))$kinds[[k]]$args)[[1]]
      expect_identical(sp$choices_attr, CHOICES_ATTR[[k]][[nm]], info = paste(k, nm))
      expect_true(is.list(a) && length(a) > 0L && all(names(a) %in% sp$choices), info = paste(k, nm))
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 1L)
})


#------------------------------------------------------------------------------
# Item 15: beta_partition()'s scatter plot takes `groups` as a column of
# `data`.
#------------------------------------------------------------------------------
local({
  bp <- beta_partition(rc_rare)
  grDevices::pdf(NULL)
  expect_silent(plot_scatter(bp, groups = 'site', data = rc_meta))
  expect_silent(plot_scatter(bp, groups = rc_meta$site))
  grDevices::dev.off()
  expect_true('data' %in% vapply(mieco_schema('plot_scatter')$kinds$beta_partition$args, `[[`, '', 'name'))
})


#------------------------------------------------------------------------------
# Item 16: every argument that takes NULL says what NULL does.
#------------------------------------------------------------------------------
local({
  s   <- mieco_schema()
  bad <- character(0)
  for (e in s) {
    ps <- e$params
    for (k in names(e$kinds)) ps <- c(ps, e$kinds[[k]]$args)
    for (p in ps)
      if (!is.null(p$null) && (identical(p$null, 'Allowed.') || grepl('^(Default:? *)?`?NULL`?\\.?$', p$null)))
        bad <- c(bad, paste0(e$fn, '$', p$name))
  }
  expect_identical(unique(bad), character(0), info = paste(unique(bad), collapse = ', '))
  crit <- Filter(function (p) p$name == 'criterion', s$random_forest$params)[[1]]$auto
  expect_true(grepl("'gini'` for classes", crit, fixed = TRUE))
  hm <- Filter(function (p) p$name == 'parameter', s$plot_heatmap$kinds$da_sensitivity$args)[[1]]$null
  expect_false(identical(hm, 'Allowed.'))
})


#------------------------------------------------------------------------------
# Item 17: a wrapper's arguments are checked against the method chosen.
#------------------------------------------------------------------------------
local({
  meta <- rc_meta
  meta$subj <- rep(sprintf('p%d', 1:10), 3)
  chk <- function (...) mieco_check(..., data = meta)
  expect_error(chk('da_test', list(test = 'da_wilcoxon', groups = 'sex', given = 'ph')),
               '`da_wilcoxon` takes one variable, `groups`, and no `given`', class = 'mieco_input_error')
  expect_silent(chk('da_test', list(test = 'da_lm', groups = 'sex', given = 'ph')))
  expect_error(chk('da_test', list(test = 'deseq2', formula = '~ sex + (1 | subj)')), 'takes no random effects')
  expect_silent(chk('da_test', list(test = 'linda', formula = '~ sex + (1 | subj)')))
  expect_error(chk('da_test', list(test = 'linda', formula = '~ sex + (ph | subj)')), 'random intercept')
  expect_silent(chk('da_test', list(test = 'da_lm', formula = '~ sex + (ph | subj)')))
  expect_silent(chk('da_test', list(test = 'da_wilcoxon', formula = '~ sex')))
  expect_error(chk('da_test', list(test = 'da_wilcoxon', formula = '~ sex + ph')), 'one variable only')
  expect_error(chk('dist_test', list(test = 'anosim', groups = c('sex', 'site'))), 'not several')
  expect_error(chk('dist_ord', list(method = 'pcoa', groups = 'sex')), 'takes no `groups`')
  # As the functions do.
  expect_error(da_test(rc_counts, 'da_wilcoxon', 'sex', meta, given = 'ph'), class = 'mieco_input_error')
})


#------------------------------------------------------------------------------
# Item 18: da_sensitivity()'s `...` takes several values, or TRUE, for the
# settings the method chosen can vary, and one value for the others.
#------------------------------------------------------------------------------
local({
  expect_error(mieco_check('da_sensitivity', list(test = 'deseq2', pseudocount = TRUE)),
               'has no argument `pseudocount`', class = 'mieco_input_error')
  expect_error(mieco_check('da_sensitivity', list(test = 'edger', zeros = TRUE)), 'has no argument `zeros`')
  expect_silent(mieco_check('da_sensitivity', list(test = 'limma', groups = 'g', zeros = TRUE)))
  expect_silent(mieco_check('da_sensitivity', list(test = 'limma', groups = 'g', zeros = c('mult', 'gbm'))))
  expect_silent(mieco_check('da_sensitivity', list(test = 'deseq2', groups = 'g', norm = c('tmm', 'css'))))
  expect_silent(mieco_check('da_sensitivity', list(test = 'dirmult_ttest', groups = 'g', scale_sd = c(0, 1))))
  expect_error(mieco_check('da_sensitivity', list(test = 'da_ttest', groups = 'g', alpha = c(0.05, 0.1))), 'at most 1 value')
  expect_error(mieco_check('da_test', list(test = 'limma', zeros = c('mult', 'gbm'))), 'at most 1 value')
  # `zeros` and the pseudocount: alternatives, in the methods' rules.
  expect_error(mieco_check('da_ttest', list(groups = 'sex', zeros = 'mult', pseudocount = 1), data = rc_meta), '`pseudocount`')
  expect_silent(mieco_check('da_ttest', list(groups = 'sex', zeros = 'mult'), data = rc_meta))
  f  <- list_da_tests('func')
  both <- names(f)[vapply(f, function (x) all(c('pseudocount', 'zeros') %in% names(formals(x))), logical(1))]
  expect_identical(sort(DA_PSEUDOCOUNT_ZEROS), sort(both))
})


#------------------------------------------------------------------------------
# Item 19: a choice whose default is NULL describes NULL, which a form
# offers as one more option.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'test', mieco_schema('alpha_power')$params)[[1]]
  expect_identical(p$default, 'auto')
  expect_true(is.character(p$auto) && grepl('t-test for two groups', p$auto, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 20: assoc_network_compare()'s counts go to the networks' method.
#------------------------------------------------------------------------------
local({
  p <- Filter(function (p) p$name == 'counts', mieco_schema('assoc_network_compare')$params)[[1]]
  expect_true(grepl('association method', p$note, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 21: varpart()'s sets, and feature groups by rank, from a form.
#------------------------------------------------------------------------------
local({
  meta <- rc_meta
  meta$x <- seq_len(30) %% 7
  v1 <- varpart(bray(rc_rare), sets = list(site = 'site', space = c('ph', 'x')), data = meta, permutations = 9)
  v2 <- varpart(bray(rc_rare), site = ~ site, space = ~ ph + x, data = meta, permutations = 9)
  expect_equal(as.data.frame(v1), as.data.frame(v2))
  expect_error(varpart(bray(rc_rare), ~ site, sets = list(a = 'site', b = 'ph'), data = meta), 'not both')
  expect_error(varpart(bray(rc_rare), sets = list('site', 'ph'), data = meta), 'must name every set')
  expect_silent(mieco_check('varpart', list(sets = list(site = 'site', space = c('ph', 'x'))), meta))
  expect_error(mieco_check('varpart', list(sets = list(site = 'site', space = 'nope')), meta), 'no column "nope"')
  expect_error(mieco_check('varpart', list(sets = list(site = 'site')), meta), 'from 2 to 4 sets')
  p <- Filter(function (p) p$name == 'sets', mieco_schema('varpart')$params)[[1]]
  expect_identical(p$type, 'column_sets')
  expect_false(isTRUE(p$r_only))

  for (fn in c('plot_composition', 'plot_abundance', 'count_rollup')) {
    p <- Filter(function (p) p$name == 'feature_groups', mieco_schema(fn)$params)[[1]]
    expect_identical(p$type, 'rank', info = fn)
    expect_false(isTRUE(p$r_only), info = fn)
  }
  expect_silent(mieco_check('plot_composition', list(feature_groups = 'phylum'), list(ranks = c('Kingdom', 'Phylum'))))
  expect_error(mieco_check('plot_composition', list(feature_groups = 'Order'), list(ranks = c('Kingdom', 'Phylum'))),
               'one of the ranks')
  if (requireNamespace('rbiom', quietly = TRUE)) {
    b  <- rbiom::hmp50
    ph <- count_rollup(b, 'Phylum')
    tx <- b$taxonomy
    expect_identical(sort(colnames(ph)), sort(unique(c(stats::na.omit(as.character(tx$Phylum)),
                                                       if (anyNA(tx$Phylum)) 'Unassigned'))))
    expect_error(count_rollup(b, 'Kingdomx'), 'must name a rank')
    expect_error(count_rollup(rc_counts, 'Phylum'), class = 'mieco_input_error')
  }
})


#------------------------------------------------------------------------------
# Item 22: a sample the C code refuses is named, not numbered.
#------------------------------------------------------------------------------
local({
  cz <- rc_counts
  cz[12, ] <- 0L
  for (t in c('edger', 'limma_voom', 'edger_exact', 'edger_lrt')) {
    e <- tryCatch(suppressWarnings(da_test(cz, t, 'sex', rc_meta)), error = identity)
    expect_inherits(e, 'mieco_input_error', info = t)
    expect_true(grepl('^Sample "S12" has no counts', conditionMessage(e)), info = t)
    expect_identical(e$samples, 'S12', info = t)
  }
  # Size factors (DESeq2's, CSS) already named it: now an input error too.
  e <- tryCatch(suppressWarnings(da_test(cz, 'deseq2', 'site', rc_meta)), error = identity)
  expect_inherits(e, 'mieco_input_error')
  expect_identical(e$samples, 'S12')
  # Other errors pass through unchanged.
  e <- tryCatch(c_sample_error(stop('Something else'), 'S1'), error = identity)
  expect_identical(conditionMessage(e), 'Something else')
  expect_false(inherits(e, 'mieco_input_error'))
  e <- tryCatch(c_sample_error(stop('Sample 3 has no counts'), c('a', 'b')), error = identity)
  expect_identical(conditionMessage(e), 'Sample 3 has no counts')
})


#------------------------------------------------------------------------------
# Item 23: the pseudocount "auto" chose is said plainly, in a message
# classed with its value.
#------------------------------------------------------------------------------
local({
  z <- rc_counts
  z[1, 1] <- 0L
  w <- tryCatch(aitchison(z), mieco_auto = identity)
  expect_inherits(w, 'message')
  expect_identical(w[c('fn', 'arg', 'value')], list(fn = 'aitchison', arg = 'pseudocount', value = min(z[z > 0]) / 2))
  m <- conditionMessage(w)
  expect_identical(m, 'pseudocount = 0.5: half the smallest value above zero.')
  expect_silent(aitchison(z, pseudocount = 1))
})


#------------------------------------------------------------------------------
# Item 24: plots show model terms as "variable = level", not R's
# backticked coefficient names; the tables keep R's names.
#------------------------------------------------------------------------------
local({
  expect_identical(
    term_label(c('`Body Site`Saliva', '`Body Site`', '`Body Site`Saliva:SexMale',
                 'SexMale:`Body Site`Stool', '`a b`:`c d`', '(Intercept)', NA)),
    c('Body Site = Saliva', 'Body Site', 'Body Site = Saliva:SexMale',
      'SexMale:Body Site = Stool', 'a b:c d', '(Intercept)', NA) )

  drawn <- function (expr) {
    grDevices::pdf(NULL)
    grDevices::dev.control('enable')
    on.exit(grDevices::dev.off())
    suppressMessages(expr)
    s <- character()
    walk <- function (z) {
      if (is.character(z)) s <<- c(s, z)
      else if (is.list(z)) for (e in z) walk(e)
    }
    walk(grDevices::recordPlot()[[1]])
    unique(s)
  }

  meta <- rc_meta
  meta[['body site']] <- meta$site
  f <- ~ `body site` + sex
  x <- suppressWarnings(da_lm(rc_rare, f, meta))
  expect_true(any(grepl('`body site`', x$covariate)))   # the table keeps R's names
  for (ty in c('volcano', 'effect', 'forest', 'rank')) {
    s <- drawn(plot(x, type = ty))
    expect_false(any(grepl('`', s)), info = ty)
    expect_true(any(grepl('^body site = oral: ', s)), info = ty)
  }

  o <- count_ord(rc_rare, 'rda', formula = f, data = meta)
  s <- drawn(plot(o))
  expect_false(any(grepl('`', s)))
  expect_true(all(c('body site = gut', 'body site = oral', 'sex = F', 'sex = M') %in% s))
  # A factor level's arrow is left out when its centroid is drawn.
  a <- ord_plot_biplot(attr(o, 'biplot'), 1:2, attr(o, 'centroids'))
  expect_identical(nrow(a), 0L)                      # both terms are factors
  expect_true(any(grepl('`body site`', rownames(attr(o, 'biplot')))))
  s <- drawn(plot(o, groups = 'body site', data = meta))
  expect_true(all(c('gut', 'oral', 'skin') %in% s))
})


#------------------------------------------------------------------------------
# Item 25: the schema refuses mirkat with more than 2 groups, and
# mantel_regression with no formula.
#------------------------------------------------------------------------------
local({
  d <- schema_data(rc_meta)
  expect_error(mieco_check('mirkat', list(groups = 'site'), rc_meta), 'at most 2')
  expect_silent(mieco_check('mirkat', list(groups = 'sex'), rc_meta))
  expect_error(mieco_check('dist_test', list(test = 'mirkat', groups = 'site'), rc_meta), 'at most 2')
  expect_silent(mieco_check('dist_test', list(test = 'permanova', groups = 'site'), rc_meta))
  # `...` (more distances) is R-only, so mieco_check() can't know whether
  # the R side gives it: the rule is in the schema, and the function
  # refuses a call with neither.
  r <- Filter(function (r) identical(r$any_of, c('...', 'formula')), mieco_schema('mantel_regression')$rules)
  expect_identical(length(r), 1L)
  expect_silent(mieco_check('mantel_regression', list(formula = '~ ph'), rc_meta))
  expect_error(mantel_regression(bray(rc_rare)), 'formula', class = 'mieco_input_error')
})


#------------------------------------------------------------------------------
# Item 26: sourcetracker() leaves out sinks shallower than `sink_depth`,
# with a warning.
#------------------------------------------------------------------------------
local({
  src <- c(rep(c('gut', 'skin'), each = 10), rep(NA, 10))
  d   <- sort(rowSums(rc_counts)[21:30])
  sd  <- as.integer(d[[3]])               # two sinks are shallower
  low <- names(d)[1:2]
  w <- tryCatch(sourcetracker(rc_counts, src, depth = NULL, sink_depth = sd, n_restarts = 2L, n_burnin = 5L), warning = identity)
  expect_inherits(w, 'mieco_sinks_dropped')
  expect_identical(sort(w$samples), sort(low))
  x <- suppressWarnings(sourcetracker(rc_counts, src, depth = NULL, sink_depth = sd, n_restarts = 2L, n_burnin = 5L))
  expect_identical(sort(rownames(x)), sort(setdiff(rownames(rc_counts)[21:30], low)))
  expect_error(
    sourcetracker(rc_counts, src, depth = NULL, sink_depth = max(d) + 1L),
    'Every sink has fewer than', class = 'mieco_input_error' )
})


#------------------------------------------------------------------------------
# Items 27-35: plot layout at about 800 x 600 pixels. Each plot is drawn
# on a 800 x 600 PNG at 96 dpi (8.33 x 6.25 inches); `dl` is its display
# list, for what was drawn and where.
#------------------------------------------------------------------------------
rc_png <- function (expr, res = 96) {
  f <- tempfile(fileext = '.png')
  grDevices::png(f, width = 800, height = 600, res = res)
  on.exit({ grDevices::dev.off(); unlink(f) })
  grDevices::dev.control('enable')
  val <- suppressMessages(expr)
  list(val = val, mai = graphics::par('mai'), usr = graphics::par('usr'),
       dl = grDevices::recordPlot()[[1]])
}
rc_strings <- function (dl) {
  s <- character()
  walk <- function (z) {
    if (is.character(z)) s <<- c(s, z)
    else if (is.list(z)) for (e in z) walk(e)
  }
  walk(dl)
  unique(s)
}
# The display list's calls (their argument lists) whose first argument is a
# string matching `pattern`.
rc_calls_with <- function (dl, pattern) {
  Filter(function (e) {
    a <- e[[2]]
    is.list(a) && length(a) >= 2 && is.character(a[[2]]) && any(grepl(pattern, a[[2]]))
  }, dl)
}


# Item 27: the y-axis title is clear of the tick labels; the margin is
# sized to the ticks axis() draws, not pretty()'s.
local({
  a <- alpha_div(rc_rare, 'shannon')
  t <- alpha_test(a, 'kruskal', 'site', rc_meta)
  p <- rc_png({
    plot_box(t)
    ticks <- graphics::axTicks(2)
    list(tick_w = max(graphics::strwidth(format(ticks, trim = TRUE), 'inches', cex = graphics::par('cex.axis'))),
         line_h = graphics::par('csi'))
  })
  # Room for the tick labels, and a line of text for the axis title.
  expect_true(p$mai[[2]] > p$val$tick_w + p$val$line_h)
  grDevices::pdf(NULL)
  w_axis   <- graphics::strwidth('0.0', 'inches')
  expect_true(plot_tick_w(c(0.04, 3.59)) >= w_axis)
  grDevices::dev.off()
})


# Item 28: a long title wraps onto as few lines as fit.
local({
  dm <- bray(rc_rare)
  x  <- dist_test(dm, 'permanova', 'site', rc_meta, permutations = 99, seed = 1)
  p  <- rc_png({
    graphics::plot.new()
    list(title = plot_fit_title(test_title(x)),
         need  = ceiling(graphics::strwidth(test_title(x), 'inches', cex = graphics::par('cex.main'),
                                            font = graphics::par('font.main')) / plot_title_w()))
  })
  expect_identical(plot_n_lines(p$val$title), as.integer(p$val$need))
  expect_true(plot_n_lines(p$val$title) <= 2L)
})


# Item 29: simper's chart is fitted to the figure when neither `n_taxa`
# nor `pairs` is given.
local({
  meta <- rc_meta
  meta$grp5 <- rep(letters[1:5], 6)
  s  <- simper(rc_rare, 'grp5', meta, permutations = 0)
  p  <- rc_png(plot_dotchart(s))
  st <- rc_strings(p$dl)
  expect_true(any(grepl('^First [0-9]+ of 10 pairs shown', st)))
  n_shown <- sum(grepl('^[a-e]-[a-e] \\(', st))
  expect_true(n_shown >= 1L && n_shown < 10L)
  # A tall figure has room for every pair.
  f <- tempfile(fileext = '.png')
  grDevices::png(f, width = 800, height = 3000, res = 96)
  expect_identical(simper_plot_fit(table(s$pair), 10)$n_pairs, 10L)
  grDevices::dev.off(); unlink(f)
  # Given `pairs` or `n_taxa`: drawn as asked.
  p <- rc_png(plot_dotchart(s, n_taxa = 10))
  expect_false(any(grepl('pairs shown', rc_strings(p$dl))))
})


# Item 30: centroid labels don't cover each other.
local({
  p <- rc_png({
    graphics::plot(0:1, 0:1, type = 'n')
    plot_spread_labels(c(0.5, 0.5, 0.52, 0.2), c(0.5, 0.5, 0.51, 0.2), c('Saliva', 'Buccal mucosa', 'Stool', 'Gut'), col = 'black')
  })
  # The labels' boxes (inches on the PNG) don't overlap.
  b <- p$val$boxes
  for (i in 1:3) for (j in (i + 1):4)
    expect_false(b[i, 1] < b[j, 2] && b[j, 1] < b[i, 2] && b[i, 3] < b[j, 4] && b[j, 3] < b[i, 4],
                 info = paste(i, j))

  o  <- pcoa(bray(rc_rare))
  ef <- envfit(o, rc_meta[, c('site', 'sex', 'ph')], permutations = 0)
  expect_silent(rc_png(plot(ef)))
})


# Item 31: the ternary plot's bottom vertex labels are below the triangle
# and clear of it.
local({
  x <- rc_counts[, 1:3]
  p <- rc_png({
    graphics::plot(c(-0.1, 1.1), c(-0.11, 0.94), type = 'n', asp = 1)
    tp_vertex_at(c('Firmicutes', 'Actinobacteria', 'Bacteroidetes'))
  })
  va <- p$val
  expect_true(all(va$y[1:2] + va$h / 2 < 0))            # tops below the baseline
  expect_true(va$x[[1]] < 0 && va$x[[2]] > 1)          # moved outward
  expect_true(va$y[[3]] - va$h / 2 > sqrt(3) / 2)      # the top one above the apex
  expect_silent(rc_png(plot_ternary(x, parts = list(1, 2, 3))))
})


# Item 32: a heatmap of hundreds of features names none, and says so.
local({
  set.seed(3)
  big <- matrix(stats::rpois(40 * 300, 20), 40, 300, dimnames = list(NULL, sprintf('F%03d', 1:300)))
  fa  <- rho_p(big)
  p   <- rc_png(plot_heatmap(fa))
  st  <- rc_strings(p$dl)
  expect_true(any(grepl('too many to name', st)))
  expect_false(any(st %in% colnames(big)))
  # A sample-sized matrix keeps its names.
  p <- rc_png(plot_heatmap(bray(rc_rare)))
  expect_true(all(rownames(rc_rare) %in% rc_strings(p$dl)))
  expect_false(plot_rows_fit(300, len = 5))
  expect_true(plot_rows_fit(40, len = 5))
})


# Item 33: networks leave out features without edges by default; the
# legend's lines are as wide as the edges.
local({
  s   <- sparcc(rc_rare[, 1:20], n_draws = 5, seed = 1)
  net <- assoc_network(s, threshold = 0.3)
  lone <- setdiff(net$nodes$feature, c(net$edges$from, net$edges$to))
  expect_false(formals(plot_mieco_network)$isolated)
  p  <- rc_png(plot_network(net))
  st <- rc_strings(p$dl)
  if (length(lone)) {
    expect_false(any(lone %in% st))
    expect_true(any(grepl(sprintf('%d features? without edges not shown', length(lone)), st)))
    p2 <- rc_png(plot_network(net, isolated = TRUE))
    expect_true(all(lone %in% rc_strings(p2$dl)))
  }
  expect_identical(formals(plot_legend)$lwd, 1)
  src <- paste(deparse(body(plot_mieco_network)), collapse = ' ')
  expect_true(grepl('lwd = 2.5', src, fixed = TRUE))
})


# Item 34: the title over side-by-side panels starts at the first panel's
# left edge, not the figure's.
local({
  s   <- sparcc(rc_rare[, 1:20], n_draws = 5, seed = 1)
  net <- assoc_network(s, threshold = 0.3)
  rb  <- assoc_network_robustness(net, rc_rare[, 1:20], n_draws = 5, seed = 1)
  p   <- rc_png(plot(rb))
  tl  <- rc_calls_with(p$dl, '^Robustness')
  expect_true(length(tl) >= 1L)
  at  <- tl[[1]][[2]][[6]]                              # mtext()'s `at`
  expect_true(is.numeric(at) && at > 0.02)
})


# Item 35: assoc_pairs() has a plot: the strongest pairs as a dot chart.
local({
  s <- sparcc(rc_rare[, 1:20], n_draws = 5, seed = 1)
  a <- assoc_pairs(s, threshold = 0.2)
  expect_identical(attr(a, '.mieco')$plots, 'dotchart')
  p  <- rc_png(plot(a, n_pairs = 5))
  st <- rc_strings(p$dl)
  top <- paste(a$from[1:5], '-', a$to[1:5])
  expect_true(all(top %in% st))
  expect_false(paste(a$from[[6]], '-', a$to[[6]]) %in% st)
  expect_true(any(grepl(sprintf('^%d pairs, the 5 strongest shown$', nrow(a)), st)))
  expect_error(plot(a, n_pairs = 0), 'at least 1')
  expect_identical(MIECO_PLOTS$assoc_pairs, 'dotchart')
})


#------------------------------------------------------------------------------
# Item 36: count_rollup() orders a factor's groups by its levels (as
# documented); factor(x, levels = unique(x)) keeps the order given.
#------------------------------------------------------------------------------
local({
  x  <- matrix(1:12, 2, 6, dimnames = list(c('s1', 's2'), paste0('f', 1:6)))
  fg <- c('b', 'a', 'c', 'b', 'a', 'c')
  expect_identical(colnames(count_rollup(x, factor(fg))), c('a', 'b', 'c'))
  expect_identical(colnames(count_rollup(x, factor(fg, levels = unique(fg)))), c('b', 'a', 'c'))
  rd <- paste(unlist(lapply(rd_pages()[['count_rollup']], rd_text)), collapse = ' ')
  expect_true(grepl('levels = unique', rd, fixed = TRUE))
})


#------------------------------------------------------------------------------
# Item 37: log_ratio()'s pseudocount is "auto", none while every sum is
# positive (sums need none); balance()'s geometric means take the shared
# "auto" for any zero.
#------------------------------------------------------------------------------
local({
  expect_identical(formals(log_ratio)$pseudocount, 'auto')
  expect_identical(formals(balance)$pseudocount, 'auto')
  z <- rc_counts[, 1:6]
  z[1, 1] <- 0L                                    # a zero in one feature
  expect_silent(l <- log_ratio(z, 1:2, 3:4))
  expect_true(is.finite(l[[1]]))
  expect_equal(unname(l[[1]]), log(sum(z[1, 1:2]) / sum(z[1, 3:4])))
  expect_identical(attr(l, 'pseudocount'), 0)
  expect_message(balance(z, 1:2, 3:4), class = 'mieco_auto')
  # NULL is "auto"; a zero sum is what takes a pseudocount.
  expect_silent(log_ratio(z, 1:2, 3:4, pseudocount = NULL))
  z[1, 1:2] <- 0L
  expect_message(log_ratio(z, 1:2, 3:4), class = 'mieco_auto')
  expect_message(log_ratio(z, 1:2, 3:4, pseudocount = NULL), class = 'mieco_auto')
})
