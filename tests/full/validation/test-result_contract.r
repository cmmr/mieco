# (Validation tier. The build tier's tests/full/build/test-result_contract.r has the rest.)

# What every result gives a program that builds on mieco (such as atima):
# a methods sentence with references, a title, a history that re-runs the
# call, and a table from as.data.frame(). One block per gap that atima
# reported when building its pages (the item numbers are its report's).

source('../figure_parts.r', local = TRUE)

use_schema_source('CHOICES_ATTR', 'CHOICES_IN', 'FN_RETURNS', 'KIND_RULES', 'kind_plots', 'plot_kind_args')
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
  # (split_level() takes a result out of another; its history has the
  # function that made it.)
  fns  <- setdiff(intersect(fns, getNamespaceExports('mieco')), c('methods_text', 'split_level'))
  said <- native_run('.methods_sentences', list(), list())
  rows <- unlist(lapply(setdiff(WRAPPERS$wrapper, 'normalize'), function (w) paste0(if (w == 'replace_zeros') 'replace_zeros_', list_methods(w)$id)))
  # The wrappers record the method they ran.
  left <- setdiff(fns, c(rows, said$fn, WRAPPERS$wrapper))
  expect_identical(left, character(0), info = paste(left, collapse = ', '))

  # Each key is a reference, and one that the function's help page cites.
  page_refs <- function (fn) {
    rd   <- rd_pages()[[fn]]
    tags <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    paste(vapply(rd[tags == '\\references'], rd_text, ''), collapse = ' ')
  }
  # (Of those whose references depend on the arguments, each that they can have.)
  some <- list(list(), list(coverage = 0.9, method = 'random', index = 'hurlbert', model = 'gnm', groups = 'g'),
               list(method = 'kendall', index = 'feinsinger'), list(method = 'coleman'), list(method = 'rarefaction'), list(method = 'geodesic'))
  for (i in seq_along(said$fn)) {
    fn   <- said$fn[[i]]
    keys <- if (!is.na(said$keys[[i]])) strsplit(said$keys[[i]], ' ', fixed = TRUE)[[1L]]
            else unique(unlist(lapply(some, function (a) names(methods_text(structure(1, class = 'mieco', .mieco = list(history = list(list(fn = fn, args = a))))))[-1L])))
    expect_true(all(keys %in% names(REFERENCES)), info = fn)
    txt  <- page_refs(fn)
    for (k in keys) {
      doi <- regmatches(REFERENCES[[k]], regexpr('(?<=\\\\doi\\{)[^}]+', REFERENCES[[k]], perl = TRUE))
      ok  <- if (length(doi)) grepl(doi, txt, fixed = TRUE)
             else grepl(substr(gsub('*', '', REFERENCES[[k]], fixed = TRUE), 1L, 25L), txt, fixed = TRUE)
      expect_true(ok, info = paste(fn, k))
    }
    expect_true(all(strsplit(said$show[[i]], ' ', fixed = TRUE)[[1L]] %in% names(formals(get(fn, envir = asNamespace('mieco'))))), info = fn)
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
})


#------------------------------------------------------------------------------
# Item 3: every result has a title. A default title (the method's name) is
# `auto_title` too, which plots don't use; one set by hand is used.
#------------------------------------------------------------------------------
local({
  fr  <- FN_RETURNS
  fns <- names(fr)[vapply(fr, function (r) 'mieco' %in% r$class && length(r$kind) > 0, logical(1))]
  fns <- setdiff(intersect(fns, getNamespaceExports('mieco')), c('methods_text', 'split_level', WRAPPERS$wrapper))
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
# Item 14: choices that are in the result drawn (`choices_in`).
#------------------------------------------------------------------------------
local({
  arg_of <- function (plot, kind, nm) Filter(function (p) p$name == nm, mieco_schema(plot)$kinds[[kind]]$args)[[1]]
  # The first of the kind's plots that takes the argument.
  plot_of <- function (k, nm) Find(function (p) nm %in% vapply(plot_kind_args(k, p), `[[`, '', 'name'), kind_plots(k))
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
  source('../schema_probes.r', local = TRUE)
  fx <- schema_fixtures()
  fx_res <- lapply(SCHEMA_PROBES, function (cl) tryCatch(suppressWarnings(eval(cl, fx)), error = function (e) NULL))
  checked <- 0L
  for (k in names(CHOICES_IN)) {
    for (nm in names(CHOICES_IN[[k]])) {
      col <- CHOICES_IN[[k]][[nm]]
      res <- Filter(function (r) is_mieco(r) && k %in% mieco_kind(r), fx_res)
      if (!length(res)) next
      part <- arg_of(paste0('plot_', plot_of(k, nm)), k, nm)$choices_part
      # (Its `group` is in a result made with `groups`: the build tier.)
      if (nm == 'group' && !k %in% c('icamp', 'neutral_model')) next
      # (Of the ordinations, those with loadings.)
      if (!is.null(part)) res <- Filter(function (r) part %in% result_parts(r), res)
      tab  <- if (is.null(part)) as.data.frame(res[[1]]) else as.data.frame(res[[1]], part = part)
      expect_true(col %in% names(tab), info = paste(k, nm))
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
      sp <- Filter(function (p) p$name == nm, mieco_schema(paste0('plot_', plot_of(k, nm)))$kinds[[k]]$args)[[1]]
      expect_identical(sp$choices_attr, CHOICES_ATTR[[k]][[nm]], info = paste(k, nm))
      expect_true(length(names(a)) > 0L && all(names(a) %in% (if (is.null(sp[['choices']])) names(a) else sp[['choices']])), info = paste(k, nm))
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 2L)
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
# Item 24: plots show model terms as "variable = level", not R's
# backticked coefficient names; the tables keep R's names.
#------------------------------------------------------------------------------
local({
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
  expect_identical(length(figure_marks(figure_of(o), 'constraints')), 0L)   # both terms are factors
  expect_true(any(grepl('`body site`', rownames(attr(o, 'biplot')))))
  s <- drawn(plot(o, groups = 'body site', data = meta))
  expect_true(all(c('gut', 'oral', 'skin') %in% s))
})
