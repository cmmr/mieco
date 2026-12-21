# (Validation tier. The build tier's tests/full/build/test-result_contract.r has the rest.)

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
