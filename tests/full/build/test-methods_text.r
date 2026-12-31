#test_that("methods_text() describes a result's history", {

  ex_counts <- mieco::ex_counts
  meta <- data.frame(
    row.names = rownames(ex_counts),
    depth     = rowSums(ex_counts),
    grp       = rep(c('a', 'b'), length.out = nrow(ex_counts)) )

  counts <- suppressMessages(rarefy(ex_counts, seed = 2))
  depth  <- attr(counts, '.mieco')$history[[1L]]$args$depth
  dm     <- beta_div(counts, 'bray')
  ord    <- pcoa(dm)

  txt <- methods_text(ord)
  expect_true(is_mieco(txt, 'methods_text') && is.character(txt))
  expect_identical(attr(txt, '.mieco')$fn, 'methods_text')
  expect_null(attr(txt, '.mieco')$history)
  expect_identical(names(txt), c('text', 'bray1957', 'gower1966'))

  body <- txt[['text']]
  # "auto" is recorded as the depth it chose.
  expect_true(is.numeric(depth))
  expect_true(grepl(paste0('Counts were rarefied to an even sampling depth (rarefy(seed = 2, depth = ', depth, ')).'), body, fixed = TRUE))
  expect_true(grepl('measured by Bray-Curtis Dissimilarity (bray(); Bray & Curtis 1957).', body, fixed = TRUE))
  expect_true(grepl('ordinated by Principal Coordinates Analysis (pcoa(); Gower 1966).', body, fixed = TRUE))
  expect_true(grepl(paste0('mieco (version ', utils::packageVersion('mieco'), ')'), body, fixed = TRUE))
  expect_false(grepl('`', body, fixed = TRUE))

  # The steps come in the order they were run.
  at <- vapply(c('rarefy(', 'bray(', 'pcoa('), function (s) regexpr(s, body, fixed = TRUE)[[1]], 0L)
  expect_true(all(at > 0) && !is.unsorted(at))

  # References: plain text, with the DOI as a URL.
  expect_true(grepl('^Bray, J. R., & Curtis, J. T. \\(1957\\)', txt[['bray1957']]))
  expect_true(grepl('https://doi.org/10.2307/1942268', txt[['bray1957']], fixed = TRUE))
  expect_false(any(grepl('\\doi', txt, fixed = TRUE) | grepl('*', txt, fixed = TRUE)))


  # Markdown.
  md <- methods_text(ord, format = 'markdown')
  expect_true(grepl(paste0('(`rarefy(seed = 2, depth = ', depth, ')`)'), md[['text']], fixed = TRUE))
  expect_true(grepl('<https://doi.org/10.2307/1942268>', md[['bray1957']], fixed = TRUE))
  expect_true(grepl('*Ecological Monographs*', md[['bray1957']], fixed = TRUE))
  expect_identical(gsub('`', '', md[['text']], fixed = TRUE), body)


  # A test: its formula, its permutations (given or by default), and
  # several references.
  test <- permanova(dm ~ grp, meta, permutations = 199, seed = 1)
  body <- methods_text(test)[['text']]
  expect_true(grepl('permanova(dm = dm ~ grp, permutations = 199, seed = 1)', body, fixed = TRUE))
  expect_true(grepl('Anderson 2001; McArdle & Anderson 2001), with 199 permutations.', body, fixed = TRUE))

  body <- methods_text(dist_test(dm, 'permanova', 'grp', meta, seed = 1))[['text']]
  expect_true(grepl("permanova(groups = 'grp', seed = 1)", body, fixed = TRUE))
  expect_true(grepl(', with 999 permutations.', body, fixed = TRUE))


  # A second mieco input is described first, once, and named.
  m    <- mantel(dm, jaccard(counts), seed = 1)
  txt  <- methods_text(m)
  body <- txt[['text']]
  expect_true(all(c('bray1957', 'jaccard1912', 'mantel1967') %in% names(txt)))
  expect_true(grepl('with `y` from `jaccard()`, with 999 permutations.',
                    methods_text(m, 'markdown')[['text']], fixed = TRUE))
  expect_identical(lengths(regmatches(body, gregexpr('Counts were rarefied', body, fixed = TRUE))), 1L)
  expect_true(regexpr('jaccard()', body, fixed = TRUE) < regexpr('mantel(', body, fixed = TRUE))


  # normalize() names its method in `norm`; a table keeps the history.
  clr  <- normalize(ex_counts, 'clr', pseudocount = 0.5)
  txt  <- methods_text(clr)
  expect_true(grepl("Counts were transformed by .* \\(normalize\\(norm = 'clr', pseudocount = 0.5\\); Aitchison 1986\\)", txt[['text']]))
  expect_true('aitchison1986' %in% names(txt))


  # Methods without a reference are named without one.
  a    <- alpha_test(shannon(ex_counts), 'alpha_ttest', 'grp', meta)
  body <- methods_text(a)[['text']]
  expect_true(grepl('(shannon(); Shannon 1948)', body, fixed = TRUE))
  expect_true(grepl("(alpha_ttest(groups = 'grp'))", body, fixed = TRUE))

  env  <- envfit(ord, meta['depth'], seed = 1)
  body <- methods_text(env)[['text']]
  expect_true(grepl('Variables were fitted onto the ordination, with permutation tests (envfit(seed = 1); Dargie 1984), with 999 permutations.', body, fixed = TRUE))


  # Every method of every wrapper can be named, and every sentence is of a function that
  # is no such method.
  said <- native_run('.methods_sentences', list(), list())
  rows <- unlist(lapply(setdiff(WRAPPERS$wrapper, 'normalize'), function (w) paste0(if (w == 'replace_zeros') 'replace_zeros_', list_methods(w)$id)))
  expect_true(all(said$fn %in% getNamespaceExports('mieco')) && !anyDuplicated(said$fn))
  expect_false(any(said$fn %in% rows))
  of  <- function (...) methods_text(structure(1, class = 'mieco', .mieco = list(history = list(...))))
  for (fn in rows) expect_false(grepl('step', of(list(fn = fn))[[1L]], fixed = TRUE), info = fn)

  # How a text cites: every reference of a method.
  cite <- vapply(REFERENCES[!is.na(list_references(names(REFERENCES))$year)], function (r) '', '')
  keys <- unique(unlist(strsplit(unlist(lapply(WRAPPERS$wrapper, function (w) list_methods(w)$citation)), ' ', fixed = TRUE)))
  expect_true(all(keys %in% names(REFERENCES)))
  expect_true(all(keys %in% names(cite)))
  expect_true(grepl('; Zhao et al. 2015)', of(list(fn = 'mirkat'))[[1L]], fixed = TRUE))
  # Two that would read the same have their keys' letters.
  both <- of(list(fn = 'coda_lasso'), list(fn = 'umap'), list(fn = 'beta_nti'), list(fn = 'phylo_signal'))
  expect_false(grepl('2012[a-z]?; Stegen et al. 2012;', both[[1L]]))


  # Printing wraps the paragraph and lists the references.
  out <- utils::capture.output(print(txt, width = 60))
  expect_true(all(nchar(out) <= 60 | !grepl(' ', trimws(out))))
  expect_true('References' %in% out)
  expect_false(any(grepl('.mieco', out, fixed = TRUE)))


  # Nothing to describe.
  expect_error(methods_text(ex_counts), 'no history', class = 'mieco_input_error')
  expect_error(methods_text(sqrt(shannon(ex_counts))), 'no history', class = 'mieco_input_error')
  expect_error(methods_text(ord, 'html'), "`format` must be one of 'text', 'markdown'.", fixed = TRUE, class = 'mieco_input_error')

# Steps no registry or entry describes: their help page's title, else a
# generic sentence; and corners of a step.
of    <- function (...) methods_text(structure(1, class = 'mieco', .mieco = list(history = list(...))))[['text']]
first <- function (...) sub(' ?Analyses were run with .*', '', of(...))
expect_identical(first(list(fn = 'not_a_function')), 'A further step was run (not_a_function()).')
expect_identical(first(list(fn = 'subject_summary')), 'The step "One Number per Subject" was run (subject_summary()).')
expect_identical(first(1, list(fn = 'pcoa')), 'Samples were ordinated by Principal Coordinates Analysis (pcoa(); Gower 1966).')
args <- function (...) sub('^.*?\\(not_a_function(.*)\\)[.]$', '\\1', first(list(fn = 'not_a_function', args = list(...))))
expect_identical(args(a = NULL, b = c(a = 1, b = 2.5), c = c('x', NA), d = TRUE, e = 'y ~ x', f = list('p q' = 1L, 'z')),
                 "(a = NULL, b = c(a = 1, b = 2.5), c = c('x', NA), d = TRUE, e = y ~ x, f = list(`p q` = 1, `` = 'z'))")
# The two-sample tests: paired, stratified (with its method), or not.
expect_true(startsWith(first(list(fn = 'alpha_wilcoxon', omitted = 'subjects')), 'Alpha diversity was tested by Wilcoxon Signed-Rank Test ('))
expect_true(startsWith(first(list(fn = 'da_wilcoxon', args = list(strata = 's', strata_method = 'van_elteren'))), 'Differential abundance of the features was tested by van Elteren Test ('))
expect_true(startsWith(first(list(fn = 'da_ttest', args = list(strata_method = 1))), 'Differential abundance of the features was tested by Welch t-test ('))
# A test of the values of a function that are no diversity names them.
expect_true(startsWith(sub('.*[.] ', '', first(list(fn = 'dysbiosis_score'), list(fn = 'alpha_kruskal'))), 'Dysbiosis Score was tested by'))
for (fn in c('alpha_div_rarefied', 'shannon', 'pcoa')) expect_true(grepl('Alpha diversity was tested by', first(list(fn = fn), list(fn = 'alpha_kruskal')), fixed = TRUE), info = fn)
expect_false(grepl('permutations', first(list(fn = 'varpart', args = list(chisquare = TRUE, adjusted = FALSE)))))
expect_true(grepl(', with 1000 permutations.', first(list(fn = 'varpart', args = list(chisquare = TRUE))), fixed = TRUE))
expect_true(grepl('an input from bray()', first(list(fn = 'mantel_regression', inputs = list(..1 = list(list(fn = 'bray'))))), fixed = TRUE))
expect_true(all(c('levins1968', 'hurlbert1978') %in% names(methods_text(structure(1, class = 'mieco', .mieco = list(history = list(list(fn = 'niche_breadth', args = list(index = c('levins', 'hurlbert'))))))))))
# What only R has.
expect_error(methods_text(read_moxi(system.file('extdata', 'example.moxi', package = 'mieco'))), 'is a moxi object', class = 'mieco_input_error')

# What the R code said of 1,344 histories, before the function became the core's
# (data-raw/expected/methods_text.r).
ref <- readRDS(file.path('..', 'expected', 'methods_text.rds'))
bad <- which(!vapply(seq_along(ref$history), function (i) {
  x <- structure(1, class = 'mieco', .mieco = list(history = ref$history[[i]]))
  v <- methods_text(x)
  w <- methods_text(x, 'markdown')
  identical(names(v)[-1L], ref$keys[[i]]) && identical(sub(' ?Analyses were run with .*$', '', v[[1L]]), ref$text[[i]]) && identical(sub(' ?Analyses were run with .*$', '', w[[1L]]), ref$markdown[[i]])
}, NA))
expect_identical(bad, integer(0), info = if (length(bad)) paste(ref$text[[bad[[1L]]]], '\n', first(ref$history[[bad[[1L]]]][[1L]])))

# Printing wraps to the console's width.
expect_stdout(print(methods_text(pcoa(bray(mieco::ex_counts, cpus = 1L), cpus = 1L))), 'References')

#})
