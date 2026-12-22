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


  # Every method of every wrapper can be named, and every lead's function
  # exists.
  reg <- methods_registry()
  expect_true(all(unique(reg$wrapper) %in% names(METHODS_WRAPPER_LEADS)))
  expect_true(all(WRAPPERS$wrapper %in% reg$wrapper))
  expect_true(all(names(METHODS_FNS) %in% getNamespaceExports('mieco')))
  expect_false(any(names(METHODS_FNS) %in% reg$fn))
  keys <- unique(unlist(strsplit(reg$citation, ' ', fixed = TRUE)))
  cite <- methods_cite(keys[nzchar(keys)])
  expect_false(anyNA(cite) || any(duplicated(cite)))
  expect_true(all(grepl('^[^,;()]+ [0-9]{4}[a-z]?$', cite)), info = paste(cite[!grepl('^[^,;()]+ [0-9]{4}[a-z]?$', cite)], collapse = ' | '))
  expect_identical(unname(cite[c('zhao2015', 'bray1957', 'gower1966')]),
                   c('Zhao et al. 2015', 'Bray & Curtis 1957', 'Gower 1966'))


  # Argument values as code.
  expect_identical(methods_value(NULL), 'NULL')
  expect_identical(methods_value(c(a = 1, b = 2.5)), 'c(a = 1, b = 2.5)')
  expect_identical(methods_value(c('x', NA)), "c('x', NA)")
  expect_identical(methods_value(TRUE), 'TRUE')
  expect_identical(methods_value('y ~ x'), 'y ~ x')


  # Printing wraps the paragraph and lists the references.
  out <- utils::capture.output(print(txt, width = 60))
  expect_true(all(nchar(out) <= 60 | !grepl(' ', trimws(out))))
  expect_true('References' %in% out)
  expect_false(any(grepl('.mieco', out, fixed = TRUE)))


  # Nothing to describe.
  expect_error(methods_text(ex_counts), 'no history', class = 'mieco_input_error')
  expect_error(methods_text(sqrt(shannon(ex_counts))), 'no history', class = 'mieco_input_error')
  expect_error(methods_text(ord, 'html'))

# Steps no registry or entry describes: their help page's title, else a
# generic sentence; and the internals' corners.
expect_identical(methods_sentence(list(fn = 'not_a_function', args = list()))$lead, 'A further step was run')
expect_identical(methods_title('pcoa'), 'Principal Coordinates Analysis (PCoA)')
expect_null(methods_title('not_a_function'))
expect_true(startsWith(methods_sentence(list(fn = 'plot_histogram', args = list()))$lead, 'The step "'))
old <- SCHEMA_CACHE$rd
SCHEMA_CACHE$rd <- c(old, list(zz = list(structure(list('zz'), Rd_tag = '\\name'))))
expect_null(methods_title('zz'))
SCHEMA_CACHE$rd <- old
expect_identical(methods_flatten(list(1, list(fn = 'pcoa', args = list())))[[1]]$fn, 'pcoa')
expect_identical(methods_shown('pcoa', list(), 'not_an_argument'), list())
# The two-sample tests: paired, stratified (with its method), or not.
expect_false(identical(methods_variant('alpha_wilcoxon', list(args = list(subjects = 's')), 'x'), 'x'))
expect_false(identical(methods_variant('alpha_wilcoxon', list(args = list(strata = 's', strata_method = 'nope')), 'x'), 'x'))
expect_identical(methods_variant('alpha_wilcoxon', list(args = list()), 'x'), methods_variant('alpha_wilcoxon', list(args = list(strata_method = 1)), 'x'))
# A reference without authors is cited by its key.
expect_identical(unname(methods_cite('vegan')), 'vegan')
expect_null(methods_permutations(list(fn = 'not_a_function', args = list())))
expect_null(methods_permutations(list(fn = 'varpart', args = list(chisquare = TRUE, adjusted = FALSE))))
# Printing wraps to the console's width.
expect_stdout(print(methods_text(pcoa(bray(mieco::ex_counts, cpus = 1L), cpus = 1L))), 'References')

#})
