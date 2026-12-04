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
