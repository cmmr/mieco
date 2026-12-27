# (Build tier. The validation tier's tests/full/validation/test-mieco_schema.r has the rest.)

#test_that("mieco_schema() can't drift from the code", {

  # plans/fn_schema.md, "The schema can't drift from the code". Every test
  # below fails with the function and argument named, so that a change to
  # an export, a formal, a default, a choice or a limit that the schema
  # doesn't know is caught here. The plot_*() functions' entries list, per
  # kind of result, the arguments of that kind's drawing function,
  # plot_mieco_<kind>(); they are checked the same way.

  ns      <- asNamespace('mieco')

  exps    <- sort(getNamespaceExports(ns))
  routers <- paste0('plot_', setdiff(PLOT_NAMES, 'tree'))
  use_schema_source('FN_RETURNS', 'PLOT_PAGES', 'plot_kinds')
  kinds   <- plot_kinds()
  expect_true(all(routers %in% exps))
  expect_true(all(paste0('plot_', PLOT_NAMES) %in% exps))

  expect_identical(sort(names(FN_RETURNS)), sort(setdiff(exps, routers)), info = 'FN_RETURNS covers the exports')

  # Every kind's plots are plot_*() functions, whose entries list the kind;
  # every kind's page exists and describes its arguments.
  expect_true(all(names(PLOT_PAGES) %in% kinds))

  # The maths of the help pages, as text.
  expect_identical(latex_plain('samples \\times features'), paste0('samples ', intToUtf8(0xd7), ' features'))
  expect_identical(latex_plain('|r| \\ge t'), paste0('|r| ', intToUtf8(0x2265), ' t'))
  expect_identical(latex_plain('\\lambda_{\\max}'), paste0(intToUtf8(0x3bb), '_max'))
  expect_identical(latex_plain('(50 / G)^{1/3}'), '(50 / G)^(1/3)')
  expect_identical(latex_plain('\\sqrt{n_g / (n_g - 1)}'), paste0(intToUtf8(0x221a), '(n_g / (n_g - 1))'))
  expect_identical(latex_plain('\\sqrt{\\tau_{ij}}'), paste0(intToUtf8(0x221a), '(', intToUtf8(0x3c4), '_ij)'))
  expect_identical(latex_plain('|\\textrm{RC}_{\\textrm{bray}}|'), '|RC_bray|')
  expect_identical(latex_plain('\\mathrm{log2\\_fc} \\pm z\\,\\mathrm{lfc\\_se}'),
                   paste0('log2_fc ', intToUtf8(0xb1), ' z lfc_se'))
  expect_identical(latex_plain('\\lceil \\log_2 N + 1 \\rceil'), paste0(intToUtf8(0x2308), ' log_2 N + 1 ', intToUtf8(0x2309)))
  expect_identical(latex_plain('\\|\\beta\\|_2^2'), paste0(intToUtf8(0x2016), intToUtf8(0x3b2), intToUtf8(0x2016), '_2^2'))
  expect_identical(latex_plain('\\foo{x}'), 'foox')


  # 4. Every function's probe call (schema_probes.r) runs, and returns what
  # FN_RETURNS says: its class, its kinds, and plots among those listed.

  source('../schema_probes.r', local = TRUE)
  expect_identical(sort(names(SCHEMA_PROBES)), sort(setdiff(exps, routers)))

  grDevices::pdf(NULL)
  grDevices::dev.off()
  e <- mieco_schema('da_test')$params[[2]]
  expect_identical(e$name, 'test')
  expect_identical(e$from, 'da_tests')
  expect_identical(vapply(e$choices, `[[`, '', 'id'), list_da_tests('id'))
  expect_true(all(c('design', 'effect', 'zero_free_ok', 'fn') %in% names(e$choices[[1]])))


  # 7. The validators read their limits from the specs.

  expect_error(pcoa(bray(mieco::ex_counts), n_axes = 0), class = 'mieco_input_error')
  expect_error(rarefy(mieco::ex_counts, depth = 10, seed = 2^31), 'between -2147483647 and 2147483647')
  expect_error(alpha_div(mieco::ex_counts, 'hill', q = -1), 'at least 0')
  expect_error(bwpd(mieco::ex_counts, mieco::ex_tree, theta = 2), 'between 0 and 1')
  expect_error(mieco_schema('plot.mieco'), class = 'mieco_input_error')
  expect_error(mieco_schema('plot.mieco_ord'), class = 'mieco_input_error')

  grDevices::pdf(NULL)

  grDevices::dev.off()

  # The messages.
  expect_error(mieco_check('rarefy', list(depth = 10, coverage = 0.9)),
               '`coverage` can\'t be given when `depth` is given', class = 'mieco_input_error')
  expect_error(mieco_check('deseq2', list(groups = 'g', alternative = 'equivalence')),
               '`lfc_threshold` must be greater than 0 when `alternative` is "equivalence"')
  expect_error(mieco_check('maaslin3', list(groups = 'g', norm = 'rclr')),
               '`norm` can\'t be "rclr" when `warn_prevalence` is TRUE')
  expect_error(mieco_check('permanova', list()), 'Give exactly one of: `groups`, `formula`')
  expect_error(mieco_check('alpha_lm', list(groups = 'g', alternative = 'less')),
               'Give at least one of: `by` is "onedf", `pairwise` is TRUE, `at`, `trend` when `alternative` is not "two.sided"')
  expect_silent(mieco_check('alpha_lm', list(groups = 'g', alternative = 'less', by = 'onedf')))
  # A rule on an R-only argument is left to the function.
  expect_silent(mieco_check('mpd', list()))

#})


# An ordination plot's `target` and `scaling` are listed for the methods that
# use them, and the plots do (the validation tier's test-schema_needs.r
# tries every method).
args <- mieco_schema('plot_scatter')$kinds$ord$args
args <- stats::setNames(args, vapply(args, `[[`, '', 'name'))
expect_identical(sort(args$scaling$methods), c('ca', 'cca', 'pca', 'rda', 'rpca', 'rpca_phylo'))
expect_identical(args$target$methods, 'procrustes')
drawn <- function (expr) {
  f <- tempfile(fileext = '.pdf')
  grDevices::pdf(f, compress = FALSE)
  on.exit(unlink(f))
  force(expr)
  grDevices::dev.off()
  length(readLines(f, warn = FALSE))
}
d  <- bray(mieco::ex_counts)
pr <- procrustes(pcoa(d, cpus = 1), pcoa(jaccard(mieco::ex_counts), cpus = 1), cpus = 1)
expect_identical(attr(pr, 'method'), 'procrustes')
expect_true(drawn(plot_scatter(pr, target = FALSE)) < drawn(plot_scatter(pr)))
expect_true(mieco_check('plot_scatter', list(target = FALSE), kind = pr)$target == FALSE)

# The parts of a function's own results, not of every result of their kind
# (test-probes.r compares them with each probe's result).
expect_identical(mieco_schema('pcoa')$returns$parts, c('scores', 'axes', 'levels'))   # (`levels`: with `split`.)
expect_identical(mieco_schema('mantel')$returns$parts, c('test', 'levels'))
expect_identical(mieco_schema('sourcetracker')$returns$parts, c('proportions', 'sd', 'levels'))
expect_identical(mieco_schema('alpha_power')$returns$parts, c('power', 'levels'))
expect_identical(mieco_schema('envfit')$returns$parts, c('variables', 'levels'))
expect_identical(mieco_schema('assoc_network')$returns$parts, c('nodes', 'edges', 'global'))
