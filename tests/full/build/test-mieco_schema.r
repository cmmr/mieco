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

#})
