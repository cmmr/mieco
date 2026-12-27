# (Build tier. The validation tier's tests/full/validation/test-schema_labels.r has the rest.)

#test_that("mieco_resolve() and mieco_check() speak the caller's words only when asked", {

  # plans/fn_schema.md, "Messages in the caller's words". Without `labels`,
  # the messages name arguments as R does, in backticks, and quote the
  # choices: the wording below is pinned, so that a change can't alter it
  # by accident. With `labels`, the same messages use the labels given.

  meta <- data.frame(
    treatment = rep(c('a', 'b', 'c', 'd', 'e', 'f'), each = 4),
    status    = rep(c('x', 'y'), 12),
    age       = seq(20, 66, by = 2),
    subject   = c(NA, rep(letters[1:23])),
    stringsAsFactors = FALSE )
  wide <- list(n_samples = 10L, n_features = 40L, values = 'counts', tree = FALSE)
  err  <- function (expr) tryCatch({ expr; NA_character_ }, error = function (e) conditionMessage(e))
  msgs <- function (r) vapply(r$problems, `[[`, '', 'message')
  expect_identical(err(mieco_check('rarefy', list(depth = 10, coverage = 0.9))),
                   "`coverage` can't be given when `depth` is given and `depth` is not \"auto\".")
  expect_identical(err(mieco_check('decontam', list(norm = 'clr'))),
                   "`norm` must be one of: none, percent, not \"clr\".")
  expect_identical(err(mieco_check('pcoa', list(foo = 1))), "`pcoa()` has no argument `foo`.")
  expect_identical(err(mieco_check('pcoa', list(cpus = 2))), "`cpus` can only be given by an R caller.")
  expect_identical(err(mieco_check('alpha_test', list(test = 'alpha_kruskal', groups = 'nope'), meta)),
                   "`groups`: the metadata has no column \"nope\". Its columns: treatment, status, age, subject.")
  expect_identical(err(mieco_check('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment', contrast = c('a', 'z')), meta)),
                   "`contrast` must be values of `groups` (\"treatment\": a, b, c, d, e, f), not z.")
  expect_identical(err(mieco_check('mantel_regression', list())), "`formula` is needed.")
  expect_identical(err(mieco_check('pcoa', list(n_axes = 'two'))), "`n_axes` must be a number.")

  m2 <- mieco_resolve('maaslin2', list(groups = 'status', norm = 'clr'), meta)
  expect_identical(msgs(m2), "`norm` can't be \"clr\" when `transform` is \"log\".")
  expect_identical(m2$choices$transform$logit,
                   "`norm` must be \"percent\" or \"none\" when `transform` is \"logit\" or \"ast\".")
  expect_identical(mieco_resolve('maaslin2', list(groups = 'status', transform = 'logit'), meta)$choices$norm$clr,
                   "`norm` must be \"percent\" or \"none\" when `transform` is \"logit\" or \"ast\".")
  w <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta)
  expect_identical(msgs(w), paste0("`groups` must have exactly 2 levels when `contrast` is not given and ",
                                   "`pairwise` is FALSE: \"treatment\" has 6 levels."))
  expect_identical(w$params$p_adjust$why, "Only used when `pairwise` is TRUE or `split` is given.")
  expect_identical(w$choices$test$alpha_cor, "`groups` must be numeric: \"treatment\" is categorical.")
  expect_identical(msgs(mieco_resolve('da_test', list(test = 'edger_exact'))), c(
    paste0("`edger_exact` needs `groups` (or a `formula` of one variable): it compares the samples by one ",
           "variable (see the `design` column of the methods' list)."),
    "`groups` must have exactly 2 levels when `contrast` is not given." ))
  expect_identical(msgs(mieco_resolve('da_test', list(test = 'linda', groups = 'treatment', zeros = 'mult', pseudocount = 0.5))),
                   "`pseudocount` can't be given when `zeros` is given.")
  # What tells the reader nothing is left out: that there is no split, which
  # only one who knows of `split` would wonder about, and that an argument is
  # given which the sentence names already.
  expect_identical(msgs(mieco_resolve('permanova', list(groups = 'status', plots = 'treatment'), meta)),
                   '`groups` must be the same in all the samples of each of `plots`: "status" changes within "treatment".')
  expect_identical(msgs(mieco_resolve('permanova', list(groups = 'status', plots = 'one'), cbind(meta, one = 'k', stringsAsFactors = FALSE)))[[1L]],
                   '`plots` must have at least 2 levels: "one" has 1 level.')
  specs <- list(groups = list(type = 'string', null = 'None.', default = NULL), contrast = list(type = 'string'), split = list(type = 'string'), plots = list(type = 'string'))
  when  <- function (when, args = list()) msgs(core_entry(specs, list(list(when = when, requires = list(list(param = 'groups', is = 'z')))), args))
  expect_identical(when(list(list(param = 'split', is_null = TRUE))), '`groups` must be "z".')
  set   <- function (nm) list(param = nm, not_null = TRUE)
  expect_identical(when(list(list(param = 'contrast', is_null = TRUE), set('split'), set('plots'), set('groups')), list(groups = 'a', split = 'b', plots = 'c')),
                   '`groups` must be "z" when `contrast` is not given and `split` is given and `plots` is given.')
  l <- mieco_resolve('count_ord', list(method = 'lda', groups = 'g'), wide)
  expect_identical(msgs(l), "`method = \"lda\"`: Needs more samples than features; the data have 10 samples and 40 features.")
  expect_identical(l$choices$method$dpcoa, "Needs a phylogenetic tree of the features, which the data don't have.")
  expect_identical(msgs(mieco_resolve('dist_ord', list(method = 'pcoa', groups = 'status'), meta)),
                   "`pcoa` takes no `groups`: it has no model of the samples (see the `design` column of the methods' list).")
  expect_identical(mieco_resolve('dist_ord', list(method = 'pcoa'))$params$groups$why,
                   "Principal Coordinates Analysis has no model of the samples.")
  expect_identical(mieco_resolve('varpart', list(chisquare = TRUE))$choices$norm$hellinger,
                   "`norm` must be \"none\" when `chisquare` is TRUE.")
  expect_identical(msgs(mieco_resolve('lefse', list(groups = 'subject'), meta)), paste0(
    "`groups` must have fewer levels than `boot_fraction` of the samples: \"subject\" has 23 levels, ",
    "and `boot_fraction` (0.67) of 24 samples is 16."))
  expect_identical(msgs(mieco_resolve('first_differences', list(x = 'age', subjects = 'subject', states = 'age'), meta)),
                   "`subjects` must have no missing values: \"subject\" has 1 missing value.")
  expect_identical(mieco_resolve('dist_test', list(groups = 'treatment'), meta)$choices$test$mirkat,
                   "`groups` must be numeric or have at most 2 levels when `test` is \"mirkat\": \"treatment\" has 6 levels.")
  expect_identical(mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'status'), meta)$params$strata_method$why,
                   "Only used when `strata` is given.")
  expect_identical(msgs(mieco_resolve('alpha_lm', list(groups = 'status', alternative = 'less'), meta)), paste0(
    "Give at least one of: `by` is \"onedf\", `pairwise` is TRUE, `at`, `trend` when `alternative` is not \"two.sided\"."))
  expect_identical(msgs(mieco_resolve('permanova', list(), meta, supplies = c('dm', 'data'))),
                   "Give exactly one of: `groups`, `formula`.")
  # A function's own errors are R's words, with or without labels.
  expect_error(pcoa(mieco::ex_counts, n_axes = 0), '`n_axes`')


  # 2. With labels: the caller's words, and the registries' names.

  labs <- list(
    norm      = list(label = 'Normalization', choices = c(clr = 'CLR', percent = 'Percent', none = 'None')),
    transform = list(label = 'Transform', choices = c(log = 'Log', logit = 'Logit', ast = 'AST')),
    groups    = 'Groups', contrast = 'Contrast', pairwise = 'Pairwise', test = 'Test', method = 'Method',
    n_axes    = 'Axes', depth = 'Depth', coverage = 'Coverage', zeros = 'Zeros', pseudocount = 'Pseudocount',
    formula   = 'Model', strata = 'Strata' )
  m2 <- mieco_resolve('maaslin2', list(groups = 'status', norm = 'clr'), meta, labels = labs)
  expect_identical(msgs(m2), "Normalization can't be CLR when Transform is Log.")
  expect_identical(m2$choices$transform$logit, "Normalization must be Percent or None when Transform is Logit or AST.")
  expect_error(mieco_check('maaslin2', list(groups = 'status', norm = 'clr'), meta, labels = labs),
               "Normalization can't be CLR when Transform is Log.", fixed = TRUE, class = 'mieco_input_error')
  expect_identical(err(mieco_check('pcoa', list(n_axes = 0), labels = labs)), "Axes must be at least 1.")
  expect_identical(err(mieco_check('rarefy', list(depth = 10, coverage = 0.9), labels = labs)),
                   "Coverage can't be given when Depth is given and Depth is not \"auto\".")
  expect_identical(err(mieco_check('decontam', list(norm = 'clr'), labels = labs)),
                   "Normalization must be one of: None, Percent, not \"clr\".")
  w <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta, labels = labs)
  expect_identical(msgs(w), paste0("Groups must have exactly 2 levels when Contrast is not given and ",
                                   "Pairwise is FALSE: \"treatment\" has 6 levels."))
  expect_identical(w$params$p_adjust$why, "Only used when Pairwise is TRUE or `split` is given.")
  # A registry's choices: its names, unless the labels give one.
  expect_identical(msgs(mieco_resolve('da_test', list(test = 'deseq2', groups = 'treatment'),
                                      list(values = 'proportions'), labels = labs)),
                   "Test DESeq2: Needs whole-number counts; the table holds proportions.")
  expect_identical(msgs(mieco_resolve('dist_ord', list(method = 'pcoa', groups = 'status'), meta, labels = labs)),
                   "Principal Coordinates Analysis takes no Groups: it has no model of the samples.")
  expect_identical(mieco_resolve('dist_ord', list(method = 'pcoa', groups = 'status'), meta,
                                 labels = list(method = list(choices = c(pcoa = 'PCoA'))))$problems[[1]]$message,
                   "PCoA takes no `groups`: it has no model of the samples.")
  # An argument without a label keeps R's name.
  expect_identical(err(mieco_check('rarefy', list(depth = 10, coverage = 0.9), labels = list(depth = 'Depth'))),
                   "`coverage` can't be given when Depth is given and Depth is not \"auto\".")
  # labels = list(): R's names for the arguments, the registries' for
  # their choices.
  expect_identical(mieco_resolve('varpart', list(chisquare = TRUE), labels = list())$choices$norm$hellinger,
                   "`norm` must be None when `chisquare` is TRUE.")
  # Labels last only for the call.
  expect_identical(err(mieco_check('pcoa', list(n_axes = 0))), "`n_axes` must be at least 1.")
  expect_error(mieco_check('pcoa', list(), labels = 'Axes'), class = 'mieco_input_error')
  expect_error(mieco_check('pcoa', list(), labels = list(n_axes = list(lab = 'x'))), class = 'mieco_input_error')

#})
