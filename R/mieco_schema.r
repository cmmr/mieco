# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#------------------------------------------------------------------------------
# What mieco's functions take and give, the check of a call, and the state of a
# form: mieco_schema(), mieco_check() and mieco_resolve() (R/mieco_resolve.r) are
# calls of the core's (src/core/mi_schema.h), as they are in Python and in the
# command-line program. The core holds the entries as data, which
# data-raw/schema_json.r writes from the specifications in tests/full/schema/
# (plans/core_schema.md).
#------------------------------------------------------------------------------

# What is read once in a session: the schema's entries and arguments, help pages.
SCHEMA_CACHE <- new.env(parent = emptyenv())


# The parsed help pages, by alias (a function's name, or a page's, such
# as "ord_plots"). Read once per session.
rd_pages <- function () {

  if (!is.null(SCHEMA_CACHE$rd)) return (SCHEMA_CACHE$rd)

  db <- tryCatch(tools::Rd_db('mieco'), error = function (e) list())

  # A source checkout (pkgload) has man/ instead.
  if (!length(db)) {  # nocov start: pkgload::load_all() only; an installed package has its Rd database
    pkg <- system.file(package = 'mieco')
    for (d in c(pkg, dirname(pkg)))
      if (dir.exists(file.path(d, 'man'))) {
        db <- tryCatch(tools::Rd_db(dir = d), error = function (e) list())
        break
      }
  }  # nocov end

  pages <- list()
  for (rd in db) {
    tags    <- vapply(rd, function (x) paste0('', attr(x, 'Rd_tag')), '')
    aliases <- trimws(unlist(lapply(rd[tags == '\\alias'], rd_text)))
    for (a in aliases) pages[[a]] <- rd
  }

  SCHEMA_CACHE$rd <- pages
  pages
}


# One help page, by alias, or NULL: read alone from the installed package's
# help database. rd_pages() takes seconds to read every page, which each
# command of the command-line program (R/cli.r) would wait for.
rd_page <- function (topic) {

  if (!is.null(SCHEMA_CACHE$rd)) return (SCHEMA_CACHE$rd[[topic]])

  if (is.null(SCHEMA_CACHE$rd_lazy)) {
    dir   <- system.file('help', package = 'mieco')
    alias <- file.path(dir, 'aliases.rds')
    if (!nzchar(dir) || !file.exists(alias)) return (rd_pages()[[topic]])  # nocov: pkgload::load_all() only
    pages <- new.env(parent = emptyenv())
    lazyLoad(file.path(dir, 'mieco'), pages)
    SCHEMA_CACHE$rd_alias <- readRDS(alias)
    SCHEMA_CACHE$rd_lazy  <- pages
  }

  key <- SCHEMA_CACHE$rd_alias[topic]
  if (!is.na(key)) SCHEMA_CACHE$rd_lazy[[key]]
}


# Plain text of an Rd fragment, with code in backticks.
rd_text <- function (x) {

  tag <- paste0('', attr(x, 'Rd_tag'))

  if (tag %in% c('COMMENT', '\\dontrun', '\\dontshow', '\\testonly')) return ('')
  if (tag %in% c('\\dots', '\\ldots')) return ('...')
  if (tag == '\\R')  return ('R')
  if (tag == '\\cr') return (' ')
  # Maths: its plain-text form where the help gives one, else the LaTeX
  # rendered as text.
  if (tag == '\\eqn' || tag == '\\deqn')
    return (if (length(x) >= 2L) rd_text(x[[2L]]) else latex_plain(rd_text(x[[1L]])))
  if (tag %in% c('\\href', '\\link') && length(x) >= 2L && tag == '\\href')
    return (rd_text(x[[2L]]))

  txt <- if (is.list(x)) paste(vapply(x, rd_text, ''), collapse = '')
         else            paste(x, collapse = '')

  if (tag %in% c('\\code', '\\verb', '\\env', '\\file', '\\samp', '\\option'))
    txt <- paste0('`', txt, '`')
  if (tag == '\\sQuote') txt <- paste0("'", txt, "'")
  if (tag == '\\dQuote') txt <- paste0('"', txt, '"')
  if (tag == '\\item')   txt <- paste0(' ', txt)

  txt
}


# LaTeX maths as plain text, for a program to show as it is: symbols as
# their Unicode characters (code points, so that this file stays ASCII),
# function names and \mathrm{} as words, sub- and superscripts as _ and ^
# (with parentheses round more than one character), \sqrt{} as a root
# sign. A command not listed loses its backslash.
LATEX_SYMBOLS <- c(
  times = 0xd7, pm = 0xb1, cdot = 0xb7, div = 0xf7,
  le = 0x2264, leq = 0x2264, ge = 0x2265, geq = 0x2265, ne = 0x2260, neq = 0x2260,
  approx = 0x2248, sim = 0x223c, propto = 0x221d, infty = 0x221e, to = 0x2192,
  sum = 0x3a3, prod = 0x3a0, sqrt = 0x221a, partial = 0x2202, ldots = 0x2026, cdots = 0x22ef,
  lceil = 0x2308, rceil = 0x2309, lfloor = 0x230a, rfloor = 0x230b,
  alpha = 0x3b1, beta = 0x3b2, gamma = 0x3b3, delta = 0x3b4, epsilon = 0x3b5,
  varepsilon = 0x3b5, zeta = 0x3b6, eta = 0x3b7, theta = 0x3b8, kappa = 0x3ba,
  lambda = 0x3bb, mu = 0x3bc, nu = 0x3bd, xi = 0x3be, pi = 0x3c0, rho = 0x3c1,
  sigma = 0x3c3, tau = 0x3c4, phi = 0x3c6, varphi = 0x3c6, chi = 0x3c7,
  psi = 0x3c8, omega = 0x3c9, Gamma = 0x393, Delta = 0x394, Theta = 0x398,
  Lambda = 0x39b, Sigma = 0x3a3, Phi = 0x3a6, Psi = 0x3a8, Omega = 0x3a9 )

latex_plain <- function (txt) {

  sym <- function (code) intToUtf8(code)

  # Text inside \mathrm{} and the like is plain already; escaped
  # characters and spacing commands.
  txt <- gsub('\\\\(mathrm|textrm|text|mathit|mathbf|mathsf|textit|textbf|operatorname)\\s*', '', txt)
  txt <- gsub('\\\\([_%&#$])', '\\1', txt)
  txt <- gsub('\\\\[,;: ]', ' ', txt)
  txt <- gsub('\\\\!', '', txt)
  txt <- gsub('\\\\[|]', sym(0x2016), txt)
  txt <- gsub('\\\\left|\\\\right', '', txt)

  # Named commands: symbols, else their names (\log, \max, \arcsin, ...).
  cmds <- unique(regmatches(txt, gregexpr('\\\\[A-Za-z]+', txt))[[1L]])
  for (cmd in cmds[order(-nchar(cmds))]) {
    nm  <- substring(cmd, 2L)
    rep <- if (nm %in% names(LATEX_SYMBOLS)) sym(LATEX_SYMBOLS[[nm]]) else nm
    txt <- gsub(paste0('\\', cmd, '(?![A-Za-z])'), rep, txt, perl = TRUE)
  }

  # Groups, innermost first: x_{ij} is x_ij, n^{-1/2} is n^(-1/2), and a
  # root of more than one character takes parentheses.
  root <- sym(LATEX_SYMBOLS[['sqrt']])
  pat  <- paste0('([_^]|', root, ')?\\{([^{}]*)\\}')
  while (grepl(pat, txt, perl = TRUE)) {
    m   <- regmatches(txt, regexpr(pat, txt, perl = TRUE))
    pre <- sub(pat, '\\1', m, perl = TRUE)
    inn <- sub(pat, '\\2', m, perl = TRUE)
    one <- grepl('^[[:alnum:].]+$', inn) || nchar(inn) == 1L
    rep <- if (!nzchar(pre)) inn else if (one) paste0(pre, inn) else paste0(pre, '(', inn, ')')
    txt <- sub(m, rep, txt, fixed = TRUE)
  }

  txt
}


# The function that runs a registry's method, or NA (norms aren't functions).
registry_fn <- function (from, id) {
  fn <- switch(
    from,
    zero_replacements = paste0('replace_zeros_', id),
    wrappers          = id,
    norms             = NA_character_,
    id )
  if (!is.na(fn) && !exists(fn, envir = asNamespace('mieco'), mode = 'function', inherits = FALSE))
    fn <- NA_character_
  fn
}

# A default that can be written as a value: a constant, or c(), -, :, or
# seq() of constants. Anything else (`n_cpus()`, `attr(fit, "alpha")`) is
# an expression.
is_literal <- function (x) {
  if (is.null(x) || (is.atomic(x) && !is.symbol(x))) return (TRUE)
  if (is.symbol(x)) return (identical(x, quote(Inf)) || identical(x, quote(NA)))
  if (!is.call(x) || !is.symbol(x[[1L]])) return (FALSE)
  if (!as.character(x[[1L]]) %in% c('c', '-', ':', 'seq', '~')) return (FALSE)
  if (identical(x[[1L]], quote(`~`))) return (TRUE)
  all(vapply(as.list(x)[-1L], is_literal, logical(1)))
}

literal_value <- function (x) {
  if (inherits(x, 'formula') || (is.call(x) && identical(x[[1L]], quote(`~`))))
    return (paste(deparse(x), collapse = ' '))
  eval(x, baseenv())
}


#' Describe mieco's Functions for Other Programs
#'
#' A machine-readable description of what each mieco function returns and
#' what each of its arguments accepts: its type, its fixed choices (or the
#' registry they come from), its numeric limits, whether `NULL` is allowed
#' and what it means, and where choices that depend on the data come from
#' (columns of `data`, levels of `groups`, features, tree tips). A program
#' that builds on mieco, such as a web interface, can draw an input control
#' for every argument from it and check a request with [mieco_check()]
#' without calling the function.
#'
#' @param fn  The name of an exported function, such as `"da_test"` or
#'        `"plot_scatter"`. `NULL` (the default) describes every exported
#'        function.
#'
#' @return With `fn`, one entry, a list. Without, a named list of entries,
#'   one per function, so that `names(mieco_schema())` lists the functions
#'   described. Every entry is made of lists, character, numeric and
#'   logical vectors, and `NULL`s only, so that any JSON library writes it
#'   (jsonlite's `toJSON(x, auto_unbox = TRUE, null = "null")`, for
#'   instance).
#'
#' @section Entries:
#'
#' Each entry has:
#'
#' * `fn`: The function's name.
#' * `returns`: What it returns: `class`, the result's R classes, such as
#'   `c("mieco", "data.frame")`; for a mieco result, `kind`, its kinds
#'   (`attr(x, ".mieco")$kind`, most specific first, see [mieco_kinds]),
#'   and `plots`, the `plot_*()` functions that can draw it (their
#'   suffixes, the default first: `"scatter"` is [plot_scatter()]); and
#'   `as_data_frame` and `predict`, whether [as.data.frame()] and
#'   [predict()] give more than the plain values; and `parts`, for a
#'   result made of several tables, the tables `as.data.frame(x, part = )`
#'   gives, the default first (see [as.data.frame.mieco()]): those that
#'   the function's results can have, of which one may lack some
#'   (`"pairwise"` without `pairwise = TRUE`; `"levels"`, and the name of a
#'   function's only table, without `split`). Where `plots_depend` is
#'   `TRUE`, the function chooses a result's plots, and their order, from
#'   what it holds: `plots` lists every one it can have, and the result's
#'   own `attr(x, ".mieco")$plots` the ones it has, the default first. A
#'   function that draws has `figure`, `TRUE`.
#' * `input`: The type of the first argument, when it is an R object:
#'   `"counts"`, `"dist"`, `"alpha"`, `"result"`, ....
#' * `count_values`: For a function that takes a count table, what values
#'   the table may hold, in the words of the registries' `input` column
#'   ([list_methods()]): `"counts"` (whole numbers only: the function
#'   refuses other values, or models counts), `"proportions"` (any
#'   non-negative values, of which only each sample's relative abundances
#'   matter), `"abundances"` (any non-negative values, read as they are) or
#'   `"absolute"` (absolute abundances). These are observed from the
#'   function with its defaults. For a wrapper, such as [da_test()],
#'   `"method"`: the method chosen decides, and `count_values_by` names the
#'   argument that chooses it, whose choices each have an `input`.
#' * `needs`: What the function needs of the data, beyond its arguments,
#'   when it needs anything: `values` (what the count table must hold:
#'   `"counts"` for a method that models whole-number counts),
#'   `tree` (`TRUE`: a phylogenetic tree of the features), `min_samples`,
#'   `min_features`, and `more_samples_than_features` (`TRUE`). A
#'   wrapper's depend on the method chosen: each of its choices has its
#'   own `needs`. What it needs of a column of the metadata is a rule on
#'   the argument that names it (see `rules`). [mieco_resolve()] says
#'   which needs a summary of the data meets.
#' * `wrapper`: For a method that a wrapper runs: the `wrapper` (such as
#'   `"da_test"`) and the method's `id` there.
#' * `plot`, `kinds`: For a function that draws results, [plot_scatter()]
#'   and the others of [mieco_plots], and [plot_tree()]: `plot`, the plot
#'   (`"scatter"`), and `kinds`, named by the kinds of result it draws,
#'   each a list of `page` (the help page on that kind's plots, such as
#'   `"ord_plots"`), `default` (whether this is the kind's default plot),
#'   `plots` (every plot of the kind, the default first) and `args`: the
#'   arguments it takes after `x` for this kind and this plot, described
#'   as `params` are: `mieco_schema("plot_scatter")$kinds$ord$args` for an
#'   ordination. A result is drawn as the first of its kinds
#'   (`attr(x, ".mieco")$kind`) that has plots at all; when `kinds` doesn't
#'   name that one, the function can't draw the result. A kind's `rules`,
#'   when it has any, are rules between those arguments, as the entry's
#'   own `rules` are (`plot_curve()` of a [rarefaction_curve()] can't
#'   take `depth` with `by = "coverage"`); [mieco_check()] applies them
#'   when given the `kind`. A kind that can be the result of a `split`
#'   (see [mieco_split]) has `split`, when this plot can show one: `shows`,
#'   `"panels"` (a panel per level) or `"combined"` (one figure with the
#'   levels inside it); `shared_axes`, the axes that panels share by default;
#'   `one_figure`, when present, conditions (as an argument's `when`) on the
#'   arguments of the call that made the result: when all hold, the panels
#'   are one figure with a bar, box or curve per level, unless `shared_axes`
#'   is given ([stochasticity_ratio()] without `groups`);
#'   and `args`, the arguments that it takes beside the others for a split
#'   result. Without `split`, the plot of a split result is an error; with
#'   `split_only` (`TRUE`), only split results have the plot. The last of a split result's kinds is `"split"`: [mieco_check()] takes the
#'   arguments of `split$args` when the `kind` has it.
#'   The entry of `"predict"` has `kinds` too: see "Predictions".
#' * `split`: For a function that can run within each level of a column (its
#'   argument `split`, see [mieco_split]): `max_columns`, the most columns it
#'   takes; `adjust`, whether it has p-values to adjust over the levels
#'   (`split_adjust`); and `plots`, how each plot of its results shows the
#'   levels, `"panels"` or `"combined"`, named by plot; those not named
#'   can't. A form offers the split only where this is present, with a
#'   `max_columns` above 0. It is 0 for a function that has no argument
#'   `split` but goes through the levels of its input when that is a split
#'   result: `follows` is then the input's name ([envfit()]'s `"ord"`). A
#'   wrapper's `adjust` is for all its methods; one that only some have is in
#'   those methods' own entries. [plot_composition()], which draws the panels
#'   itself, has the arguments for them as `args`, described as in `kinds`, and
#'   the axes that they share by default as `shared_axes`.
#'   [plot_abundance()] too, which draws the levels as blocks of one figure.
#' * `takes_split`: For a function that takes a split result as its input:
#'   `"follows"`, it goes through the levels and gives a split result
#'   ([envfit()]); or `"reads"`, it reads every level into its own kind of
#'   answer ([da_table()]). Absent, a split result is an error that names
#'   [split_level()]; the plots say it by kind (`kinds`).
#' * `rules`: Constraints between arguments, when there are any: a list of
#'   rules, each with `when` (conditions, as for an argument, all of which
#'   must hold for the rule to apply; absent, it always applies) and one
#'   or more of `one_of` (exactly one of these is set), `any_of` (at least
#'   one is), `requires` (each is set) and `forbids` (none is given). Their
#'   elements are argument names, or conditions. A name is set when it is
#'   given, or its default is, other than `NULL`; for `forbids`, only a
#'   value given counts. A condition is met by the value given, else the
#'   default. For example, [rarefy()]'s
#'   `list(when = list(list(param = "depth", not_null = TRUE)), forbids =
#'   "coverage")` says that `depth` and `coverage` can't both be given.
#'   Rules whose conditions are about the data say what a method needs of
#'   a column of the metadata: [alpha_wilcoxon()]'s `groups` must have
#'   exactly 2 levels unless `contrast` or `pairwise` is given. A wrapper
#'   applies the rules of the method chosen, as [mieco_resolve()] does. A
#'   rule may have `why`, the reason, as plain text, which the problem's
#'   message gives after its conditions: [beta_div()]'s rule that
#'   `metric = "bray"` forbids `norm` `"clr"`, `"rclr"` and `"log"` says
#'   that Bray-Curtis needs non-negative values, and what to use instead.
#' * `params`: One entry per argument, in the order of [formals()]. A plot
#'   function's `...` (see `kinds`) has `to`, `"x"`.
#' * `schema_version`: The version of all this, a whole number, the same in
#'   every entry (see "Version").
#'
#' @section Arguments:
#'
#' Every argument has `name`, `type` and `desc`, the first sentence of its
#' text in the help page. The other fields are there only when they apply.
#' All text is plain, ready to show as it is: code is in backticks, and
#' the help pages' mathematics is written with Unicode symbols ("samples
#' x features" with a multiplication sign, Greek letters, `_` and `^` for
#' sub- and superscripts), never as markup.
#'
#' * `type`: One of:
#'   - `"logical"`, `"integer"`, `"number"`, `"string"`;
#'   - `"choice"`: one of `choices`;
#'   - `"samples"`: one value per sample, given as the name of a column of
#'     `data` (whose kind `class` gives: `"categorical"`, `"numeric"` or
#'     `"any"`) or as the values;
#'   - `"columns"`: names of columns of `data` (where `forms` has
#'     `"counts"`, the columns make a second table, and logical ones, read
#'     as 0 and 1, pass for `"numeric"`);
#'   - `"features"`: features of the count table, by name, (1-based)
#'     index, or a logical vector;
#'   - `"levels"`: values of the column that the argument named in `of`
#'     names, such as `contrast`'s two groups (where `groups` isn't given,
#'     of `term`, else of the first term of `formula`); by number too,
#'     where `forms` has `"integer"`;
#'   - `"model"`: a model formula, which [mieco_check()] also builds from
#'     parts (see "Models");
#'   - `"rank"`: the name of a rank of the taxonomy held by the counts (a
#'     phyloseq, rbiom, SummarizedExperiment or moxi object), such as
#'     `"Phylum"`; [mieco_check()] checks it against `data$ranks`;
#'   - `"column_sets"`: named sets of columns of `data`, as a list of
#'     character vectors, such as `list(env = c("ph", "temp"), space =
#'     c("x", "y"))` (a JSON object of arrays), from `min_n` (2 when it is
#'     absent) to `max_n` sets; a set may also be a one-sided formula as
#'     text, such as `"~ log(ph) + temp"`;
#'   - `"counts"`, `"dist"`, `"tree"`, `"ordination"`, `"alpha"` (alpha
#'     diversity values), `"result"` (a result of another function),
#'     `"table"`, `"list"`, `"function"`, `"metadata"`, `"object"`,
#'     `"dots"` (`...`): R objects, which a program supplies itself
#'     (`r_only`).
#' * `required`: `TRUE` when the argument has no default.
#' * `default`: The default, when it is a value. For a `"choice"` whose
#'   default lists the choices, as [match.arg()] reads it, the first.
#' * `default_expr`, `default_note`: A default that is an expression, such
#'   as `n_cpus()`, and what it means.
#' * `null`: Present when `NULL` is accepted: what it means (the sentence
#'   of the help text that says so, where there is one).
#' * `default_columns`: For a `formula` that, when it is `NULL`, stands for the
#'   columns of `data` that can say something about the samples ([envfit()],
#'   [forward_select()], [bioenv()], [phylo_signal()]): which. A list of
#'   `class` (`"any"`, or `"numeric"` for numeric columns alone); `except`,
#'   the argument whose column is left out; `min_values`, the
#'   fewest distinct values; and `min_mean_per_level`, the fewest samples per
#'   level, on average, of a categorical column.
#'   [mieco_resolve()]'s `params` name the columns, given a summary of the
#'   data. See "Columns taken by default" in [mieco_missing].
#' * `auto`: Present when the argument takes `"auto"`, which is then its
#'   `default`: what `"auto"` chooses from the data (the sentence of the
#'   help text that says so), as plain text. [mieco_check()] and
#'   [mieco_resolve()] accept `"auto"` for it whatever its `type` and
#'   limits (and `NULL`, which means the same). The function says what it
#'   chose in a message of class `mieco_auto` (see [mieco_conditions]).
#' * `choices`: The fixed choices, or, for a method, metric or
#'   normalization chosen by name, the rows of its registry
#'   ([list_methods()], [list_metrics()], [list_norms()]), each a list of
#'   the registry's columns with `fn`, the function that runs it (`NA` for
#'   a normalization), `aliases`, the other names it is known by and
#'   matched by (lower case, letters only, such as `"aldex"` for
#'   `dirmult_ttest` or `"adonis"` for `permanova`; `[]` for none: compare
#'   a query folded the same way), and `needs`, what it needs of the data (as an
#'   entry's `needs`; absent when nothing). The columns that list settings
#'   (`settings`, `default_settings` of the DA methods) are character
#'   vectors, `[]` for none. `from` then names the registry. Matching ignores
#'   case and accepts an unambiguous prefix (and, for a registry, its
#'   aliases).
#'   An argument whose `null` is present also accepts `NULL`, which is not
#'   among the `choices`: a form offers it as one more option, described
#'   by `null` (such as [random_forest()]'s `criterion`, chosen from `y`).
#' * `choices_in`: For an argument of a plot whose choices are in the
#'   result drawn: the column of `as.data.frame(x)` whose distinct values
#'   they are, such as `"pair"` for the pairs of groups of [simper()]
#'   (`unique(as.data.frame(x)$pair)`); or, with `choices_part`, the
#'   column of that part of the result, such as `"bins"` for the groups
#'   whose bins [icamp()]'s [plot_heatmap()] shows
#'   (`unique(as.data.frame(x, part = "bins")$group)`). `1`, the first
#'   column, for one that the data name: a split result's `panels` are
#'   the levels, `as.data.frame(x, part = "levels")[[1]]`. A result without the
#'   column (no `group`, when it was made without `groups`) has nothing to
#'   choose; [mieco_resolve()], given the result as `kind`, says so.
#' * `choices_not`: For an argument of a plot whose choices are the columns
#'   of `as.data.frame(x)`: those that aren't, such as `"feature"` and
#'   `"total"` for the `index` of [niche_breadth()]
#'   (`setdiff(names(as.data.frame(x)), choices_not)`).
#' * `choices_attr`: For an argument of a plot whose choices are the names
#'   of an attribute of the result drawn: that attribute, such as
#'   `"settings"` for the settings [da_sensitivity()] varied
#'   (`names(attr(x, "settings"))`). The `choices`, when there are any, are
#'   then every value the argument can take, of which a result has some.
#' * `min`, `max`, `exclusive_min`, `exclusive_max`: Numeric limits,
#'   inclusive unless the `exclusive_` field is `TRUE`.
#' * `min_n`: For `"column_sets"`, the fewest sets; absent, 2.
#' * `max_n`: How many values may be given; absent, any number. (Those of
#'   [random_forest()]'s `max_features` may be numbers and `choices`
#'   together, as text: `c("0.3", "sqrt")`. Names of features, where
#'   `"features"` is among the `forms` of a number, may be any number:
#'   `n_features` of [plot_abundance()].)
#' * `class`: For `"samples"` and `"columns"`, the kind of column.
#' * `of`: For `"levels"`, the argument whose column they are levels of
#'   (see `type`).
#' * `forms`: Other forms the argument accepts: `"logical"`, `"integer"`,
#'   `"number"`, `"string"`, `"choice"`, `"values"`, `"columns"`,
#'   `"features"`, `"matrix"`, `"table"`, `"list"`, `"function"`,
#'   `"formula"`, `"dist"`, `"counts"`, `"tree"`, `"ordination"`,
#'   `"result"`. (`"list"` of a `"string"`, as the `col` of
#'   [plot_composition()]: each value may have a name.)
#' * `model`: For `"model"`: which parts the function accepts (see
#'   "Models").
#' * `to`: For the `...` of a wrapper: the argument that chooses the method
#'   whose own arguments `...` takes, as listed by `mieco_schema()` for the
#'   method's `fn`. For the `...` of a plot function, `"x"`: the arguments
#'   are those of the kind of `x`, in the entry's `kinds`.
#' * `vary`: For the `...` of [da_sensitivity()], `TRUE`: the method's
#'   settings that it can vary (the `settings` of its choice of `test`)
#'   take several values (`NA` among them is the base run's), or `TRUE`, as
#'   well as the method's one value.
#' * `via`: For the `...` of [da_sensitivity()], `"da_test"`: the wrapper
#'   whose arguments after its selector (`groups`, `data`, `given`,
#'   `formula`) the `...` takes too, as the base run. [mieco_check()] and
#'   [mieco_resolve()] take them, with that wrapper's rules and its
#'   check of the method's design. For the `...` of [feature_volatility()],
#'   `"random_forest"`: the function some of whose arguments it takes,
#'   which `choices` names; `default`, a list by name, has the defaults that are
#'   others here than there.
#' * `r_only`: `TRUE` when only an R caller can give it: an R object, or a
#'   setting of the host, such as `cpus`. [mieco_check()] refuses it.
#' * `when`: Conditions under which the argument has an effect and may be
#'   given, all of which must hold, so that a form can hide a control from
#'   its `when` alone. They include the entry's rules that forbid the
#'   argument, turned round: [isomap()]'s `n_neighbors` has
#'   `list(param = "radius", is_null = TRUE)`, as `radius` rules it out;
#'   and a rule that, when the argument is given, requires others to have
#'   some values. Each names a `param` and `is` (its value is one of
#'   these), `not` (it is none of these), `not_null` (it is not `NULL`),
#'   `is_null` (it is `NULL`), `min` and `max` (it is a number within
#'   these, inclusive unless `exclusive_min` or `exclusive_max` is
#'   `TRUE`), or, for an argument that takes several values, `some` (at
#'   least one of its values is one of these: the `patterns` for which
#'   [alpha_clme()] has `nodes`) or `none` (no value is). `above` names
#'   another argument, whose number it is greater than ([largevis()]'s
#'   `n_neighbors`, than its `perplexity`); it holds when either isn't a
#'   number, such as `"auto"`. (`is` never holds for several values.) A condition `any` instead holds when any of its conditions
#'   does: `pseudocount` of [beta_div()] has an effect when `norm` takes
#'   logs or the `metric` does, `list(list(any = list(list(param = "norm",
#'   is = c("clr", "log")), list(param = "metric", is = c("aitchison",
#'   "philr_distance")))))`. Conditions about the data, for an argument of
#'   type `"samples"` (the column it names, as `data` describes it, or the
#'   values): `n_levels` (exactly this many distinct values, a numeric
#'   column's `n_distinct` too), `max_levels` (numeric, or at most this
#'   many levels), `min_levels` (at least this many levels; a numeric column
#'   holds),
#'   `class` (`"categorical"` or `"numeric"`), `min_per_level` (every
#'   level has at least this many samples), `complete` (`TRUE`: no missing
#'   values; on `data`, in no column of it), `ordered` (`TRUE`: numeric, or
#'   a factor, whose levels have an order), `levels_below_samples`
#'   (fewer levels, or a numeric column's distinct values, than this share
#'   of the samples, rounded down: a number,
#'   or the name of the argument that holds it, such as [lefse()]'s
#'   `boot_fraction`) and `constant_within` (the same in all the samples of
#'   each level of the column that the argument it names holds, by that
#'   column's `constant`, such as the `groups` of [permanova()] in each of
#'   its `plots`; of a `formula`, no tested term, outside `Condition()`, has
#'   only variables that change). A condition about the data that a summary of the
#'   data can't settle holds. `inst/schema/conditions.json` holds test
#'   cases of every kind (see [mieco_resolve()]).
#' * `methods`: For an argument of a kind's drawing function that only the
#'   results of some methods use, their ids: of an ordination, `biplot`
#'   draws the constraints of `dbrda`, `capscale`, `rda` and `cca`;
#'   `centroids` theirs and the groups of `plsda`, `splsda` and `oplsda`;
#'   `links` joins features of `pca`, `rpca` and `rpca_phylo`; `scaling`
#'   rescales the biplots of those and of `rda`, `cca` and `ca`; `target`
#'   is for `procrustes`, the [procrustes()] function's own results;
#'   `arrows` takes the [ord_biplot()] of every method but the embeddings
#'   (`tsne`, `umap`, `pacmap`, `phate`, `largevis`, `isomap` and `diffusion_map`); and in
#'   [plot_curve()], `groups`, `data`, `axes`, `legend` and `col` apply to
#'   [ctf()]'s trajectories alone.
#' * `made_by`: For an argument of type `"result"`: the functions whose
#'   results it takes, which a program runs as a step before, such as
#'   `"ord_biplot"` for the `arrows` of an ordination's [plot_scatter()].
#' * `note`: Anything else a caller needs to know.
#'
#' @section Predictions:
#'
#' `mieco_schema("predict")` describes the command `mieco predict`
#' ([mieco_cli()]), which is [predict()][predict.mieco()] of a fitted model for new
#' samples. It is given by this name alone, and is not in the list of entries, whose
#' names are the package's functions. Its `params` are the `model` (the
#' `object` of `predict()`) and the `counts`, and its `kinds`, named by the kinds of
#' model, have the arguments that each kind takes beside these (`args`), and
#' the help page that says more (`page`). [mieco_check()] and [mieco_resolve()], given the
#' model as `kind`, judge a call by them.
#'
#' @section Models:
#'
#' An argument of type `"model"` is a one-sided formula over the columns of
#' `data`, such as `~ status * age + (1 | subject)`. Its `model` field says
#' what the function accepts beyond fixed terms and their interactions:
#' `random` (`"none"`, `"intercept"` for one random intercept such as
#' `(1 | subject)`, or `"slopes"` for random slopes of one numeric
#' variable too, such as `(day | subject)`), `condition` (whether
#' `Condition()` terms, partialled out first, are accepted) and `splines`
#' (whether natural spline terms, `splines::ns(day, 3)`, are), and for
#' [alpha_gam()] `smooths` (mgcv's smooth terms, such as `s(day, by =
#' group)`, are accepted; given in the formula only), and for
#' [phylo_signal()] `columns` (column names, `c("pH", "depth")`, are
#' accepted for the formula of those columns, `~ pH + depth`). A web form
#' can give [mieco_check()] the parts instead of a formula:
#'
#' ```
#' list(
#'   terms        = c("status", "age"),
#'   interactions = list(c("status", "age")),
#'   splines      = list(list(var = "day", df = 3)),
#'   random       = list(group = "subject", slope = "day", correlated = TRUE),
#'   condition    = "batch" )
#' ```
#'
#' @section Version:
#'
#' `schema_version` changes when the schema's *shape* does, so that a program
#' that reads the schema may have to change with it: when a field is added,
#' taken out or renamed, in an entry or in anything it holds; when a field
#' holds another type of value than before, or several where it always held
#' one; and when there is a new word for an argument's `type` or among its
#' `forms`. It doesn't change when a function, an argument, a choice, a rule
#' or a text is added or changed. mieco's own tests hold the two together.
#'
#' * 1: The fields described here.
#'
#' @section In other languages:
#'
#' The entries are the C core's, and so are [mieco_check()] and
#' [mieco_resolve()]: Python's `mieco.schema()`, `mieco.check()` and
#' `mieco.resolve()`, and the command line's `mieco schema` and `mieco check`,
#' give what these functions do.
#'
#' @section As a file:
#'
#' `system.file("schema", "schema.json", package = "mieco")` holds the
#' entries of every function as JSON, for a program that has none of these, with the
#' rows of the registries that `from` names and the references that those
#' cite. To be shorter, it has each distinct argument once: an entry's
#' `params` are keys of its `arguments`, and the `choices` of an argument
#' with `from` are the ids of the registry's rows. Its `about` says the
#' rest.
#'
#' @seealso [mieco_resolve()] for the state of a form (which arguments
#'   apply, which methods the data rule out, every problem);
#'   [mieco_check()] to check a request; [mieco_data()] to summarize data;
#'   [list_wrappers()] and [list_methods()] for the methods each wrapper
#'   runs.
#'
#' @export
#' @examples
#'     x <- mieco_schema('beta_div')
#'     x$returns
#'     vapply(x$params, `[[`, '', 'type')
#'
#'     # The metrics, with their registry's columns.
#'     metric <- x$params[[2]]
#'     metric$choices[[1]][c('id', 'name', 'phylo')]
#'
#'     # What pcoa() returns, and the plots that draw it.
#'     mieco_schema('pcoa')$returns
#'
#'     # The kinds of result plot_scatter() draws, and the form of one.
#'     p <- mieco_schema('plot_scatter')
#'     names(p$kinds)
#'     vapply(p$kinds$ord$args, `[[`, '', 'name')
#'
#'     # Every function described.
#'     length(mieco_schema())
#'
mieco_schema <- function (fn = NULL) {

  if (is.null(fn)) {
    if (is.null(SCHEMA_CACHE$schema)) SCHEMA_CACHE$schema <- schema_call('.schema')
    return (SCHEMA_CACHE$schema)
  }
  schema_name(fn)
  key <- paste0('entry:', fn)
  if (is.null(SCHEMA_CACHE[[key]]))
    SCHEMA_CACHE[[key]] <- if (is.null(SCHEMA_CACHE$schema)) schema_call('.schema', fn = fn) else SCHEMA_CACHE$schema[[fn]] %||% schema_call('.schema', fn = fn)
  SCHEMA_CACHE[[key]]
}



#' Check a Request Against mieco's Function Descriptions
#'
#' Checks the arguments of a call of a mieco function against its
#' [mieco_schema()] entry, without running it, so that a program can
#' refuse a bad request before passing it on, with a message that names
#' the argument and what it accepts. The function itself still checks its
#' arguments when it runs: `mieco_check()` catches what can be known from
#' the arguments and a summary of the data.
#'
#' @param fn  The name of a function described by [mieco_schema()].
#'
#' @param args  A named list of the arguments to check, as they would be
#'        passed to `fn`, such as one read from JSON. Arguments not given
#'        take their defaults. Arguments that only an R caller can give
#'        (`r_only` in the schema: the data, `cpus`, ...) are refused.
#'
#' @param data  What is known of the data: `NULL` (the default) for
#'        nothing, so that only the arguments themselves are checked; a
#'        data frame of sample metadata; or a list, which can come from
#'        JSON, as [mieco_data()] makes it, with any of `columns` (named by
#'        column, each a list with `class`, `"numeric"` or `"categorical"`;
#'        for a categorical column its `levels`, `n`, the samples of
#'        each level, and `factor`, whether its levels have an order; for a numeric column `n_distinct`, its number of
#'        distinct values; `n_missing`, the samples without a value; and
#'        `constant`, the columns that are the same in all the samples of
#'        each of its values),
#'        `features` (the feature names) and `n_features`, `tips` (the
#'        tree's tip labels) and `tree` (whether there is a tree), `ranks`
#'        (the ranks of the counts' taxonomy, for an argument of type
#'        `"rank"`), `n_samples` and `values` (what the count table holds:
#'        `"counts"`, `"proportions"` or `"abundances"`), and `keys` (the columns
#'        that a moxi file's keys name, by `subject`, `time`, `batch` and
#'        `controls`: see [mieco_key_defaults]).
#'
#' @param kind  For a function that draws results ([plot_scatter()] and
#'        the others of [mieco_plots], and [plot_tree()]): the result to
#'        draw, or its kinds (`attr(x, ".mieco")$kind`, such as
#'        `c("deseq2", "da", "features")`), whose arguments `args` are
#'        checked against. A plot that the result doesn't have is an
#'        error. `NULL` (the default) checks each argument against every
#'        kind of result that the function draws, and accepts it when one
#'        accepts it. And so for `"predict"`, of the fitted model.
#'
#' @param supplies  The arguments that the caller will give the function
#'        itself, not in `args`: those only an R caller gives (`r_only` in
#'        the schema), such as `c("counts", "data", "tree")`, the others of
#'        which are taken as not given; and any other whose value is not
#'        for `args`, such as a second table for [cross_assoc()]'s `y`,
#'        which is then not missing. A rule that needs one of a set (`any_of`, `one_of`) then
#'        asks for one the caller can give, and a rule on one of them is
#'        judged. `NULL` (the default): whether such an argument is given is
#'        not known, and a rule that depends on one is left to the function;
#'        but `...`, which a web caller can't give, is never given (so
#'        [mantel_regression()] needs `formula`).
#'
#' @param labels  The caller's words for the arguments and their choices,
#'        for the error's message, as for [mieco_resolve()] (see its
#'        "Labels"). `NULL` (the default): R's names.
#'
#' @return The arguments in `args`, as the function would read them: a
#'   method, metric or normalization's name replaced by its id
#'   (`"Mann-Whitney"` by `"da_wilcoxon"`), a choice's prefix by the choice, whole
#'   numbers as integers, and a model given as parts by its formula, as a
#'   string. An invalid argument is an error of class `mieco_input_error`
#'   whose `arg` names it. The error has fields for a program too: `code`,
#'   what is wrong whatever the words of the message; the `columns` of the
#'   metadata, `levels` and `features` concerned, where there are any; and
#'   `problems`, every problem of the request, as [mieco_resolve()] lists them,
#'   whose section "Codes" has the codes.
#'
#' @details
#'
#' The checks: each argument's type, number of values, choices and limits;
#' column names against `data`, and their kind; levels; features; whether
#' a model's parts are ones the function accepts; and the `rules` between
#' arguments, the method's among them; and the `needs` of the function, or
#' of the method, metric or normalization chosen, that `data` can settle
#' (a tree, whole-number counts, the samples and features, a column's
#' levels and missing values). For a wrapper, such as [da_test()],
#' arguments beyond its own are checked against the chosen method's
#' entry, and its rules apply too; for a plot function, against the
#' arguments of the kind of result in `kind`. What `data` doesn't say is
#' left to the function, as is a rule that depends on an argument only an
#' R caller gives (such as `tree`, or `counts`), and such an argument in
#' what a rule requires or forbids.
#'
#' `mieco_check()` and [mieco_resolve()] share one evaluator:
#' `mieco_check()` fails with the first of the problems that
#' `mieco_resolve()` reports.
#'
#' What only the function itself finds, when it runs, is what the
#' summary doesn't hold: whether samples and tables match by name, values
#' that a method can't take (a sample without counts, a constant
#' covariate, a design whose columns depend on each other), a file or an
#' object that is damaged, and what is found on the way (no convergence).
#'
#' Text is only read, as a name, a value or a formula, and never run as R
#' code.
#'
#' @seealso [mieco_schema()], [mieco_resolve()], [mieco_data()]
#'
#' @export
#' @examples
#'     meta <- data.frame(status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63))
#'
#'     mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta)
#'
#'     mieco_check('alpha_lm', list(
#'       formula = list(terms = c('status', 'age'), interactions = list(c('status', 'age'))) ), meta)
#'
#'     try(mieco_check('pcoa', list(correction = 'none', n_axes = 0)))
#'
#'     # What is wrong, for a program.
#'     e <- tryCatch(
#'       mieco_check('da_test', list(test = 'da_wilcoxon', groups = 'sex'), meta),
#'       mieco_input_error = function (e) e )
#'     e[c('arg', 'code', 'columns')]
#'
#'     # A plot of an ordination.
#'     mieco_check('plot_scatter', list(groups = 'status', ellipses = 'conf'), meta, kind = 'ord')
#'     try(mieco_check('plot_volcano', list(), kind = 'ord'))
#'
mieco_check <- function (fn, args = list(), data = NULL, kind = NULL, supplies = NULL, labels = NULL) {
  res <- schema_request('.check', fn, args, data, kind, supplies, labels)
  if (!res$ok) stop_problems(res$problems)
  res$args
}

# The error of a request with `problems`: the first, with the fields that it has, and all of
# them.
stop_problems <- function (problems) {
  p <- problems[[1L]]
  stop(mieco_condition(
    p$message, c('mieco_input_error', 'mieco_error', 'error', 'condition'),
    arg = p$arg, code = p$code, columns = p$columns, levels = p$levels, features = p$features, problems = problems ))
}


#------------------------------------------------------------------------------
# The core's functions of the schema (src/core/call_schema.c). They are called
# without native_call(), which reads arguments as the analyses' functions do.
#------------------------------------------------------------------------------
schema_call <- function (.what, ...) .Call(C_mieco_call, .what, list(...), cpu_limits())

schema_name <- function (fn) {
  if (!is.character(fn) || length(fn) != 1L || is.na(fn)) stop_input('`fn` must be the name of a function.', arg = 'fn')
  invisible(fn)
}

# mieco_check()'s and mieco_resolve()'s, with the data as the core reads them.
# The arguments that the function reads as they were given are the caller's own
# objects: the core has no form for some (a function).
schema_request <- function (.what, fn, args, data, kind, supplies, labels) {
  res <- schema_call(.what, fn = schema_name(fn), args = args, data = schema_frame(data), kind = kind, supplies = supplies, labels = labels, key_defaults = key_defaults())
  for (nm in if (!is.null(res$args)) res$.same) res$args[nm] <- list(args[[nm]])
  res$.same <- NULL
  res
}

# `data` for the core: the sample metadata of an object as a data frame, whose
# columns of classes that the core doesn't know (times, lists) are text; a summary,
# as it is; or, of what can't be read, the error, for the core to report in its turn.
schema_frame <- function (data) {
  keys <- study_keys(data) %||% attr(data, '.keys', exact = TRUE)
  data <- tryCatch(sample_data(data), mieco_input_error = function (e) structure(list(), .error = conditionMessage(e)))
  if (!is.data.frame(data)) return (data)
  attr(data, '.keys') <- keys
  odd  <- !vapply(data, function (v) is.factor(v) || is.numeric(v) || (is.atomic(v) && (!is.object(v) || inherits(v, c('Date', 'AsIs')))), NA)
  data[odd] <- lapply(data[odd], as.character)
  data
}

# The description of argument `name` of the function `fn` (or of the drawing function of a
# kind of result, plot_mieco_<kind>), or NULL.
schema_spec <- function (fn, name) {
  key <- paste0('arg:', fn, '$', name)
  if (is.null(SCHEMA_CACHE[[key]])) SCHEMA_CACHE[[key]] <- list(schema_call('.schema_arg', fn = fn, name = name))
  SCHEMA_CACHE[[key]][[1L]]
}

# The functions that the schema describes: every export.
schema_functions <- function () SCHEMA_CACHE$fns %||% (SCHEMA_CACHE$fns <- schema_call('.schema_functions'))

# The functions whose results are of `kind`.
kind_fns <- function (kind) {
  key <- paste0('fns:', kind)
  SCHEMA_CACHE[[key]] %||% (SCHEMA_CACHE[[key]] <- schema_call('.kind_functions', kind = kind))
}


`%||%` <- function (a, b) if (is.null(a)) b else a
