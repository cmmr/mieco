
counts <- structure(
  .Data = c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

counts_int <- structure(
  .Data = as.integer(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0)), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

big_mtx <- structure(
  .Data = rep(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 26), 
  dim = c(104, 5), dimnames = list(paste0('S', 1:104), paste0('OTU', 1:5)) )

nz_counts <- counts + 1

counts_p    <- t(apply(counts,    1L, function (x) x / sum(x)))
nz_counts_p <- t(apply(nz_counts, 1L, function (x) x / sum(x)))

tree_str <- "((OTU4:0.676,(('OTU2':0.548,OTU3:0.629):0.25,OTU1:0.751):0.276):0.056,OTU5:0.432);"
tree     <- read_tree(tree_str)



# A result without its `.mieco` list (?mieco): to compare results made in
# different ways, whose titles and histories differ (such as an ordination
# of a distance matrix and of the same matrix as a plain matrix). The class
# stays.
no_mieco <- function (x) {
  procrustes <- is_mieco(x, 'test') && is_mieco(x$procrustes, 'ord')
  attr(x, '.mieco') <- NULL
  if (procrustes) x$procrustes <- no_mieco(x$procrustes)
  x
}


# A "moxi" object, as read_moxi() returns, of one count table with the samples
# in rows, or in columns with `flip = TRUE`; and of the samples' metadata and
# the features' taxonomy, data frames with row names.
moxi_object <- function (counts, data = NULL, taxonomy = NULL, flip = FALSE) {
  ids    <- if (flip) rev(dimnames(counts)) else dimnames(counts)
  none   <- function (id) structure(list(), names = character(0), row.names = id, class = 'data.frame')
  axis   <- function (role, fields) list(role = role, fields = fields, field_info = list(), attributes = list())
  sides  <- if (flip) c('taxon', 'samples') else c('samples', 'taxon')
  structure(class = c('moxi', 'mieco'), list(
    version = '0.3', sha256 = NULL, attributes = list(),
    axes = list(
      samples = axis('sample',  if (is.null(data))     none(ids[[1]]) else data),
      taxon   = axis('feature', if (is.null(taxonomy)) none(ids[[2]]) else taxonomy) ),
    matrices = list(table = list(
      row_axis = sides[[1]], col_axis = sides[[2]], values = counts, type = NULL, symmetric = FALSE,
      row_fields = NULL, row_field_info = list(), col_fields = NULL, col_field_info = list(), attributes = list() )),
    trees = list(),
    hierarchies = if (is.null(taxonomy)) list() else list(taxonomy = list(
      axis = 'taxon', levels = names(taxonomy), confidence = rep(NA_character_, length(taxonomy)), attributes = list() )),
    history = NULL, history_info = list() ))
}


# For a test file comparing alpha diversity values with plain numbers:
# alpha_div(), alpha_div_rarefied() and every alpha metric function (in
# the calling file) give their values as plain named vectors, without the
# class mieco_alpha and its attributes (which test-alpha_values.r tests).
plain_alpha_metrics <- function (envir = parent.frame()) {
  ns  <- asNamespace('mieco')
  ids <- c(ns$METRICS$id[ns$METRICS$div == 'alpha'], 'alpha_div', 'alpha_div_rarefied')
  for (id in ids) {
    f <- get0(id, envir = ns, inherits = FALSE)
    if (!is.function(f)) next
    assign(id, local({
      fun <- f
      function (...) {
        v <- fun(...)
        if (is_mieco(v, 'alpha')) {
          a <- attributes(v)
          attributes(v) <- a[setdiff(names(a), c('class', 'method', '.mieco'))]
        }
        v
      }
    }), envir = envir)
  }
  invisible()
}

# Whether the reason a split result gives for a level without a result is a
# sentence for a reader who may not know R (R/split_reasons.r): it starts and
# ends as one, and has no code in it.
reads_well <- function (reason)
  !is.na(reason) & grepl("^['A-Z0-9]", reason) & grepl('[.]$', reason) & !grepl('`|[a-z0-9]\\(|::|NULL|TRUE|FALSE', reason)


# What evaluating `expr` comes to, for comparing two ways to run a function:
# its value, or its error (class, message, and the argument and samples it
# names), with its warnings and messages, each with its fields.
call_outcome <- function (expr) {
  warns <- list()
  said  <- list()
  res <- withCallingHandlers(
    tryCatch(
      list(value = expr),
      error = function (e) c(
        # (An error of base R's own has the classes of its version: R 4.5
        # names a missing argument's, R 4.7 an object's that isn't found. The
        # core hears their words, not their classes: they compare as plain.)
        list(error = if (inherits(e, 'mieco_error')) class(e) else c('simpleError', 'error', 'condition'),
             message = conditionMessage(e), arg = e$arg, samples = e$samples),
        if (!is.null(e$columns)) list(columns = e$columns) )),
    warning = function (w) {
      warns[[length(warns) + 1L]] <<- c(
        list(class(w), conditionMessage(w), samples = w$samples), unclass(w)[c('columns', 'n_dropped', 'n_used')[c('columns', 'n_dropped', 'n_used') %in% names(w)]] )
      invokeRestart('muffleWarning')
    },
    message = function (m) {
      # (message()'s own have the call that made them, which differs.)
      if (inherits(m, 'simpleMessage')) m$call <- NULL
      said[[length(said) + 1L]] <<- list(class(m), unclass(m))
      invokeRestart('muffleMessage')
    })
  c(res, list(warnings = warns, messages = said))
}

# Whether the core's function `fn` does with `args` what the R function
# does (R/native_call.r): the same object to the last bit, its attributes
# in the same order, or the same error; and the same warnings and messages.
native_agrees <- function (fn, args) {
  r <- call_outcome(do.call(fn, args, quote = TRUE))
  n <- call_outcome(do.call('native_call', c(list(fn), args), quote = TRUE))
  if (identical(r, n, attrib.as.set = FALSE)) return (TRUE)
  # R's own sqrt() on Windows before R 4.6 rounds twice (the x87's fsqrt,
  # then to a double), so what an R function still computes with it can be a
  # last bit from the core's, which is the right one: sqrt of
  # 0.015624999999999998 is 0.12499999999999999, and R's there 0.125. There
  # the same but for last bits is asked.
  # (1e-13: a last bit of a correlation is ten of the p-value made from it.)
  NATIVE_LAST_BIT && isTRUE(all.equal(r, n, tolerance = 1e-13))
}
# And where R has no long double (Arm): its mean() then refines a quotient that
# was right, by a last bit; the core's is the quotient.
NATIVE_LAST_BIT <- (.Platform$OS.type == 'windows' && getRversion() < '4.6.0') || !isTRUE(.Machine$longdouble.digits > 53)


# The names of the cases (lists of a function and its arguments) in which the
# two differ.
native_differ <- function (cases) {
  # (With options(mieco.trace_cases = TRUE) each case is named before it runs,
  # for the log of a machine where one of them ends R.)
  trace <- isTRUE(getOption('mieco.trace_cases'))
  ok <- vapply(seq_along(cases), function (i) {
    if (trace) { cat('case:', cases[[i]][[1L]], names(cases)[[i]], '\n'); utils::flush.console() }
    native_agrees(cases[[i]][[1L]], cases[[i]][-1L])
  }, NA)
  # What differs is printed, for the log of a machine that can't be had here.
  for (i in which(!ok)) {
    case <- cases[[i]]
    r <- call_outcome(do.call(case[[1L]], case[-1L], quote = TRUE))
    n <- call_outcome(do.call('native_call', c(list(case[[1L]]), case[-1L]), quote = TRUE))
    cat('native_differ:', case[[1L]], names(cases)[[i]], '\n')
    cat(paste0('  ', utils::head(utils::capture.output(print(all.equal(r, n))), 6L)), sep = '\n')
    # (Equal to all.equal(): then where the bits differ, a number at a time.)
    where <- function (a, b, at) {
      if (is.list(a) && is.list(b) && length(a) == length(b)) {
        for (k in seq_along(a)) where(a[[k]], b[[k]], paste0(at, '$', if (is.null(names(a))) k else names(a)[[k]]))
      } else if (is.double(a) && is.double(b) && length(a) == length(b)) {
        d <- which(!mapply(identical, a, b))
        if (length(d)) cat('   ', at, utils::head(sprintf('[%d] R %.17g native %.17g', d, a[d], b[d]), 3L), sep = '\n      ')
      } else if (!identical(a, b)) cat('   ', at, ': not the same (', class(a)[[1L]], ', ', class(b)[[1L]], ')\n', sep = '')
      for (k in union(names(attributes(a)), names(attributes(b))))
        if (!identical(attr(a, k), attr(b, k)) && !k %in% c('names', 'row.names')) where(attr(a, k), attr(b, k), paste0(at, '@', k))
    }
    if (isTRUE(all.equal(r, n))) tryCatch(where(r, n, ''), error = function (e) cat('    (', conditionMessage(e), ')\n'))
    for (part in c('warnings', 'messages', 'error', 'message'))
      if (!identical(r[[part]], n[[part]])) {
        cat('  R\'s', part, ':', utils::head(utils::capture.output(utils::str(r[[part]], give.attr = FALSE)), 6L), sep = '\n    ')
        cat('  native', part, ':', utils::head(utils::capture.output(utils::str(n[[part]], give.attr = FALSE)), 6L), sep = '\n    ')
      }
    if (is.double(r$value) && is.double(n$value) && length(r$value) == length(n$value)) {
      d <- which(!mapply(identical, as.list(r$value), as.list(n$value)))
      if (length(d)) cat('  values:', utils::head(sprintf('[%d] R %.17g native %.17g', d, r$value[d], n$value[d]), 4L), sep = '\n    ')
    }
  }
  names(cases)[!ok]
}

# The value of a call; of a function that draws what it computes, with the figure, as the
# core lays it out for a page of its own (numbers that no device has a part in).
DRAW_FNS <- c('plot_abundance', 'plot_composition', 'plot_frequency', 'plot_ternary', 'coda_dendrogram')
value_of <- function (fn, args) {
  # (Which method a name is; what is said of the method is the registries': test-registries.r.)
  if (startsWith(fn, 'match_')) return (do.call(fn, args, quote = TRUE)$id)
  if (!fn %in% DRAW_FNS) return (do.call(fn, args, quote = TRUE))
  value  <- NULL
  old    <- PLOT_CORE$r_colors
  on.exit(PLOT_CORE$r_colors <- old)
  PLOT_CORE$r_colors <- TRUE
  figure <- core_page(7, 7, function () value <<- withVisible(do.call(fn, args, quote = TRUE)))
  c(value, list(figure = figure))
}

# For the functions whose R code is gone, whose body is a call of the native one
# (native_fn(), R/native_call.r): what that code gave, in every case that was
# stored (data-raw/expected/native_stored.r), against what they give now. `file` is
# the family: tests/full/expected/native_<file>.rds. Returns the cases in which they
# no longer do, after printing the first few.
#
# The same on every platform: errors, warnings, messages, names, order, integers,
# logical values, text and what is missing are identical, and the numbers are within `tol` of
# their vector's size (on average: a digest keeps their weighted sum). That is
# 1e-9, and of the functions in STORED_TOL what their method can hold, whose
# last digits are of another maths library's logarithms.
# data-raw/perturb/stored_test.r runs this under every one of the survey's
# perturbations (plans/perturbation.md), which are the other platforms' stand-in.
STORED_TOL <- c(
  # A likelihood ratio near 0 is the difference of two likelihoods of 1e2 to 1e6, and its
  # p-value goes by the root of that.
  corncob = 1e-7, deseq2_lrt = 1e-8, edger_lrt = 1e-8,
  # The variance of a mixed logistic model of nearly separated samples: a flat maximum.
  maaslin3 = 1e-7,
  # An EM that stops at a change of 1e-4, with nearly separated samples in the zero part
  # (and da_test(), which calls it).
  metagenomeseq = 1e-7, da_test = 1e-7,
  # Coordinate descent, which stops at a change of `tol` (1e-8): of separated classes, whose
  # coefficients still grow there.
  elastic_net = 1e-6,
  # A likelihood of counts of 1e11 is the difference of numbers of 1e13: 3 digits after the
  # point are left of it, and the EM stops there.
  dmm = 1e-4,
  # The spread of cross-validation errors that are all but the same.
  rpca_joint = 1e-7,
  # Eigenvectors of eigenvalues that are close.
  diffusion_map = 1e-7 )
native_stored_differ <- function (file, tol = NULL, fns = NULL, path = file.path('..', 'expected', paste0('native_', file, '.rds'))) {
  ref   <- readRDS(path)
  requireNamespace('Matrix', quietly = TRUE)   # (Or the first of its tables loads it, and says so.)
  which <- seq_along(ref$fn)
  if (!is.null(fns)) which <- which[ref$fns[ref$fn] %in% fns]
  within <- function (fn) if (!is.null(tol)) tol else if (fn %in% names(STORED_TOL)) STORED_TOL[[fn]] else 1e-9
  args  <- function (i) stats::setNames(lapply(ref$args[[i]], function (k) ref$pool[[k]]), ref$names[[ref$named[[i]]]])
  out   <- function (i) call_outcome(value_of(ref$fns[[ref$fn[[i]]]], args(i)))
  ok <- vapply(which, function (i) {
    now <- native_digest(out(i))
    if (!identical(now$said, ref$said[[ref$heard[[i]]]])) return (FALSE)
    was <- ref$value[, i]
    identical(now$value[[1L]], was[[1L]]) || identical(now$value[[2L]], was[[2L]]) &&
      isTRUE(abs(now$value[[3L]] - was[[3L]]) <= within(ref$fns[[ref$fn[[i]]]]) * max(1, was[[4L]]))
  }, NA)
  bad <- which[!ok]
  for (i in utils::head(bad, 5L)) {
    a <- args(i)
    cat(file, 'case', i, ':', ref$fns[[ref$fn[[i]]]], substr(paste(deparse(a[setdiff(names(a), c('x', 'counts', 'data', 'dm', 'tree'))]), collapse = ' '), 1, 300), '\n')
    was <- ref$said[[ref$heard[[i]]]]
    now <- native_digest(o <- out(i))
    if (identical(was, now$said)) {
      same <- identical(now$value[[2L]], ref$value[2L, i])
      cat('  the value is another', if (same) sprintf('(its numbers, by %.2g of their size)', abs(now$value[[3L]] - ref$value[3L, i]) / max(1, ref$value[4L, i])) else '(and not in its numbers alone)', ':\n')
      utils::str(o$value, list.len = 12L, give.attr = FALSE)
    }
    else for (k in union(names(was), names(now$said))) if (!identical(was[[k]], now$said[[k]])) {
      cat('  it had `', k, '`:\n', sep = '')
      utils::str(was[[k]], give.attr = FALSE)
      cat('  and has:\n')
      utils::str(now$said[[k]], give.attr = FALSE)
    }
  }
  if (length(bad)) cat(file, ':', length(bad), 'of', length(which), 'stored cases differ\n')
  sprintf('%s %d', ref$fns[ref$fn[bad]], bad)
}

# An outcome (call_outcome()) as it is stored: `said`, all of it but the value; and
# of the value four numbers, for its size's sake: one that tells its bits, one that
# tells everything but its numbers (types, names, attributes and their order, what
# is missing), a weighted sum of its numbers, each vector's of its own size, and how
# many these are.
native_digest <- function (outcome) {
  mod   <- 65521
  steps <- function (n) (seq_len(n) * 7919) %% 524287 + 1
  hash  <- function (r) {   # Of bytes.
    r <- c(r, raw((-length(r)) %% 4L))
    v <- readBin(r, 'integer', length(r) / 4L, endian = 'big')
    v[is.na(v)] <- 0L
    sum((v %% mod) * steps(length(v)))
  }
  vecs <- list()
  bare <- function (x) {   # All but the numbers, which go into `vecs`.
    if (is.environment(x)) return (environmentName(x))
    if (is.function(x) || is.language(x)) {
      a <- attributes(x)
      a$srcref <- NULL
      return (list(typeof(x), if (is.symbol(x)) as.character(x) else { attributes(x) <- NULL; deparse(x, width.cutoff = 500L) }, lapply(a, bare)))
    }
    a <- attributes(x)
    if (isS4(x)) return (list('S4', lapply(a[sort(names(a), method = 'radix')], bare)))   # (Matrix's versions have slots in other orders.)
    x <- unclass(x)
    attributes(x) <- NULL
    if (is.double(x)) {
      vecs[[length(vecs) + 1L]] <<- x
      odd <- which(!is.finite(x))
      x <- list('double', length(x), odd, as.character(x[odd]))
    }
    else if (is.character(x)) {   # (Before R 4.0, deparse() writes `.Dim = ` for `dim = `.)
      x <- enc2utf8(x)
      for (k in which(grepl('structure(', x, fixed = TRUE)))
        for (w in list(c('.Dim = ', 'dim = '), c('.Dimnames = ', 'dimnames = '), c('.Names = ', 'names = '), c('.Label = ', 'levels = ')))
          x[[k]] <- gsub(w[[1L]], w[[2L]], x[[k]], fixed = TRUE)
    }
    else if (is.list(x))      x <- lapply(x, bare)
    list(x, if (length(a)) list(names(a), lapply(a, bare)))
  }
  value <- c(NA_real_, NA_real_, NA_real_, NA_real_)
  if ('value' %in% names(outcome)) {
    b    <- hash(serialize(bare(outcome$value), NULL, version = 2L)[-(1:14)])
    nums <- unlist(vecs) + 0   # (-0 is 0.)
    nums[is.nan(nums)] <- NaN
    nums[is.na(nums) & !is.nan(nums)] <- NA
    size <- vapply(vecs, function (v) { v <- abs(v[is.finite(v)]); if (length(v) && max(v) > 1e-9) max(v) else 1 }, 0)
    fin  <- is.finite(nums)
    sums <- sum((nums / rep(size, lengths(vecs)) * (steps(length(nums)) / 524288))[fin])
    value <- c(hash(writeBin(c(b, as.double(nums)), raw(), endian = 'big')), b, sums, length(nums))
  }
  list(value = value, said = outcome[setdiff(names(outcome), 'value')])
}

# Where `a` (R's) and `b` (the core's) differ, for whoever makes a function
# native: the path to each part that isn't the same, with both, and where only
# the order of the attributes differs, both orders.
#   native_where(alpha_ttest(x, g), native_call('alpha_ttest', x = x, groups = g))
native_where <- function (a, b, path = 'result') {
  same <- function (x, y) identical(x, y, attrib.as.set = FALSE)
  if (same(a, b)) return (invisible(TRUE))
  aa <- attributes(a); ab <- attributes(b); told <- FALSE
  if (!identical(names(aa), names(ab))) {
    cat(path, ' has the attributes\n  R:      ', paste(names(aa), collapse = ' '), '\n  native: ', paste(names(ab), collapse = ' '), '\n', sep = '')
    told <- TRUE
  }
  for (nm in intersect(names(aa), names(ab))) if (!same(aa[[nm]], ab[[nm]])) {
    native_where(aa[[nm]], ab[[nm]], paste0(path, '@', nm))
    told <- TRUE
  }
  if (is.list(a) && is.list(b)) for (i in seq_len(min(length(a), length(b)))) if (!same(a[[i]], b[[i]])) {
    native_where(a[[i]], b[[i]], paste0(path, '[[', if (is.null(names(a))) i else names(a)[[i]], ']]'))
    told <- TRUE
  }
  if (!told) {
    cat(path, 'differs\n')
    utils::str(unclass(a))
    utils::str(unclass(b))
  }
  invisible(FALSE)
}


#------------------------------------------------------------------------------
# The schema. Its source (tests/full/schema/) is no part of the package, whose
# core holds the entries made of it: use_schema_source('FN_RULES') gives a test
# file these names of it. And the core's evaluator in parts, for conditions, specs
# and entries that a test makes up.
#------------------------------------------------------------------------------
schema_source_env <- local({
  env <- NULL
  dir <- normalizePath(Filter(dir.exists, file.path(c('.', 'full', 'tests/full'), 'schema'))[1L])
  function () {
    if (is.null(env)) {
      load <- new.env()
      sys.source(file.path(dir, 'load.r'), load)
      env <<- load$schema_source(dir)
    }
    env
  }
})
use_schema_source <- function (..., into = parent.frame()) {
  list2env(mget(c(...), envir = schema_source_env(), inherits = FALSE), envir = into)
  invisible()
}

# Whether a condition holds for `values`, a list by argument, and what it is in words:
# list(holds, text, must, must_not, fact).
core_condition <- function (cond, values = list(), data = NULL, labels = NULL)
  schema_call('.condition', condition = cond, values = values, data = schema_frame(data), labels = labels)

# Whether it holds, where `value(nm)` is an argument's value.
core_holds <- function (cond, value) {
  of <- function (x) if (is.null(x$any)) c(x$param, x$above, x$constant_within, if (is.character(x$levels_below_samples)) x$levels_below_samples) else unlist(lapply(x$any, of))
  core_condition(cond, sapply(unique(of(cond)), value, simplify = FALSE))$holds
}

# A value against a spec, as mieco_check() has it: the value that the function would read,
# or the error.
core_value <- function (spec, value, data = NULL, labels = NULL, arg = 'a') {
  res <- schema_call('.check_value', arg = arg, spec = spec, value = value, data = schema_frame(data), labels = labels)
  if (length(res$problems)) stop_problems(res$problems)
  if (res$.same) value else res$value
}

# mieco_resolve() of an entry made up: `params`, a list of specs by name, and `rules`.
core_entry <- function (params, rules = NULL, args = list(), data = NULL, supplies = NULL, ...) {
  for (nm in names(params)) params[[nm]] <- c(list(name = nm), params[[nm]], if (is.null(params[[nm]]$type)) list(type = 'object'))
  entry <- c(list(fn = 'made_up', returns = list(), params = unname(params)), if (!is.null(rules)) list(rules = rules), list(...))
  schema_call('.resolve', fn = 'made_up', entry = entry, args = args, data = schema_frame(data), supplies = supplies)
}


# How the tests reach a kernel with a reference's own draws: the files of kernels/,
# beside this one.
for (f in list.files(file.path(dirname(Filter(Negate(is.null), lapply(sys.frames(), function (f) get0('ofile', envir = f, inherits = FALSE)))[[1L]]), 'kernels'), '[.]r$', full.names = TRUE)) source(f)
