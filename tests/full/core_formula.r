# Shared by both tiers' test-core_formula.r: the core's model formulas
# (src/core/formula.h), through the test-only C_core_formula, and the vectors
# of plans/formula_spec.md that say what they must give.

core_formula <- function (what, ...) .Call(C_core_formula, what, list(...))

# tests/full/expected/formula_spec.json, with its frames as data frames.
formula_spec <- function (file = '../expected/formula_spec.json') {
  spec <- jsonlite::fromJSON(file, simplifyVector = FALSE)
  spec$frames <- lapply(spec$frames, spec_frame)
  spec
}

# JSON's null, and "NaN", "Inf" and "-Inf", of a list of numbers.
spec_numbers <- function (x) vapply(x, function (v)
  if (is.null(v)) NA_real_ else if (is.character(v)) switch(v, `NaN` = NaN, `Inf` = Inf, `-Inf` = -Inf) else as.double(v), 0)
spec_strings <- function (x) vapply(x, function (v) if (is.null(v)) NA_character_ else v, '')

spec_frame <- function (f) {
  cols <- lapply(f$columns, function (k) switch(k$type,
    double    = spec_numbers(k$values),
    integer   = as.integer(spec_numbers(k$values)),
    logical   = as.logical(spec_numbers(k$values)),
    character = spec_strings(k$values),
    structure(as.integer(spec_numbers(k$codes)), levels = spec_strings(k$levels),
              class = if (k$type == 'ordered') c('ordered', 'factor') else 'factor') ))
  names(cols) <- vapply(f$columns, `[[`, '', 'name')
  structure(cols, class = 'data.frame', row.names = seq_len(f$n))
}


#------------------------------------------------------------------------------
# What differs, as text; none: character(0). Numbers must be the same to the
# bit, except where `tol` is given (the file does not keep the sign of a zero,
# so -0 is 0 here). The largest difference seen is kept in WORST.
#------------------------------------------------------------------------------
WORST <- new.env()
WORST$by <- numeric(0)

differs <- function (what, now, want) {
  if (identical(now, want)) return (character(0))
  show <- function (x) substr(paste(deparse(x), collapse = ' '), 1L, 200L)
  sprintf('%s: %s, not %s', what, show(now), show(want))
}

differs_numbers <- function (what, now, want, tol = 0, group = what) {
  now <- as.vector(now)
  if (length(now) != length(want)) return (sprintf('%s: %d values, not %d', what, length(now), length(want)))
  # NA is not NaN.
  odd <- !is.finite(want) | !is.finite(now)
  if (!identical(now[odd], want[odd])) return (sprintf('%s: other missing or infinite values', what))
  off <- if (all(odd)) 0 else max(abs(now[!odd] - want[!odd]))
  WORST$by[[group]] <- max(off, if (group %in% names(WORST$by)) WORST$by[[group]])
  if (off > tol) sprintf('%s: off by %g', what, off) else character(0)
}

ints <- function (x) as.integer(unlist(x))
strs <- function (x) as.character(unlist(x))
mat  <- function (x) as.double(unlist(lapply(x, spec_numbers)))

differs_terms <- function (now, want) c(
  differs('variables', now$variables, strs(want$variables)),
  differs('labels',    now$labels,    strs(want$labels)),
  differs('order',     now$order,     ints(want$order)),
  differs('intercept', now$intercept, ints(want$intercept)),
  differs('response',  now$response,  ints(want$response)),
  differs('offset',    now$offset,    if (!is.null(want$offset))    ints(want$offset)),
  differs('condition', now$condition, if (!is.null(want$condition)) ints(want$condition)),
  differs('rows',      now$rows,      strs(want$rows)),
  differs('factors',   as.vector(now$factors), ints(want$factors)),
  differs('dim(factors)', dim(now$factors), c(length(want$rows), length(want$factors))) )

# A matrix as a node gives it, against its columns' names, terms and values.
differs_matrix <- function (now, want, tol, group, x = 'x', columns = 'columns') c(
  differs(columns, if (ncol(now)) colnames(now) else character(0), strs(want[[columns]])),
  if (x == 'x' && !is.null(want$assign)) differs('assign', attr(now, 'assign'), ints(want$assign)),
  differs_numbers(x, now, mat(want[[x]]), tol, group) )

# Polynomial contrasts are not computed as R does (section 6.1): to 1e-12.
# All else is copies and products.
poly_tol <- function (contrasts) if ('contr.poly' %in% strs(contrasts)) 1e-12 else 0

differs_design <- function (now, want, group = 'design') {
  ctr <- attr(now$design, 'contrasts')
  c(differs_matrix(now$design, want, poly_tol(want$contrasts), if (poly_tol(want$contrasts)) 'polynomials' else group),
    differs('contrasts', ctr, if (!is.null(want$contrasts)) lapply(want$contrasts, `[[`, 1L)),
    differs('rows', now$rows, ints(want$rows)))
}


#------------------------------------------------------------------------------
# One vector of each part of the file.
#------------------------------------------------------------------------------
case_args <- function (k, frames) c(
  list(formula = k$formula),
  if (!is.null(k$frame))      list(data = frames[[k$frame]]),
  if (!is.null(k$na))         list(na = k$na),
  if (!is.null(k$contrasts))  list(contrasts = k$contrasts[[1L]], contrasts_ordered = k$contrasts[[2L]]),
  if (!is.null(k$keep_order)) list(keep_order = 1L) )

check_case <- function (k, frames) {
  args   <- case_args(k, frames)
  design <- !is.null(k$design) || identical(k$error$stage, 'design')
  now    <- do.call(core_formula, c(if (design) 'design' else 'terms', args))
  if (!is.null(k$outside)) return (differs('stage', now$error$stage, 'outside'))
  if (!is.null(k$error)) return (c(
    differs('stage', now$error$stage, k$error$stage),
    if (k$error$stage != 'parse') differs('message', now$error$message, k$error$r) ))
  if (!is.null(now$error)) return (paste('error:', now$error$message))
  c(differs_terms(now$terms, k$terms), if (!is.null(k$design)) differs_design(now, k$design))
}

check_name <- function (k) {
  now <- core_formula('names', x = k$name)
  # (Its label from R; the name back from that.)
  c(differs('code', now$code, k$label), differs('back', now$back, k$name),
    differs('label', core_formula('terms', formula = paste('~', k$label))$terms$labels, k$label))
}

check_coding <- function (k) {
  now <- core_formula('contrasts', levels = letters[seq_len(k$n)], contrasts = k$coding)
  c(differs('columns', now$suffix, if (length(k$columns)) strs(k$columns) else as.character(seq_len(k$n - 1L))),
    differs_numbers('x', now$x, mat(k$x), if (k$coding == 'contr.poly') 1e-12 else 0, k$coding))
}

check_scope <- function (k) differs('droppable', core_formula('scope', formula = k$formula)$droppable, strs(k$droppable))

check_drop <- function (k) {
  now <- core_formula('drop', formula = k$formula, drop = ints(k$drop))
  c(differs('left', now$text, k$left), differs_terms(now$terms, k$terms))
}

check_new_data <- function (k) {
  now <- core_formula('design', formula = k$formula, data = spec_frame(k$new), na = 'pass', xlevels = lapply(k$xlevels, strs))
  if (!is.null(k$error)) return (differs('message', now$error$message, k$error$r))
  if (!is.null(now$error)) return (paste('error:', now$error$message))
  differs_design(now, k$design, 'new data')
}

# Where R stops with an error of its own, the core has the message that the
# specification proposes (section 11, question 8).
CONDITION_HERE <- '`formula` can\'t have `Condition()` terms here: add the variable as a term, to adjust for it.'
RANDOM_HERE    <- '`formula` can\'t have random effects such as `(1 | b)` here.'
OWN_WORDS <- c(
  `model_design-main-23` = '`Condition()` can\'t be taken out of a formula.', `model_design-main-47` = RANDOM_HERE,
  `da_design-main-24`    = CONDITION_HERE,                                    `da_design-main-26`    = RANDOM_HERE,
  # R's parser says where it stopped, in these two.
  `schema_model-text-05` = '`formula` is not a formula. In a formula, write a column whose name is not syntactic in backticks, such as ~ `Body Site`.',
  `schema_model-text-07` = '`formula` is not a formula.' )

# The metadata of the schema_model cases.
SCHEMA_DATA <- data.frame(a = 'u', x = 1, `Body Site` = 'v', `Age (yr)` = 2, check.names = FALSE, stringsAsFactors = FALSE)

check_mieco <- function (k, frames) {

  args <- list(formula = k$formula)
  if (!is.null(k$frame)) args$data <- frames[[k$frame]]
  for (a in c('strata', 'groups')) if (!is.null(k[[a]])) args[[a]] <- k[[a]]
  if (isTRUE(k$allow_empty)) args$allow_empty <- 1L
  if (isTRUE(k$slopes))      args$slopes <- 1L
  if (k$fn == 'schema_model') args <- list(model = if (is.null(k$parts)) k$formula else spec_parts(k$parts), data = SCHEMA_DATA)
  now  <- do.call(core_formula, c(k$fn, args))
  want <- k$result

  if (!is.null(k$error)) {
    own <- k$id %in% names(OWN_WORDS)
    return (c(
      differs('message', now$error$message, if (own) OWN_WORDS[[k$id]] else k$error$message),
      if (!own || k$fn == 'schema_model') c(
        differs('class', now$error$class, k$error$class),
        differs('arg',   now$error$arg,   k$error$arg),
        differs('columns', now$error$columns, if (!is.null(k$error$columns)) strs(k$error$columns)) )))
  }
  if (!is.null(now$error)) return (paste('error:', now$error$message))

  # Means (R's are of long double sums) and polynomials.
  tol <- 1e-12
  switch(k$fn,
    model_design = c(
      differs('term_labels', now$term_labels, strs(want$term_labels)),
      differs_matrix(now$x, want, tol, 'model_design'),
      if (is.null(want$z)) differs('z', now$z, NULL) else differs_matrix(now$z, want, tol, 'model_design', 'z', 'z_columns'),
      differs('strata', now$strata, if (!is.null(want$strata)) ints(want$strata)) ),
    da_design = c(
      differs('term_labels', now$term_labels, strs(want$term_labels)),
      differs_matrix(now$x, want, 0, 'da_design'),
      differs('xlevels', if (length(now$xlevels)) now$xlevels, if (length(want$xlevels)) lapply(want$xlevels, strs)),
      differs('intercept', now$intercept, ints(want$intercept)),
      differs('factors', now$factors, lapply(want$factors, ints)),
      differs('term', if (now$term >= 0L) label_name(now$term_labels[[now$term + 1L]]), want[['term']]) ),
    batch_covariates = differs_matrix(now$x, want, tol, 'batch_covariates'),
    formula_random = c(
      differs('fixed',  now$fixed,  want$fixed),
      differs('random', now$random, want$random),
      differs('slopes', now$slopes, want$slopes),
      differs('term',   now$term,   want$term),
      differs('diag',   isTRUE(now$diag), isTRUE(want$diag)) ),
    schema_model = differs('text', now$text, want) )
}

spec_parts <- function (p) if (is.list(p) && is.null(names(p)) && all(vapply(p, is.atomic, NA))) unlist(p) else if (is.list(p)) lapply(p, spec_parts) else p
