# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



#------------------------------------------------------------------------------
# Names that are not syntactic: columns such as "Body Site", "Age (yr)" or
# "pH:water", and features, samples and levels named anything. Any name is
# accepted, and results carry the names as given. Term labels and
# coefficients write a variable as R's model.matrix() does, in backticks
# ("`Body Site`", "`Body Site`oral"); columns, attributes and messages
# name it as it is.
#
#   name_code()      a name as R writes it in code: backticked unless
#                    syntactic.
#   label_name()     the column named by a term label of one variable
#                    ("`Body Site`" -> "Body Site").
#   formula_lang()   a formula given as text, parsed; a column's own name
#                    stands for that column.
#   backtick_hint()  for a formula's error: how to write a column whose
#                    name is not syntactic.
#------------------------------------------------------------------------------


# `x` as R writes it in code and in term labels: in backticks when it is
# not a syntactic name.
name_code <- function (x) {
  bt <- !is.na(x) & make.names(x) != x
  x[bt] <- paste0('`', x[bt], '`')
  x
}


# The column that a term label of one variable names: without the
# backticks of a name that is not syntactic. Other labels ("log(x)",
# "a:b") are returned as they are.
label_name <- function (x) sub('^`([^`]*)`$', '\\1', x)


# A formula given as text, as a call to `~` (NULL when it doesn't parse).
# Text without "~" is its right-hand side ("a + b"), except that the name
# of one of the columns `cols` stands for that column, so that
# formula = "Body Site" names it as groups = "Body Site" would.
formula_lang <- function (txt, cols = NULL) {
  if (!grepl('~', txt, fixed = TRUE)) {
    if (txt %in% cols) return (call('~', as.name(txt)))
    txt <- paste('~', txt)
  }
  tryCatch(str2lang(txt), error = function (e) NULL)
}


# For an error about the formula `txt` (text, or a formula): when it holds,
# without backticks, the name of one of the columns `cols` that is not
# syntactic, a sentence saying to write it in backticks (after `lead`, to
# end the message's last sentence); else ''.
backtick_hint <- function (txt, cols, lead = '') {
  if (inherits(txt, 'formula')) txt <- paste(deparse(txt, width.cutoff = 500L), collapse = ' ')
  if (!is.character(txt) || length(txt) != 1L || is.na(txt) || !length(cols)) return ('')
  cols <- cols[!is.na(cols) & make.names(cols) != cols & nzchar(cols)]
  bare <- txt
  for (c in cols[order(-nchar(cols))]) bare <- gsub(paste0('`', c, '`'), '', bare, fixed = TRUE)
  # Without spaces, which a parsed formula loses: ~ Age (yr) is ~Age(yr).
  sp  <- function (s) gsub('[[:space:]]', '', s)
  hit <- cols[vapply(cols, function (c) grepl(sp(c), sp(bare), fixed = TRUE), logical(1))]
  if (!length(hit)) return ('')
  paste0(
    lead, ' In a formula, write a column whose name is not syntactic in backticks, ',
    'such as ~ ', name_code(hit[[1L]]), '.' )
}


# `txt`, a formula written as text, as a formula with environment `env`; an
# input error, `msg` (with backtick_hint()), when it isn't one.
text_formula <- function (
    txt, cols = NULL, env = globalenv(),
    msg = '`formula` must be a formula, such as `~ a + b`.', arg = 'formula' ) {
  f <- formula_lang(txt, cols)
  if (!is.call(f) || !identical(f[[1L]], as.name('~')))
    stop_input(msg, backtick_hint(txt, cols), arg = arg)
  f <- eval(f)
  environment(f) <- env
  f
}


# The column names of `data` when it is a table, for backtick_hint() and
# formula_lang(); else NULL.
data_cols <- function (data) if (is.data.frame(data) || is.matrix(data)) colnames(data)


# The error of text that isn't a formula, for the functions of
# model_design().
FORMULA_MSG <- '`formula` must be a formula, such as `~ treatment + ph`.'
