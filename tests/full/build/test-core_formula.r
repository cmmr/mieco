# (Build tier.) The core's model formulas (src/core/formula.h) against every
# vector of plans/formula_spec.md: text and integers exactly, and numbers to
# the bit but where core_formula.r gives a tolerance. R's own functions are
# not asked here: the core was written from the specification alone, and a
# question that it leaves open goes to the specification (plans/core_formula.md).

if (!requireNamespace('jsonlite', quietly = TRUE)) exit_file('jsonlite is not installed')

source('../core_formula.r')
spec <- formula_spec()

all_of <- function (part, check, id = function (k) if (is.null(k$id)) k$formula else k$id) {
  bad <- lapply(part, check)
  for (k in which(lengths(bad) > 0L)) expect_true(FALSE, info = paste(c(id(part[[k]]), part[[k]]$formula, bad[[k]]), collapse = '\n'))
  expect_identical(sum(lengths(bad) > 0L), 0L)
}

all_of(spec$cases, function (k) check_case(k, spec$frames))
all_of(spec$names,    check_name, function (k) k$name)
all_of(spec$codings,  check_coding, function (k) paste(k$coding, k$n))
all_of(spec$scope,    check_scope)
all_of(spec$drop,     check_drop)
all_of(spec$new_data, function (k) check_new_data(k, spec$frames))
all_of(spec$mieco,    function (k) check_mieco(k, spec$frames))

# How far the numbers were off: bit-identical but for polynomial contrasts
# and, perhaps, a mean's last digit.
expect_identical(WORST$by[['design']],    0)
expect_identical(WORST$by[['new data']],  0)
expect_identical(WORST$by[['da_design']], 0)
expect_true(max(WORST$by) <= 5e-13, info = paste(names(WORST$by), WORST$by, collapse = '; '))


# What the vectors don't have: the message of section 2, which names the part
# at fault as the user wrote it where it has no text of its own (3.3).
main  <- spec$frames$main
says  <- function (what, ...) core_formula(what, ...)$error$message
THE_SET <- paste0(
  '`: a formula takes columns of `data`, arithmetic on them in I(), and the functions log(), log2(), log10(), log1p(), exp(), sqrt(), ',
  'abs(), scale(), poly(), ns(), bs(), cbind() and factor(). Add the values to `data` as a column of their own, and name that.' )
holds <- function (f, part) expect_identical(says('terms', formula = f), paste0('`formula` can\'t hold `', part, THE_SET), info = f)
holds('~ a + sin( x )',                 'sin(x)')
holds('~ a*cut(x,breaks=2) + b',        'cut(x, breaks = 2)')
holds('~ X[ok, , drop = FALSE] - 1',    'X[ok, , drop = FALSE]')
holds('~ b + d$x',                      'd$x')
holds('~ I(sin(x))',                    'sin(x)')
holds('~ a + (rank(x) | b)',            'rank(x)')
holds('~ Condition(a + relevel(b)) + x', 'relevel(b)')
holds('~ x %% 2 + a',                   'x%%2')
holds('~ ..1',                          '..1')
expect_identical(says('terms', formula = '~ log(poly(x, 2))'),
                 '`formula` can\'t hold `poly(x, 2)` within another function: poly() makes several columns, which must be a variable of its own.')

# mieco's own functions say first that a name lacks its backticks (8.5).
expect_identical(says('da_design', formula = '~ a + Age (yr)', data = main),
                 'Not found in `data`: \'yr\'. In a formula, write a column whose name is not syntactic in backticks, such as ~ `Age (yr)`.')
expect_identical(says('batch_covariates', formula = '~ a + (x | b)', data = main), '`formula` can\'t have random effects such as `(x | b)` here.')

# What mieco's own functions ask of a formula (section 11: 7, 9 and 10) are
# settings, and off where R's behaviour is wanted.
expect_identical(says('terms', formula = '~ a + 2', plain_errors = 1L), '`formula` can\'t hold the number 2: only 0 and 1, for the intercept, are terms.')
expect_identical(says('terms', formula = '~ a^b', plain_errors = 1L), 'The power in `formula` must be a whole number of 2 or more, as in `(a + b)^2`.')
expect_identical(says('terms', formula = '~ a + offset(z)', no_offset = 1L), '`formula` can\'t hold `offset()`: this model has no offsets.')
expect_identical(says('terms', formula = '~ (a + b + c)^3', max_terms = 6L), '`formula` has more than 6 terms.')
expect_null(says('terms', formula = '~ (a + b + c)^3', max_terms = 7L))

# Data that do not fit.
expect_identical(says('design', formula = '~ a + nobody', data = main), 'Not found in `data`: \'nobody\'')
expect_identical(says('design', formula = '~ I(s*2)', data = main), '`formula` can\'t hold `I(s * 2)`: \'s\' is not a numeric column of `data`.')
expect_identical(says('design', formula = '~ a', data = main, contrasts = 'contr.none'), 'There are no contrasts called "contr.none".')
expect_identical(says('design', formula = '~ o', data = data.frame(o = factor(1:97, ordered = TRUE))),
                 'orthogonal polynomials cannot be represented accurately enough for 96 degrees of freedom')
expect_identical(says('design', formula = '~ .', data = structure(list(a = 1:3, a = 1:3), names = c('a', 'a'), class = 'data.frame', row.names = 1:3)),
                 'duplicated name \'a\' in data frame using \'.\'')
expect_identical(says('model_design', formula = '~ a + I(x/x)', data = main), '`I(x/x)` in `formula` is not a number in some samples, as log(-1) and 0/0 are not.')
expect_identical(says('da_design', formula = '~ a + log(i)', data = main), '`log(i)` in `formula` is infinite in some samples, as log(0) and 1/0 are.')
expect_identical(says('da_design', formula = '~ I(1/x)', data = data.frame(x = c(1, 2, 3)), standardize = 1L), paste(
                 '`I(1/x)` in `formula` is infinite in some samples, as log(0) and 1/0 are. With `standardize = TRUE`, it is of the standardized values:',
                 'use `standardize = FALSE`.'))

# Arithmetic (5.4), missing values and the sign of a remainder included.
d <- data.frame(x = c(5.5, -5.5, NA, NaN, 0), y = c(2, 2, 2, 2, 0), l = c(TRUE, FALSE, NA, TRUE, TRUE))
calc <- function (e) core_formula('design', formula = paste0('~ 0 + I(', e, ')'), data = d, na = 'pass')$design[, 1L]
expect_identical(calc('x %% y'),   c(1.5, 0.5, NA, NaN, NaN))
expect_identical(calc('x %/% y'),  c(2, -3, NA, NaN, NaN))
expect_identical(calc('x %% -y'),  c(-0.5, -1.5, NA, NaN, NaN))
expect_identical(calc('x^0 + l'),  c(2, 1, NA, 2, 2))
expect_identical(calc('1/y - -x'), c(6, -5, NA, NaN, Inf))
expect_identical(calc('2^-y^2'),   c(rep(1/16, 4), 1))

# Rows, and the levels they have.
now <- core_formula('model_design', formula = '~ a + s', data = main, rows = c(1L, 2L, 4L, 5L), strata = 'c')
expect_identical(colnames(now$x), c('ar', 'sC', 'sa'))
expect_identical(as.vector(now$x), c(-0.5, 0.5, -0.5, 0.5, -0.25, 0.75, -0.25, -0.25, 0.5, -0.5, -0.5, 0.5))
expect_identical(now$strata, c(1L, 2L, 0L, 1L))

# A standardized column, as scale() has it.
now <- core_formula('da_design', formula = '~ z + a', data = main, standardize = 1L)
expect_equal(as.vector(now$x[, 2L]), as.vector(scale(main$z)), tolerance = 1e-15)
expect_identical(says('da_design', formula = '~ k', data = data.frame(k = rep(0.1, 5)), standardize = 1L),
                 'A numeric variable in `formula` has a single value, so it can\'t be standardized: \'k\'')

# Random slopes' columns (8.4).
slopes <- function (f) core_formula('formula_random', formula = f, slopes = 1L, data = main)
expect_identical(colnames(slopes('~ a + (x + I(x^2) | b)')$z), c('(Intercept)', 'x', 'I(x^2)'))
expect_identical(slopes('~ a + (c | b)')$error$message,
                 'Random slopes are of a numeric variable: `c` is factor. For a random intercept per level, use `(1 | c)`.')
expect_identical(slopes('~ a + (x + I(x^2) + I(x^3) + I(x^4) | b)')$error$message,
                 'Random slopes `(x + I(x^2) + I(x^3) + I(x^4) | b)` have 5 columns with the intercept; at most 4 can be estimated here. Use fewer degrees of freedom.')

# A model's parts, splines among them.
parts <- function (...) core_formula('schema_model', model = list(...), data = SCHEMA_DATA)
expect_identical(parts(terms = 'a', splines = list(list(var = 'Age (yr)', df = 4), list(var = 'x')))$text, '~ a + splines::ns(`Age (yr)`, 4) + splines::ns(x, 3)')
expect_identical(parts(random = list(group = 'x', slope = 'a'))$error$message, '`formula` must name numeric columns: a is not.')

# An error as the core's callers raise it.
expect_error(core_formula('raise', formula = '~ a + sin(x)'), 'can\'t hold `sin(x)`', fixed = TRUE, class = 'mieco_input_error')
