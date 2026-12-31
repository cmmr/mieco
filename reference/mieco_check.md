# Check a Request Against mieco's Function Descriptions

Checks the arguments of a call of a mieco function against its
[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
entry, without running it, so that a program can refuse a bad request
before passing it on, with a message that names the argument and what it
accepts. The function itself still checks its arguments when it runs:
`mieco_check()` catches what can be known from the arguments and a
summary of the data.

## Usage

``` r
mieco_check(
  fn,
  args = list(),
  data = NULL,
  kind = NULL,
  supplies = NULL,
  labels = NULL
)
```

## Arguments

- fn:

  The name of a function described by
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md).

- args:

  A named list of the arguments to check, as they would be passed to
  `fn`, such as one read from JSON. Arguments not given take their
  defaults. Arguments that only an R caller can give (`r_only` in the
  schema: the data, `cpus`, ...) are refused.

- data:

  What is known of the data: `NULL` (the default) for nothing, so that
  only the arguments themselves are checked; a data frame of sample
  metadata; or a list, which can come from JSON, as
  [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
  makes it, with any of `columns` (named by column, each a list with
  `class`, `"numeric"` or `"categorical"`; for a categorical column its
  `levels`, `n`, the samples of each level, and `factor`, whether its
  levels have an order; for a numeric column `n_distinct`, its number of
  distinct values; `n_missing`, the samples without a value; and
  `constant`, the columns that are the same in all the samples of each
  of its values), `features` (the feature names) and `n_features`,
  `tips` (the tree's tip labels) and `tree` (whether there is a tree),
  `ranks` (the ranks of the counts' taxonomy, for an argument of type
  `"rank"`), `n_samples` and `values` (what the count table holds:
  `"counts"`, `"proportions"` or `"abundances"`), and `keys` (the
  columns that a moxi file's keys name, by `subject`, `time`, `batch`
  and `controls`: see
  [mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)).

- kind:

  For a function that draws results
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and the others of
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  and
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)):
  the result to draw, or its kinds (`attr(x, ".mieco")$kind`, such as
  `c("deseq2", "da", "features")`), whose arguments `args` are checked
  against. A plot that the result doesn't have is an error. `NULL` (the
  default) checks each argument against every kind of result that the
  function draws, and accepts it when one accepts it. And so for
  `"predict"`, of the fitted model.

- supplies:

  The arguments that the caller will give the function itself, not in
  `args`: those only an R caller gives (`r_only` in the schema), such as
  `c("counts", "data", "tree")`, the others of which are taken as not
  given; and any other whose value is not for `args`, such as a second
  table for
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)'s
  `y`, which is then not missing. A rule that needs one of a set
  (`any_of`, `one_of`) then asks for one the caller can give, and a rule
  on one of them is judged. `NULL` (the default): whether such an
  argument is given is not known, and a rule that depends on one is left
  to the function; but `...`, which a web caller can't give, is never
  given (so
  [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
  needs `formula`).

- labels:

  The caller's words for the arguments and their choices, for the
  error's message, as for
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  (see its "Labels"). `NULL` (the default): R's names.

## Value

The arguments in `args`, as the function would read them: a method,
metric or normalization's name replaced by its id (`"Mann-Whitney"` by
`"da_wilcoxon"`), a choice's prefix by the choice, whole numbers as
integers, and a model given as parts by its formula, as a string. An
invalid argument is an error of class `mieco_input_error` whose `arg`
names it. The error has fields for a program too: `code`, what is wrong
whatever the words of the message; the `columns` of the metadata,
`levels` and `features` concerned, where there are any; and `problems`,
every problem of the request, as
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
lists them, whose section "Codes" has the codes.

## Details

The checks: each argument's type, number of values, choices and limits;
column names against `data`, and their kind; levels; features; whether a
model's parts are ones the function accepts; and the `rules` between
arguments, the method's among them; and the `needs` of the function, or
of the method, metric or normalization chosen, that `data` can settle (a
tree, whole-number counts, the samples and features, a column's levels
and missing values). For a wrapper, such as
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
arguments beyond its own are checked against the chosen method's entry,
and its rules apply too; for a plot function, against the arguments of
the kind of result in `kind`. What `data` doesn't say is left to the
function, as is a rule that depends on an argument only an R caller
gives (such as `tree`, or `counts`), and such an argument in what a rule
requires or forbids.

`mieco_check()` and
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
share one evaluator: `mieco_check()` fails with the first of the
problems that
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
reports.

What only the function itself finds, when it runs, is what the summary
doesn't hold: whether samples and tables match by name, values that a
method can't take (a sample without counts, a constant covariate, a
design whose columns depend on each other), a file or an object that is
damaged, and what is found on the way (no convergence).

Text is only read, as a name, a value or a formula, and never run as R
code.

## See also

[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
[`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)

## Examples

``` r
    meta <- data.frame(status = c('a', 'b', 'a', 'b'), age = c(30, 41, 52, 63))

    mieco_check('da_test', list(test = 'Mann-Whitney', groups = 'status'), meta)
#> $test
#> [1] "da_wilcoxon"
#> 
#> $groups
#> [1] "status"
#> 

    mieco_check('alpha_lm', list(
      formula = list(terms = c('status', 'age'), interactions = list(c('status', 'age'))) ), meta)
#> $formula
#> [1] "~ status + age + status:age"
#> 

    try(mieco_check('pcoa', list(correction = 'none', n_axes = 0)))
#> Error : `n_axes` must be at least 1.

    # What is wrong, for a program.
    e <- tryCatch(
      mieco_check('da_test', list(test = 'da_wilcoxon', groups = 'sex'), meta),
      mieco_input_error = function (e) e )
    e[c('arg', 'code', 'columns')]
#> $arg
#> [1] "groups"
#> 
#> $code
#> [1] "unknown_column"
#> 
#> $columns
#> [1] "sex"
#> 

    # A plot of an ordination.
    mieco_check('plot_scatter', list(groups = 'status', ellipses = 'conf'), meta, kind = 'ord')
#> $groups
#> [1] "status"
#> 
#> $ellipses
#> [1] "confidence"
#> 
    try(mieco_check('plot_volcano', list(), kind = 'ord'))
#> Error : plot_volcano() cannot draw a result of kind "ord", whose plots are plot_scatter(), plot_rank(), plot_curve().
```
