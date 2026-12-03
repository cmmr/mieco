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
mieco_check(fn, args = list(), data = NULL)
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
  metadata; or a list with any of `columns` (named by column, each a
  list with `class`, `"numeric"` or `"categorical"`, and for a
  categorical column its `levels`), `features` (the feature names),
  `tips` (the tree's tip labels) and `n_samples`, which can come from
  JSON.

## Value

The arguments in `args`, as the function would read them: a method,
metric or normalization's name replaced by its id (`"Mann-Whitney"` by
`"da_wilcoxon"`), a choice's prefix by the choice, whole numbers as
integers, and a model given as parts by its formula, as a string. An
invalid argument is an error of class `mieco_input_error` whose `arg`
names it.

## Details

The checks: each argument's type, number of values, choices and limits;
column names against `data`, and their kind; levels; features; whether a
model's parts are ones the function accepts; and the `rules` between
arguments. For a wrapper, such as
[`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
arguments beyond its own are checked against the chosen method's entry.
A phylogenetic metric or method with no tree is left to the function,
which knows whether the data carry one.

## See also

[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)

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
```
