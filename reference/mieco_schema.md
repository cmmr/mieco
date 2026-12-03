# Describe mieco's Functions for Other Programs

A machine-readable description of what each mieco function returns and
what each of its arguments accepts: its type, its fixed choices (or the
registry they come from), its numeric limits, whether `NULL` is allowed
and what it means, and where choices that depend on the data come from
(columns of `data`, levels of `groups`, features, tree tips). A program
that builds on mieco, such as a web interface, can draw an input control
for every argument from it and check a request with
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
without calling the function.

## Usage

``` r
mieco_schema(fn = NULL)
```

## Arguments

- fn:

  The name of a function, such as `"da_test"` or `"plot.mieco_ord"` (a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method).
  `NULL` (the default) describes every exported function and every
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.

## Value

With `fn`, one entry, a list. Without, a named list of entries, one per
function, so that `names(mieco_schema())` lists the functions described.
Every entry is made of lists, character, numeric and logical vectors,
and `NULL`s only, so that any JSON library writes it (jsonlite's
`toJSON(x, auto_unbox = TRUE, null = "null")`, for instance).

## Entries

Each entry has:

- `fn`: The function's name.

- `returns`: What it returns: `class`, the result's classes, its own
  first; `kind`, its kind from
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)
  (absent for a result that has none); and `plot`, `as_data_frame` and
  `predict`, whether those methods exist for it. For a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method,
  `kind` is `"plot"`.

- `input`: The type of the first argument, when it is an R object:
  `"counts"`, `"dist"`, `"alpha"`, `"result"`, ....

- `wrapper`: For a method that a wrapper runs: the `wrapper` (such as
  `"da_test"`) and the method's `id` there.

- `rules`: Constraints between arguments, when there are any: `one_of`
  (exactly one of these is set), `any_of` (at least one is), or `when`
  (conditions, as for an argument) with `requires` (these must then be
  set) or `forbids` (these must then be `NULL`).

- `params`: One entry per argument, in the order of
  [`formals()`](https://rdrr.io/r/base/formals.html).

## Arguments

Every argument has `name`, `type` and `desc`, the first sentence of its
text in the help page. The other fields are there only when they apply.

- `type`: One of:

  - `"logical"`, `"integer"`, `"number"`, `"string"`;

  - `"choice"`: one of `choices`;

  - `"samples"`: one value per sample, given as the name of a column of
    `data` (whose kind `class` gives: `"categorical"`, `"numeric"` or
    `"any"`) or as the values;

  - `"columns"`: names of columns of `data`;

  - `"features"`: features of the count table, by name, (1-based) index,
    or a logical vector;

  - `"levels"`: values of the column that the argument named in `of`
    names, such as `contrast`'s two groups;

  - `"model"`: a model formula, which
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    also builds from parts (see "Models");

  - `"counts"`, `"dist"`, `"tree"`, `"ordination"`, `"alpha"` (alpha
    diversity values), `"result"` (a result of another function),
    `"table"`, `"list"`, `"function"`, `"metadata"`, `"object"`,
    `"dots"` (`...`): R objects, which a program supplies itself
    (`r_only`).

- `required`: `TRUE` when the argument has no default.

- `default`: The default, when it is a value. For a `"choice"` whose
  default lists the choices, as
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) reads it, the
  first.

- `default_expr`, `default_note`: A default that is an expression, such
  as [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), and
  what it means.

- `null`: Present when `NULL` is accepted: what it means (the sentence
  of the help text that says so, where there is one).

- `choices`: The fixed choices, or, for a method, metric or
  normalization chosen by name, the rows of its registry
  ([`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md),
  [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md),
  [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)),
  each a list of the registry's columns with `fn`, the function that
  runs it (`NA` for a normalization). `from` then names the registry.
  Matching ignores case and accepts an unambiguous prefix (and, for a
  registry, its aliases).

- `min`, `max`, `exclusive_min`, `exclusive_max`: Numeric limits,
  inclusive unless the `exclusive_` field is `TRUE`.

- `max_n`: How many values may be given; absent, any number.

- `class`: For `"samples"` and `"columns"`, the kind of column.

- `of`: For `"levels"`, the argument whose column they are levels of.

- `forms`: Other forms the argument accepts: `"logical"`, `"integer"`,
  `"number"`, `"string"`, `"choice"`, `"values"`, `"columns"`,
  `"features"`, `"matrix"`, `"table"`, `"list"`, `"function"`,
  `"formula"`, `"dist"`, `"counts"`, `"tree"`, `"ordination"`,
  `"result"`.

- `model`: For `"model"`: which parts the function accepts (see
  "Models").

- `to`: For the `...` of a wrapper: the argument that chooses the method
  whose own arguments `...` takes, as listed by `mieco_schema()` for the
  method's `fn`.

- `r_only`: `TRUE` when only an R caller can give it: an R object, or a
  setting of the host, such as `cpus`.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  refuses it.

- `when`: Conditions under which the argument has any effect, all of
  which must hold: each names a `param` and `is` (its value is one of
  these) or `not_null`.

- `note`: Anything else a caller needs to know.

## Models

An argument of type `"model"` is a one-sided formula over the columns of
`data`, such as `~ status * age + (1 | subject)`. Its `model` field says
what the function accepts beyond fixed terms and their interactions:
`random` (`"none"`, `"intercept"` for one random intercept such as
`(1 | subject)`, or `"slopes"` for random slopes of one numeric variable
too, such as `(day | subject)`), `condition` (whether `Condition()`
terms, partialled out first, are accepted) and `splines` (whether
natural spline terms, `splines::ns(day, 3)`, are). A web form can give
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
the parts instead of a formula:

    list(
      terms        = c("status", "age"),
      interactions = list(c("status", "age")),
      splines      = list(list(var = "day", df = 3)),
      random       = list(group = "subject", slope = "day", correlated = TRUE),
      condition    = "batch" )

## See also

[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
to check a request;
[`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)
and
[`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
for the methods each wrapper runs.

## Examples

``` r
    x <- mieco_schema('beta_div')
    x$returns
#> $class
#> [1] "mieco_dist" "dist"      
#> 
#> $kind
#> [1] "distances"
#> 
#> $plot
#> [1] TRUE
#> 
#> $as_data_frame
#> [1] FALSE
#> 
#> $predict
#> [1] FALSE
#> 
    vapply(x$params, `[[`, '', 'type')
#>  [1] "counts"  "choice"  "choice"  "choice"  "number"  "number"  "number" 
#>  [8] "tree"    "dist"    "integer" "choice"  "integer"

    # The metrics, with their registry's columns.
    metric <- x$params[[2]]
    metric$choices[[1]][c('id', 'name', 'phylo')]
#> $id
#> [1] "weighted_beta_mntd"
#> 
#> $name
#> [1] "Abundance-Weighted Beta Mean Nearest Taxon Distance"
#> 
#> $phylo
#> [1] TRUE
#> 

    # Every function described.
    length(mieco_schema())
#> [1] 390
```
