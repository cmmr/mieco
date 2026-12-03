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

  The name of an exported function, such as `"da_test"` or
  `"plot_scatter"`. `NULL` (the default) describes every exported
  function.

## Value

With `fn`, one entry, a list. Without, a named list of entries, one per
function, so that `names(mieco_schema())` lists the functions described.
Every entry is made of lists, character, numeric and logical vectors,
and `NULL`s only, so that any JSON library writes it (jsonlite's
`toJSON(x, auto_unbox = TRUE, null = "null")`, for instance).

## Entries

Each entry has:

- `fn`: The function's name.

- `returns`: What it returns: `class`, the result's R classes, such as
  `c("mieco", "data.frame")`; for a mieco result, `kind`, its kinds
  (`attr(x, ".mieco")$kind`, most specific first, see
  [mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
  and `plots`, the `plot_*()` functions that can draw it (their
  suffixes, the default first: `"scatter"` is
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
  and `as_data_frame` and `predict`, whether
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) give more than the
  plain values. Where `plots_depend` is `TRUE`, the function chooses a
  result's plots, and their order, from what it holds: `plots` lists
  every one it can have, and the result's own `attr(x, ".mieco")$plots`
  the ones it has, the default first. A function that draws has
  `figure`, `TRUE`.

- `input`: The type of the first argument, when it is an R object:
  `"counts"`, `"dist"`, `"alpha"`, `"result"`, ....

- `count_values`: For a function that takes a count table, what values
  the table may hold, in the words of the registries' `input` column
  ([`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)):
  `"counts"` (whole numbers only: the function refuses other values, or
  models counts), `"proportions"` (any non-negative values, of which
  only each sample's relative abundances matter), `"abundances"` (any
  non-negative values, read as they are) or `"absolute"` (absolute
  abundances). These are observed from the function with its defaults.
  For a wrapper, such as
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
  `"method"`: the method chosen decides, and `count_values_by` names the
  argument that chooses it, whose choices each have an `input`.

- `wrapper`: For a method that a wrapper runs: the `wrapper` (such as
  `"da_test"`) and the method's `id` there.

- `plot`, `kinds`: For a function that draws results,
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and the others of
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  and
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md):
  `plot`, the plot (`"scatter"`), and `kinds`, named by the kinds of
  result it draws, each a list of `page` (the help page on that kind's
  plots, such as `"ord_plots"`), `default` (whether this is the kind's
  default plot), `plots` (every plot of the kind, the default first) and
  `args`: the arguments it takes after `x` for this kind and this plot,
  described as `params` are:
  `mieco_schema("plot_scatter")$kinds$ord$args` for an ordination. A
  result is drawn as the first of its kinds (`attr(x, ".mieco")$kind`)
  that has plots at all; when `kinds` doesn't name that one, the
  function can't draw the result.

- `rules`: Constraints between arguments, when there are any: a list of
  rules, each with `when` (conditions, as for an argument, all of which
  must hold for the rule to apply; absent, it always applies) and one or
  more of `one_of` (exactly one of these is set), `any_of` (at least one
  is), `requires` (each is set) and `forbids` (none is given). Their
  elements are argument names, or conditions. A name is set when it is
  given, or its default is, other than `NULL`; for `forbids`, only a
  value given counts. A condition is met by the value given, else the
  default. For example,
  [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)'s
  `list(when = list(list(param = "depth", not_null = TRUE)), forbids = "coverage")`
  says that `depth` and `coverage` can't both be given.

- `params`: One entry per argument, in the order of
  [`formals()`](https://rdrr.io/r/base/formals.html). A plot function's
  `...` (see `kinds`) has `to`, `"x"`.

## Arguments

Every argument has `name`, `type` and `desc`, the first sentence of its
text in the help page. The other fields are there only when they apply.
All text is plain, ready to show as it is: code is in backticks, and the
help pages' mathematics is written with Unicode symbols ("samples x
features" with a multiplication sign, Greek letters, `_` and `^` for
sub- and superscripts), never as markup.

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
  method's `fn`. For the `...` of a plot function, `"x"`: the arguments
  are those of the kind of `x`, in the entry's `kinds`.

- `r_only`: `TRUE` when only an R caller can give it: an R object, or a
  setting of the host, such as `cpus`.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  refuses it.

- `when`: Conditions under which the argument has any effect, all of
  which must hold: each names a `param` and `is` (its value is one of
  these), `not` (it is none of these), `not_null` (it is not `NULL`), or
  `min` and `max` (it is a number within these, inclusive unless
  `exclusive_min` or `exclusive_max` is `TRUE`).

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
#> [1] "mieco" "dist" 
#> 
#> $kind
#> [1] "dist"
#> 
#> $plots
#> [1] "heatmap"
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

    # What pcoa() returns, and the plots that draw it.
    mieco_schema('pcoa')$returns
#> $class
#> [1] "mieco"  "matrix" "array" 
#> 
#> $kind
#> [1] "ord"
#> 
#> $plots
#> [1] "scatter"
#> 
#> $as_data_frame
#> [1] FALSE
#> 
#> $predict
#> [1] FALSE
#> 

    # The kinds of result plot_scatter() draws, and the form of one.
    p <- mieco_schema('plot_scatter')
    names(p$kinds)
#>  [1] "alpha_test"      "assembly"        "beta_partition"  "cohesion"       
#>  [5] "core_features"   "decontam"        "decontam_not"    "diablo"         
#>  [9] "network"         "ord"             "procrustes_test" "random_forest"  
    vapply(p$kinds$ord$args, `[[`, '', 'name')
#>  [1] "groups"     "data"       "axes"       "loadings"   "biplot"    
#>  [6] "centroids"  "target"     "legend"     "col"        "pch"       
#> [11] "scaling"    "links"      "ellipses"   "conf_level" "hulls"     
#> [16] "spiders"    "fill"       "..."       

    # Every function described.
    length(mieco_schema())
#> [1] 344
```
