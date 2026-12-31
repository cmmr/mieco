# Resolve a Request Against mieco's Function Descriptions

Everything a form needs to draw itself for a function of mieco, given
the values chosen so far and a summary of the data: which arguments have
an effect and which are required now, which methods the data rule out
and why, and every problem that stands in the way of running the call.
Where
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
stops at the first problem, `mieco_resolve()` never stops on a bad
request (only on a bad `fn`): it reports them all. The two share one
evaluator, so they can't disagree:
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
fails exactly when `mieco_resolve()`'s `ok` is `FALSE`, with its first
problem.

## Usage

``` r
mieco_resolve(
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

  A named list of the arguments chosen so far, as they would be passed
  to `fn` (see
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)).

- data:

  What is known of the data: `NULL`, a data frame of sample metadata, or
  a list as
  [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
  makes it, with any of `columns`, `features`, `tips`, `ranks`,
  `n_samples`, `n_features`, `tree`, `values` and `keys` (see "Data").

- kind:

  For a function that draws results: the kinds of the result to draw, or
  the result (see
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)).
  `NULL` (the default) judges each argument against every kind that the
  function draws.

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

  The caller's words for the arguments, and for their choices, in the
  messages (see "Labels"): a list named by argument, each a label
  (`"Normalization"`) or a list of `label` and `choices`, labels named
  by choice (`list(label = "Transform", choices = c(log = "Log"))`).
  `NULL` (the default): messages name the arguments as R does, in
  backticks, and quote the choices.

## Value

A list:

- `fn`: The function.

- `method`: For a wrapper (such as
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)), the
  function of the method chosen (given, or the default), such as
  `"linda"`; otherwise `NULL`.

- `ok`: `TRUE` when the request has no problem.

- `args`: When `ok`, the arguments as
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  returns them; otherwise `NULL`.

- `problems`: Every problem found, in the order
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  would report them, each a list of `arg` (the argument it is about, or
  `NULL` for one about the data alone), `message` (a sentence) and
  `type`: `"missing"` (a required argument, or one that a rule requires
  given the others, has no value), `"invalid"` (a value is refused) or
  `"data"` (the data don't meet a need of the function or of the method
  chosen); `code`, what is wrong, for a program (see "Codes"); and,
  where it is about any, `columns` (of the metadata), `levels` (of a
  column) and `features`: their names.

- `notes`: What the data say of a request that can run, each a list of
  `arg`, `message` (a sentence) and, for `split`, `levels`: the levels
  that will have no result, each with the reason that the result will
  give (too few samples, or one group; judged on `data`, so a level can
  still fail when it runs). When no level can have a result, that is a
  problem.

- `params`: Named by argument, every argument of the call but `...`: the
  function's own (for a plot function with `kind`, the kind's; for
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)'s
  too, as its `...`'s `via` says) and, for a wrapper, the method's own
  arguments that `...` passes on. Each is a list of `active` (whether it
  has an effect: its `when` holds and no rule forbids it, for the values
  given and the defaults; and, for a wrapper, whether the method's
  `design` uses it), `why` (a sentence saying why it has no effect, or
  `NULL`), `required` (`TRUE` when the schema or a rule requires it
  now), `default`, and `r_only` (`TRUE` for an argument only an R caller
  gives, such as `data` or `tree`: a web caller supplies it itself,
  where it is `active`, and never sends it in `args`); and
  `default_columns`, for a `formula` that isn't given and then stands
  for columns of `data` (see
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)),
  a list of `columns`, those that the function will use, and `left_out`,
  why the others are not, named by column (`"one value"`): judged each
  on its own, from `data`; absent when `data` doesn't say.

- `choices`: Named by argument, for every argument whose choices are a
  registry's (a wrapper's method, a metric, a normalization), and every
  other argument of fixed choices that a rule of the function names
  (such as
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md)'s
  `transform`), a list named by the choices (their ids), each `NULL` or
  a sentence saying why the data, or the other arguments, rule that
  choice out
  (`"Needs a phylogenetic tree of the features, which the data don't have."`,
  `` "`norm` can't be \"clr\" when `transform` is \"log\"." ``). A
  choice is judged with its own defaults and the values given of the
  arguments it shares. The choices a function never takes are not
  offered at all (see
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)).

All sentences are plain text, ready to show; code is in backticks.

## Data

`data` may say, as
[`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
makes it: `columns`, named by column of the sample metadata, each with
`class` (`"categorical"` or `"numeric"`), and for a categorical column
its `levels`, `n` (the samples of each level, in the order of `levels`),
`n_missing` (the samples without a value) and `factor` (`TRUE` for a
factor, or any column whose `levels` are in an order that means
something, as
[`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
needs; `FALSE` for other text); for a numeric column, `n_distinct` (its
number of distinct values: a function that reads numbers as groups has
as many, so `n_levels` and `levels_below_samples` count them) and
`n_missing`; `features` and `n_features`; `tips` (the tree's tip labels)
and `tree` (whether there is a tree; `TRUE` when `tips` are given);
`n_samples`; `ranks`; and `values`, what the count table holds:
`"counts"` (whole numbers), `"proportions"` or `"abundances"`. For a
moxi object or file it also has `keys`, the columns that the file's keys
name:
`list(subject = "patient", time = "day", batch = "run", controls = "samp_category")`,
or fewer. When key defaults are on
([mieco_key_defaults](https://cmmr.github.io/mieco/reference/mieco_key_defaults.md)),
an argument that isn't given and that one of these stands for is then in
the `args` that come back, with a note that says so. A moxi object as
`data` says its own. A need or a condition that the summary can't
settle, for want of the fact it is about, is taken to be met.

## Needs

What a function or method needs of the data beyond its arguments is its
schema entry's `needs`, and each registry choice's: `values` (the values
the count table must hold: `"counts"` for a method that models
whole-number counts), `tree` (a phylogenetic tree), `min_samples`,
`min_features` and `more_samples_than_features`. What it needs of a
column of the metadata is a rule on the argument that names it (see
[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
"Entries"): a class, a number of levels, samples in every level, no
missing values.

## Codes

A problem's `code` doesn't change with the wording of its message, nor
with `labels`. More may be added.

|  |  |  |
|----|----|----|
| Code | The problem | Fields |
| `missing` | An argument is needed: always, with the others given, or one of a set |  |
| `unknown_argument` | The function (or the method, or the plot of this kind of result) has no such argument |  |
| `r_only` | Only an R caller can give it |  |
| `null` | `NULL` isn't accepted |  |
| `wrong_type` | The value is of another type |  |
| `wrong_length`, `too_many` | Another number of values is wanted; more than the argument takes |  |
| `out_of_range` | A number beyond the limits |  |
| `not_a_choice` | None of the choices |  |
| `unknown_column` | The metadata has no such column | `columns`: those it lacks |
| `column_type` | A column is not of the class wanted | `columns` |
| `unknown_level` | No level of the column | `levels`: those that aren't; `columns` |
| `unknown_feature`, `unknown_rank` | The data have no such feature, or rank | `features` |
| `formula` | A formula that can't be read, or holds what the function doesn't take | `columns` |
| `conflict` | A value, or an argument, that can't go with the others |  |
| `design` | What the method chosen doesn't take of `groups`, `given` and `formula` |  |
| `column_levels` | A column has too many levels, or too few | `columns` |
| `level_samples` | A level has too few samples | `columns`, `levels` |
| `missing_values` | A column has missing values | `columns` |
| `column_order` | A column's categories have no order | `columns` |
| `column_varies` | A column changes within the levels of another | `columns`: it, and the other |
| `split_column` | `split` is by a column that the call uses otherwise | `columns` |
| `split_levels`, `split_empty` | A split of too many levels; one that leaves no level with a result | `columns` |
| `data_values`, `data_tree`, `data_samples`, `data_features` | What the function or method needs of the table: its values, a tree, samples, features |  |
| `bad_request`, `bad_data`, `bad_kind` | `args` or `supplies`, `data`, or `kind` can't be read, or the result has no such plot |  |

## Labels

A form shows its controls under labels of its own, and its choices under
names. Given `labels`, every message that `mieco_resolve()` and
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
compose (the problems, `params`' `why`, `choices`' reasons) names an
argument by its label, and a choice by the label given for it, else, for
a registry's choice, by the registry's `name` (`"Centered Log Ratio"`
for `"clr"`); an argument or choice without one keeps R's words
(`` `norm` ``, `"clr"`). So
`` "`norm` can't be \"clr\" when `transform` is \"log\"." `` becomes
`"Normalization can't be CLR when Transform is Log."` with
`labels = list(norm = list(label = "Normalization", choices = c(clr = "CLR")), transform = list(label = "Transform", choices = c(log = "Log")))`.
Without `labels` the messages are as they always were. Errors that a
function raises when it runs keep R's words.

## See also

[`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
for the descriptions;
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
to check a request;
[`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
to summarize data.

## Examples

``` r
    meta <- data.frame(
      treatment = rep(c('a', 'b', 'c', 'd', 'e', 'f'), each = 4),
      age       = seq(20, 66, by = 2) )

    # A two-group test, of six groups.
    x <- mieco_resolve('alpha_test', list(test = 'alpha_wilcoxon', groups = 'treatment'), meta)
    x$ok
#> [1] FALSE
    x$problems[[1]]$message
#> [1] "`groups` must have exactly 2 levels when `contrast` is not given and `pairwise` is FALSE: \"treatment\" has 6 levels."

    # The tests these data allow.
    Filter(Negate(is.null), x$choices$test)
#> $alpha_wilcoxon
#> [1] "`groups` must have exactly 2 levels when `contrast` is not given and `pairwise` is FALSE: \"treatment\" has 6 levels."
#> 
#> $alpha_ttest
#> [1] "`groups` must have exactly 2 levels when `contrast` is not given and `pairwise` is FALSE: \"treatment\" has 6 levels."
#> 
#> $alpha_cor
#> [1] "`groups` must be numeric: \"treatment\" is categorical."
#> 
#> $alpha_clme
#> [1] "`groups` must be a factor, its levels in order, or numeric: \"treatment\" has categories without an order."
#> 

    # The method's own arguments, and which apply.
    x$params$contrast$active
#> [1] TRUE
    x$params$p_adjust$why
#> [1] "Only used when `pairwise` is TRUE or `split` is given."

    # A DA test needs whole-number counts.
    y <- mieco_resolve('da_test', list(test = 'deseq2', groups = 'treatment'),
                       list(values = 'proportions'))
    y$problems[[1]]$message
#> [1] "`test = \"deseq2\"`: Needs whole-number counts; the table holds proportions."

    # In a form's words.
    z <- mieco_resolve('maaslin2', list(groups = 'treatment', norm = 'clr'), meta,
                       labels = list(
                         norm      = 'Normalization',
                         transform = list(label = 'Transform', choices = c(log = 'Log')) ))
    z$problems[[1]]$message
#> [1] "Normalization can't be Centered Log Ratio when Transform is Log."
```
