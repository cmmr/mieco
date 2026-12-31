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
  plain values; and `parts`, for a result made of several tables, the
  tables `as.data.frame(x, part = )` gives, the default first (see
  [`as.data.frame.mieco()`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)):
  those that the function's results can have, of which one may lack some
  (`"pairwise"` without `pairwise = TRUE`; `"levels"`, and the name of a
  function's only table, without `split`). Where `plots_depend` is
  `TRUE`, the function chooses a result's plots, and their order, from
  what it holds: `plots` lists every one it can have, and the result's
  own `attr(x, ".mieco")$plots` the ones it has, the default first. A
  function that draws has `figure`, `TRUE`.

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

- `needs`: What the function needs of the data, beyond its arguments,
  when it needs anything: `values` (what the count table must hold:
  `"counts"` for a method that models whole-number counts), `tree`
  (`TRUE`: a phylogenetic tree of the features), `min_samples`,
  `min_features`, and `more_samples_than_features` (`TRUE`). A wrapper's
  depend on the method chosen: each of its choices has its own `needs`.
  What it needs of a column of the metadata is a rule on the argument
  that names it (see `rules`).
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  says which needs a summary of the data meets.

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
  function can't draw the result. A kind's `rules`, when it has any, are
  rules between those arguments, as the entry's own `rules` are
  ([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of a
  [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
  can't take `depth` with `by = "coverage"`);
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  applies them when given the `kind`. A kind that can be the result of a
  `split` (see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md))
  has `split`, when this plot can show one: `shows`, `"panels"` (a panel
  per level) or `"combined"` (one figure with the levels inside it);
  `shared_axes`, the axes that panels share by default; `one_figure`,
  when present, conditions (as an argument's `when`) on the arguments of
  the call that made the result: when all hold, the panels are one
  figure with a bar, box or curve per level, unless `shared_axes` is
  given
  ([`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)
  without `groups`); and `args`, the arguments that it takes beside the
  others for a split result. Without `split`, the plot of a split result
  is an error; with `split_only` (`TRUE`), only split results have the
  plot. The last of a split result's kinds is `"split"`:
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  takes the arguments of `split$args` when the `kind` has it. The entry
  of `"predict"` has `kinds` too: see "Predictions".

- `split`: For a function that can run within each level of a column
  (its argument `split`, see
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)):
  `max_columns`, the most columns it takes; `adjust`, whether it has
  p-values to adjust over the levels (`split_adjust`); and `plots`, how
  each plot of its results shows the levels, `"panels"` or `"combined"`,
  named by plot; those not named can't. A form offers the split only
  where this is present, with a `max_columns` above 0. It is 0 for a
  function that has no argument `split` but goes through the levels of
  its input when that is a split result: `follows` is then the input's
  name ([`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)'s
  `"ord"`). A wrapper's `adjust` is for all its methods; one that only
  some have is in those methods' own entries.
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
  which draws the panels itself, has the arguments for them as `args`,
  described as in `kinds`, and the axes that they share by default as
  `shared_axes`.
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
  too, which draws the levels as blocks of one figure.

- `takes_split`: For a function that takes a split result as its input:
  `"follows"`, it goes through the levels and gives a split result
  ([`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)); or
  `"reads"`, it reads every level into its own kind of answer
  ([`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)).
  Absent, a split result is an error that names
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md);
  the plots say it by kind (`kinds`).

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
  says that `depth` and `coverage` can't both be given. Rules whose
  conditions are about the data say what a method needs of a column of
  the metadata:
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)'s
  `groups` must have exactly 2 levels unless `contrast` or `pairwise` is
  given. A wrapper applies the rules of the method chosen, as
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  does. A rule may have `why`, the reason, as plain text, which the
  problem's message gives after its conditions:
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)'s
  rule that `metric = "bray"` forbids `norm` `"clr"`, `"rclr"` and
  `"log"` says that Bray-Curtis needs non-negative values, and what to
  use instead.

- `params`: One entry per argument, in the order of
  [`formals()`](https://rdrr.io/r/base/formals.html). A plot function's
  `...` (see `kinds`) has `to`, `"x"`.

- `schema_version`: The version of all this, a whole number, the same in
  every entry (see "Version").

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

  - `"columns"`: names of columns of `data` (where `forms` has
    `"counts"`, the columns make a second table, and logical ones, read
    as 0 and 1, pass for `"numeric"`);

  - `"features"`: features of the count table, by name, (1-based) index,
    or a logical vector;

  - `"levels"`: values of the column that the argument named in `of`
    names, such as `contrast`'s two groups (where `groups` isn't given,
    of `term`, else of the first term of `formula`); by number too,
    where `forms` has `"integer"`;

  - `"model"`: a model formula, which
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    also builds from parts (see "Models");

  - `"rank"`: the name of a rank of the taxonomy held by the counts (a
    phyloseq, rbiom, SummarizedExperiment or moxi object), such as
    `"Phylum"`;
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    checks it against `data$ranks`;

  - `"column_sets"`: named sets of columns of `data`, as a list of
    character vectors, such as
    `list(env = c("ph", "temp"), space = c("x", "y"))` (a JSON object of
    arrays), from `min_n` (2 when it is absent) to `max_n` sets; a set
    may also be a one-sided formula as text, such as
    `"~ log(ph) + temp"`;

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

- `default_columns`: For a `formula` that, when it is `NULL`, stands for
  the columns of `data` that can say something about the samples
  ([`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
  [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
  [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)):
  which. A list of `class` (`"any"`, or `"numeric"` for numeric columns
  alone); `except`, the argument whose column is left out; `min_values`,
  the fewest distinct values; and `min_mean_per_level`, the fewest
  samples per level, on average, of a categorical column.
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)'s
  `params` name the columns, given a summary of the data. See "Columns
  taken by default" in
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- `auto`: Present when the argument takes `"auto"`, which is then its
  `default`: what `"auto"` chooses from the data (the sentence of the
  help text that says so), as plain text.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  accept `"auto"` for it whatever its `type` and limits (and `NULL`,
  which means the same). The function says what it chose in a message of
  class `mieco_auto` (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).

- `choices`: The fixed choices, or, for a method, metric or
  normalization chosen by name, the rows of its registry
  ([`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md),
  [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md),
  [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)),
  each a list of the registry's columns with `fn`, the function that
  runs it (`NA` for a normalization), `aliases`, the other names it is
  known by and matched by (lower case, letters only, such as `"aldex"`
  for `dirmult_ttest` or `"adonis"` for `permanova`; `[]` for none:
  compare a query folded the same way), and `needs`, what it needs of
  the data (as an entry's `needs`; absent when nothing). The columns
  that list settings (`settings`, `default_settings` of the DA methods)
  are character vectors, `[]` for none. `from` then names the registry.
  Matching ignores case and accepts an unambiguous prefix (and, for a
  registry, its aliases). An argument whose `null` is present also
  accepts `NULL`, which is not among the `choices`: a form offers it as
  one more option, described by `null` (such as
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)'s
  `criterion`, chosen from `y`).

- `choices_in`: For an argument of a plot whose choices are in the
  result drawn: the column of `as.data.frame(x)` whose distinct values
  they are, such as `"pair"` for the pairs of groups of
  [`simper()`](https://cmmr.github.io/mieco/reference/simper.md)
  (`unique(as.data.frame(x)$pair)`); or, with `choices_part`, the column
  of that part of the result, such as `"bins"` for the groups whose bins
  [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md)'s
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  shows (`unique(as.data.frame(x, part = "bins")$group)`). `1`, the
  first column, for one that the data name: a split result's `panels`
  are the levels, `as.data.frame(x, part = "levels")[[1]]`. A result
  without the column (no `group`, when it was made without `groups`) has
  nothing to choose;
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
  given the result as `kind`, says so.

- `choices_not`: For an argument of a plot whose choices are the columns
  of `as.data.frame(x)`: those that aren't, such as `"feature"` and
  `"total"` for the `index` of
  [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  (`setdiff(names(as.data.frame(x)), choices_not)`).

- `choices_attr`: For an argument of a plot whose choices are the names
  of an attribute of the result drawn: that attribute, such as
  `"settings"` for the settings
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varied (`names(attr(x, "settings"))`). The `choices`, when there are
  any, are then every value the argument can take, of which a result has
  some.

- `min`, `max`, `exclusive_min`, `exclusive_max`: Numeric limits,
  inclusive unless the `exclusive_` field is `TRUE`.

- `min_n`: For `"column_sets"`, the fewest sets; absent, 2.

- `max_n`: How many values may be given; absent, any number. (Those of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)'s
  `max_features` may be numbers and `choices` together, as text:
  `c("0.3", "sqrt")`. Names of features, where `"features"` is among the
  `forms` of a number, may be any number: `n_features` of
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md).)

- `class`: For `"samples"` and `"columns"`, the kind of column.

- `of`: For `"levels"`, the argument whose column they are levels of
  (see `type`).

- `forms`: Other forms the argument accepts: `"logical"`, `"integer"`,
  `"number"`, `"string"`, `"choice"`, `"values"`, `"columns"`,
  `"features"`, `"matrix"`, `"table"`, `"list"`, `"function"`,
  `"formula"`, `"dist"`, `"counts"`, `"tree"`, `"ordination"`,
  `"result"`. (`"list"` of a `"string"`, as the `col` of
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md):
  each value may have a name.)

- `model`: For `"model"`: which parts the function accepts (see
  "Models").

- `to`: For the `...` of a wrapper: the argument that chooses the method
  whose own arguments `...` takes, as listed by `mieco_schema()` for the
  method's `fn`. For the `...` of a plot function, `"x"`: the arguments
  are those of the kind of `x`, in the entry's `kinds`.

- `vary`: For the `...` of
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
  `TRUE`: the method's settings that it can vary (the `settings` of its
  choice of `test`) take several values (`NA` among them is the base
  run's), or `TRUE`, as well as the method's one value.

- `via`: For the `...` of
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
  `"da_test"`: the wrapper whose arguments after its selector (`groups`,
  `data`, `given`, `formula`) the `...` takes too, as the base run.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  take them, with that wrapper's rules and its check of the method's
  design. For the `...` of
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
  `"random_forest"`: the function some of whose arguments it takes,
  which `choices` names; `default`, a list by name, has the defaults
  that are others here than there.

- `r_only`: `TRUE` when only an R caller can give it: an R object, or a
  setting of the host, such as `cpus`.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  refuses it.

- `when`: Conditions under which the argument has an effect and may be
  given, all of which must hold, so that a form can hide a control from
  its `when` alone. They include the entry's rules that forbid the
  argument, turned round:
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md)'s
  `n_neighbors` has `list(param = "radius", is_null = TRUE)`, as
  `radius` rules it out; and a rule that, when the argument is given,
  requires others to have some values. Each names a `param` and `is`
  (its value is one of these), `not` (it is none of these), `not_null`
  (it is not `NULL`), `is_null` (it is `NULL`), `min` and `max` (it is a
  number within these, inclusive unless `exclusive_min` or
  `exclusive_max` is `TRUE`), or, for an argument that takes several
  values, `some` (at least one of its values is one of these: the
  `patterns` for which
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  has `nodes`) or `none` (no value is). `above` names another argument,
  whose number it is greater than
  ([`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md)'s
  `n_neighbors`, than its `perplexity`); it holds when either isn't a
  number, such as `"auto"`. (`is` never holds for several values.) A
  condition `any` instead holds when any of its conditions does:
  `pseudocount` of
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) has
  an effect when `norm` takes logs or the `metric` does,
  `list(list(any = list(list(param = "norm", is = c("clr", "log")), list(param = "metric", is = c("aitchison", "philr_distance")))))`.
  Conditions about the data, for an argument of type `"samples"` (the
  column it names, as `data` describes it, or the values): `n_levels`
  (exactly this many distinct values, a numeric column's `n_distinct`
  too), `max_levels` (numeric, or at most this many levels),
  `min_levels` (at least this many levels; a numeric column holds),
  `class` (`"categorical"` or `"numeric"`), `min_per_level` (every level
  has at least this many samples), `complete` (`TRUE`: no missing
  values; on `data`, in no column of it), `ordered` (`TRUE`: numeric, or
  a factor, whose levels have an order), `levels_below_samples` (fewer
  levels, or a numeric column's distinct values, than this share of the
  samples, rounded down: a number, or the name of the argument that
  holds it, such as
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md)'s
  `boot_fraction`) and `constant_within` (the same in all the samples of
  each level of the column that the argument it names holds, by that
  column's `constant`, such as the `groups` of
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  in each of its `plots`; of a `formula`, no tested term, outside
  `Condition()`, has only variables that change). A condition about the
  data that a summary of the data can't settle holds.
  `inst/schema/conditions.json` holds test cases of every kind (see
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)).

- `methods`: For an argument of a kind's drawing function that only the
  results of some methods use, their ids: of an ordination, `biplot`
  draws the constraints of `dbrda`, `capscale`, `rda` and `cca`;
  `centroids` theirs and the groups of `plsda`, `splsda` and `oplsda`;
  `links` joins features of `pca`, `rpca` and `rpca_phylo`; `scaling`
  rescales the biplots of those and of `rda`, `cca` and `ca`; `target`
  is for `procrustes`, the
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
  function's own results; `arrows` takes the
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  of every method but the embeddings (`tsne`, `umap`, `pacmap`, `phate`,
  `largevis`, `isomap` and `diffusion_map`); and in
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  `groups`, `data`, `axes`, `legend` and `col` apply to
  [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md)'s
  trajectories alone.

- `made_by`: For an argument of type `"result"`: the functions whose
  results it takes, which a program runs as a step before, such as
  `"ord_biplot"` for the `arrows` of an ordination's
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

- `note`: Anything else a caller needs to know.

## Predictions

`mieco_schema("predict")` describes the command `mieco predict`
([`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md)),
which is
[predict()](https://cmmr.github.io/mieco/reference/predict.mieco.md) of
a fitted model for new samples. It is given by this name alone, and is
not in the list of entries, whose names are the package's functions. Its
`params` are the `model` (the `object` of
[`predict()`](https://rdrr.io/r/stats/predict.html)) and the `counts`,
and its `kinds`, named by the kinds of model, have the arguments that
each kind takes beside these (`args`), and the help page that says more
(`page`).
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
and
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
given the model as `kind`, judge a call by them.

## Models

An argument of type `"model"` is a one-sided formula over the columns of
`data`, such as `~ status * age + (1 | subject)`. Its `model` field says
what the function accepts beyond fixed terms and their interactions:
`random` (`"none"`, `"intercept"` for one random intercept such as
`(1 | subject)`, or `"slopes"` for random slopes of one numeric variable
too, such as `(day | subject)`), `condition` (whether `Condition()`
terms, partialled out first, are accepted) and `splines` (whether
natural spline terms, `splines::ns(day, 3)`, are), and for
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
`smooths` (mgcv's smooth terms, such as `s(day, by = group)`, are
accepted; given in the formula only), and for
[`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
`columns` (column names, `c("pH", "depth")`, are accepted for the
formula of those columns, `~ pH + depth`). A web form can give
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
the parts instead of a formula:

    list(
      terms        = c("status", "age"),
      interactions = list(c("status", "age")),
      splines      = list(list(var = "day", df = 3)),
      random       = list(group = "subject", slope = "day", correlated = TRUE),
      condition    = "batch" )

## Version

`schema_version` changes when the schema's *shape* does, so that a
program that reads the schema may have to change with it: when a field
is added, taken out or renamed, in an entry or in anything it holds;
when a field holds another type of value than before, or several where
it always held one; and when there is a new word for an argument's
`type` or among its `forms`. It doesn't change when a function, an
argument, a choice, a rule or a text is added or changed. mieco's own
tests hold the two together.

- 1: The fields described here.

## In other languages

The entries are the C core's, and so are
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
and
[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md):
Python's `mieco.schema()`, `mieco.check()` and `mieco.resolve()`, and
the command line's `mieco schema` and `mieco check`, give what these
functions do.

## As a file

`system.file("schema", "schema.json", package = "mieco")` holds the
entries of every function as JSON, for a program that has none of these,
with the rows of the registries that `from` names and the references
that those cite. To be shorter, it has each distinct argument once: an
entry's `params` are keys of its `arguments`, and the `choices` of an
argument with `from` are the ids of the registry's rows. Its `about`
says the rest.

## See also

[`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
for the state of a form (which arguments apply, which methods the data
rule out, every problem);
[`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
to check a request;
[`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
to summarize data;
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
#> [1] TRUE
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
#> [1] TRUE
#> 
#> $parts
#> [1] "scores" "axes"   "levels"
#> 
#> $predict
#> [1] FALSE
#> 

    # The kinds of result plot_scatter() draws, and the form of one.
    p <- mieco_schema('plot_scatter')
    names(p$kinds)
#>  [1] "abundance_classes" "alpha_gam"         "alpha_test"       
#>  [4] "assembly"          "beta_partition"    "cohesion"         
#>  [7] "coinertia"         "core_features"     "decontam"         
#> [10] "decontam_not"      "diablo"            "distance_decay"   
#> [13] "network"           "ord"               "procrustes_test"  
#> [16] "random_forest"    
    vapply(p$kinds$ord$args, `[[`, '', 'name')
#>  [1] "groups"     "data"       "axes"       "loadings"   "biplot"    
#>  [6] "centroids"  "target"     "legend"     "col"        "pch"       
#> [11] "scaling"    "links"      "ellipses"   "conf_level" "hulls"     
#> [16] "spiders"    "fill"       "arrows"     "..."       

    # Every function described.
    length(mieco_schema())
#> [1] 392
```
