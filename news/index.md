# Changelog

## mieco 0.1.0

- In the moxi files that mieco writes, no two axes, matrices, trees or
  classifications have the same name, and letter case tells no two
  apart: moxi 0.10.0 takes no other files. The coordinates of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) are the
  matrix `pcoa`, as before, and its components the axis `pcoa_cols`,
  which was called `pcoa` too. An axis made for the columns of any other
  matrix is `<matrix>_cols` and not `<matrix>_columns`. Result files of
  ordinations that were written before can’t be read any more: run the
  command again.

  - A name that something else in the file has gets `_2`, `_3` and so
    on. Columns of the metadata whose names differ in letter case alone,
    `Age` and `age`, become `Age` and `age.1`.
  - Of a BIOM table whose metadata have such names,
    [`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
    and the command line take the later as `site_1`, with a warning. And
    metadata called `taxon` whose values are numbers, which was an
    error, are a column.
  - Of a file with several trees, or classifications, of the features
    and none called `phylogeny` (`taxonomy`), the first is used, and a
    warning says which. None was used.
  - [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)’s
    objects print as a tree, in the form of moxi’s own program.

- `mieco convert` from a moxi file to a moxi file keeps all that the
  file holds, but for what the call replaces. With `--data` or `--tree`
  it made a new study of the counts alone: attributes, `title` among
  them, other matrices, tables of subjects and the history were gone
  without a word.

  - `--data` takes the place of all columns of the samples. A column
    that says what the file’s does stays as it is, and what the file
    says of a column holds for a new one of its name: its unit, the
    table that it refers to.
  - `--tree` takes the place of the tree of the features. Its tips that
    are no features of the file are left out, and said. They were added
    to the features.
  - `file::matrix` names the matrix that the new file uses by default.
  - What can’t be kept is said in a note, for a BIOM table too, which
    has no place for most of what a moxi file holds. So does
    [`write_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
    of a moxi object.
  - A result file as `--counts` is converted whole, with its result. Its
    table of counts was all that was written.

- A moxi file that comes from others has their hashes in `derived_from`,
  their histories, and a step for what was done, of `mieco convert` and
  Python’s `Dataset.save()` as of the functions. A step has the hashes
  of the files that were read (`inputs`) and, for a function, its
  references (`citations`).

  - In a result file, a tree given beside a moxi file takes the place of
    that file’s. It was left out.
  - A step also says what it ran with (`environment`: the system, the
    versions of mieco, of its core and of R, Python or the program in C,
    and of the packages that take part), and how long it took
    (`duration`, in seconds: of a function, its own call, without
    reading and writing files; of a conversion, until the file is
    written).
    [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
    in R knows the duration of a result of the last 64 calls of the
    session, and leaves it out of any other.

- `Dataset.save()` in Python and `mieco convert` write the same content
  for the same study, in the same order. Two files of one study are not
  the same bytes, though, and their hashes differ, also when one command
  is run twice: they say when they were written, how long it took and
  with what, and arrays that a file has already are copied as they are
  and not compressed again. With the environment variable
  `SOURCE_DATE_EPOCH`, a command gives the same bytes on every run, as
  before: the time is that, and no duration is recorded.

- In a moxi file, the attributes and the columns of the history that the
  format registers have the types that it gives them:
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  refuses one in which `title` is a number.

- [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md),
  [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
  and
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  have a Galaxy tool and an nf-core module each. The figure is the main
  output, as SVG, PDF or PNG, of any size (a PNG of any resolution); the
  table that it draws is the second.

  - They are visualizers of the QIIME 2 plugin too: the page has the
    figure, to download as SVG, PDF or PNG, and its table.
    `plot-abundance` and `plot-composition` take a
    `FeatureData[Taxonomy]`, a rank of which `--p-feature-groups` names.

- On the command line, in both programs, more of what R takes:

  - `mieco plot_abundance --n_features Blautia Roseburia` draws the
    features named, and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    accepts them;
  - colours by name:
    `plot_composition --col Other=black Blautia=#ff0000`, and
    `--col control=black fibre=red` of `plot_ternary`,
    `coda_dendrogram`, `plot_curve` of
    [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
    and `plot_log_ratio`;
  - `plot_ternary --parts a=Blautia a=Roseburia b=Bacteroides c=Prevotella`
    sums features into three parts.

- Python’s help of
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md),
  [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
  [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
  and the `ancombc_*()` post-hoc tests has the list that its first
  paragraph announces, which was missing.

- `mieco predict --model fit.moxi --counts new.tsv` on the command line:
  what a fitted model
  ([`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) or
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)), saved
  with `--result` or
  [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md),
  says of new samples, as a table with a row per sample.

  - The arguments of [`predict()`](https://rdrr.io/r/stats/predict.html)
    for the model’s kind are its flags: `mieco predict --help` lists
    them, `mieco check predict` checks a call, and
    `mieco_schema("predict")` describes them.
    [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) takes
    a table per block: `--counts taxa=new.tsv genes=genes.tsv`.
  - Covariates (`--data`, `--given`) are matched to the new samples by
    name, or come from the moxi or BIOM file of the counts.
  - [`predict()`](https://rdrr.io/r/stats/predict.html) in R and Python
    matches them by name too: rows of `data` (or `given`) in another
    order than `counts` gave wrong predictions, without a word. A sample
    without a row is an error; rows without names are in the order of
    `counts`, as before. A covariate of another type than in the fit is
    named in the error, with both types.
  - There is a Galaxy tool and an nf-core module for it.

- `diablo`, `diablo_tune` and `rpca_joint` of the command-line program
  in C take moxi and BIOM files as tables, as R’s do
  (`--counts taxa=a.moxi genes=b.tsv`).

- Python’s `Result.predict()` takes a `Dataset` as `counts` or `data`.

- The Galaxy tools of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  and
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  accept `sqrt`, `log2` and `all` as `max_features`.

- [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)’s
  settings of the forest (`max_features`, `min_samples_leaf`,
  `min_samples_split`, `max_depth`, `criterion`, `max_samples`,
  `n_folds`, `keep_forest`) are flags on the command line, arguments of
  the Python function and options of the Galaxy tool.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  know them too.

- [`save_plot()`](https://cmmr.github.io/mieco/reference/save_plot.md)
  saves a result’s plot as a PDF, PNG or SVG file that mieco writes
  itself: no graphics device, no cairo, the same file on every machine
  and the same as the command line’s `--plot` and Python’s
  `Figure.save()`. `dpi` sets a PNG’s resolution (150 by default; 300
  and 600 for print). Colours take R’s names.

- The font of mieco’s PDF and PNG files has more symbols: other forms of
  Greek letters, primes, per mille, infinity, the square root, sum,
  product, integral, partial differential and increment signs, degrees
  Celsius, the angstrom, fractions, subscript letters, the female and
  male signs, and filled and open squares, circles and triangles.

- [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md),
  [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md),
  [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md),
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md),
  [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md),
  [`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md),
  [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md)
  and the other `list_*()` functions run in mieco’s core, so Python and
  the command-line program have them too, with the same answers (there,
  a list of functions is their names).
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  says which of them ran the analyses. In R:

  - A choice that is none (`list_norms(val = "x")`) has mieco’s words,
    as an input error, and `list_metrics(phylo = c(TRUE, FALSE))` too.
    `nm = NA` and `div = NA` are taken as the help says.
  - `nm = NA` leaves out the names of `val = "func"`, as it does of the
    others.
  - References are sorted by their keys’ bytes, whatever the locale.
  - [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
    of
    [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
    with several indices, which was an error, cites each;
    [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
    of a result without rows has none.

- [`match_metric()`](https://cmmr.github.io/mieco/reference/metrics.md),
  [`match_norm()`](https://cmmr.github.io/mieco/reference/norms.md),
  [`match_da_test()`](https://cmmr.github.io/mieco/reference/da_tests.md)
  and the other seven `match_*()` functions run in mieco’s core too, so
  Python and both command-line programs have them, with the same answers
  (`mieco match_metric --metric otus`). In R:

  - [`match_metric()`](https://cmmr.github.io/mieco/reference/metrics.md)
    takes `div = NA` as the help of `div` says (it was an error), and
    has mieco’s words, as an input error, for a `div`, `phylo`,
    `weighted`, `int_only` or `true_metric` that is none of their
    values.
  - The options that an error lists are sorted by their bytes, whatever
    the locale: `chao1` comes before `chao_jaccard`.
  - `match_metric("Chao1")` finds `chao1`; it said that the name was
    `chao_jaccard`‘s too. A method’s own name or id, digits and all,
    comes before the other methods’ aliases, in every `match_*()`.
  - [`match_norm()`](https://cmmr.github.io/mieco/reference/norms.md)
    has `negative`, as its help says and `list_norms("list")` has.
  - A missing `metric` is an input error that says so, here and in
    [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
    [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
    and the others that take one; it was R’s “missing value where
    TRUE/FALSE needed”.

- `--val list` of the `list_*` commands writes a table: `method`,
  `name`, `value`, a row for each thing that is said of each method.
  They stopped with “This result has no table”.

- [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  and [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md)
  of a sparse table take a third to two thirds less memory beyond the
  table. (`"clr"` and `"log"` give a dense table, as their zeros get a
  value.)

- The subtitle of an ordination’s contribution biplot has its times sign
  in every locale (it was the letter “x” in one that isn’t UTF-8).

- [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) of a fit with
  covariates take an rbiom, phyloseq, SummarizedExperiment or moxi
  object as `given` (in Python, a `Dataset`), as they did as `data`: its
  sample metadata, every column of it.
  [`predict()`](https://rdrr.io/r/stats/predict.html) names the one of
  the two that was given in what it says of it (“Not found in `given`”).
  A `Dataset` as `given` was taken for its counts. A data frame that has
  the samples’ names in a column `.sample` is matched by them, as `data`
  is.

- `list_metrics(val = "list")` has TRUE and FALSE where it had their
  text, as
  [`match_metric()`](https://cmmr.github.io/mieco/reference/metrics.md)
  does.

- Python: `max_features` of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  and
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  takes numbers and words in one list (`[0.3, "sqrt"]`); `Result.save()`
  writes the paragraph of
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  and its references into the file, as the command line and R do; and
  the package says which numpy (1.19.3), pandas (1.1.3) and SciPy (1.8)
  it needs at least, with which it is tested.

- On the command line, `NA` among several values of a setting that
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies is the base run’s (`--pseudocount NA 0.5 1`), as in R;
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  accepts it, which it refused, and several formulas for
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)’s
  `phi_formula`.

- [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and the command line accept numbers and words together where the
  function does: `--max_features 0.3 sqrt`, for
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  and
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md).
  So does the field of their Galaxy tools.

- Result files of the command-line program that needs no R have the
  methods paragraph and its references, as those of R’s program have:
  the two write the same file but for the sentence that names what ran
  the analyses.

- [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md),
  [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
  and
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  run in mieco’s core, so Python and the command-line program that needs
  no R have them too:
  `mieco plot_composition --counts study.moxi --groups diet --plot bars.svg`.

  - In Python they return the figure, whose `table` is what R’s return:
    `mieco.plot_composition(study, groups="diet").save("bars.pdf")`.
  - On the command line `--out` of
    [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
    is the matrix that is drawn, a row per feature; it had no table.
  - `mieco_schema("coda_dendrogram")` has `returns$figure`, as the
    others do.
  - In R, tables and figures are as they were, but for some numbers in
    their last digit (at most 2 units in the 15th). What you may notice:
    - A colour that is none is an input error that names `col`, and so
      is a list as `col`. A `type` that
      [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
      doesn’t have is an error in mieco’s words.
    - [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
      has letters as `pch` in its legend, without a warning, and draws a
      named logical vector as `parts`, which was an error.
    - [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
      names the balances of a `basis` that is a data frame without row
      names `b1`, `b2`, …, as its help says.
    - [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
      takes numbers of
      [`palette()`](https://rdrr.io/r/grDevices/palette.html) as `col`,
      and an expression as `main`.

- mieco is the successor to ecodive. It starts from ecodive 2.3.2’s
  alpha and beta diversity metrics, rarefaction and tree parsing, and
  adds everything listed below. ecodive itself stays on CRAN and at
  <https://github.com/cmmr/ecodive> with its original scope. Code
  written for ecodive runs with
  [`library(mieco)`](https://cmmr.github.io/mieco/) in place of
  [`library(ecodive)`](https://cmmr.github.io/ecodive/), apart from the
  argument changes noted here.

- Results have one class and one attribute:

  - Every result has the class `mieco`, ahead of `matrix`, `dist` or
    `data.frame`. The `mieco_*` classes are gone, apart from those of
    conditions (`mieco_error`, …). `is_mieco(x)` tests for a result, and
    `is_mieco(x, 'test')` for a kind of result
    ([`?mieco_kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md)).
  - What mieco itself needs is in one attribute, `.mieco`, a list
    ([`?mieco`](https://cmmr.github.io/mieco/reference/mieco.md)): `fn`,
    the function that made the result; `kind`; `title` (in place of the
    `display` attribute); `plots`; `norm`; and `history`.
    [`print()`](https://rdrr.io/r/base/print.html) never shows it.
  - `plots` names the `plot_*()` functions that draw the result. There
    is one function per kind of figure, and each draws every result that
    has such a figure, with that result’s own titles, labels and
    overlays:
    [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    (ordinations and every other plot of points on two axes),
    [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and the rest
    ([`?mieco_plots`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).
    `plot(x)` calls the first, and says which others there are;
    `plot(x, type = 'ma')` calls `plot_ma(x)`.
    [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    also draw plain data of the right shape.
  - `type` values follow the functions’ names. Among the changes: an
    ordination’s `'samples'` is `'scatter'`; edgeR’s `'ql_disp'` and
    `'bcv'` are `'dispersion'`; ANCOM’s and fastANCOM’s `'w'` is
    `'dotchart'`; a random forest’s `'importance'`, `'confusion'`,
    `'predictions'` and `'tuning'` are `'bar'`, `'heatmap'`, `'scatter'`
    and `'curve'`; LEfSe’s tree is `type = 'tree'` with `layout =`; the
    x axis of rarefaction and extrapolation curves is `by =`. Each
    result’s `<name>_plots` help page lists its plots.
  - Every plot takes its colours as `col`, as base graphics do: one per
    group (in order, or named by group), or, for a continuous scale
    (heat maps, numeric values on a tree, a gradient of points), a
    gradient’s name from
    [`list_gradients()`](https://cmmr.github.io/mieco/reference/list_gradients.md)
    (`"-"` before it reverses it) or a vector of colours.
  - The functions that draw a table of counts or a tree are named the
    same way: `abundance_plot()`, `composition_plot()`,
    `frequency_plot()`, `ternary_plot()` and `tree_plot()` are now
    [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
    [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
    [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md),
    [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
    and
    [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md).
  - `history` lists the mieco functions that built a result, in order,
    with the arguments given a value other than the default (never the
    tables, trees or metadata).
    [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
    writes a methods paragraph from it: a sentence per step, with each
    method’s name, call and references, then the references in full.
  - `norm` records the normalizations and transformations mieco applied
    to the counts behind a result.
    [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
    [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
    [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
    the log-ratio transforms and batch correction now return tables that
    carry it, and a second transformation that would distort the data is
    refused with a `mieco_norm_error`
    ([`?mieco_norm`](https://cmmr.github.io/mieco/reference/mieco_norm.md)).

- Every function that mieco’s C core has by name, 299 of them, is now a
  call of it in R too: the metrics, tables, tests, models, ordinations,
  associations, networks, phylogeny and learning. The R code that ran
  them is gone, so R, Python and the `mieco` program run the same code.
  Results, [`print()`](https://rdrr.io/r/base/print.html), history,
  warnings and messages are as they were (137,934 stored calls, and
  137,492 random ones compared once: the same bits). What you may
  notice:

  - Calls that spent their time around the kernels are faster: tests of
    several metrics or features, `pairwise`, `split`, tuning.
  - A choice that is none of an argument’s (`permanova(by = "x")`) is a
    `mieco_input_error` with its `arg`, in mieco’s words (“`by` must be
    one of ‘overall’, …”), where it had
    [`match.arg()`](https://rdrr.io/r/base/match.arg.html)’s.
  - An argument that a wrapper’s method lacks
    (`da_test(x, "ttest", g, n_draws = 3)`) is a `mieco_input_error`
    that names the method and the argument, where R said “unused
    argument”. The start of a name still does.
  - An error within an argument (`shannon(stop("mine"))`, a variable
    that isn’t there) comes once, with your call; it came after one to
    three warnings of “restarting interrupted promise evaluation”. Base
    R’s warnings about huge numbers (“loss of accuracy in modulus”) and
    empty tables (“no non-missing arguments to max”) are gone too.
  - Numbers in messages and titles have up to 7 digits and a point,
    whatever `options(digits = , OutDec = )` say, and what base R would
    say in the session’s language is in English.
  - Complex and raw vectors are refused in other words, as values of a
    type that isn’t one per sample.
  - The option `mieco.titan_store`, for the memory that
    [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) keeps,
    is gone.
  - Fixed: a distance with `pairs` as a function, of a table of slam’s
    class, stopped unless slam was loaded.
  - Fixed:
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
    crashed R when columns of `data` had no names. A tree with too few
    edge lengths is said to have that.
  - The last to come were
    [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md),
    [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md),
    [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md),
    [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
    [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md),
    [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md),
    [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md)
    and
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md),
    which Python and the `mieco` program now have too. The numbers of
    [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) may
    differ in their last digits (by 1e-14 of themselves).
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
    of a table with missing values, or with text, says so, where base
    R’s error came first.

- Results follow from their input alone. Several turned on the last bit
  of a logarithm, which differs between platforms: a tie, or a search
  that stopped a step sooner. (Every function was run with such bits
  moved: `plans/perturbation.md`.) Most results are what they were; what
  is not:

  - **An `NA` wins over a `NaN`.** A metric of a sample with an `NA`
    count is `NA`, of one with a `NaN` (and no `NA`) it is `NaN`, and so
    for a pair of samples and for the sums of
    [`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md).
    With both in a table, which one came out was up to the processor.
    And no metric gives a number for such a sample any more:
    [`berger()`](https://cmmr.github.io/mieco/reference/berger.md) gave
    0 where the missing count left no larger share,
    [`strong()`](https://cmmr.github.io/mieco/reference/strong.md) -Inf,
    [`chebyshev()`](https://cmmr.github.io/mieco/reference/chebyshev.md),
    [`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
    and
    [`binomial_deviance()`](https://cmmr.github.io/mieco/reference/binomial_deviance.md)
    a distance without that feature, and the metrics of presence
    ([`observed()`](https://cmmr.github.io/mieco/reference/observed.md),
    [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md),
    [`sorensen()`](https://cmmr.github.io/mieco/reference/sorensen.md),
    [`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md),
    …) counted it as present.
  - **[`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
    [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
    refuse a design in which some columns are combinations of others**,
    as [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
    [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md) and
    the other count models did, and all of them name those columns. They
    warned, and gave numbers (a log fold change of 1.5 million). The
    least squares models
    ([`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
    [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
    [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    …) still leave such a coefficient `NaN`, as
    [`lm()`](https://rdrr.io/r/stats/lm.html) does.
  - **[`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)
    of a feature without over-dispersion**, over all samples or within a
    group: its variability has no finite coefficient, and is `NA`, where
    it had the number at which the fit stopped (-36.6, with a standard
    error of 4.6 million). With `variability = TRUE` its `reason` is “no
    over-dispersion”. Its abundance coefficients and their tests are
    those of the limit (they move by less than 1e-6). A feature whose
    variability has no estimate for want of samples is “not converged”.
  - [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md) and
    [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md):
    a level of `taus` that is exactly the share of samples without the
    feature is below it, as the method has it, whatever rounding makes
    of 1 - 3/4; shares that are the same, and counts halfway between two
    whole numbers, are treated as such with `libsize = TRUE`; and of two
    strategies that are as good, the first is chosen. In small tables
    single corrected counts change.
  - [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
    [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
    and
    [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md):
    no feature is selected at the largest `lambda` of a path; of
    features that say the same (the same counts, or, for the log ratios,
    counts in proportion) the first is in the model, where they shared
    its coefficient as the search went (with `l1_ratio = 1`; below that
    they share it equally); of lambdas as good, the largest is taken;
    the log ratio of two features in proportion has no coefficient (it
    could be 1e16); and covariates that explain all of `y` give a
    warning and no features.
  - [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
    [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
    and [`halla()`](https://cmmr.github.io/mieco/reference/halla.md) tie
    normalized values that are the same number but for rounding, and a
    feature that `norm` makes constant is constant (a correlation of
    `NA`, not of rounding errors).
  - [`edger()`](https://cmmr.github.io/mieco/reference/edger.md) of few
    features (up to some 7): the average quasi-dispersion, where the
    smooth curve goes through every point.
    [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md):
    the bias, where one of the quantiles that start the search is a
    coefficient itself.
    [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md):
    which of two samples that are the same is a type’s medoid.
  - A feature that a linear model fits exactly has a residual variance
    of 0, not 1e-32:
    [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
    [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
    [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    and
    [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    then say so, and estimate their prior without its logarithm.
  - [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
    [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    and [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)
    centre a covariate that is far from 0 for its spread (a date, a
    year). In
    [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md) that
    changes its coefficient and standard error, which the penalty on the
    intercept shrank.
  - [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)
    with random intercepts and aliased columns: the prevalence model is
    that of the other columns. It gave `NaN`, or numbers, for all
    coefficients of a feature.
  - [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md): a
    feature whose logs the design fits exactly has no variance, and so
    no test. Its Wald statistics were quotients of rounding errors.
  - [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md): of starts
    that end in the same optimum the first is taken (for its number of
    iterations), and with counts of 1e10 and more the EM has converged
    where rounding is all that is left.
  - [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md):
    a graph whose parts hang together by links under 1e-8 of a sample’s
    own is said to have those parts, and distances that are all 0 are an
    error.
  - A `pseudocount` over 1,000 times the largest count is an error:
    beside it the counts are rounding errors.
  - **Axes of tied eigenvalues follow from the data.** On a regular
    layout (a grid, a ring, mirrored transects), in a fully balanced
    design, or where all distances are the same, some eigenvalues are
    equal, and their axes may be turned among themselves: any choice is
    as right as another, and rounding made it, another one on another
    platform. Now the first axis of a tie runs through the first sample
    that has a part in it, the next one through the next sample in what
    is left, and the first axes are the same however many are asked for.
    This changes
    [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) on
    every regular grid, whose maps with the same Moran’s I come turned
    (what they span, and so what all of them together explain, is the
    same), and, where they have ties,
    [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
    [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
    [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md),
    [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md),
    [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
    [`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
    [`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
    [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
    [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
    [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md),
    [`dca()`](https://cmmr.github.io/mieco/reference/dca.md),
    [`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
    [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
    [`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
    [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
    [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md),
    [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and what
    starts from a PCoA. Without ties, nothing changes.
  - **Of neighbours that are equally near, the first sample is taken**,
    as the pages say, also where rounding has their distances apart: two
    distances within 1e-13 of themselves are one. That was so only of
    distances with the same bits, and on a regular layout, or with few
    different counts, the last bit of a distance decided which samples
    are linked, and with that the whole figure. This changes
    [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) (its
    `radius`, too, holds a sample that is at that distance but for
    rounding, and parts of the graph are joined at the first of several
    closest pairs),
    [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md),
    [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
    [`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
    [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
    and [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) with
    `gradient = "barnes_hut"`, each only for distances that tie. In
    [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) and
    [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md),
    samples that are as near as a sample’s nearest, and more than its
    `perplexity`, share its affinity equally.
  - **[`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) rounds
    its distances to single precision** (some 7 digits) before it
    starts, and so gives another layout, once: one as good as the one
    before. t-SNE amplifies the last bit of any distance into another
    layout, and distances made of logarithms, or by another package,
    differ there from platform to platform. Now the same data give the
    same figure, but in very rare cases. No other function rounds them.
  - **[`umap()`](https://cmmr.github.io/mieco/reference/umap.md) rounds
    its spectral and PCoA starts** (to 0.0002 of a layout whose largest
    coordinate is 10), and so gives another layout, once: one as good as
    the one before. UMAP too amplifies a last bit, that of its starting
    coordinates, into another layout: on a grid nearly always, and in
    some tables of 600 samples and more without any ties. With
    `init = "random"` or a matrix nothing changes.
    **[`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md)
    rounds its PCoA start** in the same way (to 0.0002 of its standard
    deviation), and gives another layout, once, too: it has the same
    optimizer, and the same fault in some tables of 1,500 samples.
  - **[`phate()`](https://cmmr.github.io/mieco/reference/phate.md) of
    symmetric data** (a grid, a cube, samples all as far from each
    other) no longer has one of several layouts by the last bits of the
    distances: the potential distances are rounded to some 9 digits
    before they are scaled. Without ties, coordinates change by a few
    1e-9 at most; with many ties usually by less than 0.001 of the
    figure’s size, and where rounding chose the layout it may be
    another. A distance that ties with a sample’s bandwidth is that
    bandwidth, also for a `decay` of billions.
  - **[`mds()`](https://cmmr.github.io/mieco/reference/mds.md) and
    [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) of
    symmetric data** (a grid, a cube, samples all as far from each
    other, a few small tables of presence and absence) no longer have
    one of several solutions by the last bits of the distances: these
    distances, and no others, are rounded to some 7 digits first. Their
    layout may be another, nearly always as good as the one before; what
    lies in a plane is recovered to 7 digits. Every other table gives
    the same bits as before.
  - [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md):
    **distances that differ by less than 1e-13 of the largest are a
    tie**, as elsewhere in mieco. That was 1e-15, as in scikit-learn,
    less than the rounding errors of some distances made of sums and
    logarithms, and a tie that they split gave another solution, and a
    higher `stress`.
  - Fixed: **[`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)
    of distances between points in few dimensions, written with 9 or 10
    digits** (as a text file has them) took thousands of times as long
    as other distances, seconds for 150 samples, and ended with a
    warning that it had not converged. It now takes a few milliseconds.
    So did all that uses the same solver,
    [`phate()`](https://cmmr.github.io/mieco/reference/phate.md) with a
    large `t` among them. Results that had converged change in their
    last digits.
  - [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
    [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
    and [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)
    keep all features that tie at the last place, though rounding has
    them apart.
  - [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md)
    with `groups`: features with the same index keep the table’s order,
    as its page says, also where the index is made of other shares
    (0.1 + 0.2 and 0.3 + 0). Rounding ranked them, and so could move the
    core’s cut among them.
  - [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) and
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md): an axis
    with less than 1e-13 of the inertia is none. (vegan’s limit, 1.5e-8,
    is too low for numbers beyond 1e5 or so.)
  - Fixed: [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
    [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) and others
    with more than 4 axes, of data with many tied eigenvalues (a hundred
    samples all as far from each other, say), gave eigenvalues thousands
    of times too large, with a warning that they had not converged.
  - Fixed: `plot_venn(layout = "proportional")` left out both of two
    ellipses that touch, and are circles but for rounding, while it
    looked for the best figure.
  - Fixed: on Windows with R 3.6, the `sd` of
    [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
    and
    [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
    was `NaN` where it is `NA`.

- Random numbers have one page,
  [`?mieco_seed`](https://cmmr.github.io/mieco/reference/mieco_seed.md).
  As before, every function that draws them has a `seed` (`0` by
  default), and neither uses nor changes R’s own generator.

  - The numbers drawn for a `seed` are now others, so the results of a
    seeded call change: p-values of permutation tests and bootstraps,
    rarefied tables, null models, folds, forests, random starts, Monte
    Carlo draws. They differ from the earlier ones by chance alone.
  - Two seeds, and two permutations of one, are now independent. They
    were slightly alike: the p-values of seeds `s` and `s + 2` were
    correlated, by up to 0.09.
  - [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) picks
    observations without the bias (at most 1 in 4,000, for a million
    observations) of a remainder, and is about a fifth faster.
  - [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    draws its two null models apart from each other: beta NTI’s from
    `seed`, as before, and RC_bray’s from a second seed made from it, so
    its `rc_bray` is not `raup_crick_bray(seed = seed)`’s.
  - The numbers are the same bits on every platform, normal and gamma
    ones too, so `pacmap(init = "random")` starts from the same place on
    each.

- Arguments follow one scheme across the package:

  - Functions that fit a model take `formula` second and `data` third:
    `permanova(dm, ~ treatment + site, meta)`. One variable is still
    accepted there (`permanova(dm, 'treatment', meta)`), and `groups`
    remains as the named shorthand for a one-variable model. This
    applies to
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
    [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md).
  - In the model methods of differential abundance and
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    `groups` alone is the model `~ groups`; with `formula`, the new
    `term` argument names the term of interest.
  - `p_adjust` defaults to `'BH'` where p-values are adjusted across
    features (the differential abundance methods,
    [`simper()`](https://cmmr.github.io/mieco/reference/simper.md),
    [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
    [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md)), and
    to `'holm'` where they are adjusted across pairwise comparisons of
    groups.
  - Bootstrap counts are `n_bootstraps` everywhere, and counts of random
    draws are `n_draws`.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of an ordination (`plot(ord)`) is laid out by mieco’s own C core, as a
  list of marks that R draws with base graphics, Python with matplotlib,
  and that the core writes as SVG. In R the figure is the one it was, to
  a hundredth of a point: `par(mfrow)`, the arguments in `...`, and
  drawing over it afterwards work as before. What differs:

  - A colour or an `xlim` that is none is an error of class
    `mieco_input_error`, and leaves no empty page.
  - Groups of which every sample has one value get no ellipse or
    interval with weights either (a sliver of rounding errors was drawn,
    for [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) and
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md)).
  - Each warning of a split ordination is given once, not once per
    drawing pass.

- The other scatter plots are laid out by the core too, and so are to be
  had in Python and as SVG: volcano, effect, MA, rank, dispersion and
  voom plots;
  [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md),
  [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md),
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
  [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md),
  [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md),
  [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
  [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md),
  [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
  [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
  [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md),
  [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md)’s maps,
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md), batch
  corrections, and alpha diversity against a number. What differs from
  the figures before:

  - The labels of
    [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)’s
    contours are at other places on their lines.
  - With `par(cex = )` set, margins are always of that size.
  - Labels of categories that fit in the margin made for them are not
    turned or shrunk; those of a split
    [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)
    with `las = 1` have room.
  - [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)’s
    plots take `caption`, `xlab`, `ylab`, `pch` and `cex`, and wrap a
    long title.
  - A rank plot’s subtitle names the comparison as the other plots do
    (“diet = b”).

- The curves too: rarefaction, extrapolation and accumulation curves,
  power, ROC and precision-recall, the paths and tuning of models,
  response curves, volatility, correlograms, and the rest of
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  With `x_scale = "sqrt"` the groups’ median rarefaction curves are
  whole (depths whose square root isn’t a round number were left out).

- And the box plots: alpha diversity by group with brackets or letters,
  [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md),
  [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md),
  [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
  [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
  (which now take `main` and `ylab`),
  [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)
  and
  [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md).
  In panels that share a y axis the left margin fits the tick labels
  that are drawn.

- And all the others, so that every plot of a result is there in Python
  (`result.plot()`) and from the command-line program that needs no R:
  bars and histograms, dot charts, forests, signatures, heat maps,
  trees, networks, circles, Venn, Euler and UpSet diagrams.
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md),
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md),
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)
  and
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  are laid out by the core too. What differs from the figures before is
  what was wrong with them:

  - Names under bars that would touch are slanted, turned or smaller;
    some were left out.
  - Titles that ran off the page are wrapped
    ([`plot_signature()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_upset()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
    and `main`, `sub`, `caption`, `las`, `cex.axis` and `col` work in
    the plots that ignored them or stopped with an error.
  - [`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
    and
    [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
    takes `caption`.
  - Heat maps, dot charts, trees and dendrograms fit pages that were too
    small for them.
  - `axes = TRUE` no longer draws axes over a heat map, a network or a
    diagram.
  - A plot that is refused leaves no empty page.

- The command-line program that needs no R draws every plot of a result,
  as SVG: with `--plot`, and with commands of its own on a result file,
  as the one on R has
  (`mieco plot_volcano --x da.moxi --plot volcano.svg`). A file that a
  plot has no use for, such as `--data`, is refused by both; and
  `mieco plot_tree --tree study.moxi` works on R, where it stopped with
  “subscript out of bounds”.

- mieco writes figures as PDF and PNG itself, as it does SVG, with
  nothing to install for it: on the command line (`--plot fig.pdf`;
  `--plot fig.png` with `--plot.dpi`) and in Python. Text in a PDF can
  be searched and copied. Letters that its font lacks (it has Latin,
  Greek and Cyrillic) are boxes in these two, with a warning.

  - The command line on R and the program that needs no R write the same
    files, byte for byte. R’s needs no cairo any more: on macOS without
    XQuartz it writes SVG and PNG too. Colours named there are CSS’s in
    both (`green` is `#008000`), and R’s other names, such as
    `skyblue3`, are an error; in R’s plot functions nothing changes.
  - In Python, `mieco.Figure.save()` writes `.pdf` and `.png` without
    matplotlib, at 150 pixels to the inch or `dpi`; `format` names the
    format where the file’s name doesn’t. `Figure.pdf()` and
    `Figure.png()` give the bytes. With any other format or option of
    `savefig()`, matplotlib draws the figure, as before.
  - The Galaxy tools of ordinations offer the three formats, and the
    nf-core modules have an output for each.

- Figures as SVG (`mieco.Figure.svg()` in Python, and the command-line
  program’s), and those that matplotlib draws in Python, have the names
  in networks beside their nodes, where some lay over them. In an SVG
  the thick arcs of
  [`plot_circos()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  are as long as they are elsewhere.

- In all of these plots, an argument of `...` that they have no use for
  is an error of class `mieco_input_error`: a `type` other than `"n"`
  (or `"p"`, of points), a `log` for an axis that is of names or reaches
  0, `panel.first`, and what is
  [`boxplot()`](https://rdrr.io/r/graphics/boxplot.html)’s own, such as
  `notch` or `horizontal`. In Python, colours are named as in CSS and
  matplotlib, whose gray, green, maroon and purple are not R’s.

- Formulas mean the same in R, in Python and on the command line: every
  function that takes a `formula` now has it read, and its design matrix
  made, by mieco’s own C core, not by R
  ([`?mieco_formula`](https://cmmr.github.io/mieco/reference/mieco_formula.md)).

  - **Breaking: a formula can only call functions that mieco itself
    has.** These are [`I()`](https://rdrr.io/r/base/AsIs.html),
    [`log()`](https://rdrr.io/r/base/Log.html) (with its `base`),
    [`log2()`](https://rdrr.io/r/base/Log.html),
    [`log10()`](https://rdrr.io/r/base/Log.html),
    [`log1p()`](https://rdrr.io/r/base/Log.html),
    [`exp()`](https://rdrr.io/r/base/Log.html),
    [`sqrt()`](https://rdrr.io/r/base/MathFun.html),
    [`abs()`](https://rdrr.io/r/base/MathFun.html),
    [`scale()`](https://rdrr.io/r/base/scale.html),
    [`poly()`](https://rdrr.io/r/stats/poly.html), `ns()`, `bs()`,
    [`cbind()`](https://rdrr.io/r/base/cbind.html) (of columns) and
    [`factor()`](https://rdrr.io/r/base/factor.html), which give R’s
    columns under R’s names. `splines::ns(day, 3)` works as before, and
    `ns(day, 3)` now needs no
    [`library(splines)`](https://rdrr.io/r/base/library.html). A call of
    any other function, such as `~ rank(ph)` or
    `~ relevel(diet, "control")`, is an error that names it: add the
    values to `data` as a column, and name that. Only
    [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)’s
    formula, which is the mgcv package’s, may still hold any function.
  - **Breaking: a formula names columns of `data`, and nothing else.** A
    variable of the R session in a formula (`~ I(age^k)`,
    `knots = my_knots`) is an error: write the value.
  - **Ordered factors get treatment contrasts everywhere**, as all other
    categories do.
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
    [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
    [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
    [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
    [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
    and its methods, and the `given` of
    [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
    [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
    and
    [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
    gave them polynomials, where
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and the differential abundance methods did not. For an ordered
    `stage`, `permanova(by = "onedf")`, the biplot scores of ordinations
    and [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) now
    have a row for each level against the first (`stagemid`, `stagehi`)
    in place of `stage.L` and `stage.Q`. Tests of whole terms, axes and
    [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)’s
    fractions are what they were.
  - **The levels of a text column are sorted by their characters’
    codes** (digits, capitals, then small letters), whatever the
    language of the session. In
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
    and the ordinations, `given`, and in every function that groups
    samples by a text column, their order came of the locale, and with
    it the reference level: with levels “a” and “B”, an English session
    took “a”, and now takes “B”, as a C session did. Coefficients then
    change sign and name; tests of whole terms don’t.
  - `options("contrasts")` and a factor’s own `contrasts` are not read.
    They changed the columns of `permanova(by = "onedf")`, of
    ordinations and of `given`, and no result said so.
  - [`offset()`](https://rdrr.io/r/stats/offset.html) in a formula is an
    error: it was silently ignored. (Not in
    [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
    which has offsets.)
  - A function whose values are not finite, such as `log(depth)` of a
    depth of 0, is an error that names it, in every function that fits a
    model.
  - Messages in place of R’s errors: for `Condition()` or a random
    effect where a function has none, and for `~ a - Condition(b)`; for
    a power or a number that a formula can’t have (“only 0 and 1, for
    the intercept, are terms”); and for a covariate in `given` that
    isn’t in `data`.
  - Fixed: `by = "margin"` and `by = "joint"` of
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    their model means, and
    [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
    failed with `~ .`. Columns whose names hold a backtick, a backslash,
    a tab or a line break work in formulas.
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    accepts `~ .`.
    [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md)’s
    design now knows of factors whose names need backticks.
  - [`poly()`](https://rdrr.io/r/stats/poly.html)’s columns were within
    1e-14 of the exact values up to degree 9, the highest checked, where
    R’s own lose digits, and from degree 6 on can be wrong for a few
    very skewed values.

- For packages that build on mieco:

  - Every result has a title (`.mieco$title`). One that is only the
    method’s name is also `.mieco$auto_title`, which plots don’t use for
    their own titles; `mieco_title(x)` gives a title set by the function
    or by hand.
  - [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
    has a sentence naming the method, its key settings and its
    references for every function that returns a result, not only the
    methods of the registries.
  - A result’s `history` records the arguments that `...` passes on
    (such as
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
    `groups`), and results given through `...`
    ([`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)’s
    distance matrices) as inputs, so that the call can be run again from
    it.
  - [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
    returns a result (kinds `core_abundance` and `alpha`), as
    [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
    does.
  - [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives
    every result as a table in the same way
    ([`?as.data.frame.mieco`](https://cmmr.github.io/mieco/reference/as.data.frame.mieco.md)):
    what each row is about is in a column (`sample`, `feature`, or
    `item1` and `item2` for a pair), never only in the row names, and
    value columns are named for what they hold (`shannon`, `bray`,
    `log_ratio`). Distances are one row per pair.
    [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) and
    [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
    are one row;
    [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)
    has its pairs. Results of several tables
    ([`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
    [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md),
    [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
    [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md),
    tests, ordinations, networks, …) give the others with
    `as.data.frame(x, part = )`; `result_parts(x)` lists a result’s
    parts, and
    [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)’s
    `returns$parts` a kind’s. A test’s `part = "table"` has plain column
    names (`df`, `sum_sq`, `r_squared`, `f`, `p_value`). Count tables
    are unchanged (samples as row names), and a result of one value per
    sample is still one column in
    [`data.frame()`](https://rdrr.io/r/base/data.frame.html) and
    [`cbind()`](https://rdrr.io/r/base/cbind.html).
  - Fixed: pairwise PERMANOVA (and its fast path) on a column whose name
    has spaces, such as `` ~ `Body Site` ``.
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    says more, and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    catches more:
    - More `when`s: `bias_corrected` (Chao1 only),
      [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)’s
      `permutations` and `seed` (`method = "random"`), `conditioned` and
      `gamma`,
      [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)’s
      `depth` for a rarefaction curve (`by = "depth"` or
      `"completeness"`).
    - A condition `any` holds when any of its conditions does. The
      `pseudocount` of a function with a `norm` has an effect when the
      norm takes logs (`"clr"` or `"log"`, from
      [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)’s
      `pseudocount`; it said `"clr"` only), and for
      [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
      also when the metric takes logs itself (`"aitchison"`,
      `"philr_distance"`).
    - A kind of result’s plot arguments can have `rules`
      (`kinds[[k]]$rules`), which `mieco_check(kind = )` applies:
      [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
      of a rarefaction curve refuses `depth` with `by = "coverage"`.
    - Conditions `is_null`, `n_levels` and `max_levels`, counted from
      the columns’ levels in `data`:
      [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
      without `parts` needs `groups` of exactly 3 levels;
      [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md)
      (and `dist_test(test = "mirkat")`) a numeric or two-level
      `groups`.
      [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
      needs distances in `...` or a `formula`;
      [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
      sets in `...` or `sets`.
    - The wrappers
      ([`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
      [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md),
      [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
      [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
      [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md))
      are checked against the method chosen: its `design` (no `given`
      for a method of one variable) and `random` (the random effects it
      can fit).
    - [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
      rules name the tests that can vary each setting; its help lists
      them all.
    - `choices_in`: an argument whose choices are in the result drawn
      names the column of `as.data.frame(x)` that holds them (`simper`‘s
      `pairs`, an alpha test’s `metric`, a model’s `covariate`, …);
      `choices_attr`, one whose choices are the names of an attribute of
      the result (the settings
      [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
      varied, for its plots’ `parameter`, now a choice of every
      setting).
    - Every argument that takes `NULL` says what it does (no
      “Allowed.”);
      [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)’s
      `criterion` says what `NULL` chooses.
    - New argument types: `"rank"`, a rank of the counts’ taxonomy
      (`mieco_check(data = list(ranks = ))`), for `feature_groups`; and
      `"column_sets"`, for
      [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)’s
      new `sets`.
  - The schema says what each method needs of the data, and one
    evaluator judges a request against it:
    - New `mieco_resolve(fn, args, data, kind)`: everything a form needs
      for the values chosen so far and a summary of the data, without
      stopping on a bad request: `ok`, the checked `args`, every problem
      (`arg`, `message`, `type`: `"missing"`, `"invalid"` or `"data"`),
      each argument’s state (`active`, `why`, `required`, `default`),
      and why the data rule out each registry choice.
      [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
      is built on it, and fails with its first problem.
    - New `mieco_data(counts, data, tree)` makes the summary of the data
      they take, which gains, all optional: per column `n` (the samples
      of each level) and `n_missing`; `n_features`, `tree` and `values`
      (what the table holds: `"counts"`, `"proportions"` or
      `"abundances"`). A data frame given as `data` fills `n` and
      `n_missing` itself.
    - Entries and registry choices have `needs`: `values` (whole-number
      counts, from `input`), `tree`, `min_samples`, `min_features`,
      `more_samples_than_features`
      ([`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
      [`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md)).
    - New conditions about the data, for rules on a samples argument:
      `class`, `min_levels`, `min_per_level`, `complete` and
      `levels_below_samples`. With them: the two-group methods
      ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
      [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
      without `contrast` or `pairwise`;
      [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
      [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
      without `contrast`;
      [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md);
      [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)’s
      two-sample tests) need two levels;
      [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
      [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
      and
      [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
      an outcome of two classes or numbers;
      [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
      (as the wrapper checks it) a numeric variable;
      [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) fewer
      groups than a bootstrap subsample’s samples;
      [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
      two samples per group;
      [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
      three without `sizes`; the longitudinal functions that pair
      samples and `envfit(na.rm = FALSE)` no missing values. A condition
      `any` is judged in rules too. `inst/schema/conditions.json` holds
      test cases of every condition, from mieco’s own evaluator, for
      programs that evaluate them.
    - A wrapper applies the rules and needs of the method chosen (with
      the wrapper’s names:
      [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)’s
      `groups` is
      [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md)’s
      `y`), and checks its design fully: a method of one variable needs
      `groups` (or, for
      [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
      and
      [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
      a formula of one), a model `groups` or `formula`; `mantel_partial`
      needs `given`. A method’s arguments are accepted when the method
      is the selector’s default too.
    - An argument’s `when` now holds the conditions under which it has
      an effect and may be given: the rules that forbid it are turned
      round into it, so a form can hide controls from `when` alone.
    - Registry choices’ `settings` and `default_settings` are character
      vectors
      ([`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
      still prints them as text);
      [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
      reads its settings from them rather than from a list of its own.
    - The ordination plots’ `biplot`, `centroids`, `links` and `target`
      list in `methods` the methods whose results they draw.
    - [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)’s
      `metric` no longer offers the metrics that need a tree, which it
      can’t compute.
  - `"auto"`: arguments that the function can choose from the data take
    `"auto"`, their default, and the function says what it chose, in one
    short line such as `n_folds = 2: the smallest class has 2 samples.`
    This is a message of class `mieco_auto` (`fn`, `arg`, `value`,
    `columns`;
    [`?mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)),
    printed to the standard output and muffled by
    [`suppressMessages()`](https://rdrr.io/r/base/message.html); a call
    says each line once, however many fits it makes. The result’s
    history records the value chosen, not `"auto"`, so
    [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
    gives it. `NULL`, where it meant the same, still does. A value given
    is never changed. The schema gives such an argument `auto` (what
    `"auto"` chooses), and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    and
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    accept `"auto"` for it.
    - Cross-validation folds, `n_folds`: 5 for
      [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
      [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
      and
      [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
      and 10 for
      [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
      [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
      and
      [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
      or as many as the smallest class of the outcome has samples (for
      numbers, as there are samples) when that is fewer, but at least 2.
      With 6 groups of 2, or 4 samples, they no longer stop with
      “`n_folds` (5) is larger than every class”.
      [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)’s
      `rfe_folds`: 5, or as many as leave two training samples in each.
    - [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md)’s
      `n`: 5 of each end of the ranking, or, when fewer than 10 features
      are ranked, half of them. It stopped with “`n` must be at most 2”
      on a ranking of 5 features.
    - [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)’s,
      [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)’s
      and
      [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)’s
      `depth` (was `NULL`, chosen the same way), and
      [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)’s
      `test` (was `NULL`: the t-test for two groups, else the one-way
      ANOVA).
    - Already `"auto"`, and now said:
      [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md)’s
      `learning_rate` and `gradient`, and
      [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md)’s
      `method`.
    - `pseudocount`, in every function that has one and had `NULL` (68
      exports: the log-ratio methods, the functions with a `norm`, the
      plots): `"auto"` adds nothing to a table without zeros (and says
      nothing), else half the smallest value above zero, now to two
      significant digits (0.5 for counts, as before), so that the value
      said is the value used;
      [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)
      keeps MMUPHin’s unrounded value, added with or without zeros. It
      was a warning of class `mieco_pseudocount` (gone), and
      [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
      and
      [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
      said nothing. One helper, `auto_pseudocount()`, chooses and says
      it everywhere;
      [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)
      says its blocks’ values in one line. Defaults that are a
      reference’s own
      ([`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
      the SECOM methods: 0;
      [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
      [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md):
      0.5; the SPIEC-EASI methods: 1) are unchanged.
    - From the outcome: the `family` of
      [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
      [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
      and
      [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
      (binomial for two classes, gaussian for numbers), and
      [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)’s
      `criterion` (gini, or squared error) and `max_features` (`'sqrt'`,
      or `'all'`), which were `NULL`.
    - From the number of samples or features, where a fixed default was
      cut silently or a rule applied without a word:
      [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md)‘s
      `perplexity` (30, or (n - 1) / 3 for n samples); the `n_neighbors`
      of [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) (15,
      or n),
      [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) (5)
      and
      [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
      (15, or n - 1), which now warn only when a number given is cut;
      [`umap()`](https://cmmr.github.io/mieco/reference/umap.md)’s
      `n_epochs` (500, or 200 over 10,000 samples);
      [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md)’s and
      [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md)’s
      `n_types` (`1:7` and `2:10`, or fewer); `lambda_min_ratio` of the
      lasso functions (0.01 with fewer samples than coefficients, else
      1e-4);
      [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)’s
      `span`;
      [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)’s
      `n_swaps`;
      [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)’s
      `n_classes` (Sturges’ rule).
    - The study sizes of
      [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md),
      [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
      and
      [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md),
      and the `threshold` of
      [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
      and
      [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
      (the method’s own cutoff, else 0.3).
    - Where a value is not a round number (`perplexity`,
      `learning_rate`, `span`,
      [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)’s
      pseudocount), the message and `value` show it to 3 or 4 digits,
      and the history keeps it whole.
    - `fn` of the message is the outermost function running that takes
      the argument
      ([`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md),
      not the
      [`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md)
      it calls), and each argument is said once per call.
    - The schema’s rules on a study size not given are
      `any(is_null, is "auto")`, so that an evaluator that knows nothing
      of `"auto"` still applies them.
    - Candidate columns: without `formula`,
      [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
      and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)
      leave out the columns of `data` that can’t be a term, with one
      value among the samples (a level only in samples that aren’t in
      the input, such as controls; a constant) or none, and say so in
      the same way (`Left out 2 columns with one value: Kind, Site.`).
      [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
      no longer stops with “contrasts can be applied only to factors
      with 2 or more levels”, nor
      [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)
      with “The same value for every sample”.
      [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)
      leaves out samples for a missing value only in the numeric columns
      it searches, not in the others
      ([`?mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
  - [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)’s
    `na.rm` defaults to `TRUE`: samples with a missing value in `ord`,
    `data` or `strata` are left out with a warning of class
    `mieco_na_dropped` that names them, as the rest of mieco does
    ([`?mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
    It stopped with “use na.rm = TRUE”.
  - [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
    and
    [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
    leave out samples with a missing subject, state or group, with the
    same warning, rather than stop: they compare means, and pair no
    samples. It is still an error when no sample is left. The schema no
    longer refuses them for missing values.
  - Distances between coordinates (the Mantel functions’ `coords`) have
    a correctly rounded square root on every build: the C library’s
    [`sqrt()`](https://rdrr.io/r/base/MathFun.html), which a build at
    `-O0` (`devtools::load_all()`, covr) calls on Windows, rounds
    `sqrt(3.9999999999999996)` to 2, which tied distances that should
    not tie and moved the ranks of `method = "spearman"`.
  - [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
    and
    [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)’s
    resampling have no default `sizes` when a group has 2 samples or
    fewer: a study of the whole group would be the pilot itself, and
    `replace = TRUE`, which would give one, overstates power, so it
    isn’t chosen for you. The error says so (with `arg = "sizes"`; it
    said “2 sample”), and the help gives the default as it is: up to one
    less than the smallest group. The schema now refuses
    [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)’s
    resampling (`alpha_wilcoxon`, `alpha_kruskal`, `analytic = FALSE`)
    without `sizes` for groups of fewer than 3, as it did
    [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md).
  - The data summary
    ([`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md);
    `data` of
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md))
    gains, optionally, `n_distinct` for a numeric column: its number of
    distinct values. The conditions about groups count them where a
    function reads numbers as groups, `n_levels` and
    `levels_below_samples`:
    [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
    with a numeric column of 4 values, or
    [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) with one of
    as many values as samples, is refused up front (“"conc" has 4
    distinct values”). `min_levels` and `max_levels`, which are about an
    outcome that may be numbers, don’t. `inst/schema/conditions.json`
    has cases for it.
  - [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    follows the rule for missing values, as its help said: samples with
    a missing `groups` are left out, with a `mieco_na_dropped` warning,
    from `counts` or from the given `beta_nti` and `rc_bray`. It stopped
    with “Missing values (NA) in `data` column”.
  - [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md),
    as atima uses them:
    - [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
      `...` takes
      [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
      `groups`, `data`, `given` and `formula` (its schema’s
      `via = "da_test"`), with
      [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
      rules and design check.
    - `params` lists the arguments only an R caller gives too, with
      `r_only = TRUE` (every entry has `r_only`), so that a rule
      forbidding or requiring `data` shows.
    - New `supplies`: the R-only arguments the caller will give. A rule
      that needs one of a set asks for one the caller can give: `...` is
      never a web caller’s, so
      [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
      needs `formula` and
      [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
      `sets` (a “missing” problem, and `required`).
    - The wrappers’ design check refuses `groups` with a formula for a
      method of one grouping, and for the model methods of
      [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
      [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)
      and
      [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
      (`mirkat`, whose formula is of covariates, needs `groups`), as the
      functions do.
    - A wrapper’s method takes, through `...`, every argument of its own
      that the wrapper neither has nor sets itself:
      `batch_correct(method = "percentile_norm", groups = , control = )`
      was refused
      (“[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
      has no argument `groups`”), though
      [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
      passes `groups` on and
      [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)
      needs it. Only the arguments a wrapper gives its method itself
      (its own, the method’s input, and
      [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)’s
      and
      [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
      `term`, which `groups` gives with a `formula`) are still the
      wrapper’s.
    - [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)’s
      `batch` defaults to `NULL` (all the samples one batch), as its
      help said and the function did when it was left out; the schema
      had it required, and
      [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
      refused `batch = NULL`.
      [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)’s
      other methods need `batch`, and
      [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
      now says so (“`batch` is needed when `method` is not
      "percentile_norm"”) rather than passing the call.
    - [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)’s
      `formula` may be column names (`c("Age", "BMI")`, or a JSON array
      of them), as the function and its help take it; it was refused
      (“must be a formula, or its parts”). The schema’s `model` says so
      with `columns = TRUE`.
    - [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
      and
      [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md)
      need a tree of the features (or `taxa_dm`), as
      [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
      does, and
      [`philr()`](https://cmmr.github.io/mieco/reference/philr.md) a
      tree, as
      [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md)
      does: their schemas’ `needs` now say so.
  - [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)’s
    and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)’s
    errors about their variables are about the argument to change, with
    the columns: “Not numeric”, “Not found in `data`” and “The same
    value for every sample” about `formula`, infinite values and
    variables too large to standardize about `data`, and
    [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)’s
    constant distances about `dm` or `given`. They had no `arg`.
  - [`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of a
    [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
    result is titled “Phylogenetic Signal in Niche Preferences”, the
    result’s own title; it was “Mantel correlogram”.
  - When
    [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md)
    tested no cutoff (none left 11 features with an edge), its plots’
    error says why, with how many features the lowest cutoff left, and
    what to change (lower `thresholds`, or more features); it said only
    “There is nothing to plot”. `assoc_network(threshold = 'rmt')`’s
    error when the scan finds no cutoff, about `threshold`, says to give
    `threshold` a number, which a form can offer as well as R, and no
    longer suggests `thresholds`, which it doesn’t take.
  - [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
    [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and
    [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md) give
    the same coordinates on every platform, as they did for any `cpus`.
    t-SNE amplifies a difference in the last bit of an affinity or of
    the start into another layout, and the system’s math libraries
    (Linux distributions’, Apple’s, Microsoft’s) differ there. The
    exponentials, logarithms and powers behind them, and the square
    roots of sums of squares in the eigensolver of their starts (and of
    [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) and the
    like), are now mieco’s own. Coordinates of
    [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) change
    from the previous version’s;
    [`umap()`](https://cmmr.github.io/mieco/reference/umap.md)’s don’t
    on Linux, and other results change by rounding only.
  - [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) ties
    distances that are equal but for rounding (such as those between
    evenly spaced values) in its Spearman and Kendall correlations.
    Rounding decided which tied, differently on macOS, and moved the
    correlations (from -0.0214 to -0.0184 in a design of 20 samples;
    both are now the -0.0173 of the exact distances).
  - The model functions
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md),
    [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
    [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
    [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
    and [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) run in
    mieco’s C core by name too, so that Python has them
    (`mieco.alpha_lm()`, …), with the results of the R functions. In R,
    the F-tests of mixed models and the partitions of many sets are
    faster; Kenward-Roger’s degrees of freedom changed in their last
    digit.
  - Fixed: the model’s means and pairs of
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    (`pairwise`, `at`, `trend`) with a date in `formula` (an error); and
    an object (phyloseq, moxi, …) as the `x` of
    [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) and
    [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
    with missing metadata: those samples are left out, as for a matrix.
    A `formula` that is no formula in
    [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md),
    without `term`, is an error (it crashed R).
    `da_lm(~ 1, by = "terms")` with a `split` is a table without rows,
    as without one (an error).
  - The associations among features,
    [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
    [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
    [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md),
    [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
    [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
    [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
    the `secom_*()` functions,
    [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
    [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md),
    [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
    and
    [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md),
    and those between two tables,
    [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
    and [`halla()`](https://cmmr.github.io/mieco/reference/halla.md),
    run in mieco’s C core by name too, so that Python has them, with the
    results of the R functions. So do the networks of them:
    [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
    the `assoc_network_*()` functions,
    [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
    and
    [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md);
    and
    [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md),
    [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md),
    [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md),
    [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) and
    [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md);
    [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
    [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
    and
    [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md);
    [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
    and its methods, with
    [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md);
    [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md);
    and [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
    of a split ordination too.
  - `principal_response_curves(scaling = NULL)` is an input error (it
    stopped in base R’s words).
  - [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md)
    (and `assoc_network(threshold = "rmt")`) counts the spacing of two
    eigenvalues that are equal but for rounding as 0. Where rounding put
    it below 0, the spacing was left out of the chi-square tests, so
    their statistics (and, rarely, the cutoff) can change for small or
    symmetric networks. Of one cutoff, the result’s row is called 1, not
    `"chisq_poisson"`.
  - Fixed:
    [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
    [`halla()`](https://cmmr.github.io/mieco/reference/halla.md),
    [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
    and
    [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
    of a sparse table with negative values and `norm = "rclr"`, whose
    logs are undefined, read or wrote outside their table, or stopped in
    base R’s words; those correlations are now `NA`.
  - [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)
    works in R 3.6 (it called
    [`sequence()`](https://rdrr.io/r/base/sequence.html) with an
    argument of R 4.0’s).
  - [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)’s
    error for pairs of similarity 0 under a least-squares exponential or
    power fit is an input error about `fit` (it was about `dm`), the
    setting to change, with the pair’s samples, so that a form can show
    it at that control.
  - A one-term formula of a column whose name needs backticks, such as
    `` ~ `Body Site` ``, is that column for the one-grouping methods of
    [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
    and [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
    (it was refused), and for
    [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)
    (it failed in
    [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html)).
  - [`bhattacharyya()`](https://cmmr.github.io/mieco/reference/bhattacharyya.md)
    of two samples that share no feature is an input error that names
    them, rather than an infinite distance that stopped clustering and
    ordinations with “NA/NaN/Inf in foreign function call”.
  - `dist_test(test = "mirkat")` no longer counts a missing value as a
    category of `groups`.
  - [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
    and the ordination scatter plots take `fill = 0` by default (was
    `FALSE`, which is still accepted, as is `TRUE`).
  - [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)’s
    scatter plot takes `groups` as a column of `data`.
  - [`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
    [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
    and
    [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
    take `feature_groups` as the name of a rank (`"Phylum"`) when
    `counts` is a phyloseq, rbiom or SummarizedExperiment object with a
    taxonomy.
  - `varpart(sets = )`: the sets as named lists of column names, for
    programs that don’t write formulas.
  - Messages a page can show as they are:
    - [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
      [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
      [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
      [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
      and
      [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
      name a sample with no counts left
      (`Sample "HMP12" has no counts ...`, not `Sample 12`), as an input
      error with its `samples`. The size factors’ errors that already
      named the sample (DESeq2’s, CSS, …) are input errors too.
    - The pseudocount chosen because the counts have zeros is said in a
      message of class `mieco_auto` (see `"auto"` above); the warning of
      class `mieco_pseudocount` is gone.
    - Plots show a model term as `Body Site = Saliva`, not R’s
      `` `Body Site`Saliva ``: the subtitles of the differential
      abundance plots, and a constrained ordination’s arrows and
      centroids (`Sex = Male`, not `SexMale`). The tables keep R’s
      names, which `covariate` takes.
    - [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
      leaves out sinks with fewer reads than `sink_depth`, with a
      warning of class `mieco_sinks_dropped` (was an error), as
      [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)
      leaves out shallow samples. It is still an error when no sink has
      enough.
  - Plots at about 800 x 600 pixels:
    - The margin for a numeric axis is sized to the ticks
      [`axis()`](https://rdrr.io/r/graphics/axis.html) draws
      (`0.0, 0.5, ...` where
      [`pretty()`](https://rdrr.io/r/base/pretty.html) gives
      `0, 1, ...`): the y-axis title of
      [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
      and others no longer covers the tick labels.
    - A long default title wraps onto as few lines as fit, as evenly as
      it can
      ([`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)’s
      were often three lines).
    - [`simper()`](https://cmmr.github.io/mieco/reference/simper.md)’s
      dot chart is fitted to the figure when neither `n_taxa` nor
      `pairs` is given: fewer taxa per pair (down to 5), then the first
      pairs, as the caption says.
    - Centroid labels
      ([`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
      constrained ordinations) are spread so that none covers another,
      with a line to a label that had to move.
    - [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)’s
      vertex labels sit clear of the triangle, and the tick labels clear
      of its edges at any resolution.
    - A distance or association heatmap with more rows than the figure
      can name legibly (hundreds of features) names none, and says so in
      the caption.
    - [`plot_network()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
      leaves out features without edges by default (`isolated = FALSE`;
      was `TRUE`), with a note in the caption; the legend’s lines are as
      wide as the edges, so their colours match.
    - The title over side-by-side panels
      ([`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md),
      [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md))
      starts at the first panel’s left edge.
    - New plot for
      [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md):
      a dot chart of the strongest pairs (`n_pairs`, default 30),
      coloured by sign
      ([`?assoc_pairs_plots`](https://cmmr.github.io/mieco/reference/assoc_pairs_plots.md)).
  - [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)’s
    `pseudocount` defaults to `"auto"`, a rule of its own: none when
    every sample’s numerator and denominator sum to more than 0 (a sum
    is positive unless all of its features are zero, so zeros in single
    features need none; the result is that of `pseudocount = 0`), else
    the shared pseudocount (half the smallest value above zero of the
    whole table) for every sample, saying how many samples needed it.
    Its default was 0, which left those samples `NA` (29% of one
    dataset’s); `pseudocount = 0` still does, with its warning.
    [`balance()`](https://cmmr.github.io/mieco/reference/balance.md)’s
    geometric means keep the shared `"auto"`.
  - [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
    [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
    [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
    [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
    and [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
    share one signature,
    `wrapper(input, method, groups, data, given, ...)`, which describes
    any model with column names and no formula. `groups` names what to
    test or constrain by (several columns, for a model method) and the
    new `given` what to adjust for:
    `da_test(counts, 'linda', 'status', meta, given = c('age', 'sex'))`,
    `dist_ord(dm, 'dbrda', 'treatment', meta, given = 'site')`,
    `dist_test(dm, 'permanova', 'treatment', meta, given = 'site')`. A
    formula, for interactions or random effects, is now given by name
    (`formula = ~ a * b`), not as the fifth argument.
  - Every list of methods
    ([`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md),
    [`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md),
    …) has the same standard columns: `id`, `name`, `design` (`"none"`,
    `"groups"` or `"model"`: what the method takes of `groups` and
    `given`), `seed`, `tree` and `added` (the version that added the
    method). `id` now comes before `name`, and the design that was
    `"formula"` is `"model"`.
  - New
    [`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)
    lists the wrapper functions, with each one’s input, the class of its
    results and its lister, and `list_methods(wrapper)` lists the
    methods of any of them. Method ids, the standard columns and the
    wrappers’ arguments are stable: see
    [`?list_wrappers`](https://cmmr.github.io/mieco/reference/wrappers.md).
  - Results come in a few kinds, each with a shared class after the
    result’s own: `mieco_dist`, `mieco_ord`, `mieco_test`,
    `mieco_types`, and now `mieco_alpha_test` (the tests of alpha
    diversity), `mieco_features` (every table with a row per feature and
    a `feature` column: all differential abundance results,
    [`simper()`](https://cmmr.github.io/mieco/reference/simper.md),
    [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
    [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
    [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md),
    [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
    [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md))
    and `mieco_model` (results with a
    [`predict()`](https://rdrr.io/r/stats/predict.html) method:
    [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
    [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
    [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
    [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)).
    [`?mieco_kinds`](https://cmmr.github.io/mieco/reference/mieco_kinds.md)
    maps which functions make and take each kind.
  - New
    [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    describes every exported function and
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
    other programs, such as a web interface: what it returns, and for
    each argument its type, a one-sentence description (from the help
    page), its default, whether `NULL` is allowed and what it means, its
    choices (a method’s or metric’s are its registry’s rows), its
    limits, and where data-dependent choices come from (columns of
    `data`, levels of `groups`, features). Model formulas are described
    by the parts a form can build: fixed terms, interactions, splines,
    random intercepts and slopes, and `Condition()` terms. New
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    checks a request against it without running the function, and
    returns the arguments as the function would read them (a method’s
    name as its id, a model’s parts as its formula). The full test suite
    fails when an export, an argument, a default, a choice or a limit
    drifts from the description. Every function that takes a count table
    says what values it may hold (`count_values`: whole-number `counts`,
    `proportions` or any `abundances`, as the method lists’ `input`
    column says; for a wrapper, its method’s), so that a front end can
    hide the functions that refuse a table of relative abundances; the
    full suite observes each function again. Its text is plain: the help
    pages’ mathematics is written with Unicode symbols, never as markup.
    The rules between arguments are written for 56 functions (108 rules,
    such as
    [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md)’s
    `depth` or `coverage`, a tree or `taxa_dm`, `groups` or `formula`,
    DESeq2’s equivalence tests needing an `lfc_threshold`), and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    applies them; a rule’s elements may be conditions, and a rule may
    apply only `when` others hold.
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    for every function is also a file,
    `system.file("schema", "schema.json", package = "mieco")`, for
    programs that have no R (a Python package, a command-line program,
    Galaxy and QIIME 2 wrappers, a web page). It holds the registries of
    methods, metrics and normalizations that arguments are chosen from,
    and the references they cite, too. Its `about` says how it is laid
    out.

- [`ace()`](https://cmmr.github.io/mieco/reference/ace.md) with a
  `cutoff` of 2^31 - 1 or more no longer ends R: a cutoff that no
  integer holds is an error, and a large one takes no more memory than
  the counts ask for.
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of
  three samples’ distances, ordered with `clust`, no longer has a column
  `order`: that is the samples’ order, not a value of the pairs.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  no longer says that an argument has too few levels when the caller
  supplies its values and they are not known.

- Arguments whose help gave a limit that wasn’t checked are now refused
  outside it: `power <= 0` in
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) and
  [`minkowski()`](https://cmmr.github.io/mieco/reference/minkowski.md),
  a negative `max_bias_corr` in the `secom_*()` functions,
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)’s
  `alpha` of 0 or 1, negative `permutations` in
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
  [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)
  and [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
  an out-of-range `seed` in
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md),
  [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  and [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
  a negative `pseudocount` in
  [`divergence()`](https://cmmr.github.io/mieco/reference/divergence.md),
  `rarefy(times = 0)`, and a few plot arguments (`p_max`, `alpha`,
  `n_features = 0`).
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  with a `max_iters` too small for any cross-validation fold now says
  so, instead of failing with R’s “missing value where TRUE/FALSE
  needed”.

- `plot(x)`’s note naming a result’s other plots is a condition of class
  `mieco_plot_note`; `options(mieco.plot_note = FALSE)` turns it off.

  - Every list of methods also says what each method takes and costs:
    `input` (counts, any abundances, proportions, absolute abundances,
    distances or values), whether it takes a numeric variable,
    covariates, blocks of samples or random effects, how its run time
    grows with samples and features (`cost`), whether it takes
    permutations or draws, and `cpus`, with `citation` keys into the new
    [`list_references()`](https://cmmr.github.io/mieco/reference/list_references.md),
    the one table of every reference the help pages cite, and, for a
    newcomer, a `tier` (recommended, standard or specialist) and a
    `use_when` sentence.
  - New
    [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
    returns the same six columns (`metric`, `comparison`, `effect`,
    `statistic`, `p_value`, `p_adjusted`) from any test of alpha
    diversity, as
    [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
    does for differential abundance.
  - Renamed, so that a published method keeps its own name: the batch
    corrections are
    [`combat()`](https://cmmr.github.io/mieco/reference/combat.md),
    [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md),
    [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md),
    [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md)
    and [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)
    (were `batch_*()`); `secom_distance()` is
    [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
    (a distance correlation, not a distance); `composition_barplot()`
    and `abundance_heatmap()` are
    [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
    and
    [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
    as the other functions that only draw end in `_plot`.
    [`simper()`](https://cmmr.github.io/mieco/reference/simper.md)’s
    `taxon` column is `feature`.
  - Every differential-abundance result has the class `mieco_da` after
    its own, and the new
    [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
    returns the same six columns (`feature`, `covariate`, `effect`,
    `p_value`, `p_adjusted`, `reject`) from any of them, including
    methods added later.
  - New
    [`list_norms()`](https://cmmr.github.io/mieco/reference/norms.md)
    and
    [`match_norm()`](https://cmmr.github.io/mieco/reference/norms.md)
    list and match the `norm` choices, as
    [`list_metrics()`](https://cmmr.github.io/mieco/reference/metrics.md)
    does the metrics.
  - [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md),
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
    and
    [`match_da_test()`](https://cmmr.github.io/mieco/reference/da_tests.md)
    select the method with `test`, as
    [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
    and
    [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
    do.
  - DESeq2’s likelihood ratio test is its own function,
    [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md)
    (as
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    is), and a
    [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
    method;
    [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md) no
    longer takes `test` or `reduced`.
  - Errors are classed conditions that code can catch by class: every
    error from mieco’s R code is a `mieco_error`; a bad argument or
    input is a `mieco_input_error` (with fields `arg`, `samples` and
    `columns`), metadata that can’t be matched to the samples a
    `mieco_match_error`, and a missing value where no sample can be left
    out a `mieco_na_error`. The warning for samples left out for missing
    metadata is a `mieco_na_dropped`. See
    [`?mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md).
    Messages of the shared argument checks no longer start with R’s
    [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) text (such as
    `cpus > 0 is not TRUE`).

- mieco runs from the command line, without a line of R: 366 of its 389
  functions, on files.
  `mieco permanova --dm bray.moxi --groups site --data meta.tsv --out test.tsv`.

  - The program is a script in the package,
    `system.file("exec", "mieco", package = "mieco")`, which calls the
    new
    [`mieco_cli()`](https://cmmr.github.io/mieco/reference/mieco_cli.md).
    Every argument is a flag of its name; `mieco <function> --help`
    lists them, from the same description as
    [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md).
  - It reads count tables, metadata and distances as tab-separated text,
    BIOM tables (JSON or text), moxi files and Newick trees, gzipped or
    not; a gzipped file that is damaged is an error, not the rows before
    the damage. A count table has its samples in columns, as pipelines
    write them, or in rows with `--samples rows`; matrices in R keep
    theirs in rows. A last column `taxonomy` (or `Consensus Lineage`)
    beside samples in columns is left out, whatever the table’s header.
    It writes a result’s tables (`--out`, `--part`), its figures
    (`--plot`, as SVG, PDF or PNG), and the whole result as a moxi file
    (`--result`), which the next command, R or Python reads back without
    loss: numbers to the last bit, with the title and the history. The
    file has the study that the result was made from too, and the result
    as matrices and tables of the format, for any program that reads
    moxi files. (Result files were JSON until now; those aren’t read any
    more.)
  - Every result file holds the call that made it, and `mieco run` runs
    it again. `mieco check` checks a call without running it, and
    `mieco schema` writes
    [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    as JSON.
  - The exit status is 0, 1 (a computation failed), 2 (the command or
    its input is wrong) or 3 (not possible here); errors and warnings
    are on the standard error, with `--messages json` as JSON.
  - The same program is being written in C, which needs no R: CMake
    builds it from this repository. It has every function that runs in
    the core, 280 so far, with the same flags and files, and draws
    ordinations (`--plot figure.svg`).

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  read only the help pages they need: the first call in a session takes
  milliseconds, not seconds.

- mieco covers a whole microbial ecology analysis: besides alpha and
  beta diversity, it ordinates samples and tests what explains their
  distances (see below).
  [`vignette("ordination")`](https://cmmr.github.io/mieco/articles/ordination.md)
  and
  [`vignette("stat_tests")`](https://cmmr.github.io/mieco/articles/stat_tests.md)
  walk through both, and the README and
  [`vignette("mieco")`](https://cmmr.github.io/mieco/articles/mieco.md)
  give an overview of everything the package does.

- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  draw mieco’s results with base graphics (only ‘graphics’ and
  ‘grDevices’, from R 3.6.0 on), taking their titles, axis labels,
  subtitles and legends from what each result holds, and computing
  nothing new:

  - Ordinations
    ([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
    [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
    [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
    …) draw two axes, labelled with their share of the variance, with
    the method’s fit in the subtitle (stress, R-squared, …).
    `plot(ord, "Species", iris)` colours the samples by a column of
    metadata, with a legend, by the same `groups` and `data` as the
    tests; supervised ordinations colour by their own groups. Loadings,
    constraint arrows, centroids and a Procrustes rotation’s target are
    drawn on top.
  - `plot(envfit(...), add = TRUE)` adds the fitted variables to an
    ordination plot.
  - Permutation tests show the permutation distribution of their
    statistic, with the observed value marked;
    [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) and
    [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
    show each group’s within-group distance or dispersion, and
    [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
    its Procrustes fit (each with `type = "null"` for the distribution).
  - [`simper()`](https://cmmr.github.io/mieco/reference/simper.md) gives
    a dot chart of the taxa that contribute most to each pair’s
    dissimilarity,
    [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
    a volcano, effect, MA or forest plot (see below),
    [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) a dot
    chart of W,
    [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) a
    Venn diagram of the fractions (two to four sets),
    [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
    the adjusted R-squared at each step, and
    [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) the
    best correlation for each number of variables.
  - Distance matrices give a heatmap, in the samples’ order or sorted by
    `groups`, with a colour key: those of
    [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
    and every metric function, of
    [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
    [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
    [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) (over
    features), and
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)’s `dm`.
    These now have class `c("mieco_dist", "dist")`, so that
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) knows them;
    base R has no
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
    `dist` objects, and every function for `dist` objects works on them
    as before. Code that checks `identical(class(d), "dist")` or
    `class(d) == "dist"` should use `inherits(d, "dist")` instead.
  - [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
    give a volcano, effect, MA or forest plot of one covariate’s log
    fold changes,
    [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    and
    [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    a heatmap of the log fold change of each feature in each comparison,
    and
    [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    and
    [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    a dot chart of their statistics.

- Plots measure their text before drawing it. No category label is left
  out or drawn over another: names that don’t fit side by side are
  wrapped onto two lines, then turned 45 degrees, then 90 degrees, and
  made smaller only when none of those fits; the margins grow to hold
  them. Titles and subtitles start at the plot’s left edge (as in
  ggplot2), not centred; they wrap to the figure’s width, and stay
  inside it, in `par(mfrow = ...)` and
  [`layout()`](https://rdrr.io/r/graphics/layout.html) as on a page of
  their own. The box plots of the alpha diversity tests stack their
  brackets in as few levels as fit, each a line of text above the last.

- Every plot puts its text in the same three places. The title says what
  the plot shows. The subtitle, now directly under the title rather than
  under the plot, holds only statistics: a test’s statistic and p-value,
  a model’s fit, a stress. A new caption, in smaller grey type under the
  plot, holds notes on the method: how samples are ordered or clustered,
  what bands, whiskers, ellipses or filled points mean, thresholds,
  permutations, and what was left out. Neither is drawn when it would
  add nothing, and neither repeats the title or an axis title. Every
  plot method takes `sub =` and `caption =` to replace them (`""` drops
  one).

- [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  and the metric functions
  ([`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md),
  [`observed()`](https://cmmr.github.io/mieco/reference/observed.md),
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md), …)
  return their values with the metric’s ID and name (class
  `mieco_alpha`; see
  [`?mieco_alpha`](https://cmmr.github.io/mieco/reference/mieco_alpha.md)),
  so the tests and plots made from `adv <- shannon(counts)` name the
  metric, not the variable: “Kruskal-Wallis Test of Shannon Diversity
  Index”, with `metric` `"shannon"` (and so the column of
  [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md)).
  The values print, and compute, as the plain named vector they were;
  arithmetic, subsets and data frames of them are plain.
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
  and
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
  are titled for what they draw: “Composition of 49 Samples by site”,
  “Top 20 Features in 49 Samples by site”.

- Every function that returns a distance matrix,
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) and
  its 55 metric functions,
  [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md), takes
  `clust`, to cluster the samples before returning it: one of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)’s linkage
  methods (`"average"`, `"complete"`, `"single"`, `"ward.D"`,
  `"ward.D2"`, `"mcquitty"`, `"median"`, `"centroid"`), or `"pcoa"` to
  order them along the first axis of
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md). Clustering
  **reorders the samples** of the result, with their labels (unnamed
  samples are labelled with their input positions); the matrix’s `order`
  attribute gives each one’s position in the input. mieco’s ordinations
  and tests put the samples back in their input order before analysing
  them, so metadata lines up whether matched by name or by position; for
  other packages, reorder metadata with `attr(d, "order")`.
  `clust = NULL`, the default, leaves the matrix as it was, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) then clusters
  it by average linkage for the heatmap; `clust = FALSE` (kept as
  `"none"`) keeps the input order in the plot too.

- New partition of beta diversity (Baselga 2010, 2012, 2013, 2017), as
  ‘betapart’ computes it:

  - Eight new beta metrics, run by
    [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
    like any other:
    [`sorensen_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
    (Simpson dissimilarity, `"betasim"`),
    [`sorensen_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md),
    [`jaccard_turnover()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
    and
    [`jaccard_nestedness()`](https://cmmr.github.io/mieco/reference/sorensen_turnover.md)
    of presence/absence; and
    [`bray_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md),
    [`bray_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md),
    [`soergel_balanced()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
    and
    [`soergel_gradient()`](https://cmmr.github.io/mieco/reference/bray_balanced.md)
    (the Ruzicka components) of abundances, ported from ‘abdiv’ (MIT).
    Each pair of components adds up to
    [`sorensen()`](https://cmmr.github.io/mieco/reference/sorensen.md),
    [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md),
    [`bray()`](https://cmmr.github.io/mieco/reference/bray.md) or
    [`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md).
  - New
    [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md)
    returns all three distance matrices of a family
    (`index = "sorensen"`, `"jaccard"`, `"bray"` or `"ruzicka"`) from
    one pass over the pairs, as `betapart::beta.pair()` and
    `beta.pair.abund()`;
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
    pair’s turnover against its nestedness.
  - New
    [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
    gives the multiple-site values of a whole set of samples, as
    `beta.multi()` and `beta.multi.abund()`, and with `n_sites`, of
    `n_draws` random subsets of that many samples (as `beta.sample()`,
    with mieco’s own random numbers: `seed`);
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
    draws’ densities.
  - `beta_div(x, "Bray-Curtis")` (alias `"braycurtis"`, or `"bc"`) still
    selects [`bray()`](https://cmmr.github.io/mieco/reference/bray.md)
    now that other metric names begin with “Bray-Curtis”.

- Nine new beta metrics complete vegan’s `vegdist()`, every one
  multithreaded and run by
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
  like any other:
  [`kulczynski()`](https://cmmr.github.io/mieco/reference/kulczynski.md),
  [`binomial_deviance()`](https://cmmr.github.io/mieco/reference/binomial_deviance.md)
  (`"binomial"`),
  [`cao()`](https://cmmr.github.io/mieco/reference/cao.md),
  [`chao_jaccard()`](https://cmmr.github.io/mieco/reference/chao_jaccard.md)
  (`"chao"`),
  [`alt_gower()`](https://cmmr.github.io/mieco/reference/alt_gower.md)
  (`"altGower"`),
  [`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md)
  (`"mahalanobis"`) and
  [`chisq_distance()`](https://cmmr.github.io/mieco/reference/chisq_distance.md)
  (`"chisq"`) of abundances, and
  [`mountford()`](https://cmmr.github.io/mieco/reference/mountford.md)
  and
  [`raup_crick()`](https://cmmr.github.io/mieco/reference/raup_crick.md)
  (`"raup"`) of presence/absence. They equal `vegdist()`‘s values
  (Mountford’s to about 1e-10 where vegan’s iterations converge; for
  richer samples mieco’s is the exact root).
  [`raup_crick()`](https://cmmr.github.io/mieco/reference/raup_crick.md)
  is vegdist’s analytic index, not vegan’s simulated `raupcrick()`.
  [`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md)
  stops with an error where the features’ covariance is singular, where
  vegan returns near-constant values. The docs of
  [`jaccard()`](https://cmmr.github.io/mieco/reference/jaccard.md),
  [`soergel()`](https://cmmr.github.io/mieco/reference/soergel.md) and
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
  give how every `vegdist()` method maps to mieco’s metrics.

- New `count_rollup(counts, feature_groups)` sums a count table’s
  features into groups, such as genera into phyla (rbiom’s
  `taxa_rollup()`, phyloseq’s `tax_glom()`). Groups may be character,
  numeric, factor or logical, matched to the features by name or
  position; `NA` becomes `"Unassigned"`. Every table class is summed in
  C, in the input’s class and orientation.

- New library-size normalizations as `norm` choices, for
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  and every function with a `norm` argument: `'css'` (cumulative-sum
  scaling, metagenomeSeq), `'tmm'` (trimmed mean of M-values, edgeR),
  `'rle'` (relative log expression, DESeq2’s median of ratios; not
  [`base::rle()`](https://rdrr.io/r/base/rle.html)), `'rle_poscounts'`
  (DESeq2’s `type = "poscounts"`) and `'gmpr'` (geometric mean of
  pairwise ratios, GUniFrac). Each divides a sample by a size factor
  that depends on every sample in the table; zeros stay zero, so sparse
  tables stay sparse. New
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  returns the factors (with edgeR’s normalization factors and library
  sizes, and metagenomeSeq’s `normFactors` and percentile, as
  attributes), matching metagenomeSeq, edgeR, DESeq2 and GUniFrac. The
  CSS code is ported from metagenomeSeq (Artistic-2.0); TMM, RLE and
  GMPR are written from the papers.
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) and
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  compute the factors from the samples that match the ordination only
  (and `norm = 'chisq'`’s feature totals now leave out unmatched samples
  too).
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  accept them;
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  and
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  refuse them, as `'chisq'`, since new samples couldn’t be scaled as the
  training ones.

- `norm = 'r'` used to mean `'rclr'`; with `'rle'` and `'rle_poscounts'`
  it is now ambiguous, an error. Write `'rclr'`.

- A `norm` that names no normalization, or the start of several, is an
  input error of mieco’s own (`mieco_input_error`, `arg = "norm"`):
  “`norm` must be one of”none”, “percent”, …“, in place of
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html)’s”‘arg’ should
  be one of …“. What is accepted is the same: a name or the start of
  just one, in any case.

- New `norm = 'chisq'`, the chi-square transformation (vegan’s
  `decostand(x, "chi.square")`), for every metric with a `norm` argument
  and for
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md);
  `euclidean(x, norm = 'chisq')` is `chisq_distance(x)`.
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  refuses it, since it scales by the whole table’s feature totals.

- Distance matrices, ordinations, permutation tests and
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) have a
  title, which [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  uses unless given `main`
  ([`?mieco_display`](https://cmmr.github.io/mieco/reference/mieco.md)):
  the method’s name, then the title of the result it was computed from,
  such as “Principal Coordinates Analysis of Bray-Curtis Dissimilarity”.
  It is kept in one attribute, `display`, a list for mieco’s own
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html), beside a distance
  matrix’s `clust`; set `attr(x, "display")$title` to retitle a result.
  A distance matrix’s `method` attribute is its metric’s ID (such as
  `"bray"`), as [`stats::dist()`](https://rdrr.io/r/stats/dist.html)
  sets it. Results don’t record the arguments or earlier steps they were
  made with. Arithmetic on a distance matrix (such as `sqrt(d)`) drops
  its title and `method`, since they no longer describe its values.
  [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) no longer
  return their `denominator` and `pseudocount` as attributes.

- Ordinations, distance matrices and mieco’s data frames (from
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  their post-hoc tests,
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`simper()`](https://cmmr.github.io/mieco/reference/simper.md),
  [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) and
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)) print
  a preview, in the manner of the tibble package, rather than every
  value
  ([`?print_mieco`](https://cmmr.github.io/mieco/reference/print_mieco.md)):
  a header with the object’s kind, size and title; the first 10 rows
  (all of up to 20), with each column’s type; the columns that fit the
  console; and a footer counting what was left out and naming the other
  attributes. A distance matrix shows the top-left corner of its lower
  triangle. `print(x, n = Inf)` shows every row, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html),
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) or
  [`unclass()`](https://rdrr.io/r/base/class.html) give the plain
  object. Every function’s examples print its result.

- New [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) runs a
  principal coordinates analysis (classical multidimensional scaling) on
  a `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md). It
  gives the same coordinates and eigenvalues as
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html), `ape::pcoa()`,
  and `vegan::wcmdscale()` (up to each axis’s sign), but computes only
  the first few axes (`n_axes = 3` by default), in parallel C, without
  forming an n-by-n matrix. Its results are identical for any number of
  `cpus`. `correction = "lingoes"` or `"cailliez"` adds the smallest
  constant to the squared distances, or to the distances, that leaves no
  negative eigenvalue, giving the same constants, eigenvalues and
  coordinates as `ape::pcoa()`, `vegan::wcmdscale(add = )` and
  `cmdscale(add = TRUE)`, again without an n-by-n (or 2n-by-2n) matrix:
  with 2,000 samples, `"cailliez"` takes 20 seconds where
  `cmdscale(add = TRUE)` takes 2 minutes. Every result has `correction`
  and `constant` attributes.

- New
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
  fits the features of a table (taxa counts, or environmental variables)
  onto the axes of a finished ordination (PCoA, NMDS, PCA, RPCA, RDA,
  CCA, db-RDA and the other linear ones, not the embeddings), for arrows
  drawn by `plot(ord, arrows = )`: the table can be another than the
  ordination’s, such as its genera over an ordination of OTUs. For a
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) result it
  computes the same scores as scikit-bio’s
  [`pcoa_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md),
  in parallel C, keeping sparse tables sparse; it takes every table type
  and `norm` that
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) does.
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) gives
  the same directions with permutation tests.

- Every ordination function takes the number of axes to return as
  `n_axes` (3 by default for the methods whose axes have eigenvalues:
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md) and
  [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md);
  2 for [`mds()`](https://cmmr.github.io/mieco/reference/mds.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and
  [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md)). The
  name says what it counts; `k`, as
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) and vegan call
  it, often means a number of neighbours in these methods.

- New [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)
  runs any distance-based ordination method by name, as
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
  does for beta diversity metrics and
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  does for statistical tests, with the method’s own arguments:
  `dist_ord(dm, "nmds")` is `nmds(dm)`.
  [`list_dist_ords()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
  and
  [`match_dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ords.md)
  list and look up the methods.
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
  with
  [`list_count_ords()`](https://cmmr.github.io/mieco/reference/count_ords.md)
  and
  [`match_count_ord()`](https://cmmr.github.io/mieco/reference/count_ords.md),
  does the same for the methods that take a count table rather than
  distances, [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md),
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
  [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) and
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md):
  `count_ord(counts, "pca")` is `pca(counts)`. Each wrapper points to
  the other when given the other’s method, and to
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  when given a test. Every ordination method returns the same kind of
  result: a sample-by-axis matrix (of class `"mieco_ord"`, which prints
  its attributes’ names rather than their contents) whose attributes
  start with `method`, `eig`, and `prop`. Every method rejects negative
  distances (beyond rounding error), and `seed` can be given to any of
  them through
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md).

- New [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md) runs
  non-metric multidimensional scaling with the SMACOF algorithm of
  scikit-learn’s non-metric `MDS()`, ported to parallel C. It starts
  from the PCoA solution and from `n_starts` random configurations,
  keeps the one with the lowest Kruskal stress-1, and centers it,
  rotates it to principal axes, and scales it to the distances. Tied
  distances use Kruskal’s primary approach (as in `vegan::metaMDS()`),
  or scikit-learn’s secondary one with `ties = "secondary"`. The
  distances are sorted once and shared by all starts; nothing n-by-n is
  formed. Each start runs at most `max_iters` iterations, or stops when
  the stress improves by less than `tol`. Random starts come from a
  `seed` argument, and results are identical for any number of `cpus`.
  The result’s attributes are `stress`, `converged`, `n_iters`,
  `n_starts`, `best_start`, `n_best`, and `ties`.

- New [`mds()`](https://cmmr.github.io/mieco/reference/mds.md) runs
  metric multidimensional scaling with the SMACOF algorithm of
  scikit-learn’s metric `MDS()`, fitting the distances themselves rather
  than their ranks. It shares
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md)’s engine,
  starts, arguments (without `ties`) and result format, and has no limit
  on the number of samples. `dist_ord(dm, "mds")` and `"metric MDS"`
  select it; `"classical MDS"`, `"pco"` and `"cmdscale"` select
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md).

- New [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md)
  runs an Isomap (isometric feature mapping) ordination: it links each
  sample to its `n_neighbors` nearest neighbors (or to those within a
  `radius`), replaces each distance with the shortest path through that
  graph, and runs
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) on those
  geodesic distances, which keeps long ecological gradients straight
  where [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) bends
  them into an arch. A C port of scikit-learn’s
  `Isomap(metric = "precomputed")`, it gives the same geodesic distances
  and embedding to rounding, breaks ties by sample order, and joins
  disconnected neighbor graphs at their closest samples, with a warning
  (`vegan::isomap()` stops instead; note that its `k` is the number of
  neighbors, while
  [`isomap()`](https://cmmr.github.io/mieco/reference/isomap.md)’s
  `n_axes` is the number of axes). The neighbor and shortest-path
  searches run in parallel without an n-by-n matrix, and results are
  identical for any number of `cpus`.

- New
  [`diffusion_map()`](https://cmmr.github.io/mieco/reference/diffusion_map.md)
  runs a diffusion map (Coifman & Lafon 2006): a random walk among each
  sample’s `n_neighbors` nearest neighbours, whose transition matrix’s
  leading eigenvectors, scaled by their eigenvalues to the power `t`,
  place samples so that Euclidean distances on the map are diffusion
  distances. It suits gradients and trajectories. Three kernels:
  pydiffmap’s fixed-bandwidth Gaussian (the default, with Berry, Harlim
  & Giannakis’s automatic `epsilon = "bgh"`), and scanpy’s adaptive
  Gaussian (Haghverdi et al. 2016) and UMAP fuzzy graph; `alpha` sets
  Coifman & Lafon’s density normalization. It matches pydiffmap 0.2.0.1
  and scanpy 1.13.0 (eigenvalues to about 1e-15, components to about
  1e-10, up to sign) given the same neighbours. A disconnected neighbour
  graph gives a warning and well-defined components that separate its
  pieces. Parallel C from the packed distances, with a sparse kernel and
  block Lanczos, the same for any `cpus`;
  `dist_ord(dm, "diffusion_map")` (or `"diffmap"`) runs it.

- New [`phate()`](https://cmmr.github.io/mieco/reference/phate.md) runs
  PHATE (Potential of Heat-diffusion for Affinity-based Trajectory
  Embedding; Moon et al. 2019), which shows trajectories, branches and
  gradients in two dimensions: a random walk of `t` steps among near
  neighbours, distances between the logarithms of where the walks end
  (`gamma = 1`; or their square roots, `0`, or the probabilities, `-1`),
  and metric MDS of those by SMACOF. `t = "auto"` takes the knee of the
  von Neumann entropy (the `entropy` attribute). mieco’s own code: the
  reference implementation is under a non-commercial licence, so
  [`phate()`](https://cmmr.github.io/mieco/reference/phate.md) was
  written from the paper and from a specification of what the reference
  computes, by a two-team clean room, and none of its outputs are
  stored. Given the same distances and settings (with its SMACOF solver)
  it gives the reference’s potential distances and automatic `t`, and
  its coordinates to at least six digits; the help page says where these
  depart from the paper. Works from `dm`, with a warning when the
  neighbour graph is in separate pieces; threaded C, the same for any
  `cpus`; `dist_ord(dm, "phate")` runs it.

- New [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md)
  runs LargeVis (Tang, Liu, Zhang & Mei 2016) from `dm`: t-SNE’s weights
  over near neighbours, laid out by negative sampling. UMAP has
  superseded it; it is there for comparison with earlier work. The
  gradient follows uwot’s C++ headers (BSD-2), in
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md)’s
  optimizer: from the same start and seeds, the weights (to rounding)
  and the layout are those of `uwot::lvish(batch = TRUE)`, and the same
  for any `cpus`, which the paper’s asynchronous optimization isn’t.
  `n_epochs = "auto"` samples the paper’s 10,000 neighbour pairs per
  sample. `dist_ord(dm, "largevis")` (or `"lvish"`) runs it.

- [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) centres and
  scales its PCoA start (`init = "pcoa"`, or an unconnected neighbour
  graph) in plain double precision, not R’s long double, so that these
  layouts too are the same on every platform.

- New [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md)
  runs Pairwise Controlled Manifold Approximation (PaCMAP; Wang, Huang,
  Rudin & Shaposhnik 2021), a neighbour embedding that pulls each
  sample’s near neighbours close, holds mid-near pairs together and
  pushes further pairs apart, with weights that change over three
  phases, so that clusters keep their places relative to each other. A
  parallel C port of the Python package pacmap 0.9.1 (Apache-2.0) that
  works from `dm` directly, with exact neighbours, in double precision,
  and with PCG random pairs, so results are identical for any `cpus`.
  Given the same random draws it picks the same pairs as PaCMAP, and
  from the same pairs and start it gives PaCMAP’s layout (run in double
  precision) to about 1e-13; its layouts keep neighbours,
  trustworthiness and triplet order as well as PaCMAP’s.
  `dist_ord(dm, "pacmap")` runs it.

- New [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md) runs
  t-distributed stochastic neighbor embedding (t-SNE) on a `dist`
  object, as a port of scikit-learn’s `TSNE` to parallel C.
  `gradient = "auto"` uses the exact gradient for up to 500 samples (or
  more than 3 dimensions) and the Barnes-Hut approximation (a quadtree
  in 2 dimensions, an octree in 3) above that. It finds nearest
  neighbors exactly from the distances and never forms an n-by-n matrix.
  It starts from the PCoA solution by default, sets the learning rate
  with scikit-learn’s rule (`learning_rate = "auto"`), stops early once
  the layout stops improving (at most `max_iters` iterations; the number
  run is the `n_iters` attribute), and lowers `perplexity` for small
  datasets. Its layouts match scikit-learn’s and `Rtsne::Rtsne()`’s in
  quality. Random starts come from a `seed` argument, and results are
  identical for any number of `cpus`.

- New [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) runs a
  uniform manifold approximation and projection (UMAP) on a `dist`
  object, following `uwot::umap()` and its defaults: exact nearest
  neighbours, smooth-kNN calibration and fuzzy union (identical to
  uwot’s), a spectral start from the normalized graph Laplacian, and the
  layout optimization of uwot’s batch mode (`batch = TRUE`: per-epoch
  gradients, then Adam), which gives uwot’s coordinates from the same
  start and seeds. Every stage runs in parallel C, the neighbours
  straight from the dist triangle without an n-by-n matrix. Random
  numbers come from a `seed` argument, and results are identical for any
  number of `cpus`. `min_dist` defaults to the canonical 0.1
  (umap-learn’s), not uwot’s 0.01.

- New
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  runs a permutational multivariate analysis of variance on a `dist`
  object and sample metadata. Like mieco’s other tests, it takes
  `groups`: one value per sample (categories or a numeric covariate), or
  a column name of `data`. For several variables, give `data` and a
  `formula` instead: factors, covariates, interactions, and
  `Condition()` terms. It gives the same table as `vegan::adonis2()`
  (Df, sums of squares, R2, F, and p-values), testing the model as a
  whole or each term sequentially, marginally, or by contrast, with
  optional `strata`. Given the same permutation matrix, its permuted F
  statistics and p-values are identical to `adonis2()`’s. It returns a
  list of class `"mieco_test"`, like
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md): the
  model’s F, p-value, z-score (as `summary(vegan::permustats())`) and
  number of permutations come first, whatever `by` is, then its R2 and
  `adonis2()`’s table, as `table`. The sums of squares come straight
  from the dist triangle, without the n-by-n matrices `adonis2()` builds
  for each permutation, and permutations run in parallel. On one thread
  it is 25 to 50 times faster than `adonis2()` with 200 samples, and 100
  to 300 times faster with 1,000. Permutations come from a `seed`
  argument, and results are identical for any number of `cpus`. Like
  `adonis2()`, it also takes the distances on the left-hand side of a
  formula: `permanova(dm ~ treatment + ph, data)`.

- New [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) runs a
  multi-response permutation procedure on a `dist` object and each
  sample’s group, as `vegan::mrpp()`: the observed and expected weighted
  mean within-group distance (delta), the chance-corrected within-group
  agreement A, each group’s mean distance, and a permutation p-value,
  with group weights `'n'`, `'n-1'` or `'n(n-1)'` (vegan’s `weight.type`
  1 to 3) and optional `strata`. It also gives the standardized effect
  size z of `summary(vegan::permustats())`. Given the same permutation
  matrix, its permuted deltas, p-values and z are those of
  `vegan::mrpp()`. Each permutation costs one comparison per pair of
  samples, read straight from the dist triangle; with 500 samples and
  999 permutations it is about 60 times faster than `vegan::mrpp()` on
  one thread. Results are identical for any number of `cpus`. Like
  mieco’s other permutation tests, it returns a list of class
  `"mieco_test"` whose `statistic`, `p_value`, `z` and `n_perm` come
  first, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) turns
  it into one row with the same columns for every test.

- New [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md)
  runs an analysis of similarities (ANOSIM) on a `dist` object and each
  sample’s group, given as a vector or as a column of sample metadata,
  with optional `strata`. Given the same permutation matrix, its R
  statistic, permuted R values and p-value match `vegan::anosim()`’s. It
  ranks the distances once, with a radix sort, and then each permutation
  needs only one pass over the ranks, without the n-by-n matrices
  `vegan::anosim()` builds; permutations run in parallel. With 300
  samples and 999 permutations it takes under a tenth of a second,
  against about seven for `vegan::anosim()`. Results are identical for
  any number of `cpus`.

- New [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
  tests the homogeneity of multivariate dispersions (PERMDISP), as
  `vegan::betadisper()` followed by `vegan::permutest()`: each sample’s
  distance to its group’s centroid (the default) or spatial median, each
  group’s mean distance, and the ANOVA F with a permutation p-value,
  plus optional pairwise t tests and small-group bias adjustment.
  Distances to centroids come from the distances within groups alone,
  with no eigendecomposition: they match `betadisper()`’s to rounding
  error, and are about 100 times faster with 1,000 samples.
  `betadisper()` defaults to spatial medians instead: pass
  `type = "median"` to compare with it.
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
  solves them exactly, where `betadisper()`’s optimizer stops at about
  1e-5. Given the same permutation matrix, its p-values are identical to
  `permutest()`’s. Permutations come from a `seed` argument, can be
  restricted to `strata`, and results are identical for any number of
  `cpus`.

- New [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md)
  runs a Mantel test of the correlation between two distance matrices
  (Pearson, Spearman, or Kendall), and new
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)
  a partial Mantel test, which removes the effect of a third (`given`).
  They give the same statistics as `vegan::mantel()` and
  `vegan::mantel.partial()`, and, given the same permutation matrix, the
  same permuted statistics and p-values. The second and third matrices
  may also be numeric vectors, one value per sample (such as age), and
  samples are matched by name. They add lower-tail and two-sided tests
  (`alternative`). Each permutation is one pass over the dist triangle,
  with no n-by-n matrix (Kendall’s tau-b by Knight’s merge sort rather
  than [`cor()`](https://rdrr.io/r/stats/cor.html)’s quadratic count),
  and permutations run in parallel. Permutations come from a `seed`
  argument, and results are identical for any number of `cpus`.

- New
  [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)
  draws a Mantel correlogram: how community similarity changes with
  (geographic or other) distance. It splits the pairs of samples into
  distance classes (Sturges’ rule by default, or `n_classes` or
  `breaks`) and tests each class with a Mantel test against the class’s
  model matrix, with p-values adjusted progressively (`p_adjust`,
  `progressive`). It gives the same classes, statistics, and p-values
  (raw and adjusted, given the same permutation matrix) as
  `vegan::mantel.correlog()`. `y` may be a distance matrix, coordinates,
  or columns of `data`. Every class’s statistic depends on a permutation
  only through a sum over the class, so each permutation is one pass
  over the pairs for all classes (for Kendall’s tau-b too), in parallel.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  correlogram.

- New
  [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
  fits a multiple regression on distance matrices (MRM): one distance
  matrix (such as community dissimilarities) regressed on several others
  (geographic distance, differences in pH, …), with permutation p-values
  for each coefficient (pseudo-t) and for the whole model (F). Terms
  come as distance matrices, coordinates, one value per sample, or a
  formula of sample metadata, whose numbers become absolute differences,
  matrices Euclidean distances, and factors 0 (same) or 1 (different).
  `method = 'spearman'` regresses the ranks. It gives the same
  coefficients, R^2, F, and p-values (given the same permutations) as
  `ecodist::MRM()`. Each permutation is one pass over the pairs, in
  parallel, with `strata` for restricted permutations. `backward = TRUE`
  simplifies the model by backward elimination (Lichstein 2007): the
  least significant term is removed and the model refitted, with the
  same permutations, until every term left has a p-value of at most
  `alpha`; `elimination` records each step.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  standardized coefficients.

- New `dist_test(dm, test, groups, data, ...)` runs any of these tests
  by name, as
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md)
  does for ordination methods:
  `dist_test(dm, "mrpp", "treatment", meta)` is
  `mrpp(dm, "treatment", meta)`, and other arguments (such as
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md)’s
  `method`) pass through. It checks that the variable is of a kind the
  test takes: categorical groups for `anosim`, `mrpp` and `permdisp`,
  numeric values for `mantel` and `mantel_partial` (passed as their
  `y`), and either for `permanova`.
  [`list_dist_tests()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
  and
  [`match_dist_test()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
  list and look up the tests, with forgiving name matching (`"adonis2"`
  finds `permanova`, `"betadisper"` finds `permdisp`).

- [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) and
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
  take `pairwise = TRUE` to also compare each pair of groups, as is
  usual after an overall test across several groups, and `p_adjust` to
  adjust the pairs’ p-values for multiple testing: any of
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html),
  Holm’s method by default.
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md) and
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) rerun the
  test on each pair’s samples, as q2-diversity’s
  `beta_group_significance(pairwise=True)` and pairwiseAdonis’s
  `pairwise.adonis2()` do, with the pair’s statistics, z-score, sample
  size, and raw and adjusted p-values in a `pairwise` data frame. Given
  the same permutations, the pairs’ statistics and p-values are
  identical to vegan’s tests on each pair. Each pair’s random
  permutations come from `seed` and the pair, so results are identical
  for any number of `cpus`; a supplied `permutations` matrix is cut down
  to each pair’s samples. A pair that can’t be tested, such as two
  groups of one sample, gives `NA`s with a warning.
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)’s
  pairwise t tests gain `p_adjusted` and `p_adjusted_perm` (each of its
  p-value columns adjusted across the pairs, which `vegan::permutest()`
  doesn’t do), and `z`, `n` and `n_perm` columns, so its pairwise table
  now has more columns than before.

- One rule aligns every per-sample argument (`groups`, `strata`, and the
  Mantel tests’ `y` and `given`) in
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md),
  [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md),
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) and
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md):
  with `data`, a column name or one value per row of `data`; without it,
  one value per sample, matched by name when named, else by position.
  The same checks and messages apply everywhere. As with
  `vegan::adonis2()`,
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  needs `groups` or a `formula` (use `formula = ~ .` to test every
  column of `data`). `permutations` is limited to 1e8.

- One rule for missing metadata, in every function that takes sample
  metadata (`groups`, `data`, `given`, `formula`, `strata`, `y`, …):
  samples with a missing value (`NA`) in a variable the call uses are
  left out of the counts or distances too, with one warning (class
  `mieco_na_dropped`) that names them and the columns. Tests report the
  number of samples used: the new `n_samples` of a `mieco_test` (and its
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)
  column), and the `n_samples` attribute of alpha diversity and
  differential abundance results. Previously some functions stopped,
  some dropped samples silently, and
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  warned in its own words. Longitudinal methods, batch corrections,
  [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md),
  [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md),
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
  [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md),
  [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) and
  [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md)
  keep an error instead (class `mieco_na_error`), as leaving a sample
  out would change what the others mean; see
  [`?mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- New [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) runs
  a distance-based redundancy analysis (db-RDA): the axes of a `dist`
  object that sample metadata explain, given as a formula such as
  `~ treatment + Condition(site)`. It gives the same eigenvalues,
  inertia, site scores, biplot scores and centroids as `vegan::dbrda()`
  (up to each axis’s sign; not `vegan::capscale()`, which differs for
  non-Euclidean distances), without forming an n-by-n matrix: the
  constrained axes come from a small eigenproblem, and unconstrained
  axes (`MDS1`, …) are only computed when the constraints give fewer
  than `n_axes` axes. Its results are identical for any number of
  `cpus`. As in `vegan`, `dbrda(dm ~ treatment, data)` works too, and a
  formula of only `Condition()` terms gives the unconstrained ordination
  after removing their effect.

- [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) takes the
  same `groups`, `data` and `formula` as
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md):
  one variable as `groups` (a vector or a column of `data`), or `data`
  and a `formula`, or `dm ~ terms`, so
  `dist_ord(dm, "dbrda", "treatment", meta)` works. Its results gain
  `r_squared` and `adj_r_squared`, as `vegan::RsquareAdj()`, including
  for partial models.

- New [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md)
  runs a constrained analysis of principal coordinates. It gives the
  same results as `vegan::capscale()` (and
  `phyloseq::ordinate(method = "CAP")`), with any imaginary inertia from
  negative eigenvalues reported in `inertia`. Euclidean distances take
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md)’s fast
  path; otherwise a threaded eigendecomposition makes it about five
  times faster than `vegan::capscale()` on one thread. Also available as
  `dist_ord(dm, "capscale", ...)`.

- New [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) runs a
  redundancy analysis of a count table: the axes of the (normalized)
  table that sample metadata explain (`RDA1`, …), then principal
  components of the rest (`PC1`, …). `norm = 'hellinger'` or `'chord'`
  gives transformation-based RDA (tb-RDA), and `Condition()` terms
  partial RDA. It takes `groups`, `data` and `formula` as
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) does (and
  `counts ~ terms`, as `vegan::rda()`), and with no model it is a PCA.
  It gives the same site scores, species scores (`loadings`),
  eigenvalues, inertia, R-squared, biplot scores and centroids as
  `vegan::rda()` (up to each axis’s sign), sharing
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md)’s solver
  and [`pca()`](https://cmmr.github.io/mieco/reference/pca.md)’s sparse
  table products, so the table is never made dense: with 3,000 samples
  and 2,000 taxa it takes half a second where `vegan::rda()` takes a
  minute. Results are identical for any number of `cpus`. Also available
  as `count_ord(counts, "rda", ...)`. Its permutation test is
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  of Euclidean distances of the normalized table.

- New [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) runs a
  canonical correspondence analysis (ter Braak 1986) of a table of
  abundances: the correspondence analysis axes, in the chi-square
  metric, that sample metadata explain (`CCA1`, …), then correspondence
  analysis axes of the rest (`CA1`, …). It takes `groups`, `data` and
  `formula` as [`rda()`](https://cmmr.github.io/mieco/reference/rda.md)
  does, including `Condition()` for partial CCA and `counts ~ terms`,
  and with no model it is a correspondence analysis. It gives the same
  site scores, species scores (`loadings`), eigenvalues, inertia,
  R-squared, biplot scores and centroids as `vegan::cca()` (up to each
  axis’s sign), and the same permutation-based adjusted R-squared as
  `vegan::RsquareAdj()` for the same permutations (`permutations` and
  `seed`), partial CCA included. It shares
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md)’s solver,
  with the chi-square weights, and multiplies the table’s non-zero
  values only, so a sparse table is never made dense: with 3,000 samples
  and 2,000 taxa it takes half a second where `vegan::cca()` takes a
  minute. Results are identical for any number of `cpus`. Also available
  as `count_ord(counts, "cca", ...)`.

- New [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) runs a
  correspondence analysis of a table of abundances: the unconstrained
  ordination in the chi-square metric, with species scores (`loadings`).
  It gives the same site scores, species scores, eigenvalues and inertia
  as `vegan::ca()` (`vegan::cca()` without constraints),
  `ade4::dudi.coa()` and scikit-bio’s
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) (up to each
  axis’s sign), and is the same as
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) with no
  model, whose sparse solver it shares. Results are identical for any
  number of `cpus`. Also available as `count_ord(counts, "ca")`; `"CA"`
  selects it, and `dist_ord(dm, "ca")` points to
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md).

- New [`dca()`](https://cmmr.github.io/mieco/reference/dca.md) runs a
  detrended correspondence analysis (Hill & Gauch 1980):
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) with the arch
  flattened out of its later axes, and its axes stretched to units of
  species turnover (SD). Its first axis’s gradient length
  (`axis_lengths`, in the header that
  [`print()`](https://rdrr.io/r/base/print.html) gives, on plots, and in
  `as.data.frame(x, part = "axes")`) is the usual guide to choosing
  between linear methods
  ([`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md)) and unimodal
  ones ([`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md)); for showing
  samples, prefer
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md). It gives
  the same scores, species scores, decorana values, eigenvalues and axis
  lengths as `vegan::decorana()`, signs included, as closely as that
  function converges, with `n_segments`, `n_rescales` and `downweight`
  for its `mk`, `iresc` and `iweigh`. Written from descriptions of the
  method and `decorana()`’s outputs, not its code. Axes come from
  Arnoldi iteration on the sparse table, the same for any number of
  `cpus`. Also available as `count_ord(counts, "dca")` (or
  `"decorana"`).

- New [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md)
  fits sample metadata (`data`) and feature tables (`counts`, such as
  taxa abundances) onto any ordination, for biplots: an arrow and
  r-squared for each numeric variable or feature, the centroid of each
  factor level, and permutation p-values. It gives the same arrows,
  r-squared and centroids as `vegan::envfit()`, and the same p-values
  for the same permutation matrix. Each permutation costs a few
  multiply-adds per non-zero value of the table, with no refitting, and
  sparse tables are never made dense, so thousands of taxa with 999
  permutations take well under a second (minutes in `vegan`). It fits
  every axis of the ordination by default (`vegan` fits the first two),
  and its results are identical for any number of `cpus`.

- New
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
  rotates, reflects, and optionally dilates one ordination to fit
  another of the same samples, and reports the Procrustes sum of
  squares, m^2: how similar, say, Bray-Curtis and UniFrac PCoAs (or 16S
  and metagenomic ones) of the same samples are. It gives the same
  rotation, translation, dilation, residuals and m^2 as
  `vegan::procrustes()` (and the same symmetric m^2 as SciPy’s
  `scipy.spatial.procrustes()`), but takes its arguments as
  `procrustes(ord, target)`: `vegan::procrustes(target, ord)`. vegan’s
  `scale` is called `dilate`. Inputs may be `dist` objects, ordinated
  with [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) first
  (`n_axes` axes), and samples are matched by name. The result is the
  rotated ordination, with the rest as attributes. New
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
  runs the Procrustes randomization test (PROTEST), giving the same
  statistic as `vegan::protest()` and the same p-values for the same
  permutation matrix, in parallel C, with `strata`, and identical
  results for any number of `cpus`.

- New [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) runs
  a partial least squares discriminant analysis (PLS-DA): the components
  of a count table that best separate known groups, from PLS regression
  on a dummy matrix of the groups (ported from scikit-learn’s
  `PLSRegression`). It gives the same scores, weights, loadings and Y
  loadings as scikit-learn, and the same scores, explained variance and
  VIP as `mixOmics::plsda()` (up to each component’s sign), and also
  returns each feature’s VIP and each group’s centroid. Each component’s
  weights are computed directly rather than by NIPALS iteration, so they
  don’t depend on a convergence tolerance. It takes `groups` and `data`
  as
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  does, every `norm` (`'clr'` is the usual choice for microbiome
  counts), and sparse tables, which it never makes dense: 1,000 samples
  and 5,000 taxa take under a tenth of a second, where
  `mixOmics::plsda()` takes over a second. Results are identical for any
  number of `cpus`. `count_ord(counts, 'plsda', groups)` runs it too.
  Like every supervised method, it separates any groups it is given, so
  validate the separation (e.g. with
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)).

- New [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md)
  runs an orthogonal PLS discriminant analysis (OPLS-DA) of two groups:
  one predictive component (`p1`) that separates them and orthogonal
  components (`o1`, `o2`, …) for the rest of the table’s variation
  (ported from pyopls). It gives the same orthogonal scores, weights and
  loadings as pyopls, and the same scores, loadings, weights, R2X, R2Y
  and VIP as `ropls::opls()` (up to each component’s sign), and also
  returns each group’s centroid. It takes `groups`, `data`, every `norm`
  and every table type as
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) does, and
  never makes a sparse table dense: 1,000 samples, 5,000 taxa and two
  orthogonal components take about a tenth of a second, where
  `ropls::opls()` takes 8 (including its cross-validation). Results are
  identical for any number of `cpus`.
  `count_ord(counts, 'oplsda', groups)` runs it too. For more than two
  groups, use
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md).

- New [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)
  runs a sparse PLS discriminant analysis (sPLS-DA; Lê Cao et al. 2011):
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) with each
  component built from a chosen number of features (`n_features`,
  mixOmics’ `keepX`), so that it selects the taxa that separate the
  groups as it ordinates. Written from the papers, it gives the same
  scores, weights, selected features, explained variance and iterations
  as `mixOmics::splsda()` (up to each component’s sign), and
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md)‘s results
  when every feature is kept. It takes `groups`, `data`, every `norm`
  and every table type as
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) does, and
  never makes a sparse table dense: 1,000 samples, 5,000 taxa and three
  components of 50 taxa take 0.02 seconds from a sparse table, where
  `mixOmics::splsda()` takes 1.4.
  [`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
  samples to the groups by mixOmics’ maximum, centroid or Mahalanobis
  distance, with the same results as mixOmics’
  [`predict()`](https://rdrr.io/r/stats/predict.html).
  `count_ord(counts, 'splsda', groups)` runs it too.

- New
  [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  chooses
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md)’s
  number of features for each component, and the number of components,
  by repeated stratified cross-validation, as `mixOmics::tune.splsda()`
  does, with the same errors for the same folds (balanced or overall
  error rate; maximum, centroid or Mahalanobis distance) and the same
  rule for the number of components. Folds are drawn reproducibly from
  `seed`, or given as `folds`, and results are identical for any number
  of `cpus`: a grid of 3 sizes, 5 folds and 2 components on 1,000
  samples and 5,000 taxa takes 0.5 seconds, where `tune.splsda()` takes
  6.7.

- New [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)
  runs DIABLO (Singh et al. 2019), the multi-block sparse PLS
  discriminant analysis of `mixOmics::block.splsda()`: several tables
  measured on the same samples (a microbiome, a metabolome, a host
  transcriptome, …) each get sparse components that separate known
  groups and agree with the other tables’ components, selecting a chosen
  number of features per table (`n_features`) and weighing agreement
  against discrimination by a `design` (default 0.1). Written from the
  papers (SGCCA’s block relaxation, Tenenhaus et al. 2014), it gives the
  same components, weights, selected features, explained variance, block
  weights and iterations as `block.splsda()` (up to each component’s
  sign). Each table takes its own `norm`, `pseudocount` and `scale`, and
  any table type, and is never made dense: 1,000 samples and three
  tables of 5,000 taxa (sparse, CLR), 500 metabolites and 2,000 genes,
  with 3 components of 50 features each, take 0.25 seconds, where
  `block.splsda()` takes 2.8.
  [`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
  samples to the groups in each table by the maximum, centroid or
  Mahalanobis distance and combines the tables by a majority or weighted
  vote, as mixOmics’ [`predict()`](https://rdrr.io/r/stats/predict.html)
  does; [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  each table’s samples, the tables’ components against each other
  (`plotDiablo()`), correlation circles, loadings and a circos plot of
  the features linked across tables.

- New
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  chooses
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)‘s
  number of features in each table for each component (every combination
  of the tables’ candidates), and the number of components, by repeated
  stratified cross-validation, with the same errors as
  `mixOmics::tune.block.splsda()` for the same folds, and reports the
  chosen model’s errors under every prediction rule and vote, as
  `mixOmics::perf()` does. The combinations of a fold run in parallel,
  and results are identical for any number of `cpus`: two tables, 3 × 3
  combinations, 5 folds and 2 components on 200 samples take 0.24
  seconds, where `tune.block.splsda()` takes 2.8.

- New [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) runs a
  linear discriminant analysis (Fisher’s discriminant axes, ported from
  scikit-learn’s `LinearDiscriminantAnalysis` with its `"svd"` solver).
  It gives the same scores, coefficients (`scaling`), group means and
  proportion of trace as
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) and its
  [`predict()`](https://rdrr.io/r/stats/predict.html) (up to each axis’s
  sign), with optional `prior` probabilities, and the same scores as
  scikit-learn up to a constant factor (scikit-learn divides the
  within-group covariance by n, not n - g). It takes `groups` and `data`
  as [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) does,
  every `norm` and every table type, and stops with an error when the
  within-group covariance is singular, as it is for microbiome tables
  with more taxa than samples: run it on a few PCoA or PCA axes instead.
  5,000 samples and 200 features take 0.2 seconds, where
  [`MASS::lda()`](https://rdrr.io/pkg/MASS/man/lda.html) takes 0.8.
  Results are identical for any number of `cpus`.
  `count_ord(counts, 'lda', groups)` runs it too.

- Ordinations of many axes are faster on several threads. The block
  Lanczos solver behind
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) and
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md)’s spectral
  start now splits its own steps on the basis (products with small
  matrices, dot products and, for more than four axes, block
  Gram-Schmidt) among `cpus`, each as far as its work is worth it, as
  well as the products with the data. On 4 threads,
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) of 50 axes
  takes 1.4 s instead of 2.5 for 1,000 samples and 15 s instead of 27
  for 5,000, and
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) of 40
  axes for 2,000 samples 3.3 s instead of 5.6. Results stay identical
  for any number of `cpus`; for up to four axes they are unchanged, and
  for more they differ from before only by rounding.

- New [`capda()`](https://cmmr.github.io/mieco/reference/capda.md) runs
  Anderson & Willis’s (2003) discriminant canonical analysis of
  principal coordinates (CAP, as in PRIMER-PERMANOVA+):
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) of the first
  m axes of [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  for any distances, with m chosen by leave-one-out classification
  success (up to `max_pcoa_axes`, 50 by default; on ties, the smallest
  m), and a permutation test of the trace statistic (the sum of the
  squared canonical correlations), with `strata` or a supplied
  permutation matrix. It gives the same m, classification success,
  leave-one-out classes, squared canonical correlations and scores as
  `BiodiversityR::CAPdiscrim()`, whose leave-one-out posteriors
  underflow for samples far from every group, and which stops at a group
  of one sample
  ([`capda()`](https://cmmr.github.io/mieco/reference/capda.md) counts
  such samples as misclassified). The success for every m considered and
  the leave-one-out table are returned. Results are identical for any
  number of `cpus`. `dist_ord(dm, 'capda', groups)` runs it too; `'CAP'`
  still selects
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  which is db-RDA.
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md)’s error for a
  singular within-group covariance now suggests
  [`capda()`](https://cmmr.github.io/mieco/reference/capda.md).

- New [`simper()`](https://cmmr.github.io/mieco/reference/simper.md)
  runs a similarity percentages analysis (SIMPER): it breaks the mean
  Bray-Curtis dissimilarity between each pair of groups down into each
  taxon’s contribution, with its sd, ratio, the groups’ mean abundances
  and the cumulative proportion, following ecopy’s
  [`simper()`](https://cmmr.github.io/mieco/reference/simper.md), and
  gives each taxon a permutation p-value (Clarke 1993), adjusted within
  each pair by `p_adjust` (Benjamini-Hochberg by default). It gives the
  same results as `vegan::simper()` and
  [`summary()`](https://rdrr.io/r/base/summary.html) of it, as one data
  frame. Its p-values count permuted contributions at least as large as
  the observed one, as Clarke (1993) does; vegan counts only larger
  ones, which makes its p-values too small for small groups. As in the
  pairwise tests, each pair’s permutations shuffle only its own samples
  (vegan shuffles all of them). It takes `groups` and `data` as
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  does, `strata`, `norm` (`'none'` by default, as vegan) and sparse
  tables, which it never makes dense, and runs in parallel C: 300
  samples and 3,000 taxa, three pairs with 99 permutations, take under 2
  seconds on one thread, where `vegan::simper()` takes 27 seconds for
  one pair. Results are identical for any number of `cpus`. Its docs
  explain why SIMPER’s ranking mixes up differences in mean and in
  variability (Warton et al. 2012).

- New [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)
  finds the subset of environmental variables whose distances among the
  samples best match the community distances (BIOENV; Clarke & Ainsworth
  1993): for each subset size, the subset with the highest rank
  correlation with `dm`, as one data frame, with the best subset overall
  as attribute `best`. It follows scikit-bio’s
  [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) and
  gives the same subsets and correlations as it and as
  `vegan::bioenv()`, with vegan’s options: `method` (Spearman, Pearson
  or Kendall), `metric` (`'euclidean'`, `'mahalanobis'`, `'manhattan'`
  or `'gower'`), `max_vars` (vegan’s `upto`) and `given` (vegan’s
  `partial`, also with Kendall, which vegan refuses). Variables come
  from `data`, by `formula` or as its numeric columns, and samples are
  matched by name. Every subset is searched in parallel C, with no
  n-by-n matrix: 100 samples and 12 variables (4,095 subsets) take 1.2
  seconds on one thread, where `vegan::bioenv()` takes 5.5. Results are
  identical for any number of `cpus`.

- New [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
  partitions the variation in a community among two to four sets of
  explanatory variables (Borcard et al. 1992): the fractions each set
  explains on its own, those they share, and the residuals, from the
  adjusted R-squared of (partial) RDAs of a count table (with `norm`,
  such as `"hellinger"`), db-RDAs of a `dist`, or, with
  `chisquare = TRUE`, CCAs with permutation-estimated adjusted R-squared
  (Peres-Neto et al. 2006). It gives the same fractions as
  `vegan::varpart()` with two, three and four sets, as one data frame
  named with vegan’s letters (`[a]`, `[b]`, …), with vegan’s union and
  conditional fractions as attributes and a text Venn diagram when
  printed. Each set is a formula over `data`, a data frame, a matrix, or
  a vector, matched to the samples by name. For RDA and db-RDA, one pass
  over the data gives every union’s R-squared, with no n-by-n matrix and
  sparse tables kept sparse: with 3,000 samples, 2,000 taxa (5%
  non-zero) and three sets, it takes 0.13 seconds on 4 threads
  (Hellinger table or Bray-Curtis distances), where `vegan::varpart()`
  takes 3.5. Results are identical for any number of `cpus`.

- New
  [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
  gives each of two or more sets of explanatory variables (up to 20) its
  individual importance in an RDA, db-RDA or CCA: its unique fraction
  plus an equal share of every fraction it shares with other sets, so
  that the importances add up to the adjusted R-squared (or R-squared,
  `adjusted = FALSE`) of all the sets (hierarchical partitioning: Chevan
  & Sutherland 1991; Lai et al. 2022), as `rdacca.hp::rdacca.hp()`
  computes it, with all 2^k - 1 commonalities as an attribute. One
  formula, data frame or matrix alone is split into one set per term or
  column. `test_permutations` adds `rdacca.hp::permu.hp()`’s permutation
  test of each importance. Its sets, arguments and result match
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)’s;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws bars of
  the importances, or for two to four sets a Venn diagram of the
  commonalities. Every union’s R-squared comes from one pass over the
  data, and the test makes one pass for many permutations: with 1,000
  samples, 2,000 taxa and three sets, 999 permutations take 1.2 seconds
  on 4 threads. Results equal rdacca.hp’s to its four decimals, and
  every union’s R-squared equals vegan’s
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) and
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) to
  rounding. Results are identical for any number of `cpus`.

- [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
  records its sets in the result’s history (`sets`, as column names or
  formulas), whether given in `...` or `sets`, so that the history can
  run the call again; `sets` was listed as omitted.
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  no longer says that
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md)
  without `chisquare` used permutations.

- New
  [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
  picks explanatory variables one at a time by adjusted R-squared, with
  a permutation test of each added variable and Blanchet et al.’s (2008)
  double stopping rule, for RDA of a count table (with `norm`) or db-RDA
  of a `dist`. It selects the same variables in the same order as
  `vegan::ordiR2step()`, with the same adjusted R-squared and F, and the
  same p-values given the same permutations. Candidates are the terms of
  a formula over `data` (factors enter whole, interactions after their
  main effects, `Condition()` terms are covariables). By default it
  first tests the global model and selects nothing if that is not
  significant; `max_vars` caps the number of variables, and `strata`
  restricts permutations. Every candidate’s adjusted R-squared comes
  from one pass over the data, and only the chosen candidate of each
  step is tested: with 1,000 samples, 500 taxa, 11 candidates and 199
  permutations, it takes 0.17 seconds on 4 threads for the Hellinger
  table and 0.08 for Bray-Curtis distances, where `vegan::ordiR2step()`
  takes 58 and 85. Results are identical for any number of `cpus`.

- New [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) gives the
  variance inflation factors of the constraints of an
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) or
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md)
  result, for screening collinear explanatory variables before reporting
  the ordination: one value per model column, conditions included and
  first, weighted by the sample totals for CCA, `NA` for aliased
  columns, the same values as `vegan::vif.cca()` (to 1e-10 on 18
  models). [`print()`](https://rdrr.io/r/base/print.html) names the
  values above 10. The four ordinations now compute them when fitted
  (one QR of the model matrix) and keep them as their `vif` attribute.

- New
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md),
  vegan’s `ordisurf()`: fits each variable as a smooth surface over two
  axes of an ordination, by calling
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) as vegan does
  (a thin plate regression spline `s(x1, x2, k = 10)` by REML with
  `select = TRUE`; a tensor product with `isotropic = FALSE`; other
  bases, families, weights, and the planes and quadratic surfaces of
  `n_knots` 0 to 2), and predicts it on a 31 x 31 grid within the
  samples’ hull. One row per variable gives the surface’s edf, test,
  adjusted R-squared, deviance explained and scale; the grid, the fitted
  values and the `gam` objects are attributes. The same grid, fitted
  values and statistics as `vegan::ordisurf()` given the same
  coordinates (bit for bit in 22 configurations). The new
  [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws the labelled contours alone or, with `add = TRUE`, over
  `plot(ord)`. mgcv, one of R’s recommended packages, is in Suggests:
  without it,
  [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
  stops with an error of the new class `mieco_dependency_error`. R’s
  random number generator is left exactly as it was (mgcv’s knot
  subsample above 2000 positions creates `.Random.seed`, and depends on
  `sample.kind`).

- New
  [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md)
  (PRC; van den Brink & ter Braak 1999) summarizes how treated
  communities diverge from a control over time: a partial RDA,
  `rda(counts ~ treatment:time + Condition(time))`, whose canonical
  coefficients give one curve per treatment (the control’s is 0) and
  whose species weights say how closely each taxon follows them. Its
  coefficients, weights and eigenvalues are those of `vegan::prc()` and
  [`summary()`](https://rdrr.io/r/base/summary.html) in each of vegan’s
  scalings (`scaling`, `"symmetric"` by default, as vegan’s
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)), up to each
  axis’s sign: here each curve’s largest coefficient is positive. It
  tests the first axis and all axes by permutation, with the same F and
  p-values as `anova(prc, first = TRUE)` and `anova(prc)` given the same
  permutations; `plots` permutes whole experimental units (each one’s
  series of samples kept together), and `strata` permutes within blocks.
  Both statistics of every permutation come from one product of the
  sparse table with the permuted design, in threaded C, the same for any
  `cpus`: for 480 samples and 2,000 taxa, both tests with 999 whole-plot
  permutations take 3 seconds on 4 threads, where `vegan::prc()` and its
  two [`anova()`](https://rdrr.io/r/stats/anova.html) calls take 12
  minutes. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws the PRC diagram, with the taxa’s weights on a scale at its
  right.

- New [`alr()`](https://cmmr.github.io/mieco/reference/alr.md) and
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md), the additive
  and isometric log-ratio transforms, complete the clr and rclr that
  `norm` already offers.
  [`alr()`](https://cmmr.github.io/mieco/reference/alr.md) divides by a
  `denominator` feature that you choose (there is no default: scikit-bio
  uses the first feature and compositions the last).
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) takes the
  Helmert basis that scikit-bio uses by default, a sequential binary
  partition (converted as scikit-bio’s `sbp_basis()`), or any
  orthonormal basis, matched to the features by name. Both give the same
  coordinates as scikit-bio’s
  [`alr()`](https://cmmr.github.io/mieco/reference/alr.md) and
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md)
  ([`alr()`](https://cmmr.github.io/mieco/reference/alr.md) to the last
  bit, [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) to
  1e-15), take every table type with zeros handled by the shared
  `pseudocount` rule, and return a dense matrix in the input’s
  orientation with `method`, `denominator` or `basis`, and `pseudocount`
  attributes, ready for
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md) or
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md). The
  default basis is applied by a running sum, without a dense product:
  2,000 samples by 5,000 taxa take 0.2 seconds, where
  `normalize(x, 'clr') %*% t(basis)` takes 30 with R’s reference BLAS.
  Euclidean distances on
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) coordinates
  are
  [`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md)
  distances, for any basis. Results are identical for any number of
  `cpus`.

- New
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  replaces the zeros of a count table with small positive values, so
  that log ratios (`norm = 'clr'`,
  [`aitchison()`](https://cmmr.github.io/mieco/reference/aitchison.md),
  [`alr()`](https://cmmr.github.io/mieco/reference/alr.md),
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md)) can be taken
  without a pseudocount: its result has no zeros, so they use none and
  give no warning. It runs any zero replacement method by name, as
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  does for ordinations, and
  [`list_zero_replacements()`](https://cmmr.github.io/mieco/reference/zero_replacements.md)
  and
  [`match_zero_replacement()`](https://cmmr.github.io/mieco/reference/zero_replacements.md)
  list and look up the methods. The first is
  [`replace_zeros_mult()`](https://cmmr.github.io/mieco/reference/replace_zeros_mult.md),
  multiplicative replacement (Martín-Fernández et al. 2003): every zero
  becomes `delta` (one value, or one per sample; scikit-bio’s `1 / D^2`
  by default) and each sample’s non-zero proportions shrink by the same
  factor, keeping their ratios. Its results are bit-identical to
  scikit-bio’s `multi_replace()`. Every method returns a dense matrix of
  proportions in the input’s orientation, with `method`, its parameters
  and `n_replaced` attributes, and takes every table type: a sparse
  2,000 by 5,000 table takes 0.2 seconds.

- New zero replacements for count tables, the methods of zCompositions’
  `cmultRepl()` (Martín-Fernández et al. 2015), also run by
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md):
  [`replace_zeros_gbm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  (geometric Bayesian-multiplicative, `cmultRepl()`’s default and the
  usual choice),
  [`replace_zeros_sq()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  (square-root Bayesian-multiplicative),
  [`replace_zeros_bl()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  (Bayes-Laplace Bayesian-multiplicative) and
  [`replace_zeros_czm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md)
  (count zero multiplicative). Each zero becomes a proportion that
  depends on the sample’s depth and, for the Bayesian methods, on the
  feature’s abundance in the other samples; with `adjust = TRUE` (the
  default), no zero is imputed above the smallest proportion observed
  for its feature. Results equal `cmultRepl(output = "prop")` of
  zCompositions 1.6.2 to within about 1e-15, and are identical for dense
  and sparse input. Unlike `cmultRepl()`, no sample or feature is ever
  dropped: a feature zero in every sample (or, for GBM, non-zero in only
  one) is an error that names it. `da_sensitivity(zeros = TRUE)` now
  tries all five zero replacements.

- New
  [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
  and [`balance()`](https://cmmr.github.io/mieco/reference/balance.md)
  give one log ratio per sample between a `numerator` and a
  `denominator` group of features (names, indices or logical vectors),
  as a named vector that drops straight into metadata or a test.
  [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
  is the log of the ratio of summed abundances, as Qurro plots it
  (identical to Qurro’s `qarcoal()`); it needs no pseudocount by
  default, and gives `NA`, with one warning, where a sum is

  0.  [`balance()`](https://cmmr.github.io/mieco/reference/balance.md)
      is the isometric log-ratio balance, the scaled log ratio of
      geometric means: bit-identical to the matching coordinate of
      [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) with a
      sequential binary partition, and equal to scikit-bio’s to 6e-16,
      without building the full basis; zeros follow the shared
      `pseudocount` rule over the whole table, and the output of
      [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
      needs none. Both take every table type and keep sparse tables
      sparse: 2,000 samples by 5,000 taxa take under 0.1 seconds.

- Qurro-style rank plots and log ratios (Fedarko et al. 2020; Morton et
  al. 2019’s reference frames):

  - `plot(fit, type = "rank")` draws every feature as a bar of its
    effect, sorted, for the results of
    [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
    [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
    [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    and [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
    and `plot(ord, type = "rank")` the loadings on one axis of
    [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
    [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
    [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) and other
    ordinations with loadings. `numerator` and `denominator` highlight a
    log ratio’s features. `plot(ord, type = "n")` and other `type`s
    still reach
    [`plot.default()`](https://rdrr.io/r/graphics/plot.default.html).
  - New `log_ratio_features(x, n)` picks the `n` top- and bottom-ranked
    features of such a result (Qurro’s “autoselection”), as `numerator`
    and `denominator` for
    [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
    or [`balance()`](https://cmmr.github.io/mieco/reference/balance.md).
    It selects the same features as Qurro 0.9.0’s own code in every
    reference case, ties included, and their
    [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
    matches Qurro’s `qarcoal()` to within one rounding of
    [`log()`](https://rdrr.io/r/base/Log.html).
  - [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md)
    and [`balance()`](https://cmmr.github.io/mieco/reference/balance.md)
    results have class `mieco_log_ratio`, with a short
    [`print()`](https://rdrr.io/r/base/print.html) and a
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
    samples’ values by group (box plot with the samples over it, spread
    without the random number generator), against a numeric variable, or
    all together, leaving out and counting undefined values. They stay
    numeric vectors everywhere else; subsetting,
    [`sort()`](https://rdrr.io/r/base/sort.html) and arithmetic return
    plain named vectors.

- New [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) and
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) measure
  proportionality between every pair of features, the compositionally
  valid alternative to correlating relative abundances (Lovell et
  al. 2015). [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md) is
  the variance of the log ratio, equal to scikit-bio’s `pairwise_vlr()`
  to 4e-15 but computed from differences rather than a covariance
  matrix, so nearly proportional pairs keep their precision.
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) is Erb &
  Notredame’s proportionality correlation (propr’s `"rho"`) and
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md) the
  symmetric phi of Quinn et al. (propr’s `"phs"`), against the clr by
  default or a `denominator` (one feature, an alr, or a set). Each
  returns a `dist` over the features, ready for
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) or
  [`hclust()`](https://rdrr.io/r/stats/hclust.html)
  ([`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md), a
  similarity, for thresholding). They take every table type and keep it
  sparse, run in parallel, and give identical results for any `cpus`:
  all 4.5 million pairs of 3,000 taxa in 500 samples take about a second
  on 4 cores.

- New [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md)
  estimates the correlations between taxa’s log absolute abundances from
  relative abundances with SparCC (Friedman & Alm 2012), the
  co-occurrence networks most often reported for microbiome data:
  Dirichlet draws of each sample’s fractions (so zeros need no
  pseudocount), basis variances under SparCC’s sparsity assumption, and
  the iterative exclusion of strongly correlated pairs, with each pair’s
  median over the draws. With the same settings it agrees with FastSpar
  and SpiecEasi to within the noise of the random draws (about 0.002 for
  counts in the thousands). `permutations` adds FastSpar’s p-values
  (resampled null datasets; never 0), parallel to the triangle. Like
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md), it
  returns a `dist` over the features, which
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws on a
  diverging scale and `clust` clusters as `1 - r`. Draws run in
  parallel, with results identical for any `cpus`: 500 taxa in 200
  samples, 100 draws, take about 1.5 seconds on 4 cores. Its docs
  explain how it differs from
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md).

- New
  [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  lists the pairs of features whose correlation, from
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md) or
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md) (or a
  correlation matrix), is at least a cutoff in absolute value, strongest
  first, as a data frame of `from`, `to` and `association`. With
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md)’s
  p-values it adds `p_value` and `p_adjusted` (adjusted over all pairs
  by `p_adjust`, Benjamini-Hochberg by default), and `alpha` keeps only
  the significant pairs.

- New
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  turns associations between features
  ([`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md), or a
  correlation matrix) into a network and analyses it as NetCoMi’s
  `netConstruct()` and `netAnalyze()` do: edges at a cutoff (and
  optionally significant), signed or unsigned edge lengths, degree,
  betweenness, closeness and eigenvector centralities of the largest
  connected component, hubs, fast greedy modularity clusters, and global
  properties (density, components, average path length, Barrat’s
  clustering coefficient, modularity, …). Written from the papers and
  NetCoMi’s documentation, it agrees with NetCoMi 1.2.0 to about 1e-13
  on 160 test networks. Shortest paths run in parallel in C, with
  results identical for any `cpus`: 3,000 features with 168,000 edges
  take about 4 seconds on 4 cores.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it on a
  circular layout.

- New
  [`assoc_network_compare()`](https://cmmr.github.io/mieco/reference/assoc_network_compare.md)
  compares two groups’ networks as NetCoMi’s `netCompare()` does:
  differences in centralities and global properties, Jaccard indices of
  the most central features and of the hubs (with NetCoMi’s
  probabilities), and the adjusted Rand index of the clusterings with a
  permutation test. Given the count table and the groups, it tests every
  difference by permuting the samples’ groups and re-estimating both
  networks.

- New
  [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  tests every pair’s correlation for a difference between two groups
  with Fisher’s z, as NetCoMi’s `diffnet(diffMethod = "fisherTest")`.

- [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  now gives each feature its Zi-Pi role (Guimerà & Amaral 2005; Olesen
  et al. 2007): new `nodes` columns `within_module` (Zi),
  `participation` (Pi) and `role` (peripheral, connector, module hub or
  network hub, with cutoffs `role_cutoffs = c(2.5, 0.62)`), and
  `plot(net, type = "roles")` draws the Zi-Pi plot. Its `global` gains
  `natural_connectivity`, as NetCoMi computes it. Zi and Pi agree with
  bctpy, and natural connectivity with NetCoMi, to about 1e-15.

- New
  [`assoc_network_vulnerability()`](https://cmmr.github.io/mieco/reference/assoc_network_vulnerability.md)
  measures each feature’s vulnerability, the drop in the network’s
  global efficiency when it is removed (Yuan et al. 2021), and new
  [`assoc_network_robustness()`](https://cmmr.github.io/mieco/reference/assoc_network_robustness.md)
  removes features at random (or the most connected, or the keystone
  features, first) and follows the share that survive
  (abundance-weighted, as Yuan et al.’s scripts and ggClusterNet), the
  largest component and the natural connectivity, with a robustness
  index. They agree with igraph, NetworkX and ggClusterNet (and Yuan et
  al.’s script) to about 1e-15 on the same removals; removal orders are
  seeded, and results are identical for any `cpus`.

- New
  [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
  computes Herren & McMahon’s (2017) positive and negative cohesion of
  each sample, and each feature’s connectedness, from null-corrected
  correlations (taxa or row shuffle) or any association result. It
  matches the authors’ script exactly given associations, and its null
  models in distribution; 500 features over 100 samples take about 10
  seconds on 4 threads, where the script’s README gives 30 to 60
  minutes.

- New
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  correlates every feature of one table (taxa) with every variable of
  another measured on the same samples (environmental factors,
  metabolites, clinical variables): Spearman, Pearson or Kendall’s
  tau-b, optionally partial (`given`), with p-values as SciPy’s
  `spearmanr()`, `pearsonr()` and `kendalltau()` compute them (or by
  permutation), adjusted over all pairs (Benjamini-Hochberg by default).
  Missing values in `y` are left out pair by pair, as `Hmisc::rcorr()`
  does. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  the familiar heatmap, clustered, with stars on the significant cells,
  and [`as.matrix()`](https://rdrr.io/r/base/matrix.html) gives any
  column as a taxa x variables matrix. It agrees with SciPy,
  [`cor.test()`](https://rdrr.io/r/stats/cor.test.html), Hmisc, psych,
  ppcor and microeco to about 1e-14. Sparse tables stay sparse, and the
  correlations run in parallel in C, identical for any `cpus`.

- New [`halla()`](https://cmmr.github.io/mieco/reference/halla.md):
  hierarchical all-against-all association testing (HAllA, Ghazi et
  al. 2022), ported from HAllA 0.8.40 (MIT). Every pair of features of
  two tables is correlated as by
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  (Spearman or Pearson, adjusted over all pairs), each table’s features
  are clustered on 1 - \|r\| (a C port of SciPy’s `linkage()`, so that
  tied distances merge as in SciPy), and the two trees are descended
  together to the blocks in which at least 1 - `fnr` of the pairs are
  significant, splitting the side whose split is purer (Gini impurity).
  A data frame of kind `halla`, a row per block (its features, size,
  best or mean adjusted p-value, share of significant pairs and mean
  correlation), with parts `members` and `associations`, and the two
  trees as `hclust` objects;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  hallagram
  ([`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).
  On HAllA’s synthetic data, zero-inflated taxa and clinical variables
  with `NA`s, across `fnr`, `rank_by`, `gini_tolerance`, the four
  linkages, `alpha`, `max_freq` and Pearson, the correlations and
  p-values match HAllA to 1e-13 and the significant pairs, trees and
  blocks (members and ranks) exactly. The block search counts a block’s
  significant pairs in constant time from prefix sums in tree order; the
  correlations and clusterings run in parallel in C, the same for any
  `cpus`.

- New
  [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  and
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  estimate sparse networks of conditional dependence between taxa with
  SPIEC-EASI (Kurtz et al. 2015): the clr of the counts plus a
  pseudocount, then Meinshausen- Buhlmann neighbourhood selection or the
  graphical lasso along a path of penalties, with the penalty chosen by
  StARS stability selection. The solvers are ported from scikit-learn
  1.9.1 (with the diagonal penalized, as in huge); the pipeline and
  StARS are written from the papers. Given the same subsamples, they
  agree with SpiecEasi 1.1.2’s lambda path, StARS instability and
  selected network, and its weights to the solvers’ tolerances (about
  1e-6). The result is a `dist` over the features of partial
  correlations (glasso) or averaged regression coefficients (MB, as
  SpiecEasi’s `symBeta()`), 0 for no edge, with each pair’s edge
  frequency over the subsamples (`stability`) and the StARS path as
  attributes. StARS fits the subsamples one lambda at a time and stops
  at the first lambda whose instability is above the cap, which no
  smaller lambda can follow: the same selection as along the whole path,
  without fitting its badly conditioned end. On one core, that makes
  them 170 to 4,000 times faster than SpiecEasi’s StARS on tables of 20
  to 150 taxa (and 45 to 190 times faster than its approximate bounded
  StARS). The subsamples run in parallel, each with its own PCG stream,
  with results identical for any `cpus`. `plot(x, type = "stability")`
  draws the StARS path. Both join
  [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md),
  as sparse similarities:
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  and
  [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  take their non-zero entries as the edges.

- New
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md),
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  and
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  estimate correlations between taxa with SECOM (Lin, Eggesbø & Peddada
  2022): each sample’s sequencing bias (its sampling fraction) is
  estimated and removed from the log counts first, so that it no longer
  makes every pair of taxa look correlated, and the corrected values are
  winsorised. Pearson and Spearman correlations come with t-test
  p-values and a cross-validated hard threshold, which
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  and
  [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)
  use by default (the paper’s “Pearson1”; “Pearson2” is
  `alpha = 0.005, p_adjust = "none"`); distance correlations, which
  detect any kind of dependence, come with permutation p-values. Zeros
  are missing values, and each pair is correlated over the samples where
  both taxa are present. The biases can be estimated from a finer table
  (`bias_counts`, e.g. ASVs for correlations between genera). A C/R port
  of ANCOMBC 2.4.0’s `secom_linear()` and `secom_dist()` (Artistic-2.0),
  with clean-room replacements for the GPL helpers it calls (Hmisc’s
  `rcorr()`, DescTools’s `Winsorize()`, energy’s `dcor()` and
  `dcor.test()`): the biases, bias-corrected abundances, correlations,
  p-values, co-occurrence counts, cross-validation errors on ANCOMBC’s
  own splits, thresholds and edges agree with ANCOMBC to 8e-16, and the
  distance correlations’ permutation p-values in distribution. The pairs
  run in parallel in C, with the splits and permutations from PCG
  streams, identical for any `cpus`; sparse tables stay sparse. On 199
  samples of 519 taxa,
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  takes 2.1 s on one core (0.7 s on four) and
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  4.9 s (1.6 s);
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  with 1,000 permutations takes 28 s on one core (7.5 s on four) for 188
  samples of 105 taxa, using Huo & Székely’s (2016) O(n log n) distance
  covariance for pairs with 60 or more samples in common (14 times
  faster than the direct O(n^2) sums at 1,000 samples, with O(n)
  memory). On 94 samples of 60 taxa, ANCOMBC takes 1.4 s, 151 s and (30
  taxa) 3.6 s; mieco 0.02 s, 0.04 s and 1.3 s. Unlike ANCOMBC, the taxa
  keep their input order, and the false-positive filter
  (`max_bias_corr`) flags the right pairs when their names aren’t
  sorted. All three join
  [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md).

- New
  [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
  and
  [`assoc_pearson()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
  correlate every pair of features of one table, with a p-value for
  each: the plain co-occurrence network that most environmental and
  host-associated studies build with `Hmisc::rcorr()`.
  `assoc_network(assoc_spearman(counts), threshold = 0.6, alpha = 0.01)`
  is the whole recipe (\|rho\| \>= 0.6 and a Benjamini-Hochberg adjusted
  p-value \<= 0.01). Spearman correlates relative abundances by default
  (`norm = "percent"`), Pearson clr values (`norm = "clr"`). P-values
  are Student’s t, as SciPy’s `spearmanr()` and `pearsonr()`,
  `Hmisc::rcorr()`, `psych::corr.test()` and `WGCNA::corAndPvalue()`
  give them (all agree to 1e-10), or from `permutations`, within
  `strata`. They are
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)’s
  kernel on the table’s own pairs, stored as a packed triangle, so the
  results equal `cross_assoc(x, x)`’s lower triangle exactly, and are
  identical for any `cpus`; sparse tables stay sparse. On 200 samples of
  2,000 taxa,
  [`assoc_spearman()`](https://cmmr.github.io/mieco/reference/assoc_spearman.md)
  takes 1.1 s on one core; `Hmisc::rcorr()` 26 s. Both join
  [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
  (aliases `"spearman"`, `"rcorr"`, `"Hmisc"` and `"pearson"`), and
  [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  accepts them (Fisher’s z, an approximation for Spearman).

- [`assoc_network_diff()`](https://cmmr.github.io/mieco/reference/assoc_network_diff.md)
  accepts results with a sample count per pair (an `n_pairs` attribute,
  as
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  gives) of 3 or less: those pairs get no z statistic (`NA`), instead of
  an error.

- [`assoc_pairs()`](https://cmmr.github.io/mieco/reference/assoc_pairs.md)’s
  `threshold` now defaults to `NULL`: as for
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md),
  the result’s own cutoff when its method has one (the non-zero entries
  of a SPIEC-EASI network), otherwise 0.3 as before. For a SPIEC-EASI
  network, the pairs also have each edge’s `stability`.

- New
  [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md)
  runs any association measure
  ([`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md),
  [`rho_p()`](https://cmmr.github.io/mieco/reference/rho_p.md),
  [`phi_s()`](https://cmmr.github.io/mieco/reference/phi_s.md),
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
  [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md),
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md),
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md),
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md))
  by name, with
  [`list_feature_assocs()`](https://cmmr.github.io/mieco/reference/feature_assocs.md)
  and
  [`match_feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assocs.md).

- New [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md) and
  [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) turn
  relative abundances into absolute abundances when each sample’s total
  microbial `load` was measured (flow cytometry, qPCR, a spike-in).
  [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md)
  multiplies each sample’s relative abundances by its load (Jian et
  al. 2020);
  [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md) is
  Vandeputte et al.’s (2017) quantitative microbiome profiling, which
  first rarefies every sample to the same number of reads per unit of
  load. It follows the authors’ `QMP.R` (BSD-3, Raes Lab), with the same
  sampling depths and targets, but uses mieco’s own rarefaction and
  `seed`. `load` is matched to the samples by name, or given as a column
  of `data`. Both keep the table’s class and orientation, and sparse
  tables stay sparse: 2,000 samples by 5,000 taxa take under 0.1
  seconds.

- New
  [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md)
  clusters samples into community types as Arumugam et al. (2011) did:
  partitioning around medoids (PAM) on Jensen-Shannon distances (or any
  `dist`), with the number of types chosen by the Calinski-Harabasz
  index and each sample’s fit given by its silhouette. PAM, the
  silhouettes and the index are threaded C written from the published
  algorithms; medoids, assignments, objectives and silhouettes match
  [`cluster::pam()`](https://rdrr.io/pkg/cluster/man/pam.html) and
  [`cluster::silhouette()`](https://rdrr.io/pkg/cluster/man/silhouette.html),
  and the index matches `clusterSim::index.G1()` as Arumugam et al.’s
  script calls it (`ch = "medoids"`), or is the distances’ pseudo-F
  (`ch = "centroids"`). The result, a data frame of class `mieco_types`
  (see
  [`?mieco_types`](https://cmmr.github.io/mieco/reference/mieco_types.md)),
  holds each sample’s type, as a factor to use as `groups` in any test,
  and as attributes each type’s medoid, size and mean composition (with
  its most abundant feature) and the index for every number of types
  tried. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  the types’ mean compositions or the index;
  [`print()`](https://rdrr.io/r/base/print.html) shows the types, the
  selection and the first samples.

- New [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md)
  assigns vaginal microbiome samples to community state types with
  VALENCIA (France et al. 2020): each sample goes to the most similar of
  13 reference centroids (sub-CSTs I-A to V), by Yue and Clayton’s
  similarity, and its sub-CSTs are grouped into CSTs. It is a threaded C
  port of VALENCIA’s `Valencia.py` (MIT) that keeps sparse tables
  sparse; its similarities match `Valencia.py`‘s to 3e-15, with the same
  assignments. VALENCIA’s centroids ship as the dataset
  `valencia_centroids`, and revised ones can be given as `centroids`;
  `totals` gives each sample’s read count, as VALENCIA’s `read_count`
  column does. The result is an `mieco_types` data frame with each
  sample’s sub-CST, CST, score and share of matched reads, and every
  similarity as an attribute. It warns when the centroids’ key taxa are
  missing from the table (VALENCIA matches taxa by exact name).
  `plot(x, "scores")` compares the samples’ scores with VALENCIA’s
  reference ones, as VALENCIA’s own plot does.

- New [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md) clusters
  samples into community types with Dirichlet- multinomial mixtures
  (Holmes, Harris & Quince 2012): each type is a Dirichlet distribution
  of compositions, fitted to raw counts by EM for each number of types
  (`n_types`, default 1 to 7), with the number chosen by the Laplace
  approximation to the model evidence, or by AIC or BIC (`criterion`).
  It is threaded C written from the paper: each EM iteration costs time
  in proportion to the table’s non-zero counts, and each type’s Hessian,
  a diagonal plus a rank-one matrix, gives exact Newton steps and the
  Laplace term without any features x features matrix. From the same
  starting weights, its fits match Bioconductor’s DirichletMultinomial
  `dmn()` (posteriors, weights, the negative log posterior, AIC and
  BIC); the Laplace approximation matches for one type and, for more,
  uses the posterior’s Hessian, where DirichletMultinomial’s is not
  positive definite. Starts are k-means++ clusters drawn from `seed`
  (`n_starts` for more), so results are the same for any `cpus`; `eta`
  and `nu` set the Gamma prior. The result is an `mieco_types` data
  frame with each sample’s type and posterior probability, and as
  attributes each type’s weight, precision and Dirichlet means, every
  posterior, and the criteria for every number of types.

- New [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) runs
  ANCOM (Mandal et al. 2015), the analysis of composition of
  microbiomes: it tests every log ratio between two features for a
  difference between `groups` (`sig_test = 'anova'`, or `'kruskal'`),
  adjusts each feature’s p-values (`p_adjust`, Benjamini-Hochberg by
  default), and declares the features whose W, the number of their
  significant log ratios, passes scikit-bio’s cutoff rule. Its `W` and
  decisions are identical to scikit-bio’s
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) in every
  reference case, including its quirks (each feature’s family includes a
  0 for itself; numpy’s cutoffs); the Kruskal-Wallis statistics are
  bit-identical to SciPy’s and the F statistics more accurate (SciPy’s
  cancel to 3e-12). It returns a per-feature table (`feature`, `W`,
  `reject`). Zeros follow the shared `pseudocount` rule, and the output
  of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  needs none. The tests run in parallel C straight from the (sparse)
  table, identical for any `cpus`: all 4.5 million log ratios of 3,000
  features in 200 samples take about 3 seconds on 4 cores (10 with
  `'kruskal'`).

- New
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  finds differentially abundant features the ALDEx2 way (Fernandes et
  al. 2013, 2014), as scikit-bio’s
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md):
  each sample’s proportions are drawn `n_draws` times from their
  Dirichlet posterior (`pseudocount = 0.5` is the prior), every draw is
  clr-transformed, each feature is compared between the two sides of a
  `contrast` with Welch’s t-test, and the results are averaged. It
  returns a per-feature table with the average `t`, `log2_fc` and
  `p_value`, the conservative interval of scikit-bio (the widest bounds
  over the draws), `p_adjusted` and `reject`.
  `contrast = c(treatment, reference)` names the groups; `NA` as the
  reference pools all other samples, which is also the default (the
  first group against the rest). Given the same draws, the results are
  scikit-bio’s to about 1e-13. An optional scale model (`scale_sd`,
  following ALDEx3’s `clr.sm()`; Nixon et al. 2025) adds uncertainty
  about the groups’ total loads to every draw, so that a change in load
  isn’t mistaken for changes in the features; it is off by default
  (`scale_sd = 0`, scikit-bio’s procedure), and works best with more
  draws (ALDEx3 suggests `scale_sd = 0.5`). The draws come from a new
  Gamma sampler on PCG (Marsaglia & Tsang), with one random stream per
  sample and draw, so results are identical for any `cpus`: 500 samples
  by 5,000 features, 128 draws, take about 5 seconds on 4 cores.

- New [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  and [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  run ANCOM-BC and ANCOM-BC2 (Lin & Peddada 2020, 2024): each feature’s
  log abundance is fitted with a linear model (`formula` over `data`,
  treatment contrasts), and each covariate’s bias from the samples’
  differing sampling fractions is estimated by an EM algorithm and
  removed, giving bias-corrected log fold changes with standard errors,
  p-values (normal for ANCOM-BC, t for ANCOM-BC2), `p_adjusted`
  (`p_adjust` within each covariate) and `reject`.
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) also
  corrects each sample for its sampling fraction and refits, widens the
  variances (`var_quantile`), and by default treats zeros as missing
  values, including ANCOMBC’s handling of failed fits and missing
  reference levels;
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) uses
  the shared `pseudocount` rule. They follow scikit-bio’s
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  (themselves derived from the ANCOMBC package, whose Artistic-2.0
  notice they carry), but for the EM’s maximizations, which mieco
  finishes (see below), and match ANCOMBC to about 1e-5 where its EM
  converges. The result is a per-feature-and-covariate table that also
  carries the fit (coefficients, variances, covariance matrices, degrees
  of freedom), for post-hoc tests to come. The fits run in parallel C,
  identical for any `cpus` and for sparse and dense tables: 500 samples
  by 5,000 features take about 1 second.

- [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) gain
  ANCOMBC’s pseudocount sensitivity analysis, `sensitivity`: `TRUE`
  refits with pseudocounts 0.1, 0.5 and 1 added to every value (or give
  your own), and the table gains `passed_ss` (the decision is the same
  in every fit) and `reject_robust` (the decisions to use), as ANCOMBC’s
  `passed_ss` and `diff_robust`. The post-hoc tests repeat themselves on
  each fit and add the same columns, and the plots draw the robust
  decisions filled and the others hollow. It is on by default for
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md), as
  in ANCOMBC (the main columns are still scikit-bio’s), with a warning
  when the table isn’t whole numbers (the default pseudocounts are on
  the scale of counts), and off by default for
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md), for
  which neither reference offers it. The help page says plainly that
  without it the decisions can include many false discoveries.

- [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  gains `bias_counts`, a second table of the same samples (such as the
  ASVs that `counts`’ genera were summed from) from which the biases and
  sampling fractions are estimated, while `counts` is tested: as
  ANCOMBC’s `tax_level` or `aggregate_data`, and scikit-bio’s
  `aggregator`. Its samples are matched by name; its features need not
  correspond to those of `counts`. Aggregating first and fitting the
  sums, which the help page used to advise, estimates the bias from the
  few sums instead and gives other results. Pseudocounts, including the
  sensitivity analysis’s, are added to both tables; `zeros` is refused
  with it, as it puts `counts` on another scale. The post-hoc tests use
  the fit as before. Agrees with scikit-bio’s `aggregator` to about 1e-9
  and with ANCOMBC 2.16.0’s `aggregate_data` (sensitivity analysis and
  post-hoc tests included) to about 1e-8 where its EM ends at the same
  estimate.

- New post-hoc tests on an
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) or
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) fit,
  for a factor with three or more levels, as scikit-bio’s
  `ANCOMBCResult` methods:
  [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  (does the feature differ between any levels?),
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  (every pair of levels, with mixed directional FDR),
  [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  (every level against the reference, with a bootstrapped mdFDR screen)
  and
  [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  (ordered patterns, increasing or decreasing by default, or your own
  constraint matrices, with a bootstrapped p-value). The deterministic
  statistics and p-values match scikit-bio’s to about 1e-8, and the
  bootstrapped ones match exactly on scikit-bio’s own null draws; mieco
  draws its own on PCG (`seed`), one stream per feature, identical for
  any `cpus`. Comparisons are labelled with level names
  (`'severe - mild'`), and any categorical term of the fit can be
  tested, not only its `groups`. The trend test’s constrained estimates
  come from an exact QP solver written for mieco. New
  [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md)
  finds features absent from a group (Kaul et al. 2017), as scikit-bio’s
  `struc_zero()`, returning a features-by-groups logical matrix.

- New [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  runs any differential-abundance method by name, as
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  runs ordinations:
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  and the new
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  ([`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md),
  [`match_da_test()`](https://cmmr.github.io/mieco/reference/da_tests.md);
  `'Mann-Whitney'`, `'t-test'`, `'lm'` or `'ALDEx2'` work too). Its
  result is the method’s own, unchanged. It sets one convention for what
  to compare: group methods take `groups` (a column of `data`, or one
  value per sample); model methods take `formula`, with `term` naming
  the term of interest, and `groups` alone is `formula = ~ groups`.
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  follow it: `formula` and `data` now default to `NULL`,
  `ancombc(counts, groups = grp)` fits `~ group`, and their `groups`
  need only be a term of `formula`; that it is categorical with three or
  more levels is now checked by the post-hoc tests that need it.
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) and
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  results gain a `method` attribute, as
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md)’s
  has.

- New
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  test every feature of a normalized table with the classical tests that
  benchmarks found to control false discoveries (Wirbel et al. 2024;
  Pelto et al. 2025): Wilcoxon’s rank-sum test, Welch’s (or Student’s,
  `var_equal = TRUE`) t-test, and a linear model of any `formula`, each
  feature’s p-values adjusted with `p_adjust` (default `'BH'`, as the
  other DA methods). They give the results of
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html),
  [`t.test()`](https://rdrr.io/r/stats/t.test.html) and `summary(lm())`
  / [`confint()`](https://rdrr.io/r/stats/confint.html) feature by
  feature, to about 1e-12, from a sparse table without a dense copy, in
  parallel C, identical for any `cpus`.
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  follows R 4.6.0’s
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) on every R
  version: with ties and fewer than 50 values on each side, its p-value
  is exact given the ties (earlier R used the normal approximation
  there). `norm` chooses the values compared (`'clr'` by default;
  `'log'`, `'percent'`, `'rclr'`, whose zeros are left out, …). Their
  results print as tables and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) as volcano
  plots. They are
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  run on every feature’s transformed values, by the same code, which
  reads the table feature by feature. So
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  also takes a random intercept, `~ group + day + (1 | subject)` (as
  lmerTest, with a `dof` column of Satterthwaite’s degrees of freedom),
  random slopes (`(day | subject)`, with Kenward-Roger’s), natural
  splines, and `by`: the default `'onedf'` gives a row per coefficient,
  while `'margin'`, `'terms'`, `'joint'` and `'overall'` give one F-test
  per feature and term (“does diet matter for this feature?”), adjusted
  over the features for each term.
  [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
  shows those F statistics as the effect, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws their
  volcano and MA plots.

- Paired and stratified two-sample tests.
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  take `subjects`, for before/after and other matched designs: each
  subject’s two samples are paired, and the tests are Wilcoxon’s signed
  rank test and the paired t-test of the differences, as
  `wilcox.test(paired = TRUE)` and `t.test(paired = TRUE)` of R 4.6.2
  (exact p-values under 50 pairs, also given ties and zeros, from
  mieco’s own distributions), with the Hodges-Lehmann pseudo-median and
  its interval
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)).
  Wilcoxon’s tests are defined by mieco, not by the version of R that is
  running (the same in every version, and in the core that Python and
  the command line use): R 4.6’s exact p-values given ties, and for
  paired tests two rules that
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) of R 4.6
  and earlier doesn’t have:

  - **Differences that only rounding separates tie.** 0.3 - 0.1 and
    0.9 - 0.7 are both 0.2, but not as doubles, so that rounding decided
    the ranks of paired differences of shares, and `V` and its p-value
    were not those of the counts behind them. Two differences now tie,
    and one is 0, within 8 units of rounding (1.8e-15) of the largest
    value tested. This changes paired tests of proportions and
    percentages of samples of one depth (rarefied tables), and of other
    values that were divided or rounded. Tests of counts, and of two
    independent groups, are as they were.
  - **Differences of 0 are ranked at every number of pairs** (Pratt
    1959). With 50 pairs or more they were left out before ranking, as R
    4.6 does, but not with fewer, so that a study’s 50th pair changed
    the test. This changes `v` and the p-value of every paired test of
    50 pairs or more in which some pairs do not differ: in
    `da_wilcoxon(subjects = )`, every feature absent from both samples
    of a pair (with `norm = 'none'` or `'percent'`). A feature whose
    differences are all 0 has a p-value of 1 there too (it had none), so
    it counts among the tests that p-values are adjusted for. R 4.7 will
    rank them too.
  - **The p-value is exact with fewer than 50 differences other than
    0**, however many the pairs. With the zeros ranked, the normal
    approximation of 50 pairs and more is of a sum of only as many terms
    as pairs differ, and too small where they are few: 4 of 60 pairs
    differing, all one way, got 0.046 by it, and get the exact 0.125.
    (Such is a feature found in a few of many subjects.) And of two
    independent groups whose values are all the same, the p-value is 1
    at any size: with 50 values or more in a group it was `NaN`.
    Subjects with a sample in only one group are left out, with a
    message; with `pairwise = TRUE`, each pair of groups uses its own
    subjects.
    [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    take `strata` (study, batch, country), comparing the groups within
    strata, by `strata_method`: `'coin'` (the default), coin’s
    `wilcox_test(y ~ g | stratum)` as in the meta-analyses of Wirbel et
    al. (2019), `'within'` (ranks within strata) or `'van_elteren'` (van
    Elteren’s 1960 weights).
    [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    adds a `gfc` column, SIAMCAT’s generalized fold change (the mean
    difference of the groups’ quantiles, at `gfc_probs`, by default
    SIAMCAT’s `seq(0.1, 0.9, 0.05)`), which matches
    `check.associations()`’s `fc` and `auc` to rounding. All of them run
    in parallel C, identical for any `cpus`.

- New
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  reruns any
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  method over the settings that have no right value, one at a time or
  `crossed`, and reports each feature’s decision in every run: one tidy
  table, a per-feature `summary` (`passed` when every run agrees,
  ANCOMBC’s `passed_ss` generalised, and `robust`), and two plots, tiles
  of the decisions and traces of the effects against a setting (for
  `scale_sd`, the display of ALDEx2’s `plotGamma()`). The settings are
  the method’s own arguments, given in `...` with several values (or
  `TRUE` for the default values): `pseudocount = c(0.1, 1)`,
  `zeros = TRUE`, `norm = c('tmm', 'css')`, `scale_sd`, `zero_handling`,
  `transform`, `scale_model`, `fit_type`. With none given, it varies the
  method’s default settings, so it runs on defaults for every method but
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)
  and
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md):
  the pseudocount for ANCOM-BC, the pseudocount and the zero
  replacements for the log-ratio tests, the scale uncertainty for
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  and
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  the size factors for DESeq2, edgeR, limma-voom and metagenomeSeq
  ([`list_da_tests()`](https://cmmr.github.io/mieco/reference/da_tests.md)’s
  `settings`, `default_settings` and `setting_values`). A run with a
  value it chose that fails on the data (the `gbm` zero replacement with
  a feature found in only one sample, `gmpr` size factors) is skipped
  with a warning and listed in `attr(x, "skipped")`; one with a value
  given is an error. Every run is identical to the direct call with its
  setting, keeps the base run’s `seed`, and is the same for any `cpus`;
  ANCOM-BC’s pseudocount runs are the fits behind its `passed_ss`,
  reused when the base run made them.

- The DA methods that take a table without zeros
  ([`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md))
  take `zeros`, a zero replacement of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
  to use instead of a pseudocount:
  `da_ttest(counts, 'status', meta, zeros = 'gbm')` is the test of
  `replace_zeros(counts, 'gbm')`. Not with `pseudocount`; with ANCOM-BC,
  it turns off the pseudocount sensitivity analysis.

- New [`linda()`](https://cmmr.github.io/mieco/reference/linda.md):
  LinDA (Zhou et al. 2022), linear models of each feature’s centred log2
  ratios with the compositional bias of every coefficient removed
  (estimated as the coefficients’ mode across features). Any `formula`,
  as [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md);
  winsorization of outliers (`outlier_pct`); zeros replaced by a
  pseudocount, by imputation proportional to sequencing depth, or
  adaptively (`zero_handling`, `corr_cut`); numeric covariates
  standardized (`standardize`); repeated measures with a random
  intercept, `~ group + (1 | subject)`, fitted by REML at the exact
  optimum, with Satterthwaite degrees of freedom (as lme4 and lmerTest,
  without them, and about 300 times faster than MicrobiomeStat’s mixed
  models). It matches MicrobiomeStat’s
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) to about
  1e-12 (fold changes, standard errors, the bias, p-values), except that
  its `'adaptive'` choice is applied (MicrobiomeStat 1.4 reports it but
  adds the pseudocount regardless). Parallel C from a sparse table, the
  same for any `cpus`; one of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s and
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
  methods, with a volcano
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- New
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md):
  fastANCOM (Zhou et al. 2022), ANCOM’s tests of every log ratio from
  one linear model per feature, of any `formula` (covariates allowed),
  with each feature’s W and decision (`detect_rate`, and the original
  ANCOM’s empirical cutoff) and a log2 fold change against a reference
  set of the features with the smallest W (`ref_rate`), with its
  standard error and p-value. A factor of more than two levels gets a
  global F-test and every pairwise comparison. It matches fastANCOM
  0.0.4 (W and decisions identical; fold changes, standard errors and
  p-values to about 1e-12), except where fastANCOM is inconsistent (its
  standard errors when `ref_rate` times the number of features isn’t
  whole; its degrees of freedom with covariates). Without covariates,
  its W is
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md)’s with
  `sig_test = "anova"` and no adjustment. Parallel C from a sparse
  table, the same for any `cpus`; one of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s and
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
  methods, with W, volcano, MA, forest and rank plots.

- New
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md):
  ALDEx3’s linear models (McGovern & Silverman 2026; Nixon et al. 2025),
  the regression form of
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md).
  Every Monte Carlo draw of the samples’ Dirichlet posteriors gets a
  scale model (`scale_model = 'clr'` or `'tss'` with uncertainty
  `scale_sd`, or measured or predicted loads, `load` with error
  `load_sd`), and each feature’s log2 abundance is regressed on any
  `formula`, with HC3 (default), HC0 or classical standard errors, or
  with a random intercept, `~ group + (1 | subject)` (REML and
  Satterthwaite, as
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md)).
  Estimates and p-values are averaged over the draws as ALDEx3’s
  `aldex()` and [`summary()`](https://rdrr.io/r/base/summary.html) do,
  and match ALDEx3 1.4.0 to about 1e-12 on the same draws. Its draws are
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)’s
  for the same `seed`, so with `scale_sd = 0` and two groups its
  estimate is
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)’s
  `log2_fc`. Parallel C, the same for any `cpus`; one of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
  methods (also as `"ALDEx3"`) and
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)’s
  (`scale_sd`), with volcano, effect, MA, forest and rank plots.

- New
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md):
  MaAsLin 3 (Nickols et al. 2026), ported from maaslin3 1.4.0. Each
  feature gets two models of any `formula`: its abundance where present
  (log2 proportions by default, zeros left out) and its prevalence (an
  augmented logistic regression, finite under separation). Abundance
  coefficients are tested against their median over the features (the
  median comparison, a compositional correction), a joint p-value
  combines the two models, and maaslin3’s warnings become per-model
  flags (`warn_prevalence` and its misfit checks). Repeated measures
  take a random intercept, `~ group + (1 | subject)`: REML with
  Satterthwaite degrees of freedom for abundance, a Laplace logistic
  mixed model (as lme4’s `glmer()`) for prevalence, both at their exact
  optimum, or the grouping as a fixed effect (`small_random_effects`).
  It matches maaslin3 to about 1e-10 with its median comparison’s draws
  given (the draws come from PCG streams, keyed by `seed`), reports
  every feature, and runs in parallel C from a sparse table, the same
  for any `cpus` (200 samples x 2,000 features in about a second on one
  core). One of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
  methods, with volcano, MA, forest and rank plots of either model.

- New
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md):
  MaAsLin 2 (Mallick et al. 2021), ported from Maaslin2 1.28.0:
  per-feature linear models of any `formula` on filtered, normalized and
  transformed abundances (by default log2 proportions, zeros replaced by
  half each feature’s smallest proportion), with one adjustment over
  every feature and covariate. MaAsLin 2’s filters (`min_abundance`,
  `min_prevalence`, `min_variance`, with its defaults), normalizations
  (`norm = 'percent'`, `'clr'`, `'css'`, `'tmm'`, `'none'`; CSS and TMM
  through
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)’s
  code) and transforms (`'log'`, `'logit'`, `'ast'`, `'none'`) are
  ported, and a random intercept, `~ group + (1 | subject)`, gives REML
  fits with Satterthwaite degrees of freedom, as its `lmerTest::lmer()`.
  It matches Maaslin2 to about 1e-10 (1e-6 with a random intercept,
  where lme4 stops short of the optimum), reports every feature (the
  filtered ones flagged), and fits in parallel C from a sparse table,
  the same for any `cpus`. One of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
  methods (`'MaAsLin 2'`; `'MaAsLin'` alone is now an error naming
  both), with volcano, MA, forest and rank plots.

- New [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md):
  DESeq2 (Love, Huber & Anders 2014), written from its paper,
  documentation and outputs (and PyDESeq2’s): negative binomial GLMs per
  feature with size factors (`norm`: `'rle_poscounts'` by default,
  `'rle'`, `'iterate'`, the other
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  norms, or given), gene-wise Cox-Reid dispersions shrunk towards a
  parametric or mean trend, Wald tests of every covariate or a
  `contrast` (with `lfc_threshold` and four `alternative`s) or a
  likelihood ratio test against `reduced`, Cook’s distance outliers
  (replaced and refitted in cells of `min_replicates` samples), and
  DESeq2’s independent filtering by the base mean (with a clean-room
  [`lowess()`](https://rdrr.io/r/stats/lowess.html)).
  `shrink = 'apeglm'` adds log fold changes shrunk with apeglm’s
  adaptive Cauchy prior. Given the same dispersions it equals DESeq2 to
  rounding; the dispersions themselves are solved to full precision,
  where DESeq2’s and PyDESeq2’s optimizers stop short. It runs in
  threaded C from a sparse table, the same for any `cpus` (100 samples x
  2,000 features: 0.7 s on one core, 0.2 s on four; DESeq2 4.3 s,
  PyDESeq2 7.0 s, or 4.1 s on four). One of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)’s
  methods (`'DESeq2'`, `'PyDESeq2'`), with volcano, MA, forest, rank and
  dispersion plots. Its benchmark record on microbiome data is poor
  (inflated false discoveries); its help page says so.

- New
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
  and [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md):
  limma’s linear models with empirical Bayes moderated t-tests (Smyth
  2004), written from the papers, limma’s documentation and its outputs.
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
  turns counts into log2 CPM with TMM library sizes (`norm`: `'tmm'`,
  `'none'` or another
  [`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md)
  norm), after edgeR’s `filterByExpr()` (`filter = TRUE`), and weights
  each observation by voom’s mean-variance curve (Law et al. 2014; limma
  4’s adaptive `span` by default);
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) fits
  any
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  table (log relative abundances by default) and offers limma-trend
  (`trend = TRUE`). Both test every covariate or a `contrast`, with
  confidence intervals and a moderated F-test of the term of interest
  (the `f_test` attribute). They equal limma 4.0.0 and edgeR 5.0.0 to
  about 1e-10 (filtering, library sizes, voom’s weights and curve, the
  prior, moderated t and F, p-values), and run in threaded C from a
  sparse table, the same for any `cpus` (200 samples x 20,000 features:
  1.1 s on one core, 0.5 s on four; limma and edgeR 1.9 s). Methods of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'limma-voom'` or `'voom'`, `'limma'`), with volcano, MA, forest,
  rank and voom’s mean-variance plots.

- New [`edger()`](https://cmmr.github.io/mieco/reference/edger.md):
  edgeR’s quasi-likelihood F-tests as edgeR 4 runs them (`glmQLFit()` +
  `glmQLFTest()`; Chen et al. 2025), written from the papers, edgeR’s
  documentation and its outputs: `filterByExpr()` and TMM as
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  one negative binomial dispersion (the Cox-Reid adjusted profile
  likelihood of the most abundant features), the average
  quasi-dispersion, bias-adjusted unit deviances and residual df, and
  limma’s `fitFDistUnequalDF1()` empirical Bayes with an abundance
  trend. Every covariate or a `contrast` is tested, with an F-test of
  the term of interest (the `f_test` attribute). The filter, library
  sizes, dispersion, fits and log fold changes equal edgeR 5.0.0’s to
  about 1e-10; the unit deviances’ moments are computed exactly where
  edgeR approximates them (statmod’s Chebyshev polynomials), so
  quasi-dispersions and p-values agree to about 1e-4. Threaded C from a
  sparse table, the same for any `cpus` (200 samples x 20,000 features,
  `~ group`: 2.4 s on one core, 1.0 s on four; edgeR 3.0 s). A method of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'edgeR'`, `'edgeR-QL'`), with volcano, MA, rank and quasi-dispersion
  plots. Its benchmark record on microbiome data is poor; its help page
  says so.

- New
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  and
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md):
  edgeR’s likelihood-ratio tests (`glmFit()` + `glmLRT()`, any design)
  and classic exact test of two groups (`exactTest()`, which Nearing et
  al. 2022 and other microbiome benchmarks ran), with per-feature
  dispersions by weighted likelihood empirical Bayes as `estimateDisp()`
  (common, trended by a local fit over the average log CPM, and
  tagwise). Written from the papers, edgeR’s documentation and its
  outputs; they equal edgeR 5.0.0 to about 1e-10 for one-way designs and
  the exact test (dispersions, likelihood ratios, p-values, log fold
  changes), and to about 1e-4 for other designs, whose GLMs mieco fits
  to convergence. Threaded C from a sparse table, the same for any
  `cpus` (200 samples x 20,000 features: `~ group` 6.5 s on one core,
  2.2 s on four, edgeR 8.4 s; the exact test 10.8 s, edgeR 16.1 s).
  Methods of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'glmLRT'`, `'exactTest'`), with volcano, MA, rank and BCV plots.

- [`edger()`](https://cmmr.github.io/mieco/reference/edger.md) gains
  `robust = TRUE`, edgeR’s `glmQLFit(robust = TRUE)`: features with
  outlying quasi-dispersions are downweighted in the prior and get
  smaller prior degrees of freedom (limma’s
  `fitFDistUnequalDF1(robust = TRUE)`, equal to limma 4.0.0 to about
  1e-12).

- [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) with
  unequal residual df (`norm = 'rclr'`) now estimates the prior as limma
  4’s `eBayes()` does by default, with `fitFDistUnequalDF1()`; other
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) and
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
  results are unchanged.

- New
  [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
  and
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md):
  metagenomeSeq’s zero-inflated log-normal model (`fitFeatureModel()`,
  which its authors recommend: two groups, with positive and presence
  parts, shrunk variances and a ridge-shrunk group effect) and
  zero-inflated Gaussian mixture model (`fitZig()`: an EM algorithm over
  any `formula`, with limma’s moderated t-tests), with CSS
  normalization, ported from metagenomeSeq 1.56.0 (Artistic-2.0). They
  equal metagenomeSeq 1.56.0 (with limma 4.0.0, whose `squeezeVar()`
  uses `fitFDistUnequalDF1()` for `fitFeatureModel()`’s unequal df, and
  glmnet 5.2) to about 1e-10 (CSS factors, exclusions, positive and zero
  fits, log fold changes, standard errors, p-values; fitZig’s weights
  after each iteration, coefficients, moderated t), and run in threaded
  C from a sparse table, the same for any `cpus` (200 samples x 10,000
  features: 0.8 s and 1.1 s on one core, 0.35 s and 0.7 s on four;
  metagenomeSeq 32 s and 4.7 s). Methods of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'metagenomeSeq'`, `'fitFeatureModel'`; `'fitZIG'`, `'ZIG'`), with
  volcano, MA, forest and rank plots. Their help page warns that fitZig
  had badly inflated false discovery rates in benchmarks.

- New [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md):
  corncob’s beta-binomial regression (Martin, Witten & Willis 2020),
  written clean room from the paper, corncob’s documentation and its
  outputs. Each feature’s count out of its sample’s total is
  beta-binomial, its mean relative abundance a logistic-linear model of
  `formula` and its over-dispersion one of `phi_formula` (by default the
  same model), so differential abundance is tested while differential
  variability is modelled, and with `variability = TRUE` tested too
  (columns `phi_*`). Wald tests from the observed information, or
  likelihood ratio tests (`lrt = TRUE`), of every coefficient; a
  parametric bootstrap with `n_draws`. Features whose presence a design
  separates (corncob’s discriminant taxa) are found exactly beforehand
  and get `NA`. Estimates and standard errors equal corncob 0.4.2’s to
  about 1e-7 (its optimizer’s tolerance), likelihood ratio p-values to
  about 1e-9. Threaded C over a sparse table, the same for any `cpus`
  (200 samples x 100 features, `~ g + age`: 0.26 s on one core, corncob
  9.8 s). A method of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'corncob'`, `'bbdml'`, `'beta-binomial'`), with volcano, MA, forest
  and rank plots of either model;
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  reruns it with `phi_formula = "~1"`.

- New [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md):
  radEmu’s log fold differences and robust score tests (Clausen,
  Teichman & Willis 2026), ported from radEmu 2.3.2.0. Each feature’s
  change with each covariate is estimated relative to the typical
  feature’s (the smoothed median, `constraint_param`), with no
  pseudocount and no reference feature, with Firth’s penalty
  (`penalize`), robust confidence intervals, and a robust score test
  that fits the model again for each coefficient. `score_tests` chooses
  the coefficients to test, or `FALSE` for Wald tests, which take no
  time but reject too often in small samples; `subjects` allows for
  repeated measures. Estimates equal radEmu’s to about 1e-8 and score
  statistics to about 1e-6, but for a few with a numeric covariate, up
  to 1% apart, where radEmu’s own depend as much on the order of the
  samples. Hundreds of times as fast (20 samples x 24 features,
  `~ g + age`, all 48 tests: 0.1 s on one core, radEmu 82 s), in
  threaded C, the same for any `cpus`. A method of
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`'rademu'`, `'emuFit'`), with forest, volcano, MA and rank plots;
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  varies its `constraint_param`.

- New [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md):
  the microbiome regression-based kernel association test (MiRKAT; Zhao
  et al. 2015), written clean-room from the papers and from a
  mathematical specification of MiRKAT 1.2.3’s p-values. It tests
  whether community composition is associated with a continuous or
  binary outcome (inferred from `groups`), adjusting for covariates
  (`formula`), with one distance matrix or several (an omnibus test by
  minimum p-value permutation, or the Cauchy combination). P-values:
  `'davies'`, MiRKAT’s exact small-sample test, computed by a new
  numerical inversion of the moment generating function that is exact to
  about 12 digits (MiRKAT’s `CompQuadForm::davies()` call is accurate to
  about 1e-6, and reports p = 2 when it fails); `'liu'`; MiRKAT’s
  `'moment'`; and `'permutation'`. They equal `MiRKAT::MiRKAT()` to 1e-6
  for `'davies'` (its accuracy), to 1e-10 for `'moment'`, and exactly
  for permutations given the same permutation matrix, with permutations
  run in parallel C, the same for any `cpus` (500 samples, three
  distance matrices: 0.5 s; MiRKAT 7 s with `D2K()`). A method of
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  (`'MiRKAT'`).

- New
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
  estimates what share of each sink sample’s community came from each of
  several source environments, and from an unknown source, with
  SourceTracker’s Gibbs sampler (Knights et al. 2011), ported from
  SourceTracker2. One `sources` vector gives each sample’s environment,
  with `NA` for the sinks; `loo = TRUE` tracks each environment against
  the others, and `features = TRUE` also returns each sink’s reads by
  source and feature. The sampler runs in threaded C, with one random
  stream per sink and restart, so results are reproducible and the same
  for any `cpus` (SourceTracker2’s parallel runs are neither). It
  returns a sinks x sources matrix of proportions (class `mieco_source`)
  with their standard deviations, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  usual stacked bar chart.

- New [`feast()`](https://cmmr.github.io/mieco/reference/feast.md):
  microbial source tracking by FEAST’s expectation-maximization (Shenhav
  et al. 2019), the other standard method beside
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md).
  Each sink is fitted as a mixture of the sources and an unknown source,
  re-estimating the sources’ distributions with the mixing proportions.
  The same `sources` vector as
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
  (`NA` for sinks); each source sample is a source of its own, as in
  FEAST, or with `environments = TRUE` each environment’s samples are
  pooled. No rarefaction unless `depth` is given (FEAST rarefies by
  default), so results are deterministic; the EM stops at `tol` (a rise
  in the log-likelihood) or `max_iters`. Written from the paper alone
  (FEAST is CC BY-NC-SA, so its code was not read and its outputs are
  not stored); the paper gives no start, and mieco’s (the unknown source
  as the sink’s reads beyond what the known sources explain) is
  documented. A result of kind `source`, as
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)’s:
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws the stacked bars, and `as.data.frame(part = 'fit')` gives each
  sink’s iterations, convergence and log-likelihood. Threaded C over
  sinks, on each sink’s own features only; the same for any `cpus`.

- New [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md)
  and
  [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
  identify contaminant features with decontam’s frequency and prevalence
  tests (Davis et al. 2018), ported from decontam 1.32.0’s
  `isContaminant()` and `isNotContaminant()` (Artistic-2.0): a
  contaminant’s frequency falls as the sample’s DNA concentration
  (`conc`) rises, and it is more prevalent in the negative controls
  (`neg`). Every decontam method (`'frequency'`, `'prevalence'`,
  `'combined'`, `'minimum'`, `'either'`, `'both'`), batches with their
  three ways of combining scores, and decontam’s scores and calls to
  rounding. `conc`, `neg` and `batch` can be columns of `data`. Threaded
  C over a sparse table, the same for any `cpus`.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  score histogram (for choosing `threshold`) or each feature’s
  prevalence in the controls against the samples, and
  [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
  a feature’s frequency against `conc` with both fitted models.

- New
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  fits Sloan et al.’s (2006) neutral community model as Burns et
  al. (2016) do: each feature’s occurrence frequency against its mean
  relative abundance, with the immigration probability `m` fitted by
  least squares (exactly, without an upper bound; a warning when it
  exceeds 1), its profile confidence interval and standard error,
  R-squared and RMSE, and the AIC and BIC of the neutral, binomial and
  Poisson models. Each feature is partitioned as above, within or below
  the model’s Wilson band (Wilson 1927). It follows neufit (Sieber et
  al. 2019, BSD-2); `pool` gives a separate source metacommunity, and
  `groups` (or a column of `data`) fits each group of samples on its
  own. It matches a 40-digit computation of the fit, Burns et al.’s code
  (via iCAMP’s `snm()` and tyRa’s `fit_sncm()`) to their optimizers’
  tolerances, and neufit’s predictions and bands to rounding. The
  per-feature sums run in threaded C over a sparse table, the same for
  any `cpus`. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws the fitted curve and its band over the features
  (`type = "binomial"` adds the binomial model’s curve).

- New
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  finds the core microbiome: the features present (above `detection`,
  strictly) in at least a fraction `prevalence` of the samples, by
  default any read in half of them, as q2-feature-table’s
  `core-features` (BSD-3) and microbiome’s `core_members()` (BSD-2).
  Each feature’s prevalence and mean and median abundance, with `groups`
  one core per group; the core’s share of each sample (also as
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md));
  q2’s seven-number summary of each feature; and the core over a grid of
  detection limits and prevalences, which
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws as
  microbiome’s `plot_core()` heatmap, as a heatmap of features by group,
  as core sizes against the prevalence (q2’s figure), or as each
  sample’s core abundance. It matches q2’s core sets and summaries and
  microbiome’s prevalences, core members and core abundances to rounding
  (microbiome requires more than `prevalence`, q2 and mieco at least).
  One threaded pass over a sparse table, the same for any `cpus`, by a
  kernel that
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  and
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
  will share.

- New
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  counts the features that groups of samples share: which groups each
  feature is in (by
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)’s
  rule per group: above `detection` in at least a fraction `prevalence`
  of the group’s samples; by default any read in any sample, as MicEco’s
  `ps_venn()`), and the number in each exclusive combination of groups,
  with each combination’s inclusive size, its features, and its share of
  the features and of their abundance (MicEco’s `weight`).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a Venn
  diagram (2 to 5 groups; the circles and ellipses of
  `plot.mieco_varpart()`, plus a new layout of five ellipses) or an
  UpSet plot (any number of groups; UpSetR’s layout and defaults),
  optionally weighted by abundance. Its regions and weights match
  MicEco’s `ps_venn()`, and its counts match UpSetR, ComplexHeatmap,
  UpSetPlot, VennDiagram and ggVennDiagram on the same membership lists.
  One threaded pass over a sparse table, shared with
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md).

- `plot_venn(layout = "proportional")` draws the Venn diagrams of
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md),
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) and
  [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md)
  with areas in proportion to their values (area-proportional Euler
  diagrams), with circles or, with `shape = "ellipse"`, ellipses, for up
  to 5 sets. The fit follows eunoia (Larsson & Lee 2026), whose layouts
  it reproduces, with six of its loss functions (`loss`). The caption
  says how near the areas are (the largest error, and stress) and names
  the regions there is no room for and the negative fractions, which
  have no area. The figure is the same on every platform. It returns a
  table of the regions, with the size and the area of each. The default,
  `layout = "fixed"`, is as before.

- New
  [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md)
  classes each feature as always abundant (`AAT`), always rare (`ART`),
  moderate (`MT`), conditionally rare (`CRT`), conditionally abundant
  (`CAT`) or conditionally rare or abundant (`CRAT`) by its relative
  abundance in every sample, at the thresholds `abundant` (default 1%,
  inclusive) and `rare` (default 0.01%, strict) of Dai et al. (2016) and
  Chen et al. (2019), and pools them into the abundant, moderate and
  rare sub-communities that environmental studies repeat their analyses
  on. `rule = "mean"` classes by mean relative abundance instead;
  `groups` classes within each group. Features absent from every sample
  keep their row, with class `NA`.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  abundance-occupancy plot
  ([`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  or each feature’s largest against its smallest relative abundance,
  where the thresholds mark the six classes’ regions
  ([`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).
  One threaded pass over a sparse table, by
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)’
  kernel.

- New
  [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md):
  Shade & Stopnisek’s (2019) abundance-occupancy core, ported from
  ShadeLab’s `Core_prioritizing_script.R` (MIT). Features are ranked by
  occupancy, or with `groups` (time points, sites, genotypes) by the
  index of occupancy within the groups and of the groups occupied fully;
  the top `max_rank` (500) are added one at a time to the mean
  Bray-Curtis dissimilarity between samples, and the core is the top k
  at the last increase of at least `increase` (2%) or at the curve’s
  elbow (`rule`). Rankings, indices, cut-offs and the curve match the
  script on its switchgrass, mimulus and bean examples (the curve to
  5e-16). The curve is a running sum of each feature’s pairwise
  differences, so it takes O(nnz log n) time rather than the script’s
  O(n^2 k^2); at unequal depths it is computed on relative abundances,
  with a warning. A data frame of kind `core_occupancy` with part
  `curve`; [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws the abundance-occupancy plot
  ([`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  with a
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  fit and its partition of the core given `neutral`) or the curve with
  both cut-offs
  ([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)).
  The same for any `cpus`.

- New [`mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
  [`mntd()`](https://cmmr.github.io/mieco/reference/mpd.md),
  [`weighted_mpd()`](https://cmmr.github.io/mieco/reference/mpd.md) and
  [`weighted_mntd()`](https://cmmr.github.io/mieco/reference/mpd.md):
  the mean pairwise and mean nearest taxon distances among each sample’s
  taxa (Webb 2000; Webb et al. 2002), unweighted or weighted by
  abundance, along a `tree` or any `taxa_dm`. They are also alpha
  metrics (`alpha_div(counts, "mpd", tree = tree)`;
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  gains `taxa_dm`). New
  [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) and
  [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) give
  their standardized effect sizes against a null model, the Net
  Relatedness and Nearest Taxon Indices (NRI = -SES(MPD), NTI =
  -SES(MNTD), positive for clustering), with ranks and lower-tail
  p-values, as picante’s `ses.mpd()` and `ses.mntd()`: `null_model` is
  picante’s `"taxa_labels"`, `"richness"`, `"frequency"`,
  `"sample_pool"`, `"phylogeny_pool"`, `"independent_swap"` or
  `"trial_swap"` (swap moves from phylocom 4.2, BSD-3), or, for
  [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md),
  `"exact"`: the exact null mean and standard deviation over random sets
  of tips, with no draws. Values match picante 1.8.4 to about 1e-14, and
  its SES, ranks and p-values to the same given the same random
  communities. No tips x tips matrix is formed: each sample’s taxa span
  a “virtual tree” built in O(S log S) from lowest common ancestors, so
  999 draws for 500 samples on a 5,000-tip tree take about 4 s on one
  thread (picante: about 17 min). Draws run in threaded C, each with its
  own random stream, the same for any `cpus`.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a dot
  chart of NRI (NTI) per sample.

- New abundance-weighted phylogenetic alpha metrics, also in
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  and
  [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md):

  - [`hill_phylo()`](https://cmmr.github.io/mieco/reference/hill_phylo.md):
    phylogenetic Hill numbers of order `q`, qPD (Chao, Chiu & Jost
    2010), in branch-length units, with each sample’s mean base change
    as its time scale; `q = 0` is exactly
    [`faith()`](https://cmmr.github.io/mieco/reference/faith.md).
    Matches entropart’s `ChaoPD(Normalize = FALSE)` to about 1e-15, and
    iNEXT.3D and hilldiv on ultrametric trees.
  - [`shannon_phylo()`](https://cmmr.github.io/mieco/reference/shannon_phylo.md):
    Allen et al.’s (2009) phylogenetic entropy, as entropart’s
    `AllenH(q = 1, Normalize = FALSE)`.
  - [`bwpd()`](https://cmmr.github.io/mieco/reference/bwpd.md): McCoy &
    Matsen’s (2013) balance-weighted phylogenetic diversity, which
    doesn’t depend on the root, with exponent `theta` (default 0.5;
    `theta = 0` is the unrooted PD). Ported from scikit-bio’s
    `phydiv(rooted = False)` (BSD-3), which it matches to about 1e-16.
    [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
    [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
    and
    [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md)
    gain `theta`.
  - Rao’s quadratic entropy is
    [`weighted_mpd()`](https://cmmr.github.io/mieco/reference/mpd.md),
    now also found as `alpha_div(counts, "raoq")` or
    `"Rao's quadratic entropy"`; its docs give the conversions from
    picante’s `raoD()` and ade4’s `divc()`. Each sample’s branch shares
    come from one pass up the tree from its features, in threaded C, the
    same for any `cpus`. The prefixes `"hil"`, `"shan"`, `"p"` and `"r"`
    now match two or more alpha metrics each, and give an error; exact
    names and aliases are unaffected.

- New `read_moxi(file)` reads a moxi file
  (<https://github.com/cmmr/moxi>), a binary format for datasets of
  several matrices over one set of samples, with their metadata,
  taxonomies and trees. It returns an object of class `"moxi"` (and
  `"mieco"`, which prints its summary), with the same contents as the
  moxi R package’s `moxi_read()` gives, and mieco’s functions take such
  an object, from either package, wherever they take an rbiom or
  phyloseq object: as `counts`, with its tree and taxonomy, and as
  `data`. Given as `tree`, also to
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md),
  [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md)
  and
  [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md),
  it stands for the tree of its features. They use the matrix that the
  file names as its default, or else its first; `matrix` chooses
  another. `sparse = TRUE` keeps sparse matrices sparse, and `verify`
  (`TRUE`) checks the whole file first. It reads version 0.3 of the
  format. moxi’s C library (MIT, 0.8.0) and Zstandard (BSD-3-Clause) are
  included, so no other package is needed.

- New `read_biom(file)` and `write_biom(counts, file)` read and write
  tables in the BIOM format (<https://biom-format.org>): JSON (BIOM 1.0)
  and the classic table that begins with `#OTU ID`. BIOM 2, which is
  HDF5, is refused with the command that converts it.
  [`read_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
  returns what
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  does, with the sample metadata and the taxonomy of the file, taken
  apart into ranks, so the object goes straight into mieco’s functions.
  `mieco convert` turns moxi files, BIOM tables and tables of text into
  one another on the command line, where a BIOM table is now read
  wherever a moxi file is. What differs there for a table that begins
  with `#OTU ID`:

  - its taxonomy is kept, as that of a moxi file is (it was left out);
  - `NaN` in it is a missing value, as an empty cell is;
  - a table without rows is a table, which the functions refuse in their
    own words;
  - its errors have new words, which name the line, and it isn’t read as
    metadata or distances any more.

- New
  [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)
  roots a tree at its midpoint, halfway along the longest path between
  two tips, as QIIME 2 roots the unrooted trees that FastTree, IQ-TREE
  and RAxML write. It ports scikit-bio’s `TreeNode.root_at_midpoint()`
  (BSD-3) and matches it exactly, ties included; `edge_labels = TRUE`
  moves node labels with their branches, for support values. One O(n)
  pass in C (0.1 s for 100,000 tips).
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
  [`unweighted_unifrac()`](https://cmmr.github.io/mieco/reference/unweighted_unifrac.md),
  [`normalized_unifrac()`](https://cmmr.github.io/mieco/reference/normalized_unifrac.md),
  [`generalized_unifrac()`](https://cmmr.github.io/mieco/reference/generalized_unifrac.md),
  [`variance_adjusted_unifrac()`](https://cmmr.github.io/mieco/reference/variance_adjusted_unifrac.md),
  [`philr()`](https://cmmr.github.io/mieco/reference/philr.md),
  [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md)
  and
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
  whose results depend on the root, now warn when the tree looks
  unrooted: its root (node `Ntip + 1`) has three or more children and
  isn’t at the midpoint.

- New
  [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md):
  the compact letter display of pairwise tests (groups share a letter if
  and only if they don’t differ), by Piepho’s

  2004. insert-absorb algorithm with its sweep. It reads the pairs of
        [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
        [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
        [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
        [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
        (letters per metric and per `at` value),
        [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
        [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
        [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md),
        [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md)
        and
        [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
        (per feature), lists of them (per site), and plain p-values: a
        data frame of pairs, a matrix or `dist`,
        [`pairwise.wilcox.test()`](https://rdrr.io/r/stats/pairwise.wilcox.test.html)
        and
        [`pairwise.t.test()`](https://rdrr.io/r/stats/pairwise.t.test.html)
        results, or a vector named `"a-b"`. Adjusted p-values decide by
        default (`column`); `order_by` gives “a” to the first group, or
        to the largest or smallest mean or median; missing comparisons
        count as not significant, with a warning. Without the sweep
        (`sweep = FALSE`) the letters are those of
        `multcompView::multcompLetters()`.
        [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
        of an alpha diversity test draws them above the boxes with
        `letters = TRUE`, instead of the brackets.

- New
  [`prune_tree()`](https://cmmr.github.io/mieco/reference/prune_tree.md)
  prunes a tree to some of its tips, given as labels or as a count
  table’s features. Nodes left with one child are merged into it;
  multifurcations and node labels are kept. With `root = "mrca"` (the
  default) the root moves to the kept tips’ most recent common ancestor,
  as `ape::keep.tip()`, phyloseq and `picante::prune.sample()` prune,
  and [`faith()`](https://cmmr.github.io/mieco/reference/faith.md) and
  the UniFrac functions on the pruned tree match `picante::pd()` and
  `phyloseq::UniFrac()`; with `root = "keep"` the root stays, with the
  stem down to that ancestor, and they match their values on the whole
  tree. The trees match `ape::keep.tip()`’s, branch lengths to rounding.
  One O(n) pass in C (0.15 s for 100,000 tips). The docs of
  [`faith()`](https://cmmr.github.io/mieco/reference/faith.md), the
  UniFrac functions and
  [`root_midpoint()`](https://cmmr.github.io/mieco/reference/root_midpoint.md)
  now say that tips absent from the table don’t move the root.

- New [`titan()`](https://cmmr.github.io/mieco/reference/titan.md):
  Threshold Indicator Taxa ANalysis (TITAN; Baker & King 2010), as
  `TITAN2::titan()`. Each feature’s indicator value at every split of
  the samples along a gradient, standardized by permutation into z
  scores; each feature’s change point (z or IndVal maximum) and
  direction (z- or z+); sum(z-) and sum(z+) and their community change
  points; bootstrap purity, reliability, change-point quantiles and the
  filtered sums of the pure and reliable indicators. IndVals, groups and
  IndVal maxima match TITAN2’s to 1e-15 (given its order of tied
  gradient values, which it draws at random), and z scores to 1e-13 with
  its own permutations; with mieco’s random numbers, z, purity,
  reliability and the change points agree in distribution (on TITAN2’s
  Everglades example, 159 of its 164 taxa are classified alike, and the
  community change points’ bootstrap quantiles are within a split or
  two). `permute = 'gradient'` reads every split off one permutation of
  the samples, which is about 10 times faster there and has less Monte
  Carlo noise in where z peaks; the default, `'split'`, is TITAN2’s.
  Features in fewer than 3 samples are left out (TITAN2 stops).
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws the change points with their bootstrap intervals,
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  the sums of z. Threaded C, one pass over the samples per feature and
  permutation (or over a feature’s occurrences per split, for
  `'split'`); results are the same for any `cpus`. TITAN2’s 500
  resamples of the Everglades data take an hour; mieco’s about 5 minutes
  on one core.

- [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  fit mixed models by maximum likelihood too: `reml = FALSE`, as
  `lme4::lmer(REML = FALSE)` (the default, `TRUE`, is REML, with results
  as before). Estimates, standard errors, variances and lmerTest’s
  Satterthwaite degrees of freedom and F-tests of ML fits match lme4 and
  lmerTest (to about 1e-7, where lme4’s optimizer stops); a singular ML
  fit has n degrees of freedom, as lmerTest’s. With random slopes, whose
  tests use Kenward-Roger’s degrees of freedom, ML fits give only the
  tests below (lmerTest refuses Kenward-Roger for ML fits). Every fit
  reports its likelihood, per metric or feature: `log_lik`
  ([`logLik()`](https://rdrr.io/r/stats/logLik.html) of the
  [`lm()`](https://rdrr.io/r/stats/lm.html) or `lmer()` fit; of a REML
  fit, the REML log-likelihood), `n_params`, `aic` and `bic`, and mixed
  models `reml`. `by = 'random'` tests the random effects by likelihood
  ratio, as lmerTest’s `ranova()`: `(1 | subject)` removed,
  `(day | subject)` reduced to `(1 | subject)`, each part of
  `(day || subject)`, by the fit’s own criterion, without a boundary
  correction. The elephant case study now reproduces the paper’s
  likelihood-ratio tests of zoo and `lmerTest::step()` selections of
  both species.

- [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  test with chi-squares too: `statistic = 'lrt'` gives likelihood-ratio
  tests of whole terms, of maximum likelihood fits (`by = 'margin'` as
  `drop1(test = 'Chisq')`, `'terms'` as lme4’s sequential
  `anova(m0, m1, ...)` or `lmtest::lrtest()`, `'joint'`, `'overall'`; a
  REML fit is refitted by ML, as lme4 does), with `by = 'random'`‘s
  columns; `statistic = 'wald'` gives Wald chi-square tests of terms (as
  `car::Anova()`: on `by = 'margin'`’s terms, types II and III agree;
  `car::linearHypothesis()` for `'joint'` and `'overall'`) and z-tests
  of coefficients, model means and pairs (as
  [`summary()`](https://rdrr.io/r/base/summary.html) of an lme4 fit and
  emmeans’ asymptotic tests). Mixed models gain sequential
  likelihood-ratio tests and whole-model chi-square tests, and random
  slopes fitted by ML gain both. For linear models, `'lrt'` is the
  likelihood ratio of `drop1(lm, test = 'Chisq')`, and `'wald'` is `df`
  times F, as `anova(m0, m1, test = 'Chisq')`. The default, `'f'`, gives
  the same results as before. The elephant case study now reproduces the
  paper’s per-ASV models (`lmer(REML = FALSE)` with `car::Anova()`).
  Fixed on the way: a random-intercept fit whose criterion has a local
  minimum inside and a lower value with no subject variance now takes
  the latter, as lme4 does (one ASV of the elephant data had that
  shape); this is the code of
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md) and
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md).

- New
  [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md):
  backward elimination of the terms of
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
  linear and linear mixed models, as `lmerTest::step()`. The random term
  is tested first by its likelihood ratio (`alpha_lm(by = 'random')`)
  and removed while p \> `alpha_random` (0.1; random slopes are reduced
  to the random intercept first), the model continuing as a linear model
  without it; then the fixed term with the largest p-value is dropped
  while it is above `alpha` (0.05), never a term inside an interaction
  that stays, by F-tests (`statistic = 'f'`, lmerTest’s
  [`drop1()`](https://rdrr.io/r/stats/add1.html)), likelihood ratios
  (`'lrt'`) or Wald chi-squares (`'wald'`), or by AIC or BIC
  (`criterion`, as
  [`stats::step()`](https://rdrr.io/r/stats/step.html)); `keep` names
  terms never dropped; `reml = TRUE` by default, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s.
  Each column of `x` gets a selection of its own. The result is the
  table of the tests made, in order, with the final formula and the
  final model’s `alpha_lm(by = 'onedf')` fit. The help page states why
  the final model’s p-values and estimates are optimistic. Fixtures from
  lmerTest, lme4, car and
  [`stats::step()`](https://rdrr.io/r/stats/step.html); the elephant
  case study uses it in place of its own loop.

- **Breaking:**
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (and `alpha_test(test = 'lm')`) defaults to `by = 'margin'` for every
  model: an F-test of each term that can be dropped, the others kept, as
  [`drop1()`](https://rdrr.io/r/stats/add1.html) (for terms in no
  interaction, `car::Anova()`’s type II and III tests). Until now the
  default was `'terms'` (sequential, type I, as
  [`anova()`](https://rdrr.io/r/stats/anova.html)) for linear models and
  `'margin'` for mixed models, so adding `(1 | subject)` changed which
  hypotheses were tested. A linear model’s default table has no
  `"Residuals"` rows, and a term inside an interaction (`group` in
  `group * day`) no row of its own (`by = 'joint'` tests it with its
  interactions). `by = 'terms'` gives the old tables.

- [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  gains
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)‘s
  model means and pairs: `pairwise = TRUE` compares every pair of the
  term of interest’s levels, feature by feature, in each feature’s
  fitted model (emmeans’
  [`pairs()`](https://rdrr.io/r/graphics/pairs.html)), `at` says where
  (`at = c(7, 28)`, or `at = list(day = 7, diet = 'high')`), `trend`
  compares slopes along a numeric variable (`emtrends()`), and `mu` and
  `alternative` test against another value, one- or two-sided (also the
  coefficients, by `'onedf'`). The `pairwise` and `means` attributes are
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
  tables of the transformed values, by feature, with p-values adjusted
  by `p_adjust` (default BH) over the features for each pair or mean,
  and `reject`. Linear and mixed models (random slopes too);
  `statistic = 'wald'` gives z-tests, `'lrt'` none. The main table is
  unchanged.
  [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
  reads the pairs (letters per feature);
  [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) and
  the plots read the main table only.

- **Breaking:** model-based results keep their term of interest in the
  attribute `term`, as the argument that sets it, not `groups`:
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
  [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  and
  [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md).
  With the `groups =` shorthand (the model `~ groups`), `term` is that
  variable’s name (`"group"` for values given as a vector); with
  `formula` and no `term`, `NULL`. The attribute `groups` now only ever
  holds a grouping of the samples or its levels
  ([`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md),
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  the discriminant ordinations). The ANCOM-BC post-hoc tests’ `groups`
  defaults to `attr(fit, 'term')`.

- [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
  accepts columns whose names are not syntactic, such as `"Body Site"`
  (in `formula`, `groups`, `term` and `at`); it failed on them. Results
  carry the columns’ own names.

- Every function that takes metadata accepts columns whose names are not
  syntactic (`"Body Site"`, `"Age (yr)"`, `"pH:water"`), as it does
  levels, features and samples named anything: the results are those of
  plain names, under the names as given, with term labels in backticks
  as R writes them (`` `Body Site`gb ``). Fixed:

  - [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
    [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md),
    [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    and
    [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
    failed with `groups` (or the fit’s term) such a column (“not a term
    in the fit’s formula”).
  - [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md)
    failed with such a column in `formula`.
  - [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
    [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md),
    [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
    [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
    and
    [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
    failed with `contrast` for such a column.
  - [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    and the other model DA methods,
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
    [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md),
    [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
    and the batch corrections, and `deseq2_lrt(reduced =)` failed on a
    formula given as such a column’s name
    (`ancombc2(counts, "Body Site", meta)`), as
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) and the
    other ordinations already took it.
  - [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
    and
    [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
    (a formula with no term of interest) lost the variable their plots
    show it by (“This result has no variable to plot the values by”),
    and
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
    plots lost their subtitle (the term’s test).
  - With the term of interest after another term
    (`` ~ age + `Body Site` ``),
    [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
    and
    [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
    gave the first term’s F-test (`attr(x, 'f_test')`), as
    [`edger()`](https://cmmr.github.io/mieco/reference/edger.md) did for
    a term of several columns;
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
    and the DA plots’ default `covariate` took the first term’s
    coefficient (`plot(type = "effect")` then failed), and so did the
    F-test plots of `da_lm(by = "terms")`.
  - [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
    [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) (and
    [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
    [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md))
    named factor-level centroids `"Body Sitegb"`, and
    [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) its
    factor-level rows: they are `` "`Body Site`gb" ``, as the biplot’s
    rows, and the plots label them “Body Site = gb”.
  - [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
    dropped the backticks of the call’s formula
    (`~Body Site + Age (yr)`).

- A formula written as text with such a name and without backticks
  (`"~ Body Site"`), or with a name that R reads as an interaction
  (`"~ pH:water"`), is an input error that says to write the name in
  backticks, rather than R’s parse error or “Not found in `data`: ‘pH’,
  ‘water’”.

- New
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md):
  generalized additive models of alpha diversity with mgcv (one of R’s
  recommended packages, now in `Suggests`; loaded, never attached), one
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) per metric,
  with
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)‘s
  argument names: smooth curves over time or a gradient whose smoothness
  is chosen from the data (`s()`, `te()`, `ti()`, `t2()`, `by =` factor
  curves, factor smooths), random effects in lme4’s syntax
  (`(1 | subject)` and `(day || subject)` become `bs = 're'` smooths;
  correlated `(day | subject)` is refused), families `'gaussian'`,
  `'gamma'`, `'beta'`, `'poisson'` and `'nb'`, and mgcv’s `method`
  (`'REML'`, `'ML'`, `'GCV.Cp'`), `select` and `gamma`. The parametric
  coefficients come in `alpha_lm(by = 'onedf')`’s columns; the smooth
  terms’ (approximate) tests, deviance explained, adjusted R-squared,
  the REML or GCV score, the scale, AIC and the fitted values in
  attributes; the fitted curves with confidence bands, per group, in
  `curves`, which
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  ([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
  `pairwise = TRUE` and `at` compare the groups’ curves at chosen values
  (z-tests from mgcv’s linear predictor matrix and Bayesian covariance;
  approximate). `alpha_test(test = 'gam')` runs it. mgcv creates
  `.Random.seed` in a session without one when a smooth has more than
  2000 values;
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
  restores R’s random number state exactly. Its tables equal mgcv’s own
  to rounding (fixtures in `data-raw/expected/alpha_gam.r`).

- [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  refuses mgcv’s smooth terms (`s()`, `te()`, `ti()`, `t2()`) with a
  message pointing to
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
  where they used to fail obscurely; natural splines
  ([`splines::ns()`](https://rdrr.io/r/splines/ns.html)) are unchanged.

- **Breaking:**
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  and
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
  read `detection` and `prevalence` as
  [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
  does (one shared implementation): each is a fraction when above 0 and
  below 1 and a count when 1 or more, and both are inclusive.
  `detection = 0.01` is now at least 1% (was more than 1%), and
  `detection = 5` at least 5 reads (`norm` no longer changes what
  `detection` means, and is gone: below). `prevalence = 1` is now one
  sample, not every sample (give the number of samples), and
  `prevalence = 0` makes every feature core (was at least one sample).
  The defaults, `detection = 0` (non-zero) and `prevalence = 0.5` (at
  least half of the samples;
  [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)’
  is 1), find the same core as before. `detections` must be of one kind
  (and of `detection`’s); `prevalences` may mix fractions and numbers of
  samples, and defaults to q2-feature-table’s fractions from 0.5 to 0.95
  (1 is one sample now), with
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  drawing each as the share of samples it asks for.
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  reads them the same way too (below).

- **Breaking:**
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  reads `detection` and `prevalence` as
  [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
  and
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  do (the same code), and defaults to `prevalence = 1` (one sample of
  the group), which gives the same sets as the old default
  (`prevalence = 0`, “in any sample”). `detection = 0.01` is now at
  least 1% (was more than 1%); `detection = 5` is at least 5 reads (was
  an error with `norm = 'percent'`, and more than 5 with
  `norm = 'none'`); a `detection` below 1 is a share (`norm` is gone:
  below). `prevalence = 1` is one sample (was every sample: for every
  sample of each group, give `prevalence = Inf`); `prevalence = 0` puts
  every feature in every group (was one sample); a whole number is a
  number of samples of each group (was an error). No feature in any
  group is a warning (was a message), and the printed rule uses
  [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)’
  words (`"Present in a group: > 0 in >= 1 sample"`). The features in at
  least one group, `rowSums(attr(x, "presence")) > 0`, filter a table
  within groups.

- **Breaking:**
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)
  loses `norm`, which had no effect: its values are always shares of
  each sample.

- **Breaking:**
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
  and
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  lose `norm` too. Since `detection` reads a share or a count by its own
  value, `norm` only chose the units of the abundances reported
  (`mean_abundance`, `median_abundance` and `quantiles`;
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)’
  `mean_abundance`). These are now always relative abundances (each
  sample divided by its total), as the old default `norm = 'percent'`
  gave them, so results with the defaults are unchanged; `norm = 'none'`
  (means, medians and quantiles of counts) has no replacement but the
  table itself (`colMeans(counts[, res$feature])`). Giving `norm` is an
  unused-argument error, and the results lose their `norm` attribute
  (`.mieco$norm` still records `"percent"`, as for
  [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md)).

- New `filter_features(counts, detection, prevalence, total)` keeps the
  features of a table that reach an abundance, `detection`, in enough
  samples, `prevalence`, and a `total` over all the samples. Each is a
  fraction when it is above 0 and below 1 (a share of the sample’s
  total; a share of the samples; a share of the table’s total) and a
  count when it is 1 or more (in the table’s units, such as reads; a
  number of samples; a feature’s sum, in the table’s units), all three
  inclusive and combined with AND: `detection = 0.1` keeps the features
  that are at least 10% of the community in some sample,
  `prevalence = 0.1` those non-zero in at least 10% of the samples,
  `detection = 0.1, prevalence = 4` those at least 10% of the community
  in at least 4 samples, `total = 2` drops the singletons, and
  `total = 0.00005` keeps the features with at least 0.005% of all the
  reads (Bokulich et al. 2013). The defaults, `detection = 0` (any
  non-zero value), `prevalence = 1` (one sample) and `total = 0` (no
  condition), drop the features absent from every sample. `other = TRUE`
  pools the features dropped into `"Other"`, so sample totals are kept;
  `value = 'logical'` or `'names'` gives the features kept instead of
  the table; the `rule` attribute says the filter in words. The table
  keeps its class (sparse stays sparse, a data frame a data frame), its
  orientation and its tree. Same features as microViz’s `tax_filter()`
  (`min_total_abundance` is `total`), phyloseq’s `filter_taxa()` with
  genefilter’s `kOverA()` and `pOverA()`, and microbiome’s
  `core_members()` for the equivalent rules, ties at the thresholds
  included (fixtures in `data-raw/expected/filter_features.r`). The help
  page shows how to filter within groups
  ([`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)’
  presence) and edgeR’s smallest-group rule
  (`prevalence = min(table(groups))`). The case studies use it for their
  feature filters, the elephants’ total filters included.

- New
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)
  draws a rooted tree as a circular tree (the default), phylogram,
  cladogram, slanted tree, dendrogram, radial tree, or unrooted
  (equal-angle) (`type`), with values on its tips and internal nodes:
  numeric values on a diverging colour scale (the clade loadings of an
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
  ordination, the mean balances of a
  [`philr()`](https://cmmr.github.io/mieco/reference/philr.md) result or
  their difference between two groups, or any values named by tip and
  node labels), or categories in colours. Its phylogram and cladogram
  match ape’s `plot.phylo()` coordinates exactly, and the node
  coordinates of every type are returned invisibly for overlays; it is
  written from first principles, with a walk in C that draws 20,000 tips
  in well under a second. A taxonomy table, or `";"`-separated lineages,
  can be drawn as the tree of its clades. A
  [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) result as
  `values` draws LEfSe’s overlays (reported features in their class’s
  colour, sized by abundance, shaded and labelled clades) on any tree
  whose labels are its features, in any type.

- New
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  draws the CoDa-dendrogram of Egozcue & Pawlowsky-Glahn (2005, 2011):
  the balances of a sequential binary partition as a dendrogram, with
  each balance’s mean where its axis meets the line to its parent, its
  variance as that line’s length (so the lines decompose the total
  variance), and box plots of its 5%, 25%, 50%, 75% and 95% quantiles on
  its axis, for all samples or for several groups overlaid on the axes
  of the most variable one. The partition is a given SBP (`basis`, as
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) takes it), a
  tree (`tree`, as
  [`philr()`](https://cmmr.github.io/mieco/reference/philr.md) takes
  it), or else Ward clustering of the features’ log-ratio variances. It
  draws in the paper’s orientation, features as rows, or with
  `horiz = FALSE` in compositions’ (features along the bottom); there
  its balances, means, variances and every line it draws match
  `compositions::CoDaDendrogram()` to about 1e-15. The balances’
  summaries are returned invisibly.

- [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) gains
  `taxonomy`, a table with one column per rank (or lineage strings, or
  `TRUE` for the table in a phyloseq, rbiom or SummarizedExperiment
  object): every clade at every rank is then tested, as LEfSe does with
  a hierarchical table, each the sum of its features, with each sample
  rescaled by its first-rank clades. The clades’ tests and scores match
  LEfSe 1.1.2’s (the rescaled table bit for bit, the scores to about
  1e-15 given LEfSe’s draws). `plot(x, type = "circular")` then draws
  LEfSe’s cladogram with
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md):
  one ring per rank, the reported clades in the colour of their class
  and shaded as labelled wedges, as LEfSe’s `lefse_plot_cladogram.py`
  draws it; `layout` takes any of
  [`plot_tree()`](https://cmmr.github.io/mieco/reference/plot_tree.md)’s
  layouts. The bar chart labels clades by their own names.

- Stegen et al.’s community-assembly framework (2012, 2013, 2015):

  - New
    [`beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md),
    [`beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md),
    [`weighted_beta_mpd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
    and
    [`weighted_beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md):
    phylogenetic beta diversity, the mean distance between the taxa of
    two samples, or from each taxon to its nearest relative in the other
    sample, along a `tree` or any `taxa_dm`. They are also beta metrics
    (`beta_div(counts, "beta_mntd", tree = tree)`;
    [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
    gains `taxa_dm`), and match picante 1.8.4’s `comdist()` and
    `comdistnt()` to about 1e-15, with no tips x tips matrix.
  - New
    [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md):
    the beta Nearest Taxon Index, the standardized effect size of beta
    MNTD against shuffled taxa (as iCAMP’s `bNTIn.p()`).
  - New
    [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md):
    Stegen et al.’s abundance-based Raup-Crick of Bray-Curtis (RC bray,
    as iCAMP’s `RC.pc()`), against one null community per sample in each
    draw; and
    [`raup_crick_null()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md):
    Chase et al.’s incidence-based Raup-Crick (vegan’s `raupcrick()`,
    matched exactly given vegan’s null tables).
  - New
    [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    (iCAMP’s QPEN) classifies each pair of samples as homogeneous or
    heterogeneous selection, homogenizing dispersal, dispersal
    limitation or undominated, overall or within `groups`, with
    [`print()`](https://rdrr.io/r/base/print.html) and
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (stacked
    bars, or `type = "scatter"`).
  - Null draws run in threaded C, each with its own random stream, so
    results are identical for any `cpus` and whichever `pairs` are
    computed. For 100 samples of 2,000 taxa (about 800 each) and 999
    draws,
    [`beta_nti()`](https://cmmr.github.io/mieco/reference/beta_nti.md)
    takes 7 s on one thread and 2 s on four (iCAMP’s `bNTIn.p()`: about
    30 min),
    [`raup_crick_bray()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
    7 s and 2.4 s (iCAMP’s `RC.pc()`: about 3.5 min),
    [`raup_crick_null()`](https://cmmr.github.io/mieco/reference/raup_crick_bray.md)
    3.3 s (vegan’s `raupcrick()`: 54 s) and
    [`weighted_beta_mntd()`](https://cmmr.github.io/mieco/reference/beta_mpd.md)
    0.01 s (picante’s `comdistnt()`: 2 min).

- Niche breadth, and habitat generalists and specialists:

  - New
    [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md):
    how evenly each feature spreads over samples, or over groups of
    samples (`groups`, averaging each group’s values): Levins’ B and its
    standardized form B_A (the default), Shannon breadth, Hurlbert’s B’
    and Feinsinger’s PS (with each state’s `resources`), and occurrence,
    after a per-sample normalization (`norm = "percent"` by default).
    Follows EcoNiche (MIT), and matches EcoNiche, spaa, microeco and
    MicroNiche to rounding.
  - New
    [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
    classes each feature as a generalist, specialist or neither against
    null tables, as EcolUtils’ `spec.gen()` does:
    `null_model = "quasiswap_count"` (vegan’s model, keeping both
    margins and the fill; written from vegan’s documentation and settled
    on its outputs) or `"r2dtable"`, with each feature’s null mean, sd,
    interval, z and p-value. Given `spec.gen()`’s null tables, it gives
    its results exactly. The null tables are drawn in threaded C, each
    from its own random stream, so results are identical for any `cpus`;
    unlike vegan’s, they also finish on tables with no zeros. For 500
    samples of 3,677 features and 1,000 tables: about 10 min on one
    thread, 3 min on four (EcolUtils: about 4 hours).
  - New
    [`niche_breadth_community()`](https://cmmr.github.io/mieco/reference/niche_breadth.md):
    each sample’s community-level breadth, the mean breadth of its
    features, weighted by their relative abundances (EcoNiche’s
    `levins_calc_group()`) or not.
  - [`print()`](https://rdrr.io/r/base/print.html) and
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
    both results.

- Nestedness:

  - New [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) and
    [`weighted_nodf()`](https://cmmr.github.io/mieco/reference/nodf.md):
    how nested a table is, by NODF (Almeida-Neto et al. 2008) and its
    quantitative form WNODF (Almeida-Neto & Ulrich 2011), overall and
    for samples and features, with the table sorted by fill
    (`order = TRUE`) or as given, and vegan’s `wbinary`. Follow FALCON
    and nestedness_calculator (MIT), and match vegan’s `nestednodf()`,
    FALCON and nestedness_calculator to rounding. Only samples
    (features) that share a feature (sample) are visited, so a table
    costs O(nnz log n) rather than a loop over every pair.
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
    packed table.
  - New
    [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)
    tests NODF or WNODF against null tables, as vegan’s `oecosimu()`
    does with `nestednodf()`: vegan’s null models `"r00"`, `"r0"`,
    `"r1"`, `"r2"`, `"c0"`, `"curveball"` (the default; Strona et
    al. 2014, ported from FALCON), `"quasiswap"` (written from vegan’s
    documentation and the paper, and settled on its outputs) and the
    independent and trial swaps, with WNODF’s observed values dealt onto
    the null tables (vegan’s `r00_samp`, `r0_samp`, `c0_samp` and
    `swsh_samp`). Given vegan’s null tables, its z, means and p-values
    (all three alternatives) are matched exactly. Null tables are drawn
    in threaded C, each from its own random stream, so results are
    identical for any `cpus`. For 100 samples of 718 features and 999
    curveball tables: 2.8 s on one thread, 0.8 s on four (vegan’s
    `oecosimu()`: about 11 min);
    [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) of 500
    samples x 4,670 features takes 0.06 s (`nestednodf()`: 59 s).
  - The independent and trial swaps of
    [`mpd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md) and
    [`mntd_ses()`](https://cmmr.github.io/mieco/reference/mpd_ses.md)
    now live in shared code with
    [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)’s;
    their results are unchanged.

- Longitudinal analyses, ported from q2-longitudinal 2026.10.0 (Bokulich
  et al. 2018, BSD-3), for repeated measures of the same subjects over
  time (`subjects` and numeric `states` given per sample or as columns
  of `data`):

  - New
    [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
    gives each subject’s change in a variable from one state to the
    next, or from a `baseline` state, and
    [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
    the distance between its two samples, from any `dist`. A vector of
    values, a column of `data`, or every feature of a count table (after
    `norm`) at once. Pairs follow q2’s rules (consecutive states over
    all samples; `replicates` = `"error"`, `"drop"` or a seeded
    `"random"` pick), and match q2’s differences and distances exactly.
  - New
    [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)
    computes q2’s volatility chart: each group’s mean at each state with
    Vega’s bootstrap confidence interval (on mieco’s seeded generator),
    the global mean and the 2 and 3 SD control limits, and each
    subject’s trajectory.
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
    control chart.
  - New [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) gives
    the distances between subjects in how their features vary together
    over time (Zhang et al. 2017, NMIT): each subject’s Kendall, Pearson
    or Spearman correlations of its features, and the Frobenius or
    nuclear norm of their differences, in threaded C, the same for any
    `cpus`. It matches q2’s distances to about 1e-15;
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
    on the result is NMIT’s test.
  - New
    [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
    runs q2’s feature-volatility pipeline: a
    [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
    regression of the state on the features, on a random 80% of the
    samples (`test_size`), with its accuracy on the rest, optionally
    after q2’s recursive feature elimination (scikit-learn’s RFECV;
    `rfe = TRUE`, `rfe_step`, `rfe_folds`); the `n_features` most
    important features with q2’s statistics (cumulative increase and
    decrease of the mean between states, net change, global mean,
    median, variance, SD and CV); and each one’s volatility chart
    numbers. Given q2’s `random_state`, the split, RFECV’s scores and
    selection, importances and predictions match q2’s exactly, and the
    statistics to about 1e-15.
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
    importances beside the chosen feature’s volatility chart.

- New
  [`subject_summary()`](https://cmmr.github.io/mieco/reference/subject_summary.md)
  reduces each subject’s repeated measurements to one number (its mean,
  its slope over time, the area under its curve divided by its follow-up
  time, or its change from a baseline), so that an ordinary test of one
  value per subject, such as
  [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  can follow: the summary-measures analysis of Matthews et al. (1990),
  the safest repeated-measures analysis for small studies. The result
  keeps the columns of `data` that have one value per subject, such as
  its group.

- New
  [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md):
  Lloyd-Price et al.’s (2019) dysbiosis score, each sample’s median (or,
  with `average = 'mean'`, mean) dissimilarity to the control samples
  (`groups` and `control`, such as
  `groups = 'diagnosis', control = 'nonIBD'`), leaving out the controls
  of its own subject (`subjects`), with the controls’ 90th percentile
  (`quantile`) as the cut-off above which a sample is dysbiotic. The
  scores are sample values (kinds `dysbiosis_score` and `alpha`), so
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  (with `(1 | subject)` over time) test them as they do alpha diversity,
  under its own name: their titles read “Kruskal-Wallis Test of
  Dysbiosis Score”, and
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  says “Dysbiosis Score was tested by …” (likewise for
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md)’s
  values, “Core Abundance”; the wording for diversity metrics is
  unchanged); attributes `cutoff` and `dysbiotic`;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a box
  per group with the cut-off. Read from the packed triangle of any
  `dist`, without the full matrix. Gevers et al.’s (2014) microbial
  dysbiosis index is
  [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md),
  as its help page shows.

- New [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md)
  and [`combat()`](https://cmmr.github.io/mieco/reference/combat.md)
  remove batch effects (study, sequencing run, extraction kit) from a
  table, keeping the effects of the covariates named in `formula`.
  [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md) ports
  MMUPHin’s `adjust_batch()` (Ma et al. 2022; MMUPHin 2.0.0, MIT):
  zero-inflated empirical Bayes adjustment of log relative abundances,
  re-closed to each sample’s total, with zeros left as zeros
  (`zero_inflation = FALSE` fits every value).
  [`combat()`](https://cmmr.github.io/mieco/reference/combat.md) ports
  sva 3.60.0’s `ComBat()` (Johnson et al. 2007; Artistic-2.0) for
  continuous values (or `norm = 'clr'` / `'log'`), with parametric or
  non-parametric priors, `mean_only` and `ref_batch`; its non-parametric
  priors are weighed on the log scale, so large batches don’t underflow
  to `NaN` as in sva. Both match their references to rounding (MMUPHin’s
  rounded counts exactly), in threaded C over a sparse table, the same
  for any `cpus`. `batch` can be a column of `data`. The result is the
  corrected table (dense, in the input’s orientation) of class
  `mieco_batch`, with the batch effects before and after shrinkage as
  attributes; [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws MMUPHin’s diagnostics (the shrinkage of the batch effects, and
  each feature’s batch means before and after).

- New
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)
  and [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md)
  correct batch effects in count tables, returning whole counts, and the
  new wrapper
  [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
  (with
  [`list_batch_corrections()`](https://cmmr.github.io/mieco/reference/batch_corrections.md)
  and
  [`match_batch_correction()`](https://cmmr.github.io/mieco/reference/batch_corrections.md))
  runs any of the four batch corrections by name.
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md)
  ports sva’s `ComBat_seq()` (Zhang et al. 2020; Artistic-2.0): negative
  binomial GLMs per feature with each batch’s Cox-Reid dispersions, and
  quantile matching to the batch-free distribution, with `shrink`,
  `shrink_disp` and `n_shrink_features`; the edgeR parts are mieco’s
  clean-room versions (`src/edger_glm.c`, which gains fits with a
  dispersion per observation). It matches sva 3.50.0 / edgeR 4.0.16
  counts exactly without covariates (estimates to 1e-10), and to edgeR’s
  convergence with them; its shrinkage weighs the other features on the
  log scale, so large batches still shrink. 3 to 5 times faster than sva
  on one thread.
  [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md) is a
  clean-room ConQuR (Ling et al. 2022; ConQuR 2.0 is GPL-3): a logistic
  model of presence and quantile regressions of the jittered non-zero
  counts, with the counts matched to the reference batch’s conditional
  distribution; every option of `ConQuR()` (logistic lasso, lasso and
  composite quantile regressions, simple matching, interpolation) and
  `ConQuR_libsize()` (`libsize = TRUE`), and
  [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md)
  for `Tune_ConQuR()`’s choice of reference batch and strategy per
  prevalence band. Its quantile regressions are exact simplex solutions
  (new `src/rq_simplex.c` and `src/cqr_simplex.c`); given ConQuR’s
  random draws it reproduces ConQuR’s counts except where quantreg’s
  solutions are not unique (0.2-2% of counts), 50 to 150 times faster.
  Jitter and folds come from `seed`, so results are the same for any
  `cpus`.

- New
  [`percentile_norm()`](https://cmmr.github.io/mieco/reference/percentile_norm.md)
  (also `batch_correct(method = 'percentile_norm')`) ports
  q2-perc-norm’s percentile normalization (Gibbons et al. 2018; BSD-3),
  the model-free batch correction for pooling case-control studies:
  within each batch, each feature’s relative abundance becomes its
  percentile among the batch’s controls (`groups` and `control`, as
  [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md)
  takes them; SciPy’s `percentileofscore(kind = 'mean')`), zeros first
  replaced by noise below the smallest non-zero value. Features need
  `min_prevalence` (0.3) in a batch’s controls or cases, and batches
  `min_controls` (10) controls; `NA` where a batch didn’t keep a
  feature. Given the same noise it matches q2-perc-norm exactly; the
  noise comes from `seed`, so results are the same for any `cpus`.
  Threaded C over a sparse table;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  [`plot_means()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)
  passes `formula` only to the methods that take one, and refuses it for
  `percentile_norm`.

- New
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  grows random forests (Breiman 2001) for classification (a factor,
  character or logical `y`) or regression (a numeric `y`), and gives
  q2-sample-classifier’s workflow (Bokulich et al. 2018):
  cross-validated predictions and class probabilities (stratified folds,
  or `folds`), accuracy (with q2’s baseline and ratio), ROC curves and
  AUC (with q2’s micro and macro averages), out-of-bag predictions and
  scores, and impurity and out-of-bag permutation importances. Vectors
  of `max_features` or `min_samples_leaf` make a grid, chosen inside
  each training set by out-of-bag error. The trees are an exact port of
  scikit-learn 1.9.1’s (BSD-3): given scikit-learn’s random draws, every
  node, importance and out-of-bag prediction matches, and q2’s
  cross-validated predictions, probabilities, importances and ROC curves
  match exactly. mieco draws from PCG, one stream per tree, so a forest
  is the same for any `cpus`; threaded C over sparse or dense tables
  (float32, as scikit-learn).
  [`predict()`](https://rdrr.io/r/stats/predict.html) matches new
  samples’ features by name, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  importances, ROC curves, confusion matrix, predicted against observed
  values, or the grid’s out-of-bag errors.

- New
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md):
  penalized log-contrast regression, the compositional lasso. They
  predict a measurement (gaussian) or one of two classes (binomial) from
  a feature table and pick out a signature: the features whose weighted
  log ratio predicts the outcome, with coefficients that sum to zero, so
  the fit doesn’t depend on each sample’s total.
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  ports zeroSum 2.0.7’s elastic net under the zero-sum constraint (MIT;
  Altenbuchinger et al. 2017): its coordinate descent over pairs of
  coefficients, lambda path and cross-validation, matching its
  coefficients to its convergence tolerance and its cost to about 1e-10,
  a little faster than zeroSum on one thread (gaussian fits use
  covariance updates).
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  fits coda4microbiome 0.2.4’s model (MIT; Calle et al. 2023), an
  elastic net on all pairwise log ratios with glmnet’s conventions
  (standardization, the path and its early stop, cv.glmnet’s AUC or MSE
  and the 1-SE rule), without forming the table of log ratios: it
  reproduces coda_glmnet()’s lambda path, choice, selected taxa and
  cross-validated AUC. Both take `l1_ratio` (the elastic-net mix),
  `given` covariates (fitted unpenalized, or as an offset), `n_folds` or
  `folds` (stratified by class for binomial), and thread over the folds,
  the same for any `cpus`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) scores new
  samples, and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws the signature (the coefficients, and the score by outcome), the
  coefficient path or the CV curve.

- New
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md):
  the lasso (by default), elastic net or ridge regression on log
  relative abundances (`norm = 'log'`), CLR values (the clr-lasso) or
  any other per-sample normalization, for a measurement or one of two
  classes: SIAMCAT’s default classifier (Wirbel et al. 2021), and the
  L1-regularized logistic regression of Topçuoğlu et al. (2020). It fits
  glmnet’s model (standardized by default) by glmnet’s algorithm as
  Friedman et al. (2010) describe it, written for mieco: coefficients
  match glmnet 5.2’s to about 1e-9 at a tight tolerance, the default
  path is glmnet’s, and fits are as fast as glmnet’s on one thread for
  gaussian `y` (binomial: about 1.5 times its CPU, at a tighter default
  tolerance) and faster with threads, the same for any `cpus`. `lambda`
  is chosen by cross-validation as in
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  whose settings, `given` covariates, folds,
  [`predict()`](https://rdrr.io/r/stats/predict.html) and plots it
  shares. With `norm = 'log'` and `pseudocount = 1e-6` on proportions it
  fits the model of SIAMCAT’s `normalize.features('log.std')` and
  `train.model('lasso')`.

- [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
  give precision-recall curves and their area, the average precision
  (AUPRC), beside the ROC curves and AUC: of the samples a classifier
  calls cases, how many are, the honest measure when classes are
  unbalanced (SIAMCAT reports both). The curve (`pr`) and the area
  (`auprc`, or `auprc_macro` and `auprc_micro` for more than two
  classes; `cv_auprc` and `cv_auprc_se` over the lasso models’ folds)
  are ports of scikit-learn 1.9.1’s `precision_recall_curve()` and
  `average_precision_score()` (BSD-3) and match them exactly, on the
  same cross-validated predictions as the AUC. New
  [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws the curves with each class’s prevalence, a random classifier’s
  precision. The docs say why PRROC’s areas (SIAMCAT’s) differ.

- New [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md):
  Moran’s I test of spatial autocorrelation, whether a variable (a
  taxon’s abundance, alpha diversity) is more alike at nearby sites,
  ported from PySAL esda 2.10.0’s `Moran` (BSD-3). `space` gives the
  sites’ positions as spatial weights (a matrix), geographic distances
  (a `dist`) or coordinates (both made into inverse-distance weights),
  and `style` row-standardises them (the default, as esda and spdep),
  makes them binary or variance-stabilising, or leaves them as given. It
  gives the expected value, the standard deviations and analytic
  p-values under normality and under randomisation, and a permutation
  test in threaded C over the packed weights, the same for any `cpus`. I
  and its moments match esda, spdep’s `moran.test()` and ape’s
  `Moran.I()` to about 1e-15, and the permuted statistics esda’s, given
  the same permutations.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  permutation distribution.

- New [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md):
  distance-based Moran’s eigenvector maps (dbMEM, formerly PCNM; Borcard
  & Legendre 2002, Dray et al. 2006), uncorrelated spatial variables
  from broad to fine scales, to use as explanatory variables in
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) or
  [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md).
  `space` gives the samples’ coordinates or geographic distances, as for
  [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md);
  `threshold` is the truncation distance (by default the longest edge of
  the minimum spanning tree), and `autocor` keeps the MEMs with positive
  (the default), negative, non-zero or any Moran’s I, as adespatial’s
  `MEM.autocor`. The MEMs, their eigenvalues and Moran’s I (attributes
  `values` and `moran_i`) match adespatial’s
  [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) to about
  1e-11 (up to sign), and its truncation vegan’s `pcnm()`. The
  eigenvectors come from a Householder reduction and the QL algorithm in
  threaded C, without the BLAS, the same for any `cpus`. The result is a
  matrix of class `mieco_dbmem`;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws each
  MEM’s Moran’s I, or maps MEMs over the samples’ coordinates.

- New
  [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md):
  distances between sampling sites from their longitudes and latitudes
  (longitude first, as geosphere and sf take them), as a `dist` that
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
  [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
  [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) and
  [`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) take:
  great-circle distances on a sphere by the haversine formula (the
  default; `radius` 6371.0088 km, the Earth’s mean radius, where
  geosphere and geodist use the equatorial 6378.137 km, which
  `radius = 6378.137` reproduces), or geodesic distances on the WGS84
  ellipsoid by Karney’s algorithm (`method = 'geodesic'`), with
  GeographicLib’s own C code (MIT), as `geosphere::distGeo()` and
  `geodist(measure = 'geodesic')`. In km (or `units = 'm'`), recorded as
  the attribute `units`, which arithmetic on the distances drops, with
  `radius` and `method`. The haversine is written without cancellation,
  so it keeps full precision from identical points to antipodes (where
  geosphere’s is off by up to 0.1 m). It matches geosphere’s and
  geodist’s haversine to about 1e-15 (relative) away from antipodes and
  a 200-bit evaluation to rounding everywhere, and the geodesic matches
  `distGeo()` and geodist bit for bit, or to a nanometre. Columns that
  look swapped (latitude first, by name or by value), values out of
  range, and projected coordinates are errors that say so; a site with a
  missing coordinate is left out with a warning
  ([`?mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)).
  Threaded C, the same for any `cpus`. The saline-lakes and elephant
  case studies use it in place of their base-R haversine helpers.

- New
  [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md):
  the distance-decay relationship (Nekola & White 1999), community
  similarity (`1 - d`) against the distances between samples in `space`
  (a `dist` such as
  [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md)‘s,
  coordinates, or one value per sample such as a time).
  `model = 'linear'` (with `log_space = TRUE` for log10 distance),
  `'exponential'` (with its halving distance) or `'power'`; the last two
  by least squares on the log similarities (`fit = 'ols'`) or as a
  Gaussian GLM with a log link (`fit = 'glm'`), the estimates of
  betapart’s `decay.model()`. The slope is tested by permuting the
  samples (within `strata`): for least squares the two-sided Mantel
  test, which equals refitting each permutation, and matches
  `vegan::mantel()` given the same permutations; for the GLM every
  permutation is refitted in threaded C. With `groups`, each group is
  fitted from its own pairs, and every pair of groups’ slopes is
  compared by Martín-Devasa et al.’s Z_dep over a site-block bootstrap,
  as betapart’s `zdep()` (its standard errors and Z agree with
  betapart’s within their sampling error), with `p_adjust`. A data frame
  of kind `distance_decay`, with parts `comparisons` and `pairs`;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  pairs and the fitted curves with
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  Distances that record their units, as
  [`geo_dist()`](https://cmmr.github.io/mieco/reference/geo_dist.md)’s
  do, keep them as the result’s `units`, which label the plot’s x axis
  (“Distance (km)”) and the printout. The same for any `cpus`.

- New
  [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md):
  phylogenetic signal in the taxa’s niche preferences, the check behind
  beta NTI and iCAMP (Stegen et al. 2012, 2013). Each taxon’s optimum
  for each environmental variable (columns of `data`, or those `formula`
  names) is its abundance-weighted mean over the samples; the Euclidean
  distances between the optima (on variables standardized over the
  samples, `scale = TRUE`) are tested against classes of patristic
  distance from `tree` (or `taxa_dm`) by a Mantel correlogram, 50
  classes by default, as papers use. Matches `vegan::mantel.correlog()`
  on `ape::cophenetic.phylo()` given the same permutations, and iCAMP’s
  overall niche differences on a rarefied table. The patristic distances
  come from the tree in constant time per pair, in threaded C, with no
  tips x tips matrix. A data frame of kind `phylo_signal` (a
  `mantel_correlogram`), with the optima
  (`as.data.frame(x, part = 'optima')`);
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it with
  [`plot_correlogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  The same for any `cpus`.

- New
  [`assoc_rmt()`](https://cmmr.github.io/mieco/reference/assoc_rmt.md):
  the random-matrix-theory (RMT) cutoff of an association network, as
  the MENA pipeline chooses it (Luo et al. 2007; Deng et al. 2012). The
  absolute associations are cut at each of `thresholds` (default 0.30 to
  0.99 by 0.01), and the nearest-neighbour spacings of the eigenvalues
  of what is left (outliers beyond Tukey’s fences left out, unfolded by
  a monotone cubic spline or, with `unfold = 'gaussian'`, a Gaussian
  kernel) are tested against the GOE’s Wigner surmise and the Poisson
  distribution by chi-square tests. The cutoff is the end of the
  transition: the first, once the GOE fit is rejected at `alpha` (0.01,
  MENA’s), at which the Poisson fit is not. A data frame of kind
  `assoc_rmt`, a row per cutoff, with the cutoff and where the
  transition starts as attributes;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  tests’ p-values against the cutoff
  ([`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
  and
  [`plot_histogram()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  the spacings with the two limits. `assoc_network(threshold = 'rmt')`
  builds the network at that cutoff and keeps the scan as its `rmt`
  attribute. Written from the papers; RMThreshold (GPL) run for its
  outputs only: the same eigenvalues, outliers and Gaussian-unfolded
  spacings (to about 1e-3). Threaded C, one cutoff per task, the same
  for any `cpus`.

- New
  [`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md):
  an association network’s modularity (of
  [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)’s
  greedy clusters), mean clustering coefficient, transitivity and
  average path length, unweighted, against `n_random`

  100. random networks: rewired with every feature’s degree kept
       (`model = 'rewire'`, Maslov & Sneppen 2002, MENA’s null, with
       `n_swaps` per edge and optionally `connected`) or Erdős-Rényi
       with as many features and edges (`'gnm'`). A data frame of kind
       `network_random`, a row per property with the random mean, sd,
       z-score and two-sided p-value, the small-world coefficient sigma
       (Humphries & Gurney 2008) as an attribute, and
       [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
       histograms. The generators are C ports of NetworkX’s
       `random_reference()` and `gnm_random_graph()` (BSD-3); over 1,000
       networks every property’s mean and sd agree with NetworkX’s
       within Monte Carlo error, and the observed values match igraph’s
       to rounding. Threaded C, one random stream per network, the same
       for any `cpus`.

- New
  [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md):
  the normalized and modified stochasticity ratios (NST, Ning et
  al. 2019; MST, Liang et al. 2020) and ST of each group of samples, as
  the NST package’s `tNST()`, from the observed similarities within the
  group (`metric = 'jaccard'`, Ruzicka with abundances, or `'bray'`)
  against those of null tables (`null_model` `'pf'`, `'pe'` or `'ff'`,
  NST’s codes, with or without abundances). With `compare = TRUE`, each
  group’s samples are bootstrapped and every pair of groups compared, as
  `nst.boot()` does, with `p_adjust`. Written from the paper and NST’s
  documentation and outputs (NST is GPL-2): given the same null tables
  it agrees with NST’s `cNST()` to 1e-15, and its null expectations and
  bootstrap with `tNST()`‘s and `nst.boot()`’s within their Monte Carlo
  error. A data frame of kind `stochasticity_ratio`, with parts `pairs`,
  `bootstrap` and `comparisons`;
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of the ratios and
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of the bootstrap values. Threaded C, the same for any `cpus`; ’pe’ is
  a new null model of the presence-absence models
  [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)
  uses.

- New
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md):
  co-inertia analysis of two tables of the same samples (Doledec &
  Chessel 1994; Dray et al. 2003), such as taxa and metabolites or a
  community and its environment, with the RV coefficient (Robert &
  Escoufier 1976) and its permutation test. Each table is analysed by
  `x_method` / `y_method`: `'pca'` (the default for a table or an
  ordination), `'pca_scaled'`, `'ca'` (whose sample weights the other
  table then takes) or `'pcoa'` (the default for a `dist` object).
  Written from the papers and ade4’s documentation and outputs (ade4 is
  GPL): its eigenvalues, scores (`lX`, `lY`), loadings (`c1`, `l1`),
  summary and RV coefficient agree with `ade4::coinertia()` to 1e-13 for
  PCA, scaled PCA, CA and weighted PCoA analyses; the RV coefficient
  with hoggorm’s `RVcoeff()` and FactoMineR’s `coeffRV()`, and two
  centred PCAs with scikit-learn’s `PLSSVD`. A list of kind `coinertia`,
  with ordinations `x_scores` and `y_scores` (biplots with their
  loadings), `x_loadings`, `y_loadings`, an `axes` table (covariances,
  correlations, inertia ratios), `rv`, and `test` (kind `rv_test`);
  parts `axes`, `x_scores`, `y_scores`, `x_loadings`, `y_loadings` and
  `test`.
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws each sample’s arrow from its place in `x` to its place in `y`,
  and
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  the test. The permutations run in threaded C, the same for any `cpus`.

- New [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md):
  iCAMP, community assembly by phylogenetic bin (Ning et al. 2020). The
  taxa are binned by the tree (cut at `max_distance`, bins of at least
  `min_bin_size` taxa, small ones merged with their nearest relatives:
  the bins of iCAMP’s `taxa.binphy.big()`), and within each bin and pair
  of samples beta MPD is tested against taxa shuffled within the bin and
  Bray-Curtis against null communities, by iCAMP’s confidence index
  (`index = 'confidence'`) or by beta NRI and RC bray (`'ses_rc'`); each
  bin’s process is weighted by its abundance in the pair, giving the
  relative importance of homogeneous and heterogeneous selection,
  homogenizing dispersal, dispersal limitation and drift in each pair,
  per group, and per bin. Matches iCAMP 1.9.1’s bins, observed values
  and weights exactly and its null values within Monte Carlo error, in
  threaded C (on a 10-sample, 40-taxon table, iCAMP’s `icamp.big()` took
  5 minutes for 200 draws,
  [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) under a
  second for 4,000). A list of kind `icamp` with parts `pairs`,
  `groups`, `bins`, `contributions` and `taxa`;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  processes’ importance per group with
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  and the bins with
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  The same for any `cpus`.

- New [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md):
  LEfSe, LDA effect size biomarker discovery (Segata et al. 2011),
  ported from LEfSe 1.1.2: a Kruskal-Wallis test of each feature, the
  pairwise Wilcoxon tests between subgroups (`subgroups`,
  `min_subgroup`, `same_subgroups`, `one_against_one`), and the
  bootstrapped LDA score, with each sample rescaled to `total` (counts
  per million by default). Given LEfSe’s own jitter and subsamples, the
  scores match LEfSe’s to rounding, more features than samples included;
  the tests match R’s
  [`kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html) and
  coin’s `wilcox_test()`. New `p_adjust` (default `'BH'`; LEfSe adjusts
  nothing, `'none'`). Threaded C over a sparse table, the bootstraps
  with one random stream each, so the same for any `cpus`.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws LEfSe’s
  bar chart of LDA scores. It joins
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
  (`"lefse"`, alias `"lefser"`) and
  [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  (zero replacements). The docs say why the plain tests are preferable.

- New
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md):
  indicator species analysis (Dufrene & Legendre

  1997. with group combinations, De Caceres et al.’s (2010) multilevel
        pattern analysis. Each feature’s association with every group
        and combination of groups (`min_order`, `max_order`,
        `combinations`, by name or id) by the group-equalized indicator
        value (`index = 'indval_g'`, the default), the plain one
        (`'indval'`, with its specificity `a` and fidelity `b`), or the
        point-biserial correlation (`'r'`, `'r_g'`, with `negative`
        associations), the best combination, and a permutation test of
        it against the largest value over the combinations (`strata`, or
        a supplied matrix). Matches indicspecies’ `multipatt()` and
        `strassoc()` and labdsv’s `indval()` to rounding, with identical
        p-values given the same permutations; ties between combinations
        go the same way every time (multipatt breaks them at random).
        New `p_adjust` (default `'BH'`; multipatt adjusts nothing,
        `'none'`). Threaded C over a sparse table, permutations in fixed
        blocks, so the same for any `cpus`.
        [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
        the indicators’ values as bars, or their groups’ means as a
        heatmap. It joins
        [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md)
        (`"indicator_species"`, aliases `"indval"` and `"multipatt"`).

- New `norm = 'log'`, wherever `norm` is offered (beta diversity
  metrics, [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
  …): the log of each sample’s proportions after adding `pseudocount`
  (log-TSS), with the same pseudocount rule as `'clr'`, of which it is a
  shift by one constant per sample.

- `rarefy(depth =)` now also takes one depth per sample (matched to the
  samples by name when named). `drop` and `warn` then compare each
  sample with its own depth. A single depth gives exactly the same
  results as before.

- New
  [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  and
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  rarefy a table many times (`times = 100` by default), compute any beta
  or alpha diversity metric from each rarefied table, and average the
  results: the mean (as `vegan::avgdist()` and mothur), the median, or
  for beta diversity the medoid (the matrix of the rarefaction closest
  to all the others, as in q2-boots). `sd = TRUE` adds each value’s
  standard deviation over the rarefactions. Iteration t is exactly
  `rarefy(counts, depth, seed = seed + t - 1)`, so results are
  reproducible and the same for any `cpus`; the mean needs memory for
  only a few distance matrices, and the median and medoid work through
  the pairs of samples in blocks. Titles say so: an ordination of the
  result is a “Principal Coordinates Analysis of Bray-Curtis
  Dissimilarity (rarefied 100×)”.

- New
  [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md):
  alpha diversity against sequencing depth, one row per sample, metric
  and depth, with
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Richness
  (`'observed'`) is computed exactly in closed form, as
  `vegan::rarefy()` and `rarecurve()` do (Hurlbert’s expected richness
  and Heck et al.’s standard deviation, without vegan’s rounding error);
  any other alpha metric, or several at once, by rarefying `times` times
  at each depth (as QIIME 2’s `alpha-rarefaction`, whose depth grid it
  uses), with the same seed at every depth, so that each rarefaction’s
  subsamples are nested. Every row also has the expected sample coverage
  (Chao & Jost 2012), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws depth,
  coverage-based or sample-completeness curves, by group, with a line at
  a planned rarefaction depth.

- New
  [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  and
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md):
  interpolated and extrapolated Hill numbers of orders 0, 1 and 2
  (richness, Shannon and Simpson diversity), as iNEXT’s `iNEXT()` and
  `estimateD()` give them (Chao et al. 2014).
  [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  gives each sample’s curves by depth and by sample coverage, from
  rarefaction below its size to extrapolation above it, its asymptotic
  estimates and its frequency counts, with bootstrap intervals and a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (size-based,
  completeness and coverage-based curves).
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  gives every sample’s Hill numbers at one common coverage (by default)
  or depth, as a matrix ready for testing. The estimates equal iNEXT
  3.0.2’s to rounding; the bootstrap runs in C, with one random stream
  per replicate, so results are the same for any `cpus`, and is a few
  hundred times faster than iNEXT per thread at microbiome depths. With
  `incidence = TRUE`, both do the same for incidence data (iNEXT’s
  `datatype = "incidence_raw"`): each group of samples (`groups`,
  `data`) is one assemblage and its samples the sampling units, for the
  gamma diversity of a body site, treatment arm or habitat compared at
  an equal number of samples or an equal coverage, with Chao2 and the
  incidence entropy and Simpson estimators as asymptotes and an
  independent-binomial bootstrap.

- New
  [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md):
  species accumulation curves, the number of features found as samples
  (not reads) are added, by each of `vegan::specaccum()`’s methods:
  `"exact"` (the expected curve over all orders of the samples, with
  vegan’s conditional or the unconditional standard deviation),
  `"random"`, `"collector"`, `"coleman"` and `"rarefaction"` (of the
  pooled reads), with `groups` for one curve per group and a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (curves with
  bands, or boxplots of the random orders). New
  [`species_pool()`](https://cmmr.github.io/mieco/reference/species_pool.md):
  the incidence-based estimates of total richness, Chao2 (with its
  log-linear interval), the first- and second-order jackknife, the
  bootstrap and ICE, with standard errors, for all samples or per group,
  as `vegan::specpool()`; and
  [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md):
  those estimates (or with `abundance = TRUE`, Chao1 and ACE of the
  pooled reads) as samples are added in random orders, with their
  envelopes and a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), as
  `vegan::poolaccum()` and `estaccumR()`. Every result equals vegan
  2.7-8’s to rounding (given vegan’s permutation matrix for the random
  orders), except the first jackknife’s standard error, where vegan
  subtracts `Q1 / N` and the jackknife’s variance has `Q1^2 / N`; the
  conditional standard deviation is found without forming pairs of
  features. Random orders run in C, one random stream per order, so
  results are the same for any `cpus`; on 400 samples of 5,000 features,
  everything runs in under 0.05 s, 100 to 10,000 times faster than
  vegan.

- New `alpha_test(x, test, groups, data, formula, ...)` tests alpha
  diversity values by name, as
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  tests distances: does a grouping, or a numeric variable, explain
  differences in alpha diversity? `x` is a vector of values (one
  metric), or a matrix or data frame with a column per metric, such as
  [`sapply()`](https://rdrr.io/r/base/lapply.html) over
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  or
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  builds, and every metric is tested separately.
  [`list_alpha_tests()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  and
  [`match_alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_tests.md)
  browse the tests:

  - [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
    Wilcoxon’s rank-sum test, with the Hodges-Lehmann estimate and its
    interval (`wilcox.test(conf.int = TRUE)`);
  - [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
    Welch’s or Student’s t-test, with Cohen’s d;
  - [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
    the Kruskal-Wallis test, with Dunn’s post-hoc tests
    (`pairwise = TRUE`, as FSA and scikit-posthocs) or QIIME 2’s
    Kruskal-Wallis test of each pair (`posthoc = 'kruskal'`);
  - [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
    linear models by sequential or marginal F-tests
    ([`anova()`](https://rdrr.io/r/stats/anova.html),
    [`drop1()`](https://rdrr.io/r/stats/add1.html)), the model’s F-test
    or each coefficient, and mixed models with a random intercept,
    `~ treatment + (1 | subject)`, for repeated measures, as lmerTest
    (REML, Satterthwaite’s degrees of freedom); `pairwise = TRUE`
    compares the levels of `groups` within the one model, as emmeans’
    [`pairs()`](https://rdrr.io/r/graphics/pairs.html). Natural splines
    fit smooth curves over time,
    `~ group * splines::ns(day, 3) + (1 | subject)`, with the results of
    [`lm()`](https://rdrr.io/r/stats/lm.html) and lmerTest for the same
    formula, and `by = 'joint'` asks whether the groups’ curves differ
    at all: one F-test of a term with every term that contains it
    ([`anova()`](https://rdrr.io/r/stats/anova.html) of the nested
    linear models; lmerTest’s `contest(joint = TRUE)` for mixed models),
    which keeps false positives near 5% with 6 subjects. Then, as
    emmeans: `at = c(7, 28)` compares the groups on chosen days (by
    default, where their difference changes with a variable, at its
    median), `trend = 'day'` compares their slopes (how fast diversity
    changes per day) instead of their levels, the `means` attribute
    gives each group’s model mean or slope (or one curve’s, without
    groups), the pairs gain a `cohen_d` column (the difference over the
    residual standard deviation), and `mu` and `alternative` test the
    coefficients, means and pairs against a value other than zero, one-
    or two-sided. Random slopes give each subject a line
    (`(day | subject)`, `(day || subject)` uncorrelated) or a curve
    (`(splines::ns(day, 2) | subject)`) of its own: lme4’s REML fit,
    with Kenward-Roger’s standard errors and degrees of freedom (as
    lmerTest’s `ddf = 'Kenward-Roger'`, pbkrtest and emmeans’ default),
    which keep the whole-curve test near 5% where Satterthwaite’s give
    8% to 9%; the subjects’ standard deviations and correlations are the
    `random_effects` attribute, with boundary (singular) fits flagged
    there rather than warned about. Fitted in C with the deviance’s
    exact gradient, in about half a millisecond per metric, they reach
    lme4’s deviance or a lower one (where lme4’s optimizer stops short);
  - [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md):
    Spearman’s or Pearson’s correlation test, as QIIME 2’s
    `alpha-correlation`. The two-group tests take `contrast` or
    `pairwise = TRUE`; pairs’ p-values are adjusted (`p_adjust`, Holm’s
    by default) within each metric. Results equal base R’s tests,
    lmerTest’s and emmeans’ to rounding, computed in parallel C (the
    same for any `cpus`), and
    [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
    boxplots of a metric by group with brackets labelled by the pairs’
    p-values, a forest plot of the pairs’ effects, or the values against
    a numeric variable.

- Power analysis: how many samples does a study need? Three new
  functions estimate power at each study size from a pilot study (or
  from an effect size), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  power curve with its confidence band:

  - [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
    draws studies of each size from a pilot distance matrix with known
    groups, without replacement (as scikit-bio’s `subsample_power()`) or
    with it (as micropower’s bootstrap), and runs a PERMANOVA on each
    with
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)’s
    own kernel (each study’s F and p-value are exactly
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)’s).
    It reports the pilot’s pseudo-F, R-squared and Kelly et al.’s
    omega-squared.
  - [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)
    plans for the alpha diversity tests: in closed form for the t-test
    and the one-way ANOVA, from Cohen’s d or f of a pilot (as Evident)
    or given, solving for the samples per group that reach a target
    `power`; or by resampling the pilot’s values for any of
    [`alpha_ttest()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and a one-way
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    each draw tested by the same C code as those tests.
  - [`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md)
    ports the HMP package’s Monte Carlo power of the generalized
    Wald-type test of mean compositions (La Rosa et al. 2012): studies
    simulated from a Dirichlet-multinomial for each group, with the
    pilot’s (or given) mean proportions and overdispersion. Each
    simulated study has a random number stream of its own, so results
    are identical for any `cpus`. Results equal
    [`power.t.test()`](https://rdrr.io/r/stats/power.t.test.html),
    [`power.anova.test()`](https://rdrr.io/r/stats/power.anova.test.html),
    Evident’s and HMP’s statistics to rounding; the simulated power
    agrees with scikit-bio’s, micropower’s and HMP’s within Monte Carlo
    error.

- New
  [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
  draws stacked bars of relative abundance, one per sample and never
  averaged, ordered so they can be read: samples by their Aitchison PCoA
  axis 1 (or a clustering, `clust` as in
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)),
  within panels by `groups`; the most abundant features on the baseline.
  With `feature_groups` (e.g. each genus’s phylum) it shades the bars
  hierarchically, after microshades (Dahl et al. 2022): one hue per
  group, shades for its top members, the group’s own “Other” lightest.
  The subtitle says how much “Other” holds. `heatmap = TRUE` adds the
  drawn features’ centred clr values below, aligned with the bars. It
  returns the drawn proportions, colours and sample order invisibly;
  sparse tables stay sparse.

- New
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md)
  draws the most abundant features (rows) across samples (columns), the
  second most common microbiome figure: percentages on a log10 scale by
  default, with zeros left blank (or `col_scale = "sqrt"` or
  `"linear"`), or the centred clr values (`norm = "clr"`). The features
  are the `n_features` (30) top-ranked by mean, median or maximum
  relative abundance or by prevalence (`rank`), or given by name. The
  samples are clustered by their community distances over all features,
  Bray-Curtis by default (`metric`, or any distance matrix such as
  UniFrac through `dm`), in the same order as `plot(beta_div(...))`; the
  features by the Euclidean distances of their drawn rows; with
  dendrograms. `groups` sorts the samples into panels (or averages them,
  `group_means = TRUE`, as ampvis2’s `group_by`), `annotations` adds
  colour bars of metadata above the columns and `feature_groups` one
  beside the rows, and `cell_values` and `other` print the values and
  add a row for the remaining features. It returns the drawn values,
  orders, colour scale and trees invisibly. Its orders equal pheatmap’s
  on the same distances and linkage, and ComplexHeatmap’s without
  dendrogram reordering.

- New
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
  draws three-part compositions in a ternary diagram, and returns the
  drawn coordinates invisibly. In samples mode (`parts`), each sample is
  a point at three features, or three sums of features (“phyla”; one
  part may be `NA`, for the rest). With `center = TRUE` the points are
  centred by perturbation (von Eynatten et al. 2002), and the gridlines
  become curves that still mark the original proportions.
  `ellipses = "confidence"` or `"prediction"` adds each group’s
  Hotelling region (F-based) from ilr coordinates, mapped back into the
  triangle. In features mode (`groups` with 3 levels), each feature is a
  point at its share of the three groups’ mean relative abundances,
  sized by abundance and coloured by the group that holds most of it.
  Sparse tables stay sparse.

- New
  [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md)
  gives Aitchison’s variation array, the standard first summary of a
  composition: for every pair of features, the variance of their log
  ratio (the same as
  [`vlr()`](https://cmmr.github.io/mieco/reference/vlr.md), above the
  diagonal) and its mean (row over column, below), with each feature’s
  clr variance and the total variance as attributes. It matches
  `compositions::variation()` and `mvar()`. `clust` orders the features
  by clustering the square roots of the variances, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws both
  triangles as heatmaps, with each feature’s share of the total variance
  beside its row.

- New
  [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md)
  groups the samples by which features are zero in them, as
  zCompositions’ `zPatterns()` does (same patterns and counts), and
  gives each feature’s proportion of zeros;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  most frequent patterns with bars of both. A look at the zeros before
  choosing a pseudocount or
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
  or testing
  [`structural_zeros()`](https://cmmr.github.io/mieco/reference/structural_zeros.md).
  Sparse tables stay sparse in both.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  ordination takes `scaling` and `links`, for compositional biplots
  (Aitchison & Greenacre 2002). For
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) and
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md):
  `scaling = 'form'` (the default, as before), `'covariance'` (samples
  of unit variance and features at the loadings times `sqrt(eig)`, so
  that in a clr PCA the rays’ lengths approximate the clr values’
  standard deviations), or `'contribution'` (Greenacre 2013: the unit
  loadings times a stated round number, with the features contributing
  more than average highlighted). In a covariance biplot,
  `links = c("a", "b", "c")` joins the features’ tips with dashed links
  labelled with their length, which approximates (from below) the
  standard deviation of their log ratio; drawing them warns when the
  plane explains under half the variance, or when the PCA is not of clr
  values. For [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md), `scaling = 1`,
  `2` (the default, as stored) or `3` draws `vegan`’s scalings, matching
  `vegan::scores(scaling =)`.
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md)’s result
  gains `norm` and `scale` attributes, which qualify its loadings.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  ordination outlines each group: `ellipses =` `"confidence"`
  (Hotelling’s region for the mean), `"prediction"`, `"data"` (most of
  the group’s samples, as `ggplot2::stat_ellipse(type = "norm")` and
  `car::dataEllipse()`), `"data_t"` (the robust version,
  `stat_ellipse()`‘s default), `"sd"`, `"se"` or `"ehull"` (as
  `vegan::ordiellipse()`), at `conf_level`; `hulls = TRUE` (convex
  hulls, as `vegan::ordihull()`); and `spiders = "centroid"` or
  `"median"` (as `vegan::ordispider()`, with exact spatial medians),
  with `fill` for translucent ellipses and hulls. They are drawn in the
  plotted `scaling`, match the references’ centres, covariances, areas
  and vertices to rounding, and on a one-axis strip chart become
  intervals beside each strip.
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md) and
  [`ca()`](https://cmmr.github.io/mieco/reference/ca.md) results gain
  the sites’ `weights`, which, as in `vegan`, weight the groups’ centres
  and covariances.
  [`plot_ternary()`](https://cmmr.github.io/mieco/reference/plot_ternary.md)
  takes the same kinds, `hulls`, `spiders` and `fill`, in ilr
  coordinates.

- [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) takes a
  new last argument, `coverage`, to rarefy each sample to the smallest
  depth whose expected coverage reaches it (coverage-based rarefaction,
  Chao & Jost 2012), instead of to one `depth`.

- Eleven new alpha diversity metrics, ported from scikit-bio’s
  `skbio.diversity.alpha` (which QIIME 2 runs) and matching it to
  rounding: Pielou’s evenness
  [`pielou()`](https://cmmr.github.io/mieco/reference/pielou.md) (QIIME
  2’s `evenness_vector`),
  [`heip()`](https://cmmr.github.io/mieco/reference/heip.md),
  [`simpson_evenness()`](https://cmmr.github.io/mieco/reference/simpson_evenness.md)
  and
  [`mcintosh_evenness()`](https://cmmr.github.io/mieco/reference/mcintosh_evenness.md);
  Good’s coverage
  [`goods_coverage()`](https://cmmr.github.io/mieco/reference/goods_coverage.md);
  the Hill numbers
  [`hill()`](https://cmmr.github.io/mieco/reference/hill.md) and the
  Rényi and Tsallis entropies
  [`renyi()`](https://cmmr.github.io/mieco/reference/renyi.md) and
  [`tsallis()`](https://cmmr.github.io/mieco/reference/tsallis.md), of
  order `q` (default 2, as scikit-bio; `Inf` allowed); and Simpson’s and
  Strong’s dominance indices
  [`dominance()`](https://cmmr.github.io/mieco/reference/dominance.md)
  and [`strong()`](https://cmmr.github.io/mieco/reference/strong.md) and
  the Gini index
  [`gini()`](https://cmmr.github.io/mieco/reference/gini.md). All run
  through
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
  which also accepts scikit-bio’s names (`'pielou_e'`, `'simpson_d'`,
  `'observed_features'`, `'enspie'`, …).

- [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  and
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  take the new `q` and `bias_corrected` arguments, before `cpus`.

- **Changed results:**
  [`chao1()`](https://cmmr.github.io/mieco/reference/chao1.md) is now
  the bias-corrected estimator, `S + F1 (F1 - 1) / (2 (F2 + 1))`, by
  default, as scikit-bio and QIIME 2: it is never `Inf` or `NaN`.
  `chao1(bias_corrected = FALSE)` gives the classic `S + F1^2 / (2 F2)`
  when a sample has singletons and doubletons, and the bias-corrected
  value otherwise, as scikit-bio.

- **Changed matching:** `alpha_div(x, 'gini')` is now the new Gini
  index; it used to match the Gini-Simpson index, which is `'simpson'`.
  Some short prefixes that matched one metric now match several, and
  give an error listing them (e.g. `'mc'`: `mcintosh` and
  `mcintosh_evenness`).

- Documentation:
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
  and
  [`robust_aitchison()`](https://cmmr.github.io/mieco/reference/robust_aitchison.md)
  discuss sequencing depth (Schloss 2026) and show how to check an
  ordination against library size and a rarefied analysis;
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  recommends a `scale_sd` sensitivity check;
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
  [`alr()`](https://cmmr.github.io/mieco/reference/alr.md),
  [`ilr()`](https://cmmr.github.io/mieco/reference/ilr.md) and
  [`philr()`](https://cmmr.github.io/mieco/reference/philr.md) note that
  log-ratio transforms don’t improve machine learning;
  [`qmp_scale()`](https://cmmr.github.io/mieco/reference/qmp.md)
  explains predicted loads. The reference to Nixon et al. (2025) now has
  the published title.

- [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc_pairwise()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  and
  [`ancombc_dunnett()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  results gain a `log_base` attribute (`exp(1)`: their `log_fc` is a
  natural log), and
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  results one of `2` (`log2_fc`), as
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  results have. Their plots label log fold changes from it.

- The plots of differential-abundance results take `type`: besides the
  volcano plot (the default), `"effect"`, each feature’s difference
  against its dispersion within the groups, with lines where the two are
  equal (Gloor et al. 2016; ALDEx2’s `"MW"` plot); `"ma"`, against its
  mean abundance (ALDEx2’s `"MA"`); and `"forest"`, the effects and
  intervals of the `n_features` most significant features. For
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  (all four types) and
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  (volcano and MA). The effect plot of a model result needs a two-level
  comparison (a covariate coded 0/1). Titles name the plot and the
  method (“Effect plot of ANCOM-BC2”), and subtitles the comparison.
  `type` is the second argument of the
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  and
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  methods, before `labels`, and the third of the
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  ones, after `covariate`.

- [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  results gain three columns, for these plots: `pooled_sd`, the pooled
  within-group standard deviation, `mean`, the mean clr abundance (both
  averaged over the draws, in log2 units), and `effect`, each draw’s
  difference over its pooled standard deviation, averaged (Cohen’s d).
  `pooled_sd` and `effect` are ALDEx3’s `aldex.effect()` statistics and
  match them for the same draws.
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  results gain `resid_sd` and `mean` attributes (each feature’s residual
  standard deviation and mean clr), and
  [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
  results a `mean` column, as
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)’s.

- [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) of a
  slam `simple_triplet_matrix` now draws exactly the same observations
  as the same table in any other class, for the same `seed`. Before,
  slam’s samples were seeded by their 1-based positions, so its draws
  differed from those of a `matrix` or `dgCMatrix`. Rarefying slam input
  therefore gives different (equally random) results than before.

- New
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)
  returns a count table after any of the transformations that
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) and
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) apply
  with their `norm` argument (`'percent'`, `'chord'`, `'hellinger'`,
  `'binary'`, `'clr'`, `'rclr'`), with exactly the values they use. It
  keeps the table’s orientation, dimnames and form: sparse Matrix and
  slam input stays sparse. `norm = 'clr'` gives a dense matrix, since
  every zero gets a value; the functions with a `norm` argument avoid
  that copy.

- New `norm = 'hellinger'` option, wherever `norm` is offered (beta
  diversity metrics,
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md),
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) and
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)):
  the square root of each sample’s relative abundances. Euclidean
  distances of the result are Hellinger distances, and
  `pca(counts, norm = 'hellinger')` is the usual Hellinger PCA. Negative
  values are an error.

- [`simper()`](https://cmmr.github.io/mieco/reference/simper.md) and
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md) now name
  `counts`, not `dm`, when `groups`, `strata` or the rows of `data`
  don’t match the number of samples.

- Method names are matched more reliably by
  [`match_metric()`](https://cmmr.github.io/mieco/reference/metrics.md),
  [`match_dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ords.md),
  [`match_dist_test()`](https://cmmr.github.io/mieco/reference/dist_tests.md)
  and
  [`match_count_ord()`](https://cmmr.github.io/mieco/reference/count_ords.md),
  and so by
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md),
  [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  and
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md):
  a name that is exactly a method’s ID or alias, in any case, now
  selects it even when it also begins another method’s name. For
  example, `"Jensen"` selects `jensen` rather than stopping as ambiguous
  with `jsd` (Jensen-Shannon divergence), and `dist_ord(dm, "Mantel")`
  now says to use
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md).

- New [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) runs a
  principal component analysis of a count table, after any of
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)‘s
  normalizations (e.g. `norm = 'clr'` for an Aitchison PCA), optionally
  scaling features to unit variance (`scale = TRUE`). It gives the same
  scores, loadings, and variances as
  [`prcomp()`](https://rdrr.io/r/stats/prcomp.html) on the normalized
  table (up to each axis’s sign), but computes only the first few axes,
  in parallel C, straight from sparse input without making it dense. Its
  scores equal
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md)’s on the
  matching Euclidean or Aitchison distances; its `loadings` attribute
  holds the features’ weights. Results are identical for any number of
  `cpus`.

- New [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) runs a
  robust Aitchison PCA (Martino et al. 2019) straight from a count
  table: a robust centered log-ratio transform that treats zeros as
  missing, OptSpace matrix completion, and a PCA of the completed
  matrix. It returns sample scores, feature loadings, and the fit’s
  progress in the shared ordination format (with `eig` as variances, on
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md)’s scale), and
  optionally gemelli’s distances between samples as a `dist` object
  (`distances = TRUE`). A C port of `gemelli`’s
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md), it gives
  the same results to within rounding error, but works only with the
  non-zero counts, so sparse tables stay sparse and nothing of size
  samples by features is formed. It takes every count-table class that
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md) takes, and
  its results are identical for any number of `cpus`.

- New
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md)
  runs a phylogenetic robust Aitchison PCA (Martino et al. 2022),
  gemelli’s `phylogenetic_rpca()`:
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) of a table
  expanded to every node of a tree, each node holding the counts of the
  tips below it weighted by its branch length, so that loadings describe
  clades as well as tips. It cuts the tree down to the tips with counts
  as gemelli does (with its `min_depth` filter), returns the tree it
  used with the nodes named as gemelli names them, and optionally the
  node counts (`node_counts = TRUE`). A C port of gemelli 0.0.13 (with
  the tree code of scikit-bio and iow it calls), it gives gemelli’s
  results to within rounding error; the node counts are summed in
  parallel from each sample’s non-zero tips, without a dense table. It
  joins
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  (`count_ord(counts, "rpca_phylo", tree = tree)`), and its results are
  identical for any number of `cpus`.

- New
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  tests whether the means of ordered groups (doses, stages) rise, fall,
  peak at a known or unknown level, or lie at or above a control: the
  order-restricted trend tests of CLME (Farnan et al. 2014; Jelsema &
  Peddada 2016), with covariates, a random intercept, residual variances
  per level, and residual-bootstrap p-values, global and for each
  constraint. Also `alpha_test(x, 'clme', ...)`. Written from the papers
  and CLME 2.0-13’s outputs. It differs from CLME on purpose in three
  ways: Williams’ statistic is the default, because CLME’s own
  (`statistic = 'lrt'`) does not hold its false positive rate; fits are
  run to convergence, where CLME’s stopping rule can end them after one
  step when a coefficient is negative (CLME run to convergence gives the
  same numbers); and p = 1, not rounding noise, when the data contradict
  the pattern everywhere.

- [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  refuses random slopes written in a formula for the methods that take a
  random intercept only
  ([`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)),
  as the methods themselves do; it already refused them in a formula
  given as parts.

- The schema’s data conditions gain `ordered` (numeric, or a factor),
  which
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  needs, and the column summaries of
  [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
  say whether a categorical column is a `factor`.

- [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
  reads
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
  `lrt` column (`statistic = 'lrt'`) as the statistic, which was `NA`.

- New
  [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)
  runs Joint-RPCA (Cordazzo Vargas et al. 2026), gemelli’s
  `joint_rpca()`: several tables of the same samples (16S, metagenomics,
  metabolomics, …) ordinated together by one robust Aitchison PCA model
  with shared sample factors and a feature factor per table, zeros
  missing. Held-out test samples (given, or chosen as gemelli chooses
  them, spread along the first axis of
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) of the
  first table) give the cross-validated reconstruction error after each
  iteration (attribute `cv_error`, drawn by
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  and `as.data.frame(x, part = "cv_error")`), and are then projected
  onto the axes. The loadings of all the tables are stacked, with an
  attribute naming each one’s table; the scatter plot draws their arrows
  with a line type per table and the test samples as triangles. With one
  table it is gemelli’s `rpca_with_cv()`. A C port on
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md)’s OptSpace
  code, it matches gemelli 0.0.13 to about 1e-15, and its results are
  identical for any number of `cpus`.

- New [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) runs
  compositional tensor factorization (CTF; Martino et al. 2021),
  gemelli’s [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md),
  for repeated measures: the samples arranged as subjects x features x
  states (time points or conditions), robust-clr transformed and
  factorized with zeros and missing samples treated as missing values.
  It returns a subject biplot (rows are subjects, with feature
  loadings), the state loadings, each sample’s trajectory
  (`plot(x, type = "curve")` draws each subject’s over the states,
  coloured by groups given per subject or per sample), the feature
  trajectories, distances between samples and the factorization itself;
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) has the
  parts `state_loadings`, `trajectories` and `feature_trajectories`. A C
  port that never forms the tensor, it matches gemelli 0.0.13 to about
  1e-14 (its random starts come from numpy’s Mersenne Twister, as
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)’s
  parity mode), and its results are identical for any number of `cpus`.
  It corrects gemelli’s subject and feature labels in the biplot, the
  pairing of its eigenvalues with the components, its proportion
  explained, the order of its state loadings, its averaging of repeated
  samples, and its failure when a filter removes a sample (see
  “Differences from gemelli” in
  [`?ctf`](https://cmmr.github.io/mieco/reference/ctf.md)).

- New [`philr()`](https://cmmr.github.io/mieco/reference/philr.md)
  computes the phylogenetic isometric log-ratio transform (PhILR;
  Silverman et al. 2017): one balance per internal node of a tree,
  between its two child clades, with philr’s part weights (`'uniform'`,
  `'gm.counts'`, `'enorm'`, `'anorm'` and their products with
  `'gm.counts'`, or a vector) and ILR weights (`'uniform'`, `'blw'`,
  `'blw.sqrt'`, `'mean.descendants'`, or a vector). Written from the
  paper and checked against philr 1.28.0’s outputs, it gives philr’s
  coordinates, in philr’s orientation and order, to within 1e-14 for
  every weighting. Tips that aren’t features are pruned from the tree,
  and polytomies (and an unrooted tree’s root) are resolved with
  zero-length branches as `ape::multi2di(random = FALSE)` does, with a
  warning; the tree used is returned. Each sample costs O(D), summing
  over clades from the tips up, with no basis matrix: 2,000 samples by
  5,000 taxa (sparse) take 0.2 seconds, where philr takes 160. Results
  are identical for any number of `cpus`. New
  [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md),
  a phylogenetic beta metric in
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)
  (`beta_div(x, "philr", tree = tree)`), is the Euclidean distance
  between PhILR coordinates with the paper’s weights
  (`'enorm.x.gm.counts'` and `'blw.sqrt'`); with uniform weights, PhILR
  distances are Aitchison distances.

- New [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md) runs
  a double principal coordinate analysis (DPCoA; Pavoine, Dufour &
  Chessel 2004), ade4’s
  [`dpcoa()`](https://cmmr.github.io/mieco/reference/dpcoa.md) and
  phyloseq’s `ordinate(method = "DPCoA")`: samples and taxa in one
  space, the taxa placed by the square roots of their distances along a
  tree (or by any Euclidean dissimilarity among them, `taxa_dm`), each
  sample at the abundance-weighted centre of its taxa. It returns the
  sample coordinates, the taxa’s on the same axes (`taxa`), and each
  sample’s Rao quadratic entropy (`rao`). Written from the paper and
  checked against ade4 1.7-24’s and phyloseq 1.46.0’s outputs, it
  matches them to within 1e-12. With a tree, no taxa-by-taxa matrix is
  formed: block Lanczos runs on products computed from the sparse table
  with sums up and down the tree, so each costs time proportional to the
  non-zero counts plus the tree’s size (300 samples by 1,000 taxa: 0.02
  seconds, where ade4 takes 250; 5,000 by 20,000, sparse: 0.5 seconds).
  Tips that aren’t taxa are dropped, and polytomies and unrooted trees
  are accepted as they are (they don’t change path lengths). Taxa absent
  from every sample, which ade4 refuses, are kept with weight 0 and
  placed on the axes. It joins
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
  (`count_ord(counts, "dpcoa", tree = tree)`), and its results are
  identical for any number of `cpus`.

- New
  [`blas_threads()`](https://cmmr.github.io/mieco/reference/blas_threads.md)
  gets or sets how many threads R’s BLAS/LAPACK library uses, while R is
  running. It works with OpenBLAS, Intel MKL, BLIS, and FlexiBLAS,
  returns `NA` where the count can’t be read (e.g. R’s reference BLAS or
  Apple’s Accelerate), and never raises an error, warning, or message.
  Setting is limited to what is safe: the count is never raised above
  the library’s own, and OpenMP’s thread count is left as it is. No
  other mieco function calls it.

- Sparse counts with samples in rows (a `dgCMatrix` with `margin = 1`),
  or as triplets (`dgTMatrix`, slam’s `simple_triplet_matrix`), are now
  imported with counting sorts in linear time, instead of a quicksort: 4
  s became 0.06 s for a 5000 x 4000 `dgCMatrix` with 2.5 million
  non-zero values, and 26 s became 0.3 s for 9.4 million. Every alpha
  and beta diversity function benefits, and results are unchanged.
  Out-of-range indices in these inputs are now an error.

- Sparse counts: explicitly stored zeros are now ignored, and repeated
  entries of a `dgTMatrix` summed, as the Matrix package defines them,
  so every function gives the same results as for the dense matrix
  (before, `norm = 'binary'` counted a stored zero as present).
  Malformed sparse objects (wrong index types or lengths, bad column
  pointers) are now an error rather than read out of bounds, and tables
  with more than ~268 million non-zero values no longer overflow an
  internal size.

- Threads now come from a pool that lasts the whole session, and jobs
  are shared out to whichever threads are free. On a machine busy with
  other processes, multithreaded calls are no longer much slower than
  single-threaded ones
  ([`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) of 2,000
  samples: 0.8 s with 6 threads, where restarting threads for every step
  took 16 s), and small jobs no longer start threads at all. Results are
  unchanged, and still the same for any `cpus`.

- [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md) no
  longer uses the parallelly package, and mieco no longer imports
  parallel. It reads the process’s CPU affinity, cgroup CPU quota (or
  Windows job object CPU cap) and core counts from the operating system,
  and follows the same job schedulers (Slurm, PBS, LSF, SGE, PJM,
  HTCondor), options, environment variables and
  `parallelly.availableCores.*` settings as
  `parallelly::availableCores()`, giving the same counts, in about 25
  microseconds rather than a few milliseconds. In a worker process (one
  forked by `mclapply()` and the like, or a worker of a socket cluster,
  mirai or clustermq), it returns 1. `options(mieco.cpus = n)` or
  `R_MIECO_CPUS` caps mieco’s threads.

- Every function’s `cpus` is now capped at the cores the process may
  use: its affinity, quota, scheduler allocation, `R CMD check`’s limit
  of 2 and `mieco.cpus`. Settings such as `mc.cores` only lower the
  default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), so
  that more threads can still be asked for, e.g. in a worker. Asking for
  more threads than the cap costs nothing; results are the same for any
  `cpus`.

- Fixed `NA` in an integer or logical count table being read as
  -2147483648: every alpha and beta diversity function now treats it as
  `NA`, as it does in a double table. Before,
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md) returned -1
  for every pair with that sample.

- Fixed the `pairs` argument of the beta diversity functions, which
  counted the columns of `counts` as samples even when samples are rows
  (`margin = 1`, the default). Out-of-range pairs could crash R, and a
  table with one feature was rejected as having fewer than two samples.

- Fixed [`faith()`](https://cmmr.github.io/mieco/reference/faith.md),
  the UniFrac family and every other function taking a `tree`, which
  failed when samples were columns (`margin = 2`) and the tree had tips
  that were not in the table.

- The second table of
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
  [`halla()`](https://cmmr.github.io/mieco/reference/halla.md) and
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
  `y`:
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
  takes `data`, and `y` as the names of its columns, as the other two do
  (`data` is its third argument, before `x_method`); all three take an
  rbiom, phyloseq or SummarizedExperiment object, or any other table `x`
  may be, as `y`.
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  describes `y` as columns of `data` (type `"columns"`, no longer
  `r_only`), so
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  check the columns named and say when `y` is missing. Their `supplies`
  may name any argument the caller gives the function itself, such as a
  `y` that is a table.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of a
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
  or
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
  result has an ordination plot’s arguments by name (`groups`,
  `ellipses`, `hulls`, `spiders`, …, and `target = FALSE` to leave out
  the arrows), and
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  lists them, so that a form can offer colouring by group. It also lists
  the `groups`, `data`, `axes`, `legend` and `col` of
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  for [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md)’s
  trajectories.

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
  the `group` of
  [`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md)
  results says where its choices are, `choices_in` with the new
  `choices_part` (the `group` column of the `bins` part); `metric` of
  the plots of
  [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
  and
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  has its `choices_in` too.

- [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)’s
  messages about its tests of variability say what is missing in words
  that also suit a form, and name the argument to change (`phi_formula`,
  or the plot’s `model`);
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  refuses `variability = TRUE` with `phi_formula = "~ 1"` before the
  call.

- Forest plots of differential abundance results are fitted to the
  intervals that can be read: one more than 20 times as wide as the
  median one (a nearly flat fit of
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)’s
  over-dispersion can have a standard error of 1e5) is cut off with
  arrows, and the caption names its feature.

- [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) stop
  with a clear error when no feature of the table that the biases are
  estimated from (`counts`, or `bias_counts`) varies among samples that
  are alike in the model, where every estimate was NaN with a standard
  error of 0.

- [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md):
  a metric without values in one of only two groups no longer stops the
  call with mgcv’s “contrasts can be applied only to factors with 2 or
  more levels”: as with three groups, the rest is fitted, what depends
  on the missing group is `NaN` (its coefficients and smooths have rows
  now, as
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
  do), and one warning names the metric and the group.

- [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md),
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) and
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  record how each of their tables was prepared: the history has the
  `tables`’ names, and each table’s own history in `inputs`.
  [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  names the tables and says which of them each earlier step (rarefying,
  summing to a rank, transforming) prepared.

- [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)
  gains `shared_names`: feature names that several tables have are an
  error (`"error"`, the default, as before), or take their table’s name
  (`"suffix"`: `"Prevotella:taxa"`).

- `alpha_clme(var_equal = FALSE)` in very small designs with many
  covariates, where the covariates can fit a level’s few samples
  exactly: two faults of rounding are fixed. The fits no longer run on
  to their cap of 5,000 steps (18 samples in 6 levels with 4 covariates
  took a minute per metric, now 2 seconds); and the bootstrap samples
  whose fit was given up (half of them, in such designs) are fitted,
  where they counted as below the observed statistic, so that p-values
  were too small. Other designs’ results are unchanged. The help page
  says which designs are slow, and why.

- TMM factors
  ([`size_factors()`](https://cmmr.github.io/mieco/reference/size_factors.md),
  `norm = "tmm"`,
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md))
  are the same on every platform: which of the features with equal
  ratios of counts are trimmed turned on the last bit of the maths
  library’s [`log2()`](https://rdrr.io/r/base/Log.html), moving a factor
  by up to about 1e-3 in tables of small counts. mieco’s own logarithm
  gives the bits that edgeR gets on Linux. Of two samples, the first is
  always the reference.

- [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md)
  select nothing at the largest `lambda`: there the largest gradient is
  at the threshold but for rounding, which could give a feature a
  coefficient of 1e-17, `selected`, and the constant fit an R-squared of
  rounding noise, on some platforms and not others.

- [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)’s
  default grid of detection limits ends exactly at the largest relative
  abundance, so that the feature with it is counted there on every
  platform (`10 ^ log10(x)` can miss `x` by a rounding).

- [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  gains `plots`, which permutes whole subjects (or cages, ponds, …) in
  place of samples, as permute’s
  `how(plots = Plots(strata = subject, type = "free"), within = Within(type = "none"))`:
  the test for a variable that is the same in all of a subject’s
  samples, such as its treatment. Permuting the samples themselves finds
  differences that are not there (9 times in 10, with 5 samples of each
  of 20 subjects), and `strata` can’t test such a variable. Subjects
  with different numbers of samples are exchanged with those of as many,
  with a warning.
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  passes it on.

- [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md):
  a bootstrap p-value of 0 means below 1 / `n_bootstraps`, and is shown
  so: [`print()`](https://rdrr.io/r/base/print.html) gives `<0.001`, the
  plot’s subtitle `p < 0.001` (with 100 samples, `p < 0.01`: it said
  `p < 0.001` whatever their number), and its line is solid only where
  the adjusted bound is 0.05 or less. The number itself is unchanged.
  The attribute `p_value_bound` has the bound, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) a
  column of it.

- [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  quotes the names of
  [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)’s
  and [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md)’s
  tables, which can hold commas and full stops, and says the order of
  the levels that
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  tested.

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the features’ names stay inside the plot and clear of each other. They
  were centred over their bars, so that long ones ran off the figure’s
  edge; a name longer than the room beside its bar is now cut short with
  “…”.

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md):

  - `returns$parts` lists the tables that the function’s own results can
    have, not those of every result of their kind: a
    [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) no longer
    lists [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md)’s
    trajectories.
  - [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md)’s
    `n_neighbors` must be more than its `perplexity`, and
    [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)’s
    `nodes`, now of type `"levels"`, are levels of the ordered variable,
    for the `patterns` that have a node: refused before the call, as the
    functions do. New conditions say so: `some` and `none`, of an
    argument of several values, and `above`, of a number and another
    argument’s.
  - [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)’s
    `scaling` lists the six methods it is for, and its `target`
    `procrustes`, whose arrows can then be left out.
  - Messages speak of the metadata, not of `data`, and say what else a
    value may be (“It may also be TRUE or FALSE.”) only for what a form
    can give.

- Errors that only the data can cause (a batch of one sample, a random
  intercept with as many values as there are samples, folds that leave
  no samples to train on, a source called “Unknown”, …) name the
  argument to change in `arg`: some 160 of them did not. An ordination
  with fewer axes than asked for says “`n_axes` reduced from 5 to 1: the
  other axes show no variation”, in place of “only 1 of the first 5
  eigenvalues are \> 0”; the same goes for the components of
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
  [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md) and
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md).

- **`split`**, to run an analysis separately within each level of a
  column of the sample metadata (each body site, each sex, each time
  point) and see the results side by side. It starts with the tests of
  alpha diversity:
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)
  and each test it runs.

  - `alpha_kruskal(adiv, 'diet', meta, split = 'Body Site')` returns one
    result, of the same kind as without `split`: every table has the
    split column first, and a last column, `reason`, says why a level
    couldn’t be tested (its row is `NA`). `split_level(res, 'gut')`
    gives one level’s ordinary result.
  - P-values are adjusted by `p_adjust` over all the levels, within each
    metric; `split_adjust = 'level'` adjusts within each level alone.
    [`alpha_cor()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    has gained `p_adjust` for it.
  - [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draw a panel per level, with shared axes and one title, legend and
    caption;
    [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draws the pairs of each level under its name. `panels`, `max_panels`
    and `shared_axes` choose what is drawn. A plot that can’t show the
    levels is an error that says which can.
  - [`print()`](https://rdrr.io/r/base/print.html) names the model that
    tests whether an effect differs between the levels, which separate
    tests don’t. `split` is not `strata`: see
    [`?mieco_split`](https://cmmr.github.io/mieco/reference/mieco_split.md).
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    says which functions take `split`, and how each plot shows its
    levels.
  - `as.data.frame(x, part = )` gives the other tables of
    [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
    results (`"pairwise"`, `"means"`, …).

- **`split` on the tests of distances**:
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md)
  and each test it runs
  ([`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md),
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md),
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)),
  each level’s on its own samples’ distances.

  - The result is a data frame with a row per level: the statistic, the
    effect size where that is another number (`r_squared` for
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)),
    the p-value, and that adjusted over the levels.
    `as.data.frame(x, part = )` gives the terms and the pairs of all
    levels, each their own family. `strata` and `plots` work within each
    level.
  - Its plot,
    [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
    is one chart with a row per level: the effect size, the range of 95%
    of its permutations behind it, the number of samples and the
    adjusted p-value.
    [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draw panels.
  - With too few permutations for any adjusted p-value to reach 0.05, a
    warning says how many are needed.
  - [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
    [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) and
    [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)
    have gained `p_adjust`, for `split` alone.
    `as.data.frame(x, part = 'kernels')` gives
    [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md)’s
    table of distance matrices.

- **`split` on differential abundance**:
  [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) and
  every method it runs.

  - One table with the features of every level, their p-values adjusted
    over all of them for each coefficient, or within each level
    (`split_adjust = 'level'`):
    [`?mieco_split`](https://cmmr.github.io/mieco/reference/mieco_split.md)
    says what each choice answers. Decisions that are more than an
    adjusted p-value
    ([`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)’s
    interval,
    [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)’s
    two models,
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)’s
    sensitivity analysis) are made again from the pooled p-values;
    [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md) decides
    within each level, and
    [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)’s
    and [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md)’s
    `reject` is each level’s own.
  - A feature that a level has no counts of is left out of its analysis,
    and has a row with the `reason`.
  - [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draw a panel per level.
  - A warning says when a level’s coefficients have another reference
    group, or a test of two groups compares others, than in the other
    levels.
  - [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md)
    takes a split result. `as.data.frame(x, part = )` gives the other
    tables of
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)
    (`"pairwise"`, `"means"`),
    [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
    [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
    and [`edger()`](https://cmmr.github.io/mieco/reference/edger.md)
    (`"f_test"`) and
    [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    (`"lr_test"`).

- **`split` for ordinations and composition plots.**

  - [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
    [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md)
    and each of their methods take `split`:
    `pcoa(dm, data = meta, split = 'Body Site')` ordinates each site’s
    samples on their own and returns one table of scores, with the axes,
    loadings, constraints and fit of every level as its other parts. The
    methods without a model of the samples have gained `data` for it,
    and [`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
    whose test’s p-values are adjusted over the levels, `p_adjust` and
    `split_adjust`.
  - [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draws a panel per level, each with its own axes and percentages,
    every group in one colour throughout, and one legend.
  - [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
    [`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
    and
    [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
    of a split ordination fit each level’s variables or features to its
    own axes.
    [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draw them in panels, or over the ordination’s with `add = TRUE`.
  - `plot_composition(split = )` draws a panel per level, with the
    features, colours, order of the samples and legend chosen once from
    all of them.
  - `as.data.frame(ord, part = 'fit')` is new: an ordination’s stress,
    R-squared, or
    [`capda()`](https://cmmr.github.io/mieco/reference/capda.md)’s test,
    as one row.
  - In the panels of a level that has no result, a colon follows “Not
    tested”. Arguments given by position to the plot of a split result
    (`plot_box(res, 'observed')`) are no longer lost.
  - A model whose variable has one category only
    ([`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md),
    [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
    …) says so, in place of R’s error about contrasts.

- **`split` for the rest: curves, ecology models, source tracking,
  forests.**

  - Curves:
    [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md),
    [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md),
    [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md),
    [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md),
    [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
    [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
    [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)
    and
    [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md).
    Correlograms:
    [`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md)
    and
    [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md),
    whose progressive adjustment stays within each level. Models of
    features and samples:
    [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md),
    [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md),
    [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md),
    [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md),
    [`beta_partition()`](https://cmmr.github.io/mieco/reference/beta_partition.md),
    [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md),
    [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md),
    [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md),
    [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    and [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md).
    Sources:
    [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md)
    and [`feast()`](https://cmmr.github.io/mieco/reference/feast.md),
    each level’s sinks traced to its own sources. Each draws a panel per
    level; where the levels have one bar, box or curve each, one figure
    of them.
  - [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md)
    with `split` compares each sample with the controls of its own
    level,
    [`first_differences()`](https://cmmr.github.io/mieco/reference/first_differences.md)
    and
    [`first_distances()`](https://cmmr.github.io/mieco/reference/first_distances.md)
    pair a subject’s samples within each level.
  - [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
    and
    [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
    give a row per level, with their p-values adjusted over the levels,
    and the chart of the distance tests;
    [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
    a rotation per level.
  - [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
    trains a forest per level;
    [`plot_roc()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    draw a curve for each in one figure.
  - `plot_abundance(split = )` draws a block of columns per level, with
    the features named once.
  - [`?mieco_split`](https://cmmr.github.io/mieco/reference/mieco_split.md)
    has a table of everything that can be split and how each plot shows
    it. Every function that can’t use a split result says so and names
    [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md);
    [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
    has a new field, `takes_split`, for those that can (`"reads"`,
    `"follows"`).
  - `as.data.frame(x, part = )` gives the other tables of
    [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
    (`"fit"`: the migration rate and the fits, a row per group),
    [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    (`"proportions"`) and
    [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
    (`"connectedness"`).
  - [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of
    [`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
    takes `data`, for `groups` to name a column of. The subtitle of a
    volcano or MA plot of a model names the variable and its level
    (“diet = fibre”), not the coefficient (“dietfibre”). `groups` given
    by position to
    [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of a
    [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
    result is no longer read as its `type`. Panels too small for their
    subtitles are drawn without them, or fewer.

- Split results say why a level has no result (`reason` in the tables,
  “Not tested: …” in the plots) in words for a reader who hasn’t seen
  the call: “‘diet’ is ‘fibre’ in all of its samples, so there is
  nothing to compare”, in place of “`groups` must have at least two
  different values” or “A categorical variable in `formula` has a single
  value: ‘diet’”; “It has 2 samples, and at least 3 are needed”. So do
  the reasons of single features, which were the codes of the methods
  (“Filtered: min_variance”).

- `permanova(plots = )` and `principal_response_curves(plots = )` refuse
  a tested variable that changes within the plots, whose p-value would
  mean nothing: whole plots are exchanged, so what is tested must be the
  same in all the samples of a plot. In a `formula`, such a variable
  goes in `Condition()` (`~ treatment + Condition(time)`), and its
  interaction with one that doesn’t change can be tested.
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  and
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  say so before the call:
  [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
  lists for each column those that are the same within its values
  (`constant`), and the schema has the condition `constant_within`.

- [`methods_text()`](https://cmmr.github.io/mieco/reference/methods_text.md)
  says in words what `plots` does in
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  and
  [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md):
  “with 999 permutations that exchanged whole plots, keeping together
  the samples with the same”subject”“.

- `rademu(score_tests = )`, with a covariate that was not tested:

  - its volcano plot, which was empty, is an error that says which
    covariates were tested and how to test this one. The forest, MA and
    rank plots show its estimates, with “not tested” in place of “0 of
    69 features differentially abundant”; where some features were
    tested, the count is of those. By default plots show the term of
    interest, or the first covariate tested.
  - with `split`, its `reason` is “Not among the tests asked for.”

- [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)’s
  warning about null fits that did not converge says how many tests are
  approximate, which, and what that means for their p-values.

- [`ancombc_trend()`](https://cmmr.github.io/mieco/reference/ancombc_global.md):
  a bootstrap p-value of 0 means below 1 / `n_bootstraps`, and is shown
  so, as
  [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)’s:
  [`print()`](https://rdrr.io/r/base/print.html) gives `<0.01` and the
  bound of the adjusted p-value, and in the plot a feature is hollow
  where that bound is above `alpha`, so that more bootstrap samples are
  needed to decide. The numbers and `reject` are unchanged. The
  attribute `p_value_bound` has the bound, and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) a
  column of each.

- Plots:

  - [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    says what its red line is in the caption: “observed”, over the line,
    could cover the subtitle.
  - [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of an ordination and
    [`plot_envfit()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    keep the names of arrows, centroids and species inside the plot and
    clear of each other, with a thin line to those that had to move.
    Long names go on two lines, are drawn smaller, or are cut short. In
    the panels of a split ordination, the features drawn by default are
    those whose names have room.
  - [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of a
    [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)
    with several groups: a line of the subtitle for each group, unless
    one line holds them all; in the panels of a split result, long group
    names are cut short to fit. Subtitles and captions no longer break a
    line inside “p = 0.01”.

- Split results, for a form and its plots:

  - [`plot_neutral()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    and
    [`plot_binomial()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
    of a split
    [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
    with `groups` draw the group chosen in every level that has it; a
    level without it has a panel that says so (it was an error for the
    whole figure).
  - The panels of split power curves
    ([`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md),
    [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md))
    share the y axis only: the sample sizes are chosen for each level,
    and can be a hundred times as many in one as in another.
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
    a plot’s `split` has `one_figure`, the conditions on the call under
    which the panels are one figure
    ([`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md),
    [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md),
    [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) and
    [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md)
    without `groups`); and `split_adjust = "all"` where it is refused
    ([`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md), and
    the correlograms while `progressive` is `TRUE`) is a rule, which
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    and
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    report before the run, and whose default is no longer given as
    `"all"` there.

- Which columns of the metadata a function takes, and what a form can
  know before the run:

  - [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md) of a
    whole metadata table leaves out the columns that can’t say anything
    about the samples: one value, or none, and names, categories of
    fewer than two samples each on average (sample and subject names
    filled its plots). A message and the result’s attribute `left_out`
    say which and why. New argument `formula`: the variables to fit,
    whatever they hold (`~ pH + log(depth)`, or column names).
    [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
    leaves out names too;
    [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) and
    [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
    have the attribute.
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
    such a `formula` has `default_columns`, the rule; and
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)’s
    `params$formula$default_columns` lists the columns that the data’s
    summary says it will take, and why it leaves out the others.
  - [`mieco_data()`](https://cmmr.github.io/mieco/reference/mieco_data.md)
    finds what is `constant` within each column in 0.1 s for 150 columns
    of 5,000 samples, not 10 s.
  - A rule’s message no longer says that `split` is not given, nor that
    an argument is given which it names already:
    `` "`groups` must be the same in all the samples of each of `plots`: ..." ``.
  - The heatmap of a
    [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
    of [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md)
    shows the covariates that `score_tests` had tested; another one is
    an error on `covariate`, not “No feature rejected in any run”, and
    its curves say that they are estimates only. `summary$passed` is
    `NA` for what no run tested.
  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
    every plot argument that picks among what a result holds says where
    its choices are: the `group` of a neutral model, of core features,
    species accumulation, species pools and abundance classes; the
    `variable` of an ordination surface; `samples`, `feature`,
    `numerator`, `denominator`, `links` and `mems`; and a split figure’s
    `panels`. New field `choices_not`, for one whose choices are columns
    of the result
    ([`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)’s
    `index`).
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
    given the result, says when it has nothing to choose, as for the
    `group` of one made without `groups`.
  - Bars of
    [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    and [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md)
    with `groups` name the group where there is only one (it was “All
    pairs”), so that in panels of a split each level’s bar is in its
    group’s place.
  - No subtitle or caption breaks a line inside a statistic, however
    narrow the panel: “R-squared = 0.08” and “KL: 0.3” stay together
    wherever they have room.
  - [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    and
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
    catch a `split` that no level of can be analysed: too few samples in
    each (or too many levels), or one group in each.
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    has `notes`: the levels that will have no result, each with its
    reason, when others will.
  - [`plot_composition()`](https://cmmr.github.io/mieco/reference/plot_composition.md)
    returns what it drew as a data frame too, `table`: a row per sample
    and segment, with `split` the split column first. Its schema gives
    the axes that split panels share (`split$shared_axes`), and says as
    a rule that `heatmap` isn’t drawn with `split`.

- p-values and quantiles inside mieco’s C code now come from its own
  distribution functions, not R’s, so that the R package, the Python
  package and the command line give the same numbers. Results of
  [`ancom()`](https://cmmr.github.io/mieco/reference/ancom.md),
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  and the other edgeR functions, the limma ports,
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md),
  [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md),
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md) and
  [`brillouin()`](https://cmmr.github.io/mieco/reference/brillouin.md)
  may differ from earlier builds in the last digits: 5e-12 of the value
  in mieco’s tests, and up to 1e-7 for
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
  p-values near 1e-50, whose dispersion an optimizer finds. In the far
  tails (p-values near 1e-250 and below) the new ones are the more
  accurate.

- The z-scores of permutation tests, and the means, standard deviations,
  medians and quantiles in the results of
  [`dysbiosis_score()`](https://cmmr.github.io/mieco/reference/dysbiosis_score.md),
  [`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md),
  [`assoc_network_random()`](https://cmmr.github.io/mieco/reference/assoc_network_random.md),
  [`beta_partition_multi()`](https://cmmr.github.io/mieco/reference/beta_partition_multi.md)
  and the nestedness functions, are now computed by mieco’s own code,
  not R’s, and may differ from before in the last bit.

- mieco’s C code now computes in ordinary double precision everywhere,
  and adds long sums (totals, means, variances) with a compensation for
  rounding. Before, it added in the “long double” format, which has a
  different precision on x86 computers, on Arm Linux and on Macs with
  Apple’s processors, so results differed between them in the last
  digits. Results change by rounding only, and are as accurate as
  before: in mieco’s tests by less than 1e-12 of the value for most
  functions, and by up to 1e-9 where an optimizer that stops early, as
  the original package’s does, finds a dispersion or a prior
  ([`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md),
  `metagenomeseq(shrink_zero = TRUE)`). In
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md), the
  standard error of a dispersion that is on its way to infinity can
  change visibly (it is of the order of 1e5); the test of the feature
  doesn’t.

- [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md),
  [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md),
  and models with random slopes in
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md) and
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  find their maxima more exactly. The search used to stop when a step no
  longer seemed to raise the likelihood, which near the maximum is
  decided by rounding, so estimates were right to about 1e-7 only, and
  differed that much between computers. In mieco’s tests dispersions
  change by up to 7e-7 of their value, and p-values by up to 4e-6 of
  theirs (1e-5 with `norm = 'iterate'`).

- `clust` (of
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
  its metric functions and the other functions that return a distance
  matrix), the clustered heatmap of a distance matrix,
  [`plot_abundance()`](https://cmmr.github.io/mieco/reference/plot_abundance.md),
  the heatmap of
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md),
  the partition that
  [`coda_dendrogram()`](https://cmmr.github.io/mieco/reference/coda_dendrogram.md)
  finds and the bins of
  [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) with
  `taxa_dm` now use mieco’s own hierarchical clustering, not R’s, so
  that every binding gives the same order. It is
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)’s, to the
  last bit, in about half the time, unless distances tie. Of clusters
  that are equally far apart, within 1e-12 of the largest distance,
  those that begin first in the input are merged first, and merges that
  tie have one height
  ([`?mieco_clustering`](https://cmmr.github.io/mieco/reference/mieco_clustering.md));
  [`hclust()`](https://rdrr.io/r/stats/hclust.html) goes by the last
  digits of the distances, so that its tree of such data could change
  with the computer. Distances above 1e300, for which
  [`hclust()`](https://rdrr.io/r/stats/hclust.html) returned an order
  with samples missing, are clustered, or are an error.

- The QR decompositions, least squares and logistic fits, and small
  linear systems behind
  [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
  and the other tests of a design,
  [`varpart_hierarchical()`](https://cmmr.github.io/mieco/reference/varpart_hierarchical.md),
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
  [`conqur()`](https://cmmr.github.io/mieco/reference/conqur.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md),
  steps of
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md) and the
  ellipses of plots are now computed by mieco’s own C code, not by R’s
  [`qr()`](https://rdrr.io/pkg/Matrix/man/qr-methods.html),
  [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html),
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html),
  [`solve()`](https://rdrr.io/pkg/Matrix/man/solve-methods.html),
  [`chol()`](https://rdrr.io/pkg/Matrix/man/chol-methods.html),
  [`eigen()`](https://rdrr.io/r/base/eigen.html) and
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html). The results are
  the same to the last bit where R uses the reference BLAS and LAPACK
  (as on Debian and Ubuntu). Where it uses others (OpenBLAS, Apple’s
  Accelerate, Intel’s MKL), the last digits of these steps no longer
  depend on which, and may differ from earlier builds.

- The rest of mieco’s R code now takes its statistics and linear algebra
  from mieco’s own C code too: every p-value and quantile of a
  distribution, every adjustment of p-values, standard deviations,
  medians, quantiles and correlations, and the decompositions behind
  [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md),
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
  [`phate()`](https://cmmr.github.io/mieco/reference/phate.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
  [`vif()`](https://cmmr.github.io/mieco/reference/vif.md) and the
  F-tests of
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md).
  Results differ from before in the last digits: by less than 1e-12 of a
  column’s largest value in mieco’s tests, for all but these:

  - [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md),
    [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
    and their follow-up tests: the biases by up to 6e-8, p-values by up
    to 4e-6 of theirs. ANCOM-BC’s EM algorithm takes each step with a
    minimizer that stops within 1e-8, which any rounding moves. (It no
    longer stops there: see below.)
  - [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
    [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
    and
    [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md):
    3e-10, as a likelihood ratio is the small difference of two large
    numbers.
  - `metagenomeseq(shrink_zero = TRUE)`: its prior by 3e-9, where
    features are separated (present in every sample of one group).
  - [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md):
    6e-12.
  - [`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)’s
    closed forms: a power changes by up to 8e-10 with more than two
    groups, the error of R’s noncentral F distribution, and by 1e-11
    with two. No size that a power asks for changed in mieco’s tests.

- The linear models behind
  [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
  [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`combat()`](https://cmmr.github.io/mieco/reference/combat.md),
  [`mmuphin()`](https://cmmr.github.io/mieco/reference/mmuphin.md) and
  others now have the coefficients of R’s
  [`lm()`](https://rdrr.io/r/stats/lm.html) to the last bit (where R
  uses the reference BLAS), and leave out the same redundant columns.

- The heatmap of
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  checks `clust` as every other function does: it takes the full name of
  a linkage method, `'pcoa'`, or `'none'`, `FALSE` or `NULL`. The start
  of a name (`clust = 'ave'`) and `'ward'` (for `'ward.D'`), which only
  this plot took, are now errors that list the choices.

- [`da_wilcoxon()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)’s
  generalized fold change can differ in the last bit: its quantiles are
  now exactly those of
  [`quantile()`](https://rdrr.io/r/stats/quantile.html).

- Fixed
  [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  and
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md),
  which stopped with “data are essentially constant” when one more
  component changed the error of every repeat by the same amount, but
  for rounding.

- Fixed [`ace()`](https://cmmr.github.io/mieco/reference/ace.md), which
  wrote outside its memory for a table with a negative value, and could
  crash R for a count of 2^31 or more. A sample with a negative or
  missing value now has an estimate of `NaN`.

- The “auto” pseudocount is rounded to two digits by mieco’s own code,
  so that every binding chooses the same one. It is
  [`signif()`](https://rdrr.io/r/base/Round.html)’s answer for values
  between 1e-15 and 1e15, and may differ in the last bit for values of a
  size no abundance has.

- Fixed [`dca()`](https://cmmr.github.io/mieco/reference/dca.md), which
  could give wrong axes when R’s garbage collector ran in the middle of
  it: scratch memory was used again after it had been released. Results
  of a run without that are unchanged.

- [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)’s
  logistic regressions are now exactly those of R’s
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html), as metagenomeSeq’s
  are. With `shrink_zero = TRUE` its prior moves by up to 2e-8, and fold
  changes and p-values by up to 4e-10; without it, results move by less
  than 1e-13.

- The last quantiles that a function computed in its own way are now
  those of [`quantile()`](https://rdrr.io/r/stats/quantile.html): the
  last digits of
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md)’s average
  dispersion (and, with it, 1e-12 of the p-values) and of
  [`volatility()`](https://cmmr.github.io/mieco/reference/volatility.md)’s
  intervals change.

- [`ancombc()`](https://cmmr.github.io/mieco/reference/ancombc.md) and
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md) (and
  [`ancombc_global()`](https://cmmr.github.io/mieco/reference/ancombc_global.md)
  and the other follow-up tests) no longer depend on where a search
  stopped. Each iteration of ANCOM-BC’s EM algorithm finds two variances
  by maximizing a likelihood. The Nelder-Mead search that scikit-bio
  uses, and mieco used, stops within 1e-8 of the maximum, and in some
  iterations at a variance of 0 though a larger one is more likely.
  mieco now goes on with Newton steps to the maximum itself.

  - Results are the same to about 1e-14 (biases) and 3e-12 of theirs
    (p-values) whatever the order of the features and the machine’s
    rounding; before, to 4e-8 and 6e-6 of theirs.
  - They differ from before, and from scikit-bio’s. In 200 simulated
    tables (800 covariates), `log_fc` moved by less than 1e-6 for 6
    covariates in 7; by up to 4e-4 for the others where the EM
    converges, and 0.005 where it stops at `max_iters`. None of 146,000
    decisions (`reject`) changed. scikit-bio’s own code, with its
    searches finished too, gives mieco’s results to 2e-11 in all 25
    reference cases.

- Fixed dates as groups in R 3.6, and times as groups in every version
  of R: the tests of alpha diversity
  ([`alpha_wilcoxon()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and the others) took every date for a missing value before R 4, and
  every time (`POSIXct`) when one of them was at midnight, without a
  word, and returned empty tests.

- [`filter_features()`](https://cmmr.github.io/mieco/reference/filter_features.md)
  adds up what it drops (`other = TRUE`) and the table’s total (a
  fractional `total`) with mieco’s own sums, the same on every platform:
  1 sum in 7,000 of decimals changes, in its last bit, and none of whole
  numbers. A table of slam’s without names, with its samples in columns,
  got dimnames of the wrong length with `other = TRUE`.

- The sums, means and matrix products of
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md),
  [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md),
  [`capda()`](https://cmmr.github.io/mieco/reference/capda.md),
  [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md),
  [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md), and of
  the centroids and variance inflation factors of
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
  [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
  [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) and
  [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md),
  are now mieco’s own too, the same on every platform. In 4,000 random
  calls, 1 in 30 has another last digit somewhere (less than 1e-15 of
  the largest number beside it, and 5e-13 of `z`).

- Fixed in the ordinations:

  - [`rda()`](https://cmmr.github.io/mieco/reference/rda.md),
    [`cca()`](https://cmmr.github.io/mieco/reference/cca.md),
    [`dbrda()`](https://cmmr.github.io/mieco/reference/dbrda.md) and
    [`capscale()`](https://cmmr.github.io/mieco/reference/capscale.md)
    stopped for a factor with `NA` as a level
    ([`addNA()`](https://rdrr.io/r/base/factor.html)) in `formula`. It
    is now a level like any other, as in the model itself.
  - The functions of distances that take a data frame or a matrix of the
    Matrix package as `dm` stopped when they were to split it, or to
    leave out samples with missing metadata.
  - [`ord_biplot()`](https://cmmr.github.io/mieco/reference/ord_biplot.md)
    stopped for a
    [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md) result
    whose axes had lost their names.

- The steps of
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md) and
  [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md)
  between the fits (the dispersions’ trend and prior, independent
  filtering, the scale of the shrinkage’s prior), and the matrix
  products and sums of
  [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md) and
  [`limma_voom()`](https://cmmr.github.io/mieco/reference/limma_voom.md),
  are now mieco’s own, the same on every platform. With 3 or fewer
  residual degrees of freedom, the prior variance of
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md)’s log
  dispersions is solved to all digits, where a search used to end within
  1e-7 of it, in half the time: statistics and p-values change by less
  than 1e-6 of themselves. Everything else changes in the last digits,
  if at all.

- The steps around the fits of
  [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)
  (which features are separated),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) (which
  covariates go with the depth, the mode of each coefficient),
  [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)
  and [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  (the design’s pseudoinverse) are mieco’s own too. Of 150 random calls
  of each, only
  [`ancombc2()`](https://cmmr.github.io/mieco/reference/ancombc.md)
  changes, by rounding: 1 call in 13, by up to 3e-13 of the largest
  number beside it.

- Fixed in the tests of differential abundance:

  - [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)
    with `lrt = TRUE` and no bootstrap gave p-values to tests whose null
    model hadn’t converged. They are now `NA`, with the reason.
  - [`corncob()`](https://cmmr.github.io/mieco/reference/corncob.md)
    stopped for whole numbers of integer type as both `max_iters` and
    `tol`, and its `n_draws_used` had names on its column names.
  - [`lefse()`](https://cmmr.github.io/mieco/reference/lefse.md) stopped
    for a feature whose name is missing, and for `wilcoxon` as a matrix.
    A factor’s level `NA` in `subgroups` is a subgroup named “NA”, as it
    is a group in `groups`.
  - [`metagenomeseq_zig()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
    and
    [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)
    no longer give base R’s warning “NaNs produced”.
  - [`linda()`](https://cmmr.github.io/mieco/reference/linda.md) says in
    mieco’s own words that `zero_handling` is no choice, and
    [`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)
    that a formula without terms has nothing to test.

- [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
  [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md),
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md),
  the Mantel tests,
  [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
  [`distance_decay()`](https://cmmr.github.io/mieco/reference/distance_decay.md)
  and [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md) add
  up and multiply matrices with mieco’s own code, the same on every
  platform. Of 19,500 random results 57 changed, by at most 2e-14 of
  their size, and no p-value did.

- [`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md)
  takes a factor’s level `NA` (from
  [`addNA()`](https://rdrr.io/r/base/factor.html)) as a category like
  any other. It gave missing distances, and an error about collinear
  terms.

- [`pairwise_letters()`](https://cmmr.github.io/mieco/reference/pairwise_letters.md)
  of a result that is split by a column called `group` or `letters` lost
  the groups (or the letters): their columns held the levels. The split
  column is now `split_group` or `split_letters` there.

- A `.` in a formula (“all the other columns”) now counts for the rule
  of missing metadata
  ([`?mieco_missing`](https://cmmr.github.io/mieco/reference/mieco_missing.md)):
  samples with a missing value in any of those columns are left out,
  with one warning, as for a column that is named. Most functions
  stopped with “Missing values (NA) in `data` columns”;
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
  left the samples out, with a warning that had no class.

- [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  and
  [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
  are run by mieco’s C core alone, as in Python and on the command line,
  and no longer by R code of their own. Results, errors, warnings and
  messages are the same, held to what the R code gave in 5,000 stored
  calls.
  [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
  of 50 metrics takes 1 ms in place of 25, and
  [`backward_select()`](https://cmmr.github.io/mieco/reference/backward_select.md)
  of 10 metrics 10 ms in place of 215. An argument that fails to
  evaluate stops with its own error, without base R’s warnings of
  “restarting interrupted promise evaluation” before it.

- Fixed:

  - [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) (and
    [`qmp_rarefy()`](https://cmmr.github.io/mieco/reference/qmp.md)) of
    a sample of more than 2147483647 observations gave rows of `NA` or
    numbers without meaning, and
    [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md) of a
    table with negative whole numbers too, unless `coverage` was given.
    Both are input errors.
  - `mieco rarefy --coverage 0.9` was refused as if `--depth` were
    given.
  - [`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md) with
    a group called “Between” stopped with “duplicate row.names”. The row
    of `ranks` for the distances between groups is then called “Between
    groups”; it is “Between” otherwise, as before.
  - [`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md)
    with a term called “Residual” or “Total” (or “Conditional”, beside a
    `Condition()`) stopped in the same words of base R’s. It now says
    which column of `data` needs another name.
  - `pairwise = TRUE` in the tests of distances, with groups such as
    “a”, “a-b”, “b-c” and “c”, whose pairs are “a-b-c” twice, stopped in
    base R’s words after testing every pair. It now stops before, and
    names the two pairs.
  - [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md) of a
    numeric outcome too large or too small to square (1e200, 1e-200)
    gave p = 0. The unit of an outcome now makes no difference. Other
    results are the same to the last bit.

- [`alpha_clme()`](https://cmmr.github.io/mieco/reference/alpha_clme.md)
  warns, before it starts, when the ordered term is a number of more
  than 10 different values, each of which it takes as a group: its
  bootstrap can then take hours. The warning says how many groups there
  are, and how to say what was meant.

- Fixed in
  [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
  and [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md):

  - [`assembly_processes()`](https://cmmr.github.io/mieco/reference/assembly_processes.md)
    with `taxa_dm` stopped when the table carried a tree of its own,
    which isn’t used then; a matrix of one number is a threshold like
    any other; and `beta_nti` or `rc_bray` that is no square matrix is
    an error with `groups` as without.
  - [`icamp()`](https://cmmr.github.io/mieco/reference/icamp.md) takes
    the tree of a moxi object, and a `min_bin_size` beyond 2,147,483,647
    is an error of that argument.

- Fixed:
  [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  and
  [`niche_breadth_test()`](https://cmmr.github.io/mieco/reference/niche_breadth.md)
  counted a sample without counts among those whose group is a factor’s
  level `NA` ([`addNA()`](https://rdrr.io/r/base/factor.html)); and a
  `min_order` or `max_order` beyond 2,147,483,647 is an error of that
  argument in
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md).
  The sums of
  [`simper()`](https://cmmr.github.io/mieco/reference/simper.md)
  (`cumsum`) and of `resources` are mieco’s own, the same on every
  platform.

- [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  is fitted in C: `m` and the rest are the same numbers in 993 of 1,000
  random calls, and within 3e-12 of them in the others. The sums of
  [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md),
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md)
  and [`titan()`](https://cmmr.github.io/mieco/reference/titan.md) are
  mieco’s own, the same on every platform.

- [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md)
  of proportions takes samples whose values add up to 1 as equally deep
  (`depth` is 1); a sum’s last bit made them unequal in some tables.

- In
  [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md),
  [`core_abundance()`](https://cmmr.github.io/mieco/reference/core_features.md),
  [`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md),
  [`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md),
  [`shared_features()`](https://cmmr.github.io/mieco/reference/shared_features.md),
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  and
  [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md),
  a factor’s level `NA`
  ([`addNA()`](https://rdrr.io/r/base/factor.html)) is a group called
  “NA”, as in the tests; its rows had no group.

- [`phylo_signal()`](https://cmmr.github.io/mieco/reference/phylo_signal.md)
  takes the metadata and the tree of a moxi object, as the other
  functions of phylogeny do.

- [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
  split by a variable: a level whose samples are all empty has the
  reason in the tables, not rows of the asymptotes in the table of
  sizes. Two samples of one name keep the rows of both in `coverage`.

- `species_accumulation(method = "rarefaction")` of over 2,147,483,647
  pooled reads is an error that says so.

- `rarefaction_curve(average = "median")`: `sd` is found as it is for
  the mean, within 1e-13 of what it was.

- On the command line: `--contrast` takes the levels of any variable of
  the formula, or of `--term`’s; `deseq2 --norm iterate`,
  `--sensitivity 0.1 0.5 1`, `lefse --taxonomy <file>` and
  `--part levels` of a split work; and an argument that takes distances
  takes those that a result file holds, by name
  (`--dm permanova.moxi::bray`).

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  lists `"levels"` among the parts of functions with `split`
  (`returns$parts`), and `"iterate"` among `norm`’s choices for
  [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md).

- Errors and warnings that quote text beyond ASCII say that it is UTF-8
  in every locale.

- [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
  leaves out the samples with a missing value in the metadata when `x`
  is an rbiom, phyloseq, SummarizedExperiment or moxi object, as it did
  of a matrix; `max_vars = Inf` is refused in mieco’s words.
  [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md)
  of one size no longer names its row by the first group.
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md) and
  [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md) of
  distances whose squares are too large for PCoA start from random
  coordinates, as of other distances without enough axes, and no longer
  stop with “missing value where TRUE/FALSE needed”. The sums, means and
  small matrix products of
  [`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md),
  [`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
  [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  [`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md) and
  [`phate()`](https://cmmr.github.io/mieco/reference/phate.md) are the
  core’s, so that every binding gives the same numbers: their last
  digits may differ from before.

- [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  of an ordered factor gives its performance, where it warned of
  incompatible methods and then stopped or gave missing values.
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md)
  with `prediction = "centroids"`, and its `performance`, count a sample
  without scores (a block of fewer features than components) as an
  error, where the call stopped with “replacement has length zero”.
  `coda_lasso(standardize = TRUE)` starts its path at the smallest
  `lambda` that selects nothing also when several features are constant,
  where it started at 1.
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md),
  [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md)
  and [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md)
  refuse samples of one name in mieco’s words. Whole-number arguments of
  these functions, of
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md) and of
  its kin that are beyond R’s integers are taken as the largest one, or
  refused, where they became missing values. Dates as `folds` work in R
  3.6 too. `max_samples` of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)
  can’t be more than 2^31 - 1. Numbers that size memory have an upper
  bound, checked before anything is allocated: 1,000,000 for `n_trees`,
  `n_draws` of
  [`dirmult_ttest()`](https://cmmr.github.io/mieco/reference/dirmult_ttest.md)
  and
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
  `times` of
  [`beta_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md),
  [`alpha_div_rarefied()`](https://cmmr.github.io/mieco/reference/rarefied_diversity.md)
  and
  [`rarefaction_curve()`](https://cmmr.github.io/mieco/reference/rarefaction_curve.md),
  `n_starts` of
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md), `n_repeats`
  and `n_axes` of
  [`splsda_tune()`](https://cmmr.github.io/mieco/reference/splsda_tune.md)
  and
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md),
  and `n_axes` of
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md),
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md),
  [`largevis()`](https://cmmr.github.io/mieco/reference/largevis.md) and
  [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md); 10,000
  for `n_lambdas`; 1,000,000 combinations of numbers in
  [`diablo_tune()`](https://cmmr.github.io/mieco/reference/diablo_tune.md);
  and 1e8 passes, and 5e8 numbers drawn, of
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md).
  The sums, means and small matrix products of
  [`lda()`](https://cmmr.github.io/mieco/reference/lda.md),
  [`plsda()`](https://cmmr.github.io/mieco/reference/plsda.md),
  [`oplsda()`](https://cmmr.github.io/mieco/reference/oplsda.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md),
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md),
  [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md),
  [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md),
  [`sourcetracker()`](https://cmmr.github.io/mieco/reference/sourcetracker.md),
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  are the core’s: their last digits may differ from before.

- Every number that sizes memory, or says how often a loop goes round,
  has an upper bound in every function, looked at before anything else:
  `permutations` 100,000,000; `n_bootstraps` 10,000,000; `max_iters` and
  `n_swaps` 1,000,000,000 (1,000,000 for
  [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md) and its
  kin, [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) and
  [`tsne()`](https://cmmr.github.io/mieco/reference/tsne.md));
  `n_lambdas` and `n_thresholds` 10,000; `n_subsamples` and `n_splits`
  100,000; and 1,000,000 for `n_draws` (up to 100,000,000 where a draw
  is one number, as before), `times`, `n_trees`, `n_epochs`, `n_depths`,
  `n_classes`, `sizes`, `cutoff` of
  [`species_pool()`](https://cmmr.github.io/mieco/reference/species_pool.md)
  and the like. (`n_axes` and `n_neighbors` that the number of samples
  caps take any number, as before; `max_iters = 1e12` is refused.) They
  guard against typing errors: `phylo_signal(n_classes = 3e9)` asked for
  22 GB, which Windows granted and which ended R. The error is
  “`permutations` must be at most 100,000,000.”, with the argument’s
  name, in place of several wordings;
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  has each as `max`. Where memory is refused all the same, the call ends
  with an error that says so:
  [`hill_standardize()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md),
  [`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md),
  [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md),
  [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md)
  and [`pacmap()`](https://cmmr.github.io/mieco/reference/pacmap.md)
  could go on without a thread’s share, and give wrong numbers.

- [`predict()`](https://rdrr.io/r/stats/predict.html) of
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md),
  [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md),
  [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md),
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  runs in the C core, as it does in Python (`result.predict(counts)`).
  Its numbers are the same. A `type` that is none is refused in mieco’s
  words, and so is a missing value in a feature that
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  selected, which stopped with “missing value where TRUE/FALSE needed”.
  A model that was damaged (a forest whose trees lead nowhere) is an
  error.

- [`rpca()`](https://cmmr.github.io/mieco/reference/rpca.md),
  [`rpca_phylo()`](https://cmmr.github.io/mieco/reference/rpca_phylo.md),
  [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md),
  [`ctf()`](https://cmmr.github.io/mieco/reference/ctf.md) and
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  run by name in the C core, and so from Python and in the command-line
  program. The sums and means around their fits are the core’s: a last
  digit may differ from before (`global_variance` of
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md),
  in one table of a hundred).
  [`rpca_joint()`](https://cmmr.github.io/mieco/reference/rpca_joint.md)
  of a table with one feature says so, where it stopped with “Invalid
  arguments to C_rpca_joint()”.
  [`feature_volatility()`](https://cmmr.github.io/mieco/reference/feature_volatility.md)
  takes any whole number as `rfe_step`.

- [`valencia()`](https://cmmr.github.io/mieco/reference/valencia.md)
  without `centroids` works in Python and in the command-line program
  too: both carry VALENCIA’s reference centroids.

- [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
  and
  [`read_result()`](https://cmmr.github.io/mieco/reference/write_result.md)
  write any result to a file and read it back, the same to the last bit,
  with its history. The files are those of the command-line program’s
  `--result` and of Python’s `Result.save()`: moxi files, which other
  programs can read.

- [`principal_response_curves()`](https://cmmr.github.io/mieco/reference/principal_response_curves.md)
  takes an ordered factor as `treatment` (a dose), as a factor with its
  levels in their order; it stopped with “‘relevel’ only for unordered
  factors”.

- [`conqur_tune()`](https://cmmr.github.io/mieco/reference/conqur_tune.md)
  says that no feature is in a band of `prevalence`, and where the
  features are, where it stopped with “arguments imply differing number
  of rows: 0, 1”.

- On the command line, one word that starts with `~` is a formula
  wherever an argument takes one: `--given "~ age + site"` of
  [`elastic_net()`](https://cmmr.github.io/mieco/reference/elastic_net.md),
  [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
  [`coda_lasso_pairwise()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
  and
  [`cross_assoc()`](https://cmmr.github.io/mieco/reference/cross_assoc.md)
  was read as the name of a column.
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  does the same.

- Models with a random intercept are the best fit there is, or none, on
  every computer. Some of their results depended on the last digits of
  the C library’s logarithms:

  - [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)
    with `(1 | id)`: a feature that the covariates separate (present in
    every sample of one group, say) has no finite prevalence estimate,
    and gave a coefficient near 25 with a standard error of 60,000 (or
    of 20 million), wherever the search stopped. Its prevalence columns
    are now `NaN`, with a flag that says so and suggests
    `small_random_effects = TRUE`, whose estimates are finite. As with
    any flagged fit, it leaves the adjustments, so that other features’
    `q_abundance`, `q_prevalence` and `p_adjusted` change.
  - [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)
    with `(1 | id)`: a feature seen in too few samples to tell the
    random intercept from the other terms or the residuals got an
    arbitrary standard error (775 or 0.71), and now `NaN` and a flag,
    where maaslin3 has lme4’s warning (“Hessian is numerically
    singular”) as its error.
  - The prevalence model of
    [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md)
    is at the lowest value of its criterion: it could stop at a higher
    minimum, or at none, about one feature in a thousand. Its standard
    errors come from exact derivatives, and other estimates are the same
    to about 1e-9.
  - [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
    [`dirmult_lm()`](https://cmmr.github.io/mieco/reference/dirmult_lm.md),
    [`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md),
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md):
    the same, for metrics or features that leave the random intercept
    undetermined (`NaN`, with
    [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)’s
    and
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md)’s
    warning), which take missing values or a very small design; every
    other fit is the same to 1e-13.
  - `maaslin3(warn_prevalence = TRUE)`: a prevalence coefficient that is
    0 but for rounding (as many samples of each group have the feature)
    has no direction, and is not flagged as induced by the abundance
    association.
  - [`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
    and
    [`da_lm()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md):
    a likelihood ratio that is 0 but for rounding is 0, with `p_value`
    1; and with random slopes, the correlation of effects one of which
    has no variance is `NaN`, not one of two rounding errors.

- [`maaslin3()`](https://cmmr.github.io/mieco/reference/maaslin3.md):
  `n_draws` is at most 10,000,000, as a number that sizes memory has a
  limit.

- [`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md),
  [`balance()`](https://cmmr.github.io/mieco/reference/balance.md),
  [`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md),
  [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md)
  and
  [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md)
  are in the C library, and in Python: the same results. The sums of
  [`variation_array()`](https://cmmr.github.io/mieco/reference/variation_array.md)
  (`clr_var`, `total_var`) are mieco’s own, the same on every platform.

- [`edger()`](https://cmmr.github.io/mieco/reference/edger.md),
  [`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`combat_seq()`](https://cmmr.github.io/mieco/reference/combat_seq.md),
  and [`limma()`](https://cmmr.github.io/mieco/reference/limma_voom.md)
  and
  [`metagenomeseq()`](https://cmmr.github.io/mieco/reference/metagenomeseq.md)
  where features have different degrees of freedom: the common
  dispersion and the prior’s degrees of freedom are the maxima of their
  likelihoods, and not where a search near them stops, which differed
  between computers by up to 5e-5 of a number. The dispersion moves by
  up to 1e-4 of itself; the prior’s degrees of freedom by less than
  0.1%, or a few percent when there are thousands of them; p-values by
  less than 0.001. The models of a numeric covariate are fitted to the
  last digits: the log fold change of a feature with an outlying count
  could be 0.001 off.

- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) of a
  [`zero_pattern()`](https://cmmr.github.io/mieco/reference/zero_pattern.md)
  result names its samples; they were numbered.

- `clust = "pcoa"`, of every distance and association: samples at the
  same place on the first axis keep their input order, and where no axis
  is the first, the one nearest to the input order is taken: an
  association without edges, or distances that are all the same, stay as
  they are. Rounding errors decided both, so that the order could differ
  between computers. Other orders are the same as before.

- [`spiec_easi_mb()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  and
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md):
  no edge is a rounding error. At the first lambda, the largest
  correlation, nothing is linked (a pair could have a weight of 1e-17),
  and nor are, by rounding, features with the same counts or in
  proportion, whose edges, and so the stability of a network and the
  lambda chosen, differed between computers. Of other tables, networks
  are the same, and weights to 1e-5. Of one whose features don’t vary,
  [`spiec_easi_glasso()`](https://cmmr.github.io/mieco/reference/spiec_easi_mb.md)
  too returns a network without edges (it was an error).

- [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md)
  and what is made of its networks: a correlation that is 1 or -1 but
  for rounding, as of two features in proportion, is 1 or -1. Its edge
  had a length of 1e-8, and the features a closeness of 1e7.
  [`secom_pearson()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  and
  [`secom_spearman()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)
  leave such a one out of the grid of thresholds, as they do a 1.

- [`deseq2()`](https://cmmr.github.io/mieco/reference/deseq2.md) and
  [`deseq2_lrt()`](https://cmmr.github.io/mieco/reference/deseq2.md)
  choose the threshold of independent filtering as DESeq2 does in two
  rare cases, where `p_adjusted` was too often `NA` or not DESeq2’s: no
  number of rejections comes near the peak of the fitted curve (the
  first above 0.9 of the peak is taken, else above 0.8, else no more is
  filtered than features without counts; it took the strictest
  threshold, or stopped with “subscript out of bounds”), and there are
  thresholds without any rejection.

- A study given as `counts` (a moxi file, a phyloseq object) and the
  name of a column that its metadata doesn’t have: the message names the
  column, where it said that `data` is not given.

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
  `q` of
  [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md)
  is used by `renyi`, `tsallis` and `hill_phylo` too, not by `hill`
  alone; and
  [`write_biom()`](https://cmmr.github.io/mieco/reference/read_biom.md)
  says which values its table may hold.

- Distances given as a table of counts (`plsda(d, groups, split = )`)
  are the square matrix that they are at every level of a split too,
  with the same columns: only the rows are the level’s samples. R took
  the level’s columns alone; the command-line program and a call with
  `as.matrix(d)` didn’t.

- [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  and
  [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
  are in the C library, and in Python: `mieco.schema()`, `mieco.check()`
  and `mieco.resolve()`. The entries, answers and messages are the same,
  and quicker:
  [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md)
  takes 0.05 seconds the first time in a session, where it took 11; a
  check of a table of metadata with 5,000 rows 6 ms, not 50.

  - [`mieco_schema()`](https://cmmr.github.io/mieco/reference/mieco_schema.md):
    each entry has `schema_version`, 1, which changes when the fields
    do, not when a function or an argument is added
    ([`?mieco_schema`](https://cmmr.github.io/mieco/reference/mieco_schema.md),
    “Version”). `schema.json` has it too.
  - What is wrong with a call is data as well as words: each of
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)’s
    `problems` has a `code`, such as `"unknown_column"`, that doesn’t
    change with the wording, and the `columns`, `levels` or `features`
    concerned
    ([`?mieco_resolve`](https://cmmr.github.io/mieco/reference/mieco_resolve.md),
    “Codes”).
    [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)’s
    error has these fields, and all the problems (`problems`); so have
    the command line’s `mieco check` and errors with `--messages json`.
  - The functions are in the same order in every language
    (`names(mieco_schema())`).
  - An argument that is a function or an expression is refused, as any
    other value of the wrong type; it could stop
    [`mieco_resolve()`](https://cmmr.github.io/mieco/reference/mieco_resolve.md)
    with an error of R’s own.

- moxi files are of version 0.3 of the format, those that
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  reads and those that
  [`write_result()`](https://cmmr.github.io/mieco/reference/write_result.md),
  `mieco convert`, `--result` and Python’s
  [`save()`](https://rdrr.io/r/base/save.html) write. Files of version
  0.2 are refused, result files too: write them again.

  - The axes of a file have no roles. An axis of a
    [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
    object has `feature` (`TRUE` for one of features) in place of
    `role`, and the first axis is that of the samples. The subjects of
    the samples can be on any axis. Files written before this, of
    version 0.3 too, are refused.
  - A table that is mostly missing takes little room: it is stored
    without its missing cells. They are `NA` as before, and with
    `sparse = TRUE` such a matrix is an ordinary one, since in a sparse
    one what is left out is zero. A sparse matrix with the mark that the
    moxi package gives one of these (`moxi_implicit`) is read as what it
    means.
  - An attribute can have any name: `Sampling Site` or `pH (water)`,
    with capitals and spaces and without a prefix such as `lab:`. Files
    that have such names were refused as invalid. They are in
    `x$attributes` of a
    [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
    object under the names that they have, and `mieco convert`, the
    results of calls on the file and Python’s
    [`save()`](https://rdrr.io/r/base/save.html) keep them.
  - The number at the end of an error about a file that breaks a rule of
    the format is that of the rule in moxi’s `spec/development.md`:
    `(D10.1)`, where it was `(10.1)`.
  - The axis of the samples is called `samples` in every file, and mieco
    calls that of the features `features`: `x$axes$samples` of a
    [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
    object, where it was `x$axes$sample`. Files whose sample axis has
    another name are refused.
  - Of a file with several matrices that names none to use, the first is
    used. It was an error. mieco names one only where the call does:
    `mieco convert --counts study.moxi::16s`, `read_moxi(matrix = )` in
    Python before [`save()`](https://rdrr.io/r/base/save.html). A result
    file no longer does for the table of the study, which is its first.
  - `neg` of
    [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md),
    [`decontam_not()`](https://cmmr.github.io/mieco/reference/decontam.md)
    and
    [`plot_frequency()`](https://cmmr.github.io/mieco/reference/plot_frequency.md)
    takes the name of a column with MIxS’s `samp_category`.

- mieco needs R 4.0 or newer (it was 3.6).

- [`da_sensitivity()`](https://cmmr.github.io/mieco/reference/da_sensitivity.md)
  on the command line, and
  [`mieco_check()`](https://cmmr.github.io/mieco/reference/mieco_check.md)
  of it, take `zeros` and `pseudocount` together when one of them is
  varied (`--zeros true --pseudocount 0.5 1`), as the R function did.
