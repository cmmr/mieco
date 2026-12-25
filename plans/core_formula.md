# Model formulas in the core

`src/core/formula.h`: `"~ a*x + Condition(b)"` and a data frame's node to
terms, a model frame and a design matrix with R's names, and mieco's own
functions on these. Status: 2026-12-25, built, tested, and **in use**: every R
function of mieco's that takes a formula has its design from here
([In use](#in-use-2026-12-25)).

This is the second half of the two-team clean room (`formula_spec.md` is the
first). It was written from that document and its vectors
(`tests/full/expected/formula_spec.json`), and mieco's own R code (MIT). R's
source was not read, no function of R's printed, no other implementation of
such formulas opened. Where the specification was silent the first version did
as it saw fit and [asked](#questions-for-the-specification); R's functions were
then run, not read, to settle it (specification, 11.2). (As the first team says of itself:
the worker was a language model, which may have met R's source in its training.
Nothing was written from recollection knowingly.) Whoever changes these files
keeps to that.


## What there is

| File | Does | Specification |
|:--|:--|:--|
| `formula_parse.c` | text to tree, tree to text; names and backticks | 3 |
| `formula_letters.h` | the letters beyond ASCII, 770 ranges, from the vectors (`data-raw/formula_letters.r`) | 3.2 |
| `formula_terms.c` | the term algebra, intercept, order, codes; dropping terms | 4 |
| `formula_frame.c` | columns, levels, missing values, `I()` | 5, 6.5 |
| `formula_design.c` | contrasts, columns, their names, `assign` | 6 |
| `formula_functions.c` | the functions that a formula may call: `log()` ... `factor()` | 5.5 |
| `formula_model.c` | `model_design()`, `da_design()`, `batch_covariates()`, `formula_random()`, `random_slope_z()`, `schema_model()`, `design_basis()`, the `given` of two functions, variables one by one | 8; ported from mieco's R |
| `match_rows.c` | `match_rows()` | 8.6; ported from mieco's R |
| `src/r_formula.c`, `R/formula.r` | `C_formula`, and the R functions on it | |

A handler calls `mi_model_design()`, `mi_da_design()`, `mi_batch_covariates()`
or `mi_formula_random()`, or the four steps themselves (`mi_formula_design()`).
Each returns `MI_F_OK` or the kind of what is wrong, with the message, the
argument, the class and the columns in a `mi_formula_err_t`;
`mi_formula_raise()` makes the call's error of it. `mi_terms_node()` and
`mi_design_node()` give the results as nodes: a matrix with `dimnames`,
`assign` and `contrasts`, as R's. Nothing is static, no `long double` is used,
and a formula of any length is walked without recursion (parentheses nest to
some 400).

**A formula that holds a call** of a function that the core does not have
(`rank(x)`): `MI_F_OUTSIDE`, with section 2's message.


## How accurate

Every vector is run by `tests/full/build/test-core_formula.r`: text and
integers exactly, numbers to the bit but for two things.

| | Vectors | Pass | |
|:--|--:|--:|:--|
| `cases`: `terms-*`, `error-*` | 358 | 358 | stage and R's message |
| `cases`: `design-*` | 260 | 260 | bit-identical; polynomials within 7e-16 |
| `cases`: `function-*` | 71 | 71 | R's columns of the functions of 5.5, within 1e-12 |
| `cases`: `corpus-*`, `random-*` | 918 | 918 | the same |
| `cases`: outside | 110 | 110 | the core's error |
| `names`, `codings`, `scope`, `drop`, `new_data` | 150 | 150 | polynomials within 1.1e-15 |
| `mieco` | 446 | 446 | now written by the R functions, which are calls of the core: they hold the glue and the messages, not a second implementation |

- *Polynomial contrasts* are computed as section 6.1 says, not as R does.
- *Means* (`model_design()` centres its columns) are the exact mean, rounded:
  the same on every machine, where R's come of `long double` sums on x86. In
  3,000 random columns they did not differ from R's in a bit, nor did
  `scale()`'s.
- The file does not keep the sign of a zero. The core has -0 where the product
  has.

Beyond the vectors, `tests/full/validation/test-core_formula.r` has 2,750 random
designs against section 6.2's rule written out in R, the same formulas
respaced, 30,000 pieces of random text, and large formulas; `test_core.c` runs
330 vectors without R on every platform. `test-formula.r`, in both tiers, holds
mieco's R functions to R's own `model.matrix()`: [below](#in-use-2026-12-25).


## Questions for the specification

What it did not say, with what the first version did. **All are settled**, in
the specification's 11.2, which has the answers; 3, 5, 7, 9 and 10 changed the
code.

1. **One variable or two**: `I(x*1L) + I(x*1)`. Their labels are the same (3.3),
   their texts as variables not. *One*, by the label.
2. **`~` within a right side**: 4.2 has `~ e` only. `~ (a ~ b)` is "invalid model
   formula"; two bare ones (`a ~ b ~ c`) associate to the left, so that `a ~ b`
   is the left side.
3. **Escapes in backticks** that are no ASCII character (`\0`, `\xe9`), a
   backslash before a line break or another letter: *an error*.
4. **Carriage returns** are not among the spaces of 3.1: *an error*. (Text from
   a Windows file may have them; as space they would do no harm.)
5. **Numbers with `L`** that are not whole (`1.5L`): *the `L` is kept* where
   3.3 keeps it. Hexadecimals with a point or an exponent: *an error*. 16 digits
   and more: written with 15.
6. **`...` and `..1`** are to be rejected (3.2), but with what message? *Section
   2's.*
7. **An `I()` without a column**, `I(2)`: *a column of that number.* Constants
   other than numbers in it (`I(TRUE*x)`): *section 2's error*.
8. **What `offset()` holds**: *the same arithmetic as `I()`*; `offset(log(z))`
   is section 2's error.
9. **`%%` and `%/%`**: 5.4 has the sign and "the floor of the quotient". With
   `fmod()` and `floor(x / y)` as here, `1 %/% 0.1` is 10 though `1 %% 0.1` is
   0.1 less a little. Is that R's pair? And with an infinite `y`?
10. **New data** (6.5): a *number* is matched by its text; an ordered factor of
    the fit is one only if the new column is; a value that is no level is an
    error also in a row that a missing value leaves out.
11. **A response that is a category** and stands on the right as well (`y ~ y*a`):
    *it is coded, but its levels are not counted, and `contrasts` does not name
    it* (6.1 and 6.4, by the letter). `offset(z)` on both sides: *the response*.
    A number on the left (`1 ~ a`): *a variable called `1`*.
12. **Which error comes first** when there are several (`~ log(x) + 2`): *the
    first from the left*.
13. **Messages that have no wording**: a text column inside `I()`
    ("`formula` can't hold `I(s * 2)`: 's' is not a numeric column of `data`.");
    an `I()` that makes a missing value in `model_design()` ("`I(x/x)` in
    `formula` has missing values, as 0/0 gives."); a matrix as a column.
14. **Dropping terms** (4.7) makes the model again from the *labels*. The core
    renumbers the variables as the labels show them, and keeps the numbers in
    `I()` as they were given, where a label has 15 digits of them.


## In use (2026-12-25)

The owner's decisions of that day (specification, 11.1) are in force: a formula
may call the functions that the core has, and no others, in every binding; text
levels go by code point; every category gets treatment contrasts; `offset()` is
an error; R's options are not read; plain errors; 10,000 terms at most.
`mi_formula_own()` sets them, for every function of `formula_model.c`.

### What uses it

Every R function that takes a formula, through `R/formula.r`: `model_design()`
(`permanova()`, `dbrda()`, `capscale()`, `rda()`, `cca()`, `varpart()`,
`varpart_hierarchical()`, `forward_select()`, `mirkat()`, `mantel*()`,
`principal_response_curves()`), `da_design()` (`alpha_lm()`, `alpha_clme()`,
`backward_select()`, `da_lm()`, `ancombc()`, `ancombc2()`, `linda()`, `corncob()`,
`deseq2()`, `edger()`, `limma()`, `maaslin2()`, `maaslin3()`, `fastancom()`,
`dirmult_lm()`, `rademu()`, `metagenomeseq_zig()`), `batch_covariates()` (the batch
corrections), `formula_random()` and `random_slope_z()`, `given_design()`
(`coda_lasso()`, `elastic_net()`, `cross_assoc()`), `formula_variables()` (`bioenv()`,
`envfit()`, `phylo_signal()`, `mantel_regression()`), `lm_grid()`, `deseq2()`'s
reduced and releveled designs, `schema_model()` and the resolver. So do
`match_rows()`, `condition_basis()`, `design_basis()`, `name_code()`,
`label_name()` and `backtick_hint()`, wherever they are used. In R, a formula
object is turned into text (`formula_text()`; its numbers to the bit) and the data
frame into a node; no `terms()`, `model.frame()` or `model.matrix()` is called on a
user's formula any more, but in `alpha_gam()` and `ord_surface()`, whose formulas
are mgcv's.

`alpha_gam()` is the one exception to the rule on functions: `s()` and `te()` are
mgcv's, mgcv evaluates the formula, and so it may hold anything that R has. Its
help says so. `gam_*()` in `R/alpha_gam.r` still read it with R's `terms()`.

### The functions

What mieco's own formulas called, outside those for mgcv, in the tests, help and
code (`formula_spec.txt`, 579 formulas) before this, and the guides under
`vignettes/`:

| | Uses | Now |
|:--|--:|:--|
| `ns()`, `splines::ns()` | 28 (+ 3 in guides) | in the core |
| `log()` | 13 | in the core |
| `log10()` | 1 (of `lm()`, in a test) | in the core |
| `poly()` | 3 | in the core |
| `cbind()` | 2, and `mantel_regression()`'s help | in the core, of columns by name |
| `factor()` | 1 (+ 3 in guides) | in the core, with `as.factor()`; of one argument |
| `I()` | 1 | in the core |
| `scale()`, `log2()`, `log1p()`, `exp()`, `sqrt()`, `abs()`, `bs()` | 0 | in the core: what a user of these methods would write next |
| `vec()`, `tr()`, `sc()`, `rank()`, `dist()`, `rep()`, `within()`, `seq_along()` | 28 | tests' own, for `lm()` as a reference, never given to mieco |

Not in the core, an error whose message says to add a column: `interaction()`
(`a:b` is the same model), `relevel()` and `factor(x, levels =)` (a property of the
column: set it in `data`), `ordered()` (it would change nothing now),
`as.numeric()` (of a factor it gives the levels' numbers, which is seldom meant),
`rank()`, `cut()`, `round()`, `sin()` and `cos()` (nobody used one). `sin()` and
`cos()`, for seasons, would be a line each, but want `pi`, which is no column.

| Function | Against R 4.3.3 | Tolerance tested | Worst seen, in random inputs |
|:--|:--|:--|:--|
| `log`, `log2`, `log10`, `log1p`, `exp`, `sqrt`, `abs`, `I()` | the same C functions | 1e-14 (1e-12 in the vectors, for other platforms) | 0 |
| `scale` | exact mean, compensated sum | 1e-12 | 4.4e-16 |
| `poly`, degree 1 to 3 | | 1e-13 | 5e-15 |
| `poly`, degree 4, 5 | | 1e-12, 1e-11 | 6e-14, 4.4e-13 |
| `poly`, degree 6 and more | not held to R's, which there can be another polynomial: off by 1.4 at degree 6 and 1.1 at 7, on 8 and 16 skewed values, where the core is within 1e-14 of the exact values (30,000 inputs gave R 6 such) | | |
| `poly`, new data, to degree 4 | relative | 1e-10 | 2.8e-13 |
| `ns`, `bs` | | 1e-12 | 7.2e-14 |
| `ns`, `bs`, new data beyond the range too | relative | 1e-12, 1e-11 | 1.1e-13, 1.1e-12 |
| `raw = TRUE`, `cbind`, `factor` | copies and powers | the vectors' 1e-12; names exactly | 0 |

Exact values: the recurrence in fractions (Python's), rounded at the end, on the
inputs where R and the core differed most. The sums are a small compensated sum
(Neumaier) in `formula_functions.c` and the two-sum of `mi_mean_exact()`; the
shared one of the core can replace both.

**New data** need the centre, the knots and the polynomials' recurrence of the
fit. They come with a design as a list of numbers by the call's text (`fit`),
which `da_design()` and `given_design()` return, and which `formula_matrix()`,
`given_design()` and, in C, the setting `fit` take back.

### What changed for a user of R

By decision 1: a function outside the set is an error; a variable of the R
session in a formula is an error (`knots = kn`, `I(x^p)`; `da_design()` refused
those already, `model_design()` and `given` took a single constant, or a vector);
`ns()` needs no `library(splines)`. By decision 2: the order of text levels in
`model_design()`, `given`, and the 40-odd places where a function grouped samples by
`factor()` of a text column (`sorted_factor()` now), in every locale but C;
ordered factors in `model_design()`, `batch_covariates()` and `given`. By the
others: `offset()`, the wording of errors, options. NEWS.md has them.

Two that no decision covers, both errors that were none: arithmetic or a
function that gives no finite number (`log(0)`) is refused by name where a model
is fitted, before the fit meets it; and `I(2)`, which R refuses in other words. And
fixed on the way: what 12 of the specification lists, and `~ .` in `lm_models()`.

### Tests

`tests/full/build/test-formula.r` (434 results) and
`tests/full/validation/test-formula.r`: 29 formulas, and 1,500 random ones with
functions among their variables on data frames of every kind of column, through
`da_design()`, `batch_covariates()` and `model_design()`, against
`model.frame()` and `model.matrix()` with mieco's rules for levels; the functions on
3,000 random inputs, and on new data beyond their range; each of 20 exported
functions refusing what it should, with its argument named; the rules on levels
and contrasts under other locales and options; model means against `predict(lm())`.
Both files, and the vectors', pass in R 3.6.3 and 4.5.2 as well.

Of the reference fixtures, six had an ordered factor (dune's `Moisture`, `Use` and
`Manure`; `moist`, `time`), which vegan codes by polynomials: `rda`, `cca`, `dbrda`,
`capscale`, `vif` and `permanova` (`by = "onedf"`). They are made anew by their
generators with vegan 2.7.8 asked for treatment contrasts
(`options(contrasts = )`). Eigenvalues, scores (but for the signs of some axes),
centroids and fractions came out as before to 1e-11: only the biplot scores, the
VIFs and the one-column tests of those factors differ.


## What is left

- Python and the command line: the first native function with a formula
  (`permanova()` or `da_lm()`) can call `mi_model_design()` or `mi_da_design()` as it
  is, rows, rank and warning flag included.
- The words of `mi_da_design_t`'s `deficient` flag are in R (`da_design()`).
- `na_rule()` and `split`, which take the names out of a formula before the design
  is made, still use R's parser and `all.vars()`; a native handler needs
  `mi_terms_names()` there.
- `gam_*()`: the random terms of `alpha_gam()`'s formula are read by R.
- Column names with a backtick are still refused by the wrappers' `groups` and
  `given` (`dist_test()`, ...): with `name_code()` escaping them, that check
  could go.

## Open decisions

None of the specification's. One to confirm: `as.factor(x)` drops the levels that
do not occur, as everything else in mieco does, where R's keeps them. I would
leave it.
