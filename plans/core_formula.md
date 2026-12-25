# Model formulas in the core

`src/core/formula.h`: `"~ a*x + Condition(b)"` and a data frame's node to
terms, a model frame and a design matrix with R's names, and mieco's own
functions on these. Status: 2026-12-25, built and tested; **no R function uses
it yet**: that waits for the open questions of
[formula_spec.md](formula_spec.md), section 11.

This is the second half of the two-team clean room (`formula_spec.md` is the
first). It was written from that document and its vectors
(`tests/full/expected/formula_spec.json`), and mieco's own R code (MIT). R's
source was not read, no function of R's printed, no other implementation of
such formulas opened, and R was not asked where the specification is silent:
such places are marked `spec:` in the code and listed
[below](#questions-for-the-specification). (As the first team says of itself:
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
| `formula_model.c` | `model_design()`, `da_design()`, `batch_covariates()`, `formula_random()`, `random_slope_z()`, `schema_model()` | 8; ported from mieco's R |
| `src/core_formula.c` | `C_core_formula`, for the tests only | |

A handler calls `mi_model_design()`, `mi_da_design()`, `mi_batch_covariates()`
or `mi_formula_random()`, or the four steps themselves (`mi_formula_design()`).
Each returns `MI_F_OK` or the kind of what is wrong, with the message, the
argument, the class and the columns in a `mi_formula_err_t`;
`mi_formula_raise()` makes the call's error of it. `mi_terms_node()` and
`mi_design_node()` give the results as nodes: a matrix with `dimnames`,
`assign` and `contrasts`, as R's. Nothing is static, no `long double` is used,
and a formula of any length is walked without recursion (parentheses nest to
some 400).

**A formula that holds a call** (`log(x)`, `ns()`): `MI_F_OUTSIDE`, with
section 2's message. The sister function of question 1, which takes R's own
design in place of a formula, needs nothing new: `mi_design_t` is what it
fills.


## How accurate

Every vector is run by `tests/full/build/test-core_formula.r`: text and
integers exactly, numbers to the bit but for two things.

| | Vectors | Pass | |
|:--|--:|--:|:--|
| `cases`: `terms-*`, `error-*` | 358 | 358 | stage and R's message |
| `cases`: `design-*` | 260 | 260 | bit-identical; polynomials within 7e-16 |
| `cases`: `corpus-*`, `random-*` | 876 | 876 | the same |
| `cases`: outside | 150 | 150 | the core's error |
| `names`, `codings`, `scope`, `drop`, `new_data` | 141 | 141 | polynomials within 1.1e-15 |
| `mieco` | 378 | 372 | and 6 with other words: below |

- *Polynomial contrasts* are computed as section 6.1 says, not as R does.
- *Means* (`model_design()` centres its columns) are the exact mean, rounded:
  the same on every machine, where R's come of `long double` sums on x86. In
  3,000 random columns they did not differ from R's in a bit, nor did
  `scale()`'s.
- The file does not keep the sign of a zero. The core has -0 where the product
  has.

The 6: `model_design-main-23`, `-47` and `da_design-main-24`, `-26`, where R
stops with an error of its own and section 11 (question 8) proposes the message
that the core has; and `schema_model-text-05`, `-07`, whose message goes on with
where R's parser stopped (`<text>:1:8: unexpected symbol ...`): the core's ends
at "is not a formula". One more passes but for its *warning*:
`da_design-main-25`, "The design is rank deficient", which needs a QR
decomposition and is left to the caller.

Beyond the vectors, `tests/full/validation/test-core_formula.r` has 2,750 random
designs against section 6.2's rule written out in R, the same formulas
respaced, 30,000 pieces of random text, and large formulas; `test_core.c` runs
253 vectors without R on every platform.


## Questions for the specification

What it does not say, with what the core does meanwhile. None is in the
vectors.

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


## Open decisions

The specification's (section 11), as the core has them today. All are the
owner's; nothing here stands in the way of either answer.

| | Now | The recommendation, if taken |
|:--|:--|:--|
| 1 functions in a formula | an error of the core's | as said above |
| 2 order of text levels | code points | done |
| 3 ordered factors | polynomials in `model_design()` and `batch_covariates()`, treatment in `da_design()` | one line each (`contrasts_ordered`) |
| 4 `options(contrasts =)` | not read | done |
| 5 letters | the table | done |
| 6 `I()` | arithmetic on numbers | done |
| 7 `offset()` an error | setting `no_offset`, off | turn it on in the handlers |
| 8 messages for R's raw errors | done, in the core | R's to follow |
| 9 plain words for "ExtractVars" | setting `plain_errors`, off | turn it on, compare stages only |
| 10 a limit of terms | setting `max_terms`, off | 10,000 in the handlers |

I would take all ten as recommended, 7, 9 and 10 at the moment the first
handler uses this, so that no result changes twice.


## What is left

- The first user: a native `permanova()` or `da_lm()` with a formula. It needs
  the design's rank and pivots too, which are the linear algebra's
  (specification, section 7), and `match_rows()`, which is not here: `rows`
  takes its answer.
- `design_basis()`, `condition_basis()`, and the rank checks of `da_design()`
  and `random_slope_z()`, for the same reason.
- `ancombc()`'s factors whose names need backticks are left out of
  `mi_da_design_t`'s `factors`, as in R (specification, section 12). When that
  is settled, the condition in `mi_da_design()` goes.
- The small rules of section 8.6 that are their functions' own: no
  interactions in `bioenv()` and `mantel_regression()`, `backward_select()`'s
  comparison of labels, `coda_lasso(given =)`'s intercept by name.
- `ns()` in the core, if the schema's splines are to work without R.
