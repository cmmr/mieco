# Formulas and design matrices without R: the specification

What R's `terms()`, `model.frame()` and `model.matrix()` do with a model
formula, as far as mieco needs it, and what mieco adds: enough to write the
core's own from, with the test vectors in
`tests/full/expected/formula_spec.json` as the definition of done. Status:
2026-12-25, the specification is complete, the C is written from it
([core_formula.md](core_formula.md)), and mieco's R functions use that. The
owner has decided the questions of section 11, and the 14 that the C left are
settled (11.2).

This is the first half of a **two-team clean room**
([README.md](README.md), "Licensing"). R is GPL and mieco is MIT, so mieco's
own implementation may not be written from R's source, nor by someone who has
read it for the purpose. One worker found out what R does and wrote it down
here. **Whoever writes the C works from this file and the vectors, and
nothing else of R's**: not `src/library/stats/`, not a printed function body,
not a port of it in another language (patsy and formulaic are under BSD and
MIT licences, but their rules differ from R's: they are no help here).

Contents: [1 Sources](#1-sources) · [2 Scope](#2-scope) ·
[3 From text to a tree](#3-from-text-to-a-tree) ·
[4 Terms](#4-terms) · [5 The model frame](#5-the-model-frame) ·
[6 The design matrix](#6-the-design-matrix) ·
[7 Aliased columns](#7-aliased-columns) · [8 mieco's own layer](#8-miecos-own-layer) ·
[9 The test vectors](#9-the-test-vectors) ·
[10 Versions, locales, platforms](#10-versions-locales-platforms) ·
[11 Open questions, decided](#11-open-questions-decided) · [12 Found on the way](#12-found-on-the-way)


## 1. Sources

Read:

- R 4.3.3's help pages: `formula`, `terms`, `terms.formula`, `terms.object`,
  `delete.response` (with `drop.terms`, `reformulate`), `factor.scope`
  (`drop.scope`), `model.frame`, `model.matrix`, `contrasts`,
  `contr.treatment`, `C`, `relevel`, `offset`, `na.fail` (`na.omit`),
  `.checkMFClasses` (`.getXlevels`), `factor`, `droplevels`, `I`, `Syntax`,
  `Quotes`, `make.names`, `NumericConstants`, `Reserved`, `all.names`,
  `interaction`;
- "An Introduction to R", section 11.1 with 11.1.1, and the operator and
  constant sections of the "R Language Definition";
- mieco's own R code (MIT, the owner's) and tests.

Chambers & Hastie (1992) and Wilkinson & Rogers (1973) were not consulted
themselves, only through what those pages say of them.

Everything else is from **experiments**: calling the functions on chosen
formulas and data, and recording what they returned, in R 4.3.3, 3.6.3 and
4.5.2. No source of R was opened, no function of R printed or deparsed. (The
worker was a language model, which may have met R's source, as much else, in
its training: so nothing is stated here from recollection, only what the pages
above say or an experiment showed.)

How the rules were checked: a throwaway implementation, written from the rules
below and from nothing else, was compared with R on 36,000 random formulas
(factors, text, logical, ordered and numeric columns, `offset()`, `I()`,
missing values, `keep.order`; two in three with a design matrix or its
error) and 2,400 with a response. None differed in labels, order, intercept,
response, codes, column names, `assign`, `contrasts` or rows, and the values
agreed to 2e-16. The same was done for sections 4.7, 6.5 and 8 (but for the
parts of 8.6) on the vectors' cases. It is not in the repository, and whoever
writes the C should not ask for it.


## 2. Scope

### Accepted

| | |
|:--|:--|
| Operators | `~`, `+`, `-`, `:`, `*`, `/`, `%in%`, `^` (also written `**`), `( )`, unary `+` and `-` |
| Intercept | `1`, `0`, `-1`, `+0`, ... (4.3) |
| Names | syntactic, or anything in backticks (3.2) |
| `.` | every column of `data` that the left side does not name (4.2) |
| `Condition(...)` | mieco's: what to adjust for (8.2) |
| `(expr \| group)`, `(expr \|\| group)` | mieco's: a random term, split off before anything else (8.4) |
| `I(...)` | arithmetic on numeric columns (5.4) |
| `log(x)`, `log(x, base)`, `log2`, `log10`, `log1p`, `exp`, `sqrt`, `abs`, `scale`, `poly`, `ns`, `bs`, `cbind`, `factor`, `as.factor` | the functions that the core defines and runs (5.5), with their package's name before them or not (`splines::ns(x, 3)`) |
| `offset(...)` | parsed, and dropped from the design (4.6). In mieco's own functions an error: see 11 |

### Rejected

Everything else R accepts in a formula: a **call of any other function**
(`rank(x)`, `relevel(a, "q")`, `s(x)`, `interaction(a, b)`), comparisons and
logic (`x > 2`, `!l`, `a & b`), `$`, `[`, `{`, other `%op%`. R treats each as one
variable, whose name is the call's text, and evaluates it. A core without R
cannot, and mieco's R functions do not either, so that a formula means the
same in every binding (11.1, question 1). The error names the part and says
what a formula can hold:

> `` `formula` can't hold `rank(x)`: a formula takes columns of `data`, arithmetic on them in I(), and the functions log(), log2(), log10(), log1p(), exp(), sqrt(), abs(), scale(), poly(), ns(), bs(), cbind() and factor(). Add the values to `data` as a column of their own, and name that. ``

with the offending part written as in 3.3 where it can be, else as the user
wrote it. The vectors with `"outside"` are such formulas, with the terms R
finds: the core raises an error for all of them. `alpha_gam()` is the exception:
its formula is mgcv's (`s()`, `te()`), and R evaluates it.

A left side (`y ~ a`) is accepted and ignored by mieco, except where a
function says that it must not be there (8.6).


## 3. From text to a tree

### 3.1 Tokens

The text is UTF-8. It must be exactly one expression whose outermost operator
is `~`, with one operand (`~ rhs`) or two (`lhs ~ rhs`).

- **Space**: blanks, tabs and form feeds separate tokens. `#` starts a comment
  to the end of the line.
- **Newlines** are space inside `( )`, at the start, and wherever the
  expression so far is not complete (after `~` or an operator). Where it is
  complete, a newline outside parentheses ends it, and anything but space
  after it is an error: `"~ a +\n b"` is `~ a + b`, `"~ a\n+ b"` is an
  error. A `;` always is.
- **Names**: a letter or `.`, then letters, digits, `.` and `_`; but not `.`
  followed by a digit (which is a number: `.5`). A reserved word (3.2) is not
  a name.
- **Names in backticks**: everything to the next backtick, with the escapes
  `` \` ``, `\\`, `\n`, `\t`, `\"`, `\'` (and R's other single-letter,
  octal and `\x` escapes; `\u` is an error there). An empty name
  (two backticks) is an error. `` `a` `` and `a` are the same name.
- **Numbers**: `12`, `1.5`, `.5`, `5.`, `1e5`, `1E-5`, `0x1F`, each
  optionally with a suffix `L`, which changes nothing here (but see 3.3).
  `2a` is an error.
- **Operators**: `~ + - * / ^ ** : | || ( ) ,` and `%...%` (from `%` to the
  next `%` on the line; only `%in%`, in lower case, is a formula's).
- **Strings** in `'` or `"` are tokens, but no formula of 2 has one.

### 3.2 Names that need backticks

A name is **syntactic** when it

- is not empty, starts with a letter or a `.`, and has only letters, digits,
  `.` and `_`;
- does not start with `.` and a digit (`.2way`), and
- is not reserved: `if else repeat while function for in next break TRUE FALSE
  NULL Inf NaN NA NA_integer_ NA_real_ NA_complex_ NA_character_`.

`T`, `F`, `I`, `offset`, `..a` and `.a` are syntactic. (`...`, `..1` and the
like count as syntactic too, but R cannot look them up as columns: reject
them.)

*Letters*: `A-Z a-z`, and beyond ASCII, where R asks the C library, the
characters that Unicode calls Alphabetic (categories L* and Nl, and
Other_Alphabetic: vowel signs, circled letters) and decimal digits of other
scripts (Nd), which count as letters even at the start. So `é`, `名前`, `ª` and
`ⅷ` are syntactic; `x²`, `½`, `a–b`, a no-break space, a combining accent and an
emoji are not. The vectors' `letters` lists the ranges as glibc 2.39 has them; see
11 for what the core should carry. ASCII digits alone are digits.

**Writing a name as code** (R's term labels; `name_code()` in mieco): as it is
when syntactic; else between backticks, with `` ` `` as `` \` ``, `\` as
`\\`, and control characters as `\a \b \f \n \r \t \v`, others as three octal
digits (`\001`, `\177`). Other characters stand as they are, quotes too:
`` `it's` ``.

### 3.3 The tree, and its text

Precedence, from tightest to loosest:

| | Operators | Associates |
|:--|:--|:--|
| 1 | `^` `**` | to the right |
| 2 | unary `+` `-` | |
| 3 | `:` | to the left |
| 4 | `%in%`, any `%op%` | to the left |
| 5 | `*` `/` | to the left |
| 6 | binary `+` `-` | to the left |
| 7 | `\|` `\|\|` | to the left |
| 8 | `~` | |

So `a*b:c` is `a*(b:c)`, `a*b %in% c` is `a*(b %in% c)`, `a:b %in% c` is
`(a:b) %in% c`, `a/b*c` is `(a/b)*c`, `a + 1 | g` is `(a + 1) | g`, `-x^2` is
`-(x^2)`, `2*-x` is `2*(-x)`. The right operand of a binary operator may start
with a unary one (`x^-1`, `a:-b`); such an operand then reaches as far as
unary minus binds: `2^-3^2` is `2^(-(3^2))`. A name followed by `(` (spaces
allowed) is a call, with arguments separated by commas.

**The text of an expression** is needed for `I()` and the functions of 5.5,
`offset()`, `Condition()` and random terms, which are named by their text. It is made from the tree, so
that however the user spaced it, one expression has one text:

- names as in 3.2; `( )` kept as written, none added;
- `+ - * | || %in%` with a space on each side; `/ ^ :` and `%% %/%`
  without; unary `+` and `-` against their operand; `**` as `^`;
- calls as `f(a, b)`, arguments joined by a comma and a space, those with a
  name as `degree = 2`, in the order in which they were written, and a
  package as `splines::ns(x, 3)`: `poly( x,degree=2 )` is `poly(x, degree =
  2)`;
- numbers with at most 15 significant digits: the fewest digits that give
  the same value as 15 do; in fixed or scientific notation, whichever is
  shorter, fixed when equal; the exponent with a sign and at least two
  digits. `0.1`, `.5` → `0.5`, `5.` → `5`, `100000` → `1e+05`, `123456` →
  `123456`, `250000` → `250000`, `0.0001` → `1e-04`, `0.00012` → `0.00012`,
  `0x10` → `16`, `1e15` → `1e+15`. (Whole numbers of 16 digits or more are not
  specified.) In term labels a suffix `L` is gone (`I(x*2L)` is `I(x * 2)`); in
  the text of a random term it is kept.

So `I( x+z*2 )` is `I(x + z * 2)`, `I(x/z^2)` is `I(x/z^2)`, and
`Condition( a+b )` is `Condition(a + b)`. Group `terms-arithmetic` has 44 of
these. (R breaks the text of one call after some 500 characters with a newline
and four spaces. Don't.)


## 4. Terms

### 4.1 What a model is

A formula gives

- its **variables**: the distinct names and calls in it, in the order in which
  they first appear, reading left to right, *the left side first*, and
  including those that only stand after a `-`;
- its **terms**, in order. A term is a non-empty *set* of variables. Its
  **label** is its variables' texts joined by `:`, *in the order of the
  variables, not as written*: in `~ a + b + b:a` the last term is `a:b`; in
  `~ b:a + a + b`, `b:a`. Its **order** is the number of its variables;
- the **intercept**: 1 or 0;
- the **response**: 1 when there is a left side (it is then variable 1),
  else 0; and
- the positions of the variables that are **offsets**.

Two variables are the same when their text (3.3) is the same.

The left side is *one* variable, whatever it is: `cbind(y, z)`, `y + z`,
`` `Body Site` ``. If the right side has a variable of the same text, that is
the same variable, and `y ~ y + a` has a term `y` (mieco removes the left side
first, so this does not arise there). A string on the left is an error,
"invalid term in model formula".

### 4.2 Evaluating the right side

Walk the tree; each node gives an ordered list of distinct terms. Write `L`,
`R` for the lists of a node's operands, `∪` for "append those not yet in the
list", and `U(X)` for the union of all the variables of all the terms of `X`.
Evaluate the left operand first. *Every list keeps first occurrences.*

| Node | Its list |
|:--|:--|
| a name, or a call | the one term of that one variable |
| `.` | one term per column of `data`, in the order of the columns, leaving out every column that the left side names, anywhere in it. In place, where the `.` stands |
| `1`, `0`, `NULL` | the empty list; and see 4.3 |
| `( e )`, `+ e`, `~ e` | that of `e` |
| `e + f` | `L ∪ R` |
| `e - f` | the terms of `L` that are not in `R` |
| `- e` | the empty list |
| `e : f` | `l ∪ r` for each `l` of `L`, and within it each `r` of `R` |
| `e * f` | `L` if `R` is empty; else, if `L` is empty, empty; else `L`, then `R`, then `L : R` |
| `e / f` | `L` if `R` is empty; else, if `L` is empty, empty; else `L`, then `U(L) ∪ r` for each `r` of `R` |
| `e %in% f` | `L` if `R` is empty; else `l ∪ U(R)` for each `l` of `L` |
| `e ^ n` | `L` crossed with itself: start with `S = L`; `n - 1` times, `S = S : L` |

Notes, each tested:

- A term is a set, so `a:a` is `a`, `a*a` is `a`, and `S : L` in `^` contains
  `L` and all lower orders: `(a + b)^2` is `a`, `a:b`, `b` before the sort of
  4.4. Stop early when `S` no longer changes.
- `/` nests in the *whole* left side: `(a + b)/c` is `a + b + a:b:c`, and
  `a/b/c` is `a + a:b + a:b:c`. `a/(b + c)` is `a + a:b + a:c`.
- `%in%` uses the whole *right* side: `a %in% (b + c)` is `a:b:c`, but
  `(a + b) %in% c` is `a:c + b:c`. R's help says that `a + b %in% a` "expands
  to" `a + a:b`; `b %in% a` alone has the label `b:a` (variables in their order).
- The empty lists: `a:1` gives nothing, `1:a` nothing, `a*1` gives `a`, `1*a`
  nothing, `a/1` gives `a`, `1/a` nothing. An intercept in a product
  contributes no main effect: `a:(1 + b)` is `a:b` alone, `a/(1 + b)` is
  `a + a:b`, `(1 + a)*(1 + b)` is `a*b`.
- `-` takes out exactly the terms its right side expands to: `a*b - a` keeps
  `b` and `a:b`; `a*b - a %in% b` takes out `a:b`; `a - (b - a)` takes out only
  `b`. A term taken out can come back: `a + b - a + a` is `b + a`. Removing
  a term that isn't there does nothing.
- `n` must be written as a plain number (no parentheses, sign, name, string or
  `TRUE`); it is truncated to a whole number, which must be 2 or more.
  `(a + b)^1`, `^0`, `^1.5`, `^(2)`, `^c`, `a^2^2`: the error "invalid power in
  formula". `(a + b)^2.5` is `^2`.
- Any number other than 0 and 1, `NA`, `Inf` and strings: the error "invalid
  model formula in ExtractVars". `1.0`, `1e0`, `1L`, `0x1` are 1. `TRUE` is
  1 and `FALSE` 0 (`T` and `F` are names).
- `.` without `data`: the error "'.' in formula and no 'data' argument".
  Two columns of the same name: "duplicated name 'a' in data frame using
  '.'". A `.` inside a call is not expanded. If the left side names every
  column, `.` is the empty list.

### 4.3 The intercept

There is one, 1 at the start. Reading the right side *left to right*, each `1`
sets it to 1 and each `0` to 0, and the other way round where the number stands
under an odd number of minus signs (unary, or the right side of a binary one).
Nothing else matters: neither what the number is multiplied with nor whether
the terms around it survive.

| | |
|:--|:--|
| `a - 1`, `0 + a`, `a + 0`, `a:0`, `(a - 1)*b`, `-(1 + a)` | 0 |
| `0 + a + 1`, `a - 1 + 1`, `a - 0`, `a - 1 - 0`, `a - (b - 1)`, `0 + a:1`, `-(-1)` | 1 |
| `1 - (0 + 1)` | 0: the `0` sets 1, then the `1` sets 0 |

`NULL` leaves it alone. (In `^`, the operand counts once.)

### 4.4 Order

The terms are sorted by order (main effects, then pairs, ...), keeping the
order of 4.2 among those of the same order. That is all. (R's
`keep.order = TRUE` leaves the sort out. mieco never uses it; six vectors
have it, as `keep_order`, for whoever wants to check 4.2 by itself.)

### 4.5 The `factors` matrix

Variables in rows (with the response's, all 0, and with variables whose terms
were removed), terms in columns, in the order of 4.4. An entry is

- **0**: the variable is not in the term;
- **1**: it is, and is coded by contrasts;
- **2**: it is, and is coded in full, by one column per level.

> Take the variable `v` out of the term `T`. The entry is **1** if what is left,
> `T \ {v}`, is empty, or is contained in (a subset of, or equal to) some
> *earlier* term; else **2**.

"Earlier" is by the order of 4.4. Note that it need not *be* an earlier term:

| Formula | Terms | Codes |
|:--|:--|:--|
| `~ a*b` | `a`, `b`, `a:b` | `a:b`: a 1, b 1 |
| `~ a:b` | `a:b` | a 2, b 2 |
| `~ a + a:b` | `a`, `a:b` | `a:b`: a **2** (`b` is nowhere), b 1 |
| `~ a:b + b:c` | `a:b`, `b:c` | `b:c`: b 2 (`c` is nowhere before), c **1** (`b` is within `a:b`) |
| `~ a:b + a:c + b:c` | | `b:c`: b 1 (`c` is within `a:c`), c 1 |
| `~ a + b:c` | | `b:c`: 2, 2 |
| `~ x + x:a` (x a number) | | `x:a`: x 2, a 1 |
| `~ x:a` | | a 2: a slope for every level |

The rule knows nothing of the variables' types: numbers get codes too, which
the design does not use (6.2). It does not know about the intercept either:
that is 6.2's business.

### 4.6 Offsets

A call of `offset` with that very name (not `stats::offset`) is an offset,
wherever it stands, even after a `-`. Any term containing an offset is dropped,
after 4.2 and before 4.4: `a*offset(z)` is `a`. The variable stays among the
variables, so that a missing value in it still leaves its row out (5.2). A left
side `offset(z)` is a response, not an offset.

### 4.7 Changing a model

**Without some of its terms** (R's `drop.terms()`, on which mieco's
`Condition()` rests): the model is *made again* from the labels of the terms
that are left, joined by `+` in their order, with `- 1` if there was no
intercept, and with the offsets. This is not the same as deleting columns: the
variables are now in the order in which the *labels* show them, so that labels,
the order of columns, and codes can change.

| | Before | After dropping `Condition(b)` |
|:--|:--|:--|
| `~ x:a + a + Condition(b)` | variables x, a; terms `a`, `Condition(b)`, `x:a` | variables a, x; terms `a`, **`a:x`** |

(With `Condition(b)` left out by hand, `~ x:a + a` has the label `x:a`.)

**Which terms can be dropped** (`drop.scope()`; mieco's `by = "margin"`): those
that are not a proper subset of another term, in their order. `~ a*b + c`: `c`,
`a:b`. The intercept is never among them.

**From labels** (`reformulate()`): join by ` + `, add `- 1` for no intercept,
parse.


## 5. The model frame

### 5.1 What is looked up

Every *variable* of 4.1, also those whose terms were removed and the offsets:
`~ x + a - a` still reads `a`, still leaves out rows where `a` is missing, and
still fails when `a` has one level. In R a name that is not a column of `data`
is looked for in the formula's environment, so that `T` and `pi` are found; the
core has columns only (8.1).

| Column | Kind | Levels |
|:--|:--|:--|
| numeric (double, integer) | number: one column | |
| logical | category | `FALSE`, `TRUE`, always both |
| character | category | its distinct values, sorted (5.3) |
| factor | category | its own levels, in their order, used or not |
| ordered factor | category, ordered | the same |

(A numeric matrix column gives one column per column of its own; dates and
times count as their numbers.)

### 5.2 Missing values

A row is missing when any variable of the frame (5.1) is `NA` or `NaN` there;
`Inf` is not missing. R's default, `na.omit`, leaves such rows out (vectors
without `na`, whose `rows` lists the rows kept); `na.fail` is an error,
"missing values in object" (`"na": "fail"`); `na.pass` keeps them
(`"na": "pass"`): in the design, a missing number is missing, and a missing
category makes *every* column that involves it missing in that row, contrasts
and full coding alike.

mieco's rule for missing metadata is its own (`?mieco_missing`) and comes
first: by the time a design is made there are no missing values, or it is an
error (8.1). A core used only through mieco needs only `na.fail`. The `NA`
*level* of a factor (`addNA()`) is a level like any other, written `NA` in
column names (`na_levNA`).

**When levels are counted.** Leaving out rows does not drop a factor's unused
levels; but the levels of a *character* column are those of the rows that are
left. A factor whose level is lost keeps an all-zero column; a text column does
not.

### 5.3 The order of a text column's levels

R sorts them **in the locale's order**: in English `a`, `B`, `C`; in the C
locale `B`, `C`, `a`. Since the first level is the reference, the coefficients
themselves depend on the machine's settings. The core sorts by the bytes of
the UTF-8 text (code points: the C locale's order), as `da_design()` already
does and as all the vectors have it: digits before capitals before small
letters, `"-1"`, `"10"`, `"9"` in that order. See 11.

**`relevel(x, ref)`**: `ref` first, the others in their order after it.
(mieco's use: `deseq2()`'s contrasts.)

### 5.4 `I()`

Inside `I( )`, `+ - * / ^ %% %/%`, `( )`, numbers and names have their ordinary
meaning, row by row, in double precision; a logical column counts as 0 and 1.
Precedence is as in 3.3 (`%%` and `%/%` with `%in%`: above `*`). `x^2` is
`x*x`, to the bit; other powers are the C library's `pow()`. `x %% y` has the
sign of `y`, and with `x %/% y` it makes a pair: `y*(x %/% y) + x %% y` is `x`,
so that `1 %/% 0.1` is 9, as `1 %% 0.1` is 0.1 less a little (not the floor of
the quotient, which rounds to 10). An infinite `y` gives `x` and 0 where the signs
agree or `x` is 0, else `y` and -1; an infinite `x`, `NaN` and `x/y`. (R's
remainder is not exact where the quotient is large, and its help says that such
results depend on the platform; the core's is, `fmod()`'s.) A missing operand gives a
missing value (but `x^0` is 1, and `1^y` is 1, whatever the other is), and so
do `0/0` and `x %% 0`; `1/0` and `1 %/% 0` are `Inf`, and pass. The result is one numeric
variable, named by its text, `I(x^2)`: column `I(x^2)`, label `I(x^2)`.

In R `I(a)` of a factor is that factor, coded as such, and `I(x > 2)` a logical
one. The core takes numbers only (11): a text or factor column inside `I()` is
an error. So is an `I()` that names no column, `I(2)`, which R refuses as well
("variable lengths differ").

### 5.5 Functions

Added 2026-12-25, for the owner's second decision on question 1 (11.1): the
functions that a formula may call are those that the core defines and runs. How
they were found: the help pages of the functions named here (R 4.3.3), the
values that they return, and textbooks (named in `formula_functions.c`); no
source of R was opened. A definition below that the help does not give was a
hypothesis, held to R's output on thousands of random inputs in R 3.6.3, 4.3.3
and 4.5.2 before it was written down.

**The call.** The first argument without a name (or `x = `) is the values: an
arithmetic expression of numeric columns, in which the functions with one
number per row, and `scale()` and `I()`, may stand too: `log(n/p)`,
`poly(sqrt(x), 2)`. The others are matched by their full name, then by position,
and must be constants: numbers, arithmetic on numbers (`exp(1)`), `c()` of
some, `TRUE`, `FALSE`, or `NULL` for "not given". A variable there is an error in
the core (R looks it up). The variable's text, and so its label and the start of
its columns' names, is the call's (3.3).

| Function | Arguments | Gives |
|:--|:--|:--|
| `log` | `base` | natural logarithms; for bases 2 and 10 `log2()` and `log10()`, else `log(x)/log(base)` |
| `log2`, `log10`, `log1p`, `exp`, `sqrt`, `abs` | | C's functions |
| `scale` | `center`, `scale` | `x` less its mean (or the number `center`; not with `FALSE`), divided by the root of its sum of squares over n - 1 (or by the number `scale`; not with `FALSE`). Without a centre, the sum of squares is about 0 |
| `poly` | `degree`; `raw`, by name only | below |
| `ns` | `df`, `knots`, `intercept`, `Boundary.knots` | below |
| `bs` | `df`, `knots`, `degree`, `intercept`, `Boundary.knots` | below |
| `cbind` | names of numeric columns, only | those columns, with their names as suffixes |
| `factor`, `as.factor` | none | a category (below) |

**Columns' names.** One column has the call's text alone (`poly(x, 1)`); of
several, each has its number after it: `poly(x, 2)1`, `ns(x, 3)2`. In an
interaction they come as a category's columns do (6.2), the first variable's
fastest.

**Missing values** stay missing, and count for nothing in what the others
make of all the values (means, polynomials, knots). (R's `poly()` refuses
them.) A function that gives no finite number for a finite value (`log(0)`,
`log(-1)`) gives an infinite or missing one, as R; mieco's own functions make an
error of it (8.1).

**`poly(x, d)`**: the polynomials of degree 1 .. d in `x`, orthogonal over the
observed values to each other and to the constant, with a sum of squares of 1
and a positive leading coefficient: section 6.1's construction, on the values.
`d` must be less than the number of different values. `raw = TRUE`: `x`, `x^2`,
..., `x^d`. *New values* take the three-term recurrence of orthogonal
polynomials, with the constants of the fit.

**`bs(x, ...)`**: the B-splines of degree `degree` (3) on the interior knots
and the two boundary knots, each of these `degree + 1` times, by the recurrence
of Cox and de Boor; the first of them is left out unless `intercept = TRUE`. The
boundary knots are the smallest and the largest value. With `df`, there are
`df - degree - intercept` interior knots, at the quantiles (type 7) `j/(k + 1)`
of the values within the boundary; with neither `df` nor `knots`, none. *Knots
on the boundary*, where many values are equal, are moved inside (R 4.3.0 and
later; before, they stayed): those on the lower one to it plus an eighth of the
distance to the next knot above; then those on the upper one, likewise, down.
All of them on one boundary: an error. (R's quantiles are sometimes a rounding
off the boundary, 12 less 2e-15, and then a knot is left there; the core's are
not, so that such a knot moves too: about one in 1,000 inputs of many ties.) New
values beyond the boundary take the
polynomial of the nearest piece.

**`ns(x, ...)`**: cubic B-splines as above (the first left out unless
`intercept`), and of their combinations those whose second derivative is 0 at
both boundary knots: `B Q2`, `Q2` the columns after the second of the full `Q`
in the QR decomposition (Householder's, as R's `qr()`) of the 2 x K matrix of
these second derivatives, transposed. `df - 1 - intercept` interior knots. Beyond
the boundary the columns go on as straight lines.

**`factor(x)`**: a category of the column's different values: numbers in
their order, by their text in 15 digits (3.3; two numbers of one text are one
level); text by code point (5.3); a factor's levels, only those that occur; an
ordered factor stays ordered; a logical, those of `FALSE` and `TRUE` that
occur. The variable is `factor(year)`, its columns `factor(year)2020`, and the
levels of a fit (6.5) go by that text.

**How close to R** (4.3.3, x86-64): logarithms, roots, `exp()`, `abs()`,
`raw` powers, `cbind()` and `factor()` the same numbers; `scale()` within 5e-16; `ns()` and
`bs()` within 8e-14 on 4,000 random inputs of 5 to 120 values, `poly()` within
4e-13 up to degree 5. At higher degrees R's own `poly()` is not exact: compared
with the polynomials in exact fractions, it was off by 4e-10 at degree 8 on
the worst of these inputs, and gave altogether other columns (off by 1) at
degree 9, and at 6 and 7 for some sets of 8 to 16 very skewed values; the
construction here was off by 1e-14 at most.


## 6. The design matrix

### 6.1 Coding a category

With levels `l_1 .. l_n` (n at least 2, else the error "contrasts can be
applied only to factors with 2 or more levels", which R raises for *any*
category of the frame but the response, in use or not; a logical column never
has it):

**In full**: `n` columns, column j is 1 where the value is `l_j`, else 0. Its
suffixes are the levels. Always these, whatever the contrasts.

**By contrasts**: `n - 1` columns, by

| Contrasts | Column j (j = 1 .. n-1), for level i | Suffixes |
|:--|:--|:--|
| `contr.treatment` | 1 if i = j + 1, else 0 | the levels but the first |
| `contr.SAS` | 1 if i = j, else 0 | the levels but the last |
| `contr.sum` | 1 if i = j; -1 if i = n; else 0 | `1`, `2`, ... |
| `contr.helmert` | -1 if i ≤ j; j if i = j + 1; else 0 | `1`, `2`, ... |
| `contr.poly` | the orthonormal polynomial of degree j | `.L`, `.Q`, `.C`, `^4`, `^5`, ... |

Unordered categories, text and logical columns get R's first option of
`options("contrasts")`, `contr.treatment` by default; ordered factors its
second, `contr.poly`.

*`contr.poly`*: on the scores 1 .. n, the polynomials of degree 1 .. n-1 that
are orthogonal to each other and to the constant, each with sum of squares 1
and a positive leading coefficient. So for n = 3: (-1, 0, 1)/√2 and
(1, -2, 1)/√6. Compute them by orthogonalizing `score × previous column`
against all the columns before it, twice, with centred scores; that is within
1e-15 of the exact values for every n to 95. **R's own are not exact**: they
are within 4e-15 up to n = 10, 1e-12 at 15, 5e-11 at 20, and at n = 30 they are
a different basis altogether (off by 0.67). The vectors go to n = 7. Do not
imitate R's rounding; compare to 1e-12. (R refuses n above 95: "orthogonal
polynomials cannot be represented accurately enough for 95 degrees of
freedom".)

**Which of these mieco can reach.** Treatment contrasts, for every category,
ordered or not (11.1, questions 3 and 4). Neither `options("contrasts")` nor a
factor's own `contrasts` attribute is read. The others are in the core as
settings, for whoever wants R's behaviour of them; nothing of mieco's asks for
them. (Until 2026-12-25 `model_design()`, `batch_covariates()` and the `given`
of `coda_lasso()` and `cross_assoc()` took R's options, and so gave an ordered
factor polynomials.)

### 6.2 The algorithm

    X = a column of ones, "(Intercept)", assign 0        if the intercept is 1
    first = (the intercept is 0)
    for each term T, in order, numbered k = 1, 2, ...:
        code[v] = the factors matrix's entry (4.5) for each category v of T
        if first and T has a category:
            code[the first category of T] = 2
            first = false
        block = one column of ones, with an empty name
        for each variable v of T, in the order of the variables (4.1):
            part = v itself, named by v                  if v is a number
                 = its columns, v + 1, v + 2, ...        if v has several (5.5)
                 = its columns in full,  v + level       if code[v] is 2
                 = its contrasts' columns, v + suffix    if code[v] is 1
            block = for each column p of part:           (the outer loop)
                        for each column b of block:      (the inner one)
                            b * p, named b ":" p
        append block to X, each column with assign k

- **No intercept.** The first term, in the order of 4.4, that has a category at
  all is coded in full. Main effects come first, so that is usually the first
  *categorical main effect*, as R's documentation has it: `~ x + a + b - 1` has
  all levels of `a`, contrasts of `b`. But where no category has a main effect
  it is an interaction: `~ x + x:a - 1` has `x`, `x:ap`, `x:aq`, `x:ar`
  (aliased with `x`, and so R returns it), where `~ x + x:a` has `x`, `x:aq`,
  `x:ar`. Only one term is affected: `~ x + x:a + x:b - 1` has contrasts of
  `b`. (Its first category is always the one whose code changes: in such a term
  of two categories both codes are 2 already.) The `factors` matrix itself
  does not change.
- **The order of columns.** The variable that comes first *in the formula*
  varies fastest: `a:b` is `ap:bu`, `aq:bu`, `ar:bu`, `ap:bv`, ... whichever
  way the term was written.
- **Values.** Products of the parts, in the order shown.
- **No columns.** `~ 0` gives a matrix with rows and no columns.

### 6.3 Column names

A variable's part of a name is its name **as code** (3.2), with the suffix
stuck on, and the parts joined by `:`. Suffixes are never quoted:

| | |
|:--|:--|
| `(Intercept)` | the intercept |
| `aq`, `x`, `aq:bv`, `aq:x` | |
| `lTRUE`, `lFALSE` | a logical column `l` |
| `` `Body Site`skin (dry) `` | column `Body Site`, level `skin (dry)` |
| `` `Age (yr)` ``, `` `Body Site`oral:`Age (yr)` `` | |
| `odda:b`, `odd` | levels `a:b` and the empty text, of a column `odd` |
| `o.L`, `` `Dose (mg)`^4 `` | polynomials |
| `I(x^2)`, `I(x^2):aq` | |

Names can therefore coincide, or be ambiguous (`a:b` can be a level or an
interaction). Nothing is made unique. Use `assign`, not names, to find a
term's columns.

### 6.4 Attributes

- `assign`: each column's term, an index into the labels; 0 for the intercept.
- `contrasts`: for each category of the frame but the response, in the order of
  the variables, the name of its contrasts, *also when it is only used in full,
  or in no term*. Its names are column names as they are, not as code
  (`Body Site`). None: no attribute.

### 6.5 New data with the levels of a fit

R keeps each category's levels (`.getXlevels()`: text and factors, ordered
or not, but **not logical columns**, whose levels are always both) and gives them back
with `xlev`. The new values are matched to those levels, by name, whatever
their type: a text column, or a factor with other levels, becomes a factor
with the fit's levels, in their order, all of them. A value that is none of them is
an error: "factor a has new levels new" (several joined by `, `, sorted; the
word is always "levels"), in the rows that are kept. A number is matched by its
text. An ordered factor of the fit is ordered only if the new column is.
mieco uses this in `coda_lasso()`'s prediction and `lm_grid()`.

The functions of 5.5 that depend on all the values take the fit's constants: the
centre and scale, the polynomials' recurrence, the knots (R's `predvars`). The
core gives them as a list by the call's text (`mi_fit_node()`), and takes them
back as a setting (`fit`).


## 7. Aliased columns

The design keeps every column, also those that are combinations of others:
`~ a + a:b + b`, `~ x + I(2*x)`, a level that occurs in no row (all zero), an
interaction's empty cell, `~ x + x:a - 1`. **Finding the rank, and which
columns to drop, is the fit's business**, not the formula's. In mieco:
`design_basis()` and `condition_basis()` take `qr(tol = 1e-7)`'s pivots;
`da_design()` warns ("The design is rank deficient: ..."). Group
`design-aliased` has examples.

(mieco's designs are smaller than R's in one way: `model_design()` drops unused
levels first, so an unused *level* gives no column there.)


## 8. mieco's own layer

Described from mieco's own code of 2026-12-25, `R/design.r`, `R/da_design.r`,
`R/batch_correct.r` and `R/names.r`, and with the decisions of section 11, as it is
in the core since (`formula_model.c`), whose functions those of R now call. In the messages, columns are
listed as `'a', 'b'`, the first five and then `and 3 more` (`name_list()`).
Errors are of class `mieco_input_error` with the argument at fault, `arg`,
except as said. The JSON's `mieco` part has all of this. Another argument that takes a formula
(`given`, `reduced`, `phi_formula`) stands in the messages for `` `formula` ``.

All of them have treatment contrasts for every category, text levels by code
point, no `offset()`, no more than 10,000 terms, and the plain words of 11.1
(question 9) for the errors of section 4.

### 8.1 What every formula goes through

1. **Text.** With a `~`, it is parsed. Without one (in `da_design()` and
   `batch_covariates()`; the exported functions that call `model_design()` do
   it themselves, with `text_formula()`): the exact name of a
   column of `data` stands for that column (`"Body Site"`); else a `~` is put
   before it. Text that does not parse, or is not a formula:
   `` `formula` must be a formula, such as `~ treatment + ph`. ``
   (`` `~ status + age` `` in `da_design()`; `` must be a one-sided formula, such as `~ disease + age` ``
   in `batch_covariates()`), followed by the hint of 8.5.
2. **The left side is removed**, before anything looks at it. So it need not
   exist, and `y ~ .` *includes* `y`.
3. **Terms**, with `data`'s columns for a `.`. An error of section 4 that does
   not name `` `formula` `` itself becomes `` Invalid `formula`: `` and that
   message.
4. **Not found**: every name in the formula, wherever it stands (inside
   `Condition()`, `I()`, `offset()`, after a `-`), must be a column:
   `` Not found in `data`: 'nobody', 'nothing' ``, then the hint after a full
   stop. (There is no environment. Until 2026-12-25 R's `model_design()` let pass
   a name whose value in the formula's was a single constant.)
5. **Missing values** in any of those columns:
   `` Missing values (NA) in `data` column: 'x' `` (`columns: 'a', 's'`),
   `arg` `data`, class `mieco_na_error`, with the columns as field. `NaN`
   counts. Functions leave out such samples *before* this, with a warning
   (`na_rule()`), so this is for callers that did not.
6. **Infinite values** in a numeric one: `` Infinite values in `data` column: 'z' ``.
7. **Functions and arithmetic** that give no finite number where their columns
   are finite: `` `log(x)` in `formula` is not a number in some samples, as log(-1) and 0/0 are not. ``,
   `` ... is infinite in some samples, as log(0) and 1/0 are. ``

In this order, over all the variables: names not found first, then missing
values, then infinite ones.

### 8.2 `model_design()`: PERMANOVA, constrained ordination, `varpart()`, `forward_select()`, ...

- No formula at all: every column of `data` (`~ .`), without the column that
  `strata` names.
- Rows are matched to the samples (`match_rows()`), then **unused levels of
  factors are dropped** in every column.
- **`Condition(...)`**: a call with exactly that name. Its arguments are
  formulas themselves: `Condition(a + b)`, `Condition(a, b)` and
  `Condition(a) + Condition(b)` are all the conditions `~ a + b`, with their own
  terms, codes and intercept rule (`Condition(0 + b)` has all levels of `b`).
  Expand `.` nowhere in it (`'.'` is then "not found"). `Condition()` and
  `Condition(1)` condition on nothing.
  - In a term with anything else (`a:Condition(b)`, `a*Condition(b)`):
    `Condition() terms cannot be part of an interaction.`
  - The other terms are the model *made again without them* (4.7).
  - Without any other term: `` `formula` has no terms to test. ``, unless the
    caller allows it (`allow_empty`: a constrained ordination with conditions
    only), which gives a design without columns.
- **One category.** Before each of the two matrices is made (conditions first),
  a non-numeric variable with fewer than two levels *or, for text and logical
  columns, distinct values*: `The model needs categories to compare, and 'one'
  has only one.` (`'one', 'one_chr' have only one.`), `arg` `data`, with the
  columns. Unlike R, this refuses a logical column that is always `TRUE`.
- **The result**: the design without its intercept column, each column
  **centred** (its mean subtracted), with `assign`; the conditions'
  likewise; the labels; the strata as codes 0, 1, ... in sorted order. Whether
  the formula has an intercept therefore only decides the coding: `~ 0 + a`
  gives all levels of `a`, centred, one of them redundant (7).

### 8.3 `da_design()` and `batch_covariates()`

`da_design()` (the differential abundance models, `alpha_lm()`,
`alpha_clme()`) keeps the intercept and does not centre. In addition to 8.1:

- `groups` alone is the formula `~ groups`; with a formula, `groups` must be a
  term: `` `groups` must be a term in `formula`: 'b' is not. ``
- **Every category, ordered or not, gets treatment contrasts.** Levels: a
  factor's own that occur; text, its values in code point order; logical,
  `FALSE`, `TRUE`, *those that occur*.
- One level: `` A categorical variable in `formula` has a single value: 'one' ``.
- No columns (`~ 0`): `` `formula` has no terms. `` As many columns as samples
  or more: `A linear model needs more samples than design columns: 16 samples,
  18 columns.` (the caller names itself). Rank below the number of columns
  (`qr()`, tol 1e-7): a warning, `The design is rank deficient: some of its
  columns are combinations of others, so their coefficients are not unique.`
- `standardize`: numeric columns are centred and scaled to standard deviation 1
  (n - 1) before the matrix is made, so `I(x^2)` and `log(x)` are of the scaled
  values (but the levels of `factor(x)` of the values as they are).
- It also returns, for `ancombc()`, for each factor with a main effect, the
  integers `[standard, rebase, L, level columns, codes]`: `standard` 1 when it
  is coded by contrasts (the first level's column is then -1); `rebase` 1 when
  that, and it is in no interaction, and there is an intercept; `L` the
  number of levels; the 0-based column of each level; and each sample's 0-based
  level.

`batch_covariates()` always puts the intercept in for the coding and leaves it
out of the result, so `~ 0 + a` is `~ a`. Levels are as in `da_design()`. No
terms: no columns. One level:
`` A categorical variable in `formula` has a single value, so its effect can't be told apart from the batches': 'one' ``.
Its message for missing values has a longer end, which names the samples.

### 8.4 Random terms

`formula_random()` runs before all of the above, in the functions with mixed
models, on the tree:

1. Without `~`, put it before the text. If it doesn't parse, leave it for 8.1.
   Drop the left side.
2. Split the right side at its outermost `+`s only (not inside parentheses, not
   at `-`: `a - b + (1 | g)` has the parts `a - b` and `(1 | g)`).
3. The parts containing `|` or `||` anywhere are random. None: the formula is
   unchanged. More than one, or one that is not `( expr | name )` in *one* pair of
   parentheses: an error (`Of random effects, ...`, two wordings: see the
   vectors `formula_random-*`). So `a + 1 | g`, `(1 | g:h)`, `((1 | g))`,
   `(1 | g)*x`, `a - (1 | g)` are errors.
4. If nothing else is left:
   `` `formula` must have at least one fixed effect besides `(1 | ...)`. ``
   `~ 1 + (1 | g)` is fine.
5. What is fixed: the other parts, joined by `+` again.
6. The function takes a random intercept only (`slopes` false): `expr` must be
   the number `1` (`1.0` is, `1L` is not) and the operator `|`. With slopes: `1` is a random intercept,
   also with `||`; else `expr` is read as a right side (section 4), must keep
   its intercept (`Random slopes always have their random intercept: ...`;
   also for an `expr` that is an error, such as `2`) and have exactly one
   variable (`Random slopes are of one numeric variable, ...`). `||` means
   uncorrelated (`diag`).
7. The slopes' columns are then the design of `~ expr` with its intercept; the
   variable must be numeric; at most 4 columns, of full rank (`` ... vary too
   little to be estimated. ``).

### 8.5 The hint about backticks

For the errors "not a formula" and "not found": take out of the text every
backticked name of a column; then, for the first column of `data` whose name is
not syntactic and which still occurs in the text, both without any white
space, add ` In a formula, write a column whose name is not syntactic in
backticks, such as ~ ` , the name as code, and a full stop. (`~ Body Site` does not
parse; `~ Age (yr)` parses as a call of `Age`; `~ pH:water` as an interaction.
So this is checked *before* the error of section 2.)

### 8.6 Others

- `bioenv()`, `envfit()`, `phylo_signal()`, `mantel_regression()`, which take each
  variable by itself (`mi_formula_variables()`): no `Condition()`, no
  interactions. `` `formula` cannot have interactions: 'a:b' ``. Missing and
  infinite values, a function's too, are left to them.
- `coda_lasso(given =)`, `cross_assoc(given =)` (`mi_given_design()`): the design
  as it is (unused levels and all), a row with a missing value missing in every
  column, without the intercept.
- `backward_select()`: one-sided only; the terms of the fixed part one by one,
  rebuilt from their labels (4.7). A label names a term (`mi_terms_find()`)
  when it is the term's; else when it is the column's name; else when, without
  backticks and spaces, it is the term's variables in some order.
- `forward_select()`: which terms can be added to a model of some of them
  (`add.scope()`, `mi_terms_addable()`): each that is not in it and whose proper
  subsets among all the terms are. `~ a*b*c` with `a` and `b` in: `c`, `a:b`. (From
  R's outputs. Which `a:b:c` contains does not matter if it is no term: from
  `~ a:b:c + a`, `a` first, then `a:b:c`.)
- *Rows* (`match_rows()`, `mi_match_rows()`): by name when both the samples and
  the table have names; names that are only digits count as such only when they
  match every sample; else by position, and the counts must agree.
- *Bases* (`condition_basis()`, `design_basis()`): the columns that span the
  design, by `qr()`'s pivots with tolerance 1e-7, after the conditions' columns
  where there are any.
- `alpha_lm(by = "joint")`: the term of interest and every term that contains
  it.
- `permanova(by = "margin")`, `alpha_lm(by = "margin")`: 4.7's droppable terms.
- **A model as its parts** (`schema_model()`): `terms` as code, `interactions`
  joined by `:`, `splines` as `splines::ns(x, 3)`, `Condition(a + b)`, `(1 | g)` / `(x | g)` / `(x || g)`, in
  this order, joined by ` + ` after `~ `. What a function's model may have
  (`random`, `condition`, `splines`, `smooths`, `columns`) is an argument
  (`allows`), and so are the names that messages give the formula. Of text, a `.`
  is no column that is missing.
- `name_code()` and `label_name()` (3.2): the latter takes the backticks off a
  label that is one name.


## 9. The test vectors

`tests/full/expected/formula_spec.json` (0.9 MB, a case per line) is written by
`data-raw/expected/formula_spec.r`; the cases are in `tests/full/formula_spec.r`,
and `tests/full/build/test-formula_spec.r` makes them again and fails when the
file is stale. **Done** means: every one of `cases` (but those marked
`outside`, which must be the core's error), `names`, `codings`, `scope`,
`drop`, `new_data` and `mieco` comes out, text and integers exactly, numbers to
1e-12.

A field that does not apply is absent. Missing values are `null`; `"NaN"`,
`"Inf"` and `"-Inf"` are strings. Lists are arrays also when they have one
value. Matrices are arrays of columns.

| Part | Holds |
|:--|:--|
| `frames` | by name: `n` rows and `columns`, each `name`, `type` (`double`, `integer`, `logical`, `character`, `factor`, `ordered`) and `values`; or, for the last two, `levels` and `codes` (from 1) |
| `cases` | R on one formula: below |
| `names` | a `name`; its `label` as R writes it; mieco's `name_code` and `label_name` of it, now the same. `utf8` marks names beyond ASCII |
| `codings` | contrasts for `n` levels `a`, `b`, ...: `x` and its `columns` (none where they are 1, 2, ...) |
| `scope` | `droppable`: the terms that can be dropped from `formula` |
| `drop` | `formula` without the terms numbered `drop`: `left`, and its `terms` |
| `new_data` | the design of `new` (a frame) with `xlevels`, or its error |
| `mieco` | mieco's functions, by `fn`: below |
| `letters` | ranges of code points beyond ASCII that are letters (not checked by the test: the C library's) |

**A case**: `id`, `formula`, then `frame` (absent: terms only, no `data`), `na`
(`pass`, `fail`; absent: `omit`), `contrasts` (unordered, ordered; absent: the
defaults), `keep_order`, `outside`, `functions` (the design has functions of 5.5:
an error of theirs is in the core's words, not R's), `note`; and

- `terms`: `variables` (text; a plain name *without* backticks), `labels`,
  `order`, `intercept`, `response`, `offset` (positions among the variables),
  `condition` (those of `Condition()`), `rows` (the variables as code: the row
  names of `factors`) and `factors` (a column per term). Without terms, both
  are empty;
- `design`: `columns`, `assign`, `contrasts` (by column), `rows` (those of the
  frame that were kept, from 1), `x`;
- `error`: `stage` (`parse`, `terms`, `design`) and R's message, `r` (not for
  `parse`, where only *that* it fails matters);
- `warning`: R's.

| Group (`id`) | Cases | |
|:--|--:|:--|
| `terms-*` | 317 | sections 3 and 4, by topic |
| `error-*` | 41 | |
| `outside-*` | 33 | what the core rejects |
| `function-*` | 71 | the functions of 5.5, with a design |
| `design-*` | 260 | sections 5 to 7 |
| `corpus-*` | 575 | the formulas in mieco's tests, examples and code of 2026-12-25 (`formula_spec.txt`, with where each is from), left sides removed; 77 of them, mostly mgcv's or made for `lm()` in tests, hold other calls and are `outside`; 33 have functions of 5.5 |
| `random-*` | 420 | 260 with data (where the design has at most 40 columns), 160 of terms only |

**A `mieco` case**: `id`, `fn`, `frame`, the arguments, and `result` or `error`
(`message`, `class`, `arg`, `columns`, and `own`, which is true of all: no error
is a raw one of R's any more). `fn` is `model_design` (77, and 45 from the
corpus), `da_design` (83, 29 of them calls whose arguments are wrong),
`formula_random` (80, and 122 from the corpus), `batch_covariates` (16) or
`schema_model` (23). They are what mieco's R functions give, which are the core's:
so they say when a message or a rule changes, and no longer that two
implementations agree. (Of the 378 there were before that move, those changed
that 11.1 and 12 name, and no other.)

What the vectors do not have: matrix columns (`test-formula.r` has), date
columns, more than 7 levels of an ordered factor.


## 10. Versions, locales, platforms

The vectors come out the same in R 3.6.3, 4.3.3 and 4.5.2. (Knots on the
boundary, 5.5, which changed in R 4.3.0, are not among them.) Differences seen
between them are all outside mieco's use:

- `~ . + zz` with `zz` not in `data`: from 4.x a warning ("'varlist' has
  changed ..."), with the same result. mieco then says that `zz` is not found.
- Dropping terms (4.7): 3.6.3 also drops the offsets, 4.x keeps them. Dropping
  all: an error up to 4.3.3, `~ 1` in 4.5.2.
- The wording of some parse errors; `|>` and `\(x)`.

Locale: the order of a text column's levels (5.3), and in a locale that is not
UTF-8, names beyond ASCII. In `C.UTF-8` too, R sorts as a language does, not by
code points: only the locale `C` does the latter.

Platforms: which characters are letters (3.2) is the C library's word on Linux.
Everything else is integers, copies and products, and must be the same to the
bit everywhere, but for `contr.poly` and `pow()`.


## 11. Open questions, decided

### 11.1 The owner's decisions

Ten questions, each decided on 2026-12-25; the owner decided 1 to 3 in so many
words, and the others follow the recommendations made here.

1. **Functions in a formula.** `~ log(x)`, `poly()` and `ns()` worked in R, which
   evaluated them, and could not elsewhere. *First decided*: a call is an input
   error in every binding, R included. *Amended the same day, which replaces
   that*: "Formulas can continue to use functions, if those functions are
   defined and run by the core library, so that formulas can be used identically
   through any language binding - R, Python, or cli." So a formula may call the
   functions of 5.5, which the core runs in every binding, and a call of any
   other is an input error in every binding, R included.
2. **The order of text levels** (5.3): *code points everywhere, in R too.*
3. **Ordered factors**: *treatment contrasts everywhere.*
4. **`options(contrasts =)`**: *not read*, nor a factor's own `contrasts`.
5. **Letters beyond ASCII** (3.2): *a table in the core*, from the vectors'
   `letters`, rather than the C library's `iswalpha()`.
6. **`I()`**: *arithmetic on numeric and logical columns only* (5.4), with the
   functions of 5.5 that give one number per row. `I(a)` of a category,
   comparisons and other functions inside it are errors.
7. **`offset()`**, which was silently ignored: *an input error in every binding*,
   "`formula` can't hold `offset()`: this model has no offsets." (Not in
   `alpha_gam()`.)
8. **Raw errors of R** in place of messages (12, first item): for `Condition()`
   where the function has none, "`formula` can't have `Condition()` terms here:
   add the variable as a term, to adjust for it."; for a random term where there
   is none, "`formula` can't have random effects such as `(1 | b)` here."; for `a
   - Condition(b)`, "`Condition()` can't be taken out of a formula."
9. **R's wording** "invalid model formula in ExtractVars" said nothing to a user:
   "`formula` can't hold the number 2: only 0 and 1, for the intercept, are
   terms." and "The power in `formula` must be a whole number of 2 or more, as in
   `(a + b)^2`." in mieco's own functions. (R's words stay in the core as the
   default of `plain_errors`, for the vectors.)
10. **Size**: *at most 10,000 terms*, in mieco's own functions.

### 11.2 What the C left open

The 14 questions of [core_formula.md](core_formula.md), settled by running R's
functions (never reading them), with 3.6.3, 4.3.3 and 4.5.2 where it could differ:

| | Settled |
|:--|:--|
| 1 `I(x*1L) + I(x*1)` | one variable, as in R (its label is `I(x * 1)`) |
| 2 `~ (a ~ b)` | an error here. R takes `a` for a response; no formula of mieco's has it. `a ~ b ~ c` is `(a ~ b) ~ c`, as in R |
| 3 escapes | `\0` and an unknown letter are errors in R too. `\xe9` gives R a byte that is no UTF-8: an error here. A backslash before a line break is the line break, as in R |
| 4 carriage returns | an error, as in R (but in a comment) |
| 5 `1.5L` | is `1.5`, as in R (with a warning there). Hexadecimals with a point or an exponent, which R has, are errors. 16 digits and more: with 15 |
| 6 `...`, `..1` | section 2's error (R makes variables of them, and fails at the data) |
| 7 `I(2)` | an error, as in R, whose words are of another matter |
| 8 what `offset()` holds | what `I()` does. (In mieco an error in any case) |
| 9 `%%`, `%/%` | a pair (5.4) |
| 10 new data | a number by its text; ordered if the new column is; a value that is no level is an error only in rows that are kept: all as in R |
| 11 a response on the right too | not reached: mieco takes the left side out first. (R drops the response's columns, with warnings; the core codes them) |
| 12 which error first | the first from the left |
| 13 messages without wording | those of the core stand: "`formula` can't hold `I(s * 2)`: 's' is not a numeric column of `data`."; 8.1, 7 for `0/0`. A matrix of numbers as a column is one variable of several columns, named as R names them (`geolat`) |
| 14 dropping terms | from the labels, with the numbers in `I()` as they were given |


## 12. Found on the way

In mieco's R code of 2026-12-25; all but the last three were mended by its move to
the core's functions:

- `model_design()` gave raw R errors for `~ a - Condition(b)` ("could not find
  function "Condition"") and for a random term (`~ a + (1 | b)`: "missing
  values in object", or "'1 | x' has only one"), and `da_design()` for
  `Condition()` ("could not find function"). *Mended*: 11.1, question 8.
- `name_code()` did not escape: for a name with a backtick, a backslash, a tab
  or a newline it differed from R's label, so a term could not be matched to its
  column, and code built from it might not parse. `label_name()` did not take the
  escapes back. `da_design()`, `bsel_label()` and others removed *every* backtick
  from a label (`gsub()`), also those that belong to a name. *Mended*: both are
  `mi_name_code()` and `mi_label_column()`, and terms are found by
  `mi_terms_find()`.
- `da_design()`'s `factors` (for `ancombc()`) were matched by plain name against
  row names in code, so a factor such as `Body Site` got none. *Mended.*
- `batch_covariates()`'s comment said "treatment contrasts"; an ordered factor
  got polynomials. *Mended*: it gets treatment contrasts.
- `terms()` was called on a design's formula without its data, so that `~ .`
  failed after the design was made: `by = "margin"` and `"joint"`, model means,
  `backward_select()`. *Mended.* `schema_model()` took the `.` for a column that
  was not there. *Mended.*
- `schema_model()`'s messages with a stray space or comma ("`formula` : each
  interaction ...", "as parts, takes only"). *Mended.*
- A logical column that is always `TRUE` is an error in `model_design()`,
  `da_design()` and `batch_covariates()`; in `given` it is a column of ones,
  dropped later with a warning about linear combinations. *Left.*
- `(2 | g)` as a random term is told that it "must not remove" its intercept.
  *Left.*
- R's `contr.poly()` is not usable above some 20 levels (6.1), nor its `poly()`
  always from degree 6 on (5.5). *R's.*
