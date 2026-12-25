# What R 4.6 changed in Wilcoxon's tests, and what the core should follow

An investigation, 2026-12-25; no behaviour was changed. It answers point 5
of the owner's decisions in [core_library.md](core_library.md): CI showed
`wilcox.test()` giving other p-values in R 4.6, and other statistics in
R-devel, than the core's (`src/core/stats_tests.c`), and R 4.6's
`pwilcox()` giving chances outside [0, 1].


## In short

- **Three different things changed**, and only one is a matter of taste:

  | What | From | It is |
  |:--|:--|:--|
  | Exact p-values also when values tie | 4.6.0 | an improvement; mieco's own tests already do it |
  | Large p-values taken from 1, which ruins small ones; `pwilcox()` wrong for several sizes in one call | 4.6.0 | two bugs; both are gone in R-devel, neither in 4.6.2 |
  | Values equal to 7 digits tie; zeros keep their ranks at 50 pairs and more | R-devel (4.7.0) | a deliberate redefinition |

- **mieco's results don't depend on the user's R.** Every Wilcoxon result of
  `da_wilcoxon()`, `alpha_wilcoxon()`, `alpha_power()` and `lefse()` tried is
  the same in every digit in six versions of R, 3.6.3 to R-devel. mieco counts its own
  distributions, and has R 4.6's definitions without R 4.6's bugs.
- **"The core follows R 4.5" is half true.** It has both rules behind an
  argument: `MI_EXACT_UNTIED` (R to 4.5) and `MI_EXACT_ANY` (R from 4.6, and
  mieco's R functions). With the second it agrees with R 4.6.2 wherever that
  is not wrong.
- **Recommended:** option (a), with R 4.6's rule rather than 4.5's: exact
  below 50 whether or not values tie, computed by the core, the same for
  every R. Don't take R-devel's 7 digits. Two smaller decisions come with it
  (below): ties between paired differences that only rounding separates, and
  zeros at 50 pairs and more.


## How it was done

R's source was not read (a web search listed files of it; none was opened):
only its NEWS, its help pages in each version, two posts of the R-devel list,
and what it returns. Six versions of R were unpacked from Posit's
builds for Ubuntu 24.04 into `/opt/R` (4.5.3, 4.6.0, 4.6.1, 4.6.2, `next`:
4.6.2 patched, 2026-12-17 r91153, and `devel`: 4.7.0, 2026-12-23 r91149),
beside the 3.6.3 that was there. The system's R was not touched.

| Script | What it does |
|:--|:--|
| `data-raw/wilcoxon_versions.r <dir>` | run by each R: 91 designed and random cases, each `alternative`, `exact` (`NULL`, `TRUE`, `FALSE`) and `correct`; the distributions |
| `data-raw/wilcoxon_exact.py <dir>` | compares them with exact counts (whole numbers) and 50-digit normal p-values; simulations of the rules. Prints the tables below |
| `data-raw/wilcoxon_mieco.r [<dir>]` | run by each R with mieco installed: checksums of mieco's results; the core against each version |

Each version's rule, as given below, was programmed in Python from the help
pages, and gives all 1,638 of that version's statistics (default, exact and
normal, three alternatives, with and without the correction), and all its
p-values to 5e-14, but for the bugs listed. So nothing else changed that
these cases can show. R 3.6.3 and 4.5.3 give the same digits throughout.
`rank()`, `kruskal.test()` and `cor.test()` are the same in every version, to
17 digits.


## What changed

### R 4.6.0 (April 2026)

1. **Exact p-values given ties.** Below 50 values a side (or 50 pairs),
   `exact = NULL` and `TRUE` now give the exact distribution of the rank sum
   given the ties (NEWS; `?wilcox.test`: Streitberg & Röhmel's shift
   algorithm). Before, ties meant the normal approximation, with a warning.
2. **Zeros in a paired or one-sample test** keep their ranks in that exact
   test (Pratt 1959), so V itself changes: 21.5, not 13.5, for
   `c(0, 0, 1, 2, 3, -1, 4)`. The normal approximation still dropped them.
3. **`correct` may be 0 to 3**, the terms of an Edgeworth series. `TRUE` and
   `FALSE` mean what they did. A number now means something else: `correct = 0`
   *has* the continuity correction and `1` is no longer `TRUE`. The new p-values
   were as low as -1.08 in 4.6.0 (4.6.1: "got a missing dnorm(z) factor") and
   are still exactly 0 for some samples whose exact p-value is 1.6e-14.
   Nothing of mieco's uses it.
4. **`pwilcox()`, `dwilcox()`, `qwilcox()` have a new algorithm** (Löffler
   1983; PR#18655), for memory: 200 and 200 values take 0.1 s, where 4.5 took 2.7.
   `psignrank()` did not change.
5. **An interval that can't reach its level** is (-Inf, Inf), not a narrower
   one with a warning.

### R 4.6's bugs

**`pwilcox()` with several sizes in one call.** Asked for a smaller pair of
sizes after a larger one *in the same call*, it uses the larger one's counts
(NEWS: "no longer re-use hashed values when (vector) `m` or `n` is
decreasing", PR#19375). `pwilcox(c(50, 11), c(10, 2), 10)` ends in -0.015
instead of 41/66 = 0.621.

| | 4.5 | 4.6.0 to 4.6.2 patched | R-devel |
|:--|:--|:--|:--|
| Pairs of sizes, the second fitting within the first: wrong | 0 of 945 | **620 of 945** | 0 of 945 |
| other pairs | 0 of 1,456 | 0 of 1,456 | 0 of 1,456 |
| one size a call (556 chances): largest relative error | 6e-15 | 7e-15 | 7e-15 |

So it is a bug, reported and fixed; `wilcox.test()`, which asks for one size at a time,
never meets it. **The fix is in R-devel only so far:** R-devel's NEWS lists it
under "4.6.2 patched", but the patched build of 2026-12-17 still has the bug,
and that branch's own NEWS doesn't list it. The comments in `R/da_tests.r` and
`src/core/wilcox_dist.c` ("until 4.6.2") are too kind: 4.6.2 has it.

**Small p-values lost.** When W or V is above its mean, the p-value of the
*normal approximation* is what 1 less the other tail gives in doubles: it is
off by up to about 2e-16: nothing for a p-value of 0.01, everything for a small one.
Swapping `x` and `y` gives the right one. This is all there is to CI's
`exact = FALSE` differences (4.1903e-13 against 4.1900e-13).

| Sample | 4.5 | 4.6.0 to 4.6.2 patched | R-devel | to 50 digits |
|:--|:--|:--|:--|:--|
| 60 and 60, W = 3154 | 1.21168e-12 | 1.2117e-12 | 1.21168e-12 | 1.21168e-12 |
| the same, swapped, W = 446 | 1.21168e-12 | 1.21168e-12 | 1.21168e-12 | 1.21168e-12 |
| 60 and 60, W = 3573 | 1.36265e-20 | **0** | 1.36265e-20 | 1.36265e-20 |

NEWS has the same fault of the *exact* p-values given ties, fixed in 4.6.2
(PR#19144; before that off by up to 34% here), but not this one. It can't be
told from here whether it was reported.

**`pwilcox()` of large sizes is 0**, R-devel's too: for 520 and 520 values
and q = 108,160 it gives 0; for 500 and 500 it is right (1.9325e-08). The core
gives 1.0354e-08 and goes on beyond (3.7e-15 for 1,000 and 1,000).

### R-devel, to be 4.7.0

NEWS and the help page (since 2026-05-24):

1. **`digits.rank` is 7, not `Inf`**: values equal to 7 significant digits
   tie. The argument is from R 4.0.0, where it was off.
2. **`digits.zap`, new, also 7**: which differences count as 0.
3. **Zeros are "no longer removed when computing asymptotic p-values for the
   signed rank test (following Pratt (1959) and not Wilcoxon (1949)), in
   accordance with computing exact p-values for R 4.6.0 or later"**.
4. Not in NEWS: the normal p-value is right again in the upper tail, and is 1,
   not `NaN`, where every value is the same.

**The stated reason** for 1 and 2: "to deal with both ties of almost equal
numbers and almost zeros of differences" (PR#18035, PR#19071). In December
2019 on the R-devel list, a user found that `wilcox.test(4:2, 3:1, paired =
TRUE)` has ties and the same numbers divided by 10 have not; Martin Maechler
offered `digits.rank` as an option then, "for stability". It is a deliberate
redefinition, now the default.

**Precisely**, enough to write it without R's source (it gives all of R-devel's 1,638
results):

- Two samples: `rank(signif(c(x - mu, y), 7))`.
- One sample or pairs: `d = x - mu` or `x - y - mu`; `d` is zero if it rounds to
  0 at `7 - round(log10(q))` decimals, q the upper quartile (type 7) of the
  `abs(d)` above 0; ranks are of `signif(abs(d), 7)`, zeros first and tied.
  (`?zapsmall` doesn't give the `round()`; it was seen in its results.)
- Normal approximation: with S the zeros' ranks left out, V less half the sum of
  S, over the root of a quarter of the sum of the squares of S.

What it does, the default two-sided test (statistic; p-value):

| Case | R to 4.5 | R 4.6 | R-devel |
|:--|:--|:--|:--|
| no ties, any size | the same | the same | the same |
| `c(1, 3, 5, 7)` and `c(3, 8, 9, 10, 11)` | 2.5; 0.0851 | 2.5; 0.0794 | 2.5; 0.0794 |
| counts, 10 and 10, half of them tied | 24; 0.0486 | 24; 0.0445 | 24; 0.0445 |
| all of 20 above all of 20, tied in twos | 400; 6.6e-08 | 400; 1.45e-11 | 400; 1.45e-11 |
| every value the same | 15; NaN | 15; 1 | 15; 1 |
| `y = x * (1 + 1e-12)`, 6 and 6 | 15; 0.699 | 15; 0.699 | **18; 1** |
| `y = x * (1 + 1e-8)` | 15; 0.699 | 15; 0.699 | **18; 1** |
| `y = x * (1 + 1e-6)` | 15; 0.699 | 15; 0.699 | 15; 0.699 |
| normal, 10 and 10 | 25; 0.0630 | 25; 0.0630 | 25; 0.0630 |
| the same, plus 1e8 | 25; 0.0630 | 25; 0.0630 | **50; 1** |
| the same / 100, plus 1e5 | 25; 0.0630 | 25; 0.0630 | **40; 0.474** |
| `c(.3, .4, .5, .7, .8)`, `c(.1, .2, .3, .5, .9)`, mu = 0.2 | 11; 0.834 | 11; 0.817 | **12; 0.968** |
| `c(0, 0, 1, 2, 3, -1, 4)` | 13.5; 0.136 | 21.5; 0.1875 | 21.5; 0.1875 |
| 75 differences, 17 of them 0 (normal) | 1493.5; 7.9e-07 | 1493.5; 7.9e-07 | **2258.5; 1.34e-06** |
| `c(1e-9, -2e-9, 3e-9, 1e-3, 2, -30, 500, 6e4)` | 28; 0.195 | 28; 0.195 | **24; 0.25** |
| pairs `.3 .5 .9 .4 .8 .7`, `.1 .4 .7 .4 .7 .9` | 10.5; 0.498 | 14.5; 0.4375 | **15; 0.4375** |

The CI cases (those of `tests/full/build/test-core_stats.r`, 588 results; compared
once, by a script that wasn't kept) fall in line:
with `MI_EXACT_ANY` the core differs from R 4.6.2 in 2 of them by more than
1e-12, both the lost tail above; and from R-devel with `digits.rank =
digits.zap = Inf` in 3, all of them the zeros of the normal approximation.


## Which is right

**Exact given ties, or the normal approximation?** The exact one, as R
from 4.6 on: it is the test's definition, by counting; the approximation is
its substitute. On 1,000 simulated pairs of small rounded samples the
approximation is off by 2.5% in the middle, up to a factor of 17 at worst, and on the
other side of 0.05 in 8.

**The lost tail and `pwilcox()`'s vectors:** the core, R 4.5 and R-devel are
right, R 4.6 is wrong. There is nothing to follow.

**Ties by equality, or to 7 digits?** Neither, quite.

- For two samples **equality is right**: a rank test asks only which value is
  larger, and doubles know. Seven digits throw that away for values far from 0:
  p is 1 in place of 0.063 after adding 1e8 to everything, though a shift
  can't matter to this test.
- For *differences* (pairs, or `mu`) **equality is wrong, and R-devel has a
  point**: 0.3 - 0.1 and 0.9 - 0.7 are both 0.2 but not as doubles, so rounding decides a
  tie. This is mieco's case: 4,000 simulated paired tests of counts at one
  sequencing depth, taken as shares of it, against the same test on the counts:

  | Depth | Rule | V or p is not the counts' | p moves by up to | other side of 0.05 |
  |:--|:--|:--|:--|:--|
  | 1,000 | equal | 37% | 0.15 | 17 |
  | 10,000 | equal | 51% | 0.18 | 27 |
  | both | 7 digits | 0 | 0 | 0 |
  | both | within 8 eps of the largest value | 0 | 0 | 0 |

  The last rule gets the ties back without losing a digit of data: the sizes in order,
  two neighbours tie when they are no further apart than the subtraction
  can have been wrong (8 eps, 1.8e-15, times the largest `abs(x)` or `abs(y)`).

**Zeros, dropped or ranked, at 50 pairs and more?** Both are published tests,
and each approximation is about as near its own exact p-value (3% to 18%
dropped, 4% to 19% ranked, in the middle). But they
aren't the same test. On samples of 60 and 100 differences with 20% to
80% zeros, the p-value with zeros dropped is 1.1 to 2.2 times the other in the
middle, from 0.16 to 40 times at the ends, and up to 35 of 200 are on
the other side of 0.05. What can't be defended is changing from one to the other
at the 50th pair, as R 4.6 does, and mieco.


## What mieco does today

mieco's R code calls none of `wilcox.test()`, `[dpq]wilcox()`,
`[dpq]signrank()`. Of R's functions its Wilcoxon p-values use
`pnorm()` and `qnorm()` alone.

| Where | Exact | Otherwise |
|:--|:--|:--|
| `da_wilcox_p()`: `da_wilcoxon()`, `alpha_wilcoxon()`, `alpha_power()` | both sides under 50: `da_pwilcox()` from `wilcox_dist.c`'s counts; with ties, `da_tests.c`'s | normal, ties and continuity corrected, each tail by itself |
| `signrank_p()`: the same two with `subjects` | under 50 pairs, ties and zeros too: `da_tests.c`; zeros ranked | normal; **zeros dropped** |
| `strat_values()`: with `strata` | never | normal, no correction (as coin) |
| `lefse_wilcoxon()` | never | normal, no correction (as coin) |
| `ancom()` | has no Wilcoxon test (ANOVA, Kruskal-Wallis) | |

`data-raw/wilcoxon_mieco.r` runs 19 calls of these, at 24 and 140 samples and with
sides of many sizes, on R 3.6.3, 4.3.3, 4.5.3, 4.6.0, 4.6.2 and R-devel:
**about 26,000 numbers, the same in all 17 digits in every version** but for
one thing that isn't Wilcoxon's: `lefse()`'s Kruskal-Wallis p-values differ by
3e-17 in R 3.6.3, whose `pchisq()` rounds differently.

So today a user sees R 4.6's definitions whatever their R. Two consequences:

- `?da_wilcoxon` and `?alpha_wilcoxon` say "as R 4.6.0 and later". From 4.7.0
  that will be untrue for zeros at 50 pairs and more, and for values that
  tie to 7 digits. On simulated tables R-devel's 7 digits
  change none of 1,200 two-sample p-values (shares and clr).
- **Paired tests of shares depend on rounding**, as above. The
  same samples at a depth of 1,000, `norm = 'none'` against `'percent'`:
  8 of 200 p-values differ with 12 pairs, 29 of 200 with 20, 58 of 194 with 60,
  by up to 0.059. Not a matter of R's version, but a flaw.

Two samples have it more rarely: equal shares are equal doubles (one
division, correctly rounded), but `shannon()` of the same counts in another order of
features differs in a last bit in 3 of 4 samples, so communities that are
the same but for names don't tie.


## The options

**(a) The tests' definitions, whatever the user's R.** The core as it is.
Costs nothing; every binding gives the same. A user who compares with
`wilcox.test()` sees R 4.6's results, but for its lost tails; with R up to 4.5,
other p-values given ties (as mieco's documentation says); from
4.7.0, others where values tie to 7 digits, hardly ever in mieco's data.

There are two forms of it. *R to 4.5's* (`MI_EXACT_UNTIED`) would be less accurate,
and unlike mieco's own functions, whose p-values with ties would change when they
move into the core. *R 4.6's* (`MI_EXACT_ANY`) is what they do now.

**(b) R-devel's rules.** Some 40 lines, described above exactly enough
for a clean room. A user of R 4.7 sees `wilcox.test()`'s
results; a user of any older R, other statistics than theirs. The results
of a rank test then depend on where the scale's zero is. R-devel is not
released: it has had these defaults since May, and may change them before 4.7.0.

**(c) Both, by an argument** (`digits.rank`, say). The code of (b), plus an argument to
document and test in three bindings, for a choice nobody has asked for. Whoever wants 7
digits can write `signif(x, 7)`, which is all it does for two samples.


## Recommendation

1. **Option (a), in R 4.6's form.** `MI_EXACT_ANY` is what every binding
   gets, so that mieco's functions move into the core without a change.
   Keep `MI_EXACT_UNTIED` only for the tests against R up to 4.5, or drop it.
   Evidence: it is the exact answer where there is one; it is what mieco
   already promises; it agrees with R 4.6.2 wherever R 4.6.2 is not wrong,
   and with R-devel but for the redefinitions.
2. **Decision for the owner: let differences tie that only rounding separates**
   (pairs, and `mu`), by the 8-eps rule above, in `da_tests.c` and
   `stats_tests.c`. Recommended. It changes some paired p-values of shares, to
   those the counts give (NEWS). R 4.6 will differ there, R 4.7 mostly agree.
   Two samples stay as they are.
3. **Decision for the owner: rank zeros at 50 pairs and more too** (Pratt), as
   below 50. Recommended: it ends the jump at the 50th pair, and is what R does from 4.7.0.
   It changes V and p of every paired test of 50 pairs or more with zeros:
   features absent from both of a pair's samples, common in sparse tables (NEWS).
4. **The tests** in `test-core_stats.r` accept anything on R 4.6 and later (a
   tolerance of `Inf`). They can compare again: `exact = 2` there; on R-devel
   also `digits.rank = Inf, digits.zap = Inf`; and on 4.6 an absolute 5e-16 beside
   the relative tolerance, for normal p-values.
5. Correct "until 4.6.2" in the two comments named above, and say in the help pages
   "as R 4.6" in place of "4.6.0 and later" if decision 3 is no.


## Not established

- **The bug reports themselves** (PR#18035, 18655, 19071, 19144, 19375):
  bugs.r-project.org lets browsers in only, and this was not worked around.
  What is said of them is from NEWS and the results.
- Whether the lost tail of 4.6's normal p-values and `pwilcox()`'s 0 for large
  sizes have been reported. Both could be, in a few lines each; nobody was written to.
- Whether 4.6.3 will have the `pwilcox()` fix, and whether 4.7.0 will keep
  7 digits.
- `conf.int = TRUE` was only looked at: the same from 4.6.0 to 4.6.2; R-devel
  differs with zeros (`c(0, 0, 1, 2, 3, -1, 4)`: from -0.5 to Inf, not from 0 to 3) and
  in the fourth digit of normal intervals and estimates. The core has no intervals here;
  `alpha_wilcoxon()`'s are its own.
- Only Linux x86-64 was run.


## Decided (2026-12-25, the owner)

1. **Fixed definitions, in R 4.6's form** (exact p-values with ties below
   50 values, zeros ranked), whatever the user's R: option (a). Not
   R-devel's ties at 7 digits.
2. **Paired differences (and differences from `mu`) tie when only
   rounding separates them**: the tolerance of 8 eps of the largest
   value, as above. Changes results: NEWS.
3. **Zeros keep their ranks at every size**, at 50 pairs and more too.
   Changes results: NEWS.

To do, once the core's arithmetic is in doubles alone (the two touch the
same files): the rules in `src/core/stats_tests.c`; `da_wilcox_p()`,
`signrank_p()` and their callers on the core's functions, so that every
binding has one; `tests/full/*/test-core_stats.r` comparing again, with
exact permutation distributions and with the R versions that are right
(up to 4.5 where there are no ties, R-devel for the tails that 4.6 loses),
in place of the tolerance of `Inf` for R 4.6 and later; the comments in
`R/da_tests.r` and `src/core/wilcox_dist.c` that say R's `pwilcox()` was
wrong "until 4.6.2" (4.6.2 has it still), and the help pages' "as R 4.6.0
and later".


## As built (2026-12-25)

**One definition, in `src/core/stats_tests.c`**, for R, Python and the
command line: `mi_ranksum_test()` (W) and `mi_signrank_test()` (V), and
`mi_wilcox_test()`, which is either. `MI_EXACT_UNTIED` and `MI_EXACT_ANY` are
gone: `exact` is now yes (below 50 values) or no (the approximation at any size,
which no function of mieco's asks for, but the tests do). The kernels of
`da_tests.c` (`da_wilcoxon()`, `alpha_wilcoxon()`, `alpha_power()`) call them and
return W or V with its p-value; the stratified test and `lefse()` get theirs
in C too (`strat_tests()`, `mi_ranksum_p()`). `da_wilcox_p()`,
`da_pwilcox()` and `signrank_p()` are gone from R. Only the ranks of the exact
intervals (`wilcox_ci_rank()`, `signrank_ci_rank()`) are still worked out in R,
from `wilcox_dist.c`'s counts. `ancom()` has no Wilcoxon test.

Written from the definitions (Hollander & Wolfe 1973; Pratt 1959; Cureton
1967; Streitberg & Roehmel 1986) and from mieco's own code; nothing ported,
R's source not read.

### The rules, exactly

- **Ties of differences.** Only where something was subtracted: pairs, and a
  `mu` other than 0. With top the largest finite `abs(x)`, `abs(y)` or `abs(mu)`
  among the complete pairs, tol = 8 eps top. The sizes `abs(d)` are taken in
  increasing order, *from 0 on*; a run is all of them within tol of its *first*.
  The first run's first is 0 itself: what is in it is a zero.
  - Against the first of the run, not the neighbour (as "Which is right" above
    had it): values closer together than tol, as at 1e12, would otherwise
    chain, and all be zeros. So no two that tie are further apart than tol.
  - Why 8: a value is off by half an eps of itself, so is a subtraction's
    result, so a difference by up to 2 eps of top and two of them by 4; for a
    percentage, rounded twice, 6.
  - It depends on sizes alone: swapping the samples gives the same ranks, the
    order of the pairs doesn't matter, and nor does an infinite value, which is
    the largest and no measure of rounding.
  - One sample against 0 is as it was given: 1e-17 beside 1 is no zero.
  - Two samples less a `mu` tie the same way (their first run starts at the
    smallest value); without one, by equality. No function of mieco's has a
    `mu` for Wilcoxon's tests.
- **Zeros**, at every size: ranks r of all n differences, V the sum of those
  above 0. Given the sizes, each r that is not a zero's counts or does not, as
  likely, so V has mean sum(r) / 2 and variance sum(r^2) / 4, over those: with z
  zeros and ties of t among the others,

      mean = (n (n + 1) - z (z + 1)) / 4
      var  = (n (n + 1) (2 n + 1) - z (z + 1) (2 z + 1)) / 24 - sum(t^3 - t) / 48

  which are the enumerated mean and variance on small samples (tested), and
  R-devel's results. All zeros: V = 0 and p = 1, as below 50.
- **The interval of the paired test** (`alpha_wilcoxon()`) takes its ties
  from the same runs, so it is the exact one only where the p-value is one
  without ties. Decision 3 doesn't touch it.

### Accuracy

| Compared with | Cases | Largest relative difference allowed |
|:--|:--|:--|
| exact arithmetic (`data-raw/expected/core_wilcoxon.py`), in `test_core.c` | 43, three alternatives each | 2e-14 (1.1e-14 seen); the statistic and the ties exactly |
| whole-number counts in R (`hand_wilcox()`) | random samples to 56 values or 90 pairs, as counts, shares and percentages | 1e-12 |
| R 4.5.3 and R-devel, stored (`data-raw/expected/core_wilcoxon.r`) | 135 | 1e-12 |
| the running R, where its definition is this one (`r_wilcox()`) | 1,500 random samples | 1e-12 |

These pass on R 4.3.3, 4.5.3, 4.6.0, 4.6.2 and R-devel. On the 1,092 results of
each version that the investigation stored, the core differs from R 4.6.2
in 12 of the 91 cases: seven are its lost tail, three the zeros of the
approximation, one the ties of `mu` in two samples, one those of pairs. From
R-devel, only by its 7 digits, and where every value is the same (below).

### What moved

- By decision 2, below 50 pairs: 500 simulated features of samples of one depth
  as percentages, 29 (12 pairs, depth 1,000) to 383 (49 pairs, 10,000) p-values,
  by up to 0.25 and a factor of 2; up to 3 of 500 to the other side of 0.05. They are
  now the counts' in every one (before, 29 to 482 of 500 were not). Counts
  and clr: none.
- By decision 3, from 50 pairs on: 467 to 500 of 500 (nearly every feature has a
  zero difference somewhere), by up to 0.77 and a factor of 12, 12 to 22 on
  the other side of 0.05; clr: none. A feature without any difference has p = 1,
  not `NaN`, and so counts in `p_adjusted`.
- The rest by the distributions' last digits: 4e-15 at most.
- Of the tests' stored data, one sample: `tb` of `test-paired_stratified.r`, 55
  pairs with zeros (V 500, not R 4.6.2's 434). The tests now say so. No
  reference implementation (coin, LEfSe, SIAMCAT) runs a signed rank test
  in the comparisons, so none is affected.

### For the owner

1. **With few differences other than 0, the approximation that decision 3
   calls for is wrong, on the unsafe side.** It takes V for smooth, but with 4 of
   60 pairs that differ, V has 16 values. All of one sign:

   | Differences not 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
   |:--|:--|:--|:--|:--|:--|:--|:--|:--|
   | exact | 1 | 0.5 | 0.25 | 0.125 | 0.0625 | 0.031 | 0.0078 | 0.0020 |
   | zeros ranked (now) | 0.325 | 0.161 | 0.085 | **0.046** | **0.026** | 0.015 | 0.0048 | 0.0016 |
   | zeros left out (before) | 1 | 0.371 | 0.181 | 0.100 | 0.059 | 0.036 | 0.0143 | 0.0059 |

   So a feature found in 4 of 60 subjects is "significant" at 0.05 one time in
   eight without any difference (as simulated, too: 12%). From some 15 on, the two are alike. R 4.7 will have
   the same. **Recommended:** count exactly whenever fewer than 50 differences are
   *not 0*, however many are. The definition stays (Pratt's test), only the
   approximation goes where it isn't needed; the scores are at most 2 n, so
   it costs little (49 passes over 98 n sums), and the jump at the 50th pair goes for
   sparse features altogether. Not done: the decision says below 50 values.
   The help page says how far off it is.
2. **Two groups, every value the same, 50 or more on a side**: W's p-value is
   `NaN`, but 1 below 50, and `?da_wilcoxon` says 1. R 4.6 has the same step; R-devel
   gives 1. Recommended: 1. Not changed, as neither decision covers it.

### Left

- The intervals' ranks (`wilcox_ci_rank()`, `signrank_ci_rank()`) and the
  approximate interval's normal quantile, in R.
- `alternative` and `mu` are in the core but not in any function of mieco's.
- CI: Windows and macOS. Run here: Linux x86-64 (gcc, clang, sanitizers),
  Arm under QEMU, Windows under Wine.

## Decided (2026-12-25, later: the owner, on the two points above)

1. **Exact whenever fewer than 50 differences are not 0**, however many the
   pairs. `mi_signrank_test()`: a rank is 2 `zeros` and a place among the K
   others, so V is known from how many are above 0 and the sum of their
   places; the counts of both together need a table of (K + 1) (K (K + 1)
   + 1) numbers (`places_tails()`), whatever the number of pairs. Below 50
   pairs the code is as it was. `exact` in the result is by those that
   differ. Tested against every assignment of signs (`test_core.c`), the
   exact arithmetic of `data-raw/expected/core_wilcoxon.py` (48 cases)
   and `hand_wilcox()` in R, up to 300 pairs. Four of the 135 results stored
   from R are of such samples, and are R's approximation: left out.
2. **Two samples of one value: p = 1 at any size** (`mi_ranksum_test()`).
   `lefse()` calls `mi_ranksum_p()` itself and is as it was.
3. A formula's `log(0)`, `1/0` or `log(-1)` stays an error that names the
   call ([core_formula.md](core_formula.md)).
