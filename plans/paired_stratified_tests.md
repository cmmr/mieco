# Paired and stratified two-sample tests: `subjects` and `strata` on `alpha_wilcoxon()`, `alpha_ttest()`, `da_wilcoxon()`, `da_ttest()`; generalized fold change

**Priority:** 98. **Tier:** formula (the signed-rank test and paired t
test are R's own `wilcox.test(paired = TRUE)` / `t.test(paired = TRUE)`,
reproduced as the unpaired tests are); clean room for the blocked rank-sum
test (coin GPL-2 and SIAMCAT GPL-3 are output-only; write it from van
Elteren 1960 and Hollander, Wolfe & Chicken 2014). Read
[README.md](README.md) first, then [alpha_test.md](alpha_test.md) and
[da_test.md](da_test.md): both list these as "later steps", which this
item schedules.


## What it is

Three small extensions of the classical two-sample tests mieco already
has, each a step the workflow review found papers use and mieco lacks:

1. **Paired tests** (`subjects`): the Wilcoxon signed-rank test and the
   paired t test, for before/after and matched designs (pre/post
   intervention, two body sites of one person, twins). mieco's only route
   now is a mixed model (`alpha_lm()` / `da_lm()` with `(1 | subject)`),
   which is not what most papers report. Kleine Bardenhorst et al. (2021)
   found the signed-rank test was the most used dependency-aware DA
   method (40% of the studies with clustered data that used one).
2. **Stratified (blocked) Wilcoxon** (`strata`): the rank-sum test within
   blocks (study, country, batch, sex), combined over blocks. SIAMCAT's
   `check.associations()` and Wirbel et al. (2019, 2021) use it for
   multi-study meta-analysis, where it is the step that keeps a study
   effect from masquerading as a disease effect. `da_test.md` already names
   `strata` (the glossary name) for it.
3. **Generalized fold change** (gFC; Wirbel et al. 2019): the mean, over a
   grid of quantiles, of the difference between the two groups' quantiles
   of log abundance. It is the effect size SIAMCAT reports beside the
   Wilcoxon p-value and AUROC, and it behaves better than a difference of
   medians when most values are zero.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("Wilcoxon signed-rank" OR "Wilcoxon signed
rank")` **5,041**; `("van Elteren" OR "blocked Wilcoxon" OR "stratified
Wilcoxon")` 36; `SIAMCAT` 118; `("generalized fold change" OR
"generalised fold change")` 42. OpenAlex citations 2022-26: Wirbel et al. (2019, *Nat Med*,
W2927453907) 1,051; SIAMCAT (Wirbel et al. 2021, W3143324940) 272.
**Demand 4** (the paired test). **Effort 2.** **D - E = 2.**


## Names and arguments

No new functions: arguments on the existing four (and so on `alpha_test()`
and `da_test()`, which pass them through `...`).

- `subjects`: the glossary's per-sample subject ids (`per_sample()` rule,
  as `first_differences()` takes them). With `subjects`, a test is paired:
  each subject must have exactly one sample in each of the two groups
  compared; subjects with only one are dropped with a message giving the
  count (as `wilcox.test()` needs complete pairs). With `pairwise = TRUE`,
  each pair of groups uses the subjects present in both.
- `strata`: the glossary's blocks (as in `permanova()`), on
  `alpha_wilcoxon()` and `da_wilcoxon()` only. A stratified t test is a
  linear model with a block term, which `alpha_lm()` / `da_lm()` already
  fit; the docs say so.
- `subjects` and `strata` together: an error (no standard test).
- `da_sensitivity()` forbids nothing new (`strata`, `subjects` are not
  among its own argument names); check `tests/full/build/test-wrapper_args.r`.
- New result column `gfc` on `da_wilcoxon()` (always, in `norm` units; see
  below). No new argument unless the quantile grid must be one (**ask the
  user**: SIAMCAT's `probs.fc`, ✱ believed `seq(0.1, 0.9, 0.05)`).


## Design

### Paired tests

- Signed-rank: differences \eqn{d_i = x_{i,trt} - x_{i,ref}}; zeros
  dropped (R's default); \eqn{V} = sum of the ranks of \eqn{|d|} with
  positive sign; exact p-value (`psignrank()` written in C, like
  `src/wilcox_dist.c`'s rank-sum distribution: mieco keeps its own
  distributions, see the memory note on Wilcoxon) when \eqn{n < 50} and no
  ties or zeros, else the normal approximation with tie and continuity
  corrections, as `wilcox.test()`. Hodges-Lehmann estimate = the
  pseudo-median of the Walsh averages, with R's interval at `conf_level`
  (the unpaired functions already reproduce R >= 4.6's intervals; reuse
  that code). Columns: `v` (replacing `w`), `pseudo_median`, `ci_lower`,
  `ci_upper`, `n_pairs`, `p_value`, `p_adjusted`, `reject`.
- Paired t: the one-sample t on \eqn{d}; columns `diff`, `ci_lower`,
  `ci_upper`, `t`, `dof`, `n_pairs`, `p_value`, ...
- Threading: per feature (DA) or per metric (alpha), as now.

### Stratified rank-sum

- Within each block \eqn{b}, rank the pooled values (mid-ranks for ties);
  the statistic is \eqn{T = \sum_b w_b \sum_{i \in trt, b} R_{ib}}, with its
  permutation mean and variance summed over blocks, and the normal
  approximation \eqn{z = (T - E T) / \sqrt{\mathrm{Var}\, T}}.
- Weights: coin's `wilcox_test(y ~ g | block)` uses \eqn{w_b = 1}; van
  Elteren's locally most powerful test uses \eqn{w_b = 1 / (n_b + 1)}.
  ✱ Confirm from coin's outputs which one SIAMCAT reports (its
  `check.associations()` calls coin with the block), and **ask the user**
  whether to offer both (an argument `strata_weights = c('equal',
  'van_elteren')`) or only the one SIAMCAT uses. Recommended: both,
  default `'equal'`, to match SIAMCAT.
- Blocks with only one group contribute nothing (dropped, counted in a
  message). No exact distribution (coin's default for blocks is
  asymptotic too).
- Columns as the unpaired test, with `w` the weighted statistic, `z`, and
  `auc` computed within blocks and averaged with weights \eqn{n_{1b}
  n_{2b}} (✱ check SIAMCAT's blocked AUROC definition from its outputs).

### Generalized fold change

\eqn{\mathrm{gFC} = \frac{1}{|Q|} \sum_{q \in Q} (Q_{trt}(q) - Q_{ref}(q))}
on the normalized values, R's `quantile(type = 7)`. SIAMCAT computes it on
\eqn{\log_{10}} of relative abundance plus a pseudocount (`log.n0`, ✱
1e-5 by default); in mieco it is in the units of `norm`, so
`da_wilcoxon(norm = 'log')` with `pseudocount = 1e-5` and `log_base = 10`
(✱ check whether `da_wilcoxon()` exposes the base; otherwise document the
`log(10)` factor) reproduces SIAMCAT. With `strata`, the quantiles are
pooled over blocks (✱ as SIAMCAT does; confirm).


## Reference implementations

- `stats::wilcox.test(paired = TRUE, conf.int = TRUE)` and
  `stats::t.test(paired = TRUE)`: base R, fixtures by
  `data-raw/expected/paired_tests.r` (stored, as `alpha_wilcox.rds` is).
- Output-only: coin 1.4 `wilcox_test(y ~ g | block, distribution =
  'asymptotic')` (GPL-2), and SIAMCAT 2.18 `check.associations()` (GPL-3)
  for the p-values, AUROC and gFC on a small two-study example.


## Tests

- Paired: matches `wilcox.test()` / `t.test()` at 1e-12 for exact and
  approximate p-values, ties, zero differences, n = 1 and 2 pairs, an
  unbalanced subject (dropped), NA values; pairwise over three groups.
- Stratified: one block equals the unstratified test; blocks with one
  group dropped; matches coin at 1e-10; van Elteren weights against a
  hand computation.
- gFC: against SIAMCAT's fixture and a hand computation.
- `identical()` for cpus 1, 2, 4; `alpha_test()` and `da_test()` pass the
  arguments through; smoke lines.


## Effort

Low-to-medium: one new exact distribution (signed-rank) in C, the blocked
statistic, and the plumbing through two wrappers and four functions.


## References

- van Elteren, P. H. (1960). On the combination of independent two-sample
  tests of Wilcoxon. *Bulletin of the International Statistical
  Institute*, 37, 351-361.
- Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric
  Statistical Methods* (3rd ed.). Wiley.
- Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of
  fecal metagenomes reveals global microbial signatures that are specific
  for colorectal cancer. *Nature Medicine*, 25, 679-689.
- Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome
  meta-analysis and cross-disease comparison enabled by the SIAMCAT
  machine learning toolbox. *Genome Biology*, 22, 93.
- Kleine Bardenhorst, S., Berger, T., Klawonn, F., Vital, M., Karch, A., &
  Rübsamen, N. (2021). Data analysis strategies for microbiome studies in
  human populations: a systematic review of current practice. *mSystems*,
  6(1), e01154-20.
