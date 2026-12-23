# `alpha_clme()`: order-restricted trend tests of alpha diversity (CLME)

**Priority:** 135 (the owner's question, 2026-12-16: are constrained linear
mixed effects models planned? "Investigate it further and add to
`plans/`", with advice on a separate function such as `alpha_clme()`
against an add-on to `alpha_lm()`). Added out of score order. **Status:**
built 2026-12-22 (all three stages): see "Decisions made while implementing". **Tier:** **clean room**: the reference,
the CRAN package CLME 2.0-13, is GPL-3 (and calls isotone, GPL-2), so it is
output-only. Work from Jelsema & Peddada (2016), Farnan, Ivanova & Peddada
(2014) with its Appendix S1, the papers they cite, CLME's help pages and
CLME's outputs. Read [README.md](README.md), [lm_api_review.md](lm_api_review.md),
[parameter_names.md](parameter_names.md) and [ancombc.md](ancombc.md)
(`ancombc_trend()`, item 23) first.

Reference runs: [clme_reference.r](clme_reference.r) and its output
[clme_reference_output.txt](clme_reference_output.txt) (CLME 2.0-13 on
R 4.3.3, in the scratch library `/opt/rlib-clme`; the case study's
packages from `/opt/rlib-human_macs_hiv`). Numbers below come from there
unless another source is named.

**Recommendation in one paragraph.** Build a separate function,
`alpha_clme()`, joining `alpha_test()` as `test = 'clme'`, not a mode of
`alpha_lm()`: it shares only `alpha_lm()`'s design arguments, would refuse
or redefine eight of its sixteen arguments, returns a different table, and brings what
`alpha_lm()` has never had (a bootstrap, `seed`, Monte Carlo error, and an
estimator that is not least squares or REML). Build it in stages, fixed
effects first (which is how the case study's paper used CLME, 26 times);
a CLME-identical random intercept is costly and uncertain (section 1.3),
so it is an open question for the owner. No `da_clme()`: `ancombc_trend()`
already answers the per-feature question. **Demand 1, effort 3** for
stages 1 and 2 (section 8).


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- Owner, 2026-12-21: build `alpha_clme()` (open question 1).
- **Owner, 2026-12-22 (changes two decisions below, after the findings in
  "Decisions made while implementing"): "Yes for williams as default. Fix
  the sign error."** `statistic = 'williams'` is the default, not `'lrt'`;
  and fits with a random intercept are run to convergence too, instead of
  reproducing CLME's stopping rule.
- Owner, 2026-12-21: stage 3 is **(a), CLME's own mixed-model estimator** (open question 2): the I-MINQUE start, Algorithm A.1's EM and the EBLUP bootstrap, pinned from the appendix and from CLME's outputs. Where parity cannot be reached, say exactly where and by how much in "Differences from CLME".
- Open questions 3 to 7 (supervisor's choice, the plan's recommendations where it gives one): the pooled case reports p = 1; defaults `patterns = c('increasing', 'decreasing')`, `n_bootstraps = 1000`, p as count / B (as CLME and `ancombc_trend()`); the LRT-type statistic stays the default, Williams' offered; the cytokines are not added to the case study; a Jonckheere-Terpstra test is not part of this item (listed in TODO.md as a candidate for the owner).

- 2026-12-23: with p as count / B, a p-value of 0 means below 1 / B. The
  number is kept; `print()`, the plot's subtitle and line, and
  `as.data.frame()` (`p_value_bound`, `p_adjusted_bound`) say the bound
  (attribute `p_value_bound`), and the plot's line is solid only where the
  adjusted bound is 0.05 or less. The methods sentence gives the levels in
  the order tested (`levels` in the history's step).


## Decisions made while implementing (2026-12-22)

Everything about CLME below was found from the papers, its help pages and
its outputs (2.0-13); its source was not read. Where section 1 or 6
differs, this section is right.

**How CLME fits (pinned; `src/alpha_clme.c` has the whole algorithm).**

- *I-MINQUE*: starts at 1 for tau^2 and the OLS RSS_g / n_g for the
  residual variances (not converged to REML: it stops at the rule below),
  values below sqrt(machine epsilon) raised to it.
- *The EM* is Algorithm A.1 with one step of each update per iteration:
  (A1) at the old variances, then (A2) to (A4) together at the new residual
  variances, the old tau^2 and the old coefficients, then the projection of
  theta1 with weights diag(X1' Psi^-1 X1). It starts from OLS and RSS / n
  (not MINQUE's residual variances).
- *The stopping rule*, for both: mean(|new - old| / old) < 1e-4, **the old
  value with its sign**. For the coefficients this is a bug: a negative
  coefficient makes the mean negative, and the iteration stops, sometimes
  after one step, whatever `em.eps` is. It explains section 1.3's "neither
  a constrained GLS fit nor ..." (0.04).
- *Covariance and null estimate* use the last iteration's Psi: its new
  residual variances with the tau^2 it began with (so section 1.3's
  "mixture", MINQUE tau^2 with EM sigma^2, is what one iteration gives).
- *The bootstrap*: residuals y - Xb (not minus the random effects) and
  predicted random effects of the GLS fit at (MINQUE tau^2, OLS RSS_g /
  n_g), standardised (residuals within their variance group, then pooled),
  rescaled by those same variances (not the EM's), added to X theta0;
  refits start from the observed MINQUE tau^2. The draws of the subjects
  come first, then the samples'. With this, the p-values of
  `summary(seed =)` are reproduced exactly, the global one included: the "2
  of 100 samples" of sections 1.5 and 8 were a wrong rescaling.
- *Several orders*: the global p-value takes each sample's largest
  statistic; the individual ones, the observed winner's contrasts.
- `confint()` rounds to 3 decimals. With two levels `ts.ind` repeats its
  one statistic.

**Decisions.**

- *Without a random intercept, exact fits* (section 6's choice): the
  constrained least squares fit by the QP, then a refit with each pooled
  set as one column (so pooled means are identical, and a fully pooled fit
  has a statistic of exactly 0). With `var_equal = FALSE`, repeated with
  sigma_j^2 = RSS_j / n_j to convergence. CLME at its defaults stops short:
  by up to 0.08 residual SDs in 40 simulated data sets, and by 0.07
  species for the case study's richness (`em.eps = -1e10` makes it run all
  `em.iter` steps, to the same numbers as mieco's).
- *With a random intercept, the same point of convergence* (the owner,
  2026-12-22; CLME's rule was reproduced before that). Algorithm A.1's step
  repeated with a correct criterion (relative changes by absolute value)
  takes 200 to 600 iterations to 1e-10, and never ends when tau^2 goes to 0,
  so the limit is computed directly, in 5 to 15 rounds: theta given the
  variances (the equations of the levels' pooled sets) and the variances
  given theta (their maximum likelihood, tau^2 >= 0, by Fisher scoring).
  Checked: against the repeated step in plain R on 50 random designs
  (1e-6 or better, but for 6 whose tau^2 the step was still taking to 0);
  against CLME run to convergence (the fixtures); in the build tests,
  that a step from the result stays there, that shifting the values changes
  nothing but the means, that it is `alpha_lm(reml = FALSE)`'s fit where the
  order holds, and the fixed-effects fit when tau^2 is 0.
- *With a random intercept and `var_equal = FALSE`*, equation (A5), the
  constrained GLS fit, takes the place of the projection in the diagonal
  metric, whose equations for a pooled set can then be singular: the
  iteration, CLME's included, ran away in one of 50 random designs (its
  variances past 1e5). The two agree where no levels are pooled (fixture
  `m_v`). Where levels are pooled they don't: in the earlier `m_v` design,
  by 0.27 in a mean (residual SD about 1.4). There Williams' statistic
  gave p <= 0.05 for 5% and 6% of 1,500 null data sets of 48 and 96.
- *The p-values*, on CLME's own 40 draws, before (its rule) and after: the
  same in 5 of 9 mixed designs; 0.40 to 0.375, 0.20 to 0.225 and 0.625 to
  0.6 in three; 0.10 to 0.35 for the tree design, which CLME had stopped
  after one step. One individual test changed in 3 of the 9
  (0.325 to 0.2, 0.125 to 0.1, 0.125 to 0.15).
- *The default statistic is `'williams'`* (the owner, 2026-12-22), because
  **CLME's own, `'lrt'`, does not hold its level**, a finding this plan did
  not have. See the table in `?alpha_clme`, "Which statistic": in null
  data with four groups, `'lrt'` gives p <= 0.05 for about 19% of data sets
  of 24 samples and 10% of 48, and with a random intercept almost never;
  `'williams'` gives 5% to 6% throughout. mieco's statistic and bootstrap
  are CLME's draw for draw, and CLME run by itself gave 19.7% (300 data
  sets of 24 samples, 200 draws), so this is the method's. `'lrt'` is for
  reproducing CLME analyses.
- `patterns` as matrices take rows of one 1 and one -1 (CLME's own
  format), not general constraints: the exact pooling relies on it.
- `nodes` given without a pattern that has nodes is an error. An umbrella
  of unknown peak tries the inner levels only (at an end it is a monotone
  order); CLME's own search differs in this.
- `var_equal = FALSE` needs two samples per level, and a residual variance
  is kept above 1e-6 of the overall one (a resampled level can have
  identical residuals).
- `n_bootstraps` is 1 to 1e5.
- A character or logical term is refused, as planned, so the schema gained
  a data condition, `ordered` (numeric, or a factor), and `mieco_data()`'s
  columns a `factor` field: a front end can tell before running.
- `qp_solve()` stays in `src/ancombc.c`, declared in `src/mieco.h` (its
  helpers are used there), not moved to a file of its own.
- The plot's line is solid where a step is significant and dashed where
  not (section 5.1 had it the other way round), and with covariates is
  drawn at their averages (CLME's means, at covariates of zero, can lie far
  from the boxes).
- `as.data.frame(part =)`: `tests`, `means`, `constraints`, `coef`.
- The fixtures are simulated: CLME's own data sets (rat.blood, fibroid;
  GPL-3) are not copied into mieco.
- The case study's article has its CLME section (section 7, steps 1 to 4;
  not the cytokines, as decided).


## 1. What CLME does

### 1.1 The model

From the JSS paper (section 2.1) and `?CLME-package`:

\[ Y = X_1\theta_1 + X_2\theta_2 + U\xi + \epsilon \]

- \(X_1\) (\(N \times p_1\)) codes the **constrained effect**, an ordered
  factor, one indicator column per level with **no intercept** (CLME drops
  the intercept, so \(\theta_1\) are the levels' means given the
  covariates, not contrasts with a reference).
- \(X_2\theta_2\): covariates, unconstrained (factors in treatment coding).
- \(U\xi\): random effects, written as lme4's `(1 | id)`; \(\xi\) has
  covariance \(T = \mathrm{diag}(\tau_1^2 I_{c_1}, \ldots, \tau_q^2
  I_{c_q})\): independent random intercepts, one variance per term (no
  random slopes, no correlated effects).
- \(\epsilon\) has covariance \(\Sigma = \mathrm{diag}(\sigma_1^2 I_{n_1},
  \ldots, \sigma_k^2 I_{n_k})\): one residual variance, or one per group
  given by `gfix` (heteroscedastic residuals; the JSS example gives every
  time point its own variance with `gfix = rat.blood$time`).
- The constrained effect must be the first term of the formula. A
  non-ordered factor is forced into its levels' order with a warning
  ("attempting to force ordering ... Assumed order: G1 < G2 < G3 < G4");
  a numeric variable is treated as a factor of its sorted values.
  Incomplete rows are dropped silently.

### 1.2 The constraints

\(H_0: \theta_{1,1} = \ldots = \theta_{1,p_1}\) against \(H_a: C\theta
\ge 0\) with at least one strict inequality. `constraints` is a list:

- `order`: `"simple"` (monotone), `"umbrella"` (rises to the node, then
  falls), `"simple.tree"` (every level against the node, the control);
- `decreasing`: for simple orders the direction; for umbrella and tree
  orders whether the node is the peak or the valley (the help page's
  wording, "does the nodal parameter have the greatest value", is easy to
  misread; CLME reports a peaked umbrella as `inc.dec = "decreasing"`);
- `node`: the umbrella's peak (or valley) or the tree's root;
- or custom matrices: `A` (\(r \times 2\): each row the indices of the
  smaller and the larger coefficient, isotone's `isomat` format) and `B`
  (the contrasts of the Williams-type statistic, needed with `tsf =
  w.stat`). The JSS fibroid example combines race and age into one
  six-level factor and constrains age within race with a custom `A`.

`order`, `node` and `decreasing` may be vectors: every combination is
tested, the largest statistic wins and names the "estimated order", and the
bootstrap takes, in each sample, the largest statistic over **all**
candidate orders (JSS section 3.1). Without `constraints`, CLME searches
every simple and umbrella order in both directions (12 distinct orders for
6 levels, measured; the simple tree is not searched). With `order =
"umbrella"` and no `node`, every peak is searched (an unknown peak: 10
orders for 6 levels). `all_pair = TRUE` tests all pairs instead.

### 1.3 The estimator

**Published method** (Farnan et al. 2014, section 2.3 and Appendix S1,
Algorithm A.1): an EM-type algorithm. Step 0: ordinary least squares for
\(\theta\), iterated MINQUE (Rao 1972; I-MINQUE, Rao & Kleffe 1988) for
the variance components, negative values replaced by 0.01. Then alternate
updates of the variance components and of \(\theta\) and the random
effects (Steps 1 and 2a, equations A1–A4) with (2b) a "PAVA type" isotonic step on
\(\theta_1\) along the lines of Hwang & Peddada (1994), with weights
proportional to the sample sizes, until convergence (`em.eps = 1e-4`,
`em.iter = 500`). The JSS paper says CLME does the isotonic step with
isotone's `activeSet()` (`mySolver = "LS"`: least squares) rather than
PAVA. The appendix's equations (A1)–(A5) are equation objects in the Word
file; the text around them is above.

**What CLME 2.0-13 returns, from outputs** (section 2 of the reference
output; nothing here comes from its source):

- **Fixed effects (no random term), one residual variance:** \(\tilde\theta\)
  is exactly the constrained least-squares estimate (minimum residual sum
  of squares subject to the order, covariates refitted): with `em.eps =
  1e-12` it equals a brute-force constrained least squares to 1e-12; at
  the default `em.eps = 1e-4` it is off by up to about 6e-5.
  `ssq` is the constrained fit's \(\mathrm{RSS}/N\) (a maximum-likelihood
  divisor, not \(N - p\)). `cov.theta` is `ssq` \((X'X)^{-1}\) (ratio
  constant to 10 digits). The null estimate `theta.null` is the
  sample-size-weighted mean of \(\tilde\theta_1\) in every level, with the
  covariates **kept at the constrained fit's values** (not the null
  model's least squares fit: 0.7251 against 0.7429 in the probe).
- **Random intercept:** the MINQUE start `mq.phi` equals lme4's REML
  variances (rat.blood: 2.43152, 0.81642 against `lmer()`'s 2.43151,
  0.81642), as theory says of a converged I-MINQUE. The EM then moves them
  (2.2006, 1.0314), and `cov.theta` is the GLS covariance with the MINQUE
  \(\tau^2\) and the EM \(\sigma^2\) (to 3e-14): a mixture. On an
  unbalanced simulated design with an order violation, \(\tilde\theta\)
  differs from a constrained GLS fit at either set of variances by about
  0.04, is not the weighted PAVA of the partial-residual means given its own
  random effects, and the random effects returned are not the BLUPs at the
  returned variances. **So the mixed-model estimator can only be matched by
  reproducing Algorithm A.1's update equations and stopping rules exactly**,
  from the appendix and outputs. A singular random effect is floored at
  1.49e-8 (\(\sqrt{\epsilon}\)), not the paper's 0.01.
- `gfix`: one `ssq` per group (four for the four-group probe); how they
  are estimated is not pinned down yet (stage 2).
- Confidence intervals (`confint()`): \(\tilde\theta \pm z\,
  \mathrm{se}(\hat\theta)\), the constrained estimate with the
  unconstrained standard error and normal quantiles.

### 1.4 The test statistics

- **Global, "likelihood ratio type"** (`tsf = lrt.stat`, the default),
  motivated by Rosen & Davidov (2012) but not given as a formula in either
  paper. From outputs (`lrt.stat()` on chosen inputs, and on fits):
  \[ T = 2\,(\tilde\theta - \tilde\theta_0)'\,\widehat{\mathrm{Cov}}(\hat\theta)\,(\tilde\theta - \tilde\theta_0) \]
  over all of \(\theta\) (the covariates cancel, since they are equal in
  both). It multiplies by the covariance, **not its inverse**, so it is not
  a likelihood ratio, Wald or chi-square statistic and has no scale: it
  grows with the fourth power of the response's units (CRP: 8.1e10; IL-6:
  0.0049; Shannon: 3.5e-6). Bootstrap p-values are unaffected by units
  (the bootstrap statistics scale the same way), but the statistic weights
  imprecise means more, not less. The JSS paper (CLME 2.0-6) printed 0.17
  for rat.blood's hematocrit where 2.0-13 gives 0.34062: the factor 2 was
  added between versions.
- **Global, Williams type** (`tsf = w.stat`; JSS eq. 3): \(W = \max_i
  (\tilde\theta_{B_{i2}} - \tilde\theta_{B_{i1}}) /
  \sqrt{\widehat{\mathrm{Var}}(\hat\theta_{B_{i2}} - \hat\theta_{B_{i1}})}\):
  constrained differences over unconstrained standard errors, for the
  largest hypothesised differences (last minus first for a simple order;
  node against each end for an umbrella; each level against the root for a
  tree).
- **Individual tests** (`tsf.ind = w.stat.ind`, the default; a user may
  give another function): the same ratio
  for every row of `A` (adjacent levels for a simple order), each with its
  own bootstrap p-value, **unadjusted**.

### 1.5 The bootstrap

`clme()` only fits; `summary(fit, nsim = 1000, seed = NULL)` runs the
bootstrap (`nsim` and `seed` may be given to `clme()` and are passed on).
Each sample (JSS section 3.2; Farnan et al. Algorithm A.2, the "EBLUP
bootstrap"):

1. \(\hat\theta_0\): the estimate under \(H_0\).
2. Unconstrained residuals \(\hat\epsilon = (I - X(X'\hat\Psi^{-1}X)^{-1}
   X'\hat\Psi^{-1})Y\) and predicted random effects \(\hat\xi =
   \hat T U'\hat\Psi^{-1}\hat\epsilon\), \(\hat\Psi = U\hat TU' +
   \hat\Sigma\).
3. Standardise each variance group's residuals and each random term's
   effects by their sample SD.
4. Resample each with replacement, rescale by \(\hat\sigma_i\) and
   \(\hat\tau_i\), and set \(Y^* = X\hat\theta_0 + U\xi^* + \epsilon^*\).

Then refit and recompute the statistics. The p-value is the share of the
`nsim` samples with \(T^* \ge T\): no "+1", so 0 is possible (JSS prints
0.0000). Individual p-values the same, per constraint. Measured:

- The individual p-values of a 100-draw summary on a random-intercept
  model were reproduced exactly from `resid_boot(seed = 11)`'s samples
  refitted with `clme_em(mq.phi = fit$mq.phi)` (the bootstrap fits keep the
  original MINQUE start); the global p-value was 0.28 against 0.26
  recomputed (2 of 100 samples), not explained.
- `resid_boot()` stops with "invalid 'times' argument" on a model without
  random effects (2.0-13), so fixed-effects samples can't be extracted.
- `print(summary(fit))` in 2.0-13 shows the **global** p-value in every
  row of the individual tests (the `p.value.ind` element is right): read
  the object, never the printout.

### 1.6 Determinism, R's RNG, speed, sensitivity

- `clme()` draws no random numbers (no `.Random.seed` created).
- `summary(seed = s)` calls `set.seed(s)`: it creates `.Random.seed` when
  absent and replaces the user's stream; the same seed gives identical
  p-values. Without `seed` it draws from the session's stream.
- The JSS paper's individual p-values (0.148, 0.055, 0.107 for
  rat.blood with seed 42) come out 0.145, 0.039, 0.120 today (R 3.6
  changed `sample()`, and CLME changed since 2.0-6). Published CLME
  p-values are tied to the versions of R and CLME.

Timings (one core; section 4 of the output; the rat.blood fit and the
case study's rows from sections 1–2):

| Design | fit | bootstrap |
|:--|--:|--:|
| fixed, n = 50, 4 levels | 0.012 s | 4.3 s / 1,000 |
| fixed, n = 200 | 0.021 s | 3.8 s / 1,000 |
| fixed, n = 1,000 | 0.024 s | 4.6 s / 1,000 |
| the case study, n = 216 (richness, Shannon) | 0.01 s | 3.1–7.0 s / 1,000 |
| random intercept, n = 40 (10 subjects) | 0.04 s | 2.7 s / 200 |
| random intercept, n = 200 (50 subjects) | 0.44 s | 7.0 s / 200 |
| rat.blood, n = 198 (22 rats, 5 levels) | 0.29 s | 26 s / 1,000 |
| umbrella, unknown peak, n = 120, 6 levels (10 orders) | | 85 s / 1,000 |

About 4 ms per fixed-effects sample and 13–35 ms per mixed-model sample,
all in R: 10,000 samples of one metric take 1–6 minutes. A constrained
least-squares refit in C is microseconds.

Monte Carlo error at the default 1,000 samples is \(\sqrt{p(1-p)/1000}\),
0.01 at p = 0.1, and it decides published claims: CRP's G4 − G3 test in
the case study's main figure is p = 0.049 with seed 123 and 0.063 with
10,000 samples; sCD14's G4 − G3 0.046 and 0.054 (section 7).

**A rounding artefact.** When the data already violate the order
everywhere, \(\tilde\theta\) pools every level, \(\tilde\theta =
\tilde\theta_0\), and \(T\) should be 0, with p = 1 (every \(T^* \ge 0\)).
CLME's \(T\) is rounding noise instead (6.9e-29 for the case study's
richness), and its p-value counts the bootstrap samples whose noise
happens to exceed it: 0.78–0.83 over seeds 1–8, which is 1 minus the share
of null samples that pool completely (0.787 in 2,000 exact draws). The
paper's "increasing trend p = 0.793" (richness) and 0.804 (Shannon) are
this artefact; the honest value is 1. The Williams statistics in the same
fits are exactly 0, with individual p-values of exactly 1.


## 2. Licence and clean-room sources

`CLME` DESCRIPTION: **License: GPL-3** (2.0-13; it imports isotone,
GPL-2). Output-only by the README's rule: no reading of its R files (this
plan used `help()` pages via `tools::Rd_db()`, the JSS paper, the PLOS
paper and its appendix, `getNamespaceExports()`, and outputs).

What each piece needs, all published open access:

| Piece | Source enough to write it | Checked against |
|:--|:--|:--|
| Model, constraint families, `A`/`B` formats, multiple-order search rule | Jelsema & Peddada (2016, JSS 75(1), CC BY 3.0), sections 2–3, Fig. 1 | `create.constraints()` outputs |
| Constrained least squares (fixed effects) | any QP text (Nocedal & Wright 2006); Robertson, Wright & Dykstra (1988) for PAVA | `clme(em.eps = 1e-12)` |
| Variance, covariance, null estimate (fixed effects) | not stated; pinned from outputs (section 1.3) | `ssq`, `cov.theta`, `theta.null` |
| LRT-type statistic | not stated; pinned from `lrt.stat()` outputs | `lrt.stat()` |
| Williams-type statistics | JSS eq. 3; Williams (1971, 1977); Peddada, Prescott & Conaway (2001) | `w.stat()`, `w.stat.ind()` |
| Residual (EBLUP) bootstrap | JSS section 3.2 steps 1–4; Farnan et al. (2014, PLOS ONE 9: e84778, CC BY) Algorithm A.2 | `resid_boot()` samples (mixed models only) |
| Heteroscedastic residuals | Hoferkamp & Peddada (2002, J Multivar Anal 82: 65–87); outputs | `clme(gfix =)` |
| Random intercept: I-MINQUE and the EM | Farnan et al. Appendix S1, Algorithm A.1 (equations A1–A5 as equation objects); Rao (1972); Rao & Kleffe (1988) | `minque()`, `clme_em()` |

Two gaps: the LRT-type statistic and the fixed-effects variance/null
conventions are not written down anywhere, only observable; and the
mixed-model EM's equations exist only in the appendix's equation objects,
which must be read as images. mieco's own active-set QP (`qp_solve()` in
`src/ancombc.c`, MIT) and scikit-learn's PAVA (`pava()` in `src/nmds.c`,
BSD-3) cover the optimisation; nothing needs porting.


## 3. Demand (retrieved 2026-12-16)

- **CLME's paper** (Jelsema & Peddada 2016): Semantic Scholar 27
  citations, 15 in 2022–26 (1, 5, 2, 5, 2); Crossref 23 in all.
  **OpenAlex's count is unusable**: it gives 306 (224 in 2022–26), but
  the citing works it lists are lme4 users, randomised trials and
  psychology papers that cite other JSS articles. Of the 15 recent
  citations, 2 are microbiome papers, both Peddada's group: the ANCOM-BC2
  paper (Lin & Peddada, Nature Methods, online 2023; and its preprint) and the
  case study's paper (Lin et al. 2024, Commun Biol).
- **Farnan et al. (2014):** OpenAlex 9 citations 2022–26; Crossref 19 in
  all.
- **Europe PMC full text, 2022–26:** `"CLME" AND ("constrained" OR "order
  restricted" OR "Jelsema")`: 6, of which 1 microbiome (Lin et al. 2024);
  `("CLME" OR "Jelsema" OR "order-restricted" OR "order restricted") AND
  (microbiome OR microbiota)`: 9, of which only Lin et al. 2024 uses
  CLME. `("isotonic regression") AND (microbiome OR microbiota)`: 34.
  `"Williams test" AND (microbiome OR microbiota)`: 13.
- **What microbiome papers use instead** (Europe PMC full text, 2022–26,
  each `AND (microbiome OR microbiota)`): Jonckheere-Terpstra 166 (56 with
  "alpha diversity" or Shannon); `("trend test" OR "test for trend" OR "p
  for trend" OR "P-trend") AND ("alpha diversity" OR "Shannon")` 367 (in
  practice a linear contrast: the group's rank as a number in a
  regression); Cochran-Armitage 265 (binary outcomes); `("ANCOM-BC2" OR
  ancombc2) AND trend` 345 (an upper bound: "trend" is a common word);
  Mack-Wolfe umbrella tests 4 (all fields).

**How the case study's paper used CLME** (the authors' code at commit
4c3c634, MIT): 26 calls, all **fixed-effects** models, all simple orders
over the ordered exposure groups (four, or five for the alternative
grouping `group2`), increasing and decreasing in
separate calls, `seed = 123`, 1,000 samples, the LRT-type statistic:
richness and Shannon `~ group + abx_use` (the alpha diversity
supplementary figure, `results/figures/supp_alpha.pdf`);
six cytokines `~ group1 + abx_use` (CRP, sCD14 and sCD163 are the
main cytokine figure); four short-chain fatty acids; and the share of
seroconverters, `status ~ group1` on a 0/1 outcome. Their plots show
\(\tilde\theta\) with \(\mathrm{se}(\hat\theta)\) bars and the individual
p-values over adjacent pairs.

**Score: demand 1** (under ~100 citations and mentions; one microbiome
user). The broader need, a trend across ordered groups, is common (about
370 mentions with alpha diversity), but it is met with a linear contrast
or Jonckheere-Terpstra, not CLME.


## 4. What mieco has

- **`ancombc_trend()`** (item 23; `R/ancombc_posthoc.r`, `C_ancombc_trend`
  in `src/ancombc.c`): ANCOM-BC2's trend test, itself a descendant of CLME
  (Peddada's group). Per feature: the estimate closest to \(\hat\beta\)
  in the metric \(V^{-1}\) satisfying \(C\beta \ge 0\) (a QP), statistic
  \(\max(|\beta_{node}|, |\beta_{node} - \beta_k|)\), and a **parametric**
  null (standard normal coefficients, projected with the identity metric
  and scaled by the standard errors), not a residual bootstrap; PCG stream
  per feature; `patterns` (named list of constraint matrices over the
  term's coefficients against the reference), `nodes`, `n_bootstraps =
  100`, `seed`. Reusable:
  - `qp_solve()`: a primal active-set QP for \(\min \tfrac12 x'Gx + c'x\),
    \(Cx \ge 0\), any homogeneous constraint matrix, exact to rounding
    (checked against brute force), dependent constraints allowed. CLME's
    fixed-effects estimate is exactly this with \(G = X'X\), \(c = -X'y\)
    and \(C\) acting on the term's columns; a mixed model's GLS version
    would use \(X'\Psi^{-1}X\). It is `static` in `src/ancombc.c`: move it
    to a shared file (`src/qp.c`, declared in `src/mieco.h`).
  - The pattern builders (increasing as `diag(k)` with −1 below the
    diagonal) in R. CLME's patterns are over level **means** (no
    intercept), ANCOM-BC2's over **contrasts with the reference**; the same
    shapes, written differently.
  - Its optimiser is not a mixed-model fitter: it projects given estimates.
- **The LMM code:** `src/feature_lmm.c` (one random intercept, profiled
  REML or ML, Brent on \(\theta\), Satterthwaite) and `src/lmm_slopes.c`
  (random slopes, Kenward-Roger). One random term per model.
  `feature_lmm.c`'s REML fit gives CLME's MINQUE start (`mq.phi`) to
  I-MINQUE's tolerance; CLME's constrained EM and its bootstrap of
  standardised BLUPs are new code. Random slopes don't exist in CLME.
- **`alpha_lm()`'s `trend`** (D5; `R/lm_grid.r`): `trend = 'day'` gives
  slopes along a numeric variable (emmeans' `emtrends()`). A different
  thing from a trend test across ordered groups, so the new function must
  not take an argument `trend`, and its docs say which is which.
- **`pairwise`, `at`:** pairs of levels from one fitted model, two-sided t
  or z tests: no order, no one-sided pooling.
- **Bootstrap infrastructure:** PCG (`src/pcg_basic.c`), `rng_seed(r,
  seed, stream)`, `rng_unif()`, `rng_norm()` (`src/rng_dist.c`), one
  stream per independent unit so results don't depend on `cpus`;
  `n_bootstraps` and `seed` in `ancombc_trend()`, `hill_extrapolation()`,
  `lefse()`, `volatility()`, `titan()`. Nothing yet resamples model
  residuals: the resampling loop (bounded integers from `rng_unif()`) is
  new but small.
- **Linear trend:** `alpha_lm(x, ~ score + abx_use, by = 'onedf')` with
  `score <- as.integer(group)` is the "P for trend" most papers report
  (two-sided). On the case study: richness p = 0.29, Shannon 0.41, CRP
  0.96, sCD14 0.0044, sCD163 0.30. It answers "is there a linear trend";
  CLME answers "are the means ordered" (one-sided, any shape), and they
  differ where a curve is flat then jumps (CRP: linear 0.96, CLME 0.083).
- **Jonckheere-Terpstra** is not in mieco (56 microbiome mentions with
  alpha diversity, more than CLME's one). It would be a small rank test
  beside `alpha_kruskal()`; not part of this plan (open question 7).


## 5. The API question: a separate function or an add-on

### 5.1 Design A: `alpha_clme()` (recommended)

```r
alpha_clme(x, formula = NULL, data = NULL, groups = NULL, term = NULL,
           patterns = c('increasing', 'decreasing'), nodes = NULL,
           statistic = c('lrt', 'williams'), var_equal = TRUE,
           n_bootstraps = 1000L, p_adjust = 'holm', conf_level = 0.95,
           seed = 0L, cpus = n_cpus())
```

- `x`, `formula`, `data`, `groups`, `term`: `alpha_lm()`'s (samples
  matched by name, `NA` rules of `?mieco_missing`, per-metric samples).
  `term` is the constrained variable: a factor, whose **level order** is
  the order tested (ordered or not), or a numeric variable (its sorted
  distinct values); character and logical are refused ("make it a factor
  with its levels in the order to test"). With `groups` alone the model
  is `~ groups`. `term` must be a main effect, in no interaction (refused;
  a combined factor and custom `patterns` cover the fibroid case). Random
  terms: none in stages 1–2; `(1 | subject)` in stage 3; slopes refused.
- `patterns`: what is tested, as in `ancombc_trend()`, extended: names,
  or constraint matrices (one column per level, rows \(C\theta \ge 0\)),
  or a named list of either. Names: `'increasing'`, `'decreasing'`,
  `'umbrella'` (peak at the node), `'valley'` (inverted umbrella),
  `'tree'` (every level at least the node: Williams' and the uterotrophic
  assay's design), `'tree_decreasing'`. Several patterns: the largest
  statistic wins, and each bootstrap sample takes its own largest (CLME's
  rule). Default both monotone directions, as `ancombc_trend()` (CLME's
  default without constraints searches every simple and umbrella order;
  the docs show `patterns = c('increasing', 'decreasing', 'umbrella',
  'valley')` to get it).
- `nodes`: the umbrella's peak or valley, or the tree's root, by level
  name or index; `NULL`: the first level for trees, and **every** inner
  level for umbrellas and valleys (an unknown peak).
- `statistic`: `'lrt'`, CLME's likelihood-ratio-type statistic (its
  default; section 1.4, documented as not a likelihood ratio), or
  `'williams'`. The individual tests are always Williams type.
- `var_equal`: `FALSE` gives each level of `term` its own residual
  variance (CLME's `gfix = term`; `alpha_ttest()`'s name for the same
  choice). Other variance groupings are not offered.
- `n_bootstraps`: resamples (glossary: resamples with replacement);
  default 1,000 as CLME's `nsim`, docs recommending 10,000 for p-values
  near 0.05.
- `p_adjust`: the individual tests' `p_adjusted` over each metric's
  constraints (`'holm'`, the glossary's rule for comparisons of groups);
  `p_value` stays CLME's unadjusted value.
- `seed`, `cpus`: PCG, one stream per (metric, sample), so results are
  identical for any `cpus`.

**Result:** kinds `c('alpha_clme', 'alpha_test')`, one row per metric:

| column | meaning |
|:--|:--|
| `metric` | as every alpha test |
| `pattern` | the pattern with the largest statistic (`'decreasing'`, `'umbrella (G3)'`) |
| `lrt` or `w` | the global statistic, named by `statistic` (`w` as `ancombc_trend()`) |
| `p_value` | share of bootstrap samples with a statistic at least as large |

Attributes: `method`, `n_samples`, `formula`, `term`, `statistic`,
`patterns` (the matrices used), `nodes`, `n_bootstraps`, `seed`,
`p_adjust`, `conf_level`, `var_equal` (when `FALSE`); and

- `means`: `metric`, `group`, `estimate` (\(\tilde\theta\)),
  `unconstrained` (\(\hat\theta\)), `null` (\(\tilde\theta_0\)), `se`
  (\(\hat\theta\)'s, as CLME reports), `ci_lower`, `ci_upper` (CLME's
  `confint()`);
- `constraints`: the winning pattern's individual tests: `metric`,
  `contrast` (`'G2 - G1'`, larger minus smaller as hypothesised),
  `estimate` (the constrained difference), `w`, `p_value`, `p_adjusted`;
- `coef`: the covariates' constrained-fit estimates and standard errors;
- per metric: `resid_var` (one value, or one per level), `random_var`
  (stage 3), `n`;
- `values` (for plots): the values, `term`'s values and name.

`alpha_table()` reads the main table; `plot()` gives `alpha_test`'s box
plot with the constrained means drawn as a line over the boxes (CLME's
plot), dashed where an individual test has `p_adjusted <= 0.05`.

**Wrapper:** `ALPHA_TESTS` row `Order-Restricted Trend Test (CLME),
alpha_clme, model, categorical numeric, clme orderrestricted
constrainedlme ordertrend`; `alpha_test(adiv, 'clme', 'group', meta,
given = 'abx_use', patterns = 'decreasing')` fits `~ group + abx_use`
with `term = 'group'`. None of `alpha_clme()`'s own arguments is a prefix
of `test`, `groups`, `data`, `given` or `formula` (README table). Check
the aliases with the README's snippet (`limmatrend` exists in
`DA_TESTS`; `trend` alone is not proposed, since `alpha_lm(trend =)`
means slopes).

### 5.2 Design B: an add-on to `alpha_lm()` (and `da_lm()`)

```r
alpha_lm(x, formula = NULL, data = NULL, groups = NULL, term = NULL,
         by = 'margin', pairwise = FALSE, at = NULL, trend = NULL,
         p_adjust = 'holm', mu = 0, alternative = 'two.sided',
         conf_level = 0.95, statistic = c('f', 'lrt', 'wald'), reml = TRUE,
         order = NULL, nodes = NULL, var_equal = TRUE,
         n_bootstraps = 1000L, seed = 0L, cpus = n_cpus())
```

`order = 'increasing'` (or `by = 'order'` with `order`) switches to
CLME. Then:

- **Refused or meaningless:** `by` (no ANOVA table), `pairwise` and `at`
  (no pairs; the constraint tests replace them), `trend` (slopes; a name
  that now reads as the opposite of what it does), `mu`, `alternative`
  (the test is one-sided by construction), `reml` (CLME's variances are
  maximum-likelihood or EM, never REML), `statistic = 'f'` and `'wald'`;
  and `statistic = 'lrt'` would change meaning, from a likelihood-ratio
  test of nested fits to CLME's LRT-type bootstrap statistic. Eight of
  sixteen arguments.
- **New arguments that apply only in this mode:** `order`, `nodes`,
  `var_equal`, `n_bootstraps`, `seed`, five, and `seed` would be the first
  random argument of a function that has always been deterministic.
- **The result changes shape:** one row per metric (`pattern`, `lrt`,
  `p_value`) instead of a row per term or coefficient, `means` with
  constrained estimates, and a `constraints` table no other `by` makes.
- **`alpha_test()`** would expose it as `alpha_test(x, 'lm', ...,
  order = 'increasing')`, invisible in `list_alpha_tests()`.
- `da_lm(order =)` would add a per-feature bootstrap to a function whose
  every other mode is closed-form.

### 5.3 Weighed on the `alpha_gam()` criteria

| Criterion | Add-on to `alpha_lm()` | `alpha_clme()` |
|:--|:--|:--|
| Does most of the existing interface apply? | No: the 5 design arguments, `p_adjust`, `conf_level`, `cpus` apply; 8 of 16 are refused or change meaning | It takes those 8 and its own 6 |
| Does the result change shape? | Yes: a third table layout under one function | Its own, of kind `alpha_test` |
| Do the guarantees differ? | Yes: `alpha_lm()` is exact and deterministic; this mode has Monte Carlo error, a `seed`, a non-least-squares estimator, and 10^3–10^4 refits per metric | Stated once, on its own page |
| Name clashes | `trend` (slopes) beside a trend test; `statistic = 'lrt'` with two meanings in one function | `statistic = 'lrt'` means CLME's statistic, in another function |
| Documentation | `alpha_lm()`'s page is already among the longest (curves, means, slopes, random slopes, statistics); a CLME section would add the order families, the bootstrap and the artefacts | A page of its own, with a "which test" line on both |
| Discoverability | Hidden behind an argument; users search "CLME", "trend test", "order restricted" | `list_alpha_tests()`, the `clme` alias, `?alpha_clme` |
| Shared code | — | Both reuse `alpha_values()`, `alpha_data()`, `da_design()`, `formula_random()`, `alpha_result()`: the separate function costs almost no duplicated code |

**Recommendation: Design A, `alpha_clme()`**, for three reasons above
all: (1) almost none of `alpha_lm()`'s testing interface survives, and
what replaces it (patterns, nodes, a bootstrap with `seed`) applies to
nothing else in `alpha_lm()`; (2) the guarantees differ in kind (Monte
Carlo p-values and a seed against exact, deterministic ones), which the
owner already decided calls for a separate function in the `alpha_gam()`
case; (3) `alpha_lm()`'s `trend` and `statistic = 'lrt'` would each
carry two meanings in one function. A published method keeps its name
(README), and the `alpha_` prefix files it with the alpha tests:
`alpha_clme()`, not exported by any base package (checked).

### 5.4 A per-feature version?

**No `da_clme()` now.** `ancombc_trend()` already tests ordered patterns
per feature, with ANCOM-BC2's bias correction, which is what compositional
counts need, and it is CLME's own descendant by the same group. A plain
per-feature CLME on CLR or log values has no demand (no microbiome
mentions), and DA results promise an effect column per feature
(`DA_TESTS`), which a pattern test lacks (`ancombc_trend()` is outside
`DA_TESTS` for that reason). Write `alpha_clme()`'s C core per response
column (as `lm_models()` serves `alpha_lm()` and `da_lm()`), so that a
`da_clme()` is a thin wrapper if a case study ever needs one.

### 5.5 Glossary notes (proposals; parameter_names.md is not edited for an unbuilt function)

- `patterns`: extend `ancombc_trend()`'s meaning (ordered patterns to
  test, as constraint matrices) to names. One difference to document: in
  `ancombc_trend()` the matrices act on the term's coefficients against
  the reference level, in `alpha_clme()` on the levels' means.
- `nodes`: the nodal level of each pattern (Peddada's term): an
  umbrella's peak or a tree's root. In `ancombc_trend()` it is the
  coefficient whose contrasts give the statistic (ANCOM-BC2's `node`), a
  related use; `NULL` means "search every node" here only.
- `statistic`: values `'lrt'` (CLME's likelihood-ratio type) and
  `'williams'`: a second set of values beside `alpha_lm()`'s `'f'`,
  `'lrt'`, `'wald'`.
- `var_equal`: `alpha_ttest()`'s meaning, generalised to k levels.
- `n_bootstraps`: default 1,000 (CLME's `nsim`); `seed`, `p_adjust`
  (`'holm'`), `conf_level` as everywhere.
- Rejected names: `order` (base R's `order()`, and the glossary's
  `order` of `nodf()`), `trend` (D5's slopes), `constraints` (kept for the
  result attribute), `decreasing` (the glossary's sort direction in
  `pairwise_letters()`), `gfix`, `nsim`.


## 6. Parity plan

**Exact (to about 1e-10), fixed effects:** \(\tilde\theta\), \(\hat\theta\),
\(\tilde\theta_0\), `ssq`, `cov.theta`, the LRT-type and Williams
statistics (global and individual), `confint()`, the winning pattern of a
search. CLME's defaults stop its iteration at `em.eps = 1e-4` (estimates
off by up to 6e-5), so the fixture script calls `clme(em.eps = 1e-12,
em.iter = 1e5)`; the docs say mieco's are the exact constrained
least-squares solutions, CLME's to its tolerance ("Differences from
CLME"). `var_equal = FALSE` likewise, once its estimator is pinned (stage
2).

**The bootstrap engine, exactly:** an internal `alpha_clme_details(...,
boot_index =)` takes an \(n \times B\) matrix of resampling indices in
place of the PCG draws (as `ancombc_trend_details(null_draws =)` does).
The fixture script draws indices with R's RNG, builds each \(Y^*\) by
JSS steps 1–4, refits each with `clme(nsim = 0, em.eps = 1e-12)` and
records CLME's statistics and the exceedance counts; mieco must give the
same counts. For mixed models (stage 3), `resid_boot(seed =)` returns
CLME's own samples, and the resampled positions can be recovered by
matching values (the standardised residuals are distinct), which also
tests the sample construction; for fixed models `resid_boot()` errors
(section 1.5), so there the construction is checked against the papers'
description only.

**To Monte Carlo error:** p-values from mieco's PCG draws against CLME
`summary(nsim = 10000)`: \(|p_{mieco} - p_{CLME}| \le 4\sqrt{2p(1-p)/10^4}\)
(0.017 at p = 0.1, 0.028 at p = 0.5), both with 10,000 samples, and the
same decisions at 0.05 where p is not within that band of 0.05.
Identical p-values to CLME's are impossible: CLME draws with R's RNG.

**Conventions to fix in mieco (and test):**

- p = (count of \(T^* \ge T\)) / B, CLME's (no +1; `ancombc_trend()` does
  the same), with a **relative** tolerance: \(T^* \ge T(1 - 10^{-9})\),
  and \(T\) computed so that a fully pooled fit gives exactly 0 (the
  pooled levels' means come from one block). mieco's `perm_p()` uses an
  absolute `sqrt(.Machine$double.eps)`, which would be wrong here: \(T\)
  scales with units to the fourth power (Shannon's 3.5e-6 is near it).
  With these, the case study's increasing tests give p = 1 where CLME
  gives 0.79–0.81 (section 1.6). The fixture marks those cases and checks
  p = 1.
- Ties among \(T\) over patterns: the first in the order of `patterns`.

**Edge cases for the tests:** ties and pooling (all levels pooled, two
blocks); an order already satisfied (\(\tilde\theta = \hat\theta\), as
rat.blood's hematocrit); two levels; a level with one sample; a level
with no samples (error); unbalanced levels (the null mean is
size-weighted); a covariate confounded with `term` (error, rank);
missing values in a metric (that metric's samples) and in a variable
(left out, warning); an unknown umbrella peak (6 levels, the search of
distinct patterns, the same pattern as CLME's estimated order); a tree;
custom matrices, dependent or redundant rows (the QP allows them);
`var_equal = FALSE` with a level of one sample (error: no variance);
numeric `term`; `cpus` 1, 2, 4 identical; the same `seed`, identical;
`.Random.seed` untouched. Stage 3 adds: a singular random effect (CLME
floors \(\tau^2\) at 1.49e-8), unbalanced subjects, subjects confounded
with `term`.


## 7. Reproducing the case study's CLME results

**What can be reproduced** (the reference run, section 1 of the output):

| Analysis | Published | CLME 2.0-13, seed 123 | CLME, 10,000 samples |
|:--|:--|:--|:--|
| Richness, increasing | 0.793 | 0.793 | 0.806 (artefact; exact p = 1) |
| Shannon, increasing | 0.804 | 0.806 | 0.806 (artefact; exact p = 1) |
| Richness, decreasing | 0.121 (1, 0.189, 0.098) | 0.121 (1, 0.189, 0.098) | 0.113 (1, 0.185, 0.100) |
| Shannon, decreasing | 0.3 (1, 0.096, 0.326) | 0.300 (1, 0.096, 0.326) | 0.287 (1, 0.088, 0.330) |
| CRP, increasing | 0.083 (1, 1, 0.049) | 0.083 (1, 1, 0.049) | 0.093 (1, 1, 0.063) |
| sCD14, increasing | 0.014 (0.135, 0.046, 0.046) | 0.014 (0.135, 0.046, 0.046) | 0.018 (0.134, 0.044, 0.054) |
| sCD163, increasing | 0.068 (0.203, 1, 0.061) | 0.068 (0.203, 1, 0.061) | 0.067 (0.226, 1, 0.060) |

(Individual tests in brackets, G2 − G1, G3 − G2, G4 − G3.) The
published values come from the paper's alpha diversity supplementary
figure and its main cytokine figure, as the authors saved them in
`results/figures/supp_alpha.pdf` and `main_cytokine.pdf`. Every published
CLME number is reproduced by CLME 2.0-13 with the authors' seed, except
Shannon's increasing p (0.804 against 0.806), which is the rounding
artefact (section 1.6): which noise wins can change with any package
version along the way.
The statistics, estimates and standard errors are in the output to 12
digits.

**The article's section** ("Trend tests across the exposure groups"),
once `alpha_clme()` exists, replacing the table row "not in mieco; the
reference values are listed":

1. `alpha_clme(adiv[, c('Observed', 'Shannon')], ~ group + abx_use, adiv,
   term = 'group', patterns = 'increasing', n_bootstraps = 10000)` and the
   same with `'decreasing'`, on mieco's rarefied table, with the plot.
2. A published / reference / mieco table as the alpha section's: the
   p-values agree to Monte Carlo error (and the rarefaction draw).
3. Exact agreement on the same draw: `reference.r` gains a block running
   `clme(em.eps = 1e-12)` on mieco's `rarefy(seed = 1)` table, as it
   already does for `lm()`, and the article checks \(\tilde\theta\),
   standard errors and both statistics with `stopifnot(all.equal())`.
4. The increasing tests: mieco gives p = 1 where the paper gives 0.793
   and 0.804, with two sentences on why (all four means pooled; CLME
   compares rounding noise). Same conclusion: no increasing trend.
5. Optionally, the main cytokine figure (CRP, sCD14, sCD163 are in
   `df_v1.csv`, already downloaded; no new data): CLME's statistics
   exactly, the p-values to Monte Carlo error, and a remark that CRP's
   G4 − G3 "p = 0.049" is 0.063 with 10,000 samples, so its significance
   depends on the draw. This turns the row "Cytokines ... not attempted"
   into a partial yes.

The reference output is small (about 80 lines) and is committed beside
this plan; the article's own `reference.r` would gain only the
same-draw block.


## 8. Stages, effort, questions, risks

**Stage 1: fixed effects, one residual variance.** `alpha_clme()` with
`patterns` (all named families, custom matrices, multiple-pattern
search, unknown peaks), `nodes`, both statistics, individual tests, the
residual bootstrap (PCG, threaded over samples), the result, plot,
`ALPHA_TESTS` row, docs, fixtures (`data-raw/expected/alpha_clme.r`:
rat.blood without its random term, the fibroid custom constraints, the
case study's four models, simulated designs with violations, umbrellas
and trees), tests. `qp_solve()` moves to a shared file. The case study
section. About 400 lines of R, 500 of C. **Effort 3** (clean room, three
conventions pinned from outputs, but the QP, the design code and the PCG
streams exist).

**Stage 2: `var_equal = FALSE`.** CLME's `gfix` estimator for fixed
effects (iteratively weighted constrained least squares, to be pinned
from outputs), the bootstrap standardising per level. Small.

**Stage 3 (owner's decision): a random intercept.** Either (a) CLME's
estimator: I-MINQUE start (= `feature_lmm.c`'s REML), Algorithm A.1's EM
from the appendix's equations, the EBLUP bootstrap; parity uncertain
(section 1.3), effort 4–5; or (b) mieco's own constrained GLS at REML
variances (the QP with \(G = X'\hat\Psi^{-1}X\)), principled and cheap
(effort 2 on stage 1), but agreeing with CLME only roughly (0.04 in the
probe) and so documented as a different estimator.

**Not planned:** `da_clme()` (section 5.4); random slopes; several
random terms; the all-pairs mode (`all_pair`), which is
`alpha_lm(pairwise = TRUE)`'s job.

**Score: demand 1, effort 3 (stages 1–2), D − E = −2.** Stage 3 (a)
would make it effort 4–5.

**Open questions for the owner:**

1. Build it at all? One microbiome paper uses CLME (the case study's);
   the alternative is a paragraph in the article showing
   `alpha_lm(~ score + abx_use)`'s linear trend and listing CLME's
   values, as now.
2. Stage 3: CLME's own mixed-model estimator (costly, parity uncertain),
   mieco's constrained GLS (cheap, different numbers), or no random terms?
3. The pooled case: report p = 1 (recommended), or reproduce CLME's
   rounding-noise p (0.79 for the case study)?
4. Defaults: `patterns = c('increasing', 'decreasing')` (as
   `ancombc_trend()`) or CLME's search of every simple and umbrella order;
   `n_bootstraps` 1,000 (CLME) or 9,999; p as count / B (CLME,
   `ancombc_trend()`) or (count + 1) / (B + 1) (`perm_p()`).
5. Keep CLME's LRT-type statistic as its default (parity), or default to
   Williams', which has a scale (CLME's \(2d'\widehat{\mathrm{Cov}}d\)
   weights imprecise means more)?
6. Add the cytokines of the main figure to the case study (section 7,
   step 5)?
7. A Jonckheere-Terpstra test (56 microbiome mentions with alpha
   diversity; a rank test, cheap) as a separate small item?

**Risks:**

- The mixed-model estimator (stage 3a): its equations are only in the
  appendix's equation objects, and the probes show internal choices
  (variance mixtures, non-BLUP random effects) that the text doesn't
  state.
- Version drift: CLME's statistic doubled between 2.0-6 and 2.0-13, and
  its p-values follow R's `sample()`; fixtures name the version and R.
- One unexplained difference: in a random-intercept probe the global
  p-value differed by 2 of 100 samples from a recomputation on
  `resid_boot()`'s samples, though the individual p-values matched
  exactly.
- The statistic's lack of scale makes tolerances tricky (relative only).
- Low demand: the function may serve one case study.


## Registration and docs (when built)

NAMESPACE, `ALPHA_TESTS`, `METHOD_ADDED`, `METHOD_INFO`, the method
guide, schema (`FN_PARAMS`, `FN_RETURNS`), `MIECO_PLOTS` (`alpha_clme`:
`box`), `plot_mieco_alpha_clme()`, `TOPICS`, pkgdown (Hypothesis Tests),
the CRAN smoke test, NEWS, references (Jelsema & Peddada 2016; Farnan et
al. 2014; Williams 1971, 1977; Robertson, Wright & Dykstra 1988;
Hoferkamp & Peddada 2002; Rao 1972), glossary rows (section 5.5), a
"which test" line in `alpha_lm()`'s and `alpha_kruskal()`'s pages ("a
trend across ordered groups: `alpha_clme()`; slopes along a numeric
variable: `alpha_lm(trend =)`"), [guides.md](guides.md)'s gap row, and
the case study (section 7). Sections of the help page: "Differences from
CLME" (exact constrained solutions; p = 1 when pooled; PCG draws; `seed`
never touches `.Random.seed`; level order from the factor; Holm-adjusted
individual tests added; no `all_pair`).


## References

- Jelsema CM, Peddada SD (2016). CLME: an R package for linear mixed
  effects models under inequality constraints. J Stat Softw 75(1): 1–32.
  doi:10.18637/jss.v075.i01
- Farnan L, Ivanova A, Peddada SD (2014). Linear mixed effects models
  under inequality constraints with applications. PLOS ONE 9(1): e84778,
  with Appendix S1. doi:10.1371/journal.pone.0084778
- Hoferkamp C, Peddada SD (2002). Parameter estimation in linear models
  with heteroscedastic variances subject to order restrictions. J
  Multivar Anal 82: 65–87.
- Hwang JTG, Peddada SD (1994). Confidence interval estimation subject to
  order restrictions. Ann Stat 22: 67–93.
- Lin H, et al. (2024). Sexual behavior is linked to changes in gut
  microbiome and systemic inflammation that lead to HIV-1 infection in
  men who have sex with men. Commun Biol 7. doi:10.1038/s42003-024-06816-z
- Peddada SD, Prescott KE, Conaway M (2001). Tests for order restrictions
  in binary data. Biometrics 57: 1219–1227.
- Rao CR (1972). Estimation of variance and covariance components in
  linear models. J Am Stat Assoc 67: 112–115.
- Robertson T, Wright FT, Dykstra RL (1988). Order Restricted Statistical
  Inference. Wiley.
- Rosen S, Davidov O (2012). Order-restricted inference for multivariate
  longitudinal data with applications to the natural history of hearing
  loss. Stat Med 31: 1761–1773.
- Williams DA (1971). A test for differences between treatment means
  when several dose levels are compared with a zero dose control.
  Biometrics 27: 103–117; (1977) Some inference procedures for
  monotonically ordered normal means. Biometrika 64: 9–14.
