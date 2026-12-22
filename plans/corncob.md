# `corncob()`: beta-binomial regression of abundance and variability (joins `da_test()`)

**Priority:** 116. **Tier:** **clean room**. corncob 0.4.2 (CRAN,
`License: GPL (>= 2)`, checked 2026-12-03) is output-only; work from
Martin, Witten & Willis (2020, *Annals of Applied Statistics*; the arXiv
version is open), corncob's Rd pages and vignette, and outputs. Read
[README.md](README.md), [da_test.md](da_test.md) and
[deseq2.md](deseq2.md) (another per-feature likelihood model with Wald and
LR tests) first.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- The test is chosen with `lrt = FALSE` (Wald by default), not `test_type` (supervisor's choice, the plan's first option).
- `phi_formula` defaults to the abundance model once corncob's default is confirmed from its outputs.


## What it is

corncob models each taxon's count \eqn{W_i} out of the sample's depth
\eqn{M_i} as **beta-binomial**, with two linear predictors:

- relative abundance \eqn{\mu_i}: \eqn{\mathrm{logit}(\mu_i) = X_i \beta};
- over-dispersion \eqn{\phi_i}: \eqn{\mathrm{logit}(\phi_i) = X^*_i
  \beta^*}.

So it tests **differential abundance** (\eqn{\beta}) and, uniquely among
the common DA methods, **differential variability** (\eqn{\beta^*}: is a
taxon more variable in disease, the "Anna Karenina" pattern of dysbiosis),
each while controlling for the other. Fits are by maximum likelihood per
taxon; tests are Wald (model-based Hessian) or likelihood ratio, each
optionally by parametric bootstrap; BH across taxa. It is in the main
benchmarks (Nearing et al. 2022, where its FDR is inflated on some data;
Yang & Chen 2022; Pelto et al. 2025) and in OMA's DA chapter, so users
expect it beside DESeq2 and edgeR.

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Martin
et al. (2020, W2913649454): **286** (about 57 a year, flat). Europe PMC
microbiome full-text mentions 2022-26 (queries end `AND (microbiome OR
microbiota) AND PUB_YEAR:[2022 TO 2026]`): `(corncob AND "differential
abundance")` **160** (plain `corncob` 579 is inflated by maize "corn
cob"). **Demand 2.** **Effort 3** (clean room; a two-predictor likelihood
per taxon, its derivatives, two tests, and the bootstrap). **D - E = -1.**


## Names

- `corncob()`: the published method's name (README: "a published method
  keeps its name"). A `DA_TESTS` row: id `corncob`, alt_ids `bbdml
  betabinomial`, design `model`, effect column `estimate` (the
  \eqn{\beta} on the logit scale; `base` "logit"), and the registry's
  other columns as `da_test.md` defines them.
- Arguments: the `da_test()` design (`groups`, `data`, `given`,
  `formula`, `term`), plus `phi_formula` (new; corncob's `phi.formula`:
  the variability model; default the same as the abundance model, as
  corncob's `differentialTest()` examples do, ✱ confirm the default),
  `test` cannot be used (wrapper rule), so `lrt = FALSE` (or `test_type =
  c('wald', 'lrt')`; **ask the user**), `n_boot` (0 for model-based
  tests; corncob's `boot` / `B`), `variability = FALSE` (also test
  \eqn{\beta^*}, reported in extra columns), `p_adjust = 'BH'`, `alpha`,
  `seed`, `cpus`. Check every name against README's wrapper table
  (`da_test()` forbids prefixes of `test`, `counts`, `groups`, `data`,
  `formula`: `phi_formula` is fine; a bare `f`/`fo` prefix is not).


## Design

### Signature

```r
corncob(counts, groups = NULL, data = NULL, given = NULL, formula = NULL,
        term = NULL, phi_formula = NULL, lrt = FALSE, variability = FALSE,
        n_boot = 0L, alpha = 0.05, p_adjust = 'BH', margin = 1L,
        max_iters = 100L, tol = 1e-8, seed = 0L, cpus = n_cpus())
```

### Algorithm (✱ every numerical choice to be confirmed against corncob's outputs)

1. Per taxon: maximize the beta-binomial log-likelihood in
   \eqn{(\beta, \beta^*)} with analytic gradient and Hessian (the paper's
   appendix gives the score equations). corncob optimizes with a
   trust-region method (`trust` package) by default; mieco uses its own
   damped Newton / trust-region in C (no dependency), started from a
   binomial GLM fit for \eqn{\beta} and a moment estimate for
   \eqn{\phi}. Converged estimates must match corncob's to about 1e-6
   (optimizer tolerance), not 1e-10: document.
2. Wald: \eqn{z = \hat\beta_j / \mathrm{se}}, se from the inverse observed
   information (✱ corncob's "model-based" Wald uses the observed or the
   expected information? check); two-sided normal p.
3. LRT: refit without the tested term(s) (in the abundance model, and in
   the variability model when `variability = TRUE`), \eqn{2 \Delta \ell}
   on \eqn{\chi^2_{df}}.
4. Parametric bootstrap (`n_boot > 0`): simulate from the null fit, refit,
   p = (b + 1)/(B + 1); per taxon PCG streams, so results are identical
   for any `cpus`.
5. Taxa with all zeros, or perfectly separated designs: `NA` with a
   reason column, as `deseq2()` does.

Threaded over taxa; each fit is small (two to tens of parameters).

### Result

The `da` result (kind `c('corncob', 'da', 'features')`): `feature`,
`estimate`, `se`, `statistic`, `p_value`, `p_adjusted`, `reject`, and with
`variability = TRUE` the same for \eqn{\beta^*} (`phi_estimate`, ...).
Attributes as other `da_test()` methods (`log_base` absent: the scale is
logit; say so). The existing DA plots (volcano, forest) apply.


## Reference implementations

- corncob 0.4.2 `bbdml()` and `differentialTest(formula, phi.formula,
  formula_null, phi.formula_null, test = 'Wald' / 'LRT', boot = FALSE)`
  (output-only) on a subset of `ex_counts` with a two-level and a
  numeric covariate: estimates and se to 1e-6, p-values to 1e-6 relative.
  The bootstrap only statistically. `data-raw/expected/corncob.r`.


## Tests

- Fixtures; a taxon present in one sample; all-zero taxon; a separated
  design; `phi_formula = ~ 1`; `variability = TRUE`; LRT vs Wald on the
  same fit; `da_test(counts, 'corncob', groups, data)` routes here;
  `tests/full/build/test-wrapper_args.r` passes; `da_sensitivity()` runs it.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Medium: about 400 lines of C (likelihood, derivatives, optimizer, tests)
and the R front end; less with `deseq2()`'s per-feature fitting
scaffolding.


## References

- Martin, B. D., Witten, D., & Willis, A. D. (2020). Modeling microbial
  abundances and dysbiosis with beta-binomial regression. *Annals of
  Applied Statistics*, 14(1), 94-115.
- Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
  differential abundance methods produce different results across 38
  datasets. *Nature Communications*, 13, 342.
- Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
  differential abundance analysis methods: current status and potential
  solutions. *Microbiome*, 10, 130.


## Decisions made while implementing (2026-12-21)

Settled from corncob 0.4.2's documentation and outputs (its code was not
read), and by the package's conventions:

- **Signature in the family's order**: `corncob(counts, formula = NULL,
  data = NULL, groups = NULL, term = NULL, phi_formula = NULL, lrt =
  FALSE, variability = FALSE, n_draws = 0L, margin = 1L, alpha = 0.05,
  p_adjust = 'BH', max_iters = 100L, tol = 1e-10, seed = 0L, cpus)`, as
  `deseq2()` and `edger()` (the plan's `given` is `da_test()`'s; the
  methods take `formula` and `term`). The bootstrap count is `n_draws`
  (the glossary's name for draws from a model), not `n_boot`.
- **`phi_formula = NULL` is the abundance model** (confirmed: corncob's
  examples and vignette pass the same formula to both); `~ 1` and any
  other one-sided formula over `data` are accepted, as text too.
- **One row per feature and covariate**: every abundance design column but
  the intercept is tested on its own (Wald, or a likelihood ratio refit
  without that column), as `deseq2()` reports. corncob's
  `differentialTest()` compares two nested models (one p-value per
  feature); for a term of one column (a two-level factor or a number) the
  two are the same test, which the fixtures check. With `variability =
  TRUE` the variability coefficients get `phi_*` columns, and variability
  covariates the abundance model lacks get rows of their own.
- **Wald tests are normal** (`waldchisq()`, and `differentialTest(test =
  "Wald")`, give exactly the normal p-values); corncob's `summary()` /
  `waldt()` use a t-distribution on `n - p - q` df, which mieco does not
  offer. Standard errors from the inverse observed information: corncob's
  `hessian()` page says so, and they agree to 1e-7.
- **The bootstrap p-value is `(b + 1) / (B + 1)`**: `pbLRT()` with `B = 20`
  on a strongly significant taxon gives exactly 1/21. Draws come from the
  fit without the tested coefficient, from PCG stream `f * T + t` (feature
  `f`, test `t`), so results are the same for any `cpus`. A draw whose
  presence pattern leaves a design rank deficient over the samples with
  `0 < W < M` (possible separation) is left out; `n_draws_used` counts the
  draws used.
- **Separation** (corncob's discriminant taxa; corncob 0.4.2 sets their
  Wald p-values to `NA`, but not its LRT p-values): found exactly before
  fitting. A scan in C flags the features whose abundance (variability)
  design, restricted to the samples with `0 < W < M`, has lower rank; for
  those, a direction d of the coefficients with `X_int d = 0` that lowers
  the mean where `W = 0` and raises it where `W = M` (raises the
  over-dispersion at both, for the variability design) exists unless some
  `y > 0` has `V'y = 0` (Stiemke's lemma), checked by non-negative least
  squares (Lawson-Hanson) in R. Separated features get `NA` estimates and
  tests in every column and `reason = "separated"`, for Wald and LRT alike
  (a documented difference). On the fixtures the separated features are
  exactly corncob's discriminant taxa.
- **The total `M`** is each sample's sum over the table given (corncob's
  `M` from a phyloseq object's sample sums); a sample with no counts is an
  error.
- **The optimizer**: Newton on the observed information, damped as
  Marquardt (lambda times each parameter's own curvature: the abundance
  and over-dispersion curvatures differ by orders of magnitude, and plain
  `lambda I` damping crawled for hundreds of iterations), steps capped at
  10 in any coefficient, starting from a binomial GLM and a moment
  estimate of phi no smaller than `0.1 / mean(M)` (from nearer the binomial
  limit, a fit with an interior maximum drifted to phi = 0). It stops when
  the Newton step's predicted gain is below `tol` (default `1e-10`) and
  takes that step. Estimates match corncob's to about 2e-7 (corncob's own
  tolerance), likelihood ratio p-values to about 1e-9.
- **Near the binomial limit** (no over-dispersion, `tau = 1/phi - 1` much
  larger than the counts) the over-dispersion terms cancel to leading
  order; they are summed as series in 1/x of power sums, so such fits
  converge (about 20 iterations) with phi going to 0. corncob stops short
  there (logit phi about -15), so on Poisson data its p-values differ from
  mieco's by up to about 1e-4 relative; mieco's likelihood is never lower.
- **`da_sensitivity()`** varies `phi_formula` (`"~1"` against the base
  run's model): whether modelling variability changes the abundance calls.
  corncob has no normalization or zero treatment to vary.
- **Registry**: effect column `estimate`, `base = "logit"` (a new value:
  log odds ratios, not log fold changes; `log_base` attribute `NA`, so
  plots say "Log odds ratio"); aliases `bbdml`, `betabinomial`,
  `betabinomialregression`; `zero_free_ok = FALSE` (it models counts).
- **Plots**: volcano, MA (x: log10 mean relative abundance), forest (Wald
  intervals) and rank, with `model = "variability"` for the `phi_*`
  columns, as `maaslin3()`'s `model`.
- **Not done**: robust (sandwich) standard errors, Rao tests,
  `contrastsTest()`, other links, non-integer counts.
