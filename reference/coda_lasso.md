# Compositional lasso: penalized log-contrast regression

Predicts an outcome (a measurement, or one of two classes) from a
feature table and picks out the features that matter, in a way that
respects compositionality: the **log-contrast model** (Aitchison &
Bacon-Shone 1984; Lin et al. 2014), fitted with an elastic-net penalty
and the penalty chosen by cross-validation. `coda_lasso()` constrains
the features' coefficients to sum to zero, as zeroSum does
(Altenbuchinger et al. 2017); `coda_lasso_pairwise()` puts the penalty
on all pairwise log ratios, as coda4microbiome's `coda_glmnet()` does
(Calle et al. 2023).

## Usage

``` r
coda_lasso(
  counts,
  y,
  data = NULL,
  given = NULL,
  family = "auto",
  margin = 1L,
  pseudocount = "auto",
  l1_ratio = 1,
  lambda = NULL,
  n_lambdas = 100L,
  lambda_min_ratio = "auto",
  standardize = FALSE,
  n_folds = "auto",
  folds = NULL,
  select = c("min", "1se"),
  tol = 1e-08,
  max_iters = 100L,
  seed = 0L,
  cpus = n_cpus()
)

coda_lasso_pairwise(
  counts,
  y,
  data = NULL,
  given = NULL,
  family = "auto",
  margin = 1L,
  pseudocount = "auto",
  l1_ratio = 0.9,
  lambda = NULL,
  n_lambdas = 100L,
  lambda_min_ratio = "auto",
  standardize = TRUE,
  n_folds = "auto",
  folds = NULL,
  select = c("1se", "min"),
  tol = 1e-07,
  max_iters = 100000L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of feature values (samples \\\times\\ features), or
  any of the table types listed under "Input Types". Typically counts;
  any positive scale (counts, proportions, the output of
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md))
  gives the same fit.

- y:

  What to predict: a vector with one value per sample, or the name of a
  column of `data`. Numeric `y` is a measurement
  (`family = 'gaussian'`); a factor, logical or character `y` with two
  values is a class (`'binomial'`; the second level, or `TRUE`, is the
  "event" whose log odds are modelled). Samples whose `y` is `NA` are
  left out, with a warning.

- data:

  A data frame of sample metadata, with one row per sample (matched to
  `counts` by row names when both have them), when `y`, `given` or
  `folds` name its columns. Default: `NULL` Samples with a missing value
  (`NA`) in a variable the call uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- given:

  Covariates to adjust for (age, sex, BMI): a one-sided formula over the
  columns of `data` (such as `~ age + sex`), the names of columns of
  `data`, or a data frame with one row per sample. An rbiom, phyloseq,
  SummarizedExperiment or moxi object gives its sample metadata, every
  column of it. `coda_lasso()` fits them alongside the features,
  unpenalized and outside the zero-sum constraint (zeroSum's
  `penalty.factor = 0` and `zeroSum.weights = 0`);
  `coda_lasso_pairwise()` first regresses `y` on them alone and passes
  that fit as an offset (coda4microbiome's `covar`). Samples with `NA`
  in `given` are left out, with a warning; covariates that are linear
  combinations of others are dropped, with a warning. Default: `NULL`

- family:

  `'gaussian'` (least squares) or `'binomial'` (logistic regression).
  `"auto"` chooses from `y`: `'binomial'` for two classes, `'gaussian'`
  for numbers (see `y`), and says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. Default: `"auto"`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`;
  ignored for other normalizations. `"auto"` (the default) adds nothing
  when `counts` has no zeros, else half the smallest value above zero,
  to two significant digits (0.5 for counts), and says so (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. See **Pseudocount** section.

- l1_ratio:

  The elastic-net mixing parameter, between 0 (ridge) and 1 (lasso): the
  penalty is \\\lambda\[(1 - r)/2 \\\beta\\\_2^2 + r \\\beta\\\_1\]\\.
  glmnet and zeroSum call it `alpha`. Default: `1` for `coda_lasso()`
  (zeroSum's), `0.9` for `coda_lasso_pairwise()` (coda4microbiome's).

- lambda:

  The penalties to fit, or `NULL` for a path of `n_lambdas` values from
  the smallest that makes every coefficient zero down to
  `lambda_min_ratio` times it, evenly spaced on the log scale. Default:
  `NULL`

- n_lambdas:

  The length of the default path. Default: `100`

- lambda_min_ratio:

  The smallest penalty of the default path, as a fraction of the
  largest. `"auto"` uses 0.01 when there are fewer samples than
  coefficients, else 1e-4 (zeroSum's and glmnet's rule), and says which
  (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. Default: `"auto"`

- standardize:

  Penalize each coefficient in proportion to the standard deviation of
  its column (log abundance, or log ratio), as if the columns were
  scaled to unit variance; the constraint and the reported coefficients
  stay on the original scale. Default: `FALSE` for `coda_lasso()`
  (zeroSum's), `TRUE` for `coda_lasso_pairwise()` (coda4microbiome's,
  through glmnet's default).

- n_folds:

  The number of cross-validation folds, which choose \\\lambda\\; `0` or
  `1` for none (then `lambda` must be a single value). `"auto"` uses 10,
  or fewer where the data have fewer: as many as the smallest class of
  `y` has samples (for numbers, as there are samples), but at least 2. A
  message says which (see
  [mieco_conditions](https://cmmr.github.io/mieco/reference/mieco_conditions.md));
  `NULL` is the same. Default: `"auto"`

- folds:

  A fold for each sample instead (any labels; each label is a fold, as
  glmnet's and zeroSum's `foldid`), matched to the samples like `y`.
  Overrides `n_folds` and `seed`. Default: `NULL`

- select:

  Which \\\lambda\\ the result reports: `'min'`, the one with the best
  cross-validated error, or `'1se'`, a larger (sparser) one within a
  standard error of it (see Details). Default: `'min'` for
  `coda_lasso()` (zeroSum's), `'1se'` for `coda_lasso_pairwise()`
  (coda4microbiome's).

- tol:

  The convergence tolerance: zeroSum's `precision` (the change in the
  cost function between sweeps) for `coda_lasso()`; glmnet's `thresh`
  (the largest change of any coefficient's contribution, relative to the
  null deviance) for `coda_lasso_pairwise()`. Default: `1e-8` and
  `1e-7`.

- max_iters:

  The most iterations: zeroSum's outer (active-set) steps for each
  \\\lambda\\ in `coda_lasso()`; glmnet's `maxit`, the most passes over
  the coefficients in all, for `coda_lasso_pairwise()`. Default: `100`
  and `1e5`.

- seed:

  An integer seed for the folds. Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame, a mieco result of kinds `coda_lasso` (or
`coda_lasso_pairwise`), `model` and `features` (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md) and
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
one row per feature in table order: `feature`, `coefficient`
(\\\beta_j\\ at the chosen \\\lambda\\) and `selected`
(`coefficient != 0`). Its attributes:

- `method`:

  `'coda_lasso'` or `'coda_lasso_pairwise'`.

- `intercept`, `lambda`, `select`, `family`, `l1_ratio`, `pseudocount`:

  The fit's intercept, the chosen \\\lambda\\ and the rule that chose
  it, and the settings that qualify the coefficients.

- `covariates`:

  With `given`: the covariates' coefficients (`coda_lasso()`), or those
  of the offset model (`coda_lasso_pairwise()`, with its intercept).

- `folds`:

  Each sample's fold.

- `path`:

  A data frame: `lambda`, `cv_error`, `cv_se` and `n_selected`, one row
  per \\\lambda\\; `cv_measure` names the error (`'mse'`, `'deviance'`
  or `'auc'`).

- `coef_path`:

  The features' coefficients along the path (features \\\times\\
  \\\lambda\\).

- `fitted`:

  A data frame: `sample`, `link` (the linear predictor, the "signature
  score") and, for binomial `y`, `probability`; `cv_link` holds each
  sample's cross-validated linear predictor.

- `performance`:

  Gaussian: `r_squared` (the squared correlation of the fitted and
  observed values), `cv_mse` and `cv_mse_se`. Binomial: `auc`
  (apparent), `cv_auc` and `cv_auc_se` (the folds' AUCs averaged as
  glmnet does, at the chosen \\\lambda\\), and `auprc`, `cv_auprc` and
  `cv_auprc_se`, the same for the average precision (see "Precision and
  recall").

- `pr`:

  Binomial, cross-validated: the precision-recall curve of the second
  class from the cross-validated linear predictors of all the folds
  together (`cv_link`), a data frame `class`, `recall`, `precision`,
  `threshold`, as
  [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)'s
  `pr`, with attribute `prevalence`.

- `y`:

  The outcome as fitted (a factor for binomial `y`).

- `pairs`:

  `coda_lasso_pairwise()` only: the non-zero \\\theta\_{jk}\\, a data
  frame of `numerator`, `denominator` and `coefficient`.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
signature
([`plot_signature()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
[`plot_path()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(with more than one \\\lambda\\),
[`plot_cv()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(when cross-validated) and
[`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(binomial, cross-validated) are also available: see
[coda_lasso_plots](https://cmmr.github.io/mieco/reference/coda_lasso_plots.md).

## Details

### The log-contrast model

For samples \\i\\ and features \\j\\, with \\g\\ the identity (gaussian)
or the logit (binomial), \$\$g(E\[y_i\]) = \beta_0 + \sum_j \beta_j \log
x\_{ij}, \quad \sum_j \beta_j = 0.\$\$ Because the coefficients sum to
zero, multiplying a sample by any constant changes nothing: the fit is
the same on counts, proportions or rarefied counts, and \\\sum_j \beta_j
\log x\_{ij} = \sum_j \beta_j \mathrm{clr}(x_i)\_j\\. The features with
positive coefficients form the numerator, and those with negative ones
the denominator, of a single weighted log ratio (the "signature"; Calle
et al. 2023).

`coda_lasso()` minimizes \$\$-\frac{1}{n}\ell(\beta_0, \beta) + \lambda
\sum_j \left\[\frac{1 - r}{2} v_j^2 \beta_j^2 + r v_j
\|\beta_j\|\right\]\$\$ (\\\ell\\ the log-likelihood, \\r\\ =
`l1_ratio`, \\v_j\\ the column's standard deviation with `standardize`,
else 1) subject to the constraint, by zeroSum's coordinate descent over
pairs of coefficients (raising one while lowering another keeps the sum
at zero). For gaussian `y` the ridge term is divided by the standard
deviation of `y`, as zeroSum and glmnet do.

Features whose log ratio is the same in every sample (within a training
set, for cross-validation) say the same about `y`. With `l1_ratio = 1`
nothing determines how they share a coefficient, so the first of them
has it all and the others are not selected.

`coda_lasso_pairwise()` fits the same model through the log ratios of
every pair of features, \\\log(x_j / x_k)\\, \\j \< k\\, as
coda4microbiome does: \\\beta_j = \sum_k \theta\_{jk} - \sum_k
\theta\_{kj}\\ sums to zero by construction, and the penalty falls on
the \\\theta\\. It never forms the \\n \times p(p-1)/2\\ table of log
ratios. With a pure lasso (`l1_ratio = 1`), no standardization and no
covariates, its fit at \\2\lambda\\ is `coda_lasso()`'s at \\\lambda\\,
since the cheapest \\\theta\\ giving a \\\beta\\ has \\\\\theta\\\_1 =
\\\beta\\\_1 / 2\\. With the defaults (standardized, `l1_ratio = 0.9`)
they differ.

### Choosing lambda

Each fold's samples are predicted from a fit to the others along the
whole path. `coda_lasso()` follows zeroSum: the error is the mean
squared error (gaussian) or the binomial deviance per sample, averaged
over folds, with standard error \\\mathrm{sd}/\sqrt{K}\\ over the \\K\\
folds; `'1se'` is the \\\lambda\\ (no smaller than the best) whose error
is closest to the best error plus its standard error.
`coda_lasso_pairwise()` follows `cv.glmnet()` as coda4microbiome calls
it: the mean squared error (gaussian) or the AUC (binomial; the binomial
deviance, with a warning, when there are fewer than 10 samples per fold,
as glmnet does), averaged over folds weighted by their size; `'1se'` is
the largest \\\lambda\\ whose error is within a standard error of the
best. The default path stops early, as glmnet's does, once the fit
explains 99.9% of the deviance or stops improving.

Folds are drawn at random with `seed` (for binomial `y`, within each
class, so that each fold has both). Penalized fits come with no
p-values: a feature's selection is not a test of it.

### Zeros and covariates

Zeros have no logarithm: replace them first (see
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)),
or a `pseudocount` is added (see "Pseudocount" below).

## Differences from zeroSum and coda4microbiome

- **zeroSum:** the largest penalty of the default path includes every
  pair of features (zeroSum's `lambdaMax` skips the first feature), and
  with `given` it is computed from the residuals of `y` on the
  covariates; the path is always fitted to its end (zeroSum's
  `cvStop = 0.1` stops it once the CV error rises); folds are drawn with
  mieco's random numbers (and stratified by class); `max_iters` caps
  zeroSum's fixed 100 outer steps. Coefficients agree with zeroSum's to
  its convergence tolerance; both reach the same cost to about 1e-10.

- **coda4microbiome:** zeros get mieco's shared pseudocount rule
  (coda4microbiome adds 1, or half the smallest value below 1, to every
  value); `coefficient` is \\\beta\\ as fitted, not rescaled to
  \\\sum\|\beta\| = 2\\; the apparent \\R^2\\ and AUC are computed
  whether or not features are selected (coda4microbiome reports 0 and
  0.5 when none are); the reported CV AUC is the AUC even when the
  deviance chose \\\lambda\\. glmnet's solution is matched to its
  tolerance, not its iterations.

## Same names in other packages

None known.

## Predictions

`predict(object, counts, data = NULL, given = NULL, margin = 1L, type = 'link')`
gives the fitted model's linear predictor (the signature score) or
probabilities for new samples (see
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md)),
a numeric vector with one value per new sample:

- `counts`: a feature table of the new samples, with (at least) the
  fit's selected features, matched by name (by position when the table
  has no feature names and as many features as the fit).

- `data`: metadata of the new samples, for a fit with a `given` formula
  or column names. Default: `NULL`.

- `given`: for a fit whose `given` was a data frame, the new samples'
  covariates, as a data frame with the same columns, or an object with
  such sample metadata, as `data` takes. Default: `NULL`.

- `margin`: `1` if the new samples are rows, `2` if columns. Default:
  `1`.

- `type`: `'link'`, the linear predictor (the log odds for a binomial
  fit), or `'response'` (the probability of the second class for a
  binomial fit; the same as `'link'` for gaussian). Default: `'link'`.

The rows of `data` (or `given`) are matched to the new samples by name,
in any order, as those of the fit were; without sample names on both
sides, they are in the order of `counts`.

The fit's `pseudocount` is added before taking logs (with none, zeros in
the selected features are an error). Only the selected features enter,
so the others needn't be in `counts`; because the coefficients sum to
zero, each sample's total doesn't matter.

## Machine learning

Log-ratio transforms (clr, rclr, alr, ilr, PhILR) serve interpretation
and compositional geometry; don't expect them to improve prediction.
With random forests predicting 65 metadata variables in four datasets,
Yerke et al. (2024) found that alr, clr and ilr (PhILR) "performed
generally slightly worse or only as well as compositionally naïve
transformations", and relative abundances did best, by a small margin.
Compare with `norm = 'percent'` (see
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md))
before choosing a log-ratio predictor table.

## Precision and recall

Of the samples a classifier calls cases, how many are? The ROC curve and
its AUC look good whenever negatives are many, even when most of the
positives a classifier finds are false; the **precision-recall curve**
(precision, \\TP/(TP+FP)\\, against recall, \\TP/P\\, at every
threshold) shows it (Davis & Goadrich 2006; Saito & Rehmsmeier 2015),
and SIAMCAT reports its area beside the AUROC (Wirbel et al. 2021). The
curve and its area (`auprc`) are scikit-learn's
`precision_recall_curve()` and `average_precision_score()`, on the same
predictions as the AUC (cross-validated, for the second class with two
classes): the **average precision** \\AP = \sum_n (R_n - R\_{n-1}) P_n\\
over the distinct scores, a step integral with no interpolation (the
trapezoid rule overestimates it). A random classifier's AP is the
prevalence of the positive class (the curve's `prevalence` attribute),
so compare an AUPRC with that, not with 0.5. With more than two classes,
`auprc_macro` is the mean of the classes' APs (each against the rest)
and `auprc_micro` the AP of all the one-vs-rest pairs pooled.

PRROC's `pr.curve()` (which SIAMCAT uses) integrates the curve with
interpolation between the points (Davis & Goadrich's, or Keilwagen et
al.'s for its `auc.integral`), so its areas differ from the AP: by about
0.02 either way on sets of 30 to 40 samples, and by much more with few
positives (one among seven: 0.33 against PRROC's 0.17 and 0.19). Without
positives (a fold with no samples of the second class) the AP is `NA`
and is left out of the folds' mean (scikit-learn gives 0, with a
warning).

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

- `moxi`, as
  [`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
  returns

From such an object mieco takes its count table (the samples are its
columns in rbiom and SummarizedExperiment objects; phyloseq's
`taxa_are_rows` and a moxi object's axes say;
[`read_moxi()`](https://cmmr.github.io/mieco/reference/read_moxi.md)
tells which matrix of a moxi object it is), its tree where a function
takes `tree` and it is not given, and its taxonomy where a function
reads one (`feature_groups` naming a rank, such as `"Phylum"`;
`taxonomy = TRUE`). Its sample metadata is `data` when `data` is not
given and another argument names a column of it, such as
`random_forest(biom, y = "Body Site")` or a formula's variables; the
call records no `data`, since the object carries it. Not for
[`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md),
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
and [`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md),
whose defaults read "every column of `data`": give `data` to them. A
result made from the object (a distance matrix, an ordination) doesn't
carry the metadata: to plot it by a column, give `data` too, which can
be the object itself (`data = biom`) or rbiom's `biom$metadata`, whose
samples are its column `.sample` rather than row names; either is
matched to the samples by name, so it serves a result of some of the
samples too.

A table that a function returns from such an object
([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`count_rollup()`](https://cmmr.github.io/mieco/reference/count_rollup.md),
the log-ratio transforms, zero replacements, QMP and batch corrections)
has the samples in rows, mieco's default orientation, however the object
stores them; a table given as such keeps its orientation (`margin`).

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/mieco/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `"auto"` (the default), and zeros are detected, the
function uses half the smallest value above zero, to two significant
digits (`signif(min(x[x > 0]) / 2, 2)`, 0.5 for counts), and says so in
one line, a message of class `mieco_auto` (see
[`mieco_conditions`](https://cmmr.github.io/mieco/reference/mieco_conditions.md)).
Without zeros nothing is added, and nothing is said.

To choose it yourself, give a value (e.g., `1`), or replace the zeros
first with
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/mieco/reference/aitchison.md)
for references.

## References

Aitchison, J., & Bacon-Shone, J. (1984). Log contrast models for
experiments with mixtures. *Biometrika*, 71, 323-330.
[doi:10.1093/biomet/71.2.323](https://doi.org/10.1093/biomet/71.2.323)

Lin, W., Shi, P., Feng, R., & Li, H. (2014). Variable selection in
regression with compositional covariates. *Biometrika*, 101, 785-797.
[doi:10.1093/biomet/asu031](https://doi.org/10.1093/biomet/asu031)

Altenbuchinger, M., Rehberg, T., Zacharias, H. U., et al. (2017).
Reference point insensitive molecular data analysis. *Bioinformatics*,
33, 219-226.
[doi:10.1093/bioinformatics/btw598](https://doi.org/10.1093/bioinformatics/btw598)

Calle, M. L., Pujolassos, M., & Susin, A. (2023). coda4microbiome:
compositional data analysis for microbiome cross-sectional and
longitudinal studies. *BMC Bioinformatics*, 24, 82.
[doi:10.1186/s12859-023-05205-3](https://doi.org/10.1186/s12859-023-05205-3)

Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable
selection in microbiome compositional data analysis. *NAR Genomics and
Bioinformatics*, 2, lqaa029.
[doi:10.1093/nargab/lqaa029](https://doi.org/10.1093/nargab/lqaa029)

Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software*, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Tibshirani, R., Bien, J., Friedman, J., et al. (2012). Strong rules for
discarding predictors in lasso-type problems. *Journal of the Royal
Statistical Society B*, 74, 245-266.
[doi:10.1111/j.1467-9868.2011.01004.x](https://doi.org/10.1111/j.1467-9868.2011.01004.x)

Davis, J., & Goadrich, M. (2006). The relationship between
precision-recall and ROC curves. *Proceedings of the 23rd International
Conference on Machine Learning*, 233-240.
[doi:10.1145/1143844.1143874](https://doi.org/10.1145/1143844.1143874)

Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more
informative than the ROC plot when evaluating binary classifiers on
imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
[doi:10.1371/journal.pone.0118432](https://doi.org/10.1371/journal.pone.0118432)

Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis
and cross-disease comparison enabled by the SIAMCAT machine learning
toolbox. *Genome Biology*, 22, 93.
[doi:10.1186/s13059-021-02306-1](https://doi.org/10.1186/s13059-021-02306-1)

Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under
precision-recall curves for weighted and unweighted data. *PLoS ONE*,
9(3), e92209.
[doi:10.1371/journal.pone.0092209](https://doi.org/10.1371/journal.pone.0092209)

## See also

[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
[coda_lasso_plots](https://cmmr.github.io/mieco/reference/coda_lasso_plots.md),
[`log_ratio()`](https://cmmr.github.io/mieco/reference/log_ratio.md),
[`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Which features predict a measurement? 30 samples, 8 features.
    set.seed(1)
    counts <- matrix(rpois(240, 50), 30, 8, dimnames = list(NULL, LETTERS[1:8]))
    y      <- log(counts[, 'A'] / counts[, 'B']) + rnorm(30, sd = 0.1)
    fit    <- coda_lasso(counts, y, n_folds = 5, cpus = 1)
#> family = gaussian: `y` is numeric.
#> lambda_min_ratio = 1e-04: 30 samples, at least 8 coefficients.
    fit
#> Compositional Lasso, gaussian y: a data.frame 8 × 3
#> lambda = 0.00134 (min), l1_ratio = 1: 5 of 8 features selected
#> Apparent R^2 0.809; cross-validated MSE 0.0111 +/- 0.00299
#> Numerator (coefficient > 0): A (1.09), E (0.0336), G (0.00712)
#> Denominator (coefficient < 0): B (-0.958), F (-0.172)
#> # Attributes: method, intercept, lambda, select, family, l1_ratio,
#> #   pseudocount, folds, path, cv_measure, coef_path, fitted, cv_link,
#> #   performance, y

    # The same with all pairwise log ratios.
    coda_lasso_pairwise(counts, y, n_folds = 5, cpus = 1)
#> family = gaussian: `y` is numeric.
#> lambda_min_ratio = 1e-04: 30 samples, at least 28 coefficients.
#> Compositional Lasso (pairwise log ratios), gaussian y: a data.frame 8 × 3
#> lambda = 0.0664 (1se), l1_ratio = 0.9: 2 of 8 features selected
#> Apparent R^2 0.768; cross-validated MSE 0.0134 +/- 0.00434
#> Numerator (coefficient > 0): A (0.684)
#> Denominator (coefficient < 0): B (-0.684)
#> # Attributes: method, intercept, lambda, select, family, l1_ratio,
#> #   pseudocount, folds, path, cv_measure, coef_path, fitted, cv_link,
#> #   performance, y, pairs

    # Signature scores of new samples.
    predict(fit, counts[1:3, ])
#> [1] -0.19803801  0.32547015  0.07701082
```
