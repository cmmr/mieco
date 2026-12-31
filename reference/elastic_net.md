# Elastic net: lasso and ridge regression on normalized features

Predicts an outcome (a measurement, or one of two classes) from a
feature table, and picks out the features that matter, by penalized
linear or logistic regression on the normalized features: the lasso by
default, the elastic net (Zou & Hastie 2005) or ridge regression with
`l1_ratio`, with the penalty chosen by cross-validation. On log relative
abundances (the default) it is the default classifier of SIAMCAT (Wirbel
et al. 2021), and the L1-regularized logistic regression that Topçuoğlu
et al. (2020) found as accurate as random forests and far easier to
interpret; on CLR values (`norm = 'clr'`) it is the clr-lasso of Susin
et al. (2020).

## Usage

``` r
elastic_net(
  counts,
  y,
  data = NULL,
  given = NULL,
  family = "auto",
  margin = 1L,
  norm = "log",
  pseudocount = "auto",
  l1_ratio = 1,
  lambda = NULL,
  n_lambdas = 100L,
  lambda_min_ratio = "auto",
  standardize = TRUE,
  n_folds = "auto",
  folds = NULL,
  select = c("min", "1se"),
  tol = 1e-08,
  max_iters = 100000L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of feature values (samples \\\times\\ features), or
  any of the table types listed under "Input Types". Typically counts or
  proportions; with `norm = 'none'`, any numeric table (already
  transformed, or not counts).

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
  column of it. The covariates are fitted alongside the features,
  unpenalized (glmnet's `penalty.factor = 0`). Samples with `NA` in
  `given` are left out, with a warning; covariates that are linear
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

- norm:

  How to normalize each sample before the fit: `'log'` (log relative
  abundance: \\\log\\ of each sample's proportions after adding
  `pseudocount`), `'clr'` (the clr-lasso), `'none'` (the values as
  given), or one of
  [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md)'s
  other choices except `'chisq'` and the size-factor normalizations
  (`'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`), which depend
  on the whole table. Default: `'log'`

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
  glmnet calls it `alpha`. Default: `1`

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
  its column (in each training set), as if the columns were scaled to
  unit variance; the reported coefficients stay on the scale of the
  normalized table (glmnet's `standardize`). Without it, features with
  more variance are favoured. Default: `TRUE`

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
  standard error of it (see Details). Default: `'min'`

- tol:

  The convergence tolerance, as glmnet's `thresh`: sweeps over the
  coefficients stop when none of them moves the fit by more than `tol`
  times the null deviance (\\\max_j a_j (\Delta\beta_j)^2\\, with
  \\a_j\\ the column's weighted sum of squares). Default: `1e-8`

- max_iters:

  The most sweeps over the coefficients for each training set (each
  cross-validation fold, and all the samples), along the whole path, as
  glmnet's `maxit`. When it is reached, the path stops there, with a
  warning. Default: `1e5`

- seed:

  An integer seed for the folds. Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame, a mieco result of kinds `elastic_net`, `model` and
`features` (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)
and
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
one row per feature in table order: `feature`, `coefficient`
(\\\beta_j\\ at the chosen \\\lambda\\, on the scale of the normalized
table) and `selected` (`coefficient != 0`). Its attributes are
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)'s:

- `method`:

  `'elastic_net'`.

- `intercept`, `lambda`, `select`, `family`, `l1_ratio`, `norm`,
  `pseudocount`, `standardize`:

  The fit's intercept, the chosen \\\lambda\\ and the rule that chose
  it, and the settings that qualify the coefficients.

- `covariates`:

  With `given`: the covariates' coefficients.

- `folds`:

  Each sample's fold.

- `path`:

  A data frame: `lambda`, `cv_error`, `cv_se` and `n_selected`, one row
  per \\\lambda\\; `cv_measure` names the error (`'mse'` or
  `'deviance'`).

- `coef_path`:

  The features' coefficients along the path (features \\\times\\
  \\\lambda\\).

- `fitted`:

  A data frame: `sample`, `link` (the linear predictor) and, for
  binomial `y`, `probability`; `cv_link` holds each sample's
  cross-validated linear predictor.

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

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
selected features' coefficients and the linear predictor by outcome
([`plot_signature()`](https://cmmr.github.io/mieco/reference/mieco_plots.md));
[`plot_path()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(with more than one \\\lambda\\),
[`plot_cv()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(when cross-validated) and
[`plot_pr()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(binomial, cross-validated) are also available: see
[coda_lasso_plots](https://cmmr.github.io/mieco/reference/coda_lasso_plots.md).

## Details

### The model

For samples \\i\\ and the normalized features \\x\_{ij}\\, with \\g\\
the identity (gaussian) or the logit (binomial), \$\$g(E\[y_i\]) =
\beta_0 + \sum_j \beta_j x\_{ij},\$\$ fitted by minimizing
\$\$-\frac{1}{n}\ell(\beta_0, \beta) + \lambda \sum_j \left\[\frac{1 -
r}{2} v_j^2 \beta_j^2 + r v_j \|\beta_j\|\right\]\$\$ (\\\ell\\ the
log-likelihood, \\r\\ = `l1_ratio`, \\v_j\\ the column's standard
deviation with `standardize`, else 1), glmnet's objective (Friedman et
al. 2010). For gaussian `y` the ridge term is divided by the standard
deviation of `y`, as glmnet and zeroSum do. The solver is
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)'s
coordinate descent (zeroSum's; Altenbuchinger et al. 2017) without its
zero-sum constraint, with the same strong rules, warm starts and
threads.

Unlike
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)'s,
this model depends on each sample's total, which is why the features are
normalized first. With `norm = 'log'` or `'clr'`, the coefficients of a
sample's features need not sum to zero, so the fit is not a log contrast
(Susin et al. 2020 compare the two); the two norms differ by one number
per sample, so they give different fits unless the coefficients happen
to sum to zero.

### Choosing lambda

As in
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md)
(zeroSum's rules): each fold's samples are predicted from a fit to the
others along the whole path; the error is the mean squared error
(gaussian) or the binomial deviance per sample, averaged over folds,
with standard error \\\mathrm{sd}/\sqrt{K}\\ over the \\K\\ folds;
`'1se'` is the \\\lambda\\ (no smaller than the best) whose error is
closest to the best error plus its standard error. Folds are drawn at
random with `seed` (for binomial `y`, within each class, so that each
fold has both). The default path runs from the smallest \\\lambda\\ that
makes every coefficient zero, as glmnet's does. Penalized fits come with
no p-values: a feature's selection is not a test of it.

### SIAMCAT

SIAMCAT's default pipeline,
`normalize.features(norm.method = 'log.std')` then
`train.model(method = 'lasso')`, fits glmnet's lasso (`cv.glmnet()`,
with its default `standardize = TRUE`) on \\\log\_{10}(p + 10^{-6})\\ of
the relative abundances \\p\\, each feature centred and divided by its
standard deviation plus the 10% quantile of all the standard deviations.
Standardization undoes that scaling and the log base, so
`elastic_net(proportions, y, norm = 'log', pseudocount = 1e-6)` fits the
same model (with `proportions` summing to 1 in each sample). SIAMCAT
then chooses \\\lambda\\ by its own rule (accuracy, with at least 5
features), and its folds come from R's random numbers, so its chosen
model differs.

## Differences from glmnet

- With `l1_ratio = 1`, of columns that are the same after standardizing,
  only the first is fitted: nothing determines how a lasso shares a
  coefficient among them.

- \\\lambda\\ is chosen by zeroSum's rules (see "Choosing lambda"), not
  `cv.glmnet()`'s (folds weighted by size, standard error from their
  weighted variance, and the largest \\\lambda\\ within a standard error
  for `'1se'`).

- The default path is fitted to its end; glmnet stops it early once the
  fit explains 99.9% of the deviance or stops improving.

- With `given`, glmnet rescales its penalty factors to sum to the number
  of columns, so its \\\lambda\\ for the same fit is \\p / (p + q)\\
  times mieco's (\\p\\ features, \\q\\ covariate columns).

- For ridge regression (`l1_ratio = 0`), the largest \\\lambda\\ of the
  default path is computed as for `l1_ratio = 0.01` (zeroSum's rule;
  glmnet's uses 0.001).

- Convergence is zeroSum's (the change in the cost between sweeps,
  `tol`), not glmnet's `thresh`; coefficients agree with glmnet's to its
  tolerance. glmnet also keeps binomial fitted probabilities within
  \\10^{-5}\\ of 0 and 1, which matters only for (nearly) separable
  classes.

- Folds are drawn with mieco's random numbers (stratified by class).

## Same names in other packages

None known (glmnet's is `glmnet()`; elasticnet's is `enet()`).

## Predictions

`predict(object, counts, data = NULL, given = NULL, margin = 1L, type = 'link')`
gives the fitted model's linear predictor or probabilities for new
samples (see
[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md)),
a numeric vector with one value per new sample:

- `counts`: a feature table of the new samples, with the fit's features,
  matched by name (by position when the table has no feature names and
  as many features as the fit). Features the fit doesn't know are
  dropped, and the table is then normalized as the fit's was (same
  `norm` and `pseudocount`), over the fit's features; any of them
  missing from `counts` are taken as 0, with a warning.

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

Zou, H., & Hastie, T. (2005). Regularization and variable selection via
the elastic net. *Journal of the Royal Statistical Society B*, 67,
301-320.
[doi:10.1111/j.1467-9868.2005.00503.x](https://doi.org/10.1111/j.1467-9868.2005.00503.x)

Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software*, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Tibshirani, R., Bien, J., Friedman, J., et al. (2012). Strong rules for
discarding predictors in lasso-type problems. *Journal of the Royal
Statistical Society B*, 74, 245-266.
[doi:10.1111/j.1467-9868.2011.01004.x](https://doi.org/10.1111/j.1467-9868.2011.01004.x)

Altenbuchinger, M., Rehberg, T., Zacharias, H. U., et al. (2017).
Reference point insensitive molecular data analysis. *Bioinformatics*,
33, 219-226.
[doi:10.1093/bioinformatics/btw598](https://doi.org/10.1093/bioinformatics/btw598)

Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis
and cross-disease comparison enabled by the SIAMCAT machine learning
toolbox. *Genome Biology*, 22, 93.
[doi:10.1186/s13059-021-02306-1](https://doi.org/10.1186/s13059-021-02306-1)

Topçuoğlu, B. D., Lesniak, N. A., Ruffin, M. T., Wiens, J., & Schloss,
P. D. (2020). A framework for effective application of machine learning
to microbiome-based classification problems. *mBio*, 11(3), e00434-20.
[doi:10.1128/mBio.00434-20](https://doi.org/10.1128/mBio.00434-20)

Susin, A., Wang, Y., Lê Cao, K.-A., & Calle, M. L. (2020). Variable
selection in microbiome compositional data analysis. *NAR Genomics and
Bioinformatics*, 2, lqaa029.
[doi:10.1093/nargab/lqaa029](https://doi.org/10.1093/nargab/lqaa029)

Davis, J., & Goadrich, M. (2006). The relationship between
precision-recall and ROC curves. *Proceedings of the 23rd International
Conference on Machine Learning*, 233-240.
[doi:10.1145/1143844.1143874](https://doi.org/10.1145/1143844.1143874)

Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more
informative than the ROC plot when evaluating binary classifiers on
imbalanced datasets. *PLoS ONE*, 10(3), e0118432.
[doi:10.1371/journal.pone.0118432](https://doi.org/10.1371/journal.pone.0118432)

Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under
precision-recall curves for weighted and unweighted data. *PLoS ONE*,
9(3), e92209.
[doi:10.1371/journal.pone.0092209](https://doi.org/10.1371/journal.pone.0092209)

## See also

[`predict.mieco()`](https://cmmr.github.io/mieco/reference/predict.mieco.md),
[coda_lasso_plots](https://cmmr.github.io/mieco/reference/coda_lasso_plots.md),
[`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md),
[`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md)

## Examples

``` r
    # Which features tell two groups apart? 40 samples, 10 features.
    set.seed(1)
    counts <- matrix(rpois(400, 50), 40, 10, dimnames = list(NULL, LETTERS[1:10]))
    group  <- rep(c('control', 'case'), each = 20)
    counts[group == 'case', 'A'] <- rpois(20, 65)
    fit    <- elastic_net(counts, group, n_folds = 5, cpus = 1)
#> family = binomial: `y` has two classes.
#> lambda_min_ratio = 1e-04: 40 samples, at least 10 coefficients.
#> Warning: `max_iters` was reached at lambda 87 of 100; the path stops there.
    fit
#> Elastic Net, binomial y: a data.frame 10 × 3
#> lambda = 0.0621 (min), l1_ratio = 1: 2 of 10 features selected
#> Apparent AUC 0.895; cross-validated AUC 0.925 +/- 0.036, AUPRC 0.944 +/- 0.028
#> Positive: I (0.41)
#> Negative: A (-9.12)
#> # Attributes: method, intercept, lambda, select, family, l1_ratio, norm,
#> #   pseudocount, standardize, folds, path, cv_measure, coef_path, fitted,
#> #   cv_link, pr, performance, y

    # The clr-lasso, and an elastic net.
    elastic_net(counts, group, norm = 'clr', l1_ratio = 0.5, n_folds = 5, cpus = 1)
#> family = binomial: `y` has two classes.
#> lambda_min_ratio = 1e-04: 40 samples, at least 10 coefficients.
#> Elastic Net, binomial y: a data.frame 10 × 3
#> lambda = 0.0934 (min), l1_ratio = 0.5: 2 of 10 features selected
#> Apparent AUC 0.905; cross-validated AUC 0.912 +/- 0.032, AUPRC 0.934 +/- 0.024
#> Positive: I (1.19)
#> Negative: A (-6.56)
#> # Attributes: method, intercept, lambda, select, family, l1_ratio, norm,
#> #   pseudocount, standardize, folds, path, cv_measure, coef_path, fitted,
#> #   cv_link, pr, performance, y

    # Probabilities of 'control' (the second class) for new samples.
    predict(fit, counts[1:3, ], type = 'response')
#> [1] 0.8733909 0.3085493 0.4897803
```
