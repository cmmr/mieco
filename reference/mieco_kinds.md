# How mieco's Functions Fit Together

Almost every function in mieco takes one of a few kinds of object and
returns one of a few kinds. Knowing a function's kinds tells you what
can come before it and after it, and which functions can stand in for
each other.

## Details

**The kinds**

|  |  |  |  |
|----|----|----|----|
| Kind | What it is | Class | Made by |
| Count table | Samples by features: a matrix or any of the **Input Types** | none | you; [`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md), [`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md), [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md), [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md) return one |
| Sample values | One number per sample (per metric) | none (numeric) | [`alpha_div()`](https://cmmr.github.io/mieco/reference/alpha_div.md) and the metrics' functions, such as [`shannon()`](https://cmmr.github.io/mieco/reference/shannon.md) |
| Distances | A value for each pair of samples, or of features | `mieco_dist` (a `dist`) | [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) and the metrics' functions; [`feature_assoc()`](https://cmmr.github.io/mieco/reference/feature_assoc.md); [`nmit()`](https://cmmr.github.io/mieco/reference/nmit.md) |
| Ordination | Coordinates of the samples on a few axes | `mieco_ord` (a matrix) | [`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md), [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md) and their methods |
| Test | One hypothesis, tested by permutation | `mieco_test` (a list) | [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) and its methods; [`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md), [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md), [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md) |
| Alpha test | A row per metric (and comparison) | `mieco_alpha_test` (a data frame) | [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md) and its tests |
| Feature table | A row per feature, with a `feature` column | `mieco_features` (a data frame) | [`da_test()`](https://cmmr.github.io/mieco/reference/da_test.md) and its methods (also `mieco_da`); [`simper()`](https://cmmr.github.io/mieco/reference/simper.md), [`core_features()`](https://cmmr.github.io/mieco/reference/core_features.md), [`decontam()`](https://cmmr.github.io/mieco/reference/decontam.md), [`niche_breadth()`](https://cmmr.github.io/mieco/reference/niche_breadth.md), [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md), [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md) |
| Types | A community type for each sample | `mieco_types` (a data frame) | [`dmm()`](https://cmmr.github.io/mieco/reference/dmm.md), [`enterotype()`](https://cmmr.github.io/mieco/reference/enterotype.md) |
| Network | Features joined by their associations | `mieco_network` | [`assoc_network()`](https://cmmr.github.io/mieco/reference/assoc_network.md) |
| Model | A fitted predictor, with a [`predict()`](https://rdrr.io/r/stats/predict.html) method | `mieco_model` | [`random_forest()`](https://cmmr.github.io/mieco/reference/random_forest.md), [`coda_lasso()`](https://cmmr.github.io/mieco/reference/coda_lasso.md), [`splsda()`](https://cmmr.github.io/mieco/reference/splsda.md), [`diablo()`](https://cmmr.github.io/mieco/reference/diablo.md) |

Each result also has its own class first, such as `mieco_permanova`, for
its [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods. Test
for the kind with `inherits(x, 'mieco_test')`.

**What follows what**

    count table --+-- alpha_div() ----> sample values --- alpha_test() --> alpha test
                  |
                  +-- beta_div() -----> distances --+---- dist_ord() ----> ordination
                  |                                 +---- dist_test() ---> test
                  |
                  +-- count_ord() ----> ordination
                  +-- da_test() ------> feature table
                  +-- feature_assoc() > distances ------- assoc_network() > network
                  +-- dmm(), enterotype() --------------> types
                  +-- random_forest(), coda_lasso() ----> model

A count table can first pass through
[`rarefy()`](https://cmmr.github.io/mieco/reference/rarefy.md),
[`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
[`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md)
or
[`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md),
each of which returns another count table. Functions that describe the
samples take the sample metadata as `groups` and `data` (see
[`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)).

**The same table from any method**

Within a kind, methods report different columns. Three functions return
the columns they share, under the same names, so that results can be
compared or stacked:

- [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) on a
  test: `test`, `stat_name`, `statistic`, `p_value`, `z`, `n_perm`.

- [`alpha_table()`](https://cmmr.github.io/mieco/reference/alpha_table.md)
  on an alpha test: `metric`, `comparison`, `effect`, `statistic`,
  `p_value`, `p_adjusted`.

- [`da_table()`](https://cmmr.github.io/mieco/reference/da_table.md) on
  a differential abundance result: `feature`, `covariate`, `effect`,
  `p_value`, `p_adjusted`, `reject`.

**Names**

- A published method keeps its name:
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`linda()`](https://cmmr.github.io/mieco/reference/linda.md),
  [`sparcc()`](https://cmmr.github.io/mieco/reference/sparcc.md),
  [`combat()`](https://cmmr.github.io/mieco/reference/combat.md).

- A general procedure applied to one kind is named for the kind:
  [`alpha_kruskal()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md),
  [`da_ttest()`](https://cmmr.github.io/mieco/reference/da_wilcoxon.md),
  [`replace_zeros_czm()`](https://cmmr.github.io/mieco/reference/replace_zeros_cmult.md).

- A wrapper is named for what goes in and what comes out
  ([`dist_ord()`](https://cmmr.github.io/mieco/reference/dist_ord.md),
  [`count_ord()`](https://cmmr.github.io/mieco/reference/count_ord.md),
  [`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
  [`alpha_test()`](https://cmmr.github.io/mieco/reference/alpha_test.md)),
  or for what it does to a count table
  ([`normalize()`](https://cmmr.github.io/mieco/reference/normalize.md),
  [`replace_zeros()`](https://cmmr.github.io/mieco/reference/replace_zeros.md),
  [`batch_correct()`](https://cmmr.github.io/mieco/reference/batch_correct.md)).

- A statistic and its test are a pair:
  [`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) and
  [`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md).

- A named variant of a method is a function of its own,
  `<method>_<variant>`
  ([`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md),
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
  [`secom_dcor()`](https://cmmr.github.io/mieco/reference/secom_pearson.md)),
  so that every entry of a wrapper's list is a function. An argument
  chooses among options the method's references also treat as an option
  (`mantel(method = )`, `permdisp(type = )`).

- A metric is named without a suffix
  ([`bray()`](https://cmmr.github.io/mieco/reference/bray.md),
  [`euclidean()`](https://cmmr.github.io/mieco/reference/euclidean.md)).
  The `_distance` suffix is only for a bare name that is taken or would
  mislead:
  [`philr_distance()`](https://cmmr.github.io/mieco/reference/philr_distance.md)
  ([`philr()`](https://cmmr.github.io/mieco/reference/philr.md) is the
  transform),
  [`mahalanobis_distance()`](https://cmmr.github.io/mieco/reference/mahalanobis_distance.md)
  ([`stats::mahalanobis()`](https://rdrr.io/r/stats/mahalanobis.html) is
  in R), and
  [`chisq_distance()`](https://cmmr.github.io/mieco/reference/chisq_distance.md)
  (which is not the square root of
  [`squared_chisq()`](https://cmmr.github.io/mieco/reference/squared_chisq.md)).

- Functions that only draw end in `_plot`:
  [`tree_plot()`](https://cmmr.github.io/mieco/reference/tree_plot.md),
  [`ternary_plot()`](https://cmmr.github.io/mieco/reference/ternary_plot.md),
  [`composition_plot()`](https://cmmr.github.io/mieco/reference/composition_plot.md),
  [`abundance_plot()`](https://cmmr.github.io/mieco/reference/abundance_plot.md),
  [`frequency_plot()`](https://cmmr.github.io/mieco/reference/frequency_plot.md).

- No name is one that R itself exports (base, stats, graphics, utils and
  the other packages that come with R). Names shared with other
  packages, such as vegan's
  [`rda()`](https://cmmr.github.io/mieco/reference/rda.md) and
  [`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md), are
  kept: they are the methods' names.

## See also

[`list_wrappers()`](https://cmmr.github.io/mieco/reference/wrappers.md)
and
[`list_methods()`](https://cmmr.github.io/mieco/reference/wrappers.md)
for the wrappers and their methods.
