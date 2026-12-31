# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Hypothesis Tests."""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Alpha, Columns, Counts, Distances, Matrix, Metadata, Samples, Table, Values

__all__ = [
    "alpha_clme",
    "alpha_cor",
    "alpha_kruskal",
    "alpha_lm",
    "alpha_power",
    "alpha_table",
    "alpha_test",
    "alpha_ttest",
    "alpha_wilcoxon",
    "anosim",
    "backward_select",
    "composition_power",
    "dist_test",
    "distance_decay",
    "list_alpha_tests",
    "list_dist_tests",
    "mantel",
    "mantel_correlogram",
    "mantel_partial",
    "mantel_regression",
    "match_alpha_test",
    "match_dist_test",
    "mirkat",
    "mrpp",
    "pairwise_letters",
    "permanova",
    "permanova_power",
    "permdisp",
]


@native
def alpha_clme(
    x: Alpha,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    patterns: Union[Literal["increasing", "decreasing", "umbrella", "valley", "tree", "tree_decreasing"], Matrix, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[Literal["increasing", "decreasing", "umbrella", "valley", "tree", "tree_decreasing"]]] = ("increasing", "decreasing"),
    nodes: Union[Columns, int, None] = None,
    statistic: Literal["williams", "lrt"] = "williams",
    var_equal: bool = True,
    n_bootstraps: int = 1000,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    conf_level: float = 0.95,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Order-Restricted Trend Tests of Alpha Diversity (CLME).

    Tests whether the means of ordered groups (doses, stages, exposure groups) follow a pattern: rise,
    fall, peak at one level, or all lie at or above a control. The means are estimated under the
    pattern's inequality constraints, with covariates and an optional random intercept, and the p-value
    comes from a residual bootstrap: the constrained linear mixed effects model (CLME) of Farnan,
    Ivanova & Peddada (2014), the method of the R package CLME (Jelsema & Peddada 2016), for each metric
    (column) of `x` (see "Differences from CLME").

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    formula : str, default None
        The model: a one-sided formula over the columns of `data`, such as `~ dose + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        One ordered variable, as the whole model `~ groups`: the name of a column of `data`, or a vector
        with one value per sample. `None`: No groups.
    term : str, default None
        With `formula`: the name of its ordered variable, as `groups` describes it, such as `"dose"` in
        `~ dose + age`. `None` (the default): the formula's first term, when it is a variable.
    patterns : {"increasing", "decreasing", "umbrella", "valley", "tree", "tree_decreasing"} or Result or array or one value, or a list or dict of them, or several, default ("increasing", "decreasing")
        The patterns of the levels' means to test, as names, each against the null hypothesis that all
        the means are equal: `"increasing"` and `"decreasing"` (monotone), `"umbrella"` (rises to a peak
        at a node, then falls), `"valley"` (falls to a node, then rises), `"tree"` (every level at least
        the node, such as treatments against a control) and `"tree_decreasing"` (every level at most the
        node).
    nodes : str or list of str or int, default None
        The nodes of `"umbrella"`, `"valley"`, `"tree"` and `"tree_decreasing"`: levels of the term, by
        name or number (the umbrella's peak, the valley's lowest level, the tree's root). `None` (the
        default): every level between the first and the last for umbrellas and valleys (an unknown
        peak), the first level for trees.
    statistic : {"williams", "lrt"}, default "williams"
        The global statistic: `"williams"` (the default), Williams' type, the largest constrained
        difference over its standard error, or `"lrt"`, CLME's own default, its likelihood-ratio-type
        statistic, which is there to reproduce CLME analyses: it does not hold its false positive rate
        (see "Which statistic").
    var_equal : bool, default True
        `False` gives each level of the term a residual variance of its own (CLME's `gfix` set to the
        term), as Welch's t-test does for two groups; each level then needs at least two samples.
    n_bootstraps : int, default 1000
        How many bootstrap samples (resamples with replacement of the residuals, and of the random
        effects) give the p-values: a whole number from 1 to 1e5. At least 1 and at most 100000.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the individual tests' p-values, over each metric's constraints: any method of
        `stats::p.adjust()` (`"holm"`, the default; `"BH"`; `"none"`; ...).
    conf_level : float, default 0.95
        The confidence level of the levels' intervals in the `means` attribute. Above 0 and below 1.
    seed : int, default 0
        The random seed of the bootstrap: the same seed gives the same p-values, for any `cpus`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_clme`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"means"`,
        `"constraints"`, `"coef"`, `"levels"`.

        A data frame with a row per metric (in the order of `x`'s columns): `metric`, `pattern` (the
        pattern tested: the one with the largest statistic, such as `"decreasing"` or `"umbrella
        (G3)"`), `w` or `lrt` (the global statistic, by `statistic`) and `p_value` (the share of
        bootstrap samples whose statistic is at least as large; 0 means below 1 / `n_bootstraps`, see
        "P-values of 0"). It is a mieco result of kinds `["alpha_clme", "alpha_test"]` (see
        mieco_kinds), whose plot is `plot_box()` (alpha_clme_plots). A metric that can't be fitted (a
        level without values, a single value) has `NaN` results, with a warning.

        `to_frame(part)` gives the global tests (`"tests"`, the default), or the `"means"`,
        `"constraints"` or `"coef"` table below. The tests' and constraints' tables have a last column
        more, `p_value_bound` (see "P-values of 0"), and the constraints' also `p_adjusted_bound`.

        Attributes: `method` (`"alpha_clme"`), `n_samples`, `formula` (the model, random intercept
        included), `term`, `statistic`, `patterns` (a named list of the constraint matrices of every
        pattern tried, a column per level), `n_bootstraps`, `p_value_bound` (1 / `n_bootstraps`),
        `seed`, `p_adjust`, `conf_level`, `var_equal` (when `False`), and:

        - `means`: a row per metric and level: `metric`, `group` (the level), `estimate` (the
          constrained mean, tildeθ), `unconstrained` (the unconstrained estimate, hatθ), `null` (the
          estimate under the null hypothesis: one mean for every level), `se` (the unconstrained
          estimate's standard error), and `ci_lower`, `ci_upper` (`estimate` plus or minus the normal
          quantile times `se`, as CLME's `confint()`). With covariates, the means are the levels'
          intercepts at covariates of zero (reference levels for factors), as in CLME.
        - `constraints`: the tested pattern's constraints, a row per metric and constraint: `metric`,
          `contrast` (`"G2 - G1"`: the level constrained to be larger, minus the smaller), `estimate`
          (the constrained difference, 0 where the levels were pooled), `w` (Williams-type statistic),
          `p_value` (bootstrap, unadjusted, as CLME's) and `p_adjusted` (by `p_adjust`, over the
          metric's constraints).
        - `coef` (with covariates): `metric`, `covariate` (the model matrix's column), `estimate` (in
          the constrained fit) and `se`.
        - Per metric, named by metric: `n` (samples), `resid_var` (the residual variance; with
          `var_equal=False` a matrix, metrics by levels), `random_var` (with a random intercept: its
          variance) and `n_iters` (the iterations of the tested pattern's fit). `random` names the
          random intercept's variable.
        - `values`: the values tested, the term's values, and (`offset`, with covariates) what to add to
          each metric's means to have them at the covariates' averages, for plot().

    References
    ----------
    Jelsema, C. M., & Peddada, S. D. (2016). CLME: an R package for linear mixed effects models under
    inequality constraints. *Journal of Statistical Software*, 75(1), 1-32.
    https://doi.org/10.18637/jss.v075.i01

    Farnan, L., Ivanova, A., & Peddada, S. D. (2014). Linear mixed effects models under inequality
    constraints with applications. *PLOS ONE*, 9(1), e84778.
    https://doi.org/10.1371/journal.pone.0084778

    Hoferkamp, C., & Peddada, S. D. (2002). Parameter estimation in linear models with heteroscedastic
    variances subject to order restrictions. *Journal of Multivariate Analysis*, 82(1), 65-87.
    https://doi.org/10.1006/jmva.2001.2010

    Rao, C. R. (1972). Estimation of variance and covariance components in linear models. *Journal of
    the American Statistical Association*, 67(337), 112-115.
    https://doi.org/10.1080/01621459.1972.10481212

    Robertson, T., Wright, F. T., & Dykstra, R. L. (1988). *Order Restricted Statistical Inference*.
    Wiley.

    Williams, D. A. (1971). A test for differences between treatment means when several dose levels are
    compared with a zero dose control. *Biometrics*, 27(1), 103-117. https://doi.org/10.2307/2528930

    Williams, D. A. (1977). Some inference procedures for monotonically ordered normal means.
    *Biometrika*, 64(1), 9-14. https://doi.org/10.1093/biomet/64.1.9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_clme(adiv, formula="~ day + ph", data=study, term="day", n_bootstraps=100)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_clme.html
    """


@native
def alpha_cor(
    x: Alpha,
    groups: Samples,
    data: Union[Metadata, None] = None,
    method: Literal["spearman", "pearson"] = "spearman",
    conf_level: float = 0.95,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Correlation Test.

    Classical tests of whether alpha diversity differs between groups of samples, or changes with a
    numeric variable: Wilcoxon's rank-sum test (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`),
    the Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`), linear models, ANOVA and
    mixed models with a random intercept or random slopes (`alpha_lm()`), and Spearman's or Pearson's
    correlation test (`alpha_cor()`). Each tests every metric (column) of `x` separately, and gives the
    results of base R's `stats::wilcox.test()`, `stats::t.test()`, `stats::kruskal.test()`,
    `stats::lm()` (with `stats::anova()`, `stats::drop1()` and `stats::confint()`) or
    `stats::cor.test()`, and for mixed models those of lmerTest and emmeans, computed in parallel C.
    `alpha_test()` runs any of them by name.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare (`alpha_cor()`: the numeric variable to correlate with): the name of a
        column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    method : {"spearman", "pearson"}, default "spearman"
        `"spearman"` (the default; rank correlation) or `"pearson"`.
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the p-values of the pairs (`pairwise=True`), and of the levels (`split`); only
        with one of them: any method of `stats::p.adjust()` (`"holm"`, the default; `"BH"`;
        `"bonferroni"`; `"none"`; ...).
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_cor`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame, with a row per metric (and pair, term or coefficient), in the order of `x`'s
        columns, then of the pairs (in the groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"`
        with `"c"`, ...) or of the terms. It is a mieco result of kinds `["alpha_wilcoxon",
        "alpha_test"]` (and `alpha_ttest`, `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see mieco_kinds),
        whose plots are those of alpha_test_plots. Every result starts with `metric` (the column name of
        `x`, or for a vector, its variable name) and has a `p_value` column; pairwise results also
        `p_adjusted`. Missing results (a group without values, a constant metric) are `NaN`.

        - `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's number of values), `w`
          (Wilcoxon's W: `group1`'s rank sum minus its smallest possible value), `auc` (W / (n_1 n_2),
          the probability that a `group1` value is above a `group2` value, ties counting half),
          `median_diff` (`group1`'s median minus `group2`'s), `location_shift` (the Hodges-Lehmann
          estimate: the median of the n_1 n_2 differences between the groups' values), `ci_lower`,
          `ci_upper` (its confidence interval), `p_value`.
        - `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `diff` (`mean1 - mean2`),
          `ci_lower`, `ci_upper`, `t`, `dof`, `cohen_d` (`diff` divided by the pooled standard
          deviation, with n_1 + n_2 - 2 degrees of freedom), `p_value`.
        - `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the subjects with a value
          in both groups), `v` (Wilcoxon's V: the sum of the ranks of the absolute differences that are
          positive; see "Paired and stratified tests" for zeros), `median_diff` (the median of the
          differences, `group1` minus `group2`), `pseudo_median` (the Hodges-Lehmann estimate: the
          median of the n (n + 1) / 2 Walsh averages of the differences), `ci_lower`, `ci_upper` (its
          interval), `p_value`.
        - `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`, `mean1`, `mean2` (the paired
          samples' means), `diff` (the mean difference), `ci_lower`, `ci_upper`, `t`, `dof` (n - 1),
          `cohen_d` (`diff` divided by the differences' standard deviation, d_z), `p_value`.
        - `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w` (`"coin"`: the
          unstratified W; else the strata's Mann-Whitney U, weighted and summed), `z`, `auc` (the
          strata's U summed, over their n_1 n_2 summed: the probability that a `group1` value is above a
          `group2` value of the same stratum), `median_diff`, `p_value`.
        - `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h` (Kruskal-Wallis' H, corrected
          for ties), `dof`, `epsilon_squared` (H (n + 1) / (n² - 1), Tomczak & Tomczak 2014's effect
          size), `p_value`. With `pairwise=True`, the `pairwise` attribute has `metric`, `group1`,
          `group2`, `n1`, `n2`, then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
          `posthoc="kruskal"` `h`; then `p_value` and `p_adjusted`.
        - `alpha_lm()`: by `"terms"`, `"margin"` or `"joint"`, `term`, `df`, `sum_sq`, `mean_sq`, `f`,
          `den_df` and `p_value` (`"terms"` adds a `"Residuals"` row per metric, as `anova()`; `"joint"`
          has one row per metric, whose `term` lists the terms tested, such as `"group +
          group:splines::ns(day, 3)"`); by `"overall"`, `df`, `den_df`, `f`, `p_value`; by `"onedf"`,
          `covariate` (the design column, `"(Intercept)"` first), `estimate`, `se`, `t`, `dof`,
          `ci_lower`, `ci_upper`, `p_value`; by `"random"`, as lmerTest's `ranova()`, a `"<none>"` row
          per metric (the model as fitted) and a row per random term removed or reduced (`"(1 |
          subject)"`, `"day in (day | subject)"`), with `term`, `n_params` (the model's number of
          parameters), `log_lik` (its log-likelihood, by the fit's criterion), `aic`, `lrt` (twice the
          difference of log-likelihoods from the full model's), `df` (the difference of their numbers of
          parameters) and `p_value` (`lrt` against χ² with `df` degrees of freedom). With
          `statistic="lrt"`, `"terms"`, `"margin"`, `"joint"` and `"overall"` have `"random"`'s columns:
          a `"<none>"` row per metric (the model as fitted, by maximum likelihood; not for `"overall"`,
          which has no `term`) and a row per test, whose `n_params`, `log_lik` and `aic` are of the
          model the test compares against (without the term; for `"terms"`, with only the terms before
          it; for `"overall"`, the intercept alone, with the random term), then `lrt`, `df`, `p_value`.
          With `statistic="wald"`, `term`, `df`, `chisq` (the Wald chi-square) and `p_value`
          (`"overall"`: no `term`); by `"onedf"`, and in `pairwise` and `means`, `z` replaces `t`, and
          there is no `dof`. With `pairwise=True`, the `pairwise` attribute has `metric`, a column per
          variable that `at` sets (such as `day`), `group1`, `group2`, `estimate` (the difference
          between the two groups' model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
          `ci_upper`, `cohen_d` (`estimate` divided by the residual standard deviation, as
          `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With
          `pairwise`, `at` or `trend`, the `means` attribute has `metric`, the `at` columns, `group`
          (each level of `groups`, when categorical), `estimate` (the model's mean, or slope), `se`,
          `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test against `mu`.
        - `alpha_cor()`: `n`, `estimate` (Spearman's ρ or Pearson's r), `statistic` (Spearman's S, or
          Pearson's t), `dof` (n - 2), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN` for
          Spearman's), `p_value`.

        Attributes: `method` (the function's name); `values` (a list of `x`, the samples' values as
        tested, a matrix with a column per metric, and `groups`, their groups or variable, for plot());
        and as they apply, `contrast` (the two groups compared, when not pairwise), `conf_level`,
        `var_equal`, `paired` (`True` with `subjects`), `strata_method` (with `strata`), `p_adjust` and
        `posthoc` (with `pairwise=True`), `pairwise` (the pairs' table, `alpha_kruskal()` and
        `alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of interest: the `term`
        argument, or the variable of `groups`; `None` with `formula` and no `term`), `by`, `statistic`
        (when not `"f"`, nor `by="random"`), `mu` and `alternative` (when not `0` and `"two.sided"`),
        `trend`, `means`, and per metric (named by metric) `r_squared` and `adj_r_squared` (linear
        models) or `random` (the subjects' variable), `random_sd` and `resid_sd` (the random intercept's
        and the residuals' standard deviations; mixed models). With random slopes, `random_sd` is
        replaced by `random_effects`, a data frame with a row per metric and standard deviation or
        correlation, as `as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a standard
        deviation), `sd_cor` (the standard deviation of `var1`'s random effects, or the correlation of
        `var1`'s and `var2`'s, `NaN` if either's is 0) and `singular` (`True` for a fit on the boundary;
        see "Random slopes"). Every `alpha_lm()` result also has, per metric, `log_lik` (`logLik()` of
        its `lm()` or `lmer()` fit: of a REML fit, the REML log-likelihood), `n_params` (its number of
        parameters, `attr(logLik(), "df")`), `aic` and `bic` (`AIC()`, `BIC()`); and mixed models `reml`
        (`True` for REML fits).

        With `split`, the same table for every level, with the split column first, `p_adjusted` after
        `p_value`, and `reason` last (why a level couldn't be tested): see "Splitting" below and
        mieco_split.

    References
    ----------
    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241-252.
    https://doi.org/10.1080/00401706.1964.10490181

    Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom
    hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of
    Statistical Computation and Simulation*, 54, 363-378. https://doi.org/10.1080/00949659608811740

    Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). Sage.

    Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.).
    Wiley.

    Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted
    maximum likelihood. *Biometrics*, 53, 983-997. https://doi.org/10.2307/2533558

    Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of
    the American Statistical Association*, 47, 583-621. https://doi.org/10.1080/01621459.1952.10483441

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. Springer.
    https://doi.org/10.1007/b98882

    Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed rank procedures. *Journal of
    the American Statistical Association*, 54(287), 655-667.
    https://doi.org/10.1080/01621459.1959.10501526

    Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
    likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical
    Association*, 82(398), 605-610. https://doi.org/10.1080/01621459.1987.10478472

    Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in
    Sport Sciences*, 21, 19-25.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_cor(adiv, groups="ph", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_wilcoxon.html
    """


@native
def alpha_kruskal(
    x: Alpha,
    groups: Samples,
    data: Union[Metadata, None] = None,
    pairwise: bool = False,
    posthoc: Literal["dunn", "kruskal"] = "dunn",
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Kruskal-Wallis Test.

    Classical tests of whether alpha diversity differs between groups of samples, or changes with a
    numeric variable: Wilcoxon's rank-sum test (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`),
    the Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`), linear models, ANOVA and
    mixed models with a random intercept or random slopes (`alpha_lm()`), and Spearman's or Pearson's
    correlation test (`alpha_cor()`). Each tests every metric (column) of `x` separately, and gives the
    results of base R's `stats::wilcox.test()`, `stats::t.test()`, `stats::kruskal.test()`,
    `stats::lm()` (with `stats::anova()`, `stats::drop1()` and `stats::confint()`) or
    `stats::cor.test()`, and for mixed models those of lmerTest and emmeans, computed in parallel C.
    `alpha_test()` runs any of them by name.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare (`alpha_cor()`: the numeric variable to correlate with): the name of a
        column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    pairwise : bool, default False
        If `True`, also compare every pair of groups, each with its p-values adjusted by `p_adjust`
        across the pairs of its metric.
    posthoc : {"dunn", "kruskal"}, default "dunn"
        `alpha_kruskal()` with `pairwise=True`: how to compare each pair of groups: `"dunn"` (the
        default), Dunn's (1964) z-tests on the ranks of all samples; or `"kruskal"`, the Kruskal-Wallis
        test on each pair's samples alone, as QIIME 2's `alpha-group-significance`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the p-values of the pairs (`pairwise=True`), and of the levels (`split`); only
        with one of them: any method of `stats::p.adjust()` (`"holm"`, the default; `"BH"`;
        `"bonferroni"`; `"none"`; ...).
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_kruskal`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`,
        `"levels"`.

        A data frame, with a row per metric (and pair, term or coefficient), in the order of `x`'s
        columns, then of the pairs (in the groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"`
        with `"c"`, ...) or of the terms. It is a mieco result of kinds `["alpha_wilcoxon",
        "alpha_test"]` (and `alpha_ttest`, `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see mieco_kinds),
        whose plots are those of alpha_test_plots. Every result starts with `metric` (the column name of
        `x`, or for a vector, its variable name) and has a `p_value` column; pairwise results also
        `p_adjusted`. Missing results (a group without values, a constant metric) are `NaN`.

        - `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's number of values), `w`
          (Wilcoxon's W: `group1`'s rank sum minus its smallest possible value), `auc` (W / (n_1 n_2),
          the probability that a `group1` value is above a `group2` value, ties counting half),
          `median_diff` (`group1`'s median minus `group2`'s), `location_shift` (the Hodges-Lehmann
          estimate: the median of the n_1 n_2 differences between the groups' values), `ci_lower`,
          `ci_upper` (its confidence interval), `p_value`.
        - `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `diff` (`mean1 - mean2`),
          `ci_lower`, `ci_upper`, `t`, `dof`, `cohen_d` (`diff` divided by the pooled standard
          deviation, with n_1 + n_2 - 2 degrees of freedom), `p_value`.
        - `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the subjects with a value
          in both groups), `v` (Wilcoxon's V: the sum of the ranks of the absolute differences that are
          positive; see "Paired and stratified tests" for zeros), `median_diff` (the median of the
          differences, `group1` minus `group2`), `pseudo_median` (the Hodges-Lehmann estimate: the
          median of the n (n + 1) / 2 Walsh averages of the differences), `ci_lower`, `ci_upper` (its
          interval), `p_value`.
        - `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`, `mean1`, `mean2` (the paired
          samples' means), `diff` (the mean difference), `ci_lower`, `ci_upper`, `t`, `dof` (n - 1),
          `cohen_d` (`diff` divided by the differences' standard deviation, d_z), `p_value`.
        - `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w` (`"coin"`: the
          unstratified W; else the strata's Mann-Whitney U, weighted and summed), `z`, `auc` (the
          strata's U summed, over their n_1 n_2 summed: the probability that a `group1` value is above a
          `group2` value of the same stratum), `median_diff`, `p_value`.
        - `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h` (Kruskal-Wallis' H, corrected
          for ties), `dof`, `epsilon_squared` (H (n + 1) / (n² - 1), Tomczak & Tomczak 2014's effect
          size), `p_value`. With `pairwise=True`, the `pairwise` attribute has `metric`, `group1`,
          `group2`, `n1`, `n2`, then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
          `posthoc="kruskal"` `h`; then `p_value` and `p_adjusted`.
        - `alpha_lm()`: by `"terms"`, `"margin"` or `"joint"`, `term`, `df`, `sum_sq`, `mean_sq`, `f`,
          `den_df` and `p_value` (`"terms"` adds a `"Residuals"` row per metric, as `anova()`; `"joint"`
          has one row per metric, whose `term` lists the terms tested, such as `"group +
          group:splines::ns(day, 3)"`); by `"overall"`, `df`, `den_df`, `f`, `p_value`; by `"onedf"`,
          `covariate` (the design column, `"(Intercept)"` first), `estimate`, `se`, `t`, `dof`,
          `ci_lower`, `ci_upper`, `p_value`; by `"random"`, as lmerTest's `ranova()`, a `"<none>"` row
          per metric (the model as fitted) and a row per random term removed or reduced (`"(1 |
          subject)"`, `"day in (day | subject)"`), with `term`, `n_params` (the model's number of
          parameters), `log_lik` (its log-likelihood, by the fit's criterion), `aic`, `lrt` (twice the
          difference of log-likelihoods from the full model's), `df` (the difference of their numbers of
          parameters) and `p_value` (`lrt` against χ² with `df` degrees of freedom). With
          `statistic="lrt"`, `"terms"`, `"margin"`, `"joint"` and `"overall"` have `"random"`'s columns:
          a `"<none>"` row per metric (the model as fitted, by maximum likelihood; not for `"overall"`,
          which has no `term`) and a row per test, whose `n_params`, `log_lik` and `aic` are of the
          model the test compares against (without the term; for `"terms"`, with only the terms before
          it; for `"overall"`, the intercept alone, with the random term), then `lrt`, `df`, `p_value`.
          With `statistic="wald"`, `term`, `df`, `chisq` (the Wald chi-square) and `p_value`
          (`"overall"`: no `term`); by `"onedf"`, and in `pairwise` and `means`, `z` replaces `t`, and
          there is no `dof`. With `pairwise=True`, the `pairwise` attribute has `metric`, a column per
          variable that `at` sets (such as `day`), `group1`, `group2`, `estimate` (the difference
          between the two groups' model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
          `ci_upper`, `cohen_d` (`estimate` divided by the residual standard deviation, as
          `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With
          `pairwise`, `at` or `trend`, the `means` attribute has `metric`, the `at` columns, `group`
          (each level of `groups`, when categorical), `estimate` (the model's mean, or slope), `se`,
          `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test against `mu`.
        - `alpha_cor()`: `n`, `estimate` (Spearman's ρ or Pearson's r), `statistic` (Spearman's S, or
          Pearson's t), `dof` (n - 2), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN` for
          Spearman's), `p_value`.

        Attributes: `method` (the function's name); `values` (a list of `x`, the samples' values as
        tested, a matrix with a column per metric, and `groups`, their groups or variable, for plot());
        and as they apply, `contrast` (the two groups compared, when not pairwise), `conf_level`,
        `var_equal`, `paired` (`True` with `subjects`), `strata_method` (with `strata`), `p_adjust` and
        `posthoc` (with `pairwise=True`), `pairwise` (the pairs' table, `alpha_kruskal()` and
        `alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of interest: the `term`
        argument, or the variable of `groups`; `None` with `formula` and no `term`), `by`, `statistic`
        (when not `"f"`, nor `by="random"`), `mu` and `alternative` (when not `0` and `"two.sided"`),
        `trend`, `means`, and per metric (named by metric) `r_squared` and `adj_r_squared` (linear
        models) or `random` (the subjects' variable), `random_sd` and `resid_sd` (the random intercept's
        and the residuals' standard deviations; mixed models). With random slopes, `random_sd` is
        replaced by `random_effects`, a data frame with a row per metric and standard deviation or
        correlation, as `as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a standard
        deviation), `sd_cor` (the standard deviation of `var1`'s random effects, or the correlation of
        `var1`'s and `var2`'s, `NaN` if either's is 0) and `singular` (`True` for a fit on the boundary;
        see "Random slopes"). Every `alpha_lm()` result also has, per metric, `log_lik` (`logLik()` of
        its `lm()` or `lmer()` fit: of a REML fit, the REML log-likelihood), `n_params` (its number of
        parameters, `attr(logLik(), "df")`), `aic` and `bic` (`AIC()`, `BIC()`); and mixed models `reml`
        (`True` for REML fits).

        With `split`, the same table for every level, with the split column first, `p_adjusted` after
        `p_value`, and `reason` last (why a level couldn't be tested): see "Splitting" below and
        mieco_split.

    References
    ----------
    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241-252.
    https://doi.org/10.1080/00401706.1964.10490181

    Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom
    hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of
    Statistical Computation and Simulation*, 54, 363-378. https://doi.org/10.1080/00949659608811740

    Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). Sage.

    Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.).
    Wiley.

    Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted
    maximum likelihood. *Biometrics*, 53, 983-997. https://doi.org/10.2307/2533558

    Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of
    the American Statistical Association*, 47, 583-621. https://doi.org/10.1080/01621459.1952.10483441

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. Springer.
    https://doi.org/10.1007/b98882

    Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed rank procedures. *Journal of
    the American Statistical Association*, 54(287), 655-667.
    https://doi.org/10.1080/01621459.1959.10501526

    Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
    likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical
    Association*, 82(398), 605-610. https://doi.org/10.1080/01621459.1987.10478472

    Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in
    Sport Sciences*, 21, 19-25.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_kruskal(adiv, groups="visit", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_wilcoxon.html
    """


@native
def alpha_lm(
    x: Alpha,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    by: Literal["margin", "terms", "joint", "overall", "onedf", "random"] = "margin",
    pairwise: bool = False,
    at: Union[float, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[float], None] = None,
    trend: Union[Columns, None] = None,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    mu: float = 0,
    alternative: Literal["two.sided", "less", "greater"] = "two.sided",
    conf_level: float = 0.95,
    statistic: Literal["f", "lrt", "wald"] = "f",
    reml: bool = True,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Linear Model.

    Classical tests of whether alpha diversity differs between groups of samples, or changes with a
    numeric variable: Wilcoxon's rank-sum test (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`),
    the Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`), linear models, ANOVA and
    mixed models with a random intercept or random slopes (`alpha_lm()`), and Spearman's or Pearson's
    correlation test (`alpha_cor()`). Each tests every metric (column) of `x` separately, and gives the
    results of base R's `stats::wilcox.test()`, `stats::t.test()`, `stats::kruskal.test()`,
    `stats::lm()` (with `stats::anova()`, `stats::drop1()` and `stats::confint()`) or
    `stats::cor.test()`, and for mixed models those of lmerTest and emmeans, computed in parallel C.
    `alpha_test()` runs any of them by name.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ treatment + age`, or the
        same as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`; not used with `formula`. `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest (the one `pairwise=True` compares and `plot()`
        shows), a variable of `data` that is a term of `formula`. `None` (the default) for the first
        term.
    by : {"margin", "terms", "joint", "overall", "onedf", "random"}, default "margin"
        What to test, as `permanova()`'s `by`: `"margin"` (the default, for every model) for an F-test
        of each term that can be dropped from the model, the others kept (`stats::drop1()`; for terms in
        no interaction, `car::Anova()`'s type II and III tests): a term inside an interaction, such as
        `group` in `group * day`, has no row of its own (use `"joint"`); `"terms"` for sequential
        F-tests of each term, in the order of `formula` (type I, `stats::anova()`, with a `"Residuals"`
        row); `"joint"` for one F-test of the term of interest (`term`, else the first term) together
        with every term that contains it, such as `group` with `group:splines::ns(day, 3)`: does `term`
        make any difference at all? (see "Curves over time" below); `"overall"` for one F-test of the
        whole model; `"onedf"` for a t-test of each coefficient (`stats::summary.lm()`).
    pairwise : bool, default False
        If `True`, also compare every pair of groups, each with its p-values adjusted by `p_adjust`
        across the pairs of its metric.
    at : float or one value, or a list or dict of them, or several, default None
        Where to compare the groups, or where to report the model's means: positions on the x-axis, such
        as `at=[7, 28]` for days 7 and 28. `None` (the default): where the comparison depends on a
        numeric variable, at its median (see "Model means, slopes and pairs" below).
    trend : str or list of str, default None
        The name of a numeric variable of `formula`, such as `trend="day"`, to compare the groups'
        slopes along it (how fast diversity changes per day) instead of their levels. `None` (the
        default) compares levels.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the p-values of the pairs (`pairwise=True`), and of the levels (`split`); only
        with one of them: any method of `stats::p.adjust()` (`"holm"`, the default; `"BH"`;
        `"bonferroni"`; `"none"`; ...).
    mu : float, default 0
        The value that the coefficients (`by="onedf"`), the model's means or slopes, and their pairwise
        differences are tested against.
    alternative : {"two.sided", "less", "greater"}, default "two.sided"
        With `mu`: `"two.sided"` (the default), `"less"` (is the estimate below `mu`?) or `"greater"`.
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    statistic : {"f", "lrt", "wald"}, default "f"
        The statistic the tests use.
    reml : bool, default True
        For mixed models: `True` (the default) to fit them by restricted maximum likelihood (REML),
        `False` by maximum likelihood (ML), as `lme4::lmer(REML = )`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_lm`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`,
        `"means"`, `"random_effects"`, `"levels"`.

        A data frame, with a row per metric (and pair, term or coefficient), in the order of `x`'s
        columns, then of the pairs (in the groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"`
        with `"c"`, ...) or of the terms. It is a mieco result of kinds `["alpha_wilcoxon",
        "alpha_test"]` (and `alpha_ttest`, `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see mieco_kinds),
        whose plots are those of alpha_test_plots. Every result starts with `metric` (the column name of
        `x`, or for a vector, its variable name) and has a `p_value` column; pairwise results also
        `p_adjusted`. Missing results (a group without values, a constant metric) are `NaN`.

        - `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's number of values), `w`
          (Wilcoxon's W: `group1`'s rank sum minus its smallest possible value), `auc` (W / (n_1 n_2),
          the probability that a `group1` value is above a `group2` value, ties counting half),
          `median_diff` (`group1`'s median minus `group2`'s), `location_shift` (the Hodges-Lehmann
          estimate: the median of the n_1 n_2 differences between the groups' values), `ci_lower`,
          `ci_upper` (its confidence interval), `p_value`.
        - `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `diff` (`mean1 - mean2`),
          `ci_lower`, `ci_upper`, `t`, `dof`, `cohen_d` (`diff` divided by the pooled standard
          deviation, with n_1 + n_2 - 2 degrees of freedom), `p_value`.
        - `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the subjects with a value
          in both groups), `v` (Wilcoxon's V: the sum of the ranks of the absolute differences that are
          positive; see "Paired and stratified tests" for zeros), `median_diff` (the median of the
          differences, `group1` minus `group2`), `pseudo_median` (the Hodges-Lehmann estimate: the
          median of the n (n + 1) / 2 Walsh averages of the differences), `ci_lower`, `ci_upper` (its
          interval), `p_value`.
        - `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`, `mean1`, `mean2` (the paired
          samples' means), `diff` (the mean difference), `ci_lower`, `ci_upper`, `t`, `dof` (n - 1),
          `cohen_d` (`diff` divided by the differences' standard deviation, d_z), `p_value`.
        - `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w` (`"coin"`: the
          unstratified W; else the strata's Mann-Whitney U, weighted and summed), `z`, `auc` (the
          strata's U summed, over their n_1 n_2 summed: the probability that a `group1` value is above a
          `group2` value of the same stratum), `median_diff`, `p_value`.
        - `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h` (Kruskal-Wallis' H, corrected
          for ties), `dof`, `epsilon_squared` (H (n + 1) / (n² - 1), Tomczak & Tomczak 2014's effect
          size), `p_value`. With `pairwise=True`, the `pairwise` attribute has `metric`, `group1`,
          `group2`, `n1`, `n2`, then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
          `posthoc="kruskal"` `h`; then `p_value` and `p_adjusted`.
        - `alpha_lm()`: by `"terms"`, `"margin"` or `"joint"`, `term`, `df`, `sum_sq`, `mean_sq`, `f`,
          `den_df` and `p_value` (`"terms"` adds a `"Residuals"` row per metric, as `anova()`; `"joint"`
          has one row per metric, whose `term` lists the terms tested, such as `"group +
          group:splines::ns(day, 3)"`); by `"overall"`, `df`, `den_df`, `f`, `p_value`; by `"onedf"`,
          `covariate` (the design column, `"(Intercept)"` first), `estimate`, `se`, `t`, `dof`,
          `ci_lower`, `ci_upper`, `p_value`; by `"random"`, as lmerTest's `ranova()`, a `"<none>"` row
          per metric (the model as fitted) and a row per random term removed or reduced (`"(1 |
          subject)"`, `"day in (day | subject)"`), with `term`, `n_params` (the model's number of
          parameters), `log_lik` (its log-likelihood, by the fit's criterion), `aic`, `lrt` (twice the
          difference of log-likelihoods from the full model's), `df` (the difference of their numbers of
          parameters) and `p_value` (`lrt` against χ² with `df` degrees of freedom). With
          `statistic="lrt"`, `"terms"`, `"margin"`, `"joint"` and `"overall"` have `"random"`'s columns:
          a `"<none>"` row per metric (the model as fitted, by maximum likelihood; not for `"overall"`,
          which has no `term`) and a row per test, whose `n_params`, `log_lik` and `aic` are of the
          model the test compares against (without the term; for `"terms"`, with only the terms before
          it; for `"overall"`, the intercept alone, with the random term), then `lrt`, `df`, `p_value`.
          With `statistic="wald"`, `term`, `df`, `chisq` (the Wald chi-square) and `p_value`
          (`"overall"`: no `term`); by `"onedf"`, and in `pairwise` and `means`, `z` replaces `t`, and
          there is no `dof`. With `pairwise=True`, the `pairwise` attribute has `metric`, a column per
          variable that `at` sets (such as `day`), `group1`, `group2`, `estimate` (the difference
          between the two groups' model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
          `ci_upper`, `cohen_d` (`estimate` divided by the residual standard deviation, as
          `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With
          `pairwise`, `at` or `trend`, the `means` attribute has `metric`, the `at` columns, `group`
          (each level of `groups`, when categorical), `estimate` (the model's mean, or slope), `se`,
          `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test against `mu`.
        - `alpha_cor()`: `n`, `estimate` (Spearman's ρ or Pearson's r), `statistic` (Spearman's S, or
          Pearson's t), `dof` (n - 2), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN` for
          Spearman's), `p_value`.

        Attributes: `method` (the function's name); `values` (a list of `x`, the samples' values as
        tested, a matrix with a column per metric, and `groups`, their groups or variable, for plot());
        and as they apply, `contrast` (the two groups compared, when not pairwise), `conf_level`,
        `var_equal`, `paired` (`True` with `subjects`), `strata_method` (with `strata`), `p_adjust` and
        `posthoc` (with `pairwise=True`), `pairwise` (the pairs' table, `alpha_kruskal()` and
        `alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of interest: the `term`
        argument, or the variable of `groups`; `None` with `formula` and no `term`), `by`, `statistic`
        (when not `"f"`, nor `by="random"`), `mu` and `alternative` (when not `0` and `"two.sided"`),
        `trend`, `means`, and per metric (named by metric) `r_squared` and `adj_r_squared` (linear
        models) or `random` (the subjects' variable), `random_sd` and `resid_sd` (the random intercept's
        and the residuals' standard deviations; mixed models). With random slopes, `random_sd` is
        replaced by `random_effects`, a data frame with a row per metric and standard deviation or
        correlation, as `as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a standard
        deviation), `sd_cor` (the standard deviation of `var1`'s random effects, or the correlation of
        `var1`'s and `var2`'s, `NaN` if either's is 0) and `singular` (`True` for a fit on the boundary;
        see "Random slopes"). Every `alpha_lm()` result also has, per metric, `log_lik` (`logLik()` of
        its `lm()` or `lmer()` fit: of a REML fit, the REML log-likelihood), `n_params` (its number of
        parameters, `attr(logLik(), "df")`), `aic` and `bic` (`AIC()`, `BIC()`); and mixed models `reml`
        (`True` for REML fits).

        With `split`, the same table for every level, with the split column first, `p_adjusted` after
        `p_value`, and `reason` last (why a level couldn't be tested): see "Splitting" below and
        mieco_split.

    References
    ----------
    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241-252.
    https://doi.org/10.1080/00401706.1964.10490181

    Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom
    hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of
    Statistical Computation and Simulation*, 54, 363-378. https://doi.org/10.1080/00949659608811740

    Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). Sage.

    Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.).
    Wiley.

    Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted
    maximum likelihood. *Biometrics*, 53, 983-997. https://doi.org/10.2307/2533558

    Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of
    the American Statistical Association*, 47, 583-621. https://doi.org/10.1080/01621459.1952.10483441

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. Springer.
    https://doi.org/10.1007/b98882

    Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed rank procedures. *Journal of
    the American Statistical Association*, 54(287), 655-667.
    https://doi.org/10.1080/01621459.1959.10501526

    Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
    likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical
    Association*, 82(398), 605-610. https://doi.org/10.1080/01621459.1987.10478472

    Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in
    Sport Sciences*, 21, 19-25.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_lm(adiv, formula="~ diet * day + (1 | subject)", data=study, term="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_wilcoxon.html
    """


@native
def alpha_power(
    x: Union[Alpha, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    test: str = "auto",
    effect_size: Union[float, None] = None,
    sizes: Union[int, Matrix, Literal["auto"], Sequence[int]] = "auto",
    power: Union[float, None] = None,
    alpha: float = 0.05,
    analytic: Union[bool, None] = None,
    n_draws: int = 1000,
    conf_level: float = 0.95,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Power and Sample Size for Tests of Alpha Diversity.

    How many samples per group does a study need to detect a difference in alpha diversity?
    `alpha_power()` answers for the tests of `alpha_test()`: in closed form for the t-test and one-way
    ANOVA, from the effect size of a pilot study (as Evident does) or one you give; and by resampling
    the pilot's values for any of the tests, rank tests included (as scikit-bio's `subsample_power()`
    does).

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric, default None
        The pilot study's alpha diversity values: a numeric vector, or a matrix or data frame with one
        column per metric, as `alpha_test()` takes. `None`: Or `None` to plan from an `effect_size`
        alone (the analytic route only).
    groups : name of a column of the metadata, or one value per sample, default None
        The pilot's groups: a vector with one value per sample, or the name of a column of `data`.
        `None`: No pilot groups: the analytic route, from `effect_size`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata, holding the column named in `groups`. `None`: No metadata: variables are given
        as values, one per sample, not as column names.
    test : {"alpha_wilcoxon", "alpha_kruskal", "alpha_ttest", "alpha_lm"} or "auto", default "auto"
        The test to plan for: an id or alias of `alpha_test()`'s tests (see `list_alpha_tests()`).
        `"auto"` chooses as Evident does: the t-test for two groups and the one-way ANOVA (`"alpha_lm"`)
        for more.
    effect_size : float, default None
        For the analytic route: Cohen's d (two groups) or f (one-way ANOVA). `None`: Estimated from the
        pilot values, `x`. At least 0.
    sizes : int or Result or array or "auto", or several, default "auto"
        The study sizes to evaluate: the number of samples in each group. `"auto"` (the default) uses 10
        evenly spaced whole numbers, from 3 (or 2) to one less than the smallest group's size when
        resampling (which needs groups of 3 or more), and from 2 to the size that reaches a power of
        0.95 (or `power`) in closed form, and says which (see mieco_conditions); `None` is the same. At
        least 2 and at most 1e+06.
    power : float, default None
        A target power, such as `0.8`: also solve for the smallest number of samples per group (equal
        groups) whose power reaches it. `None`: Power at the sizes given; no smallest size solved for.
        Above 0 and below 1.
    alpha : float, default 0.05
        The significance level. Above 0 and below 1.
    analytic : bool, default None
        `None` (the default): in closed form when the test has one (the t-test and one-way ANOVA), else
        by resampling.
    n_draws : int, default 1000
        When resampling: the number of studies drawn at each size. At least 1 and at most 1e+07.
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    seed : int, default 0
        When resampling: an integer seed for the draws.
    split : name of a column of the metadata, or one value per sample, default None
        To estimate the power separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `power`. Its tables, for `to_frame()`: `"power"`, `"levels"`.

        A data frame, a mieco result of kind `power` (its plot: power_plots), with one row per study
        size (and metric, when `x` has several: a leading `metric` column): `size` (or one `n_<group>`
        column per group, for unequal sizes), `n_total`, `power`, and Wilson's interval `lower`, `upper`
        (`NA` in closed form).

        Attributes: `method` (`"alpha_power"`), `test`, `analytic`, `alpha`, `n_draws` (`NA` in closed
        form), `conf_level`; the effect size, `effect_size` (one per metric) and `effect_type`
        (`"cohen_d"` or `"cohen_f"`); and with `power`, `power_target` and `size_required` (one per
        metric).

    References
    ----------
    Cohen, J. (1988). *Statistical Power Analysis for the Behavioral Sciences* (2nd ed.). Lawrence
    Erlbaum.

    Rahman, G., McDonald, D., Gonzalez, A., Vázquez-Baeza, Y., Jiang, L., et al. (2023). Determination
    of effect sizes for power analysis for microbiome studies using large microbiome databases. *Genes*,
    14, 1239. https://doi.org/10.3390/genes14061239

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_power(adiv, groups="diet", data=study, sizes=[10, 20], n_draws=50)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_power.html
    """


@native
def alpha_table(
    x: Result,
) -> Result:
    """The Same Table from Any Alpha Diversity Test.

    Returns the columns that every test of alpha diversity values shares, under the same names, so that
    code can read a result without knowing which test made it, as `da_table()` does for differential
    abundance.

    Parameters
    ----------
    x : Result
        A result of `alpha_test()` or of any of its tests (a mieco result of kind `alpha_test`).

    Returns
    -------
    Result
        What the function gives, as R has it.

        A data frame with a row per row of `x`, in the same order:

        - `metric`: the alpha diversity metric.
        - `comparison`: what the row tests: the two groups compared (`"a vs b"`), the model's term, or
          `alpha_clme()`'s winning pattern; `NA` for a test of one variable as a whole
          (`alpha_kruskal()`, `alpha_cor()`).
        - `effect`: the test's effect size (`NA` if it has none: the terms of `alpha_lm()`).
        - `statistic`: the test statistic.
        - `p_value`, `p_adjusted`: the p-value, and its adjustment over pairwise comparisons, and over
          the levels of a `split` (`NA` when the result has none).

        A result made with `split` (mieco_split) has the split column first.

        Attributes: `method` (the test's id), `effect_name` and `statistic_name` (the names of those
        columns in `x`, or `NA`), and for `alpha_clme()` `p_value_bound`, what a p-value of 0 is below.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> tests = mieco.alpha_kruskal(adiv, groups="visit", data=study, pairwise=True)
    >>> r = mieco.alpha_table(tests)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_table.html
    """


@native
def alpha_test(
    x: Alpha,
    test: str,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    given: Union[Columns, None] = None,
    formula: Union[str, None] = None,
    split: Union[Samples, None] = None,
    **kwargs: Any,
) -> Result:
    """Alpha Diversity Testing.

    Runs any of mieco's tests of alpha diversity values by name, as `dist_test()` does for distance
    matrices: does a grouping, or a numeric variable, explain differences in alpha diversity?

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample, such as from
        `alpha_div()`, or a matrix or data frame with a row per sample and a column per metric, such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()` build.
    test : {"alpha_wilcoxon", "alpha_kruskal", "alpha_ttest", "alpha_lm", "alpha_cor", "alpha_gam", "alpha_clme"}
        The name of a test: `"alpha_clme"`, `"alpha_cor"`, `"alpha_gam"`, `"alpha_kruskal"`,
        `"alpha_lm"`, `"alpha_ttest"`, or `"alpha_wilcoxon"`.
    groups : name of a column of the metadata, or one value per sample, default None
        The variable to test: the name of a column of `data`, or a vector with one value per sample,
        matched to the samples of `x` by name when both are named, else in the same order. `None`: No
        groups.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, matched to the samples of `x` by row
        name when both have names, else by position. `None`: No metadata: variables are given as values,
        one per sample, not as column names.
    given : str or list of str, default None
        `alpha_gam()` and `alpha_clme()` (`design="model"` in `list_alpha_tests()`), the covariates to
        adjust for: column names of `data`. `None`: Nothing adjusted for.
    **kwargs
        Further arguments for the test's function, such as `pairwise`, `p_adjust`, `conf_level`, `cpus`,
        `contrast` and `subjects` (`alpha_wilcoxon()`, `alpha_ttest()`), `strata` (`alpha_wilcoxon()`),
        `posthoc` (`alpha_kruskal()`), `by`, `at`, `trend`, `mu`, `alternative` (`alpha_lm()`),
        `family`, `method`, `select`, `gamma`, `at` (`alpha_gam()`), `patterns`, `nodes`, `statistic`,
        `var_equal`, `n_bootstraps`, `seed` (`alpha_clme()`), or `method` (`alpha_cor()`).
    formula : str, default None
        Instead of `given`, for `alpha_lm()`, a model with interactions or repeated measures: a
        one-sided formula over the columns of `data`, such as `~ treatment * age`, with at most one
        random intercept, `(1 | subject)`; for `alpha_gam()`, with mgcv's smooth terms, such as `~
        treatment + s(day, by = treatment)`; for `alpha_clme()`, covariates and at most one random
        intercept. `None`: Not given: the model is `groups`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample. `None` (the default) for one analysis of all the samples.

    Returns
    -------
    Result
        Of kind `alpha_kruskal`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`,
        `"levels"`.

        The test's result, unchanged: `alpha_test(x, "alpha_kruskal", ...)` is identical to
        `alpha_kruskal(x, ...)`, attributes included. Every result is a data frame with a row per metric
        (and pair, term or coefficient) and a `method` attribute, the test's id. See `alpha_wilcoxon()`.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_test(adiv, test="alpha_wilcoxon", groups="diet", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_test.html
    """


@native
def alpha_ttest(
    x: Alpha,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    var_equal: bool = False,
    pairwise: bool = False,
    subjects: Union[Samples, None] = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    conf_level: float = 0.95,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Welch t-test.

    Classical tests of whether alpha diversity differs between groups of samples, or changes with a
    numeric variable: Wilcoxon's rank-sum test (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`),
    the Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`), linear models, ANOVA and
    mixed models with a random intercept or random slopes (`alpha_lm()`), and Spearman's or Pearson's
    correlation test (`alpha_cor()`). Each tests every metric (column) of `x` separately, and gives the
    results of base R's `stats::wilcox.test()`, `stats::t.test()`, `stats::kruskal.test()`,
    `stats::lm()` (with `stats::anova()`, `stats::drop1()` and `stats::confint()`) or
    `stats::cor.test()`, and for mixed models those of lmerTest and emmeans, computed in parallel C.
    `alpha_test()` runs any of them by name.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare (`alpha_cor()`: the numeric variable to correlate with): the name of a
        column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    contrast : str or list of str, default None
        Which two groups to compare, as `c(group1, group2)`; effects are `group1` minus `group2`. `None`
        (the default) needs exactly two groups, and compares the first (in sorted order, or a factor's
        first level) with the second.
    var_equal : bool, default False
        `False` (the default) for Welch's t-test, `True` for Student's, with a pooled variance.
    pairwise : bool, default False
        The result then has a row per metric and pair (each pair tested on its own two groups' samples);
        for `alpha_kruskal()` and `alpha_lm()`, the pairs are in the result's `pairwise` attribute
        (`alpha_lm()`: and each group's model mean in its `means` attribute; see "Model means, slopes
        and pairs" below).
    subjects : name of a column of the metadata, or one value per sample, default None
        For a paired test (before and after, two body sites of one person, twins), each sample's
        subject: the name of a column of `data`, or a vector with one value per sample, by the same rule
        as `groups`. `None` (the default) for independent groups. With `mieco.options.key_defaults` on,
        a Dataset's `keys["subject"]` when left out.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the p-values of the pairs (`pairwise=True`), and of the levels (`split`); only
        with one of them: any method of `stats::p.adjust()` (`"holm"`, the default; `"BH"`;
        `"bonferroni"`; `"none"`; ...).
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_ttest`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame, with a row per metric (and pair, term or coefficient), in the order of `x`'s
        columns, then of the pairs (in the groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"`
        with `"c"`, ...) or of the terms. It is a mieco result of kinds `["alpha_wilcoxon",
        "alpha_test"]` (and `alpha_ttest`, `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see mieco_kinds),
        whose plots are those of alpha_test_plots. Every result starts with `metric` (the column name of
        `x`, or for a vector, its variable name) and has a `p_value` column; pairwise results also
        `p_adjusted`. Missing results (a group without values, a constant metric) are `NaN`.

        - `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's number of values), `w`
          (Wilcoxon's W: `group1`'s rank sum minus its smallest possible value), `auc` (W / (n_1 n_2),
          the probability that a `group1` value is above a `group2` value, ties counting half),
          `median_diff` (`group1`'s median minus `group2`'s), `location_shift` (the Hodges-Lehmann
          estimate: the median of the n_1 n_2 differences between the groups' values), `ci_lower`,
          `ci_upper` (its confidence interval), `p_value`.
        - `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `diff` (`mean1 - mean2`),
          `ci_lower`, `ci_upper`, `t`, `dof`, `cohen_d` (`diff` divided by the pooled standard
          deviation, with n_1 + n_2 - 2 degrees of freedom), `p_value`.
        - `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the subjects with a value
          in both groups), `v` (Wilcoxon's V: the sum of the ranks of the absolute differences that are
          positive; see "Paired and stratified tests" for zeros), `median_diff` (the median of the
          differences, `group1` minus `group2`), `pseudo_median` (the Hodges-Lehmann estimate: the
          median of the n (n + 1) / 2 Walsh averages of the differences), `ci_lower`, `ci_upper` (its
          interval), `p_value`.
        - `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`, `mean1`, `mean2` (the paired
          samples' means), `diff` (the mean difference), `ci_lower`, `ci_upper`, `t`, `dof` (n - 1),
          `cohen_d` (`diff` divided by the differences' standard deviation, d_z), `p_value`.
        - `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w` (`"coin"`: the
          unstratified W; else the strata's Mann-Whitney U, weighted and summed), `z`, `auc` (the
          strata's U summed, over their n_1 n_2 summed: the probability that a `group1` value is above a
          `group2` value of the same stratum), `median_diff`, `p_value`.
        - `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h` (Kruskal-Wallis' H, corrected
          for ties), `dof`, `epsilon_squared` (H (n + 1) / (n² - 1), Tomczak & Tomczak 2014's effect
          size), `p_value`. With `pairwise=True`, the `pairwise` attribute has `metric`, `group1`,
          `group2`, `n1`, `n2`, then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
          `posthoc="kruskal"` `h`; then `p_value` and `p_adjusted`.
        - `alpha_lm()`: by `"terms"`, `"margin"` or `"joint"`, `term`, `df`, `sum_sq`, `mean_sq`, `f`,
          `den_df` and `p_value` (`"terms"` adds a `"Residuals"` row per metric, as `anova()`; `"joint"`
          has one row per metric, whose `term` lists the terms tested, such as `"group +
          group:splines::ns(day, 3)"`); by `"overall"`, `df`, `den_df`, `f`, `p_value`; by `"onedf"`,
          `covariate` (the design column, `"(Intercept)"` first), `estimate`, `se`, `t`, `dof`,
          `ci_lower`, `ci_upper`, `p_value`; by `"random"`, as lmerTest's `ranova()`, a `"<none>"` row
          per metric (the model as fitted) and a row per random term removed or reduced (`"(1 |
          subject)"`, `"day in (day | subject)"`), with `term`, `n_params` (the model's number of
          parameters), `log_lik` (its log-likelihood, by the fit's criterion), `aic`, `lrt` (twice the
          difference of log-likelihoods from the full model's), `df` (the difference of their numbers of
          parameters) and `p_value` (`lrt` against χ² with `df` degrees of freedom). With
          `statistic="lrt"`, `"terms"`, `"margin"`, `"joint"` and `"overall"` have `"random"`'s columns:
          a `"<none>"` row per metric (the model as fitted, by maximum likelihood; not for `"overall"`,
          which has no `term`) and a row per test, whose `n_params`, `log_lik` and `aic` are of the
          model the test compares against (without the term; for `"terms"`, with only the terms before
          it; for `"overall"`, the intercept alone, with the random term), then `lrt`, `df`, `p_value`.
          With `statistic="wald"`, `term`, `df`, `chisq` (the Wald chi-square) and `p_value`
          (`"overall"`: no `term`); by `"onedf"`, and in `pairwise` and `means`, `z` replaces `t`, and
          there is no `dof`. With `pairwise=True`, the `pairwise` attribute has `metric`, a column per
          variable that `at` sets (such as `day`), `group1`, `group2`, `estimate` (the difference
          between the two groups' model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
          `ci_upper`, `cohen_d` (`estimate` divided by the residual standard deviation, as
          `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With
          `pairwise`, `at` or `trend`, the `means` attribute has `metric`, the `at` columns, `group`
          (each level of `groups`, when categorical), `estimate` (the model's mean, or slope), `se`,
          `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test against `mu`.
        - `alpha_cor()`: `n`, `estimate` (Spearman's ρ or Pearson's r), `statistic` (Spearman's S, or
          Pearson's t), `dof` (n - 2), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN` for
          Spearman's), `p_value`.

        Attributes: `method` (the function's name); `values` (a list of `x`, the samples' values as
        tested, a matrix with a column per metric, and `groups`, their groups or variable, for plot());
        and as they apply, `contrast` (the two groups compared, when not pairwise), `conf_level`,
        `var_equal`, `paired` (`True` with `subjects`), `strata_method` (with `strata`), `p_adjust` and
        `posthoc` (with `pairwise=True`), `pairwise` (the pairs' table, `alpha_kruskal()` and
        `alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of interest: the `term`
        argument, or the variable of `groups`; `None` with `formula` and no `term`), `by`, `statistic`
        (when not `"f"`, nor `by="random"`), `mu` and `alternative` (when not `0` and `"two.sided"`),
        `trend`, `means`, and per metric (named by metric) `r_squared` and `adj_r_squared` (linear
        models) or `random` (the subjects' variable), `random_sd` and `resid_sd` (the random intercept's
        and the residuals' standard deviations; mixed models). With random slopes, `random_sd` is
        replaced by `random_effects`, a data frame with a row per metric and standard deviation or
        correlation, as `as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a standard
        deviation), `sd_cor` (the standard deviation of `var1`'s random effects, or the correlation of
        `var1`'s and `var2`'s, `NaN` if either's is 0) and `singular` (`True` for a fit on the boundary;
        see "Random slopes"). Every `alpha_lm()` result also has, per metric, `log_lik` (`logLik()` of
        its `lm()` or `lmer()` fit: of a REML fit, the REML log-likelihood), `n_params` (its number of
        parameters, `attr(logLik(), "df")`), `aic` and `bic` (`AIC()`, `BIC()`); and mixed models `reml`
        (`True` for REML fits).

        With `split`, the same table for every level, with the split column first, `p_adjusted` after
        `p_value`, and `reason` last (why a level couldn't be tested): see "Splitting" below and
        mieco_split.

    References
    ----------
    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241-252.
    https://doi.org/10.1080/00401706.1964.10490181

    Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom
    hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of
    Statistical Computation and Simulation*, 54, 363-378. https://doi.org/10.1080/00949659608811740

    Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). Sage.

    Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.).
    Wiley.

    Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted
    maximum likelihood. *Biometrics*, 53, 983-997. https://doi.org/10.2307/2533558

    Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of
    the American Statistical Association*, 47, 583-621. https://doi.org/10.1080/01621459.1952.10483441

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. Springer.
    https://doi.org/10.1007/b98882

    Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed rank procedures. *Journal of
    the American Statistical Association*, 54(287), 655-667.
    https://doi.org/10.1080/01621459.1959.10501526

    Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
    likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical
    Association*, 82(398), 605-610. https://doi.org/10.1080/01621459.1987.10478472

    Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in
    Sport Sciences*, 21, 19-25.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_ttest(adiv, groups="diet", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_wilcoxon.html
    """


@native
def alpha_wilcoxon(
    x: Alpha,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    pairwise: bool = False,
    subjects: Union[Samples, None] = DEFAULT,
    strata: Union[Samples, None] = None,
    strata_method: Literal["coin", "within", "van_elteren"] = "coin",
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    conf_level: float = 0.95,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Wilcoxon Rank-Sum Test.

    Classical tests of whether alpha diversity differs between groups of samples, or changes with a
    numeric variable: Wilcoxon's rank-sum test (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`),
    the Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`), linear models, ANOVA and
    mixed models with a random intercept or random slopes (`alpha_lm()`), and Spearman's or Pearson's
    correlation test (`alpha_cor()`). Each tests every metric (column) of `x` separately, and gives the
    results of base R's `stats::wilcox.test()`, `stats::t.test()`, `stats::kruskal.test()`,
    `stats::lm()` (with `stats::anova()`, `stats::drop1()` and `stats::confint()`) or
    `stats::cor.test()`, and for mixed models those of lmerTest and emmeans, computed in parallel C.
    `alpha_test()` runs any of them by name.

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values: a numeric vector with one value per sample (such as from
        `alpha_div()`), or a matrix or data frame with a row per sample and a column per metric (such as
        `sapply(["shannon", "observed"], alpha_div, counts = counts)`, `alpha_div_rarefied()` or
        `hill_standardize()`).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare (`alpha_cor()`: the numeric variable to correlate with): the name of a
        column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, holding `groups` and the variables of
        `formula`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    contrast : str or list of str, default None
        Which two groups to compare, as `c(group1, group2)`; effects are `group1` minus `group2`. `None`
        (the default) needs exactly two groups, and compares the first (in sorted order, or a factor's
        first level) with the second.
    pairwise : bool, default False
        The result then has a row per metric and pair (each pair tested on its own two groups' samples);
        for `alpha_kruskal()` and `alpha_lm()`, the pairs are in the result's `pairwise` attribute
        (`alpha_lm()`: and each group's model mean in its `means` attribute; see "Model means, slopes
        and pairs" below).
    subjects : name of a column of the metadata, or one value per sample, default None
        For a paired test (before and after, two body sites of one person, twins), each sample's
        subject: the name of a column of `data`, or a vector with one value per sample, by the same rule
        as `groups`. `None` (the default) for independent groups. With `mieco.options.key_defaults` on,
        a Dataset's `keys["subject"]` when left out.
    strata : name of a column of the metadata, or one value per sample, default None
        For a stratified (blocked) test, each sample's stratum (study, batch, country, sex), as
        `subjects`: the groups are compared within each stratum, and the strata's statistics combined,
        so that a difference between strata can't pass for a difference between groups (see "Paired and
        stratified tests" below). `None`: Unstratified: the groups are compared over all samples.
    strata_method : {"coin", "within", "van_elteren"}, default "coin"
        With `strata`: which stratified test.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the p-values of the pairs (`pairwise=True`), and of the levels (`split`); only
        with one of them: any method of `stats::p.adjust()` (`"holm"`, the default; `"BH"`;
        `"bonferroni"`; `"none"`; ...).
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `alpha_wilcoxon`, `alpha_test`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame, with a row per metric (and pair, term or coefficient), in the order of `x`'s
        columns, then of the pairs (in the groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"`
        with `"c"`, ...) or of the terms. It is a mieco result of kinds `["alpha_wilcoxon",
        "alpha_test"]` (and `alpha_ttest`, `alpha_kruskal`, `alpha_lm` or `alpha_cor`; see mieco_kinds),
        whose plots are those of alpha_test_plots. Every result starts with `metric` (the column name of
        `x`, or for a vector, its variable name) and has a `p_value` column; pairwise results also
        `p_adjusted`. Missing results (a group without values, a constant metric) are `NaN`.

        - `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's number of values), `w`
          (Wilcoxon's W: `group1`'s rank sum minus its smallest possible value), `auc` (W / (n_1 n_2),
          the probability that a `group1` value is above a `group2` value, ties counting half),
          `median_diff` (`group1`'s median minus `group2`'s), `location_shift` (the Hodges-Lehmann
          estimate: the median of the n_1 n_2 differences between the groups' values), `ci_lower`,
          `ci_upper` (its confidence interval), `p_value`.
        - `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`, `diff` (`mean1 - mean2`),
          `ci_lower`, `ci_upper`, `t`, `dof`, `cohen_d` (`diff` divided by the pooled standard
          deviation, with n_1 + n_2 - 2 degrees of freedom), `p_value`.
        - `alpha_wilcoxon()` with `subjects`: `group1`, `group2`, `n_pairs` (the subjects with a value
          in both groups), `v` (Wilcoxon's V: the sum of the ranks of the absolute differences that are
          positive; see "Paired and stratified tests" for zeros), `median_diff` (the median of the
          differences, `group1` minus `group2`), `pseudo_median` (the Hodges-Lehmann estimate: the
          median of the n (n + 1) / 2 Walsh averages of the differences), `ci_lower`, `ci_upper` (its
          interval), `p_value`.
        - `alpha_ttest()` with `subjects`: `group1`, `group2`, `n_pairs`, `mean1`, `mean2` (the paired
          samples' means), `diff` (the mean difference), `ci_lower`, `ci_upper`, `t`, `dof` (n - 1),
          `cohen_d` (`diff` divided by the differences' standard deviation, d_z), `p_value`.
        - `alpha_wilcoxon()` with `strata`: `group1`, `group2`, `n1`, `n2`, `w` (`"coin"`: the
          unstratified W; else the strata's Mann-Whitney U, weighted and summed), `z`, `auc` (the
          strata's U summed, over their n_1 n_2 summed: the probability that a `group1` value is above a
          `group2` value of the same stratum), `median_diff`, `p_value`.
        - `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h` (Kruskal-Wallis' H, corrected
          for ties), `dof`, `epsilon_squared` (H (n + 1) / (n² - 1), Tomczak & Tomczak 2014's effect
          size), `p_value`. With `pairwise=True`, the `pairwise` attribute has `metric`, `group1`,
          `group2`, `n1`, `n2`, then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
          `posthoc="kruskal"` `h`; then `p_value` and `p_adjusted`.
        - `alpha_lm()`: by `"terms"`, `"margin"` or `"joint"`, `term`, `df`, `sum_sq`, `mean_sq`, `f`,
          `den_df` and `p_value` (`"terms"` adds a `"Residuals"` row per metric, as `anova()`; `"joint"`
          has one row per metric, whose `term` lists the terms tested, such as `"group +
          group:splines::ns(day, 3)"`); by `"overall"`, `df`, `den_df`, `f`, `p_value`; by `"onedf"`,
          `covariate` (the design column, `"(Intercept)"` first), `estimate`, `se`, `t`, `dof`,
          `ci_lower`, `ci_upper`, `p_value`; by `"random"`, as lmerTest's `ranova()`, a `"<none>"` row
          per metric (the model as fitted) and a row per random term removed or reduced (`"(1 |
          subject)"`, `"day in (day | subject)"`), with `term`, `n_params` (the model's number of
          parameters), `log_lik` (its log-likelihood, by the fit's criterion), `aic`, `lrt` (twice the
          difference of log-likelihoods from the full model's), `df` (the difference of their numbers of
          parameters) and `p_value` (`lrt` against χ² with `df` degrees of freedom). With
          `statistic="lrt"`, `"terms"`, `"margin"`, `"joint"` and `"overall"` have `"random"`'s columns:
          a `"<none>"` row per metric (the model as fitted, by maximum likelihood; not for `"overall"`,
          which has no `term`) and a row per test, whose `n_params`, `log_lik` and `aic` are of the
          model the test compares against (without the term; for `"terms"`, with only the terms before
          it; for `"overall"`, the intercept alone, with the random term), then `lrt`, `df`, `p_value`.
          With `statistic="wald"`, `term`, `df`, `chisq` (the Wald chi-square) and `p_value`
          (`"overall"`: no `term`); by `"onedf"`, and in `pairwise` and `means`, `z` replaces `t`, and
          there is no `dof`. With `pairwise=True`, the `pairwise` attribute has `metric`, a column per
          variable that `at` sets (such as `day`), `group1`, `group2`, `estimate` (the difference
          between the two groups' model means, or slopes with `trend`), `se`, `dof`, `t`, `ci_lower`,
          `ci_upper`, `cohen_d` (`estimate` divided by the residual standard deviation, as
          `emmeans::eff_size(emm, sigma = sigma(fit), edf = ...)`), `p_value`, `p_adjusted`. With
          `pairwise`, `at` or `trend`, the `means` attribute has `metric`, the `at` columns, `group`
          (each level of `groups`, when categorical), `estimate` (the model's mean, or slope), `se`,
          `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`. Their `t` and `p_value` test against `mu`.
        - `alpha_cor()`: `n`, `estimate` (Spearman's ρ or Pearson's r), `statistic` (Spearman's S, or
          Pearson's t), `dof` (n - 2), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN` for
          Spearman's), `p_value`.

        Attributes: `method` (the function's name); `values` (a list of `x`, the samples' values as
        tested, a matrix with a column per metric, and `groups`, their groups or variable, for plot());
        and as they apply, `contrast` (the two groups compared, when not pairwise), `conf_level`,
        `var_equal`, `paired` (`True` with `subjects`), `strata_method` (with `strata`), `p_adjust` and
        `posthoc` (with `pairwise=True`), `pairwise` (the pairs' table, `alpha_kruskal()` and
        `alpha_lm()`), and for `alpha_lm()`: `formula`, `term` (the term of interest: the `term`
        argument, or the variable of `groups`; `None` with `formula` and no `term`), `by`, `statistic`
        (when not `"f"`, nor `by="random"`), `mu` and `alternative` (when not `0` and `"two.sided"`),
        `trend`, `means`, and per metric (named by metric) `r_squared` and `adj_r_squared` (linear
        models) or `random` (the subjects' variable), `random_sd` and `resid_sd` (the random intercept's
        and the residuals' standard deviations; mixed models). With random slopes, `random_sd` is
        replaced by `random_effects`, a data frame with a row per metric and standard deviation or
        correlation, as `as.data.frame(lme4::VarCorr())`: `metric`, `var1`, `var2` (`NA` for a standard
        deviation), `sd_cor` (the standard deviation of `var1`'s random effects, or the correlation of
        `var1`'s and `var2`'s, `NaN` if either's is 0) and `singular` (`True` for a fit on the boundary;
        see "Random slopes"). Every `alpha_lm()` result also has, per metric, `log_lik` (`logLik()` of
        its `lm()` or `lmer()` fit: of a REML fit, the REML log-likelihood), `n_params` (its number of
        parameters, `attr(logLik(), "df")`), `aic` and `bic` (`AIC()`, `BIC()`); and mixed models `reml`
        (`True` for REML fits).

        With `split`, the same table for every level, with the split column first, `p_adjusted` after
        `p_value`, and `reason` last (why a level couldn't be tested): see "Splitting" below and
        mieco_split.

    References
    ----------
    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Dunn, O. J. (1964). Multiple comparisons using rank sums. *Technometrics*, 6, 241-252.
    https://doi.org/10.1080/00401706.1964.10490181

    Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple degree of freedom
    hypotheses in generalized least squares analyses of unbalanced split-plot experiments. *Journal of
    Statistical Computation and Simulation*, 54, 363-378. https://doi.org/10.1080/00949659608811740

    Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression* (3rd ed.). Sage.

    Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric Statistical Methods* (3rd ed.).
    Wiley.

    Kenward, M. G., & Roger, J. H. (1997). Small sample inference for fixed effects from restricted
    maximum likelihood. *Biometrics*, 53, 983-997. https://doi.org/10.2307/2533558

    Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion variance analysis. *Journal of
    the American Statistical Association*, 47, 583-621. https://doi.org/10.1080/01621459.1952.10483441

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and S-PLUS*. Springer.
    https://doi.org/10.1007/b98882

    Pratt, J. W. (1959). Remarks on zeros and ties in the Wilcoxon signed rank procedures. *Journal of
    the American Statistical Association*, 54(287), 655-667.
    https://doi.org/10.1080/01621459.1959.10501526

    Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
    likelihood ratio tests under nonstandard conditions. *Journal of the American Statistical
    Association*, 82(398), 605-610. https://doi.org/10.1080/01621459.1987.10478472

    Tomczak, M., & Tomczak, E. (2014). The need to report effect size estimates revisited. *Trends in
    Sport Sciences*, 21, 19-25.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.alpha_wilcoxon(adiv, groups="diet", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_wilcoxon.html
    """


@native
def anosim(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    pairwise: bool = False,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Analysis of Similarities (ANOSIM).

    Tests whether samples in the same group are more similar to each other than to samples in other
    groups, from the ranks of the distances between them. Gives the same R statistic and p-value as
    `vegan::anosim()`. Computes them in parallel C, from one ranking of the distances, without the n × n
    matrices that `anosim()` builds.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `dm` by name when both are named, else in the same order as `dm`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` (and `strata`)
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    pairwise : bool, default False
        Also test each pair of groups: run the same test on just the two groups' samples, for every
        pair, and adjust the pairs' p-values for multiple testing with `p_adjust`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `pairwise=True` (or `split`), how to adjust the pairs' p-values for multiple testing: one
        of `stats::p.adjust.methods` (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`,
        `"BY"`, `"fdr"`, or `"none"`), matched as `stats::p.adjust()` matches them.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `groups`. `None`
        (the default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `anosim`, `test`. Its tables, for `to_frame()`: `"test"`, `"pairwise"`, `"levels"`.

        A list of the same shape as the results of mieco's other permutation tests, with:

        - `statistic`: The ANOSIM statistic, `c(R = ...)`: `vegan::anosim()`'s `statistic`.
        - `p_value`: Permutation p-value, `anosim()`'s `signif`. `NA` without permutations.
        - `z`: How many standard deviations R lies above the mean of the permuted statistics: (R -
          mean(R_(perm))) / sd(R_(perm)), as `summary(vegan::permustats())`. `NA` with fewer than two
          permutations, or when they are all equal.
        - `n_perm`: The number of permutations.
        - `ranks`: A data frame with one row for the pairs of samples in different groups (`"Between"`,
          or `"Between groups"` where a group has that name) and one for each group, with the number of
          `pairs` and their `mean_rank`: the averages behind `summary(anosim(...))`'s quantiles. A group
          of one sample has no pairs and an `NA` mean rank.
        - `pairwise`: With `pairwise=True`, a data frame with one row per pair of groups, named like
          `"a-b"`, and columns `R`, `z`, `n` (the pair's samples), `n_perm`, `p_value`, and
          `p_adjusted`. See **Pairwise comparisons**. Otherwise `None`.
        - `p_adjust`: With `pairwise=True`, the `p_adjust` method used. Otherwise `None`.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `r_perm` is a vector of the R statistics of each permutation, `anosim()`'s `perm`,
        which `plot()` draws with `plot_null()` (see test_plots).

    References
    ----------
    Clarke, K. R. (1993). Non-parametric multivariate analyses of changes in community structure.
    *Australian Journal of Ecology*, 18(1), 117-143. https://doi.org/10.1111/j.1442-9993.1993.tb00438.x

    Warton, D. I., Wright, S. T., & Wang, Y. (2012). Distance-based multivariate analyses confound
    location and dispersion effects. *Methods in Ecology and Evolution*, 3(1), 89-101.
    https://doi.org/10.1111/j.2041-210X.2011.00127.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.anosim(dm, groups="diet", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/anosim.html
    """


@native
def backward_select(
    x: Alpha,
    formula: str,
    data: Metadata,
    statistic: Literal["f", "lrt", "wald"] = "f",
    criterion: Literal["p_value", "aic", "bic"] = "p_value",
    alpha: float = 0.05,
    alpha_random: Union[float, None] = 0.1,
    keep: Union[str, Sequence[str], None] = None,
    reml: bool = True,
    cpus: int = DEFAULT,
) -> Result:
    """Backward Elimination of Model Terms.

    Simplifies the linear or linear mixed model of `alpha_lm()` one term at a time, as
    `lmerTest::step()`: first the random term, by a likelihood ratio test, then the fixed terms,
    dropping the least significant (or the one whose removal lowers the AIC or BIC most) while it is not
    significant, never a term inside an interaction that stays. Each column of `x` (each metric) is
    selected separately. **Read "Why not to trust the final model" below before using it.**

    Parameters
    ----------
    x : Result, one value per sample, or a table with a column per metric
        The alpha diversity values, as `alpha_lm()`'s: a numeric vector with one value per sample, or a
        matrix or data frame with a row per sample and a column per metric.
    formula : str
        The full model, a one-sided formula over the columns of `data` (or the same as a string), as
        `alpha_lm()`'s: terms, interactions (`~ diet * age`), natural splines (`splines::ns(day, 3)`),
        and at most one random term: a random intercept such as `(1 | subject)`, or random slopes such
        as `(day | subject)` or `(day || subject)`.
    data : DataFrame, dict of columns or Dataset
        A data frame of sample metadata, with a row per sample, holding the variables of `formula`.
    statistic : {"f", "lrt", "wald"}, default "f"
        The tests of the fixed terms (with `criterion="p_value"`), as `alpha_lm()`'s with `by="margin"`:
        `"f"` (the default), F-tests, as lmerTest's `drop1()` (Satterthwaite's degrees of freedom with a
        random intercept, Kenward and Roger's with random slopes) and `drop1(test = "F")` of a linear
        model; `"lrt"`, likelihood ratio tests of maximum likelihood fits, as `drop1(test = "Chisq")`;
        `"wald"`, Wald chi-square tests, as `car::Anova()`.
    criterion : {"p_value", "aic", "bic"}, default "p_value"
        How the fixed terms are eliminated.
    alpha : float, default 0.05
        The significance level of the fixed terms (lmerTest's `alpha.fixed`): a term is dropped when its
        p-value is above `alpha`, and kept when it is at most `alpha`. Above 0 and at most 1.
    alpha_random : float, default 0.1
        The significance level of the random term (lmerTest's `alpha.random`): it is removed (random
        slopes: reduced to the random intercept, which is then tested in turn) when the likelihood ratio
        test's p-value is above `alpha_random`, whatever `criterion`. `None`: The random term is kept
        (still tested). Above 0 and at most 1.
    keep : str, or several, default None
        Fixed terms never to drop (lmerTest's `keep`), as they are written in `formula`'s terms, such as
        `["age", "diet:age"]`. `None`: Every fixed term can be dropped.
    reml : bool, default True
        `True` (the default) to fit mixed models by REML, `False` by maximum likelihood, as
        `alpha_lm()`'s `reml` (and its default).
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `backward_select`.

        A data frame with a row per test made, metric by metric, in the order made, and columns:

        - `metric`: The column of `x`.
        - `step`: The round of tests: each term dropped has a round of its own, the random term's rounds
          first; the rows of the last round (the terms that stayed) share its number.
        - `term`: The term tested: the random term (`"(1 | subject)"`, or `"day in (day | subject)"` for
          the slopes), or a fixed term.
        - `df`: Its degrees of freedom.
        - The test's columns, as `alpha_lm()`'s: `f` and `den_df` (`statistic="f"`), `chisq` (`"wald"`),
          `lrt` (twice the log-likelihood ratio: the random term's tests, and `"lrt"`, `"aic"` and
          `"bic"`'s); with `criterion="aic"`, `aic` (the AIC of the model without the term) and
          `delta_aic` (that, less the current model's AIC); with `"bic"`, `bic` and `delta_bic`. A
          column that doesn't apply to a row (such as `f` for the random term) is `NA`.
        - `p_value`: The test's p-value.
        - `dropped`: `True` for the term dropped at that step, `False` for the rows of the last round.

        Attributes:

        - `formula`: The full model.
        - `final_formula`: A list of the selected models' formulas, named by metric (the random term
          included, if it stayed; `~ 1` when every term was dropped).
        - `final`: A list of the selected models' `alpha_lm()` results with `by="onedf"` (t-tests of the
          coefficients; z-tests with `statistic="wald"`, or with random slopes fitted by maximum
          likelihood), named by metric. Their p-values are not valid tests (see below).
        - `stop`: Why each metric's selection stopped, named by metric: `"no term above alpha"`, `"no
          term lowers the criterion"`, `"no terms left"`, or `"only kept terms left"`.
        - `n_samples`: The samples each metric's selection used.
        - `criterion`, `statistic`, `alpha`, `alpha_random`, `keep`, `reml`: As given.

    References
    ----------
    Burnham, K. P., & Anderson, D. R. (2002). *Model Selection and Multimodel Inference: A Practical
    Information-Theoretic Approach* (2nd ed.). Springer, New York. https://doi.org/10.1007/b97636

    Harrell, F. E. (2015). *Regression Modeling Strategies: With Applications to Linear Models, Logistic
    and Ordinal Regression, and Survival Analysis* (2nd ed.). Springer, Cham.
    https://doi.org/10.1007/978-3-319-19425-7

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Mundry, R., & Nunn, C. L. (2009). Stepwise model fitting and statistical inference: turning noise
    into signal pollution. *The American Naturalist*, 173, 119-123. https://doi.org/10.1086/593303

    Whittingham, M. J., Stephens, P. A., Bradbury, R. B., & Freckleton, R. P. (2006). Why do we still
    use stepwise modelling in ecology and behaviour? *Journal of Animal Ecology*, 75, 1182-1189.
    https://doi.org/10.1111/j.1365-2656.2006.01141.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> r = mieco.backward_select(adiv, formula="~ diet + day + ph + age", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/backward_select.html
    """


@native
def composition_power(
    counts: Union[Counts, None] = None,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    pi: Union[Table, None] = None,
    theta: Union[float, None] = None,
    depths: Union[int, Sequence[int], None] = None,
    sizes: Union[int, Matrix, Literal["auto"], Sequence[int]] = "auto",
    n_draws: int = 1000,
    alpha: float = 0.05,
    df: Literal["hmp", "test"] = "hmp",
    margin: Literal[1, 2] = 1,
    conf_level: float = 0.95,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Power and Sample Size for Comparing Mean Compositions.

    How many samples per group does a study need to show that groups differ in their mean taxa
    composition? `composition_power()` simulates studies of read counts from a Dirichlet-multinomial
    distribution for each group, with the mean proportions and overdispersion of a pilot study (or ones
    you give), tests each with the generalized Wald-type statistic of La Rosa et al. (2012), and reports
    the share that reject: the power. It ports the power calculation of the HMP package
    (`MC.Xmcupo.statistics()`), in parallel C.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        The pilot study's counts: a matrix of samples (rows) by taxa, or a sparse matrix, phyloseq,
        rbiom or moxi object, as `dirmult_ttest()` takes (see `margin`). `None`: Or `None`, with `pi`
        and `theta`.
    groups : name of a column of the metadata, or one value per sample, default None
        The pilot's groups: a vector with one value per sample, or the name of a column of `data`.
        `None`: Needed with `counts`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata, holding the column named in `groups`. `None`: No metadata: variables are given
        as values, one per sample, not as column names.
    pi : DataFrame or array, default None
        Instead of `counts`: each group's mean proportions, a matrix with one row per group (row names
        are the groups' names) and one column per taxon. `None`: Estimated from `counts`.
    theta : float, default None
        With `pi`: each group's overdispersion, between 0 (a multinomial: no more variation between
        samples than sampling gives) and 1. `None`: Estimated from `counts`. At least 0 and at most 1.
    depths : int, or several, default None
        The number of reads of each simulated sample. `None`: With `counts`: each group's depths in the
        pilot (needed with `pi`). At least 1.
    sizes : int or Result or array or "auto", or several, default "auto"
        The study sizes to evaluate: the number of samples in each group (a vector), or a matrix with
        one column per group for unequal designs. `"auto"` (the default), with `counts`, uses 10 evenly
        spaced whole numbers from 2 to twice the largest pilot group, and says which (see
        mieco_conditions); `None` is the same. At least 1 and at most 1e+06.
    n_draws : int, default 1000
        The number of studies simulated at each size. At least 1 and at most 1e+06.
    alpha : float, default 0.05
        The significance level of each simulated study's test. Above 0 and below 1.
    df : {"hmp", "test"}, default "hmp"
        The degrees of freedom of the χ^2 critical value: `"hmp"` (the default): K(J - 1), for K groups
        and J taxa, as HMP's `MC.Xmcupo.statistics()` uses.
    margin : {1, 2}, default 1
        When `counts` is a matrix: `1` if samples are rows (the default), `2` if samples are columns.
    conf_level : float, default 0.95
        The confidence level of the interval around each power estimate. Above 0 and below 1.
    seed : int, default 0
        An integer seed for the simulation.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `power`.

        A data frame, a mieco result of kind `power` (its plot: power_plots), with one row per study
        size: `size` (or one `n_<group>` column per group, for unequal sizes), `n_total`, `power` (the
        share of studies whose statistic exceeds the critical value), and Wilson's interval `lower`,
        `upper`.

        Attributes: `method` (`"composition_power"`); `alpha`, `n_draws`, `df` (the degrees of freedom
        used) and `conf_level`; the parameters simulated, `pi` (groups by taxa) and `theta`; and with
        `counts`, the pilot's own `statistic` (its X_(mcupo)) and `phi` (HMP's modified Cramér's φ, the
        pilot's effect size, from 0 to 1).

    References
    ----------
    La Rosa, P. S., Brooks, J. P., Deych, E., Boone, E. L., Edwards, D. J., Wang, Q., Sodergren, E.,
    Weinstock, G., & Shannon, W. D. (2012). Hypothesis testing and power calculations for
    taxonomic-based human microbiome data. *PLoS ONE*, 7, e52078.
    https://doi.org/10.1371/journal.pone.0052078

    Weir, B. S., & Hill, W. G. (2002). Estimating F-statistics. *Annual Review of Genetics*, 36,
    721-750. https://doi.org/10.1146/annurev.genet.36.050802.090940

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.composition_power(study, groups="diet", sizes=[5, 10], n_draws=50)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/composition_power.html
    """


@native
def dist_test(
    dm: Distances,
    test: str,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    given: Union[Columns, None] = None,
    formula: Union[str, None] = None,
    split: Union[Samples, None] = None,
    **kwargs: Any,
) -> Result:
    """Distance Test Wrapper Function.

    Runs any of mieco's statistical tests of a distance matrix by name, as `dist_ord()` does for
    ordination methods: does one variable, such as treatment groups, explain the differences between
    samples?

    Parameters
    ----------
    dm : Result or square array
        The distances to test: a `dist` object such as from `beta_div()`, or a symmetric matrix of
        distances.
    test : {"anosim", "mantel", "mantel_partial", "mirkat", "mrpp", "permanova", "permdisp"}
        The name of a test: `"anosim"`, `"mantel"`, `"mantel_partial"`, `"mirkat"`, `"mrpp"`,
        `"permanova"`, or `"permdisp"`.
    groups : name of a column of the metadata, or one value per sample, default None
        The variable to test: a vector with one value per sample, matched to the samples in `dm` by name
        when both are named, else in the same order as `dm`. `None`: No groups.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups`, `given` (and
        `strata`) as columns. `None`: No metadata: variables are given as values, one per sample, not as
        column names.
    given : str or list of str, default None
        What to adjust for, for the methods whose design is `"model"`: column names of `data`. `None`:
        Nothing adjusted for.
    **kwargs
        Further arguments for the method's function, such as `permutations`, `strata`, `seed`, or
        `cpus`, which every method takes, or a method's own, such as `weights` for `mrpp()` or `method`
        (the correlation) for `mantel()`.
    formula : str, default None
        Instead of `groups` and `given`, a model for `permanova()` with interactions or transformed
        variables, such as `~ treatment * site`; or instead of `given`, `mirkat()`'s covariates. `None`:
        Not given: the model is `groups`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`; `split_adjust`, in `...`, says how the p-values are
        adjusted. `None` (the default) for one analysis of all the samples.

    Returns
    -------
    Result
        Of kind `permanova`, `test`. Its tables, for `to_frame()`: `"test"`, `"table"`, `"pairwise"`,
        `"kernels"`, `"levels"`.

        The method's result: a mieco result of kind `test` after its own kind (such as `["mrpp",
        "test"]`; see mieco_kinds), a list whose first fields are `statistic`, `p_value`, `z`, and
        `n_perm`. `to_frame()` turns it into one row with the same columns for every method, so results
        can be `rbind()`-ed. `dist_test(dm, "mrpp", groups, data, ...)` is the same as `mrpp(dm, groups,
        data, ...)`: its history (`x.attrs[".mieco"]$history`) records the method's call, not
        `dist_test()`'s. Its plots are described on test_plots.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.dist_test(dm, test="permanova", groups="diet", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_test.html
    """


@native
def distance_decay(
    dm: Distances,
    space: Union[Columns, Distances, Table, Values],
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    model: Literal["linear", "exponential", "power"] = "linear",
    fit: Literal["ols", "glm"] = "ols",
    log_space: bool = False,
    similarity: bool = True,
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    compare: bool = True,
    n_draws: int = 1000,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Distance Decay of Similarity.

    How fast does community similarity fall as samples get farther apart? Fits the distance-decay
    relationship (DDR; Nekola & White 1999) to the pairs of samples: similarity (1 - d) against
    geographic, temporal or environmental distance, as a straight line or an exponential or power-law
    curve. Gives each fit's slope (the rate of decay), its permutation test (a Mantel test), the halving
    distance, and comparisons of the slopes of groups of samples (habitats, seasons) by a site-block
    bootstrap, as betapart's `decay.model()` and `zdep()` do.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object of community dissimilarities, such as from `beta_div()` or `bray()`, or a
        symmetric numeric matrix of them.
    space : str or list of str or Result or square array or DataFrame or array or array
        The samples' positions, whose distances are the x axis: Distances: a `dist` object (such as
        great-circle distances from `geo_dist()`) or a square symmetric matrix with a zero diagonal.
    groups : name of a column of the metadata, or one value per sample, default None
        Fit each group of samples apart, from the pairs within the group (pairs of samples in different
        groups are left out), and compare the groups' slopes. `None`: One fit of every pair of samples.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `space`, `groups`
        and `strata` can name. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    model : {"linear", "exponential", "power"}, default "linear"
        The shape of the decay, with S the similarity (or dissimilarity, with `similarity=False`) and x
        the distance: `"linear"`: S = a + b x, the most common in microbial studies, often with
        `log_space=True` (x = log_10 distance).
    fit : {"ols", "glm"}, default "ols"
        How the exponential and power models are fitted: `"ols"`: least squares on ln S, as Nekola &
        White (1999) and most papers.
    log_space : bool, default False
        `True` to use the base-10 logarithm of the distances as x, with `model="linear"`.
    similarity : bool, default True
        `True` to fit the similarities, 1 - d, as Nekola & White (1999) do; `False` to fit the
        dissimilarities `dm` as they are (an increase of dissimilarity with distance), with
        `model="linear"` only.
    permutations : int or Result or array, default 999
        The number of permutations for each fit's test. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    compare : bool, default True
        `True` to compare the slopes of every pair of groups, when there are two groups or more, by a
        site-block bootstrap with `n_draws` draws.
    n_draws : int, default 1000
        The number of bootstrap draws for comparing the slopes. At least 2 and at most 1e+07.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        How to adjust the comparisons' p-values for multiple testing: one of `stats::p.adjust.methods`
        (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"`, or `"none"`).
    seed : int, default 0
        An integer seed for the permutations and bootstrap draws.
    split : name of a column of the metadata, or one value per sample, default None
        To fit the decay separately within each level of a column of `data` (each body site, say), on
        that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `distance_decay`. Its tables, for `to_frame()`: `"fits"`, `"comparisons"`, `"pairs"`,
        `"levels"`.

        A data frame with one row per fit (per group, or one row without `groups`):

        - `group`: The group (`NA` without `groups`).
        - `n_samples`: The group's samples.
        - `n_pairs`: The pairs of samples fitted, n(n - 1)/2.
        - `intercept`, `slope`: The fit's a and b, on the scale of `model`: lnS for the exponential and
          power models, so that e^a is the similarity at distance 0 (or 1 for the power model),
          betapart's `first.parameter`, and b its `second.parameter`. The slope is `NA` when there are
          fewer than 2 pairs (a group of 2 samples has one), or the distances are all the same.
        - `p_value`: The slope's two-sided permutation p-value. `NA` for fewer than 3 samples, or
          `permutations=0`.
        - `r_squared`: R² of the pairs' regression (on the scale of lnS for the exponential and power
          models fitted by least squares); for `fit="glm"`, betapart's pseudo-R², 1 - RSS / TSS on the
          similarities.
        - `slope_se`: The bootstrap standard error of the slope, from the comparison's draws; `NA` when
          no comparison was made.
        - `halving_distance`: For the exponential model, the distance over which similarity halves, -ln2
          / b, when the slope is negative; otherwise `NA`.

        Attributes: `model`, `fit`, `log_space`, `similarity`, `units` (the distances' units, such as
        `geo_dist()`'s `"km"`, when `space` is a distance matrix that records them; the slope is per
        unit, and the halving distance in units), `n_perm`, `permutation` (`"free"`, `"within strata"`,
        or `"supplied matrix"`), `n_draws` and `p_adjust`; `comparisons`, a data frame with a row per
        pair of groups (`group1`, `group2`, `slope_diff`, the difference of their slopes, `z`, `p_value`
        and `p_adjusted`), or `None` when there was no comparison; and `pairs`, the pairs fitted, for
        the plot. `to_frame()` gives the fits, and with `part="comparisons"` or `part="pairs"` the
        comparisons or the pairs (`item1`, `item2`, `group`, `distance`, and `similarity` or
        `dissimilarity`). `plot()` draws the pairs and the fitted curves with `plot_scatter()` (see
        distance_decay_plots).

    References
    ----------
    Nekola, J. C., & White, P. S. (1999). The distance decay of similarity in biogeography and ecology.
    *Journal of Biogeography*, 26, 867-878. https://doi.org/10.1046/j.1365-2699.1999.00305.x

    Martiny, J. B. H., Eisen, J. A., Penn, K., Allison, S. D., & Horner-Devine, M. C. (2011). Drivers of
    bacterial beta-diversity depend on spatial scale. *PNAS*, 108, 7850-7854.
    https://doi.org/10.1073/pnas.1016308108

    Gómez-Rodríguez, C., & Baselga, A. (2018). Variation among European beetle taxa in patterns of
    distance decay of similarity suggests a major role of dispersal processes. *Ecography*, 41,
    1825-1834. https://doi.org/10.1111/ecog.03693

    Martínez-Santalla, S., Martín-Devasa, R., Gómez-Rodríguez, C., Crujeiras, R. M., & Baselga, A.
    (2022). Assessing the nonlinear decay of community similarity: permutation and site-block resampling
    significance tests. *Journal of Biogeography*, 49, 968-978. https://doi.org/10.1111/jbi.14351

    Martín-Devasa, R., Martínez-Santalla, S., Gómez-Rodríguez, C., Crujeiras, R. M., & Baselga, A.
    (2022). Comparing distance-decay parameters: a novel test under pairwise dependence. *Ecological
    Informatics*, 72, 101894. https://doi.org/10.1016/j.ecoinf.2022.101894

    Baselga, A., & Orme, C. D. L. (2012). betapart: an R package for the study of beta diversity.
    *Methods in Ecology and Evolution*, 3, 808-812. https://doi.org/10.1111/j.2041-210X.2012.00224.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.distance_decay(dm, space=["ph", "age"], data=study, permutations=99, n_draws=19)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/distance_decay.html
    """


@native
def list_alpha_tests(
    val: Literal["data.frame", "list", "func", "id", "name", "design", "groups"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
    groups: Union[Literal["categorical", "numeric"], None] = None,
) -> Result:
    """Find and Browse Alpha Diversity Tests.

    Programmatic access to the list of tests of alpha diversity values that `alpha_test()` runs, and
    their associated functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name", "design", "groups"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.
    groups : {"categorical", "numeric"}, default None
        Filter by the kind of variable the test takes: `"categorical"` or `"numeric"`. `None`: Default:
        `None` (no filtering).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_alpha_test()`**

        A `list` with the following elements.

        - `name` : Test name, e.g. `"Kruskal-Wallis Test"`
        - `id` : Test ID - also the name of the function, e.g. `"alpha_kruskal"`
        - `design` : `"groups"` (one variable, given as `groups`) or `"model"` (a model: `groups` and
          `given`, or `formula`)
        - `groups` : The kinds of variable the test takes, e.g. `"categorical"`, or `"categorical
          numeric"`.
        - `func` : The function for this test, e.g. `mieco::alpha_kruskal`
        - `params` : Formal args for `func`, e.g. `["x", "groups", "data", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_alpha_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_alpha_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of test IDs.
        - `val="name"` : A character vector of test names.
        - `val="design"` : A character vector of each test's design.
        - `val="groups"` : A character vector of the kinds of variable each test takes.

        If `nm` is set, then the names of the vector or list will be the test ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_alpha_tests()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_tests.html
    """


@native
def list_dist_tests(
    val: Literal["data.frame", "list", "func", "id", "name", "design", "groups"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
    groups: Union[Literal["categorical", "numeric"], None] = None,
) -> Result:
    """Find and Browse Distance Tests.

    Programmatic access to the list of available statistical tests of a distance matrix, and their
    associated functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name", "design", "groups"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.
    groups : {"categorical", "numeric"}, default None
        Filter by the kind of variable the test takes: `"categorical"` or `"numeric"`. `None`: Default:
        `None` (no filtering).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_dist_test()`**

        A `list` with the following elements.

        - `name` : Test name, e.g. `"Multi-Response Permutation Procedure"`
        - `id` : Test ID - also the name of the function, e.g. `"mrpp"`
        - `design` : `"groups"` (one variable, as `groups`) or `"model"` (also takes `given`); see
          `dist_test()`
        - `groups` : The kinds of variable the test takes, e.g. `"categorical"`, or `"categorical
          numeric"`.
        - `func` : The function for this test, e.g. `mieco::mrpp`
        - `params` : Formal args for `func`, e.g. `["dm", "groups", "data", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_dist_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_dist_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of test IDs.
        - `val="name"` : A character vector of test names.
        - `val="groups"` : A character vector of the kinds of variable each test takes.

        If `nm` is set, then the names of the vector or list will be the test ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_dist_tests()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_tests.html
    """


@native
def mantel(
    dm: Distances,
    y: Union[Columns, Distances],
    data: Union[Metadata, None] = None,
    method: Literal["pearson", "spearman", "kendall"] = "pearson",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    alternative: Literal["two.sided", "less", "greater"] = "greater",
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Mantel Test.

    Tests whether two distance matrices are correlated: for instance, whether samples with more
    different communities are also further apart, or more different in pH. Gives the same statistic as
    `vegan::mantel()` (Pearson, Spearman, or Kendall correlation), with permutation p-values. Computes
    them in parallel C, straight from the distances, without the n × n matrices that `mantel()` builds
    for every permutation. `mantel_partial()` removes the effect of a third distance matrix.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    y : str or list of str or Result or square array
        The distances to correlate with `dm`: a `dist` object or a symmetric numeric matrix, like `dm`,
        matched to `dm`'s samples by name when both have names, otherwise in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `y` and `strata`
        can name. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    method : {"pearson", "spearman", "kendall"}, default "pearson"
        The correlation coefficient: `"pearson"`, `"spearman"`, or `"kendall"` (tau-b), as in
        `stats::cor()`.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    alternative : {"two.sided", "less", "greater"}, default "greater"
        Which correlations count as more extreme than the observed one: `"greater"` (more positive, as
        in `vegan::mantel()`), `"less"` (more negative), or `"two.sided"` (larger in absolute value).
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`, how to adjust the levels' p-values: any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `y`. `None` (the
        default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mantel`, `test`. Its tables, for `to_frame()`: `"test"`, `"levels"`.

        A list with:

        - `statistic`: The Mantel statistic, `c(r = ...)`: the correlation of `dm` and `y`.
          `vegan::mantel()`'s `statistic`.
        - `p_value`: The permutation p-value.
        - `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
        - `n_perm`: The number of permutations.
        - `method`: The correlation coefficient: `"pearson"`, `"spearman"`, or `"kendall"`.
        - `alternative`: `"greater"`, `"less"`, or `"two.sided"`.
        - `partial`: `False` (it is `True` from `mantel_partial()`).
        - `n`: The number of samples.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `r_perm` is a vector of the statistics of the permutations, as `vegan::mantel()`'s
        `perm`. `to_frame()` gives the main results as one row, and `plot()` draws `plot_null()` (see
        test_plots).

    References
    ----------
    Knight, W. R. (1966). A computer method for calculating Kendall's tau with ungrouped data. *Journal
    of the American Statistical Association*, 61(314), 436-439.
    https://doi.org/10.1080/01621459.1966.10480879

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.), section 10.5. Elsevier.

    Mantel, N. (1967). The detection of disease clustering and a generalized regression approach.
    *Cancer Research*, 27(2), 209-220.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mantel(dm, y="ph", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mantel.html
    """


@native
def mantel_correlogram(
    dm: Distances,
    y: Union[Columns, Distances, Table],
    data: Union[Metadata, None] = None,
    breaks: Union[float, Sequence[float], None] = None,
    n_classes: Union[int, Literal["auto"]] = "auto",
    cutoff: bool = True,
    method: Literal["pearson", "spearman", "kendall"] = "pearson",
    permutations: Union[int, Matrix] = 999,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none", "sidak"] = "holm",
    progressive: bool = True,
    strata: Union[Samples, None] = None,
    alternative: Literal["sign", "greater", "less", "two.sided"] = "sign",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = DEFAULT,
    cpus: int = DEFAULT,
) -> Result:
    """Mantel Correlogram.

    How does community similarity change with distance? Splits the distances between samples
    (geographic, or any other) into classes, and for each class runs a Mantel test of `dm` against a
    matrix marking the pairs of samples in that class. Gives the same classes, statistics, and p-values
    as `vegan::mantel.correlog()`, computing every class's test in one pass of parallel C per
    permutation.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    y : str or list of str or Result or square array or DataFrame or array
        The distances to split into classes: a `dist` object or a symmetric numeric matrix, matched to
        `dm`'s samples by name when both have names, otherwise in the same order; or the samples'
        coordinates, a numeric matrix or data frame with one row per sample (matched by row name, else
        in the same order), whose Euclidean distances are used, as `vegan::mantel.correlog()`'s `XY` (a
        square, symmetric matrix with a zero diagonal is taken as distances); or numeric values, one per
        sample, whose absolute differences are used.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `y` and `strata`
        can name. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    breaks : float, or several, default None
        The boundaries of the distance classes: an increasing numeric vector, `n_classes + 1` values
        from the start of the first class to the end of the last. `None`: for `n_classes` classes of
        equal width from the smallest distance in `y` to the largest.
    n_classes : int or "auto", default "auto"
        The number of classes of equal width, when `breaks` isn't given. `"auto"` (the default) uses
        Sturges' rule, ⌈ log_2 N + 1 ⌉ for N pairs of samples, as `vegan::mantel.correlog()` does, and
        says which (see mieco_conditions); `None` is the same. At least 1 and at most 1e+06.
    cutoff : bool, default True
        `True` to test, in the second half of the classes, only the classes whose pairs include every
        sample, as `vegan::mantel.correlog()` does; `False` to test every class.
    method : {"pearson", "spearman", "kendall"}, default "pearson"
        The correlation coefficient: `"pearson"`, `"spearman"`, or `"kendall"` (tau-b), as in
        `stats::cor()`.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none", "sidak"}, default "holm"
        How to adjust the classes' p-values for multiple testing: any method of `stats::p.adjust()`
        (`"none"` for no adjustment), or `"sidak"`.
    progressive : bool, default True
        `True` for a progressive adjustment, as `vegan::mantel.correlog()` does by default (Legendre &
        Legendre 2012): the first tested class's p-value is not adjusted, and the k-th's is adjusted
        together with those of the k - 1 tested classes before it, at shorter distances.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    alternative : {"sign", "greater", "less", "two.sided"}, default "sign"
        Which correlations count as more extreme than each class's observed one: `"sign"`, in the
        direction of its sign (more positive when it is positive, more negative otherwise), as in
        `vegan::mantel.correlog()`; `"greater"` (more positive); `"less"` (more negative); or
        `"two.sided"` (larger in absolute value).
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To draw the correlogram separately within each level of a column of `data` (each body site,
        say), on that level's samples alone: its name, or one value per sample. `None` (the default) for
        one analysis of all the samples.
    split_adjust : {"all", "level"}, optional
        With `split`, and `progressive=False`: `"all"` (the default) adjusts the p-values by `p_adjust`
        over the classes of all the levels together, `"level"` within each level.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mantel_correlogram`. Its tables, for `to_frame()`: `"classes"`, `"levels"`.

        A data frame with one row per distance class, in order of distance:

        - `class_from`, `class_to`: The class's boundaries. A class holds the pairs whose distance in
          `y` is greater than `class_from` and at most `class_to`; the first class also holds those
          equal to its `class_from`.
        - `class_mid`: The class's midpoint, `vegan::mantel.correlog()`'s `class.index`.
        - `n_pairs`: The number of pairs of samples in the class. `vegan::mantel.correlog()`'s `n.dist`
          is twice this: it counts each pair twice, as in a full distance matrix.
        - `r`: The Mantel statistic, the correlation of `dm` with a matrix that is 0 for the pairs in
          the class and 1 for the others. It is positive when samples in the class are more similar than
          other pairs (positive autocorrelation). `NA` for a class that isn't tested.
        - `p_value`: Its permutation p-value.
        - `p_adjusted`: `p_value` adjusted for multiple testing, with `p_adjust` and `progressive`.

        A class is tested when it has at least one pair of samples, but not every pair; with
        `cutoff=True`, the classes after the first half (after class lfloorK/2 rfloor of K) are tested
        only when their pairs include every sample.

        Attributes: `breaks` (the classes' boundaries), `method`, `alternative`, `p_adjust`,
        `progressive`, `n_perm`, `permutation` (`"free"`, `"within strata"`, or `"supplied matrix"`),
        and `r_perm`, a matrix of the permutations' statistics, one row per class (`NA` for classes that
        aren't tested). `plot()` draws the correlogram with `plot_correlogram()` (see
        mantel_correlogram_plots).

    References
    ----------
    Borcard, D., & Legendre, P. (2012). Is the Mantel correlogram powerful enough to be useful in
    ecological analysis? A simulation study. *Ecology*, 93(6), 1473-1481.
    https://doi.org/10.1890/11-1737.1

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.), section 13.1. Elsevier.

    Oden, N. L., & Sokal, R. R. (1986). Directional autocorrelation: an extension of spatial
    correlograms to two dimensions. *Systematic Zoology*, 35(4), 608-617.
    https://doi.org/10.2307/2413124

    Sokal, R. R. (1986). Spatial data analysis and historical processes. In E. Diday et al. (Eds.),
    *Data analysis and informatics IV* (pp. 29-43). North-Holland.

    Sturges, H. A. (1926). The choice of a class interval. *Journal of the American Statistical
    Association*, 21(153), 65-66. https://doi.org/10.1080/01621459.1926.10502161

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mantel_correlogram(dm, y="ph", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mantel_correlogram.html
    """


@native
def mantel_partial(
    dm: Distances,
    y: Union[Columns, Distances],
    given: Union[Columns, Distances],
    data: Union[Metadata, None] = None,
    method: Literal["pearson", "spearman", "kendall"] = "pearson",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    alternative: Literal["two.sided", "less", "greater"] = "greater",
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Partial Mantel Test.

    Tests whether two distance matrices are correlated after removing the effect of a third: for
    instance, whether samples with more different communities are also more different in pH, beyond what
    geographic distance between them explains. Gives the same statistic as `vegan::mantel.partial()`
    (Pearson, Spearman, or Kendall partial correlation), with permutation p-values, computed in parallel
    C straight from the distances. `mantel()` is the simple Mantel test.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    y : str or list of str or Result or square array
        The distances to correlate with `dm`: a `dist` object or a symmetric numeric matrix, like `dm`,
        matched to `dm`'s samples by name when both have names, otherwise in the same order.
    given : str or list of str or Result or square array
        The distances whose effect is removed from the correlation of `dm` and `y`, as
        `vegan::mantel.partial()`'s `zdis`: such as geographic distances between the samples.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `y`, `given`, and
        `strata` can name. `None`: No metadata: variables are given as values, one per sample, not as
        column names.
    method : {"pearson", "spearman", "kendall"}, default "pearson"
        The correlation coefficient: `"pearson"`, `"spearman"`, or `"kendall"` (tau-b), as in
        `stats::cor()`.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    alternative : {"two.sided", "less", "greater"}, default "greater"
        Which correlations count as more extreme than the observed one: `"greater"` (more positive, as
        in `vegan::mantel()`), `"less"` (more negative), or `"two.sided"` (larger in absolute value).
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`, how to adjust the levels' p-values: any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `y`. `None` (the
        default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mantel`, `test`. Its tables, for `to_frame()`: `"test"`, `"levels"`.

        As from `mantel()`: a list with:

        - `statistic`: The partial Mantel statistic, `c(r = ...)`: the partial correlation of `dm` and
          `y` given `given`. `vegan::mantel.partial()`'s `statistic`.
        - `p_value`: The permutation p-value.
        - `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.
        - `n_perm`: The number of permutations.
        - `method`: The correlation coefficient: `"pearson"`, `"spearman"`, or `"kendall"`.
        - `alternative`: `"greater"`, `"less"`, or `"two.sided"`.
        - `partial`: `True`.
        - `n`: The number of samples.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `r_perm` is a vector of the statistics of the permutations, as
        `vegan::mantel.partial()`'s `perm`. `to_frame()` gives the main results as one row, with
        `test="mantel_partial"`.

    References
    ----------
    Guillot, G., & Rousset, F. (2013). Dismantling the Mantel tests. *Methods in Ecology and Evolution*,
    4(4), 336-344. https://doi.org/10.1111/2041-210x.12018

    Legendre, P., & Fortin, M.-J. (2010). Comparison of the Mantel test and alternative approaches for
    detecting complex multivariate relationships in the spatial analysis of genetic data. *Molecular
    Ecology Resources*, 10(5), 831-844. https://doi.org/10.1111/j.1755-0998.2010.02866.x

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.), section 10.5. Elsevier.

    Smouse, P. E., Long, J. C., & Sokal, R. R. (1986). Multiple regression and correlation extensions of
    the Mantel test of matrix correspondence. *Systematic Zoology*, 35(4), 627-632.
    https://doi.org/10.2307/2413122

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mantel_partial(dm, y="ph", given="age", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mantel_partial.html
    """


@native
def mantel_regression(
    dm: Distances,
    data: Union[Metadata, None] = None,
    formula: Union[str, None] = None,
    method: Literal["pearson", "spearman"] = "pearson",
    permutations: Union[int, Matrix] = 999,
    backward: bool = False,
    alpha: float = 0.05,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
    **kwargs: Any,
) -> Result:
    """Multiple Regression on Distance Matrices.

    Regresses one distance matrix on several others: for instance, how much of the differences in
    community composition between samples is explained by their geographic distances and by their
    differences in pH and temperature, and which of these matter once the others are accounted for. This
    is multiple regression on distance matrices (MRM), the multiple-regression extension of the
    `mantel()` test. It gives the same coefficients, R², F, and permutation p-values as
    `ecodist::MRM()`, computed in parallel C straight from the distances.

    Parameters
    ----------
    dm : Result or square array
        The response: a `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric
        matrix of distances.
    **kwargs
        Explanatory distances, each one term of the model, named as the term is to be called in the
        results (unnamed ones are called by what was written): such as `geo=dist(xy)`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, whose columns `formula`, `...`, and
        `strata` can name. `None`: No metadata: variables are given as values, one per sample, not as
        column names.
    formula : str, default None
        A one-sided formula naming variables in `data`, each one term of the model, such as `~ ph + temp
        + cbind(lat, lon)`. `None`: Not given: the model is `groups`.
    method : {"pearson", "spearman"}, default "pearson"
        `"pearson"`, for ordinary least squares regression of the distances, or `"spearman"`, for the
        same regression of their ranks: `ecodist::MRM()`'s `mrank=False` and `mrank=True`.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    backward : bool, default False
        Whether to simplify the model by backward elimination (Lichstein 2007): remove the least
        significant term, refit, and repeat until every term left has a p-value of at most `alpha`.
    alpha : float, default 0.05
        With `backward=True`, the significance level a term's p-value must reach to stay in the model.
        At least 0 and at most 1.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mantel_regression`.

        A list with:

        - `coefficients`: A data frame with one row for the intercept and one per term, and columns: -
          `term`: `"(Intercept)"`, then the terms' names. - `estimate`: The regression coefficient, in
          units of `dm`'s distances per unit of the term's distances (of their ranks, for `"spearman"`).
          `ecodist::MRM()`'s `coef`. - `std_estimate`: The standardized coefficient, `estimate *
          sd(term) / sd(dm)` over the pairs, which can be compared between terms in different units.
          `NA` for the intercept. - `t`: The pseudo-t statistic, `estimate / se(estimate)`. - `p_value`:
          The permutation p-value of `t`, two-sided. `ecodist::MRM()`'s `pval`.
        - `r_squared`: R², the proportion of the variance of `dm`'s distances that the terms explain.
        - `F`: The F statistic of the whole model.
        - `p_value`: The permutation p-value of the whole model (of F, and equally of R²).
        - `df`: The degrees of freedom of F: the number of terms, and the number of pairs less the
          number of terms less 1. They are not those of the test, which is by permutation: the pairs
          aren't independent.
        - `n_perm`: The number of permutations.
        - `method`: `"pearson"` or `"spearman"`.
        - `n`: The number of samples.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        With `backward=True`, these describe the final model, and there are also:

        - `alpha`: The significance level.
        - `elimination`: A data frame with one row per term removed, in order (no rows if none was):
          `step`, `term`, its `t` and `p_value` in the model it was removed from, and that model's R²
          (`r_squared_before`) and the next one's (`r_squared_after`).

        Attribute `f_perm` is a vector of the F statistics of the permutations, and attribute `t_perm` a
        matrix of their pseudo-t statistics, one row per permutation and one column per coefficient.
        `to_frame()` gives `coefficients`, and `plot()` draws the standardized coefficients with
        `plot_dotchart()` (see mantel_regression_plots).

    References
    ----------
    Legendre, P., Lapointe, F.-J., & Casgrain, P. (1994). Modeling brain evolution from behavior: a
    permutational regression approach. *Evolution*, 48(5), 1487-1499.
    https://doi.org/10.1111/j.1558-5646.1994.tb02191.x

    Lichstein, J. W. (2007). Multiple regression on distance matrices: a multivariate spatial analysis
    tool. *Plant Ecology*, 188(2), 117-131. https://doi.org/10.1007/s11258-006-9126-3

    Smouse, P. E., Long, J. C., & Sokal, R. R. (1986). Multiple regression and correlation extensions of
    the Mantel test of matrix correspondence. *Systematic Zoology*, 35(4), 627-632.
    https://doi.org/10.2307/2413122

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mantel_regression(dm, data=study, formula="~ ph + age", permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mantel_regression.html
    """


@native
def match_alpha_test(
    test: str,
) -> Result:
    """Find and Browse Alpha Diversity Tests.

    Programmatic access to the list of tests of alpha diversity values that `alpha_test()` runs, and
    their associated functions.

    Parameters
    ----------
    test : str
        The name of a test to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_alpha_test()`**

        A `list` with the following elements.

        - `name` : Test name, e.g. `"Kruskal-Wallis Test"`
        - `id` : Test ID - also the name of the function, e.g. `"alpha_kruskal"`
        - `design` : `"groups"` (one variable, given as `groups`) or `"model"` (a model: `groups` and
          `given`, or `formula`)
        - `groups` : The kinds of variable the test takes, e.g. `"categorical"`, or `"categorical
          numeric"`.
        - `func` : The function for this test, e.g. `mieco::alpha_kruskal`
        - `params` : Formal args for `func`, e.g. `["x", "groups", "data", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_alpha_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_alpha_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of test IDs.
        - `val="name"` : A character vector of test names.
        - `val="design"` : A character vector of each test's design.
        - `val="groups"` : A character vector of the kinds of variable each test takes.

        If `nm` is set, then the names of the vector or list will be the test ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_alpha_test("Kruskal-Wallis")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/alpha_tests.html
    """


@native
def match_dist_test(
    test: str,
    groups: Union[Literal["categorical", "numeric"], None] = None,
) -> Result:
    """Find and Browse Distance Tests.

    Programmatic access to the list of available statistical tests of a distance matrix, and their
    associated functions.

    Parameters
    ----------
    test : str
        The name of a test to search for.
    groups : {"categorical", "numeric"}, default None
        Filter by the kind of variable the test takes: `"categorical"` or `"numeric"`. `None`: Default:
        `None` (no filtering).

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_dist_test()`**

        A `list` with the following elements.

        - `name` : Test name, e.g. `"Multi-Response Permutation Procedure"`
        - `id` : Test ID - also the name of the function, e.g. `"mrpp"`
        - `design` : `"groups"` (one variable, as `groups`) or `"model"` (also takes `given`); see
          `dist_test()`
        - `groups` : The kinds of variable the test takes, e.g. `"categorical"`, or `"categorical
          numeric"`.
        - `func` : The function for this test, e.g. `mieco::mrpp`
        - `params` : Formal args for `func`, e.g. `["dm", "groups", "data", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_dist_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_dist_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of test IDs.
        - `val="name"` : A character vector of test names.
        - `val="groups"` : A character vector of the kinds of variable each test takes.

        If `nm` is set, then the names of the vector or list will be the test ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_dist_test("adonis2")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dist_tests.html
    """


@native
def mirkat(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    formula: Union[str, None] = None,
    p_method: Literal["davies", "liu", "moment", "permutation"] = "davies",
    omnibus: Literal["permutation", "cauchy"] = "permutation",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Microbiome Regression-based Kernel Association Test (MiRKAT).

    Tests whether overall community composition is associated with an outcome, continuous or binary,
    adjusting for covariates (Zhao et al. 2015). Each distance matrix becomes a kernel, and the test
    asks whether samples with similar communities have similar outcomes beyond what the covariates
    explain. Several distance matrices (UniFrac variants and Bray-Curtis, say) can be tested at once,
    with an omnibus p-value. Gives the same p-values as `MiRKAT::MiRKAT()`.

    Parameters
    ----------
    dm : Result or square array
        The distances: a `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric
        matrix of distances.
    groups : name of a column of the metadata, or one value per sample
        The outcome: with `data`, the name of one of its columns, or a vector with one value per row of
        `data`; without `data`, a vector with one value per sample, matched to the samples by name when
        it has names, otherwise in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, whose columns `groups`,
        `formula`, and `strata` can name. `None`: No metadata: variables are given as values, one per
        sample, not as column names.
    formula : str, default None
        Covariates to adjust for: a one-sided formula of columns of `data`, such as `~ age + sex`.
        `None`: Default: `None` (no covariates; the null model has only an intercept).
    p_method : {"davies", "liu", "moment", "permutation"}, default "davies"
        How each kernel's p-value is computed: `"davies"` (the exact small-sample test, MiRKAT's
        default), `"liu"` (Liu, Tang & Zhang's (2009) approximation to the asymptotic test), `"moment"`
        (MiRKAT's moment-matching approximation), or `"permutation"`.
    omnibus : {"permutation", "cauchy"}, default "permutation"
        With several distance matrices, how their p-values are combined: `"permutation"` (the minimum
        p-value, calibrated by permuting the residuals) or `"cauchy"` (the Cauchy combination test,
        which needs no permutations).
    permutations : int or Result or array, default 999
        The number of permutations, for `p_method="permutation"` and for the permutation omnibus test.
        At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `split`, how to adjust the levels' p-values: any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `groups`. `None`
        (the default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mirkat`, `test`. Its tables, for `to_frame()`: `"test"`, `"kernels"`, `"levels"`.

        A list with:

        - `statistic`: For one distance matrix, the kernel score statistic `c(Q = ...)`: Q = r^topK r /
          hatσ² for a continuous outcome and Q = r^topK r for a binary one. For several, the omnibus
          statistic: `c(min_p = ...)`, the smallest of the kernels' permutation p-values
          (`omnibus="permutation"`), or `c(cauchy = ...)`, the Cauchy combination statistic.
        - `p_value`: The p-value; for several distance matrices, the omnibus p-value.
        - `z`: For `p_method="permutation"` and one distance matrix, the standardized effect size `(Q -
          mean(q_perm)) / sd(q_perm)`; else `NA`.
        - `n_perm`: The number of permutations (0 if none were needed).
        - `outcome`: `"continuous"` or `"binary"`, as inferred from `groups`.
        - `p_method`: How each kernel's p-value was computed.
        - `omnibus`: For several distance matrices, `"permutation"` or `"cauchy"`; else `NA`.
        - `kernels`: A data frame with one row per distance matrix: `metric` (its name in the `dm` list,
          else its `method`), `Q`, and `p_value`.
        - `n`: The number of samples.
        - `n_covariates`: The number of covariate columns in the null model, besides the intercept,
          after any that are redundant are dropped.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`;
          `None` when there were no permutations.

        Attribute `q_perm` (one distance matrix) or `min_p_perm` (several) holds the statistics of the
        permutations. `to_frame()` gives the main results as one row, and `plot()` draws `plot_bar()` or
        `plot_null()` (see test_plots).

    References
    ----------
    Chen, J., Chen, W., Zhao, N., Wu, M. C., & Schaid, D. J. (2016). Small sample kernel association
    tests for human genetic and microbiome association studies. *Genetic Epidemiology*, 40(1), 5-19.
    https://doi.org/10.1002/gepi.21934

    Davies, R. B. (1980). Algorithm AS 155: the distribution of a linear combination of χ² random
    variables. *Applied Statistics*, 29(3), 323-333. https://doi.org/10.2307/2346911

    Lee, S., Emond, M. J., Bamshad, M. J., et al. (2012). Optimal unified approach for rare-variant
    association testing with application to small-sample case-control whole-exome sequencing studies.
    *American Journal of Human Genetics*, 91(2), 224-237. https://doi.org/10.1016/j.ajhg.2012.06.007

    Liu, H., Tang, Y., & Zhang, H. H. (2009). A new chi-square approximation to the distribution of
    non-negative definite quadratic forms in non-central normal variables. *Computational Statistics &
    Data Analysis*, 53(4), 853-856. https://doi.org/10.1016/j.csda.2008.11.025

    Liu, Y., & Xie, J. (2020). Cauchy combination test: a powerful test with analytic p-value
    calculation under arbitrary dependency structures. *Journal of the American Statistical
    Association*, 115(529), 393-402. https://doi.org/10.1080/01621459.2018.1554485

    Zhao, N., Chen, J., Carroll, I. M., Ringel-Kulka, T., Epstein, M. P., Zhou, H., Zhou, J. J., Ringel,
    Y., Li, H., & Wu, M. C. (2015). Testing in microbiome-profiling studies with MiRKAT, the microbiome
    regression-based kernel association test. *American Journal of Human Genetics*, 96(5), 797-807.
    https://doi.org/10.1016/j.ajhg.2015.04.003

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mirkat(dm, groups="diet", data=study)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mirkat.html
    """


@native
def mrpp(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    weights: Literal["n", "n-1", "n(n-1)"] = "n",
    pairwise: bool = False,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Multi-Response Permutation Procedure (MRPP).

    Tests whether samples are more similar to the other samples in their group than to samples in other
    groups. Gives the same statistics as `vegan::mrpp()`: the observed and expected weighted mean
    within-group distance (δ), the chance-corrected within-group agreement A, the mean distance within
    each group, and a permutation p-value. Also gives the standardized effect size z that
    `summary(vegan::permustats())` reports. Computes them in parallel C, straight from the distances.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `dm` by name when both are named, else in the same order as `dm`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` (and `strata`)
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    weights : {"n", "n-1", "n(n-1)"}, default "n"
        How to weight each group's mean within-group distance in δ, by its number of samples n: `"n"`:
        n, as recommended by Mielke & Berry (2001).
    pairwise : bool, default False
        Also test each pair of groups: run the same test on just the two groups' samples, for every
        pair, and adjust the pairs' p-values for multiple testing with `p_adjust`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `pairwise=True` (or `split`), how to adjust the pairs' p-values for multiple testing: one
        of `stats::p.adjust.methods` (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`,
        `"BY"`, `"fdr"`, or `"none"`), matched as `stats::p.adjust()` matches them.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `groups`. `None`
        (the default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `mrpp`, `test`. Its tables, for `to_frame()`: `"test"`, `"pairwise"`, `"levels"`.

        A list, which prints as a summary. `to_frame()` gives its first four fields as one row, with the
        same columns as mieco's other permutation tests. Its fields:

        - `statistic`: The observed δ, named `delta`: the weighted mean of the groups' mean within-group
          distances.
        - `p_value`: The permutation p-value: the proportion of permutations, counting the observed one,
          with a δ as small as or smaller than the observed one.
        - `z`: The standardized effect size, `(delta - mean(delta_perm)) / sd(delta_perm)`. Negative
          when samples are closer within groups than expected by chance.
        - `n_perm`: The number of permutations.
        - `expected_delta`: The expected δ under the null hypothesis: the mean of all the distances.
        - `A`: Chance-corrected within-group agreement, `1 - delta / expected_delta`.
        - `class_delta`: Each group's mean within-group distance (`NA` for a group of one sample).
        - `class_n`: Each group's number of samples.
        - `weights`: The `weights` used.
        - `pairwise`: With `pairwise=True`, a data frame with one row per pair of groups, named like
          `"a-b"`, and columns `delta`, `A`, `z`, `n` (the pair's samples), `n_perm`, `p_value`, and
          `p_adjusted`. See **Pairwise comparisons**. Otherwise `None`.
        - `p_adjust`: With `pairwise=True`, the `p_adjust` method used. Otherwise `None`.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `delta_perm` holds the δ of each permutation, as `vegan::mrpp()`'s `boot.deltas`.
        `plot()` draws `plot_bar()` or `plot_null()` (see test_plots).

    References
    ----------
    McCune, B., & Grace, J. B. (2002). *Analysis of Ecological Communities*. MjM Software Design,
    Gleneden Beach, Oregon. Chapter 24.

    Mielke, P. W., Berry, K. J., & Johnson, E. S. (1976). Multi-response permutation procedures for a
    priori classifications. *Communications in Statistics - Theory and Methods*, 5(14), 1409-1424.
    https://doi.org/10.1080/03610927608827451

    Mielke, P. W., & Berry, K. J. (2001). *Permutation Methods: A Distance Function Approach*. Springer,
    New York. https://doi.org/10.1007/978-1-4757-3449-2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.mrpp(dm, groups="diet", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/mrpp.html
    """


@native
def pairwise_letters(
    x: Union[Result, Union[float, Sequence[Any], Mapping[str, Any]], Table, Matrix, Values],
    alpha: float = 0.05,
    column: Union[str, None] = None,
    order_by: Union[str, Values, None] = None,
    decreasing: bool = True,
    sweep: bool = True,
) -> Result:
    """Compact Letter Display of Pairwise Tests.

    Summarizes all the pairwise comparisons of a test as letters, one string per group ("a", "ab", "b"),
    such that **two groups share a letter if and only if their comparison is not significant**: the
    compact letter display (CLD) that papers put above box plots and in tables of group means.

    Parameters
    ----------
    x : Result or one value, or a list or dict of them or DataFrame or array or Result or array or array
        The pairwise comparisons: a mieco result with pairs (one made with `split` gives letters for
        each level, see mieco_split), a named list of them, or plain p-values (see "Input").
    alpha : float, default 0.05
        The significance level: a pair differs when its p-value is at most `alpha`. Above 0 and below 1.
    column : str, default None
        Which column of a pairwise table decides: `None` takes `p_adjusted` when the table has it, else
        `p_value`, so adjusted p-values decide wherever there are any. `None`: p_adjusted, else p_value.
    order_by : {"mean", "median"} or array, default None
        Which group gets "a", then "b", and so on: `None` (the default): the groups' own order (the
        levels of the factor the test compared, as its pairs list them); `"mean"` or `"median"`: the
        groups' means or medians of the tested values, for the tests of alpha diversity values, which
        keep them (of each metric for each metric's letters); a character vector of group names: those
        groups first, in that order, then the others in their own order; a named numeric vector: the
        groups ranked by their values (such as `permdisp()`'s `dispersions`), those without one last.
        `None`: The groups' own order.
    decreasing : bool, default True
        With a numeric ranking (`"mean"`, `"median"`, or values): `True` gives "a" to the largest,
        `False` to the smallest.
    sweep : bool, default True
        Run Piepho's sweep, which removes the letters that no comparison needs.

    Returns
    -------
    Result
        Of kind `pairwise_letters`.

        A data frame (a mieco result of kind `pairwise_letters`) with one row per group of each test, in
        the groups' own order:

        - the columns that tell the tests apart, if there are several: `test` (the names of a list),
          `metric` (for tests of several alpha diversity metrics), the variables `at` sets
          (`alpha_lm()`, `da_lm()`), `feature` (`ancombc_pairwise()`, `da_lm()`) and the column that
          `split` named (`split_group` when it is called `group`);
        - `group`: the group;
        - `letters`: its letters.

        Attributes: `alpha`, `column` (the column that decided; `NA` for logical input) and `sweep`.

    References
    ----------
    Piepho, H.-P. (2004). An algorithm for a letter-based representation of all-pairwise comparisons.
    *Journal of Computational and Graphical Statistics*, 13(2), 456-466.
    https://doi.org/10.1198/1061860043515

    Gramm, J., Guo, J., Hüffner, F., Niedermeier, R., Piepho, H.-P., & Schmid, R. (2007). Algorithms for
    compact letter displays: comparison and evaluation. *Computational Statistics & Data Analysis*,
    52(2), 725-736. https://doi.org/10.1016/j.csda.2006.09.035

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> adiv = mieco.shannon(study)
    >>> tests = mieco.alpha_kruskal(adiv, groups="visit", data=study, pairwise=True)
    >>> r = mieco.pairwise_letters(tests)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/pairwise_letters.html
    """


@native
def permanova(
    dm: Distances,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    by: Literal["overall", "terms", "margin", "onedf"] = "overall",
    pairwise: bool = False,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    plots: Union[Samples, None] = DEFAULT,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Permutational Multivariate Analysis of Variance (PERMANOVA).

    Tests whether sample metadata, such as treatment groups, explain the differences between samples in
    a distance matrix. Gives the same table as `vegan::adonis2()`: degrees of freedom, sums of squares,
    R², and pseudo-F statistics, with permutation p-values. Computes them in parallel C, straight from
    the distances, without the n × n matrices that `adonis2()` builds for every permutation.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    formula : str, default None
        Instead of `groups`, for models of several variables: a one-sided formula naming the variables
        in `data` to test, such as `~ treatment` or `~ treatment * site + ph`. `None`: Not given: the
        model is `groups`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups`,
        `formula`, or `strata`. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        The one variable to test: a vector or factor with one value per sample, matched to the samples
        in `dm` by name when both are named, else in the same order as `dm`. `None`: No groups.
    by : {"overall", "terms", "margin", "onedf"}, default "overall"
        How to test the terms of `formula`: `"overall"`: One test of all the terms together.
    pairwise : bool, default False
        Also test each pair of groups: run the same test on just the two groups' samples, for every
        pair, and adjust the pairs' p-values for multiple testing with `p_adjust`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `pairwise=True` (or `split`), how to adjust the pairs' p-values for multiple testing: one
        of `stats::p.adjust.methods` (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`,
        `"BY"`, `"fdr"`, or `"none"`), matched as `stats::p.adjust()` matches them.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    plots : name of a column of the metadata, or one value per sample, default None
        Permute whole plots, the units that were sampled repeatedly (subjects, cages, ponds), in place
        of samples: the name of a column of `data`, such as `"subject"`, or one value per sample, given
        as `strata` is. `None`: samples are permuted, not whole plots. With `mieco.options.key_defaults`
        on, a Dataset's `keys["subject"]` when left out.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `groups`. `None`
        (the default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `permanova`, `test`. Its tables, for `to_frame()`: `"test"`, `"table"`, `"pairwise"`,
        `"levels"`.

        A list, which prints as a summary and the table of terms. `to_frame()` gives its first four
        fields as one row, with the same columns as mieco's other permutation tests. The first four
        fields are for the model as a whole, whatever `by` is (the `"Model"` row of `by="overall"`):

        - `statistic`: The model's pseudo-F, named `F`.
        - `p_value`: Its permutation p-value.
        - `z`: Its standardized effect size, `(F - mean(f_perm)) / sd(f_perm)`, as
          `summary(vegan::permustats())`.
        - `n_perm`: The number of permutations.
        - `r2`: The model's R²: the proportion of the total sum of squares it explains.
        - `table`: The table of `vegan::adonis2()`: a data frame (of class `"anova"`, so it prints like
          `stats::anova()` tables) with one row per term tested (or one `"Model"` row when
          `by="overall"`), then `"Residual"` and `"Total"` rows. When `formula` has `Condition()` terms,
          a `"Conditional"` row comes first. Its columns are `Df` (degrees of freedom), `SumOfSqs` (sum
          of squares), `R2` (proportion of the total sum of squares), `F` (pseudo-F), and `Pr(>F)`
          (permutation p-value). Its attribute `f_perm` is a matrix of the F statistics of each
          permutation (rows) for each test (columns), as `adonis2()`'s `F.perm`.
        - `by`: The `by` used.
        - `pairwise`: With `pairwise=True`, a data frame with one row per pair of groups, named like
          `"a-b"`, and columns `F`, `R2`, `z`, `n` (the pair's samples), `n_perm`, `p_value`, and
          `p_adjusted`. Pairs are the groups of one categorical variable: `groups`, or the only term of
          a `formula` with no `Condition()`. See **Pairwise comparisons**. Otherwise `None`.
        - `p_adjust`: With `pairwise=True`, the `p_adjust` method used. Otherwise `None`.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, `"whole plots"`, or
          `"supplied matrix"`.

        Attribute `f_perm` holds the model's F for each permutation, which `plot()` draws with
        `plot_null()` (see test_plots).

    References
    ----------
    Anderson, M. J. (2001). A new method for non-parametric multivariate analysis of variance. *Austral
    Ecology*, 26(1), 32-46. https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x

    Freedman, D., & Lane, D. (1983). A nonstochastic interpretation of reported significance levels.
    *Journal of Business & Economic Statistics*, 1(4), 292-298.
    https://doi.org/10.1080/07350015.1983.10509354

    McArdle, B. H., & Anderson, M. J. (2001). Fitting multivariate models to community data: a comment
    on distance-based redundancy analysis. *Ecology*, 82(1), 290-297.
    https://doi.org/10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.permanova(dm, formula="~ diet * day", data=study, by="terms")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/permanova.html
    """


@native
def permanova_power(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    sizes: Union[int, Matrix, Literal["auto"], Sequence[int]] = "auto",
    n_draws: int = 500,
    alpha: float = 0.05,
    permutations: int = 999,
    replace: bool = False,
    conf_level: float = 0.95,
    seed: int = 0,
    split: Union[Samples, None] = None,
    cpus: int = DEFAULT,
) -> Result:
    """Power and Sample Size for PERMANOVA.

    How many subjects per group does a study need for PERMANOVA to detect the differences seen in a
    pilot study? `permanova_power()` draws studies of each size from a pilot distance matrix with known
    groups, runs a PERMANOVA on each, and reports the share of them that are significant: the power at
    that size (Kelly et al. 2015). It does this in parallel C, with `permanova()`'s own kernel.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    groups : name of a column of the metadata, or one value per sample
        The groups of the pilot study: a vector or factor with one value per sample, or the name of a
        column of `data`.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups`,
        `formula`, or `strata`. `None`: No metadata: variables are given as values, one per sample, not
        as column names.
    sizes : int or Result or array or "auto", or several, default "auto"
        The study sizes to evaluate: the number of subjects drawn from each group. `"auto"` (the
        default) uses 10 evenly spaced whole numbers from 3 (or 2) to one less than the size of the
        smallest group (a study of the whole group would be the pilot itself; twice its size with
        `replace=True`), and says which (see mieco_conditions); `None` is the same. At least 2 and at
        most 1e+06.
    n_draws : int, default 500
        The number of studies drawn at each size. At least 1 and at most 1e+07.
    alpha : float, default 0.05
        The significance level: a study is significant when its PERMANOVA p-value is below `alpha`.
        Above 0 and below 1.
    permutations : int, default 999
        The number of permutations of each study's PERMANOVA. At least 1 and at most 1e+08.
    replace : bool, default False
        How subjects are drawn from each pilot group: `False` (the default): without replacement, as
        scikit-bio's `subsample_power()`.
    conf_level : float, default 0.95
        The confidence level of the interval around each power estimate. Above 0 and below 1.
    seed : int, default 0
        An integer seed for the draws and the permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To estimate the power separately within each level of a column of `data` (each body site, say),
        on that level's samples alone: its name, or one value per sample. `None` (the default) for one
        analysis of all the samples.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `power`. Its tables, for `to_frame()`: `"power"`, `"levels"`.

        A data frame, a mieco result of kind `power` (its plot: power_plots), with one row per study
        size:

        - `size`: The subjects per group; with unequal sizes, one column `n_<group>` per group instead.
        - `n_total`: The subjects in all.
        - `power`: The share of the studies with a p-value below `alpha`.
        - `lower`, `upper`: Wilson's interval for the power, at `conf_level`.
        - `statistic`, `r_squared`, `omega_squared`: The mean pseudo-F, R² and ω² of the studies.

        Attributes: `method` (`"permanova_power"`); `alpha`, `n_draws`, `permutations`, `replace` and
        `conf_level`, which qualify the power; and the pilot's own `statistic` (pseudo-F), `r_squared`
        and `omega_squared`.

    References
    ----------
    Kelly, B. J., Gross, R., Bittinger, K., Sherrill-Mix, S., Lewis, J. D., Collman, R. G., Bushman, F.
    D., & Li, H. (2015). Power and sample-size estimation for microbiome studies using pairwise
    distances and PERMANOVA. *Bioinformatics*, 31, 2461-2468.
    https://doi.org/10.1093/bioinformatics/btv183

    IMPACTT investigators (2022). Beta-diversity distance matrices for microbiome sample size and power
    calculations: how to obtain good estimates. *Computational and Structural Biotechnology Journal*,
    20, 2259-2267. https://doi.org/10.1016/j.csbj.2022.04.032

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.permanova_power(
    ...     dm, groups="diet", data=study, sizes=[5, 10], n_draws=20, permutations=99
    ... )
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/permanova_power.html
    """


@native
def permdisp(
    dm: Distances,
    groups: Samples,
    data: Union[Metadata, None] = None,
    type: Literal["centroid", "median"] = "centroid",
    bias_adjust: bool = False,
    pairwise: bool = False,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "holm",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Homogeneity of Multivariate Dispersions (PERMDISP).

    Tests whether groups of samples differ in how spread out they are: their multivariate dispersion, or
    beta diversity. Gives the same results as `vegan::betadisper()` followed by `vegan::permutest()`:
    each sample's distance to its group's centre, each group's mean distance, and a permutation test of
    whether those distances differ between groups. Note that the default centre differs: see `type`.

    Parameters
    ----------
    dm : Result or square array
        A `dist` object, such as from `beta_div()` or `bray()`, or a symmetric numeric matrix of
        distances.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `dm` by name when both are named, else in the same order as `dm`.
    data : DataFrame, dict of columns or Dataset, default None
        Optional sample metadata: a data frame with one row per sample, holding `groups` (and `strata`)
        as columns. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    type : {"centroid", "median"}, default "centroid"
        The group centre to measure distances from: `"centroid"`: The centroid (multivariate mean), as
        in Anderson's (2006) original PERMDISP.
    bias_adjust : bool, default False
        Correct the distances for small group sizes, by multiplying each by √(n_g / (n_g - 1)), for a
        group of n_g samples (Stier et al. 2013), as `betadisper(bias.adjust = True)`.
    pairwise : bool, default False
        Also test each pair of groups with a t statistic, as `permutest(pairwise = True)`, and adjust
        the pairs' p-values for multiple testing with `p_adjust`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "holm"
        With `pairwise=True` (or `split`), how to adjust the pairs' p-values for multiple testing: one
        of `stats::p.adjust.methods` (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`,
        `"BY"`, `"fdr"`, or `"none"`), matched as `stats::p.adjust()` matches them.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To run the test separately within each level of a column of `data` (each body site, say), on the
        distances between that level's samples: its name, or one value per sample, as `groups`. `None`
        (the default) for one test of all the samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over all the levels
        together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `permdisp`, `test`. Its tables, for `to_frame()`: `"test"`, `"table"`, `"pairwise"`,
        `"levels"`.

        A list with these fields:

        - `statistic`: The F statistic, named `F`.
        - `p_value`: The permutation p-value (`NA` without permutations).
        - `z`: How far F lies from its permuted values, in standard deviations: (F - mean(F_(perm))) /
          sd(F_(perm)), as `summary(vegan::permustats())`. `NA` with fewer than 2 permutations.
        - `n_perm`: The number of permutations.
        - `table`: The one-way ANOVA of the distances on the groups, as `permutest()$tab`: a data frame
          (of class `"anova"`) with rows `"Groups"` and `"Residuals"`, and columns `Df`, `Sum Sq`, `Mean
          Sq`, `F`, `N.Perm`, and `Pr(>F)`.
        - `distances`: Each sample's distance to its group's centre (named by sample, when `dm` has
          names), as `betadisper()$distances`.
        - `dispersions`: Each group's mean distance, as `betadisper()$group.distances`.
        - `type`: `"median"` or `"centroid"`.
        - `bias_adjust`: `True` or `False`.
        - `pairwise`: With `pairwise=True`, a data frame with one row per pair of groups, named like
          `"a-b"`, and columns `t` (the t statistic of group `a` minus group `b`), `Df`, `z` (how far t
          lies from its permuted values, in standard deviations), `n` (the pair's samples), `n_perm`,
          `p_value` (from the t distribution), `p_value_perm` (from the permutations), `p_adjusted` and
          `p_adjusted_perm` (each p-value column adjusted across the pairs with `stats::p.adjust(method
          = p_adjust)`). A pair with a group of one sample has no t (`NA`, with a warning), as in
          `permutest()`. Otherwise `None`.
        - `p_adjust`: With `pairwise=True`, the `p_adjust` method used. Otherwise `None`.
        - `permutation`: How samples were permuted: `"free"`, `"within strata"`, or `"supplied matrix"`.

        Attribute `f_perm` holds the F statistic of each permutation, as `permutest()$perm`, and, with
        `pairwise=True`, attribute `t_perm` is a matrix of the t statistics of each permutation (rows)
        for each pair (columns). `plot()` draws `plot_bar()` or `plot_null()` (see test_plots).

    References
    ----------
    Anderson, M. J. (2006). Distance-based tests for homogeneity of multivariate dispersions.
    *Biometrics*, 62(1), 245-253. https://doi.org/10.1111/j.1541-0420.2005.00440.x

    Anderson, M. J., Ellingsen, K. E., & McArdle, B. H. (2006). Multivariate dispersion as a measure of
    beta diversity. *Ecology Letters*, 9(6), 683-693. https://doi.org/10.1111/j.1461-0248.2006.00926.x

    Stier, A. C., Geange, S. W., Hanson, K. M., & Bolker, B. M. (2013). Predator density and timing of
    arrival affect reef fish community assembly. *Ecology*, 94(5), 1057-1068.
    https://doi.org/10.1890/11-1983.1

    Vardi, Y., & Zhang, C.-H. (2000). The multivariate L1-median and associated data depth. *Proceedings
    of the National Academy of Sciences*, 97(4), 1423-1426. https://doi.org/10.1073/pnas.97.4.1423

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> dm = mieco.bray(study)
    >>> r = mieco.permdisp(dm, groups="diet", data=study, permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/permdisp.html
    """
