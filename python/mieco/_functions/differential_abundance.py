# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Written by data-raw/bindings/python_functions.py: do not edit by hand.

# mypy: disable-error-code=empty-body

"""Differential Abundance."""

from __future__ import annotations

from typing import Any, Literal, Mapping, Sequence, Union

from .._call import native
from .._result import Result
from .._types import DEFAULT, Columns, Counts, Matrix, Metadata, Samples, Table, Values

__all__ = [
    "ancom",
    "ancombc",
    "ancombc2",
    "ancombc_dunnett",
    "ancombc_global",
    "ancombc_pairwise",
    "ancombc_trend",
    "corncob",
    "da_lm",
    "da_sensitivity",
    "da_table",
    "da_test",
    "da_ttest",
    "da_wilcoxon",
    "deseq2",
    "deseq2_lrt",
    "dirmult_lm",
    "dirmult_ttest",
    "edger",
    "edger_exact",
    "edger_lrt",
    "fastancom",
    "indicator_species",
    "lefse",
    "limma",
    "limma_voom",
    "linda",
    "list_da_tests",
    "maaslin2",
    "maaslin3",
    "match_da_test",
    "metagenomeseq",
    "metagenomeseq_zig",
    "rademu",
    "simper",
    "structural_zeros",
    "titan",
]


@native
def ancom(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    alpha: float = 0.05,
    tau: float = 0.02,
    theta: float = 0.1,
    p_adjust: Literal["BH", "holm", "bonferroni", "BY", "fdr", "none"] = "BH",
    sig_test: Literal["anova", "kruskal"] = "anova",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "level",
    cpus: int = DEFAULT,
) -> Result:
    """Analysis of Composition of Microbiomes (ANCOM).

    Finds features whose abundance differs between groups without assuming that the samples' totals mean
    anything (Mandal et al. 2015). Every log ratio between two features is tested for a difference
    between the groups; a feature whose abundance really changed makes most of its log ratios differ.
    Each feature's W is the number of its log ratios that differ significantly, and the features with a
    large W are declared differentially abundant.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `strata`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        Added to every value before taking logs. `"auto"` (the default) adds nothing when `counts` has
        no zeros, else half the smallest value above zero, to two significant digits (0.5 for counts),
        and says so (see mieco_conditions); `None` is the same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    alpha : float, default 0.05
        The significance level of each log ratio's (adjusted) p-value. Above 0 and below 1.
    tau : float, default 0.02
        How much the proportion of features above a cutoff may change between neighbouring cutoffs for
        the cutoff to count as stable (see Details); small values are conservative. Above 0 and below 1.
    theta : float, default 0.1
        The smallest largest W, as a proportion of the number of features, for anything to be declared
        differentially abundant. Above 0 and below 1.
    p_adjust : {"BH", "holm", "bonferroni", "BY", "fdr", "none"}, default "BH"
        How to adjust each feature's p-values for testing its log ratios with every other feature:
        `"BH"` (the default; or `"fdr"`), `"holm"`, `"bonferroni"`, `"BY"`, or `"none"`, as in
        `stats::p.adjust()`.
    sig_test : {"anova", "kruskal"}, default "anova"
        The test of each log ratio across the groups: `"anova"` (the default; scikit-bio's
        `"f_oneway"`), a one-way ANOVA, which is Student's t-test for two groups; or `"kruskal"`, the
        Kruskal-Wallis rank sum test, which the original ANCOM paper used.
    split : name of a column of the metadata, or one value per sample, default None
        To run ANCOM separately within each level of a column of `data` (each body site, say): its name,
        or one value per sample, as `groups`. `None` (the default) for one analysis of all the samples.
    split_adjust : {"all", "level"}, default "level"
        With `split`: ANCOM decides within each level (`"level"`), as a feature's W is a count of its
        rejected log ratios there and not a p-value, so `"all"` is an error, unless it is left at the
        default.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancom`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["ancom", "da", "features"]` (see mieco_kinds; `plot_dotchart()` draws it,
        see ancom_plots), one row per feature, in the order of `counts`, with columns:

        - `feature`: the feature's name (its index, as text, when `counts` has no feature names).
        - `W`: the number of other features whose log ratio with this one differs significantly between
          the groups (integer, `0` to D - 1).
        - `reject`: `True` for the features declared differentially abundant (scikit-bio's `Signif`).

        Attributes: `method` (`"ancom"`), `groups` (the groups, in order), `sig_test`, `p_adjust`,
        `alpha`, `tau`, `theta`, `cutoff` (the chosen ν, as a proportion of the number of features, or
        `NA` when nothing could be rejected because the largest W was below `theta`), and `pseudocount`
        (the pseudocount used; `0` for none).

        ANCOM gives **no effect size and no p-value per feature**, only W and a decision. For effect
        sizes and their uncertainty, see `dirmult_ttest()`; for bias-corrected estimates of each
        feature's log fold change, with p-values, see `ancombc()` and `ancombc2()`.

    References
    ----------
    Mandal, S., Van Treuren, W., White, R. A., Eggesbø, M., Knight, R., & Peddada, S. D. (2015).
    Analysis of composition of microbiomes: a novel method for studying microbial composition.
    *Microbial Ecology in Health and Disease*, 26, 27663.

    Kaul, A., Mandal, S., Davidov, O., & Peddada, S. D. (2017). Analysis of microbiome data in the
    presence of excess zeros. *Frontiers in Microbiology*, 8, 2114.
    https://doi.org/10.3389/fmicb.2017.02114

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ancom(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancom.html
    """


@native
def ancombc(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    max_iters: int = 100,
    tol: float = 1e-05,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    sensitivity: Union[bool, float, Sequence[bool], Sequence[float]] = False,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """ANCOM-BC.

    Estimates each feature's log fold change for every covariate of a linear model, corrected for the
    bias that differing sampling fractions cause, with standard errors and p-values (Lin & Peddada 2020,
    2024). `ancombc()` is ANCOM-BC; `ancombc2()` is ANCOM-BC2, which also corrects each sample's logs
    for its estimated sampling fraction before refitting, adds a variance floor for rare features, uses
    t tests, and by default treats zeros as missing values instead of adding a pseudocount. Both follow
    scikit-bio's `ancombc()` and `ancombc2()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string (`"status + age"`, with or without the `~`). `None` (the default) is `~ groups`:
        give `formula`, `groups`, or both.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `formula`. `None`: No metadata: variables
        are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model: `groups` alone is `formula=~ groups`, given as the name of a
        column of `data` or as one value per sample (which becomes the variable `group`), as for
        `da_test()`'s other methods. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest: a variable of `data` that is a term of
        `formula`, the grouping the post-hoc tests (`ancombc_global()`, `ancombc_pairwise()`,
        `ancombc_dunnett()`, `ancombc_trend()`) compare by default (scikit-bio's `grouping`), which must
        then be categorical with at least three levels. `None`: The first term of `formula`.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        `"auto"` (the default) adds nothing when `counts` has no zeros, else half the smallest value
        above zero, to two significant digits (0.5 for counts), and says so (see mieco_conditions);
        `None` is the same. At least 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    max_iters : int, default 100
        The most iterations of the bias-estimating EM algorithm, per covariate. At least 1 and at most
        1e+09.
    tol : float, default 1e-05
        The EM's convergence tolerance, on the Euclidean norm of the change in its eight parameters.
        Above 0.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for multiple testing, over the features, separately for each
        covariate: any method of `stats::p.adjust()` (`"BH"`, the default, `"holm"`, `"hochberg"`,
        `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    sensitivity : bool or float, or several, default False
        The pseudocount sensitivity analysis (see False discoveries): `True` to refit with pseudocounts
        `0.1`, `0.5` and `1` added to every value, as ANCOMBC does (the default for `ancombc2()`, as in
        ANCOMBC); `False` for none (the default for `ancombc()`, for which neither ANCOMBC nor
        scikit-bio offers it); or a vector of positive pseudocounts to use instead.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["ancombc", "da", "features"]` (see mieco_kinds; its plots are described
        in ancombc_plots), one row per feature and covariate (the covariates of the first feature, then
        those of the second, and so on), with columns:

        - `feature`: the feature's name (its index, as text, when `counts` has no feature names).
        - `covariate`: the column of the design, as `stats::model.matrix()` names it: `(Intercept)`,
          `statusmoderate`, `age`, `statusmoderate:age`, ... (scikit-bio's `Intercept`,
          `status[T.moderate]`, ...).
        - `log_fc`: the bias-corrected coefficient, a natural-log fold change (scikit-bio's `Log(FC)`).
        - `se`: its standard error.
        - `w`: the test statistic, `log_fc / se`.
        - `p_value`: two-sided, from the standard normal (`ancombc()`) or a t distribution
          (`ancombc2()`).
        - `p_adjusted`: `p_value` adjusted with `p_adjust`, within each covariate.
        - `reject`: `True` when `p_adjusted <= alpha`.
        - With `sensitivity`: `passed_ss`, `True` when `reject` is the same in the fits at every
          pseudocount (ANCOMBC's `passed_ss`), and `reject_robust`, `reject & passed_ss` (ANCOMBC's
          `diff_robust`): the decisions to use.

        A coefficient that can't be estimated (with zeros as missing values, a feature whose observed
        samples leave a factor with fewer than two levels, or no samples at all) has `NaN` for `log_fc`,
        `se` and `w`, a `p_value` of 1 (which counts in the adjustment) and `reject=False`, as in
        scikit-bio and ANCOMBC.

        Attributes:

        - `method`: `"ancombc"` or `"ancombc2"`.
        - `formula`, `term` (the term of interest, or `None`), `alpha`, `p_adjust`, `max_iters`, `tol`,
          `pseudocount` (the value used), and for `ancombc2()` `var_quantile`.
        - `log_base`: `exp(1)`, the base of the logs in `log_fc` (natural logs).
        - The fit, for the post-hoc tests: `coef` (features × covariates: the bias-corrected
          coefficients, including those that can't be estimated), `var` (their variances; for
          `ancombc2()` adjusted for the bias's uncertainty and `var_quantile`), `vcov` (features ×
          covariates × covariates: each feature's covariance matrix, with `var` on its diagonal), `dof`
          (`None` for `ancombc()`; each feature's residual degrees of freedom for `ancombc2()`),
          `estimable` (`None` when every coefficient could be estimated, else a logical features ×
          covariates matrix), and `design` (the samples × covariates model matrix, with
          `stats::model.matrix()`'s `assign` and `contrasts` attributes, the formula's `term.labels`,
          and `xlevels`, the levels of each factor).
        - `bias`: covariates × 3, each covariate's estimated bias (`delta_em`, subtracted from the
          coefficients), its weighted least squares estimate (`delta_wls`) and that estimate's variance
          (`var_delta`); `n_iters`: the EM iterations run per covariate. With `bias_counts`, these are
          of its fit.
        - Per feature (named by feature), for the effect and MA plots (ancombc_plots): `resid_sd`, the
          residual standard deviation of the fit behind the variances, √(RSS / (n_(obs) - rank)) over
          the feature's observed samples (ANCOM-BC: the initial fit, about each sample's estimated
          sampling fraction; ANCOM-BC2: the final fit), in natural logs; `NaN` for a fit that failed or
          has no residual degrees of freedom. For a design of one two-level factor, it is the pooled
          within-group standard deviation. And `mean`, the feature's mean clr value (natural logs, with
          `pseudocount`), or with zeros as missing values (`ancombc2()`, `pseudocount=0`) its mean rclr
          value, over its observed samples.
        - `sample_fractions` (`ancombc2()`): each sample's estimated log sampling fraction (from
          `bias_counts`, when given).
        - With `sensitivity`: `sensitivity`, a list of `pseudocounts` and `fits` (the result of the same
          call at each of them, without a sensitivity analysis of its own), which the post-hoc tests
          repeat themselves on.

    References
    ----------
    Lin, H., & Peddada, S. D. (2020). Analysis of compositions of microbiomes with bias correction.
    *Nature Communications*, 11, 3514.

    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    A configuration-resolved benchmark of differential abundance analysis methods for human gut 16S rRNA
    microbiome data (2026). *bioRxiv* (preprint). doi:10.64898/2026.09.01.748571

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ancombc(study, formula="~ diet + ph", term="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc.html
    """


@native
def ancombc2(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0,
    zeros: Union[str, None] = None,
    bias_counts: Union[Counts, None] = None,
    var_quantile: float = 0.05,
    max_iters: int = 100,
    tol: float = 1e-05,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    sensitivity: Union[bool, float, Sequence[bool], Sequence[float]] = True,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """ANCOM-BC2.

    Estimates each feature's log fold change for every covariate of a linear model, corrected for the
    bias that differing sampling fractions cause, with standard errors and p-values (Lin & Peddada 2020,
    2024). `ancombc()` is ANCOM-BC; `ancombc2()` is ANCOM-BC2, which also corrects each sample's logs
    for its estimated sampling fraction before refitting, adds a variance floor for rare features, uses
    t tests, and by default treats zeros as missing values instead of adding a pseudocount. Both follow
    scikit-bio's `ancombc()` and `ancombc2()`.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string (`"status + age"`, with or without the `~`). `None` (the default) is `~ groups`:
        give `formula`, `groups`, or both.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `formula`. `None`: No metadata: variables
        are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model: `groups` alone is `formula=~ groups`, given as the name of a
        column of `data` or as one value per sample (which becomes the variable `group`), as for
        `da_test()`'s other methods. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest: a variable of `data` that is a term of
        `formula`, the grouping the post-hoc tests (`ancombc_global()`, `ancombc_pairwise()`,
        `ancombc_dunnett()`, `ancombc_trend()`) compare by default (scikit-bio's `grouping`), which must
        then be categorical with at least three levels. `None`: The first term of `formula`.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0
        The default `0` adds nothing and treats zeros as missing values, as scikit-bio and ANCOMBC do; a
        positive value is added to every value instead. At least 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    bias_counts : table (array, DataFrame or sparse matrix) or Dataset, default None
        the table to estimate the biases and the sampling fractions from, when it isn't `counts`: `None`
        (the default) for `counts` itself, or a table of the same samples with other features, such as
        the ASVs that `counts`' genera were summed from (ANCOMBC's `data`, with `counts` its
        `aggregate_data` or `tax_level`; scikit-bio's `aggregator`).
    var_quantile : float, default 0.05
        the quantile of each covariate's coefficient variances (over the features) added to every
        variance of that covariate, which keeps rare features with tiny standard errors from looking
        significant (ANCOMBC's `s0_perc`). At least 0 and at most 1.
    max_iters : int, default 100
        The most iterations of the bias-estimating EM algorithm, per covariate. At least 1 and at most
        1e+09.
    tol : float, default 1e-05
        The EM's convergence tolerance, on the Euclidean norm of the change in its eight parameters.
        Above 0.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for multiple testing, over the features, separately for each
        covariate: any method of `stats::p.adjust()` (`"BH"`, the default, `"holm"`, `"hochberg"`,
        `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    sensitivity : bool or float, or several, default True
        The pseudocount sensitivity analysis (see False discoveries): `True` to refit with pseudocounts
        `0.1`, `0.5` and `1` added to every value, as ANCOMBC does (the default for `ancombc2()`, as in
        ANCOMBC); `False` for none (the default for `ancombc()`, for which neither ANCOMBC nor
        scikit-bio offers it); or a vector of positive pseudocounts to use instead.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["ancombc", "da", "features"]` (see mieco_kinds; its plots are described
        in ancombc_plots), one row per feature and covariate (the covariates of the first feature, then
        those of the second, and so on), with columns:

        - `feature`: the feature's name (its index, as text, when `counts` has no feature names).
        - `covariate`: the column of the design, as `stats::model.matrix()` names it: `(Intercept)`,
          `statusmoderate`, `age`, `statusmoderate:age`, ... (scikit-bio's `Intercept`,
          `status[T.moderate]`, ...).
        - `log_fc`: the bias-corrected coefficient, a natural-log fold change (scikit-bio's `Log(FC)`).
        - `se`: its standard error.
        - `w`: the test statistic, `log_fc / se`.
        - `p_value`: two-sided, from the standard normal (`ancombc()`) or a t distribution
          (`ancombc2()`).
        - `p_adjusted`: `p_value` adjusted with `p_adjust`, within each covariate.
        - `reject`: `True` when `p_adjusted <= alpha`.
        - With `sensitivity`: `passed_ss`, `True` when `reject` is the same in the fits at every
          pseudocount (ANCOMBC's `passed_ss`), and `reject_robust`, `reject & passed_ss` (ANCOMBC's
          `diff_robust`): the decisions to use.

        A coefficient that can't be estimated (with zeros as missing values, a feature whose observed
        samples leave a factor with fewer than two levels, or no samples at all) has `NaN` for `log_fc`,
        `se` and `w`, a `p_value` of 1 (which counts in the adjustment) and `reject=False`, as in
        scikit-bio and ANCOMBC.

        Attributes:

        - `method`: `"ancombc"` or `"ancombc2"`.
        - `formula`, `term` (the term of interest, or `None`), `alpha`, `p_adjust`, `max_iters`, `tol`,
          `pseudocount` (the value used), and for `ancombc2()` `var_quantile`.
        - `log_base`: `exp(1)`, the base of the logs in `log_fc` (natural logs).
        - The fit, for the post-hoc tests: `coef` (features × covariates: the bias-corrected
          coefficients, including those that can't be estimated), `var` (their variances; for
          `ancombc2()` adjusted for the bias's uncertainty and `var_quantile`), `vcov` (features ×
          covariates × covariates: each feature's covariance matrix, with `var` on its diagonal), `dof`
          (`None` for `ancombc()`; each feature's residual degrees of freedom for `ancombc2()`),
          `estimable` (`None` when every coefficient could be estimated, else a logical features ×
          covariates matrix), and `design` (the samples × covariates model matrix, with
          `stats::model.matrix()`'s `assign` and `contrasts` attributes, the formula's `term.labels`,
          and `xlevels`, the levels of each factor).
        - `bias`: covariates × 3, each covariate's estimated bias (`delta_em`, subtracted from the
          coefficients), its weighted least squares estimate (`delta_wls`) and that estimate's variance
          (`var_delta`); `n_iters`: the EM iterations run per covariate. With `bias_counts`, these are
          of its fit.
        - Per feature (named by feature), for the effect and MA plots (ancombc_plots): `resid_sd`, the
          residual standard deviation of the fit behind the variances, √(RSS / (n_(obs) - rank)) over
          the feature's observed samples (ANCOM-BC: the initial fit, about each sample's estimated
          sampling fraction; ANCOM-BC2: the final fit), in natural logs; `NaN` for a fit that failed or
          has no residual degrees of freedom. For a design of one two-level factor, it is the pooled
          within-group standard deviation. And `mean`, the feature's mean clr value (natural logs, with
          `pseudocount`), or with zeros as missing values (`ancombc2()`, `pseudocount=0`) its mean rclr
          value, over its observed samples.
        - `sample_fractions` (`ancombc2()`): each sample's estimated log sampling fraction (from
          `bias_counts`, when given).
        - With `sensitivity`: `sensitivity`, a list of `pseudocounts` and `fits` (the result of the same
          call at each of them, without a sensitivity analysis of its own), which the post-hoc tests
          repeat themselves on.

    References
    ----------
    Lin, H., & Peddada, S. D. (2020). Analysis of compositions of microbiomes with bias correction.
    *Nature Communications*, 11, 3514.

    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    A configuration-resolved benchmark of differential abundance analysis methods for human gut 16S rRNA
    microbiome data (2026). *bioRxiv* (preprint). doi:10.64898/2026.09.01.748571

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.ancombc2(study, formula="~ diet + ph", term="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc.html
    """


@native
def ancombc_dunnett(
    fit: Result,
    groups: str = DEFAULT,
    alpha: float = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = DEFAULT,
    n_bootstraps: int = 100,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Post-hoc tests for ANCOM-BC and ANCOM-BC2.

    Multigroup tests on a fit from `ancombc()` or `ancombc2()`, for a categorical variable with three or
    more levels (Lin & Peddada 2024), as scikit-bio's `ANCOMBCResult` methods:

    - `ancombc_global()`: does the feature differ between any of the levels? A Wald-type test of all the
      variable's coefficients at once.
    - `ancombc_pairwise()`: every level against the reference, and every pair of the other levels, with
      the mixed directional false discovery rate (mdFDR) screened by the global test.
    - `ancombc_dunnett()`: every level against the reference only, with mdFDR screened by a bootstrapped
      global test (Dunnett's type).
    - `ancombc_trend()`: does the feature follow an ordered pattern across the levels (by default
      increasing or decreasing)? Constrained estimates, with a bootstrapped p-value.

    Parameters
    ----------
    fit : Result
        A result of `ancombc()` or `ancombc2()`.
    groups : str, optional
        The categorical variable to compare: the name of a main-effect term of the fit's formula with at
        least three levels. Default: that of `fit`.
    alpha : float, optional
        The significance level of the adjusted p-values. Default: that of `fit`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, optional
        The adjustment of the p-values (any method of `stats::p.adjust()`): across the features for
        `ancombc_global()` and `ancombc_trend()`; within each feature, as the family-wise error control
        of mdFDR, for `ancombc_pairwise()` and `ancombc_dunnett()`. Default: that of `fit`.
    n_bootstraps : int, default 100
        The number of bootstrap draws of the null statistics, per feature. At least 1 and at most 1e+07.
    seed : int, default 0
        An integer seed for the random draws.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc_dunnett`.

        A data frame of kind `"ancombc_global"`, `"ancombc_pairwise"`, `"ancombc_dunnett"` or
        `"ancombc_trend"` (see mieco_kinds), whose plots are described in ancombc_plots.

        `ancombc_global()` and `ancombc_trend()`: one row per feature, with `feature`,
        (`ancombc_trend()`: `pattern`, the pattern with the largest statistic,) `w` (the statistic),
        `p_value`, `p_adjusted` and `reject`.

        `ancombc_pairwise()` and `ancombc_dunnett()`: one row per feature and comparison, with
        `feature`, `comparison` (`"b - a"`: level b against level a; with no intercept, a level alone is
        its own coefficient), `log_fc`, `se`, `w`, `p_value`, `p_adjusted` and `reject`. As in
        scikit-bio and ANCOMBC, `p_value` is set to 1 for the features that the screening global test
        didn't find (and wherever it would be 0 or `NaN`), and `p_adjusted` is the mdFDR-adjusted value.

        When the fit was made with `sensitivity` (see `ancombc()`), each test is repeated on the fit at
        every pseudocount, and the table gains `passed_ss` (the decision is the same in every fit; for
        the trend test, the global test's decision, as in ANCOMBC) and `reject_robust` (`reject &
        passed_ss`), the decisions to use.

        Attributes: `method` (the fit's), `term` (`groups`, the term compared), `alpha`, `p_adjust`, for
        `ancombc_pairwise()` and `ancombc_dunnett()` `log_base` (`exp(1)`: `log_fc` is a natural log),
        for the bootstrapped tests `n_bootstraps` and `seed`, for `ancombc_trend()` `p_value_bound` (1 /
        `n_bootstraps`), and with the sensitivity analysis `sensitivity` (its pseudocounts).

    References
    ----------
    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Guo, W., Sarkar, S. K., & Peddada, S. D. (2010). Controlling false discoveries in multidimensional
    directional decisions, with applications to gene expression data on ordered categories.
    *Biometrics*, 66, 485–492.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> fit = mieco.ancombc2(study, formula="~ visit + ph", term="visit")
    >>> r = mieco.ancombc_dunnett(fit, n_bootstraps=50)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc_global.html
    """


@native
def ancombc_global(
    fit: Result,
    groups: str = DEFAULT,
    alpha: float = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = DEFAULT,
    cpus: int = DEFAULT,
) -> Result:
    """Post-hoc tests for ANCOM-BC and ANCOM-BC2.

    Multigroup tests on a fit from `ancombc()` or `ancombc2()`, for a categorical variable with three or
    more levels (Lin & Peddada 2024), as scikit-bio's `ANCOMBCResult` methods:

    - `ancombc_global()`: does the feature differ between any of the levels? A Wald-type test of all the
      variable's coefficients at once.
    - `ancombc_pairwise()`: every level against the reference, and every pair of the other levels, with
      the mixed directional false discovery rate (mdFDR) screened by the global test.
    - `ancombc_dunnett()`: every level against the reference only, with mdFDR screened by a bootstrapped
      global test (Dunnett's type).
    - `ancombc_trend()`: does the feature follow an ordered pattern across the levels (by default
      increasing or decreasing)? Constrained estimates, with a bootstrapped p-value.

    Parameters
    ----------
    fit : Result
        A result of `ancombc()` or `ancombc2()`.
    groups : str, optional
        The categorical variable to compare: the name of a main-effect term of the fit's formula with at
        least three levels. Default: that of `fit`.
    alpha : float, optional
        The significance level of the adjusted p-values. Default: that of `fit`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, optional
        The adjustment of the p-values (any method of `stats::p.adjust()`): across the features for
        `ancombc_global()` and `ancombc_trend()`; within each feature, as the family-wise error control
        of mdFDR, for `ancombc_pairwise()` and `ancombc_dunnett()`. Default: that of `fit`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc_global`.

        A data frame of kind `"ancombc_global"`, `"ancombc_pairwise"`, `"ancombc_dunnett"` or
        `"ancombc_trend"` (see mieco_kinds), whose plots are described in ancombc_plots.

        `ancombc_global()` and `ancombc_trend()`: one row per feature, with `feature`,
        (`ancombc_trend()`: `pattern`, the pattern with the largest statistic,) `w` (the statistic),
        `p_value`, `p_adjusted` and `reject`.

        `ancombc_pairwise()` and `ancombc_dunnett()`: one row per feature and comparison, with
        `feature`, `comparison` (`"b - a"`: level b against level a; with no intercept, a level alone is
        its own coefficient), `log_fc`, `se`, `w`, `p_value`, `p_adjusted` and `reject`. As in
        scikit-bio and ANCOMBC, `p_value` is set to 1 for the features that the screening global test
        didn't find (and wherever it would be 0 or `NaN`), and `p_adjusted` is the mdFDR-adjusted value.

        When the fit was made with `sensitivity` (see `ancombc()`), each test is repeated on the fit at
        every pseudocount, and the table gains `passed_ss` (the decision is the same in every fit; for
        the trend test, the global test's decision, as in ANCOMBC) and `reject_robust` (`reject &
        passed_ss`), the decisions to use.

        Attributes: `method` (the fit's), `term` (`groups`, the term compared), `alpha`, `p_adjust`, for
        `ancombc_pairwise()` and `ancombc_dunnett()` `log_base` (`exp(1)`: `log_fc` is a natural log),
        for the bootstrapped tests `n_bootstraps` and `seed`, for `ancombc_trend()` `p_value_bound` (1 /
        `n_bootstraps`), and with the sensitivity analysis `sensitivity` (its pseudocounts).

    References
    ----------
    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Guo, W., Sarkar, S. K., & Peddada, S. D. (2010). Controlling false discoveries in multidimensional
    directional decisions, with applications to gene expression data on ordered categories.
    *Biometrics*, 66, 485–492.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> fit = mieco.ancombc2(study, formula="~ visit + ph", term="visit")
    >>> r = mieco.ancombc_global(fit)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc_global.html
    """


@native
def ancombc_pairwise(
    fit: Result,
    groups: str = DEFAULT,
    alpha: float = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = DEFAULT,
    cpus: int = DEFAULT,
) -> Result:
    """Post-hoc tests for ANCOM-BC and ANCOM-BC2.

    Multigroup tests on a fit from `ancombc()` or `ancombc2()`, for a categorical variable with three or
    more levels (Lin & Peddada 2024), as scikit-bio's `ANCOMBCResult` methods:

    - `ancombc_global()`: does the feature differ between any of the levels? A Wald-type test of all the
      variable's coefficients at once.
    - `ancombc_pairwise()`: every level against the reference, and every pair of the other levels, with
      the mixed directional false discovery rate (mdFDR) screened by the global test.
    - `ancombc_dunnett()`: every level against the reference only, with mdFDR screened by a bootstrapped
      global test (Dunnett's type).
    - `ancombc_trend()`: does the feature follow an ordered pattern across the levels (by default
      increasing or decreasing)? Constrained estimates, with a bootstrapped p-value.

    Parameters
    ----------
    fit : Result
        A result of `ancombc()` or `ancombc2()`.
    groups : str, optional
        The categorical variable to compare: the name of a main-effect term of the fit's formula with at
        least three levels. Default: that of `fit`.
    alpha : float, optional
        The significance level of the adjusted p-values. Default: that of `fit`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, optional
        The adjustment of the p-values (any method of `stats::p.adjust()`): across the features for
        `ancombc_global()` and `ancombc_trend()`; within each feature, as the family-wise error control
        of mdFDR, for `ancombc_pairwise()` and `ancombc_dunnett()`. Default: that of `fit`.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc_pairwise`.

        A data frame of kind `"ancombc_global"`, `"ancombc_pairwise"`, `"ancombc_dunnett"` or
        `"ancombc_trend"` (see mieco_kinds), whose plots are described in ancombc_plots.

        `ancombc_global()` and `ancombc_trend()`: one row per feature, with `feature`,
        (`ancombc_trend()`: `pattern`, the pattern with the largest statistic,) `w` (the statistic),
        `p_value`, `p_adjusted` and `reject`.

        `ancombc_pairwise()` and `ancombc_dunnett()`: one row per feature and comparison, with
        `feature`, `comparison` (`"b - a"`: level b against level a; with no intercept, a level alone is
        its own coefficient), `log_fc`, `se`, `w`, `p_value`, `p_adjusted` and `reject`. As in
        scikit-bio and ANCOMBC, `p_value` is set to 1 for the features that the screening global test
        didn't find (and wherever it would be 0 or `NaN`), and `p_adjusted` is the mdFDR-adjusted value.

        When the fit was made with `sensitivity` (see `ancombc()`), each test is repeated on the fit at
        every pseudocount, and the table gains `passed_ss` (the decision is the same in every fit; for
        the trend test, the global test's decision, as in ANCOMBC) and `reject_robust` (`reject &
        passed_ss`), the decisions to use.

        Attributes: `method` (the fit's), `term` (`groups`, the term compared), `alpha`, `p_adjust`, for
        `ancombc_pairwise()` and `ancombc_dunnett()` `log_base` (`exp(1)`: `log_fc` is a natural log),
        for the bootstrapped tests `n_bootstraps` and `seed`, for `ancombc_trend()` `p_value_bound` (1 /
        `n_bootstraps`), and with the sensitivity analysis `sensitivity` (its pseudocounts).

    References
    ----------
    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Guo, W., Sarkar, S. K., & Peddada, S. D. (2010). Controlling false discoveries in multidimensional
    directional decisions, with applications to gene expression data on ordered categories.
    *Biometrics*, 66, 485–492.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> fit = mieco.ancombc2(study, formula="~ visit + ph", term="visit")
    >>> r = mieco.ancombc_pairwise(fit)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc_global.html
    """


@native
def ancombc_trend(
    fit: Result,
    groups: str = DEFAULT,
    alpha: float = DEFAULT,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = DEFAULT,
    patterns: Union[Union[float, Sequence[Any], Mapping[str, Any]], None] = None,
    nodes: Union[int, Sequence[int], None] = None,
    n_bootstraps: int = 100,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Post-hoc tests for ANCOM-BC and ANCOM-BC2.

    Multigroup tests on a fit from `ancombc()` or `ancombc2()`, for a categorical variable with three or
    more levels (Lin & Peddada 2024), as scikit-bio's `ANCOMBCResult` methods:

    - `ancombc_global()`: does the feature differ between any of the levels? A Wald-type test of all the
      variable's coefficients at once.
    - `ancombc_pairwise()`: every level against the reference, and every pair of the other levels, with
      the mixed directional false discovery rate (mdFDR) screened by the global test.
    - `ancombc_dunnett()`: every level against the reference only, with mdFDR screened by a bootstrapped
      global test (Dunnett's type).
    - `ancombc_trend()`: does the feature follow an ordered pattern across the levels (by default
      increasing or decreasing)? Constrained estimates, with a bootstrapped p-value.

    Parameters
    ----------
    fit : Result
        A result of `ancombc()` or `ancombc2()`.
    groups : str, optional
        The categorical variable to compare: the name of a main-effect term of the fit's formula with at
        least three levels. Default: that of `fit`.
    alpha : float, optional
        The significance level of the adjusted p-values. Default: that of `fit`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, optional
        The adjustment of the p-values (any method of `stats::p.adjust()`): across the features for
        `ancombc_global()` and `ancombc_trend()`; within each feature, as the family-wise error control
        of mdFDR, for `ancombc_pairwise()` and `ancombc_dunnett()`. Default: that of `fit`.
    patterns : one value, or a list or dict of them, default None
        The ordered patterns to test, as a named list of constraint matrices, each with one column per
        coefficient of `groups` (in the design's order) and one row per constraint `C %*% beta >= 0`.
        `None`: Two patterns: increasing and decreasing across the levels.
    nodes : int, or several, default None
        For each pattern, the coefficient (an index into the `groups` coefficients) whose contrast with
        the reference and with the last level gives the test statistic. `None`: The last coefficient,
        for every pattern. At least 1.
    n_bootstraps : int, default 100
        The number of bootstrap draws of the null statistics, per feature. At least 1 and at most 1e+07.
    seed : int, default 0
        An integer seed for the random draws.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `ancombc_trend`.

        A data frame of kind `"ancombc_global"`, `"ancombc_pairwise"`, `"ancombc_dunnett"` or
        `"ancombc_trend"` (see mieco_kinds), whose plots are described in ancombc_plots.

        `ancombc_global()` and `ancombc_trend()`: one row per feature, with `feature`,
        (`ancombc_trend()`: `pattern`, the pattern with the largest statistic,) `w` (the statistic),
        `p_value`, `p_adjusted` and `reject`.

        `ancombc_pairwise()` and `ancombc_dunnett()`: one row per feature and comparison, with
        `feature`, `comparison` (`"b - a"`: level b against level a; with no intercept, a level alone is
        its own coefficient), `log_fc`, `se`, `w`, `p_value`, `p_adjusted` and `reject`. As in
        scikit-bio and ANCOMBC, `p_value` is set to 1 for the features that the screening global test
        didn't find (and wherever it would be 0 or `NaN`), and `p_adjusted` is the mdFDR-adjusted value.

        When the fit was made with `sensitivity` (see `ancombc()`), each test is repeated on the fit at
        every pseudocount, and the table gains `passed_ss` (the decision is the same in every fit; for
        the trend test, the global test's decision, as in ANCOMBC) and `reject_robust` (`reject &
        passed_ss`), the decisions to use.

        Attributes: `method` (the fit's), `term` (`groups`, the term compared), `alpha`, `p_adjust`, for
        `ancombc_pairwise()` and `ancombc_dunnett()` `log_base` (`exp(1)`: `log_fc` is a natural log),
        for the bootstrapped tests `n_bootstraps` and `seed`, for `ancombc_trend()` `p_value_bound` (1 /
        `n_bootstraps`), and with the sensitivity analysis `sensitivity` (its pseudocounts).

    References
    ----------
    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Guo, W., Sarkar, S. K., & Peddada, S. D. (2010). Controlling false discoveries in multidimensional
    directional decisions, with applications to gene expression data on ordered categories.
    *Biometrics*, 66, 485–492.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> fit = mieco.ancombc2(study, formula="~ visit + ph", term="visit")
    >>> r = mieco.ancombc_trend(fit, n_bootstraps=50)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/ancombc_global.html
    """


@native
def corncob(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    phi_formula: Union[str, None] = None,
    lrt: bool = False,
    variability: bool = False,
    n_draws: int = 0,
    margin: Literal[1, 2] = 1,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    max_iters: int = 100,
    tol: float = 1e-10,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Beta-binomial Regression of Abundance and Variability (corncob).

    Tests each feature for differential abundance, and optionally for differential variability, with
    corncob's beta-binomial regression (Martin, Witten & Willis 2020): each feature's count out of its
    sample's total is beta-binomial, with its mean relative abundance and its over-dispersion each a
    logistic-linear model of the covariates. A feature's abundance is then tested while its variability
    is modelled, and the other way round.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    formula : str, default None
        The abundance model, a one-sided formula over the columns of `data`, such as `~ status + age`,
        or the same as a string (corncob's `formula`). `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    phi_formula : str, default None
        The variability (over-dispersion) model, a one-sided formula over the columns of `data`
        (corncob's `phi.formula`). `None`: The abundance model, `formula`.
    lrt : bool, default False
        `False` (the default) for Wald tests of the coefficients (from the observed information), `True`
        for likelihood ratio tests, each refitting the model without the coefficient (corncob's
        `test="Wald"` and `"LRT"`).
    variability : bool, default False
        `True` to also test the coefficients of `phi_formula` (differential variability), reported in
        the columns `phi_*`.
    n_draws : int, default 0
        `0` (the default) for the tests' asymptotic p-values, or the number of parametric bootstrap
        draws (corncob's `boot=True` with `B`): each test's statistic is recomputed on data drawn from
        the model fitted without the coefficient, and the p-value is (b + 1) / (B + 1), b the draws at
        least as extreme as the data. At least 0 and at most 1e+07.
    margin : {1, 2}, default 1
        The margin containing samples.
    alpha : float, default 0.05
        The significance level behind `reject` (and `phi_reject`). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values over features, per covariate (and separately for the variability
        tests): `"BH"` (the default; corncob's `fdr="fdr"`) or any other method of `stats::p.adjust()`.
    max_iters : int, default 100
        The most Newton iterations of each fit. At least 1 and at most 1e+09.
    tol : float, default 1e-10
        The fits stop when a Newton step would raise the log-likelihood by less than `tol` (and take
        that step). Above 0.
    seed : int, default 0
        An integer seed for the bootstrap draws.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `corncob`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["corncob", "da", "features"]` (see mieco_kinds; its plots are described
        in corncob_plots) with a row per feature and covariate (every column of the abundance design but
        the intercept; with `variability=True`, also those of the variability design that the abundance
        design lacks), in the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"statussick"`, `"age"`).
        - `estimate`: the abundance coefficient, a log odds ratio (logit scale): for a rare feature,
          close to the natural log fold change of its relative abundance.
        - `se`: its standard error.
        - `statistic`: the Wald statistic z, or with `lrt=True` the likelihood ratio 2 (l_1 - l_0).
        - `p_value`: its p-value (normal, χ²_1, or the bootstrap's).
        - `p_adjusted`: adjusted with `p_adjust`, per covariate.
        - `reject`: `p_adjusted < alpha` (`False` where `NA`).
        - With `variability=True`: `phi_estimate`, `phi_se`, `phi_statistic`, `phi_p_value`,
          `phi_p_adjusted` and `phi_reject`, the same for the coefficient of the variability model
          (logit of the over-dispersion φ).
        - `reason`: why a feature has no tests (`NA` when it has them): `"zero"` (zero in every sample),
          `"separated"` (its presence is perfectly predicted by a design, so its estimates are infinite;
          corncob's discriminant taxa), `"not converged"`, or, with `variability=True`, `"no
          over-dispersion"` (it has the tests of abundance and lacks one of variability).

        Attributes: `method` (`"corncob"`), `formula`, `phi_formula`, `term` (the term of interest, or
        `None`), `design` and `phi_design` (the model matrices), `test` (`"wald"` or `"lrt"`),
        `variability`, `n_draws`, `seed`, `alpha`, `p_adjust`, `log_base` (`NA`: the effects are on the
        logit scale), `depth` (each sample's total, named by sample), and per feature (named by
        feature): `loglik` (the log-likelihood, with the binomial coefficients), `converged`, `coef_phi`
        (the variability model's coefficients, a feature × column matrix, with `se_phi`; `NA` for a
        coefficient without a finite estimate) and `mean` (the log10 mean relative abundance). With
        `n_draws`, `n_draws_used` (feature × test: the draws whose fits could be used; draws whose
        presence pattern makes a design separable are left out).

    References
    ----------
    Martin, B. D., Witten, D., & Willis, A. D. (2020). Modeling microbial abundances and dysbiosis with
    beta-binomial regression. *Annals of Applied Statistics*, 14(1), 94-115.
    https://doi.org/10.1214/19-AOAS1283

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial differential abundance analysis
    methods: current status and potential solutions. *Microbiome*, 10, 130.
    https://doi.org/10.1186/s40168-022-01320-0

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.corncob(study, formula="~ diet + ph")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/corncob.html
    """


@native
def da_lm(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    by: Literal["onedf", "margin", "terms", "joint", "overall", "random"] = "onedf",
    pairwise: bool = False,
    at: Union[float, Union[float, Sequence[Any], Mapping[str, Any]], Sequence[float], None] = None,
    trend: Union[Columns, None] = None,
    mu: float = 0,
    alternative: Literal["two.sided", "less", "greater"] = "two.sided",
    margin: Literal[1, 2] = 1,
    norm: str = "clr",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    conf_level: float = 0.95,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    statistic: Literal["f", "lrt", "wald"] = "f",
    reml: bool = True,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Linear Model.

    Tests each feature of a normalized count table for differential abundance with a classical test:
    Wilcoxon's rank-sum test (`da_wilcoxon()`), Welch's t-test (`da_ttest()`), or a linear model
    (`da_lm()`), with the p-values adjusted for testing every feature. Each gives, feature by feature,
    the results of base R's `stats::wilcox.test()`, `stats::t.test()` or `stats::lm()`, computed in
    parallel C from a sparse table without a dense copy. They are `alpha_wilcoxon()`, `alpha_ttest()`
    and `alpha_lm()` run on every feature's transformed values: the same code, so `da_lm()` also takes a
    random intercept, `(1 | subject)`, or random slopes, `(day | subject)`, F-tests of whole terms
    (`by`), and each feature's model means and pairwise comparisons (`pairwise`, `at`, `trend`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`; not used with `formula`. `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest (the one `plot()` shows by default), a variable
        of `data` that is a term of `formula`. `None` (the default) for the first term.
    by : {"onedf", "margin", "terms", "joint", "overall", "random"}, default "onedf"
        What to test, as `alpha_lm()`'s `by`.
    pairwise : bool, default False
        If `True`, also compare every pair of the term of interest's levels (`term`, or `groups`),
        feature by feature, within each feature's fitted model, as `alpha_lm()`'s `pairwise` (emmeans'
        `pairs()`): the `pairwise` attribute, and each level's model mean in the `means` attribute (see
        "Model means, slopes and pairs" in `alpha_lm()`).
    at : float or one value, or a list or dict of them, or several, default None
        Where to take the model means and pairs, as `alpha_lm()`'s `at`: positions on the x-axis, such
        as `at=[7, 28]`, or a list naming variables, such as `at = list(day = [7, 28], diet = "high")`.
        `None` (the default): where the comparison depends on a numeric variable, at its median.
    trend : str or list of str, default None
        The name of a numeric variable of `formula`, such as `trend="day"`, for the slopes along it
        (each level's, and their pairwise differences) instead of the means, as `alpha_lm()`'s (emmeans'
        `emtrends()`). `None` (the default) compares means.
    mu : float, default 0
        The value that the coefficients (`by="onedf"`), the model means or slopes, and their pairwise
        differences are tested against.
    alternative : {"two.sided", "less", "greater"}, default "two.sided"
        With `mu`: `"two.sided"` (the default), `"less"` or `"greater"`; one-sided tests get one-sided
        p-values and intervals, as `stats::t.test()`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "clr"
        How to transform each sample before testing: `"clr"` (the default), `"log"` (log relative
        abundance, "log-TSS"), `"rclr"`, `"percent"` (relative abundance, "TSS"), a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`),
        or any other choice of `normalize()` but `"chisq"`.
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every abundance before taking logs. `"auto"`
        (the default) adds nothing when `counts` has no zeros, else half the smallest value above zero,
        to two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the
        same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every feature (separately for each covariate or term, in
        `da_lm()`, and for each of its model means and pairs): any method of `stats::p.adjust()`
        (`"BH"`, the default, as mieco's other DA methods and the benchmarks below; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    statistic : {"f", "lrt", "wald"}, default "f"
        The statistic of the tests, as `alpha_lm()`'s.
    reml : bool, default True
        For mixed models: `True` (the default) to fit them by restricted maximum likelihood (REML),
        `False` by maximum likelihood (ML), as `lme4::lmer(REML = )`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `da_lm`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`,
        `"means"`, `"levels"`.

        A data frame with a row per feature (`da_lm()`: per feature and covariate, or term), in the
        order of `counts`, of kind `["da_wilcoxon", "da", "features"]`, `["da_ttest", "da", "features"]`
        or `["da_lm", "da", "features"]` (see mieco_kinds), whose plots are described in da_ttest_plots.
        Every result starts with `feature` (the feature's name, or its index as text) and ends with
        `p_value`, `p_adjusted` (adjusted with `p_adjust`), and `reject` (`p_adjusted <= alpha`; `False`
        where `NaN`). In between:

        - `da_wilcoxon()`: `w`, Wilcoxon's W (`wilcox.test()`'s statistic: the treatment's rank sum
          minus its smallest possible value); `auc`, W / (n_1 n_2), the probability that a treatment
          sample's value is above a reference sample's (ties count half); `median_diff`, the treatment's
          median minus the reference's; `gfc`, the generalized fold change (see **Generalized fold
          change**); and `mean`, the mean of both groups' values. With `strata`, `w` is the stratified
          test's statistic (see `strata_method`), followed by its `z`, and `auc` is within strata (the
          strata's U summed, over their n_1 n_2 summed). With `subjects`: `v`, Wilcoxon's signed rank
          statistic V (the sum of the ranks of the absolute differences that are positive);
          `median_diff`, the median of the differences; `gfc`; `mean`.
        - `da_ttest()`: `diff`, the treatment's mean minus the reference's; `ci_lower`, `ci_upper`, its
          confidence interval; `t`; `dof`, the degrees of freedom (Welch-Satterthwaite's, or n_1 + n_2 -
          2); `pooled_sd`, the pooled within-group standard deviation; and `mean`, the mean of both
          groups' values. With `subjects`: `diff` is the mean difference, `dof` is n - 1, and `sd_diff`,
          the differences' standard deviation, replaces `pooled_sd`.
        - `da_lm()`: by `"onedf"`, `covariate`, the design column (`"(Intercept)"` first, then as
          `stats::model.matrix()` names them); `estimate`, its coefficient; `se`; `t`; for mixed models
          `dof` (Satterthwaite's degrees of freedom, or with random slopes Kenward-Roger's, which differ
          by coefficient); and `ci_lower`, `ci_upper`. Coefficients that can't be estimated (an aliased
          column, as `lm()`'s `NA`) are `NaN`. By `"margin"`, `"terms"` or `"joint"`, `term` (for
          `"joint"`, the terms tested, such as `"group + group:splines::ns(day, 3)"`), `df`, `sum_sq`,
          `mean_sq`, `f` (the F statistic), `den_df` (its denominator degrees of freedom); by
          `"overall"`, `df`, `den_df` and `f`. Unlike `alpha_lm()`, `"terms"` has no `"Residuals"` rows:
          their degrees of freedom and standard deviation are the `dof` and `resid_sd` attributes. By
          `"random"`, as `alpha_lm()`'s without its `"<none>"` rows (the model's own likelihood is in
          the attributes): `term` (the random term removed or reduced), `n_params`, `log_lik`, `aic` (of
          the reduced model), `lrt`, `df`. With `statistic="lrt"`, the tests of fixed terms have the
          same columns (of the model each test compares against); with `statistic="wald"`, `term`, `df`,
          `chisq` (by `"overall"`, no `term`), and by `"onedf"` `z` replaces `t`, with no `dof`. With
          `pairwise=True`, the `pairwise` attribute has `alpha_lm()`'s pairs for each feature:
          `feature`, a column per variable that `at` sets, `group1`, `group2`, `estimate` (the
          difference between the two levels' model means, or slopes with `trend`, in the units of
          `norm`), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`, `p_value`, then `p_adjusted`
          (adjusted over the features, for each pair at each `at` value) and `reject`. With `pairwise`,
          `at` or `trend`, the `means` attribute has `feature`, the `at` columns, `group` (each level of
          the term of interest, when categorical), `estimate` (the model mean, or slope), `se`, `dof`,
          `t`, `ci_lower`, `ci_upper`, `p_value`, `p_adjusted` (over the features, for each mean) and
          `reject`. Rows are by feature, then pair or mean. With `statistic="wald"`, `z` replaces `t`,
          with no `dof`. These tables are plain data frames: `da_table()` and the plots read the main
          table only.

        Effects are differences in the units of `norm`: of natural logs for `"clr"`, `"rclr"` and
        `"log"` (log fold changes; `"clr"` and `"rclr"` relative to each sample's geometric mean), of
        proportions for `"percent"`.

        Attributes: `method` (the function's name), `norm`, `pseudocount`, `alpha`, `p_adjust`,
        `log_base` (`exp(1)` for the log norms, `NA` otherwise), and for `da_wilcoxon()` and
        `da_ttest()`: `contrast` (the treatment and reference groups; the reference is `NA` when all
        other samples were pooled) and `n` (the number of samples on each side; with `subjects`, of
        pairs), `paired` (`True` with `subjects`) and `strata_method` (with `strata`); `da_wilcoxon()`:
        `gfc_probs`; `da_ttest()` and `da_lm()`: `conf_level`; `da_ttest()`: `var_equal`; `da_lm()`:
        `formula`, `term` (the term of interest: the `term` argument, or the variable of `groups`;
        `None` with `formula` and no `term`), `by`, `statistic` (when not `"f"`, nor `by="random"`),
        `mu` and `alternative` (when not `0` and `"two.sided"`), `trend`, `means` and `pairwise`
        (above), `design` (the model matrix), and per feature (named by feature): `dof` (the residual
        degrees of freedom; linear models), `mean` (the mean of its transformed values) and `resid_sd`
        (the residual standard deviation, `sigma()` of its `lm()` or `lmer()`), `log_lik`, `n_params`,
        `aic` and `bic` (as `alpha_lm()`'s: `logLik()`, its parameters, `AIC()` and `BIC()` of the
        feature's `lm()` or `lmer()`); for mixed models also `reml` (`True` for REML fits), `random`
        (the subjects' variable) and per feature `random_sd` (the random intercept's standard
        deviation), or with random slopes `random_effects` (a data frame as `alpha_lm()`'s, with a
        `feature` column).

    References
    ----------
    Streitberg, B., & Rohmel, J. (1986). Exact distributions for permutation and rank tests: an
    introduction to some recently published algorithms. *Statistical Software Newsletter*, 12, 10-17.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of fecal metagenomes reveals global
    microbial signatures that are specific for colorectal cancer. *Nature Medicine*, 25, 679-689.
    https://doi.org/10.1038/s41591-019-0406-6

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.da_lm(study, formula="~ diet + (1 | subject)", term="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_wilcoxon.html
    """


@native
def da_sensitivity(
    counts: Counts,
    test: str,
    crossed: bool = False,
    **kwargs: Any,
) -> Result:
    """Sensitivity of a Differential Abundance Analysis.

    Reruns a differential-abundance (DA) method of `da_test()` over the settings that have no right
    value (the pseudocount, the treatment of zeros, the normalization, the assumed variation in total
    load) and reports, feature by feature, whether its decision holds in every run.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    test : str
        The name of a DA method, as for `da_test()`, that has settings to vary (see Settings): any but
        `indicator_species()` and `metagenomeseq_zig()`.
    **kwargs
        The base run: everything `da_test()` takes after `test` (`groups`, `data`, `given`, `formula`)
        and the method's own arguments (`alpha`, `p_adjust`, `seed`, `cpus`, ...).
    crossed : bool, default False
        `False` (the default) to vary one setting at a time around the base run; `True` for every
        combination of the settings.

    Returns
    -------
    Result
        Of kind `da_sensitivity`.

        A data frame of kind `"da_sensitivity"` (see mieco_kinds; its plots are described in
        da_sensitivity_plots), one row per feature (and covariate, for the model methods) and run, with
        columns:

        - `feature`: the feature's name, as in the method's result.
        - `covariate`: for the model methods, the column of the design (for `fastancom()`, the
          comparison); every covariate but the intercept is kept. `NA` for the group methods.
        - `run`: the run's number, `0` for the base run.
        - `parameter`: what the run changed: `"base"`, the setting's name (`"pseudocount"`, `"zeros"`,
          `"norm"`, ...), or, with `crossed=True`, `"crossed"` for runs that change more than one.
        - `setting`: the run's setting in words, e.g. `"pseudocount = 0.5"`, `"zeros = mult"`,
          `"pseudocount = 0.5, scale_sd = 1"`, or `"base"`.
        - `effect`: the method's effect size, the column of its result named by `effect` in
          `list_da_tests()` (`log_fc`, `log2_fc`, `median_diff`, `diff`, `estimate`, ...); `NA` for
          `ancom()`, which has none.
        - `p_adjusted`: the method's adjusted p-value (`NA` for `ancom()`).
        - `reject`: the method's own decision, its `reject` column (for ANCOM-BC, not `reject_robust`).

        Attributes:

        - `method`: the method's id, e.g. `"ancombc2"`.
        - `effect_name`: the name of the method's effect column (`NA` for ANCOM).
        - `alpha`: the base run's significance level.
        - `log_base`: the base of the effects' logs (`exp(1)`, `2`, or `NA` when the effects are not
          logs).
        - `covariate`: for the model methods, the covariate of the term of interest (the first column of
          `groups`'s term, else the first covariate that isn't the intercept), which `plot()` shows by
          default; `None` for the group methods.
        - `runs`: a data frame of the runs, with columns `run`, `parameter`, a column for each setting
          varied (`NA` where the run keeps the base run's) and `setting`.
        - `settings`: a list by setting varied of `values` (the values tried, in the order given, `NA`
          for the base run's) and `base` (the base run's value: the one given, else the method's
          default; `None` when the method works it out from the data, as for `pseudocount="auto"`).
        - `skipped`: a data frame of the runs skipped because they failed (see **The runs**), with the
          columns of `runs` but `run`, and `reason`, the error's message; no rows when none was.
        - `fits`: the method's result of every run, a list in run order (the base run first). This can
          take much memory: one full result per run.
        - `summary`: a data frame with a row per feature (and covariate): `feature`, `covariate`,
          `n_runs` (the runs with a result for it), `n_reject` (those that reject it), `prop_reject`
          (their proportion), `passed` (`True` when every run makes the same decision, rejected or not;
          `NA` when none tested it, as `rademu()`'s `score_tests` can say), `robust` (`passed` and
          rejected in the base run: the decisions to report), and `sign_stable` (`True` when the effect
          has the same sign in every run where it is finite; `NA` without effects).

    References
    ----------
    Lin, H., & Peddada, S. D. (2024). Multigroup analysis of compositions of microbiomes with covariate
    adjustments and repeated measures. *Nature Methods*, 21, 83-91.
    https://doi.org/10.1038/s41592-023-02092-7

    Nixon, M. P., Gloor, G. B., & Silverman, J. D. (2025). Incorporating scale uncertainty in microbiome
    and gene expression analysis as an extension of normalization. *Genome Biology*, 26, 139.
    https://doi.org/10.1186/s13059-025-03609-3

    Dos Santos, S. J., Murariu, A. C., Silverman, J. D., & Gloor, G. B. (2026). Not every gene is
    special: modelling scale controls the false discovery rate when analysing high-throughput sequencing
    data. *PLOS Computational Biology*, 22(9), e1014728. https://doi.org/10.1371/journal.pcbi.1014728

    McGovern, K. C., Nixon, M. P., & Silverman, J. D. (2023). Addressing erroneous scale assumptions in
    microbe and gene set enrichment analysis. *PLoS Computational Biology*, 19(11), e1011659.
    https://doi.org/10.1371/journal.pcbi.1011659

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.da_sensitivity(study, test="da_ttest", groups="diet", pseudocount=[0.1, 0.5, 1])
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_sensitivity.html
    """


@native
def da_table(
    x: Result,
) -> Result:
    """One Table from Any Differential Abundance Result.

    Every differential-abundance method of `da_test()` returns a data frame of kind `da` (see
    mieco_kinds) with its own columns: the effect is `log2_fc` for one method, `median_diff` or
    `lda_score` for another. `da_table()` returns the same six columns for all of them, so that code
    written for one method works for every method, including ones added later.

    Parameters
    ----------
    x : Result
        A result of `da_test()` or of any of its methods (of kind `da`).

    Returns
    -------
    Result
        What the function gives, as R has it.

        A data frame with a row per feature (and per covariate, for the model methods, the intercept
        left out), in the order of `x`:

        - `feature`: the feature's name.
        - `covariate`: the design column, for the model methods; else `NA`. For the F-tests of `da_lm()`
          (`by` other than `"onedf"`), the term tested (`NA` for `by="overall"`).
        - `effect`: the method's effect size, the column of `x` that `list_da_tests()` names in `effect`
          (`NA` for a method with none, `ancom()`). For the F-tests of `da_lm()`, the F statistic (`f`),
          which has no direction; for its likelihood-ratio tests (`by="random"`, or `statistic="lrt"`),
          their statistic (`lrt`); for its Wald tests of terms (`statistic="wald"`), the chi-square
          (`chisq`).
        - `p_value`, `p_adjusted`: the p-value and its adjustment (`NA` for `ancom()`, which has
          neither).
        - `reject`: the method's own decision.

        Of a result made with `split` (mieco_split), the rows of every level, with the split column
        first and `reason` last. (Such a table has several rows per feature: draw the split result
        itself, not its `da_table()`.)

        Attributes: `method` (the method's id), `effect_name` (the name of the effect's column in `x`,
        or `NA`), `log_base` (the base of the effect's logs, or `NA`), `alpha` and `p_adjust`.

        It is a plain data frame, and `plot_volcano()` and `plot_rank()` draw it (see da_plots). For
        `da_lm()`, it is the main table's (by `by`); the model means and pairs (`pairwise=True`) are
        attributes of the result, tables of their own, which `da_table()` does not read.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> da = mieco.linda(study, formula="~ diet")
    >>> r = mieco.da_table(da)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_table.html
    """


@native
def da_test(
    counts: Counts,
    test: str,
    groups: Union[Samples, None] = None,
    data: Union[Metadata, None] = None,
    given: Union[Columns, None] = None,
    formula: Union[str, None] = None,
    split: Union[Samples, None] = None,
    **kwargs: Any,
) -> Result:
    """Differential Abundance Testing.

    Runs any of mieco's differential-abundance (DA) methods by name, as `count_ord()` does for
    ordinations, with one convention for the groups or model to compare.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    test : str
        The name of a DA method: `"ancom"`, `"ancombc"`, `"ancombc2"`, `"corncob"`, `"da_lm"`,
        `"da_ttest"`, `"da_wilcoxon"`, `"deseq2"`, `"deseq2_lrt"`, `"dirmult_lm"`, `"dirmult_ttest"`,
        `"edger"`, `"edger_exact"`, `"edger_lrt"`, `"fastancom"`, `"indicator_species"`, `"lefse"`,
        `"limma"`, `"limma_voom"`, `"linda"`, `"maaslin2"`, `"maaslin3"`, `"metagenomeseq"`,
        `"metagenomeseq_zig"`, or `"rademu"`.
    groups : name of a column of the metadata, or one value per sample, default None
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
        `None`: No groups.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with a row per sample, matched to the samples of `counts` by
        name when both have names, else by position. `None`: No metadata: variables are given as values,
        one per sample, not as column names.
    given : str or list of str, default None
        For a model method (`design="model"` in `list_da_tests()`), the covariates to adjust for: column
        names of `data`. `None`: Nothing adjusted for.
    **kwargs
        Further arguments for the method's function, such as `margin`, `alpha`, `p_adjust`, `cpus`,
        `contrast` (`da_ttest()`, `da_wilcoxon()`, `dirmult_ttest()`), `subjects` (`da_ttest()`,
        `da_wilcoxon()`, `rademu()`), `strata` (`da_wilcoxon()`), `norm`, `pseudocount` and `zeros` (the
        methods that take a table without zeros).
    formula : str, default None
        Instead of `given`, for a model with interactions, transformed variables or random effects: a
        one-sided formula over the columns of `data`, such as `~ status * age`. `None`: Not given: the
        model is `groups`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`; `split_adjust`, in `...`, says how the p-values are
        adjusted. `None` (the default) for one analysis of all the samples.

    Returns
    -------
    Result
        Of kind `da_lm`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"pairwise"`,
        `"means"`, `"levels"`.

        The method's result, unchanged: `da_test(counts, "ancombc2", ...)` is identical to
        `ancombc2(counts, ...)`, attributes included. Every result is a mieco result: a data frame with
        a row per feature (and covariate, for the model methods), of kind `da` after its own kind (such
        as `["ancombc", "da", "features"]`; see mieco_kinds), with a `method` attribute, the method's
        id. Its history (`x.attrs[".mieco"]$history`) records the method's call, not `da_test()`'s. The
        plots of each method's results are described on its page, such as da_ttest_plots. The columns
        `feature` and `reject` are always there, and `p_value` and `p_adjusted` for every method but
        `ancom()`; `da_table()` gives the same columns for all.

    References
    ----------
    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.da_test(study, test="linda", groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_test.html
    """


@native
def da_ttest(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    subjects: Union[Samples, None] = DEFAULT,
    margin: Literal[1, 2] = 1,
    norm: str = "clr",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    var_equal: bool = False,
    conf_level: float = 0.95,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Welch t-test.

    Tests each feature of a normalized count table for differential abundance with a classical test:
    Wilcoxon's rank-sum test (`da_wilcoxon()`), Welch's t-test (`da_ttest()`), or a linear model
    (`da_lm()`), with the p-values adjusted for testing every feature. Each gives, feature by feature,
    the results of base R's `stats::wilcox.test()`, `stats::t.test()` or `stats::lm()`, computed in
    parallel C from a sparse table without a dense copy. They are `alpha_wilcoxon()`, `alpha_ttest()`
    and `alpha_lm()` run on every feature's transformed values: the same code, so `da_lm()` also takes a
    random intercept, `(1 | subject)`, or random slopes, `(day | subject)`, F-tests of whole terms
    (`by`), and each feature's model means and pairwise comparisons (`pairwise`, `at`, `trend`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    contrast : str or list of str, default None
        Which samples to compare, as `c(treatment, reference)`, two values of `groups`. `None`: With
        `None` (the default), the treatment is the first group (in sorted order, or a factor's first
        level) and the reference is all other samples, as for `dirmult_ttest()`.
    subjects : name of a column of the metadata, or one value per sample, default None
        For a paired test (before and after, two body sites of one person, twins), each sample's
        subject: the name of a column of `data`, or a vector with one value per sample, by the same rule
        as `groups`. `None` (the default) for independent groups. With `mieco.options.key_defaults` on,
        a Dataset's `keys["subject"]` when left out.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "clr"
        How to transform each sample before testing: `"clr"` (the default), `"log"` (log relative
        abundance, "log-TSS"), `"rclr"`, `"percent"` (relative abundance, "TSS"), a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`),
        or any other choice of `normalize()` but `"chisq"`.
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every abundance before taking logs. `"auto"`
        (the default) adds nothing when `counts` has no zeros, else half the smallest value above zero,
        to two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the
        same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    var_equal : bool, default False
        `False` (the default) for Welch's t-test, `True` for Student's, with a pooled variance
        (`t.test()`'s `var.equal`).
    conf_level : float, default 0.95
        The confidence level of the intervals (`ci_lower`, `ci_upper`). Above 0 and below 1.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every feature (separately for each covariate or term, in
        `da_lm()`, and for each of its model means and pairs): any method of `stats::p.adjust()`
        (`"BH"`, the default, as mieco's other DA methods and the benchmarks below; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `da_ttest`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame with a row per feature (`da_lm()`: per feature and covariate, or term), in the
        order of `counts`, of kind `["da_wilcoxon", "da", "features"]`, `["da_ttest", "da", "features"]`
        or `["da_lm", "da", "features"]` (see mieco_kinds), whose plots are described in da_ttest_plots.
        Every result starts with `feature` (the feature's name, or its index as text) and ends with
        `p_value`, `p_adjusted` (adjusted with `p_adjust`), and `reject` (`p_adjusted <= alpha`; `False`
        where `NaN`). In between:

        - `da_wilcoxon()`: `w`, Wilcoxon's W (`wilcox.test()`'s statistic: the treatment's rank sum
          minus its smallest possible value); `auc`, W / (n_1 n_2), the probability that a treatment
          sample's value is above a reference sample's (ties count half); `median_diff`, the treatment's
          median minus the reference's; `gfc`, the generalized fold change (see **Generalized fold
          change**); and `mean`, the mean of both groups' values. With `strata`, `w` is the stratified
          test's statistic (see `strata_method`), followed by its `z`, and `auc` is within strata (the
          strata's U summed, over their n_1 n_2 summed). With `subjects`: `v`, Wilcoxon's signed rank
          statistic V (the sum of the ranks of the absolute differences that are positive);
          `median_diff`, the median of the differences; `gfc`; `mean`.
        - `da_ttest()`: `diff`, the treatment's mean minus the reference's; `ci_lower`, `ci_upper`, its
          confidence interval; `t`; `dof`, the degrees of freedom (Welch-Satterthwaite's, or n_1 + n_2 -
          2); `pooled_sd`, the pooled within-group standard deviation; and `mean`, the mean of both
          groups' values. With `subjects`: `diff` is the mean difference, `dof` is n - 1, and `sd_diff`,
          the differences' standard deviation, replaces `pooled_sd`.
        - `da_lm()`: by `"onedf"`, `covariate`, the design column (`"(Intercept)"` first, then as
          `stats::model.matrix()` names them); `estimate`, its coefficient; `se`; `t`; for mixed models
          `dof` (Satterthwaite's degrees of freedom, or with random slopes Kenward-Roger's, which differ
          by coefficient); and `ci_lower`, `ci_upper`. Coefficients that can't be estimated (an aliased
          column, as `lm()`'s `NA`) are `NaN`. By `"margin"`, `"terms"` or `"joint"`, `term` (for
          `"joint"`, the terms tested, such as `"group + group:splines::ns(day, 3)"`), `df`, `sum_sq`,
          `mean_sq`, `f` (the F statistic), `den_df` (its denominator degrees of freedom); by
          `"overall"`, `df`, `den_df` and `f`. Unlike `alpha_lm()`, `"terms"` has no `"Residuals"` rows:
          their degrees of freedom and standard deviation are the `dof` and `resid_sd` attributes. By
          `"random"`, as `alpha_lm()`'s without its `"<none>"` rows (the model's own likelihood is in
          the attributes): `term` (the random term removed or reduced), `n_params`, `log_lik`, `aic` (of
          the reduced model), `lrt`, `df`. With `statistic="lrt"`, the tests of fixed terms have the
          same columns (of the model each test compares against); with `statistic="wald"`, `term`, `df`,
          `chisq` (by `"overall"`, no `term`), and by `"onedf"` `z` replaces `t`, with no `dof`. With
          `pairwise=True`, the `pairwise` attribute has `alpha_lm()`'s pairs for each feature:
          `feature`, a column per variable that `at` sets, `group1`, `group2`, `estimate` (the
          difference between the two levels' model means, or slopes with `trend`, in the units of
          `norm`), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`, `p_value`, then `p_adjusted`
          (adjusted over the features, for each pair at each `at` value) and `reject`. With `pairwise`,
          `at` or `trend`, the `means` attribute has `feature`, the `at` columns, `group` (each level of
          the term of interest, when categorical), `estimate` (the model mean, or slope), `se`, `dof`,
          `t`, `ci_lower`, `ci_upper`, `p_value`, `p_adjusted` (over the features, for each mean) and
          `reject`. Rows are by feature, then pair or mean. With `statistic="wald"`, `z` replaces `t`,
          with no `dof`. These tables are plain data frames: `da_table()` and the plots read the main
          table only.

        Effects are differences in the units of `norm`: of natural logs for `"clr"`, `"rclr"` and
        `"log"` (log fold changes; `"clr"` and `"rclr"` relative to each sample's geometric mean), of
        proportions for `"percent"`.

        Attributes: `method` (the function's name), `norm`, `pseudocount`, `alpha`, `p_adjust`,
        `log_base` (`exp(1)` for the log norms, `NA` otherwise), and for `da_wilcoxon()` and
        `da_ttest()`: `contrast` (the treatment and reference groups; the reference is `NA` when all
        other samples were pooled) and `n` (the number of samples on each side; with `subjects`, of
        pairs), `paired` (`True` with `subjects`) and `strata_method` (with `strata`); `da_wilcoxon()`:
        `gfc_probs`; `da_ttest()` and `da_lm()`: `conf_level`; `da_ttest()`: `var_equal`; `da_lm()`:
        `formula`, `term` (the term of interest: the `term` argument, or the variable of `groups`;
        `None` with `formula` and no `term`), `by`, `statistic` (when not `"f"`, nor `by="random"`),
        `mu` and `alternative` (when not `0` and `"two.sided"`), `trend`, `means` and `pairwise`
        (above), `design` (the model matrix), and per feature (named by feature): `dof` (the residual
        degrees of freedom; linear models), `mean` (the mean of its transformed values) and `resid_sd`
        (the residual standard deviation, `sigma()` of its `lm()` or `lmer()`), `log_lik`, `n_params`,
        `aic` and `bic` (as `alpha_lm()`'s: `logLik()`, its parameters, `AIC()` and `BIC()` of the
        feature's `lm()` or `lmer()`); for mixed models also `reml` (`True` for REML fits), `random`
        (the subjects' variable) and per feature `random_sd` (the random intercept's standard
        deviation), or with random slopes `random_effects` (a data frame as `alpha_lm()`'s, with a
        `feature` column).

    References
    ----------
    Streitberg, B., & Rohmel, J. (1986). Exact distributions for permutation and rank tests: an
    introduction to some recently published algorithms. *Statistical Software Newsletter*, 12, 10-17.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of fecal metagenomes reveals global
    microbial signatures that are specific for colorectal cancer. *Nature Medicine*, 25, 679-689.
    https://doi.org/10.1038/s41591-019-0406-6

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.da_ttest(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_wilcoxon.html
    """


@native
def da_wilcoxon(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    subjects: Union[Samples, None] = DEFAULT,
    strata: Union[Samples, None] = None,
    strata_method: Literal["coin", "within", "van_elteren"] = "coin",
    margin: Literal[1, 2] = 1,
    norm: str = "clr",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    gfc_probs: Union[float, Sequence[float]] = DEFAULT,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Wilcoxon Rank-Sum Test.

    Tests each feature of a normalized count table for differential abundance with a classical test:
    Wilcoxon's rank-sum test (`da_wilcoxon()`), Welch's t-test (`da_ttest()`), or a linear model
    (`da_lm()`), with the p-values adjusted for testing every feature. Each gives, feature by feature,
    the results of base R's `stats::wilcox.test()`, `stats::t.test()` or `stats::lm()`, computed in
    parallel C from a sparse table without a dense copy. They are `alpha_wilcoxon()`, `alpha_ttest()`
    and `alpha_lm()` run on every feature's transformed values: the same code, so `da_lm()` also takes a
    random intercept, `(1 | subject)`, or random slopes, `(day | subject)`, F-tests of whole terms
    (`by`), and each feature's model means and pairwise comparisons (`pairwise`, `at`, `trend`).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    contrast : str or list of str, default None
        Which samples to compare, as `c(treatment, reference)`, two values of `groups`. `None`: With
        `None` (the default), the treatment is the first group (in sorted order, or a factor's first
        level) and the reference is all other samples, as for `dirmult_ttest()`.
    subjects : name of a column of the metadata, or one value per sample, default None
        For a paired test (before and after, two body sites of one person, twins), each sample's
        subject: the name of a column of `data`, or a vector with one value per sample, by the same rule
        as `groups`. `None` (the default) for independent groups. With `mieco.options.key_defaults` on,
        a Dataset's `keys["subject"]` when left out.
    strata : name of a column of the metadata, or one value per sample, default None
        For a stratified (blocked) test, each sample's stratum (study, batch, country), as `subjects`:
        each feature is ranked within each stratum, and the strata's statistics combined, so that a
        difference between studies can't pass for a difference between groups, as in the meta-analyses
        of Wirbel et al. (2019). `None`: Unstratified: the groups are compared over all samples.
    strata_method : {"coin", "within", "van_elteren"}, default "coin"
        With `strata`: which stratified test, as `alpha_wilcoxon()`'s: `"coin"` (the default; coin's
        `wilcox_test(y ~ g | stratum)`, as Wirbel et al. 2019), `"within"` (ranks within strata) or
        `"van_elteren"` (ranks within strata, weighted by 1 / (N_b + 1)).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "clr"
        How to transform each sample before testing: `"clr"` (the default), `"log"` (log relative
        abundance, "log-TSS"), `"rclr"`, `"percent"` (relative abundance, "TSS"), a library-size
        normalization (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`),
        or any other choice of `normalize()` but `"chisq"`.
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every abundance before taking logs. `"auto"`
        (the default) adds nothing when `counts` has no zeros, else half the smallest value above zero,
        to two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the
        same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    gfc_probs : float, or several, optional
        The quantiles of the generalized fold change (`gfc`), probabilities from 0 to 1. Default: 0.1,
        0.15, ..., 0.9. At least 0 and at most 1.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every feature (separately for each covariate or term, in
        `da_lm()`, and for each of its model means and pairs): any method of `stats::p.adjust()`
        (`"BH"`, the default, as mieco's other DA methods and the benchmarks below; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `da_wilcoxon`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame with a row per feature (`da_lm()`: per feature and covariate, or term), in the
        order of `counts`, of kind `["da_wilcoxon", "da", "features"]`, `["da_ttest", "da", "features"]`
        or `["da_lm", "da", "features"]` (see mieco_kinds), whose plots are described in da_ttest_plots.
        Every result starts with `feature` (the feature's name, or its index as text) and ends with
        `p_value`, `p_adjusted` (adjusted with `p_adjust`), and `reject` (`p_adjusted <= alpha`; `False`
        where `NaN`). In between:

        - `da_wilcoxon()`: `w`, Wilcoxon's W (`wilcox.test()`'s statistic: the treatment's rank sum
          minus its smallest possible value); `auc`, W / (n_1 n_2), the probability that a treatment
          sample's value is above a reference sample's (ties count half); `median_diff`, the treatment's
          median minus the reference's; `gfc`, the generalized fold change (see **Generalized fold
          change**); and `mean`, the mean of both groups' values. With `strata`, `w` is the stratified
          test's statistic (see `strata_method`), followed by its `z`, and `auc` is within strata (the
          strata's U summed, over their n_1 n_2 summed). With `subjects`: `v`, Wilcoxon's signed rank
          statistic V (the sum of the ranks of the absolute differences that are positive);
          `median_diff`, the median of the differences; `gfc`; `mean`.
        - `da_ttest()`: `diff`, the treatment's mean minus the reference's; `ci_lower`, `ci_upper`, its
          confidence interval; `t`; `dof`, the degrees of freedom (Welch-Satterthwaite's, or n_1 + n_2 -
          2); `pooled_sd`, the pooled within-group standard deviation; and `mean`, the mean of both
          groups' values. With `subjects`: `diff` is the mean difference, `dof` is n - 1, and `sd_diff`,
          the differences' standard deviation, replaces `pooled_sd`.
        - `da_lm()`: by `"onedf"`, `covariate`, the design column (`"(Intercept)"` first, then as
          `stats::model.matrix()` names them); `estimate`, its coefficient; `se`; `t`; for mixed models
          `dof` (Satterthwaite's degrees of freedom, or with random slopes Kenward-Roger's, which differ
          by coefficient); and `ci_lower`, `ci_upper`. Coefficients that can't be estimated (an aliased
          column, as `lm()`'s `NA`) are `NaN`. By `"margin"`, `"terms"` or `"joint"`, `term` (for
          `"joint"`, the terms tested, such as `"group + group:splines::ns(day, 3)"`), `df`, `sum_sq`,
          `mean_sq`, `f` (the F statistic), `den_df` (its denominator degrees of freedom); by
          `"overall"`, `df`, `den_df` and `f`. Unlike `alpha_lm()`, `"terms"` has no `"Residuals"` rows:
          their degrees of freedom and standard deviation are the `dof` and `resid_sd` attributes. By
          `"random"`, as `alpha_lm()`'s without its `"<none>"` rows (the model's own likelihood is in
          the attributes): `term` (the random term removed or reduced), `n_params`, `log_lik`, `aic` (of
          the reduced model), `lrt`, `df`. With `statistic="lrt"`, the tests of fixed terms have the
          same columns (of the model each test compares against); with `statistic="wald"`, `term`, `df`,
          `chisq` (by `"overall"`, no `term`), and by `"onedf"` `z` replaces `t`, with no `dof`. With
          `pairwise=True`, the `pairwise` attribute has `alpha_lm()`'s pairs for each feature:
          `feature`, a column per variable that `at` sets, `group1`, `group2`, `estimate` (the
          difference between the two levels' model means, or slopes with `trend`, in the units of
          `norm`), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `cohen_d`, `p_value`, then `p_adjusted`
          (adjusted over the features, for each pair at each `at` value) and `reject`. With `pairwise`,
          `at` or `trend`, the `means` attribute has `feature`, the `at` columns, `group` (each level of
          the term of interest, when categorical), `estimate` (the model mean, or slope), `se`, `dof`,
          `t`, `ci_lower`, `ci_upper`, `p_value`, `p_adjusted` (over the features, for each mean) and
          `reject`. Rows are by feature, then pair or mean. With `statistic="wald"`, `z` replaces `t`,
          with no `dof`. These tables are plain data frames: `da_table()` and the plots read the main
          table only.

        Effects are differences in the units of `norm`: of natural logs for `"clr"`, `"rclr"` and
        `"log"` (log fold changes; `"clr"` and `"rclr"` relative to each sample's geometric mean), of
        proportions for `"percent"`.

        Attributes: `method` (the function's name), `norm`, `pseudocount`, `alpha`, `p_adjust`,
        `log_base` (`exp(1)` for the log norms, `NA` otherwise), and for `da_wilcoxon()` and
        `da_ttest()`: `contrast` (the treatment and reference groups; the reference is `NA` when all
        other samples were pooled) and `n` (the number of samples on each side; with `subjects`, of
        pairs), `paired` (`True` with `subjects`) and `strata_method` (with `strata`); `da_wilcoxon()`:
        `gfc_probs`; `da_ttest()` and `da_lm()`: `conf_level`; `da_ttest()`: `var_equal`; `da_lm()`:
        `formula`, `term` (the term of interest: the `term` argument, or the variable of `groups`;
        `None` with `formula` and no `term`), `by`, `statistic` (when not `"f"`, nor `by="random"`),
        `mu` and `alternative` (when not `0` and `"two.sided"`), `trend`, `means` and `pairwise`
        (above), `design` (the model matrix), and per feature (named by feature): `dof` (the residual
        degrees of freedom; linear models), `mean` (the mean of its transformed values) and `resid_sd`
        (the residual standard deviation, `sigma()` of its `lm()` or `lmer()`), `log_lik`, `n_params`,
        `aic` and `bic` (as `alpha_lm()`'s: `logLik()`, its parameters, `AIC()` and `BIC()` of the
        feature's `lm()` or `lmer()`); for mixed models also `reml` (`True` for REML fits), `random`
        (the subjects' variable) and per feature `random_sd` (the random intercept's standard
        deviation), or with random slopes `random_effects` (a data frame as `alpha_lm()`'s, with a
        `feature` column).

    References
    ----------
    Streitberg, B., & Rohmel, J. (1986). Exact distributions for permutation and rank tests: an
    introduction to some recently published algorithms. *Statistical Software Newsletter*, 12, 10-17.

    van Elteren, P. H. (1960). On the combination of independent two-sample tests of Wilcoxon. *Bulletin
    of the International Statistical Institute*, 37, 351-361.

    Wirbel, J., Pyl, P. T., Kartal, E., et al. (2019). Meta-analysis of fecal metagenomes reveals global
    microbial signatures that are specific for colorectal cancer. *Nature Medicine*, 25, 679-689.
    https://doi.org/10.1038/s41591-019-0406-6

    Wirbel, J., Zych, K., Essex, M., et al. (2021). Microbiome meta-analysis and cross-disease
    comparison enabled by the SIAMCAT machine learning toolbox. *Genome Biology*, 22, 93.
    https://doi.org/10.1186/s13059-021-02306-1

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.da_wilcoxon(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_wilcoxon.html
    """


@native
def deseq2(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: Literal["css", "tmm", "rle", "rle_poscounts", "gmpr", "iterate"] = "rle_poscounts",
    fit_type: Literal["parametric", "mean"] = "parametric",
    cooks: bool = True,
    refit_outliers: bool = True,
    min_replicates: int = 7,
    independent_filter: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    lfc_threshold: float = 0,
    alternative: Literal["two.sided", "equivalence", "greater", "less"] = "two.sided",
    shrink: Literal["none", "apeglm"] = "none",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """DESeq2.

    Tests each feature for differential abundance with DESeq2 (Love, Huber & Anders 2014): a negative
    binomial generalized linear model per feature, with sample size factors and a dispersion shrunk
    towards a trend shared by all features; Wald or likelihood ratio tests, outlier handling by Cook's
    distances, and independent filtering. Optionally, log fold changes shrunk with a heavy-tailed prior
    (apeglm's, Zhu et al. 2019).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    contrast : str or list of str, default None
        `None` (the default) for a row per feature and design column (every one but the intercept), or
        `c(treatment, reference)`: two levels of a factor of `formula` (`groups`, if it is one), for a
        row per feature with the log2 fold change of `treatment` over `reference` (DESeq2's
        `results(contrast = c(var, treatment, reference))`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"css", "tmm", "rle", "rle_poscounts", "gmpr", "iterate"}, default "rle_poscounts"
        The size factors: `"rle_poscounts"` (the default; DESeq2's `type="poscounts"`, which works when
        every feature has zeros, as in most microbiome tables), `"rle"` (DESeq2's default median of
        ratios, `type="ratio"`, which needs a feature that is non-zero in every sample), `"iterate"`
        (DESeq2's `type="iterate"`), any other size factor of `size_factors()` (`"css"`, `"tmm"`,
        `"gmpr"`), or a vector of positive size factors, one per sample.
    fit_type : {"parametric", "mean"}, default "parametric"
        The trend of the dispersions on the mean: `"parametric"` (the default; a_0 + a_1 / μ) or
        `"mean"` (a constant).
    cooks : bool, default True
        `True` (the default) to give a feature with an outlying count (by Cook's distance; see Outliers)
        the p-value `NA`.
    refit_outliers : bool, default True
        `True` (the default) to replace the outlying counts of samples in cells (design rows) with at
        least `min_replicates` samples and refit those features.
    min_replicates : int, default 7
        The smallest cell in which outliers are replaced (DESeq2's `minReplicatesForReplace`). At least
        1.
    independent_filter : bool, default True
        `True` (the default) to filter the features by their mean normalized count before adjusting the
        p-values (see Independent filtering).
    alpha : float, default 0.05
        The significance level behind `reject`, which also sets the target of the independent filtering
        (so it changes `p_adjusted` too). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values over features, per covariate: `"BH"` (the default, as DESeq2) or any
        other method of `stats::p.adjust()`.
    lfc_threshold : float, default 0
        A log2 fold change threshold for the Wald tests (DESeq2's `lfcThreshold`): see `alternative`. At
        least 0.
    alternative : {"two.sided", "equivalence", "greater", "less"}, default "two.sided"
        The alternative hypothesis of the Wald tests, for a log2 fold change β and `lfc_threshold` t:
        `"two.sided"` (the default; |β| > t, DESeq2's `"greaterAbs"`), `"equivalence"` (|β| < t,
        `"lessAbs"`), `"greater"` (β > t) or `"less"` (β < -t).
    shrink : {"none", "apeglm"}, default "none"
        `"none"` (the default) or `"apeglm"`, to add log fold changes shrunk with apeglm's adaptive
        Cauchy prior (see Shrinkage).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `deseq2`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["deseq2", "da", "features"]` (see mieco_kinds; its plots are described in
        deseq2_plots) with a row per feature and covariate (every design column but the intercept; one
        per feature with `contrast` or from `deseq2_lrt()`), in the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"statussick"`, `"age"`);
          with `contrast`, such as `"status: sick vs healthy"`; from `deseq2_lrt()`, the terms of
          `formula` that `reduced` drops (such as `"status"`).
        - `base_mean`: the mean of the feature's normalized counts.
        - `log2_fc`: the log2 fold change (the maximum likelihood estimate of the coefficient, or of the
          contrast). From `deseq2_lrt()`, of the last design column that `reduced` drops (or of
          `contrast`).
        - `lfc_se`: its standard error.
        - `stat`: the Wald statistic, or the likelihood ratio statistic.
        - `p_value`: its p-value; `NA` for features flagged by Cook's distance and those zero
          everywhere.
        - `p_adjusted`: adjusted with `p_adjust`, per covariate; `NA` also for the features below the
          independent filter's threshold.
        - `reject`: `p_adjusted < alpha` (`False` where `NA`).
        - With `shrink="apeglm"`: `log2_fc_shrunk` and `lfc_se_shrunk`, the posterior mode and standard
          deviation (log2).

        Attributes: `method` (`"deseq2"`), `formula`, `term` (the term of interest, or `None`),
        `contrast`, `design` (the model matrix), `norm`, `size_factors` (named by sample), `fit_type`
        (the trend used: it may have fallen back to `"mean"`), `trend` (its coefficients `c(a0, a1)`, or
        `c(mean = )`), `prior_var` (the prior variance of the log dispersions), `test`, `alpha`,
        `p_adjust`, `filter_threshold` (per covariate, the base mean below which features were filtered;
        `NA` without filtering), `log_base` (`2`), with `shrink`, `shrink_scale` (the Cauchy prior's
        scale, natural log, per covariate), and per feature (named by feature): `dispersion` (the final
        dispersion), `disp_gene` (gene-wise), `disp_trend`, `disp_map`, `disp_outlier` (kept its
        gene-wise dispersion), `cooks_outlier` (p-value set to `NA`), `refitted` (outliers replaced),
        `converged` and `mean` (the log2 base mean). `plot()` draws volcano, MA, forest, rank and
        dispersion plots of them (deseq2_plots).

    References
    ----------
    Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for
    RNA-seq data with DESeq2. *Genome Biology*, 15, 550. https://doi.org/10.1186/s13059-014-0550-8

    Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023). PyDESeq2: a python package for bulk
    RNA-seq differential expression analysis. *Bioinformatics*, 39(9), btad547.
    https://doi.org/10.1093/bioinformatics/btad547

    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior distributions for sequence count
    data: removing the noise and preserving large differences. *Bioinformatics*, 35, 2084-2092.
    https://doi.org/10.1093/bioinformatics/bty895

    Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering increases detection power for
    high-throughput experiments. *PNAS*, 107, 9546-9551. https://doi.org/10.1073/pnas.0914005107

    Cleveland, W. S. (1979). Robust locally weighted regression and smoothing scatterplots. *Journal of
    the American Statistical Association*, 74, 829-836. https://doi.org/10.1080/01621459.1979.10481038

    McMurdie, P. J., & Holmes, S. (2014). Waste not, want not: why rarefying microbiome data is
    inadmissible. *PLoS Computational Biology*, 10, e1003531.
    https://doi.org/10.1371/journal.pcbi.1003531

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.deseq2(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/deseq2.html
    """


@native
def deseq2_lrt(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    reduced: str = "~1",
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: Literal["css", "tmm", "rle", "rle_poscounts", "gmpr", "iterate"] = "rle_poscounts",
    fit_type: Literal["parametric", "mean"] = "parametric",
    cooks: bool = True,
    refit_outliers: bool = True,
    min_replicates: int = 7,
    independent_filter: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    shrink: Literal["none", "apeglm"] = "none",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """DESeq2 likelihood-ratio test.

    Tests each feature for differential abundance with DESeq2 (Love, Huber & Anders 2014): a negative
    binomial generalized linear model per feature, with sample size factors and a dispersion shrunk
    towards a trend shared by all features; Wald or likelihood ratio tests, outlier handling by Cook's
    distances, and independent filtering. Optionally, log fold changes shrunk with a heavy-tailed prior
    (apeglm's, Zhu et al. 2019).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    reduced : str, default "~1"
        The reduced model, a formula nested in `formula`, such as `~ 1` or `~ age`.
    contrast : str or list of str, default None
        `None` (the default) for a row per feature and design column (every one but the intercept), or
        `c(treatment, reference)`: two levels of a factor of `formula` (`groups`, if it is one), for a
        row per feature with the log2 fold change of `treatment` over `reference` (DESeq2's
        `results(contrast = c(var, treatment, reference))`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"css", "tmm", "rle", "rle_poscounts", "gmpr", "iterate"}, default "rle_poscounts"
        The size factors: `"rle_poscounts"` (the default; DESeq2's `type="poscounts"`, which works when
        every feature has zeros, as in most microbiome tables), `"rle"` (DESeq2's default median of
        ratios, `type="ratio"`, which needs a feature that is non-zero in every sample), `"iterate"`
        (DESeq2's `type="iterate"`), any other size factor of `size_factors()` (`"css"`, `"tmm"`,
        `"gmpr"`), or a vector of positive size factors, one per sample.
    fit_type : {"parametric", "mean"}, default "parametric"
        The trend of the dispersions on the mean: `"parametric"` (the default; a_0 + a_1 / μ) or
        `"mean"` (a constant).
    cooks : bool, default True
        `True` (the default) to give a feature with an outlying count (by Cook's distance; see Outliers)
        the p-value `NA`.
    refit_outliers : bool, default True
        `True` (the default) to replace the outlying counts of samples in cells (design rows) with at
        least `min_replicates` samples and refit those features.
    min_replicates : int, default 7
        The smallest cell in which outliers are replaced (DESeq2's `minReplicatesForReplace`). At least
        1.
    independent_filter : bool, default True
        `True` (the default) to filter the features by their mean normalized count before adjusting the
        p-values (see Independent filtering).
    alpha : float, default 0.05
        The significance level behind `reject`, which also sets the target of the independent filtering
        (so it changes `p_adjusted` too). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values over features, per covariate: `"BH"` (the default, as DESeq2) or any
        other method of `stats::p.adjust()`.
    shrink : {"none", "apeglm"}, default "none"
        `"none"` (the default) or `"apeglm"`, to add log fold changes shrunk with apeglm's adaptive
        Cauchy prior (see Shrinkage).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `deseq2`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["deseq2", "da", "features"]` (see mieco_kinds; its plots are described in
        deseq2_plots) with a row per feature and covariate (every design column but the intercept; one
        per feature with `contrast` or from `deseq2_lrt()`), in the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"statussick"`, `"age"`);
          with `contrast`, such as `"status: sick vs healthy"`; from `deseq2_lrt()`, the terms of
          `formula` that `reduced` drops (such as `"status"`).
        - `base_mean`: the mean of the feature's normalized counts.
        - `log2_fc`: the log2 fold change (the maximum likelihood estimate of the coefficient, or of the
          contrast). From `deseq2_lrt()`, of the last design column that `reduced` drops (or of
          `contrast`).
        - `lfc_se`: its standard error.
        - `stat`: the Wald statistic, or the likelihood ratio statistic.
        - `p_value`: its p-value; `NA` for features flagged by Cook's distance and those zero
          everywhere.
        - `p_adjusted`: adjusted with `p_adjust`, per covariate; `NA` also for the features below the
          independent filter's threshold.
        - `reject`: `p_adjusted < alpha` (`False` where `NA`).
        - With `shrink="apeglm"`: `log2_fc_shrunk` and `lfc_se_shrunk`, the posterior mode and standard
          deviation (log2).

        Attributes: `method` (`"deseq2"`), `formula`, `term` (the term of interest, or `None`),
        `contrast`, `design` (the model matrix), `norm`, `size_factors` (named by sample), `fit_type`
        (the trend used: it may have fallen back to `"mean"`), `trend` (its coefficients `c(a0, a1)`, or
        `c(mean = )`), `prior_var` (the prior variance of the log dispersions), `test`, `alpha`,
        `p_adjust`, `filter_threshold` (per covariate, the base mean below which features were filtered;
        `NA` without filtering), `log_base` (`2`), with `shrink`, `shrink_scale` (the Cauchy prior's
        scale, natural log, per covariate), and per feature (named by feature): `dispersion` (the final
        dispersion), `disp_gene` (gene-wise), `disp_trend`, `disp_map`, `disp_outlier` (kept its
        gene-wise dispersion), `cooks_outlier` (p-value set to `NA`), `refitted` (outliers replaced),
        `converged` and `mean` (the log2 base mean). `plot()` draws volcano, MA, forest, rank and
        dispersion plots of them (deseq2_plots).

    References
    ----------
    Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for
    RNA-seq data with DESeq2. *Genome Biology*, 15, 550. https://doi.org/10.1186/s13059-014-0550-8

    Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023). PyDESeq2: a python package for bulk
    RNA-seq differential expression analysis. *Bioinformatics*, 39(9), btad547.
    https://doi.org/10.1093/bioinformatics/btad547

    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior distributions for sequence count
    data: removing the noise and preserving large differences. *Bioinformatics*, 35, 2084-2092.
    https://doi.org/10.1093/bioinformatics/bty895

    Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering increases detection power for
    high-throughput experiments. *PNAS*, 107, 9546-9551. https://doi.org/10.1073/pnas.0914005107

    Cleveland, W. S. (1979). Robust locally weighted regression and smoothing scatterplots. *Journal of
    the American Statistical Association*, 74, 829-836. https://doi.org/10.1080/01621459.1979.10481038

    McMurdie, P. J., & Holmes, S. (2014). Waste not, want not: why rarefying microbiome data is
    inadmissible. *PLoS Computational Biology*, 10, e1003531.
    https://doi.org/10.1371/journal.pcbi.1003531

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.deseq2_lrt(study, formula="~ diet + run", reduced="~ run")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/deseq2.html
    """


@native
def dirmult_lm(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0.5,
    scale_model: Literal["clr", "tss"] = "clr",
    scale_sd: float = 0.5,
    load: Union[Samples, None] = None,
    load_sd: Union[Samples, float, Values, str, None] = None,
    n_draws: int = 1000,
    se_type: Literal["hc3", "hc0", "classical"] = "hc3",
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Dirichlet-multinomial linear models with scale models (ALDEx3).

    Fits a linear model to every feature's log abundance, carrying the uncertainty of low counts and
    zeros (Dirichlet posterior draws) and of the samples' unmeasured total loads (a **scale model**)
    through to the estimates and p-values: the linear models of ALDEx3 (McGovern & Silverman 2026; Nixon
    et al. 2025). It is the regression form of `dirmult_ttest()`: any design, with covariates, numeric
    variables and an optional random intercept, and a scale model that can use measured loads.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0.5
        The Dirichlet prior: a positive number added to every value, zero or not, before drawing. Above
        0.
    scale_model : {"clr", "tss"}, default "clr"
        What is assumed about the samples' total loads, without measurements: `"clr"` (the default;
        ALDEx3's `clr.sm()`) centres them where the clr puts them, so that the typical feature doesn't
        change; `"tss"` (`tss.sm()`) assumes no systematic difference in total load, so that relative
        abundances (proportions) are compared.
    scale_sd : float, default 0.5
        The uncertainty of the scale model: the standard deviation, in log2 units, of a random shift in
        log2 load drawn for each design column in each draw (ALDEx3's `gamma`). At least 0.
    load : name of a column of the metadata, or one value per sample, default None
        Measured (or predicted) total loads, one per sample (flow cytometry, qPCR, spike-ins, or the
        load predicted from the profile as in Nishijima et al. 2025): numbers greater than 0, in any
        unit, matched to the samples by name when both are named; or the name of a column of `data`.
        `None`: Default: `None` (none).
    load_sd : name of a column of the metadata, or one value per sample or float or array or str, default None
        With `load`: the standard deviation of each sample's log2 load's error, one number for all
        samples or one per sample (or a column of `data`); `0` takes the loads as exact. `None`: Not
        given (it is needed with `load`).
    n_draws : int, default 1000
        The number of Monte Carlo draws from the Dirichlet posterior and the scale model (ALDEx3's
        `nsample`). At least 1 and at most 1e+06.
    se_type : {"hc3", "hc0", "classical"}, default "hc3"
        The standard errors of each draw's coefficients: `"hc3"` (the default, as ALDEx3) or `"hc0"`,
        heteroskedasticity- consistent ones (Long & Ervin 2000), or `"classical"` (ordinary least
        squares).
    alpha : float, default 0.05
        The significance level for `reject`, applied to `p_adjusted`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust each draw's p-values for testing every feature, separately for each covariate: any
        method of `stats::p.adjust()` (`"BH"`, the default, as mieco's other DA methods and ALDEx3;
        `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    seed : int, default 0
        An integer seed for the random draws.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dirmult_lm`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["dirmult_lm", "da", "features"]` (see mieco_kinds; its plots are
        described in dirmult_lm_plots) with a row per feature and design column (the intercept
        included), in the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"(Intercept)"`,
          `"statusmoderate"`, `"age"`, ...).
        - `estimate`: the coefficient, in log2 units (a log2 fold change for a factor's level against
          its reference, per unit for a numeric variable), averaged over the draws.
        - `se`: its standard error, averaged over the draws.
        - `dof`: the degrees of freedom of each draw's t-tests: n - P (samples less design columns);
          with a random intercept, Satterthwaite's, averaged over the draws.
        - `p_value`: the two-sided p-value, from the draws' one-sided ones (see **Details**).
        - `p_adjusted`: the same from the draws' adjusted p-values.
        - `reject`: `True` when `p_adjusted <= alpha`.

        Attributes: `method` (`"dirmult_lm"`), `formula`, `term` (the term of interest, or `None`),
        `design` (the model matrix), `random` (the random intercept's variable, if any), `scale_model`
        (`"clr"`, `"tss"` or `"load"`), `scale_sd` (`NA` with `load`), `load_sd` (per sample, with
        `load`), `se_type`, `n_draws`, `pseudocount`, `alpha`, `p_adjust`, `seed`, `log_base` (`2`), and
        per feature `mean` (its mean clr value over the samples, log2, averaged over the draws: the x
        axis of an MA plot) and `resid_sd` (its residual standard deviation, log2, averaged over the
        draws; for a model of one two-level factor, the pooled within-group standard deviation).

    References
    ----------
    McGovern, K. C., & Silverman, J. D. (2026). Scale reliant mixed effects models enhance microbiome
    data analysis. *Microbiome*, 14, 117. https://doi.org/10.1186/s40168-026-02377-x

    Nixon, M. P., Gloor, G. B., & Silverman, J. D. (2025). Incorporating scale uncertainty in microbiome
    and gene expression analysis as an extension of normalization. *Genome Biology*, 26, 139.
    https://doi.org/10.1186/s13059-025-03609-3

    Dos Santos, S. J., Murariu, A. C., Silverman, J. D., & Gloor, G. B. (2026). Not every gene is
    special: modelling scale controls the false discovery rate when analysing high-throughput sequencing
    data. *PLOS Computational Biology*, 22(9), e1014728. https://doi.org/10.1371/journal.pcbi.1014728

    Nishijima, S., Stankevic, E., Aasmets, O., et al. (2025). Fecal microbial load is a major
    determinant of gut microbiome variation and a confounder for disease associations. *Cell*, 188,
    222-236. https://doi.org/10.1016/j.cell.2024.10.022

    Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent standard errors in the
    linear regression model. *The American Statistician*, 54, 217-224.

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dirmult_lm(study, formula="~ diet + ph", n_draws=16)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dirmult_lm.html
    """


@native
def dirmult_ttest(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: float = 0.5,
    scale_sd: float = 0,
    n_draws: int = 128,
    alpha: float = 0.05,
    conf_level: float = 0.95,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Dirichlet-multinomial Welch t-tests (ALDEx2-style).

    Finds features whose abundance differs between two sets of samples, carrying the uncertainty of low
    counts and zeros through the test (Fernandes et al. 2013, 2014). Each sample's proportions are drawn
    many times from their Dirichlet posterior given its counts; every draw is clr-transformed and each
    feature is compared with Welch's t-test; and the results are averaged over the draws. This is the
    ALDEx2 approach, as scikit-bio implements it, optionally with ALDEx2's and ALDEx3's scale model,
    which allows for uncertainty in the samples' total loads (Nixon et al. 2025).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `strata`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    contrast : str or list of str, default None
        Which samples to compare, as `c(treatment, reference)`, two values of `groups`. `None`: With
        `None` (the default), the treatment is the first group (in sorted order, or a factor's first
        level) and the reference is all other samples: with two groups, the first is compared with the
        second, the reverse of R's usual "second level versus first".
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float, default 0.5
        The Dirichlet prior: a positive number added to every value, zero or not, before drawing. Above
        0.
    scale_sd : float, default 0
        The scale model's uncertainty: the standard deviation, in log2 units, of a random difference in
        total load between the two sides, drawn afresh for each draw (see Details). At least 0.
    n_draws : int, default 128
        The number of Monte Carlo draws from the Dirichlet posterior (scikit-bio's `draws`). At least 1
        and at most 1e+06.
    alpha : float, default 0.05
        The significance level for `reject`, applied to the adjusted p-values. Above 0 and below 1.
    conf_level : float, default 0.95
        The confidence level of each draw's interval for the difference. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the averaged p-values for testing every feature: one of stats::p.adjust.methods
        (`"BH"`, the default, `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, or
        `"none"`).
    seed : int, default 0
        An integer seed for the random draws.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `dirmult_ttest`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["dirmult_ttest", "da", "features"]` (see mieco_kinds; its plots are
        described in dirmult_ttest_plots), one row per feature, in the order of `counts`, with columns:

        - `feature`: the feature's name (its index, as text, when `counts` has no feature names).
        - `t`: Welch's t statistic, averaged over the draws (scikit-bio's `T-statistic`).
        - `log2_fc`: the difference between the groups' mean clr values, treatment minus reference, in
          log2 units, averaged over the draws (`Log2(FC)`).
        - `ci_lower`, `ci_upper`: the lowest lower bound and the highest upper bound of the draws'
          intervals for that difference, in log2 units (`CI(2.5)`, `CI(97.5)` for the default
          `conf_level`).
        - `pooled_sd`: the pooled within-group standard deviation of the feature's clr values, √((q_1 +
          q_2) / (n_1 + n_2 - 2)) with q each side's sum of squared deviations from its mean, averaged
          over the draws, in log2 units (ALDEx3's `pooled.SD`). The scale model doesn't change it. `NaN`
          when each side has one sample.
        - `mean`: the feature's mean clr value over the samples in the contrast, averaged over the
          draws, in log2 units: its typical abundance relative to the sample's geometric mean, the x
          axis of an MA plot. With two named groups, the samples in other groups are not included.
        - `effect`: each draw's difference (with the scale model's shift) divided by its pooled standard
          deviation, averaged over the draws: a standardised effect size, Cohen's d (ALDEx3's
          `cohens.d`). Not `log2_fc / pooled_sd`, which is a ratio of averages.
        - `p_value`: Welch's two-sided p-value, averaged over the draws (`pvalue`).
        - `p_adjusted`: `p_value` adjusted across the features with `p_adjust` (`qvalue`).
        - `reject`: `True` when `p_adjusted <= alpha` and the interval (`ci_lower`, `ci_upper`) excludes
          0 (`Signif`).

        Attributes: `method` (`"dirmult_ttest"`), `contrast` (the treatment and reference groups; the
        reference is `NA` when all other samples were pooled), `n` (the number of samples on each side),
        `n_draws`, `pseudocount`, `scale_sd`, `alpha`, `conf_level`, `p_adjust`, `seed`, and `log_base`
        (`2`: the base of the logs in `log2_fc`, `ci_lower` and `ci_upper`).

    References
    ----------
    Fernandes, A. D., Macklaim, J. M., Linn, T. G., Reid, G., & Gloor, G. B. (2013). ANOVA-like
    differential expression (ALDEx) analysis for mixed population RNA-Seq. *PLoS ONE*, 8, e67019.

    Fernandes, A. D., Reid, J. N. S., Macklaim, J. M., McMurrough, T. A., Edgell, D. R., & Gloor, G. B.
    (2014). Unifying the analysis of high-throughput sequencing datasets: characterizing RNA-seq, 16S
    rRNA gene sequencing and selective growth experiments by compositional data analysis. *Microbiome*,
    2, 15.

    Marsaglia, G., & Tsang, W. W. (2000). A simple method for generating gamma variables. *ACM
    Transactions on Mathematical Software*, 26, 363-372.

    Nixon, M. P., Gloor, G. B., & Silverman, J. D. (2025). Incorporating scale uncertainty in microbiome
    and gene expression analysis as an extension of normalization. *Genome Biology*, 26, 139.
    https://doi.org/10.1186/s13059-025-03609-3

    McGovern, K. C., Nixon, M. P., & Silverman, J. D. (2023). Addressing erroneous scale assumptions in
    microbe and gene set enrichment analysis. *PLoS Computational Biology*, 19(11), e1011659.
    https://doi.org/10.1371/journal.pcbi.1011659

    Dos Santos, S. J., Murariu, A. C., Silverman, J. D., & Gloor, G. B. (2026). Not every gene is
    special: modelling scale controls the false discovery rate when analysing high-throughput sequencing
    data. *PLOS Computational Biology*, 22(9), e1014728. https://doi.org/10.1371/journal.pcbi.1014728

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.dirmult_ttest(study, groups="diet", n_draws=16)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/dirmult_ttest.html
    """


@native
def edger(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "tmm",
    filter: bool = True,
    abundance_trend: bool = True,
    robust: bool = False,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """edgeR: Quasi-Likelihood F-tests per Feature.

    Negative binomial generalized linear models per feature with edgeR's quasi-likelihood (QL) F-tests,
    as edgeR 4 and later run them by default (`glmQLFit()` and `glmQLFTest()`; Chen et al. 2025): one
    negative binomial dispersion for every feature, bias-adjusted quasi-dispersions moderated by
    empirical Bayes, and F-tests on the moderated quasi-dispersions.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
        `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest (the one `plot()` shows by default), a variable
        of `data` that is a term of `formula`. `None` (the default) for the first term.
    contrast : str or list of str, default None
        `None` (the default) to test every coefficient of the design except the intercept, each on its
        own; or two levels of a categorical variable, `c(treatment, reference)` (of `groups`, or else
        the first factor of `formula` that has both), to test their difference (edgeR's `contrast`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "tmm"
        The library-size normalization, by name: `"tmm"` (the default: edgeR's TMM factors, Robinson &
        Oshlack 2010, as `normLibSizes()`), `"none"` (the column totals), or another size-factor norm of
        `size_factors()` (`"rle"`, `"rle_poscounts"`, `"css"`, `"gmpr"`), whose factors s_i become
        edgeR-style normalization factors s_i / N_i, scaled to a geometric mean of 1.
    filter : bool, default True
        `True` (the default) to keep only the features with enough counts first, as edgeR's
        `filterByExpr()` with its defaults (see Filtering); filtered features are reported with `NaN`
        statistics, never rejected, and flagged in the `filtered` attribute.
    abundance_trend : bool, default True
        `True` (the default) to let the prior quasi-dispersion depend on each feature's average log CPM,
        as edgeR's `glmQLFit(abundance.trend = True)`; `False` for one prior value.
    robust : bool, default False
        `False` (the default), or `True` to estimate the prior robustly, as edgeR's `glmQLFit(robust =
        True)`: features whose quasi-dispersions are outliers (very large or very small) are
        downweighted in the prior's estimate, and get smaller prior degrees of freedom (limma's
        `fitFDistUnequalDF1(robust = True)`).
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features, within each covariate: any method of
        `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `edger`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"f_test"`,
        `"levels"`.

        A data frame of kind `["edger", "da", "features"]` (see mieco_kinds; its plots are described in
        edger_plots) with a row per feature and tested covariate (each design column but the intercept;
        or one row per feature for a `contrast`):

        - `feature`, `covariate`: as the design's column names (`stats::model.matrix()`), or the
          contrast, such as `"status: case vs control"`.
        - `log2_fc`: the coefficient in log2 units, edgeR's `logFC` (fitted with a prior count of 0.125,
          which shrinks it slightly towards 0 and keeps it finite).
        - `log_cpm`: the feature's average log2 counts per million, edgeR's `logCPM`.
        - `f`, `df_total`: the quasi-likelihood F-statistic and its denominator degrees of freedom (the
          numerator's is 1).
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`), `contrast`, `design`,
        `norm`, `filtered` (per feature), `lib_size` (the effective library sizes) and `norm_factors`;
        `dispersion` (the negative binomial dispersion φ), `average_ql` (edgeR's `average.ql.dispersion`
        a); per feature `s2` and `s2_post` (the raw and moderated quasi-dispersions), `df_residual` (the
        adjusted residual degrees of freedom) and `mean` (the average log CPM that the prior trend
        uses); `df_prior` (one value, or one per feature with `robust`) and `s2_prior` (one value, or
        one per feature with `abundance_trend`); `df_outlier` (with `robust`: the prior degrees of
        freedom of an extreme outlier, `NaN` when there are none); `f_test`, a data frame of the F-test
        of all the columns of the term of interest at once (`term`, else the first term; edgeR's
        `glmQLFTest(coef = )` of several coefficients), with columns `feature`, `f`, `df1`, `df2`,
        `p_value`, `p_adjusted`, `reject` (`None` with a `contrast`); `abundance_trend`, `robust`,
        `alpha`, `p_adjust` and `log_base` (2).

    References
    ----------
    Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). edgeR v4: powerful
    differential analysis of sequencing data with expanded functionality and improved support for small
    counts and larger datasets. *Nucleic Acids Research*, 53(2), gkaf018.
    https://doi.org/10.1093/nar/gkaf018

    Lund, S. P., Nettleton, D., McCarthy, D. J., & Smyth, G. K. (2012). Detecting differential
    expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates.
    *Statistical Applications in Genetics and Molecular Biology*, 11(5).
    https://doi.org/10.1515/1544-6115.1826

    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to pathways: differential
    expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline.
    *F1000Research*, 5, 1438. https://doi.org/10.12688/f1000research.8987.2

    Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a Bioconductor package for
    differential expression analysis of digital gene expression data. *Bioinformatics*, 26, 139-140.
    https://doi.org/10.1093/bioinformatics/btp616

    Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential expression
    analysis of RNA-seq data. *Genome Biology*, 11, R25. https://doi.org/10.1186/gb-2010-11-3-r25

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial differential abundance analysis
    methods: current status and potential solutions. *Microbiome*, 10, 130.
    https://doi.org/10.1186/s40168-022-01320-0

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.edger(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/edger.html
    """


@native
def edger_exact(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "tmm",
    filter: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """edgeR exact test.

    edgeR's classic tests with per-feature negative binomial dispersions, estimated by weighted
    likelihood empirical Bayes (`estimateDisp()`; McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()`
    runs `glmFit()` and `glmLRT()` (likelihood-ratio tests of negative binomial GLMs, any design);
    `edger_exact()` runs the classic `exactTest()` of two groups (Robinson & Smyth 2008), the test of
    most microbiome benchmarks. edgeR recommends its quasi-likelihood tests, `edger()`, over both.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare, the name of a column of `data` or one value per sample; two groups, or
        pick two with `contrast`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    contrast : str or list of str, default None
        `None` (the default) when `groups` has exactly two groups (the first, sorted or the first factor
        level, is the reference), or two groups `c(treatment, reference)`.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "tmm"
        The library-size normalization, by name: `"tmm"` (the default: edgeR's TMM factors, Robinson &
        Oshlack 2010, as `normLibSizes()`), `"none"` (the column totals), or another size-factor norm of
        `size_factors()` (`"rle"`, `"rle_poscounts"`, `"css"`, `"gmpr"`), whose factors s_i become
        edgeR-style normalization factors s_i / N_i, scaled to a geometric mean of 1.
    filter : bool, default True
        `True` (the default) to keep only the features with enough counts first, as edgeR's
        `filterByExpr()` with its defaults (see Filtering); filtered features are reported with `NaN`
        statistics, never rejected, and flagged in the `filtered` attribute.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features, within each covariate: any method of
        `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `edger_exact`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["edger_lrt", "da", "features"]` or `["edger_exact", "da", "features"]`
        (see mieco_kinds; its plots are described in edger_lrt_plots) with a row per feature and tested
        covariate (`edger_lrt()`: each design column but the intercept, or the contrast;
        `edger_exact()`: the two groups):

        - `feature`, `covariate`: as `edger()`; for `edger_exact()`, such as `"group: case vs control"`.
        - `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).
        - `log_cpm`: the feature's average log2 counts per million, edgeR's `logCPM`.
        - `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1 degree of freedom.
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`) and `design`
        (`edger_lrt()`), `groups` (`edger_exact()`: each sample's group), `contrast`, `norm`, `filtered`
        (per feature), `lib_size` (the effective library sizes), `norm_factors`; the dispersions:
        `dispersion` (the common dispersion), and per feature `trended`, `tagwise` (the dispersions used
        in the tests) and `mean` (the average log2 CPM, at the common dispersion); `prior_df` and
        `prior_n` (the empirical Bayes weight: `prior_df` over the residual degrees of freedom), `span`
        (the trend's); for `edger_lrt()`, `lr_test`: the likelihood-ratio test of all the columns of the
        term of interest at once (as `edger()`'s `f_test`, with columns `feature`, `lr`, `df`,
        `p_value`, `p_adjusted`, `reject`); `alpha`, `p_adjust` and `log_base` (2).

    References
    ----------
    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Chen, Y., Lun, A. T. L., & Smyth, G. K. (2014). Differential expression analysis of complex RNA-seq
    experiments using edgeR. In S. Datta & D. Nettleton (Eds.), *Statistical Analysis of Next Generation
    Sequencing Data* (pp. 51-74). Springer. https://doi.org/10.1007/978-3-319-07212-8_3

    Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of negative binomial dispersion,
    with applications to SAGE data. *Biostatistics*, 9, 321-332.
    https://doi.org/10.1093/biostatistics/kxm030

    Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for assessing differences in tag
    abundance. *Bioinformatics*, 23, 2881-2887. https://doi.org/10.1093/bioinformatics/btm453

    Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a Bioconductor package for
    differential expression analysis of digital gene expression data. *Bioinformatics*, 26, 139-140.
    https://doi.org/10.1093/bioinformatics/btp616

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.edger_exact(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/edger_lrt.html
    """


@native
def edger_lrt(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "tmm",
    filter: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """edgeR likelihood-ratio test.

    edgeR's classic tests with per-feature negative binomial dispersions, estimated by weighted
    likelihood empirical Bayes (`estimateDisp()`; McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()`
    runs `glmFit()` and `glmLRT()` (likelihood-ratio tests of negative binomial GLMs, any design);
    `edger_exact()` runs the classic `exactTest()` of two groups (Robinson & Smyth 2008), the test of
    most microbiome benchmarks. edgeR recommends its quasi-likelihood tests, `edger()`, over both.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
        `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest, as `edger()`. `None`: The first term of
        `formula`.
    contrast : str or list of str, default None
        `None` (the default) to test every coefficient of the design except the intercept, each on its
        own; or two levels of a categorical variable, `c(treatment, reference)` (of `groups`, or else
        the first factor of `formula` that has both), to test their difference (edgeR's `contrast`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "tmm"
        The library-size normalization, by name: `"tmm"` (the default: edgeR's TMM factors, Robinson &
        Oshlack 2010, as `normLibSizes()`), `"none"` (the column totals), or another size-factor norm of
        `size_factors()` (`"rle"`, `"rle_poscounts"`, `"css"`, `"gmpr"`), whose factors s_i become
        edgeR-style normalization factors s_i / N_i, scaled to a geometric mean of 1.
    filter : bool, default True
        `True` (the default) to keep only the features with enough counts first, as edgeR's
        `filterByExpr()` with its defaults (see Filtering); filtered features are reported with `NaN`
        statistics, never rejected, and flagged in the `filtered` attribute.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features, within each covariate: any method of
        `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `edger_lrt`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"lr_test"`,
        `"levels"`.

        A data frame of kind `["edger_lrt", "da", "features"]` or `["edger_exact", "da", "features"]`
        (see mieco_kinds; its plots are described in edger_lrt_plots) with a row per feature and tested
        covariate (`edger_lrt()`: each design column but the intercept, or the contrast;
        `edger_exact()`: the two groups):

        - `feature`, `covariate`: as `edger()`; for `edger_exact()`, such as `"group: case vs control"`.
        - `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).
        - `log_cpm`: the feature's average log2 counts per million, edgeR's `logCPM`.
        - `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1 degree of freedom.
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`) and `design`
        (`edger_lrt()`), `groups` (`edger_exact()`: each sample's group), `contrast`, `norm`, `filtered`
        (per feature), `lib_size` (the effective library sizes), `norm_factors`; the dispersions:
        `dispersion` (the common dispersion), and per feature `trended`, `tagwise` (the dispersions used
        in the tests) and `mean` (the average log2 CPM, at the common dispersion); `prior_df` and
        `prior_n` (the empirical Bayes weight: `prior_df` over the residual degrees of freedom), `span`
        (the trend's); for `edger_lrt()`, `lr_test`: the likelihood-ratio test of all the columns of the
        term of interest at once (as `edger()`'s `f_test`, with columns `feature`, `lr`, `df`,
        `p_value`, `p_adjusted`, `reject`); `alpha`, `p_adjust` and `log_base` (2).

    References
    ----------
    McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of multifactor
    RNA-Seq experiments with respect to biological variation. *Nucleic Acids Research*, 40, 4288-4297.
    https://doi.org/10.1093/nar/gks042

    Chen, Y., Lun, A. T. L., & Smyth, G. K. (2014). Differential expression analysis of complex RNA-seq
    experiments using edgeR. In S. Datta & D. Nettleton (Eds.), *Statistical Analysis of Next Generation
    Sequencing Data* (pp. 51-74). Springer. https://doi.org/10.1007/978-3-319-07212-8_3

    Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of negative binomial dispersion,
    with applications to SAGE data. *Biostatistics*, 9, 321-332.
    https://doi.org/10.1093/biostatistics/kxm030

    Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for assessing differences in tag
    abundance. *Bioinformatics*, 23, 2881-2887. https://doi.org/10.1093/bioinformatics/btm453

    Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a Bioconductor package for
    differential expression analysis of digital gene expression data. *Bioinformatics*, 26, 139-140.
    https://doi.org/10.1093/bioinformatics/btp616

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.edger_lrt(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/edger_lrt.html
    """


@native
def fastancom(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    alpha: float = 0.05,
    detect_rate: float = 0.7,
    ref_rate: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """ANCOM from Marginal Models (fastANCOM).

    Tests each feature for differential abundance as ANCOM does, by testing its log ratio with every
    other feature, but from one linear model per feature instead of one per pair (Zhou et al. 2022).
    Each feature also gets a log2 fold change against a reference set of features that seem not to
    change, with a standard error and a p-value. Covariates are allowed.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest, whose effect is tested (required when
        `formula` has more than one term). `None`: The formula's only term.
    margin : {1, 2}, default 1
        The margin containing samples.
    pseudocount : float or "auto", default "auto"
        The value added to every abundance before taking logs. `"auto"` (the default) adds nothing when
        `counts` has no zeros, else half the smallest value above zero, to two significant digits (0.5
        for counts), and says so (see mieco_conditions); `None` is the same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    alpha : float, default 0.05
        The significance level of each log ratio's test, for counting W. Above 0 and below 1.
    detect_rate : float, default 0.7
        A feature with W at least `detect_rate` × D is declared differentially abundant (and more may
        be, by ANCOM's own cutoff; see Details). Above 0 and below 1.
    ref_rate : float, default 0.05
        The proportion of the features, those with the smallest W, that make the reference set for the
        log2 fold changes. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the log2 fold changes' p-values for testing every feature, separately for each
        comparison: any method of `stats::p.adjust()` (`"BH"`, the default, as mieco's other DA methods
        and fastANCOM's `log2FC.qval`; `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`,
        `"fdr"`, `"none"`).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `fastancom`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["fastancom", "da", "features"]` (see mieco_kinds; its plots are described
        in fastancom_plots) with a row per feature and comparison, in the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the comparison. For a numeric term or a factor of two levels, its design column,
          as `stats::model.matrix()` names it (`"groupb"`, `"age"`). For a factor of more levels, first
          the global test of all its levels (the term's name, `"status"`), then each level against the
          reference level (`"statusb"`, `"statusc"`), then each other pair of levels (`"statusc -
          statusb"`).
        - `log2_fc`: the log2 fold change against the reference set (`NaN` for a global test).
        - `se`: its standard error (`NaN` for a global test).
        - `statistic`: `log2_fc / se`, a t statistic; for a global test, the F statistic of the
          feature's coefficients against the reference set's.
        - `w`: the number of other features whose log ratio with this one differs significantly
          (integer, `0` to D - 1).
        - `p_value`: the t-test of `log2_fc`, or the global F-test, on n - p degrees of freedom.
        - `p_adjusted`: adjusted with `p_adjust`, per comparison.
        - `reject`: `True` for the features declared differentially abundant, from W (fastANCOM's
          `REJECT`; see **Details**), not from `p_adjusted`. For decisions from the p-values instead,
          use `p_adjusted <= alpha`.

        Attributes: `method` (`"fastancom"`), `formula`, `term` (the term of interest), `design` (the
        model matrix), `alpha`, `detect_rate`, `ref_rate`, `p_adjust`, `pseudocount` (the value added;
        `0` for none), `log_base` (`2`), `dof` (n - p), `cutoff` (per comparison, the smallest W that is
        rejected), `reference` (per comparison, the features of the reference set), `coef` (features ×
        design columns: each feature's own log2 coefficients, fastANCOM's marginal `beta`) and `mean`
        (each feature's mean log2 abundance). `plot()` draws the W of the features, a volcano plot, an
        MA plot, a forest plot or a rank plot (fastancom_plots).

    References
    ----------
    Zhou, C., Wang, H., Zhao, H., & Wang, T. (2022). fastANCOM: a fast method for analysis of
    compositions of microbiomes. *Bioinformatics*, 38(7), 2039-2041.
    https://doi.org/10.1093/bioinformatics/btac060

    Mandal, S., Van Treuren, W., White, R. A., Eggesbø, M., Knight, R., & Peddada, S. D. (2015).
    Analysis of composition of microbiomes: a novel method for studying microbial composition.
    *Microbial Ecology in Health and Disease*, 26, 27663.

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.fastancom(study, formula="~ diet + ph", term="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/fastancom.html
    """


@native
def indicator_species(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    index: Literal["indval_g", "indval", "r", "r_g"] = "indval_g",
    min_order: int = 1,
    max_order: Union[int, None] = None,
    combinations: Union[str, int, Sequence[str], Sequence[int], None] = None,
    negative: bool = False,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Indicator Species Analysis.

    Finds the features (species, taxa) that characterise a group of samples, or a combination of groups:
    found mostly in its samples (specificity) and in most of them (fidelity). For each feature, the
    association with every group and combination of groups is measured by the indicator value (IndVal,
    Dufrêne & Legendre 1997) or a correlation index (De Cáceres & Legendre 2009), the best one is kept,
    and a permutation test gives it a p-value: De Cáceres, Legendre & Moretti's (2010) multilevel
    pattern analysis. Gives the same results as `indicspecies::multipatt()`, but in parallel C on sparse
    tables.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A feature table, such as taxa abundances: a numeric matrix (samples in rows, or in columns with
        `margin=2`), a sparse matrix from Matrix or slam, or a `phyloseq`, `rbiom`,
        `SummarizedExperiment` or `moxi` object.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `strata`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    index : {"indval_g", "indval", "r", "r_g"}, default "indval_g"
        The association index: `"indval_g"` (the default), the group-equalized indicator value;
        `"indval"`, the indicator value without equalization; `"r"`, the point-biserial correlation (the
        phi coefficient for presence-absence data); or `"r_g"`, its group-equalized form.
    min_order : int, default 1
        The smallest and largest number of groups in a combination: `max_order=1` considers single
        groups only, as Dufrêne & Legendre (1997) did. At least 1.
    max_order : int, default None
        The smallest and largest number of groups in a combination: `max_order=1` considers single
        groups only, as Dufrêne & Legendre (1997) did. `None`: Defaults: `1` and `None`, all the groups
        (for `"r"` and `"r_g"`, all but one: see Combinations of groups). At least 1.
    combinations : str or int, or several, default None
        The combinations of groups to consider, when not all of them make sense: a character vector of
        names, such as `["a", "b", "a+b"]` (groups joined with `"+"`), or the combinations'
        `combination_id`s (see Value). `None`: all of them.
    negative : bool, default False
        For `"r"` and `"r_g"` only: whether a negative association (a feature avoiding the combination's
        samples) can be the best one, by the absolute value of the index.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every feature: any method of `stats::p.adjust()` (`"BH"`,
        the default, as mieco's DA methods; `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`,
        `"fdr"`, or `"none"`, as `indicspecies::multipatt()`).
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
    strata : name of a column of the metadata, or one value per sample, default None
        Permute samples only within these groups (blocks), for designs such as repeated measures.
        `None`: Permute freely.
    seed : int, default 0
        An integer seed for the random permutations.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `indicator_species`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`,
        `"levels"`.

        A data frame with one row per feature, in the order of `counts`, a mieco result of kind
        `["indicator_species", "da", "features"]` (see mieco_kinds; its plots are described in
        indicator_species_plots), with columns:

        - `feature`: The feature's name (its column number, as text, when `counts` has no feature
          names).
        - `combination`: The group, or combination of groups, the feature is most associated with, as
          `"a"` or `"a+b"` (groups in their order). `NA` when no index is defined: for a feature absent
          from every sample, or (correlations) with the same value in every sample.
        - `combination_id`: The combination's number among all 2^K - 1 combinations of the K groups,
          numbered as `indicspecies` numbers them: the single groups first, then the pairs, and so on,
          each size in the groups' order (with three groups: 1 = a, 2 = b, 3 = c, 4 = a+b, 5 = a+c, 6 =
          b+c, 7 = a+b+c). These are the ids `combinations` takes.
        - `n_groups`: How many groups the combination has.
        - `stat`: The index for that combination (see **Indices**).
        - `a`, `b`: For the indicator values, its two parts: the specificity A and the fidelity B, with
          `stat` = √(A B). `NA` for the correlation indices.
        - `p_value`: The permutation p-value (see **Permutation test**). `NA` when the combination is
          all the groups (there are no other samples to compare with), with `permutations=0`, and where
          `combination` is `NA`.
        - `p_adjusted`: `p_value` adjusted with `p_adjust`.
        - `reject`: `p_adjusted <= alpha` (`False` where `NA`).

        Attributes: `method` (`"indicator_species"`), `index`, `groups` (the groups, in order),
        `combinations` (the combinations considered: their `combination_id`s, named by combination),
        `alpha`, `p_adjust`, `n_perm` (the number of permutations), `permutation` (`"free"`, `"within
        strata"` or `"supplied matrix"`), and `means` (each group's mean of each feature: a groups ×
        features matrix, for `plot()`).

    References
    ----------
    De Cáceres, M., & Legendre, P. (2009). Associations between species and groups of sites: indices and
    statistical inference. *Ecology*, 90, 3566-3574. https://doi.org/10.1890/08-1823.1

    De Cáceres, M., Legendre, P., & Moretti, M. (2010). Improving indicator species analysis by
    combining groups of sites. *Oikos*, 119, 1674-1684. https://doi.org/10.1111/j.1600-0706.2010.18334.x

    Dufrêne, M., & Legendre, P. (1997). Species assemblages and indicator species: the need for a
    flexible asymmetrical approach. *Ecological Monographs*, 67, 345-366.
    https://doi.org/10.1890/0012-9615(1997)067[0345:SAAIST]2.0.CO;2

    Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.). Elsevier.

    Tichý, L., & Chytrý, M. (2006). Statistical determination of diagnostic species for site groups of
    unequal size. *Journal of Vegetation Science*, 17, 809-818.
    https://doi.org/10.1111/j.1654-1103.2006.tb02504.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.indicator_species(study, groups="diet", permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/indicator_species.html
    """


@native
def lefse(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    subgroups: Union[Samples, None] = None,
    taxonomy: Union[Table, str, bool, None] = None,
    margin: Literal[1, 2] = 1,
    zeros: Union[str, None] = None,
    total: float = 1000000,
    alpha: float = 0.05,
    wilcoxon: bool = True,
    wilcoxon_alpha: float = 0.05,
    lda_threshold: float = 2,
    n_bootstraps: int = 30,
    boot_fraction: float = 0.67,
    min_subgroup: int = 10,
    one_against_one: bool = False,
    same_subgroups: bool = False,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """LEfSe: LDA Effect Size Biomarker Discovery.

    Finds the features that differ between groups of samples with LEfSe (Segata et al. 2011): a
    Kruskal-Wallis test of each feature, pairwise Wilcoxon tests between subgroups for those that pass,
    and a bootstrapped linear discriminant analysis whose effect size, the "LDA score", ranks them. A
    port of LEfSe 1.1.2, the program papers cite.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    groups : name of a column of the metadata, or one value per sample
        The classes to compare: the name of a column of `data`, or a vector with one value per sample.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    subgroups : name of a column of the metadata, or one value per sample, default None
        Subclasses within the classes, for the Wilcoxon step: the name of a column of `data`, or one
        value per sample. `None` (the default) makes each class one subgroup.
    taxonomy : DataFrame or array or str or bool, default None
        To test every clade of a taxonomy instead of the features, as LEfSe does with a hierarchical
        table: a table with one row per feature and one column per rank, highest rank first (a matrix or
        data frame, such as phyloseq's `tax_table()` or rbiom's taxonomy; its rows are matched to the
        features by row name, by an `.otu` column, or else by position); a character vector of
        `";"`-separated lineages, one per feature; or `True`, for the table held in a phyloseq, rbiom,
        (Tree)SummarizedExperiment or moxi `counts`. `None`: Default `None`: test the features.
    margin : {1, 2}, default 1
        The margin containing samples.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement: the name of a method of `replace_zeros()` (`"mult"`, `"czm"`, `"gbm"`,
        `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no replacement).
    total : float, default 1000000
        Each sample is rescaled to sum to `total` before testing: the default, `1e6`, gives counts per
        million, as LEfSe's Galaxy instructions and lefser do (LEfSe's `-o 1000000`), and is the scale
        the `lda_threshold` of 2 was set for. Above 0.
    alpha : float, default 0.05
        The significance level of the Kruskal-Wallis step: a feature passes when its adjusted p-value is
        below `alpha` (LEfSe's `-a`). Above 0 and below 1.
    wilcoxon : bool, default True
        Whether to run the Wilcoxon step (LEfSe's `--wilc`).
    wilcoxon_alpha : float, default 0.05
        The significance level of the Wilcoxon step (LEfSe's `-w`): each comparison's two-sided p-value
        must be below `2 * wilcoxon_alpha`, as in LEfSe. Above 0 and below 1.
    lda_threshold : float, default 2
        Features are reported (`reject`) when their LDA score is above this (LEfSe's `-l`).
    n_bootstraps : int, default 30
        The number of bootstrap subsamples the LDA is fitted to (LEfSe's `-b`). At least 1 and at most
        1e+07.
    boot_fraction : float, default 0.67
        The size of each bootstrap subsample, as a fraction of the samples (LEfSe's `-f`), above 0 and
        at most 1. Above 0 and at most 1.
    min_subgroup : int, default 10
        Subgroups with fewer samples than this are compared by their medians alone, without a test
        (LEfSe's `--min_c`). At least 0.
    one_against_one : bool, default False
        With three or more classes: `False` (the default) passes a feature when one class differs from
        every other one ("one against all"); `True` needs every pair of classes to differ (LEfSe's `-y
        1`, stricter).
    same_subgroups : bool, default False
        With `subgroups`: whether to compare only the subgroups of the same name in different classes
        (LEfSe's `-e`).
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the Kruskal-Wallis p-values for testing every feature: any method of
        `stats::p.adjust()`: `"BH"` (the default, as mieco's other DA methods and the benchmarks), or
        `"none"` (LEfSe, which has no adjustment).
    seed : int, default 0
        An integer seed for the jitter and the bootstrap subsamples.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `lefse`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame with a row per feature, in the order of `counts` (with `taxonomy`, a row per clade:
        see **Clades**), of kind `["lefse", "da", "features"]` (see mieco_kinds; its plots are described
        in lefse_plots), with columns:

        - `feature`: the feature's name, or its index as text; with `taxonomy`, the clade's names joined
          by `"|"`.
        - `rank`, `clade` (with `taxonomy` only): the clade's rank (a factor of the ranks, in order) and
          its own name.
        - `enriched`: the class where its mean is largest (LEfSe's output names it for the reported
          features).
        - `log_max_mean`: log_(10) of that mean, at least 0 (LEfSe's second column).
        - `kw_stat`, `p_value`: the Kruskal-Wallis statistic and p-value.
        - `p_adjusted`: the p-value adjusted with `p_adjust`.
        - `wilcoxon`: whether the feature passed the Wilcoxon step; `NA` when it failed the
          Kruskal-Wallis step or `wilcoxon=False`.
        - `lda_score`: the LDA score, for the features that passed both steps; `NaN` for the others.
        - `reject`: `True` for the features LEfSe reports: passed both steps, with `lda_score >
          lda_threshold`.

        Missing values are `NaN` (all of a feature's values tied gives `NaN` Kruskal-Wallis statistics
        and p-values, and the feature fails). Attributes: `method` (`"lefse"`), `groups` (the classes,
        in order), `subgroups` (the subgroups' names, or `None`), `alpha`, `wilcoxon_alpha`,
        `lda_threshold`, `n_bootstraps`, `boot_fraction`, `total` (`NA` for none), `p_adjust`,
        `log_base` (`NA`: the score is a log_(10) of a difference, not a log fold change), and `means`
        (the class × feature matrix of class means of the rescaled table); with `taxonomy`, also `tree`
        (the clade tree, a `phylo` whose tip and node labels are the `feature` values, every branch of
        length

        1. and `ranks` (the ranks' names).

    References
    ----------
    Segata, N., Izard, J., Waldron, L., Gevers, D., Miropolsky, L., Garrett, W. S., & Huttenhower, C.
    (2011). Metagenomic biomarker discovery and explanation. *Genome Biology*, 12, R60.
    https://doi.org/10.1186/gb-2011-12-6-r60

    Khleborodova, A., Gamboa-Tuz, S. D., Ramos, M., Segata, N., Waldron, L., & Oh, S. (2024). lefser:
    implementation of metagenomic biomarker discovery tool, LEfSe, in R. *Bioinformatics*, 40(12),
    btae707. https://doi.org/10.1093/bioinformatics/btae707

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Fisher, R. A. (1936). The use of multiple measurements in taxonomic problems. *Annals of Eugenics*,
    7(2), 179-188. https://doi.org/10.1111/j.1469-1809.1936.tb02137.x

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.lefse(study, groups="diet", n_bootstraps=10)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/lefse.html
    """


@native
def limma(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "log",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    trend: bool = False,
    conf_level: float = 0.95,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """limma.

    Linear models per feature with limma's empirical Bayes moderation of the residual variances (Smyth
    2004): `limma()` on a normalized table, and `limma_voom()` on counts, with voom's precision weights
    (Law et al. 2014).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
        `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest (the one `plot()` shows by default), a variable
        of `data` that is a term of `formula`. `None` (the default) for the first term.
    contrast : str or list of str, default None
        `None` (the default) to test every coefficient of the design except the intercept, each against
        zero; or two levels of a categorical variable, `c(treatment, reference)` (of `groups`, or else
        the first factor of `formula` that has both), to test their difference (limma's
        `contrasts.fit()`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "clr", "rclr", "log", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "log"
        The library-size normalization, by name: `"tmm"` (the default: edgeR's TMM factors, Robinson &
        Oshlack 2010, as `normLibSizes()`), `"none"` (the column totals), or another size-factor norm of
        `size_factors()` (`"rle"`, `"rle_poscounts"`, `"css"`, `"gmpr"`), whose factors s_i become
        edgeR-style normalization factors s_i / N_i, scaled to a geometric mean of 1.
    pseudocount : float or "auto", default "auto"
        For `norm="clr"` or `"log"`: the value added to every abundance before taking logs. `"auto"`
        (the default) adds nothing when `counts` has no zeros, else half the smallest value above zero,
        to two significant digits (0.5 for counts), and says so (see mieco_conditions); `None` is the
        same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        a zero replacement to use instead of a pseudocount, the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    trend : bool, default False
        `True` to let the prior variance depend on each feature's mean value (limma-trend: limma's
        `eBayes(trend = True)`), `False` (the default) for one prior variance.
    conf_level : float, default 0.95
        The confidence level of the intervals `ci_lower`, `ci_upper` (moderated t, as limma's
        `topTable(confint = True)`). Above 0 and below 1.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features, within each covariate: any method of
        `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `limma`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"f_test"`,
        `"levels"`.

        A data frame of kind `["limma_voom", "da", "features"]` or `["limma", "da", "features"]` (see
        mieco_kinds; its plots are described in limma_voom_plots) with a row per feature and tested
        covariate (each design column but the intercept; or one row per feature for a `contrast`):

        - `feature`, `covariate`: as the design's column names (`stats::model.matrix()`), or the
          contrast, such as `"status: case vs control"`.
        - `log2_fc` (`limma_voom()`) or `estimate` (`limma()`): the coefficient, limma's `logFC`; in
          log2 counts per million for `limma_voom()`, in `norm` units for `limma()`.
        - `ci_lower`, `ci_upper`: its confidence interval.
        - `t`, `df_total`: the moderated t-statistic and its degrees of freedom.
        - `ave_expr`: the feature's mean log2 CPM (`limma_voom()`) or mean normalized value (`limma()`),
          limma's `AveExpr`.
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`), `contrast`, `design`,
        `norm`; `df_prior` and `s2_prior` (limma's `df.prior` and `s2.prior`: one prior variance, or one
        per feature with `trend=True`); per feature `s2_post` (the moderated variances), `df_residual`
        and `mean` (= `ave_expr`); `f_test`, a data frame of the moderated F-test of all the columns of
        the term of interest at once (`term`, else the first term; limma's `topTable(coef = )` F, with
        columns `feature`, `f`, `df1`, `df2` (d_0 + d_g, which unlike `df_total` limma doesn't cap),
        `p_value`, `p_adjusted`, `reject`; `None` with a `contrast`); `conf_level`, `alpha`, `p_adjust`
        and `log_base` (2 for `limma_voom()`; for `limma()`, `exp(1)` with a log norm, else `NA`).
        `limma_voom()` adds `filtered` (per feature), `lib_size` (the effective library sizes) and
        `norm_factors`, `span`, and voom's mean-variance points and curve, `voom_xy` and `voom_line`
        (data frames of `x`, `y`; limma's `voom.xy`, `voom.line`). `limma()` adds `pseudocount` and
        `trend`.

    References
    ----------
    Smyth, G. K. (2004). Linear models and empirical Bayes methods for assessing differential expression
    in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*, 3(1),
    Article 3. https://doi.org/10.2202/1544-6115.1027

    Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: precision weights unlock linear model
    analysis tools for RNA-seq read counts. *Genome Biology*, 15, R29.
    https://doi.org/10.1186/gb-2014-15-2-r29

    Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., & Smyth, G. K. (2015). limma
    powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids
    Research*, 43, e47. https://doi.org/10.1093/nar/gkv007

    Phipson, B., Lee, S., Majewski, I. J., Alexander, W. S., & Smyth, G. K. (2016). Robust
    hyperparameter estimation protects against hypervariable genes and improves power to detect
    differential expression. *Annals of Applied Statistics*, 10, 946-963.
    https://doi.org/10.1214/16-AOAS920

    Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to pathways: differential
    expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline.
    *F1000Research*, 5, 1438. https://doi.org/10.12688/f1000research.8987.2

    Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential expression
    analysis of RNA-seq data. *Genome Biology*, 11, R25. https://doi.org/10.1186/gb-2010-11-3-r25

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.limma(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/limma_voom.html
    """


@native
def limma_voom(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "tmm",
    filter: bool = True,
    span: Union[float, Literal["auto"]] = "auto",
    conf_level: float = 0.95,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """limma-voom.

    Linear models per feature with limma's empirical Bayes moderation of the residual variances (Smyth
    2004): `limma()` on a normalized table, and `limma_voom()` on counts, with voom's precision weights
    (Law et al. 2014).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        Counts (whole numbers are not required, but the column totals must be library sizes: not
        proportions, CPM or rarefied values).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        The grouping to compare: the name of a column of `data`, or a vector with one value per sample.
        `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest (the one `plot()` shows by default), a variable
        of `data` that is a term of `formula`. `None` (the default) for the first term.
    contrast : str or list of str, default None
        `None` (the default) to test every coefficient of the design except the intercept, each against
        zero; or two levels of a categorical variable, `c(treatment, reference)` (of `groups`, or else
        the first factor of `formula` that has both), to test their difference (limma's
        `contrasts.fit()`).
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "tmm"
        The library-size normalization, by name: `"tmm"` (the default: edgeR's TMM factors, Robinson &
        Oshlack 2010, as `normLibSizes()`), `"none"` (the column totals), or another size-factor norm of
        `size_factors()` (`"rle"`, `"rle_poscounts"`, `"css"`, `"gmpr"`), whose factors s_i become
        edgeR-style normalization factors s_i / N_i, scaled to a geometric mean of 1.
    filter : bool, default True
        `True` (the default) to keep only the features with enough counts first, as edgeR's
        `filterByExpr()` with its defaults (see Filtering); filtered features are reported with `NaN`
        statistics, never rejected, and flagged in the `filtered` attribute.
    span : float or "auto", default "auto"
        The span of voom's lowess curve (a proportion of the features). `"auto"` (the default) chooses
        it from the number of features G kept, as limma 4: 0.3 + 0.7 (50 / G)^(1/3), or 1 for G ≤ 50,
        and says which, to 3 digits (see mieco_conditions); `None` is the same. Above 0 and at most 1.
    conf_level : float, default 0.95
        The confidence level of the intervals `ci_lower`, `ci_upper` (moderated t, as limma's
        `topTable(confint = True)`). Above 0 and below 1.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features, within each covariate: any method of
        `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `limma_voom`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"f_test"`,
        `"levels"`.

        A data frame of kind `["limma_voom", "da", "features"]` or `["limma", "da", "features"]` (see
        mieco_kinds; its plots are described in limma_voom_plots) with a row per feature and tested
        covariate (each design column but the intercept; or one row per feature for a `contrast`):

        - `feature`, `covariate`: as the design's column names (`stats::model.matrix()`), or the
          contrast, such as `"status: case vs control"`.
        - `log2_fc` (`limma_voom()`) or `estimate` (`limma()`): the coefficient, limma's `logFC`; in
          log2 counts per million for `limma_voom()`, in `norm` units for `limma()`.
        - `ci_lower`, `ci_upper`: its confidence interval.
        - `t`, `df_total`: the moderated t-statistic and its degrees of freedom.
        - `ave_expr`: the feature's mean log2 CPM (`limma_voom()`) or mean normalized value (`limma()`),
          limma's `AveExpr`.
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`), `contrast`, `design`,
        `norm`; `df_prior` and `s2_prior` (limma's `df.prior` and `s2.prior`: one prior variance, or one
        per feature with `trend=True`); per feature `s2_post` (the moderated variances), `df_residual`
        and `mean` (= `ave_expr`); `f_test`, a data frame of the moderated F-test of all the columns of
        the term of interest at once (`term`, else the first term; limma's `topTable(coef = )` F, with
        columns `feature`, `f`, `df1`, `df2` (d_0 + d_g, which unlike `df_total` limma doesn't cap),
        `p_value`, `p_adjusted`, `reject`; `None` with a `contrast`); `conf_level`, `alpha`, `p_adjust`
        and `log_base` (2 for `limma_voom()`; for `limma()`, `exp(1)` with a log norm, else `NA`).
        `limma_voom()` adds `filtered` (per feature), `lib_size` (the effective library sizes) and
        `norm_factors`, `span`, and voom's mean-variance points and curve, `voom_xy` and `voom_line`
        (data frames of `x`, `y`; limma's `voom.xy`, `voom.line`). `limma()` adds `pseudocount` and
        `trend`.

    References
    ----------
    Smyth, G. K. (2004). Linear models and empirical Bayes methods for assessing differential expression
    in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*, 3(1),
    Article 3. https://doi.org/10.2202/1544-6115.1027

    Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: precision weights unlock linear model
    analysis tools for RNA-seq read counts. *Genome Biology*, 15, R29.
    https://doi.org/10.1186/gb-2014-15-2-r29

    Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., & Smyth, G. K. (2015). limma
    powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids
    Research*, 43, e47. https://doi.org/10.1093/nar/gkv007

    Phipson, B., Lee, S., Majewski, I. J., Alexander, W. S., & Smyth, G. K. (2016). Robust
    hyperparameter estimation protects against hypervariable genes and improves power to detect
    differential expression. *Annals of Applied Statistics*, 10, 946-963.
    https://doi.org/10.1214/16-AOAS920

    Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to pathways: differential
    expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline.
    *F1000Research*, 5, 1438. https://doi.org/10.12688/f1000research.8987.2

    Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential expression
    analysis of RNA-seq data. *Genome Biology*, 11, R25. https://doi.org/10.1186/gb-2010-11-3-r25

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.limma_voom(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/limma_voom.html
    """


@native
def linda(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    zero_handling: Literal["adaptive", "pseudocount", "imputation"] = "adaptive",
    pseudocount: Union[float, Literal["auto"]] = "auto",
    zeros: Union[str, None] = None,
    corr_cut: float = 0.1,
    outlier_pct: float = 0.03,
    standardize: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Linear Models for Differential Abundance (LinDA).

    Tests each feature for differential abundance with LinDA (Zhou et al. 2022): an ordinary linear
    model of the feature's centred log2 ratios (clr, in log2), whose coefficients are then corrected for
    the bias that the composition puts on all of them, estimated as their mode across features. Fast,
    and robust to strong compositional effects.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    margin : {1, 2}, default 1
        The margin containing samples.
    zero_handling : {"adaptive", "pseudocount", "imputation"}, default "adaptive"
        How zeros of counts are replaced before taking logs: `"pseudocount"` (add `pseudocount` to every
        value), `"imputation"` (a zero becomes the sample's total divided by the largest total among the
        samples where the feature is zero), or `"adaptive"` (the default): imputation if the samples'
        totals are associated with the design (see Zeros), else the pseudocount.
    pseudocount : float or "auto", default "auto"
        For `zero_handling="pseudocount"` (or `"adaptive"` choosing it): the value added to every count.
        `"auto"` (the default) adds nothing when the (winsorized) table has no zeros, else half its
        smallest value above zero, to two significant digits (0.5 for counts), and says so (see
        mieco_conditions); `None` is the same. Above 0.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of a pseudocount: the name of a method of `replace_zeros()`
        (`"mult"`, `"czm"`, `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no
        replacement).
    corr_cut : float, default 0.1
        For `zero_handling="adaptive"`: imputation is chosen when a design column's p-value for its
        association with the samples' log totals is at most `corr_cut`. At least 0 and below 1.
    outlier_pct : float, default 0.03
        The proportion of each feature's values that is expected to be outliers: values above its `1 -
        outlier_pct` quantile are winsorized (brought down to it). At least 0 and below 1.
    standardize : bool, default True
        `True` (the default, as LinDA) to centre and scale every numeric variable of `formula` to unit
        standard deviation before fitting, so that their coefficients are per standard deviation;
        `False` for coefficients per unit.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing every feature, separately for each covariate: any method
        of `stats::p.adjust()` (`"BH"`, the default, as mieco's other DA methods and LinDA; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `linda`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["linda", "da", "features"]` (see mieco_kinds; its plots are described in
        linda_plots) with a row per feature and covariate (every design column but the intercept), in
        the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"statusmoderate"`,
          `"age"`).
        - `log2_fc`: the bias-corrected coefficient, a log2 fold change in abundance (per standard
          deviation of a numeric covariate when `standardize=True`).
        - `se`: its standard error.
        - `t`: `log2_fc / se`.
        - `dof`: the degrees of freedom, the number of samples minus the rank of the design; with a
          random intercept, Satterthwaite's, per feature and covariate.
        - `p_value`: 2 F_t(-|t|).
        - `p_adjusted`: adjusted with `p_adjust`, per covariate.
        - `reject`: `p_adjusted <= alpha` (`False` where `NaN`).

        Coefficients that can't be estimated (an aliased design column) are `NaN`. Attributes: `method`
        (`"linda"`), `formula`, `term` (the term of interest, or `None`), `design` (the model matrix,
        standardized), `standardize`, `zero_handling` (what was done: `"pseudocount"`, `"imputation"`,
        or `"half_min"` for proportions), `pseudocount` (the value added; 0 when none was),
        `outlier_pct`, `alpha`, `p_adjust`, `log_base` (`2`), `bias` (the estimated bias of each
        covariate's coefficients: their mode, which was subtracted), `vcov` (a feature × design column ×
        design column array, each feature's covariance matrix of the coefficients), and per feature
        (named by feature): `mean` (the mean of its centred log2 values, its mean clr abundance) and
        `resid_sd` (the residual standard deviation of its fit). With a random intercept, also `random`
        (its grouping variable) and per feature `random_sd` (the random intercepts' standard deviation;
        `vcov` and `resid_sd` are then the mixed model's). `plot()` draws volcano, effect, MA and forest
        plots of them (linda_plots).

    References
    ----------
    Zhou, H., He, K., Chen, J., & Zhang, X. (2022). LinDA: linear models for differential abundance
    analysis of microbiome compositional data. *Genome Biology*, 23, 95.
    https://doi.org/10.1186/s13059-022-02655-5

    Yang, L., & Chen, J. (2023). Benchmarking differential abundance analysis methods for correlated
    microbiome sequencing data. *Briefings in Bioinformatics*, 24, bbac607.
    https://doi.org/10.1093/bib/bbac607

    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Fukunaga, K., & Hostetler, L. (1975). The estimation of the gradient of a density function, with
    applications in pattern recognition. *IEEE Transactions on Information Theory*, 21, 32-40.
    https://doi.org/10.1109/TIT.1975.1055330

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.linda(study, formula="~ diet + (1 | subject)")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/linda.html
    """


@native
def list_da_tests(
    val: Literal["data.frame", "list", "func", "id", "name", "design"] = "data.frame",
    nm: Union[Literal["id", "name"], None] = None,
) -> Result:
    """Find and Browse Differential Abundance Methods.

    Programmatic access to the list of differential-abundance methods that `da_test()` runs, and their
    associated functions.

    Parameters
    ----------
    val : {"data.frame", "list", "func", "id", "name", "design"}, default "data.frame"
        Sets the return value for this function call.
    nm : {"id", "name"}, default None
        What value to use for the names of the returned object. `None`: No names.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_da_test()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Welch t-test"`
        - `id` : Method ID - also the name of the function, e.g. `"da_ttest"`
        - `design` : `"groups"` (one grouping, given as `groups`) or `"model"` (a model: `groups` and
          `given`, or `formula`)
        - `effect` : The result's column of effect sizes, e.g. `"log2_fc"`, or `NA` (ANCOM gives none)
        - `base` : The base of the effect sizes' logs: `"e"`, `"2"`, or `"norm"` (natural logs for a
          log-ratio `norm`, no logs otherwise); `"logit"` for log odds ratios (`corncob()`); `NA`
          without effect sizes
        - `zero_free_ok` : Whether the method may be given a table with its zeros replaced
          (`replace_zeros()`): `False` for the methods that model counts
        - `signed` : Whether the effect sizes have a direction, so that they rank the features for
          `log_ratio_features()` and rank plots: `False` for LEfSe's LDA scores (a magnitude, with the
          class in `enriched`) and for ANCOM
        - `settings` : The method's settings that `da_sensitivity()` can vary, e.g. `"pseudocount,
          zeros, norm"`, or `NA` for none
        - `default_settings` : Those it varies when the call varies none, e.g. `"pseudocount, zeros"`
        - `setting_values` : The values each setting is varied over, when the call varies none or gives
          the setting `True`, e.g. `"pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl"`, or `NA`
        - `func` : The function for this method, e.g. `mieco::da_ttest`
        - `params` : Formal args for `func`, e.g. `["counts", "groups", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_da_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_da_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.list_da_tests()
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_tests.html
    """


@native
def maaslin2(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    zeros: Union[str, None] = None,
    norm: str = "percent",
    transform: Literal["log", "logit", "ast", "none"] = "log",
    analysis_method: Literal["lm"] = "lm",
    min_abundance: float = 0,
    min_prevalence: float = 0.1,
    min_variance: float = 0,
    standardize: bool = True,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Multivariable Association with Linear Models (MaAsLin 2).

    Fits, for each feature, a linear model of its normalized and transformed abundance on the covariates
    of a model (Mallick et al. 2021), after filtering out rare and constant features, and adjusts the
    coefficients' p-values together. With the defaults, the model is of log_2 relative abundance, zeros
    replaced by half the feature's smallest non-zero proportion. A port of Maaslin2 1.28.0's linear
    models.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features), counts or proportions.
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    margin : {1, 2}, default 1
        The margin containing samples.
    zeros : {"mult", "czm", "gbm", "sq", "bl"}, default None
        A zero replacement to use instead of the transform's own handling of zeros (half the feature's
        smallest non-zero proportion): the name of a method of `replace_zeros()` (`"mult"`, `"czm"`,
        `"gbm"`, `"sq"` or `"bl"`; flexible matching). `None`: Default: `None` (no replacement).
    norm : {"none", "percent", "clr", "css", "tmm"}, default "percent"
        How the kept features are normalized (MaAsLin 2's `normalization`): `"percent"` (the default;
        each sample's values divided by its total over the kept features, MaAsLin 2's `"TSS"`), `"clr"`
        (MaAsLin 2's `"CLR"`: ln(x + 1) minus its mean over the sample's kept features), `"css"`
        (MaAsLin 2's `"CSS"`: metagenomeSeq's cumulative-sum scaling, with `cumNormStat()`'s percentile,
        as `MRcounts(norm = True)`), `"tmm"` (MaAsLin 2's `"TMM"`: each sample divided by its edgeR TMM
        effective library size and multiplied by their mean), or `"none"`.
    transform : {"log", "logit", "ast", "none"}, default "log"
        The transform of the normalized values (MaAsLin 2's `transform`): `"log"` (the default): log_2,
        each feature's zeros replaced first by half its smallest positive value; `"logit"`: ln(x / (1 -
        x)), with 0 for values of 0 or 1; `"ast"`: the arcsine square root, sign(x) arcsin√(|x|); or
        `"none"`.
    analysis_method : {"lm"}, default "lm"
        The per-feature model: `"lm"` (the default and only choice; MaAsLin 2's `"LM"`).
    min_abundance : float, default 0
        A feature is tested only when more than `min_prevalence` (a proportion) of the samples have a
        value above `min_abundance`, in `counts` as given.
    min_prevalence : float, default 0.1
        A feature is tested only when more than `min_prevalence` (a proportion) of the samples have a
        value above `min_abundance`, in `counts` as given. At least 0 and at most 1.
    min_variance : float, default 0
        A feature is tested only when the variance of its values in `counts` (over the samples) is above
        this.
    standardize : bool, default True
        `True` (the default, as MaAsLin 2) to centre and scale every numeric variable of `formula` to
        unit standard deviation before fitting, so that their coefficients are per standard deviation;
        `False` for coefficients per unit.
    alpha : float, default 0.05
        The significance level for `reject` (MaAsLin 2's `max_significance`). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features and covariates: any method of
        `stats::p.adjust()` (`"BH"`, the default, as mieco's other DA methods and MaAsLin 2; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `maaslin2`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["maaslin2", "da", "features"]` (see mieco_kinds; its plots are described
        in maaslin2_plots) with a row per feature and covariate (every design column but the intercept),
        in the order of `counts`:

        - `feature`, `covariate`: the feature's name (or its index as text), and the design column, as
          `stats::model.matrix()` names it (`"statusmoderate"`, `"age"`).
        - `coef`, `se`: the coefficient, in units of the transformed abundance (log2 fold change in
          relative abundance, with the defaults), and its standard error.
        - `dof`: its degrees of freedom: the residual's, or with a random intercept Satterthwaite's.
        - `n`: the number of samples; `n_nonzero`: those where the feature's value is above 0 (MaAsLin
          2's `N` and `N.not.zero`).
        - `p_value`, `p_adjusted`: the t-test's p-value and its adjustment (MaAsLin 2's `pval` and
          `qval`).
        - `reject`: `True` when `p_adjusted` is at most `alpha`.
        - `flag`: why a feature has no results, or `NA`: `"Filtered: min_prevalence"`, `"Filtered:
          min_variance"` (left out by the filters, before normalizing), `"All values are the same"`
          (constant after transforming), `"The mixed model did not converge"`, or `"Aliased: a
          combination of other design columns"`.

        Values that can't be estimated are `NaN`. Attributes: `method` (`"maaslin2"`), `formula`, `term`
        (the term of interest, or `None`), `design` (the model matrix, standardized), `random` (with a
        random intercept: its grouping variable), `norm`, `transform`, `analysis_method`, `alpha`,
        `p_adjust`, `filters` (the values of `min_abundance`, `min_prevalence` and `min_variance`),
        `log_base` (of the coefficients: `2` with `transform="log"`, `exp(1)` with `"logit"`, or with
        `norm="clr"` and `transform="none"`; else `NA`), and per feature (named by feature, `NaN` for
        those filtered out) `mean` (its mean transformed abundance), `prevalence` (the proportion of
        samples where its value is above 0), `resid_sd` (the model's residual standard deviation) and,
        with a random intercept, `random_sd` (the random intercepts' standard deviation). `plot()` draws
        volcano, MA, forest and rank plots (maaslin2_plots).

    References
    ----------
    Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable association discovery in
    population-scale meta-omics studies. *PLoS Computational Biology*, 17(11), e1009442.
    https://doi.org/10.1371/journal.pcbi.1009442

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial differential abundance analysis
    methods: current status and potential solutions. *Microbiome*, 10, 130.
    https://doi.org/10.1186/s40168-022-01320-0

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.maaslin2(study, formula="~ diet + ph")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/maaslin2.html
    """


@native
def maaslin3(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "percent",
    transform: Literal["log", "none"] = "log",
    standardize: bool = True,
    augment: bool = True,
    median_comparison_abundance: bool = True,
    median_comparison_prevalence: bool = False,
    median_comparison_abundance_threshold: float = 0,
    median_comparison_prevalence_threshold: float = 0,
    subtract_median: bool = False,
    warn_prevalence: bool = True,
    small_random_effects: bool = False,
    n_draws: int = 10000,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    seed: int = 0,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Multivariable Association with Linear Models (MaAsLin 3).

    Tests each feature for association with the covariates of a model, twice (Nickols et al. 2026): its
    **abundance** where it is present (a linear model of its log2 relative abundance, zeros left out)
    and its **prevalence** (a logistic model of whether it is present). Abundance coefficients are
    tested against the median coefficient over all features (the *median comparison*), which turns a
    change in relative abundance into a statement about absolute abundance when the typical feature
    doesn't change. A joint p-value combines the two models. A port of maaslin3 1.4.0.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of non-negative abundances (samples × features), counts or proportions.
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "rclr"}, default "percent"
        How abundances are normalized for the abundance model: `"percent"` (the default; each sample's
        values divided by its total, maaslin3's `"TSS"`), `"rclr"` (log ratios to the geometric mean of
        the sample's non-zero values, natural log; maaslin3's `"CLR"`), or `"none"`.
    transform : {"log", "none"}, default "log"
        `"log"` (the default): log_2 of the normalized values; or `"none"`.
    standardize : bool, default True
        `True` (the default, as maaslin3) to centre and scale every numeric variable of `formula` to
        unit standard deviation before fitting, so that their coefficients are per standard deviation;
        `False` for coefficients per unit.
    augment : bool, default True
        `True` (the default, as maaslin3) to fit the prevalence model to augmented data, which keeps its
        estimates finite when a covariate separates the samples where a feature is present from those
        where it is absent (see The prevalence model).
    median_comparison_abundance : bool, default True
        Whether to test each model's coefficients against their median over the features (see The median
        comparison), rather than against 0.
    median_comparison_prevalence : bool, default False
        Whether to test each model's coefficients against their median over the features (see The median
        comparison), rather than against 0.
    median_comparison_abundance_threshold : float, default 0
        A coefficient within this distance of the median gets a p-value of 1 in the median comparison
        (divided by the standard deviation of the design column when it isn't 0/1). At least 0.
    median_comparison_prevalence_threshold : float, default 0
        A coefficient within this distance of the median gets a p-value of 1 in the median comparison
        (divided by the standard deviation of the design column when it isn't 0/1). At least 0.
    subtract_median : bool, default False
        `True` to report the coefficients of a model with a median comparison minus that median; `False`
        (the default) for the coefficients as fitted.
    warn_prevalence : bool, default True
        `True` (the default, as maaslin3) to flag prevalence associations that a stronger abundance
        association in the same direction may have caused (see Flags).
    small_random_effects : bool, default False
        With a random intercept, `True` to fit the prevalence model with its grouping as a fixed effect
        instead (as maaslin3's option of that name), which is better when the groups have few samples
        each (fewer than about 4).
    n_draws : int, default 10000
        The number of Monte Carlo draws for the median comparison's covariances: 2 to 10,000,000. At
        least 2 and at most 1e+07.
    alpha : float, default 0.05
        The significance level for `reject`, `reject_abundance` and `reject_prevalence` (maaslin3's
        `max_significance`). Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features and covariates: any method of
        `stats::p.adjust()` (`"BH"`, the default, as mieco's other DA methods and maaslin3; `"holm"`,
        `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BY"`, `"fdr"`, `"none"`).
    seed : int, default 0
        An integer seed for the median comparison's Monte Carlo draws.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `maaslin3`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["maaslin3", "da", "features"]` (see mieco_kinds; its plots are described
        in maaslin3_plots) with a row per feature and covariate (every design column but the intercept),
        in the order of `counts`:

        - `feature`, `covariate`: the feature's name (or its index as text), and the design column, as
          `stats::model.matrix()` names it (`"statusmoderate"`, `"age"`).
        - `coef_abundance`, `se_abundance`: the abundance model's coefficient (log2 fold change in
          relative abundance where present, with the default `norm` and `transform`) and its standard
          error.
        - `dof_abundance`: its degrees of freedom: the residual's, or with a random intercept
          Satterthwaite's.
        - `null_abundance`: the value it was tested against: the median, with a median comparison, else
          0.
        - `p_abundance`, `q_abundance`: its p-value and adjusted p-value.
        - `coef_prevalence`, `se_prevalence`, `null_prevalence`, `p_prevalence`, `q_prevalence`: the
          same for the prevalence model (log odds ratios; Wald z-tests).
        - `n_nonzero`: the number of samples where the feature is present.
        - `flag_abundance`, `flag_prevalence`: maaslin3's error or warning for the fit, or `NA` (see
          **Flags**).
        - `p_value`, `p_adjusted`: the joint p-value of the two models and its adjustment.
        - `reject`: `True` when the joint adjusted p-value is at most `alpha`, or either model's is (and
          that model has no flag): maaslin3's significant associations.
        - `reject_abundance`, `reject_prevalence`: each model's own decision (adjusted p-value at most
          `alpha`, no flag).

        Values that can't be estimated are `NaN`. Attributes: `method` (`"maaslin3"`), `formula`, `term`
        (the term of interest, or `None`), `design` (the model matrix, standardized), `random` (with a
        random intercept: its grouping variable), `norm`, `transform`, `alpha`, `p_adjust`, `log_base`
        (of the abundance coefficients: `2` with `transform="log"`, `exp(1)` with `norm="rclr"`, else
        `NA`), and per feature (named by feature) `mean` (its mean transformed abundance where present),
        `prevalence` (the proportion of samples where it is present), `resid_sd` (the abundance model's
        residual standard deviation) and, with a random intercept, `random_sd` (the abundance model's
        random intercepts' standard deviation). `plot()` draws volcano, MA, forest and rank plots of
        either model (maaslin3_plots).

    References
    ----------
    Nickols, W. A., Kuntz, T., Shen, J., et al. (2026). MaAsLin 3: refining and extending generalized
    multivariable linear models for meta-omic association discovery. *Nature Methods*, 23(3), 554-564.
    https://doi.org/10.1038/s41592-025-02923-9

    Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable association discovery in
    population-scale meta-omics studies. *PLoS Computational Biology*, 17(11), e1009442.
    https://doi.org/10.1371/journal.pcbi.1009442

    Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using
    lme4. *Journal of Statistical Software*, 67(1), 1-48. https://doi.org/10.18637/jss.v067.i01

    Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017). lmerTest package: tests in linear
    mixed effects models. *Journal of Statistical Software*, 82(13), 1-26.
    https://doi.org/10.18637/jss.v082.i13

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.maaslin3(study, formula="~ diet + ph")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/maaslin3.html
    """


@native
def match_da_test(
    test: str,
) -> Result:
    """Find and Browse Differential Abundance Methods.

    Programmatic access to the list of differential-abundance methods that `da_test()` runs, and their
    associated functions.

    Parameters
    ----------
    test : str
        The name of a DA method to search for.

    Returns
    -------
    Result
        What the function gives, as R has it.

        **`match_da_test()`**

        A `list` with the following elements.

        - `name` : Method name, e.g. `"Welch t-test"`
        - `id` : Method ID - also the name of the function, e.g. `"da_ttest"`
        - `design` : `"groups"` (one grouping, given as `groups`) or `"model"` (a model: `groups` and
          `given`, or `formula`)
        - `effect` : The result's column of effect sizes, e.g. `"log2_fc"`, or `NA` (ANCOM gives none)
        - `base` : The base of the effect sizes' logs: `"e"`, `"2"`, or `"norm"` (natural logs for a
          log-ratio `norm`, no logs otherwise); `"logit"` for log odds ratios (`corncob()`); `NA`
          without effect sizes
        - `zero_free_ok` : Whether the method may be given a table with its zeros replaced
          (`replace_zeros()`): `False` for the methods that model counts
        - `signed` : Whether the effect sizes have a direction, so that they rank the features for
          `log_ratio_features()` and rank plots: `False` for LEfSe's LDA scores (a magnitude, with the
          class in `enriched`) and for ANCOM
        - `settings` : The method's settings that `da_sensitivity()` can vary, e.g. `"pseudocount,
          zeros, norm"`, or `NA` for none
        - `default_settings` : Those it varies when the call varies none, e.g. `"pseudocount, zeros"`
        - `setting_values` : The values each setting is varied over, when the call varies none or gives
          the setting `True`, e.g. `"pseudocount: 0.1, 0.5, 1; zeros: mult, czm, gbm, sq, bl"`, or `NA`
        - `func` : The function for this method, e.g. `mieco::da_ttest`
        - `params` : Formal args for `func`, e.g. `["counts", "groups", ...]`
        - `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
        - `added` : The version of mieco that added it

        **`list_da_tests()`**

        The returned object's type and values are controlled with the `val` and `nm` arguments.

        - `val="data.frame"` : The data.frame from which the below options are sourced.
        - `val="list"` : A list of objects as returned by `match_da_test()` (above).
        - `val="func"` : A list of functions.
        - `val="id"` : A character vector of method IDs.
        - `val="name"` : A character vector of method names.
        - `val="design"` : A character vector of each method's design.

        If `nm` is set, then the names of the vector or list will be the method ID (`nm="id"`) or name
        (`nm="name"`). When `val="data.frame"`, the names will be applied to the `rownames()` property
        of the `data.frame`.

    Examples
    --------
    >>> import mieco
    >>> r = mieco.match_da_test("ANCOM-BC2")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/da_tests.html
    """


@native
def metagenomeseq(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    contrast: Union[Columns, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "css",
    shrink_positive: bool = True,
    shrink_zero: bool = False,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """metagenomeSeq (zero-inflated log-normal).

    The two differential abundance models of metagenomeSeq (Paulson et al. 2013): `metagenomeseq()` is
    its `fitFeatureModel()`, a zero-inflated log-normal model of two groups, which the authors
    recommend; `metagenomeseq_zig()` is its `fitZig()`, the zero-inflated Gaussian mixture model (ZIG)
    that most papers cite. Both use cumulative-sum scaling (CSS) normalization.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    groups : name of a column of the metadata, or one value per sample
        The grouping to compare, the name of a column of `data` or one value per sample; two groups, or
        pick two with `contrast`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    contrast : str or list of str, default None
        `None` (the default) when `groups` has exactly two groups: the first (sorted, or the first
        factor level) is the reference.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"percent", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "css"
        The size factors s_j that scale each sample: `"css"` (the default: metagenomeSeq's `cumNorm()`,
        see `size_factors()`), or `"tmm"`, `"rle"`, `"rle_poscounts"`, `"gmpr"` or `"percent"` (the
        sample totals).
    shrink_positive : bool, default True
        `fitFeatureModel()`'s `spos` and `szero`: whether to shrink the positive part's variances
        (limma's `squeezeVar()`) and group coefficients (a ridge regression), and the zero part's
        coefficients (a penalized logistic regression).
    shrink_zero : bool, default False
        `fitFeatureModel()`'s `spos` and `szero`: whether to shrink the positive part's variances
        (limma's `squeezeVar()`) and group coefficients (a ridge regression), and the zero part's
        coefficients (a penalized logistic regression).
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features (within each covariate for
        `metagenomeseq_zig()`): any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `metagenomeseq`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        ; its plots are described in metagenomeseq_plots.

        `metagenomeseq()`: a data frame of kind `["metagenomeseq", "da", "features"]` (see mieco_kinds),
        one row per feature:

        - `feature`.
        - `log_fc`: the natural log fold change of the treatment group over the reference
          (`fitFeatureModel()`'s `logFC`).
        - `se`, `z`: its standard error, and `log_fc / se`.
        - `adj_factor`: the part of `log_fc` from the zero model (0 for the features positive in nearly
          every sample; `NaN` for the fallback features).
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
        - `n_positive`: the samples where the feature is positive.
        - `flag`: `NA`, or why the feature was treated differently: `"fallback"` (too few positive
          values in a group, or a positive variance of 0: fitted by the linear model of log(m + 1), see
          **Details**), `"zero_exclude"` (positive in all but at most 3 samples: no zero model), or
          `"singular"` (the information matrix of its standard error is singular: `se` and the p-values
          are `NaN`).

        Attributes: `method`, `contrast` (the two groups), `n` (their sizes), `norm`, `size_factors` and
        `norm_factors` (metagenomeSeq's `normFactors`: CSS's own, else the size factors) of the samples
        used, `tau` (the ridge regressions' scales, positive and zero part), `df_prior` and `s2_prior`
        (`squeezeVar()`'s prior of the positive variances), `smode` (the modes of the positive and zero
        parts' variances), `alpha`, `p_adjust`, `log_base` (`exp(1)`), and per feature `mean` (the mean
        log normalized positive value, for MA plots).

        `metagenomeseq_zig()`: a data frame of kind `["metagenomeseq_zig", "da", "features"]` with a row
        per feature and covariate (each design column but the intercept and `"scalingFactor"`):

        - `feature`, `covariate`.
        - `log2_fc`: the coefficient, a log2 fold change for a factor's level.
        - `se`, `t`, `df_total`: its moderated standard error, t-statistic and degrees of freedom
          (limma's `eBayes()`).
        - `p_value`, `p_adjusted`, `reject`.
        - `n_effective`: the feature's effective samples, Σ_j (1 - z_(ij))
          (`calculateEffectiveSamples()`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`), `design` (with the
        scaling column), `norm_factors` (CSS's, `None` without `css_offset`), `lib_size`, `zero_coef`
        (the zero model's coefficients), `n_iters` (the EM iterations run), `converged` (per feature:
        `False` when it was still being refitted after `max_iters`), `df_prior`, `s2_prior`, per feature
        `s2_post`, `df_residual` and `mean` (the mean log2 count, limma's `Amean`), `alpha`, `p_adjust`
        and `log_base` (2).

    References
    ----------
    Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013). Differential abundance analysis for
    microbial marker-gene surveys. *Nature Methods*, 10, 1200-1202. https://doi.org/10.1038/nmeth.2658

    Smyth, G. K. (2004). Linear models and empirical Bayes methods for assessing differential expression
    in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*, 3(1),
    Article 3. https://doi.org/10.2202/1544-6115.1027

    Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths for generalized linear
    models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22.
    https://doi.org/10.18637/jss.v033.i01

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable association discovery in
    population-scale meta-omics studies. *PLoS Computational Biology*, 17(11), e1009442.
    https://doi.org/10.1371/journal.pcbi.1009442

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial differential abundance analysis
    methods: current status and potential solutions. *Microbiome*, 10, 130.
    https://doi.org/10.1186/s40168-022-01320-0

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.metagenomeseq(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/metagenomeseq.html
    """


@native
def metagenomeseq_zig(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    margin: Literal[1, 2] = 1,
    css_offset: bool = True,
    df_method: Literal["modified", "default"] = "modified",
    max_iters: int = 10,
    tol: float = 0.0001,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """metagenomeSeq (zero-inflated Gaussian).

    The two differential abundance models of metagenomeSeq (Paulson et al. 2013): `metagenomeseq()` is
    its `fitFeatureModel()`, a zero-inflated log-normal model of two groups, which the authors
    recommend; `metagenomeseq_zig()` is its `fitZig()`, the zero-inflated Gaussian mixture model (ZIG)
    that most papers cite. Both use cumulative-sum scaling (CSS) normalization.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`, as `da_lm()`. `None`: No groups.
    term : str, default None
        With `formula`: the name of its term of interest, as `da_lm()`. `None`: The first term of
        `formula`.
    margin : {1, 2}, default 1
        The margin containing samples.
    css_offset : bool, default True
        `True` (the default, metagenomeSeq's `useCSSoffset`) to add each sample's log_2(s_j / 1000 + 1),
        with s_j its CSS normalization factor, to the count model's design as a covariate
        (`"scalingFactor"`, not tested); `False` to leave normalization to the user (put a factor in
        `data` and `formula`).
    df_method : {"modified", "default"}, default "modified"
        The residual degrees of freedom given to the empirical Bayes step: `"modified"` (the default,
        `zigControl()`'s `dfMethod`), the effective samples Σ_j (1 - z_ij) minus the number of design
        columns; or `"default"`, the samples minus the design's rank.
    max_iters : int, default 10
        The EM algorithm's cap on iterations (default 10) and tolerance (default `1e-4`): a feature
        stops being refitted when its negative log likelihood improves by a smaller proportion
        (`zigControl()`'s `maxit` and `tol`). At least 1 and at most 1e+09.
    tol : float, default 0.0001
        The EM algorithm's cap on iterations (default 10) and tolerance (default `1e-4`): a feature
        stops being refitted when its negative log likelihood improves by a smaller proportion
        (`zigControl()`'s `maxit` and `tol`). At least 0.
    alpha : float, default 0.05
        The significance level of the adjusted p-values: `reject` is `p_adjusted <= alpha`. Above 0 and
        below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values for testing many features (within each covariate for
        `metagenomeseq_zig()`): any method of `stats::p.adjust()`.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `metagenomeseq_zig`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`,
        `"levels"`.

        ; its plots are described in metagenomeseq_plots.

        `metagenomeseq()`: a data frame of kind `["metagenomeseq", "da", "features"]` (see mieco_kinds),
        one row per feature:

        - `feature`.
        - `log_fc`: the natural log fold change of the treatment group over the reference
          (`fitFeatureModel()`'s `logFC`).
        - `se`, `z`: its standard error, and `log_fc / se`.
        - `adj_factor`: the part of `log_fc` from the zero model (0 for the features positive in nearly
          every sample; `NaN` for the fallback features).
        - `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
        - `n_positive`: the samples where the feature is positive.
        - `flag`: `NA`, or why the feature was treated differently: `"fallback"` (too few positive
          values in a group, or a positive variance of 0: fitted by the linear model of log(m + 1), see
          **Details**), `"zero_exclude"` (positive in all but at most 3 samples: no zero model), or
          `"singular"` (the information matrix of its standard error is singular: `se` and the p-values
          are `NaN`).

        Attributes: `method`, `contrast` (the two groups), `n` (their sizes), `norm`, `size_factors` and
        `norm_factors` (metagenomeSeq's `normFactors`: CSS's own, else the size factors) of the samples
        used, `tau` (the ridge regressions' scales, positive and zero part), `df_prior` and `s2_prior`
        (`squeezeVar()`'s prior of the positive variances), `smode` (the modes of the positive and zero
        parts' variances), `alpha`, `p_adjust`, `log_base` (`exp(1)`), and per feature `mean` (the mean
        log normalized positive value, for MA plots).

        `metagenomeseq_zig()`: a data frame of kind `["metagenomeseq_zig", "da", "features"]` with a row
        per feature and covariate (each design column but the intercept and `"scalingFactor"`):

        - `feature`, `covariate`.
        - `log2_fc`: the coefficient, a log2 fold change for a factor's level.
        - `se`, `t`, `df_total`: its moderated standard error, t-statistic and degrees of freedom
          (limma's `eBayes()`).
        - `p_value`, `p_adjusted`, `reject`.
        - `n_effective`: the feature's effective samples, Σ_j (1 - z_(ij))
          (`calculateEffectiveSamples()`).

        Attributes: `method`, `formula`, `term` (the term of interest, or `None`), `design` (with the
        scaling column), `norm_factors` (CSS's, `None` without `css_offset`), `lib_size`, `zero_coef`
        (the zero model's coefficients), `n_iters` (the EM iterations run), `converged` (per feature:
        `False` when it was still being refitted after `max_iters`), `df_prior`, `s2_prior`, per feature
        `s2_post`, `df_residual` and `mean` (the mean log2 count, limma's `Amean`), `alpha`, `p_adjust`
        and `log_base` (2).

    References
    ----------
    Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013). Differential abundance analysis for
    microbial marker-gene surveys. *Nature Methods*, 10, 1200-1202. https://doi.org/10.1038/nmeth.2658

    Smyth, G. K. (2004). Linear models and empirical Bayes methods for assessing differential expression
    in microarray experiments. *Statistical Applications in Genetics and Molecular Biology*, 3(1),
    Article 3. https://doi.org/10.2202/1544-6115.1027

    Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths for generalized linear
    models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22.
    https://doi.org/10.18637/jss.v033.i01

    Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and microbial differential abundance
    strategies depend upon data characteristics. *Microbiome*, 5, 27.
    https://doi.org/10.1186/s40168-017-0237-y

    Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken promise: microbiome
    differential abundance methods do not control the false discovery rate. *Briefings in
    Bioinformatics*, 20, 210-221. https://doi.org/10.1093/bib/bbx104

    Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable association discovery in
    population-scale meta-omics studies. *PLoS Computational Biology*, 17(11), e1009442.
    https://doi.org/10.1371/journal.pcbi.1009442

    Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome differential abundance
    methods produce different results across 38 datasets. *Nature Communications*, 13, 342.
    https://doi.org/10.1038/s41467-022-28034-z

    Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial differential abundance analysis
    methods: current status and potential solutions. *Microbiome*, 10, 130.
    https://doi.org/10.1186/s40168-022-01320-0

    Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic benchmark for differential
    abundance testing and confounder adjustment in human microbiome studies. *Genome Biology*, 25, 247.
    https://doi.org/10.1186/s13059-024-03390-9

    Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary methods provide more
    replicable results in microbial differential abundance analysis. *Briefings in Bioinformatics*, 26,
    bbaf130. https://doi.org/10.1093/bib/bbaf130

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.metagenomeseq_zig(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/metagenomeseq.html
    """


@native
def rademu(
    counts: Counts,
    formula: Union[str, None] = None,
    data: Union[Metadata, None] = None,
    groups: Union[Samples, None] = None,
    term: Union[str, None] = None,
    subjects: Union[Samples, None] = DEFAULT,
    penalize: bool = True,
    score_tests: Union[bool, str, Table] = True,
    constraint_param: float = 0.1,
    margin: Literal[1, 2] = 1,
    alpha: float = 0.05,
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    conf_level: float = 0.95,
    max_iters: int = 1000,
    tol: float = 0.0001,
    max_abs_coef: float = 250,
    split: Union[Samples, None] = None,
    split_adjust: Literal["all", "level"] = "all",
    cpus: int = DEFAULT,
) -> Result:
    """Fold Differences Relative to the Typical Feature, with Robust Score Tests (radEmu).

    Estimates how many times more abundant each feature is with one unit more of a covariate, or in one
    group than another, relative to how much the typical feature changes (Clausen, Teichman & Willis
    2026). It needs no pseudocount and no reference feature, allows each sample and each feature its own
    detection efficiency, and tests each difference with a robust score test, which keeps its error rate
    with few samples and overdispersed counts.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of counts (samples × features).
    formula : str, default None
        The model, a one-sided formula over the columns of `data`, such as `~ status + age`, or the same
        as a string. `None` (the default) is `~ groups`.
    data : DataFrame, dict of columns or Dataset, default None
        A data frame of sample metadata, with the variables of `groups` or `formula`. `None`: No
        metadata: variables are given as values, one per sample, not as column names.
    groups : name of a column of the metadata, or one value per sample, default None
        One variable, as the whole model `~ groups`: the name of a column of `data`, or a vector with
        one value per sample. `None`: No groups.
    term : str, default None
        With `formula`, the name of its term of interest (a fixed effect; the one `plot()` shows by
        default). `None` (the default) for the first term.
    subjects : name of a column of the metadata, or one value per sample, default None
        For repeated measures: which samples are of the same subject (or cage, site, ...), as the name
        of a column of `data` or a vector with one value per sample (radEmu's `cluster`). `None`:
        Independent samples. With `mieco.options.key_defaults` on, a Dataset's `keys["subject"]` when
        left out.
    penalize : bool, default True
        `True` (the default) for estimates with Firth's bias reduction, which are finite even for a
        feature that is absent from a group; `False` for maximum likelihood, where such a feature has no
        finite estimate (the one given is where the fit stopped) and no standard error or test, and the
        tests of the others can take long.
    score_tests : bool or str or DataFrame or array, default True
        Which coefficients get a robust score test, the slow part: each test fits the whole model again
        without the difference it tests (see Run time).
    constraint_param : float, default 0.1
        What "the typical feature" is: the smoothing of the median (a pseudo-Huber median) of a
        covariate's coefficients over the features, which is set to 0. At least 0.001 and at most 1000.
    margin : {1, 2}, default 1
        The margin containing samples.
    alpha : float, default 0.05
        The significance level behind `reject`. Above 0 and below 1.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust the p-values over features, per covariate: `"BH"` (the default) or any other
        method of `stats::p.adjust()`.
    conf_level : float, default 0.95
        The confidence level of `ci_lower` and `ci_upper`. Above 0 and below 1.
    max_iters : int, default 1000
        The most rounds of the penalized fit (cycles of the likelihood fit when `penalize=False`). At
        least 1 and at most 10000.
    tol : float, default 0.0001
        The estimates are final when no coefficient moves by `tol` or more in a round of the penalized
        fit. At least 1e-08 and at most 1.
    max_abs_coef : float, default 250
        The largest coefficient allowed, in absolute value, relative to the reference that the fit uses
        internally. At least 10 and at most 1000.
    split : name of a column of the metadata, or one value per sample, default None
        To run the method separately within each level of a column of `data` (each body site, say): its
        name, or one value per sample, as `groups`. `None` (the default) for one analysis of all the
        samples.
    split_adjust : {"all", "level"}, default "all"
        With `split`: `"all"` (the default) adjusts the p-values by `p_adjust` over the features of all
        the levels together, `"level"` within each level alone.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `rademu`, `da`, `features`. Its tables, for `to_frame()`: `"tests"`, `"levels"`.

        A data frame of kind `["rademu", "da", "features"]` (see mieco_kinds; its plots are described in
        rademu_plots) with a row per feature and covariate (every design column but the intercept), in
        the order of `counts`:

        - `feature`: the feature's name, or its index as text.
        - `covariate`: the design column, as `stats::model.matrix()` names it (`"statussick"`, `"age"`).
        - `estimate`: the log fold difference (natural log), relative to the typical feature: 1 means
          that the feature is e = 2.72 times more abundant, compared with the typical fold difference of
          the features in the table.
        - `se`, `ci_lower`, `ci_upper`: its robust standard error and Wald confidence interval at
          `conf_level`.
        - `statistic`: the robust score statistic (with `score_tests=False`, the squared Wald
          statistic), χ²_1 without a difference.
        - `p_value`: its p-value (`NA`: not tested, or a zero comparison).
        - `p_adjusted`: adjusted with `p_adjust`, per covariate.
        - `reject`: `p_adjusted <= alpha` (`False` where `NA`).
        - `zero_comparison`: whether the coefficient compares two groups where the feature has no counts
          in either (a factor with three levels or more). Their p-values can be misleadingly small, so
          those of 0.01 or less are `NA`, as in radEmu.

        Attributes: `method` (`"rademu"`), `formula`, `term` (the term of interest, or `None`), `design`
        (the model matrix), `test` (`"score"` or `"wald"`), `penalize`, `constraint_param`,
        `conf_level`, `subjects` (each sample's, or `None`), `alpha`, `p_adjust`, `log_base` (e), `coef`
        (the coefficients, a design column × feature matrix, intercept included), `sample_effects` (z_i,
        named by sample), `fit_converged` (whether the estimates did), `converged` (whether each score
        test's null fit did, a feature × covariate matrix, `NA` where untested) and `mean` (the log10
        mean relative abundance, per feature).

    References
    ----------
    Clausen, D. S., Teichman, S., & Willis, A. D. (2026). Estimating ratios of means of multicategory
    data observed with sample and category perturbations. *Biometrika*, 113(2).
    https://doi.org/10.1093/biomet/asag009

    Kosmidis, I., & Firth, D. (2011). Multinomial logit bias reduction via the Poisson log-linear model.
    *Biometrika*, 98(3), 755-759. https://doi.org/10.1093/biomet/asr026

    Guo, X., Pan, W., Connett, J. E., Hannan, P. J., & French, S. A. (2005). Small-sample performance of
    the robust score test and its modifications in generalized estimating equations. *Statistics in
    Medicine*, 24(22), 3479-3495. https://doi.org/10.1002/sim.2161

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.rademu(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/rademu.html
    """


@native
def simper(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    norm: str = "none",
    p_adjust: Literal["holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"] = "BH",
    permutations: Union[int, Matrix] = 999,
    strata: Union[Samples, None] = None,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Similarity Percentages (SIMPER).

    Breaks down the mean Bray-Curtis dissimilarity between each pair of groups into the contribution of
    each taxon, to rank the taxa that differ most between the groups (Clarke 1993). Permutation tests
    give each taxon's contribution a p-value. Gives the same results as `vegan::simper()` and
    `summary()` of it, but runs in parallel C on sparse tables. Its p-values count ties with the
    observed contribution, as Clarke (1993) does, so they are never smaller than vegan's, which are too
    small for small groups (see **Permutations**).

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A feature table, such as taxa abundances.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `strata`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    norm : {"none", "percent", "chord", "hellinger", "binary", "chisq", "css", "tmm", "rle", "rle_poscounts", "gmpr"}, default "none"
        Normalize `counts` first: `"none"` (as `vegan::simper()`, which uses the values as given),
        `"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"chisq"`, or a library-size normalization
        (`"css"`, `"tmm"`, `"rle"`, `"rle_poscounts"` or `"gmpr"`; see `size_factors()`), as in
        `beta_div()`.
    p_adjust : {"holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"}, default "BH"
        How to adjust each pair's p-values for testing many taxa: one of `stats::p.adjust.methods`
        (`"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"`, `"fdr"`, or `"none"`),
        matched as `stats::p.adjust()` matches them.
    permutations : int or Result or array, default 999
        The number of permutations. At least 0 and at most 1e+08.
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
        Of kind `simper`, `features`.

        A data frame with one row per pair of groups and taxon, the pairs in the order of the groups'
        factor levels (sorted values, for other vectors), and the taxa of each pair in decreasing order
        of `average`. Its columns are:

        - `pair`: The pair of groups, as `"a-b"`.
        - `feature`: The taxon's name (its column number, as text, when `counts` has no taxa names).
        - `average`: The taxon's mean contribution to the Bray-Curtis dissimilarity between the two
          groups' samples. A pair's `average`s sum to its mean between-group Bray-Curtis dissimilarity.
        - `sd`: The standard deviation of the taxon's contribution over the pairs of samples (`NA` when
          the groups have one sample each).
        - `ratio`: `average / sd`. Taxa with a high ratio contribute consistently, not just a lot in a
          few pairs of samples.
        - `mean_a`, `mean_b`: The taxon's mean abundance (after `norm`) in the first and second group of
          the pair.
        - `cumsum`: The cumulative proportion of the pair's mean dissimilarity that this taxon and those
          above it account for.
        - `p_value`: The permutation p-value: the proportion of permutations giving the taxon a larger
          `average` (see **Permutations**). `NA` with `permutations=0`, and for taxa whose `average` is
          0 (those absent from both groups, or with the same abundance in every sample).
        - `p_adjusted`: `p_value` adjusted for multiple testing with `p_adjust`, over the taxa of the
          pair.

        It is a mieco result of kind `["simper", "features"]` (see mieco_kinds), which `plot_dotchart()`
        draws (see simper_plots). Attributes: `overall`, each pair's mean between-group Bray-Curtis
        dissimilarity (named by pair); `n_perm`, the number of permutations; `p_adjust`, the adjustment
        method; and `permutation`, `"free"`, `"within strata"` or `"supplied matrix"`.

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
    >>> r = mieco.simper(study, groups="diet", permutations=99)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/simper.html
    """


@native
def structural_zeros(
    counts: Counts,
    groups: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    neg_lb: bool = False,
) -> Result:
    """Structural zeros.

    Finds the features that are absent, or nearly absent, from a group of samples (Kaul et al. 2017), as
    scikit-bio's `struc_zero()` and ANCOMBC's `struc_zero` option. A feature that is a structural zero
    in a group is differentially (less) abundant there, whatever a test of its abundance says, and
    should be left out of analyses of that group; one that is a structural zero in every group should be
    removed.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A numeric matrix of abundances (samples × features): the table before any pseudocount or zero
        replacement.
    groups : name of a column of the metadata, or one value per sample
        Each sample's group: a vector or factor with one value per sample, matched to the samples in
        `counts` by name when both are named, else in the same order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the columns named in `groups` or
        `strata`. `None`: No metadata: variables are given as values, one per sample, not as column
        names.
    margin : {1, 2}, default 1
        The margin containing samples.
    neg_lb : bool, default False
        `False` (the default): a feature is a structural zero in a group when it is zero in every sample
        of that group.

    Returns
    -------
    Result
        What the function gives, as R has it.

        A logical matrix, features × groups, `True` where the feature is a structural zero in the group.
        Groups are in sorted order (`sort(method = "radix")`, as scikit-bio's), or in a factor's level
        order.

    References
    ----------
    Kaul, A., Mandal, S., Davidov, O., & Peddada, S. D. (2017). Analysis of microbiome data in the
    presence of excess zeros. *Frontiers in Microbiology*, 8, 2114.
    https://doi.org/10.3389/fmicb.2017.02114

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.structural_zeros(study, groups="diet")
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/structural_zeros.html
    """


@native
def titan(
    counts: Counts,
    gradient: Samples,
    data: Union[Metadata, None] = None,
    margin: Literal[1, 2] = 1,
    min_split: int = 5,
    permutations: Union[int, Matrix] = 250,
    permute: Literal["split", "gradient"] = "split",
    n_bootstraps: int = 500,
    change_point: Literal["z", "indval"] = "z",
    index: Literal["indval_g", "indval"] = "indval_g",
    alpha: float = 0.05,
    min_purity: float = 0.95,
    min_reliability: float = 0.95,
    seed: int = 0,
    cpus: int = DEFAULT,
) -> Result:
    """Threshold Indicator Taxa Analysis (TITAN).

    Finds where along an environmental gradient each feature (taxon) changes, and where many change
    together: Baker & King's (2010) Threshold Indicator Taxa ANalysis. Every split of the samples,
    sorted along the gradient, into a left and a right group is a candidate change point; each feature's
    indicator value (IndVal) for the two groups is standardized by permutation into a z score; a
    feature's change point is the split of its largest z, and sums of z over the features that decrease
    (z-) and increase (z+) along the gradient locate community change points. Bootstrap resamples, each
    analysed in full, give each feature's purity, reliability and change-point quantiles. Gives the
    results of `TITAN2::titan()`, in parallel C on sparse tables.

    Parameters
    ----------
    counts : table (array, DataFrame or sparse matrix) or Dataset
        A feature table, such as taxa abundances: a numeric matrix (samples in rows, or in columns with
        `margin=2`), a sparse matrix from Matrix or slam, or a `phyloseq`, `rbiom`,
        `SummarizedExperiment` or `moxi` object.
    gradient : name of a column of the metadata, or one value per sample
        Each sample's value of the environmental gradient (a number): a numeric vector with one value
        per sample, matched to the samples in `counts` by name when both are named, else in the same
        order.
    data : DataFrame, dict of columns or Dataset, default None
        Sample metadata: a data frame with one row per sample, holding the column named in `gradient`.
        `None`: No metadata: variables are given as values, one per sample, not as column names.
    margin : {1, 2}, default 1
        The margin containing samples.
    min_split : int, default 5
        The fewest samples on either side of a split. At least 1.
    permutations : int or Result or array, default 250
        The number of permutations for each feature's z scores and p-values, at least 2. At least 2 and
        at most 1e+08.
    permute : {"split", "gradient"}, default "split"
        How the samples are permuted: `"split"` (the default, as TITAN2): for each split apart, the
        samples are put at random into two groups of the split's sizes; `"gradient"`: the samples are
        permuted along the gradient, and every split is read off the same permutation, which is much
        faster (by about the number of splits, for features present in most samples).
    n_bootstraps : int, default 500
        The number of bootstrap resamples: `0` for none (TITAN2's `boot=False`), which leaves the
        bootstrap columns `NA`. At least 0 and at most 1e+07.
    change_point : {"z", "indval"}, default "z"
        How a feature's change point is chosen: `"z"`, the split of its largest z score (the default,
        TITAN2's `imax=False`), or `"indval"`, the split of its largest IndVal (`imax=True`).
    index : {"indval_g", "indval"}, default "indval_g"
        The indicator value: `"indval_g"` (the default), with each group's mean abundance, as Dufrêne &
        Legendre (1997) and TITAN2's default; or `"indval"`, with each group's total abundance (TITAN2's
        `ivTot = True`).
    alpha : float, default 0.05
        The p-value a bootstrap resample's change point must reach to count towards `reliability`. Above
        0 and below 1.
    min_purity : float, default 0.95
        The smallest purity and reliability of an indicator feature (inclusive), between 0 and 1. At
        least 0 and at most 1.
    min_reliability : float, default 0.95
        The smallest purity and reliability of an indicator feature (inclusive), between 0 and 1. At
        least 0 and at most 1.
    seed : int, default 0
        An integer seed for the random permutations, bootstrap resamples and the order of tied gradient
        values.
    cpus : int, optional
        How many threads to use, by default all the cores that the process may use. The results are the
        same for any number.

    Returns
    -------
    Result
        Of kind `titan`, `features`.

        A data frame with one row per feature, in the order of `counts`, a mieco result of kind
        `["titan", "features"]` (see mieco_kinds; its plots are described in titan_plots), with columns:

        - `feature`: The feature's name (its column number, as text, when `counts` has no feature
          names).
        - `n_present`: The number of samples with the feature (TITAN2's `freq`). Features in fewer than
          3 samples are left out of the analysis, and their other columns are `NA`.
        - `group`: `"z-"` for a feature more abundant on the low side of its change point (a decreaser),
          `"z+"` for one more abundant on the high side (an increaser); `NA` when its two IndVals are
          equal (TITAN2's `maxgrp` 0).
        - `change_point`: The gradient value of its change point: the midpoint between the last sample
          below the split and the first above it.
        - `indval`: Its IndVal there, from 0 to 100.
        - `p_value`: The permutation p-value of that IndVal (see **p-values**).
        - `z`: Its z score there.
        - `q05`, `q10`, `q50`, `q90`, `q95`: Quantiles of its change point over the bootstrap resamples.
        - `purity`: The share of resamples whose `group` agrees with `group`.
        - `reliability`: The share of resamples whose `p_value` is at most `alpha`.
        - `z_median`: The median of the resamples' `z`.
        - `indicator`: Whether the feature is a pure and reliable indicator: `purity >= min_purity` and
          `reliability >= min_reliability`, with a `group` (TITAN2's `filter`).

        The bootstrap columns are `NA` with `n_bootstraps=0`, and for the features left out.

        Attributes: `method` (`"titan"`), `change_point`, `index`, `min_split`, `n_perm`,
        `n_bootstraps`, `alpha`, `min_purity`, `min_reliability`; `community`, the community change
        points (TITAN2's `sumz.cp`): a data frame with rows `sumz-`, `sumz+` (the largest sum(z-) and
        sum(z+)), `fsumz-`, `fsumz+` (the same, filtered to the indicator features), and columns
        `change_point` and the bootstrap quantiles `q05` to `q95`; `sumz`, the sums along the gradient:
        a data frame with a row per split and columns `split` (its gradient value), `sumz_minus`,
        `sumz_plus`, `fsumz_minus`, `fsumz_plus`; the profiles behind them, features × splits matrices
        `indval`, `z`, `p_values` and `groups` (0, 1 for z-, 2 for z+), with `splits` (each split's
        gradient value); `boot_change_points` (features × resamples) and `boot_sumz` (resamples × 4: the
        change points of sum(z-), sum(z+), and the filtered ones), for the plots; and `gradient`, the
        gradient's values in increasing order.

    References
    ----------
    Baker, M. E., & King, R. S. (2010). A new method for detecting and interpreting biodiversity and
    ecological community thresholds. *Methods in Ecology and Evolution*, 1, 25-37.
    https://doi.org/10.1111/j.2041-210X.2009.00007.x

    Baker, M. E., & King, R. S. (2013). Of TITAN and straw men: an appeal for greater understanding of
    community data. *Freshwater Science*, 32, 489-506. https://doi.org/10.1899/12-142.1

    Dufrêne, M., & Legendre, P. (1997). Species assemblages and indicator species: the need for a
    flexible asymmetrical approach. *Ecological Monographs*, 67, 345-366.
    https://doi.org/10.1890/0012-9615(1997)067[0345:SAAIST]2.0.CO;2

    King, R. S., & Baker, M. E. (2010). Considerations for analyzing ecological community thresholds in
    response to anthropogenic environmental gradients. *Journal of the North American Benthological
    Society*, 29, 998-1008. https://doi.org/10.1899/09-144.1

    Examples
    --------
    >>> import mieco
    >>> study = mieco.example()
    >>> r = mieco.titan(study, gradient="ph", permutations=99, n_bootstraps=5)
    >>> table = r.to_frame()

    Notes
    -----
    R's help has more, and speaks of R: https://cmmr.github.io/mieco/reference/titan.html
    """
