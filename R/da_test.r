# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit



# The settings of each DA method that da_sensitivity() can vary: arguments
# with no right value, which a sensitivity analysis reruns the method over.
#
#   setting   An argument of the method (`zeros`, for every method that
#             takes a table without zeros: see da_zeros()).
#   default   Whether da_sensitivity() varies it when the call varies none.
#   values    What it tries then, and for `setting = TRUE`: numbers, or
#             names (the setting's `type`, 'number' or 'name').
#
# The pseudocounts are ANCOMBC's (its sensitivity analysis), the scale
# uncertainties span ALDEx2's gamma, and the norms are each method's size
# factors (the norms a method refuses for most tables, such as 'rle' when
# every feature has a zero, are left out).
DA_SETTINGS <- local({

  pc  <- '0.1 0.5 1'
  zs  <- 'mult czm gbm sq bl'
  sd  <- '0 0.25 0.5 1'
  sf  <- 'tmm rle_poscounts css gmpr none'

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = paste0("
      id,            setting,       default, values
      ancom,         pseudocount,   TRUE,    ", pc, "
      ancom,         zeros,         TRUE,    ", zs, "
      ancombc,       pseudocount,   TRUE,    ", pc, "
      ancombc,       zeros,         FALSE,   ", zs, "
      ancombc2,      pseudocount,   TRUE,    ", pc, "
      ancombc2,      zeros,         FALSE,   ", zs, "
      dirmult_ttest, scale_sd,      TRUE,    ", sd, "
      dirmult_ttest, pseudocount,   FALSE,   ", pc, "
      dirmult_lm,    scale_sd,      TRUE,    ", sd, "
      dirmult_lm,    pseudocount,   FALSE,   ", pc, "
      dirmult_lm,    scale_model,   FALSE,   clr tss
      da_wilcoxon,   pseudocount,   TRUE,    ", pc, "
      da_wilcoxon,   zeros,         TRUE,    ", zs, "
      da_wilcoxon,   norm,          FALSE,   clr rclr log
      da_ttest,      pseudocount,   TRUE,    ", pc, "
      da_ttest,      zeros,         TRUE,    ", zs, "
      da_ttest,      norm,          FALSE,   clr rclr log
      da_lm,         pseudocount,   TRUE,    ", pc, "
      da_lm,         zeros,         TRUE,    ", zs, "
      da_lm,         norm,          FALSE,   clr rclr log
      fastancom,     pseudocount,   TRUE,    ", pc, "
      fastancom,     zeros,         TRUE,    ", zs, "
      linda,         zero_handling, TRUE,    pseudocount imputation
      linda,         zeros,         TRUE,    ", zs, "
      linda,         pseudocount,   FALSE,   ", pc, "
      maaslin2,      norm,          TRUE,    percent css tmm
      maaslin2,      zeros,         TRUE,    ", zs, "
      maaslin2,      transform,     FALSE,   log logit ast
      maaslin3,      norm,          TRUE,    percent none
      deseq2,        norm,          TRUE,    rle_poscounts tmm css gmpr
      deseq2,        fit_type,      FALSE,   parametric local mean
      deseq2_lrt,    norm,          TRUE,    rle_poscounts tmm css gmpr
      deseq2_lrt,    fit_type,      FALSE,   parametric local mean
      limma_voom,    norm,          TRUE,    ", sf, "
      limma,         pseudocount,   TRUE,    ", pc, "
      limma,         zeros,         TRUE,    ", zs, "
      limma,         norm,          FALSE,   log clr rclr
      edger,         norm,          TRUE,    ", sf, "
      edger_lrt,     norm,          TRUE,    ", sf, "
      edger_exact,   norm,          TRUE,    ", sf, "
      lefse,         zeros,         TRUE,    ", zs, "
      metagenomeseq, norm,          TRUE,    css tmm rle_poscounts gmpr percent
      corncob,       phi_formula,   TRUE,    ~1
      rademu,        constraint_param, TRUE, 0.01 0.1 1
  " ))

  df$default <- as.logical(df$default)
  df$values  <- lapply(strsplit(df$values, ' ', fixed = TRUE), function (v) {
    num <- suppressWarnings(as.numeric(v))
    if (anyNA(num)) v else num
  })
  df$type <- vapply(df$values, function (v) if (is.numeric(v)) 'number' else 'name', '')
  return (df)
})


# Differential-abundance methods. Each is a function of a count table that
# returns a per-feature data frame whose `method` attribute is its id.
#
#   design        'groups': f(counts, groups, data = NULL, ...), one
#                 categorical variable; 'formula': f(counts, formula = NULL,
#                 data = NULL, groups = NULL, term = NULL, ...), a model,
#                 with `term` its term of interest (see da_test()).
#   effect        The result's column of effect sizes (NA: none).
#   base          The base of its logs: 'e', '2', or 'norm' (natural logs
#                 for a log-ratio `norm`, none otherwise); 'logit' for log
#                 odds ratios (corncob), no log fold change; NA: no effect.
#   zero_free_ok  Whether the input may be a zero-free table, such as
#                 replace_zeros()'s (FALSE: the method models counts,
#                 or presence).
#   signed        Whether the effect has a direction, so that it ranks the
#                 features into a reference frame (rank plots and
#                 log_ratio_features()); FALSE for LEfSe's LDA score, a
#                 magnitude with the class in `enriched`, and without one.
#   settings, default_settings
#                 The settings da_sensitivity() can vary, and those it
#                 varies when the call varies none, from DA_SETTINGS:
#                 "pseudocount, zeros", or NA for none.
#   setting_values
#                 The values each of them is varied over (when the call
#                 varies none, or gives it TRUE): "pseudocount: 0.1, 0.5,
#                 1; zeros: mult, czm, gbm, sq, bl", or NA.
#
# `effect`, `base`, `zero_free_ok` and the settings are for
# da_sensitivity(); `effect` and `signed` for log_ratio_features() and the
# rank plots.
#
# Aliases with digits, which the letters-only matching of `alt_ids` can't
# tell from others ('aldex3' would be 'aldex', dirmult_ttest's alias), are
# in DA_DIGIT_ALIASES, matched exactly (letters and digits) by
# match_da_test().
DA_TESTS <- local({

  df <- read.table(
    header           = TRUE,
    sep              = ",",
    quote            = "",
    strip.white      = TRUE,
    stringsAsFactors = FALSE,
    na.strings       = "",
    text             = "
      name,                                    id,            design,  effect,      base, zero_free_ok, signed, alt_ids
      Analysis of Composition of Microbiomes,  ancom,         groups,  ,            ,     TRUE,         FALSE,  analysisofcompositionsofmicrobiomes
      ANCOM-BC,                                ancombc,       model,   log_fc,      e,    TRUE,         TRUE,   ancombiascorrected analysisofcompositionsofmicrobiomeswithbiascorrection
      ANCOM-BC2,                               ancombc2,      model,   log_fc,      e,    TRUE,         TRUE,
      Dirichlet-Multinomial t-test,            dirmult_ttest, groups,  log2_fc,     2,    FALSE,        TRUE,   dirichletmultinomialwelchttest aldex aldex2
      Dirichlet-Multinomial Linear Model,      dirmult_lm,    model,   estimate,    2,    FALSE,        TRUE,
      Wilcoxon Rank-Sum Test,                  da_wilcoxon,   groups,  median_diff, norm, TRUE,         TRUE,   wilcoxon wilcox wilcoxontest mannwhitney mannwhitneyu ranksum
      Welch t-test,                            da_ttest,      groups,  diff,        norm, TRUE,         TRUE,   ttest welch studentttest
      Linear Model,                            da_lm,         model,   estimate,    norm, TRUE,         TRUE,   lm linearregression ols
      fastANCOM,                               fastancom,     model,   log2_fc,     2,    TRUE,         TRUE,
      LinDA,                                   linda,         model,   log2_fc,     2,    TRUE,         TRUE,
      MaAsLin 2,                               maaslin2,      model,   coef,        2,    TRUE,         TRUE,
      MaAsLin 3,                               maaslin3,      model,   coef_abundance, 2, FALSE,        TRUE,
      DESeq2,                                  deseq2,        model,   log2_fc,     2,    FALSE,        TRUE,   deseq pydeseq
      DESeq2 likelihood-ratio test,            deseq2_lrt,    model,   log2_fc,     2,    FALSE,        TRUE,   deseqlrt nbinomlrt deseq2likelihoodratio
      limma-voom,                              limma_voom,    model,   log2_fc,     2,    FALSE,        TRUE,   voom limmavoom
      limma,                                   limma,         model,   estimate,    norm, TRUE,         TRUE,   moderatedttest limmatrend
      edgeR,                                   edger,         model,   log2_fc,     2,    FALSE,        TRUE,   edgerql edgerquasilikelihood
      edgeR likelihood-ratio test,             edger_lrt,     model,   log2_fc,     2,    FALSE,        TRUE,   glmlrt edgerlikelihoodratio
      edgeR exact test,                        edger_exact,   groups,  log2_fc,     2,    FALSE,        TRUE,   exacttest edgerexacttest
      LEfSe,                                   lefse,         groups,  lda_score,   ,     TRUE,         FALSE,  lefser ldaeffectsize
      Indicator Species Analysis,              indicator_species, groups, stat,     ,     FALSE,        FALSE,  indval multipatt indicatorvalue multilevelpatternanalysis
      metagenomeSeq (zero-inflated log-normal), metagenomeseq, groups, log_fc,    e,    FALSE,        TRUE,   fitfeaturemodel zeroinflatedlognormal
      metagenomeSeq (zero-inflated Gaussian),  metagenomeseq_zig, model,   log2_fc, 2,  FALSE,        TRUE,   fitzig zig zeroinflatedgaussian
      corncob,                                 corncob,       model,   estimate,    logit, FALSE,       TRUE,   bbdml betabinomial betabinomialregression
      radEmu,                                  rademu,        model,   estimate,    e,    FALSE,        TRUE,   emu emufit
  " )

  df$zero_free_ok <- as.logical(df$zero_free_ok)
  df$signed       <- as.logical(df$signed)
  df$base         <- as.character(df$base)

  listed <- function (id, dflt) {
    s <- DA_SETTINGS$setting[DA_SETTINGS$id == id & (DA_SETTINGS$default | !dflt)]
    if (length(s)) paste(s, collapse = ', ') else NA_character_
  }
  df$settings         <- vapply(df$id, listed, '', FALSE, USE.NAMES = FALSE)
  df$default_settings <- vapply(df$id, listed, '', TRUE,  USE.NAMES = FALSE)
  df$setting_values   <- vapply(df$id, function (id) {
    i <- which(DA_SETTINGS$id == id)
    if (!length(i)) return (NA_character_)
    v <- vapply(DA_SETTINGS$values[i], function (x)
      paste(if (is.numeric(x)) format(x, trim = TRUE, drop0trailing = TRUE) else x, collapse = ', '), '')
    paste(paste0(DA_SETTINGS$setting[i], ': ', v), collapse = '; ')
  }, '', USE.NAMES = FALSE)
  return (df)
})

DA_DIGIT_ALIASES <- c(aldex3 = 'dirmult_lm')



# A DA method's settings for da_sensitivity(): the rows of DA_SETTINGS, as
# a list by setting of list(type, default, values).
da_settings <- function (id) {
  rows <- DA_SETTINGS[DA_SETTINGS$id == id, , drop = FALSE]
  out  <- lapply(seq_len(nrow(rows)), function (i)
    list(type = rows$type[[i]], default = rows$default[[i]], values = rows$values[[i]]) )
  stats::setNames(out, rows$setting)
}


# A DA method's `zeros`, for the methods that take a table without zeros
# (`zero_free_ok`): the first step of the method, after mieco_begin().
# When given, `counts` becomes replace_zeros(counts, zeros, margin =
# margin), any input type converted first as the method would, and the
# result's `norm` (?mieco_norm) records "zeros", as when the method is
# given replace_zeros()'s table. A pseudocount given with it is an error:
# the two are alternative treatments of the zeros.
da_zeros <- function (env) {

  z <- env$zeros
  if (is.null(z)) return (invisible())

  if (!is.character(z) || length(z) != 1L || is.na(z))
    stop_input(
      '`zeros` must be NULL or the name of a zero replacement method: ',
      paste(list_zero_replacements('id'), collapse = ', '), '.', arg = 'zeros' )
  z <- match_zero_replacement(z)$id

  if (exists('pseudocount', envir = env, inherits = FALSE) &&
      !eval(quote(missing(pseudocount)), env) && !is_auto(env$pseudocount))
    stop_input(
      '`zeros` and `pseudocount` are alternative treatments of the zeros: ',
      'give one of them.', arg = 'zeros' )

  validate_counts(env)
  validate_margin(env)
  env$counts <- replace_zeros(env$counts, z, margin = env$margin)
  env$zeros  <- z

  step <- env$.mieco_step
  if (is.list(step)) {
    step$norm <- c(step$norm, 'zeros')
    assign('.mieco_step', step, envir = env)
  }
  invisible()
}



#' Differential Abundance Testing
#'
#' Runs any of mieco's differential-abundance (DA) methods by name, as
#' [count_ord()] does for ordinations, with one convention for the groups
#' or model to compare.
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**.
#'
#' @param test   The name of a DA method: `"ancom"`, `"ancombc"`,
#'        `"ancombc2"`, `"corncob"`, `"da_lm"`, `"da_ttest"`,
#'        `"da_wilcoxon"`, `"deseq2"`, `"deseq2_lrt"`,
#'        `"dirmult_lm"`, `"dirmult_ttest"`, `"edger"`, `"edger_exact"`,
#'        `"edger_lrt"`, `"fastancom"`, `"indicator_species"`, `"lefse"`,
#'        `"limma"`, `"limma_voom"`,
#'        `"linda"`, `"maaslin2"`, `"maaslin3"`, `"metagenomeseq"`,
#'        `"metagenomeseq_zig"`, or `"rademu"`. Flexible matching is supported
#'        (see below). Programmatic access via `list_da_tests()`.
#'
#' @param groups  The grouping to compare: the name of a column of `data`,
#'        or a vector with one value per sample. For a model method, alone
#'        it is the whole model (`~ groups`); with `given`, the model is
#'        `groups` and `given` together, and `groups` may name several
#'        columns, the first of them the term of interest; with `formula`,
#'        it names the term of interest (the method's `term`; see below).
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        matched to the samples of `counts` by name when both have names,
#'        else by position.
#'        Samples with a missing value (`NA`) in a variable the call uses are
#'        left out, with a warning: see [mieco_missing].
#'
#' @param given  For a model method (`design = "model"` in
#'        `list_da_tests()`), the covariates to adjust for: column names of
#'        `data`. `da_test(counts, 'linda', 'status', meta, given = c('age',
#'        'sex'))` is the model `~ status + age + sex`, with `status` the
#'        term of interest. Default: `NULL`.
#'
#' @param formula  Instead of `given`, for a model with interactions, transformed
#'        variables or random effects: a one-sided formula over the columns of
#'        `data`, such as `~ status * age`. See [mieco_formula] for what a
#'        formula may hold. Give it by name. A group method takes a formula of
#'        one variable, `~ status`, as `groups = "status"`. Default: `NULL`.
#'
#' @param ...   Further arguments for the method's function, such as
#'        `margin`, `alpha`, `p_adjust`, `cpus`, `contrast` ([da_ttest()],
#'        [da_wilcoxon()], [dirmult_ttest()]), `subjects` ([da_ttest()],
#'        [da_wilcoxon()], [rademu()]), `strata` ([da_wilcoxon()]), `norm`, `pseudocount`
#'        and `zeros` (the methods that take a table without zeros). Each
#'        method keeps its own defaults; see [ancom()], [ancombc()],
#'        [ancombc2()], [corncob()], [da_lm()], [da_ttest()], [da_wilcoxon()], [deseq2()],
#'        [dirmult_lm()], [dirmult_ttest()], [edger()], [edger_exact()],
#'        [edger_lrt()], [fastancom()],
#'        [indicator_species()], [lefse()], [limma()], [limma_voom()],
#'        [linda()], [maaslin2()], [maaslin3()], [metagenomeseq()],
#'        [metagenomeseq_zig()], and [rademu()]. `seed` is ignored by the methods that
#'        have no random parts (all but [corncob()], [dirmult_lm()],
#'        [dirmult_ttest()], [indicator_species()], [lefse()] and
#'        [maaslin3()]; [corncob()]'s only with `n_draws`).
#'
#' @param split  To run the method separately within each level of a column of
#'        `data` (each body site, say): its name, or one value per sample, as
#'        `groups`; `split_adjust`, in `...`, says how the p-values are
#'        adjusted. See [mieco_split]. Give it by name. `NULL` (the default)
#'        for one analysis of all the samples.
#'
#' @return The method's result, unchanged: `da_test(counts, 'ancombc2',
#'   ...)` is identical to `ancombc2(counts, ...)`, attributes included.
#'   Every result is a mieco result (see [mieco]): a data frame with a row
#'   per feature (and covariate, for the model methods), of kind `da` after
#'   its own kind (such as `c("ancombc", "da", "features")`; see
#'   [mieco_kinds]), with a `method` attribute, the method's id. Its
#'   history (`attr(x, ".mieco")$history`) records the method's call, not
#'   `da_test()`'s. The plots of each method's results are described on its
#'   page, such as [da_ttest_plots]. The columns `feature` and
#'   `reject` are always there, and `p_value` and `p_adjusted` for every
#'   method but [ancom()]; [da_table()] gives the same columns for all.
#'
#' @details
#'
#' **List of DA Methods**
#'
#' | Option / Function Name | Method Name                            | Design  |
#' | :--------------------- | :------------------------------------- | :------ |
#' | `ancom`                | Analysis of Composition of Microbiomes (ANCOM) | groups |
#' | `ancombc`              | ANCOM with bias correction (ANCOM-BC)  | model   |
#' | `ancombc2`             | ANCOM-BC2                              | model   |
#' | `corncob`              | Beta-binomial regression of abundance and variability (corncob) | model   |
#' | `da_lm`                | Linear model per feature               | model   |
#' | `da_ttest`             | Welch t-test per feature               | groups  |
#' | `da_wilcoxon`          | Wilcoxon rank-sum test per feature     | groups  |
#' | `deseq2`               | Negative binomial GLMs with shrunk dispersions (DESeq2) | model   |
#' | `deseq2_lrt`           | The same, with a likelihood ratio test against a reduced model | model   |
#' | `dirmult_lm`           | Dirichlet-multinomial linear model with a scale model (ALDEx3) | model   |
#' | `dirmult_ttest`        | Dirichlet-multinomial t-test (ALDEx2-style) | groups |
#' | `edger`                | Negative binomial GLMs with quasi-likelihood F-tests (edgeR) | model   |
#' | `edger_exact`          | Exact test of two groups with per-feature dispersions (edgeR's `exactTest()`) | groups |
#' | `edger_lrt`            | Negative binomial GLMs with likelihood-ratio tests (edgeR's `glmLRT()`) | model   |
#' | `fastancom`            | ANCOM from marginal models, with log fold changes (fastANCOM) | model   |
#' | `indicator_species`    | Indicator species analysis (IndVal, multilevel pattern analysis) | groups |
#' | `lefse`                | LDA effect size (LEfSe)                | groups  |
#' | `limma`                | Linear models with moderated t-tests (limma) | model   |
#' | `limma_voom`           | limma with voom's precision weights (limma-voom) | model   |
#' | `linda`                | Linear models for differential abundance (LinDA) | model   |
#' | `maaslin2`             | Linear models of log relative abundance (MaAsLin 2) | model   |
#' | `maaslin3`             | Abundance and prevalence models with a median comparison (MaAsLin 3) | model   |
#' | `metagenomeseq`        | Zero-inflated log-normal model (metagenomeSeq's `fitFeatureModel()`) | groups |
#' | `metagenomeseq_zig`    | Zero-inflated Gaussian mixture model (metagenomeSeq's `fitZig()`) | model   |
#' | `rademu`               | Fold differences relative to the typical feature, with robust score tests (radEmu) | model   |
#'
#' **Groups and models.** *Group methods* (`design = "groups"` in
#' `list_da_tests()`) compare the samples of one categorical variable:
#' `groups`, a column name of `data` or one value per sample. *Model
#' methods* (`"model"`) fit a linear model of any number of variables.
#' Here `groups` is always the variable to compare: alone it is the model
#' `~ groups`, and the covariates to adjust for are named in `given`. So
#' `da_test(counts, m, 'status', meta)` compares the samples by `status`
#' for every method `m`, and `da_test(counts, m, 'status', meta, given =
#' 'age')` does so adjusted for age for every model method, with no
#' formula to build. For interactions and random effects, give the model
#' as `formula`; `groups` is then passed on as the method's `term`, its
#' term of interest (the one plots and post-hoc tests use by default):
#' `da_test(counts, 'da_lm', 'status', meta, formula = ~ status * age)`.
#' A one-variable `formula` works for the group methods too; more than one
#' variable, or `given`, is an error for them.
#'
#' The methods' assumptions differ, and so do their results: see each
#' method's page. In benchmarks on real data (Nearing et al. 2022; Wirbel
#' et al. 2024; Pelto et al. 2025), the plain per-feature tests
#' ([da_wilcoxon()], [da_ttest()], [da_lm()]) controlled false discoveries
#' well, and the methods often disagree: a feature found by several methods
#' is a firmer finding than one found by one.
#'
#'
#' **Flexible name matching**
#'
#' Case insensitive and partial matching, ignoring anything but letters
#' (digits count only to tell `'ANCOM-BC2'` from `'ANCOM-BC'`). E.g.
#' `method = 'Wilcoxon'`, `'Mann-Whitney'` or `'rank sum'` selects
#' `da_wilcoxon`; `'t-test'` or `'Welch'` selects `da_ttest`; `'lm'` or
#' `'linear model'` selects `da_lm`; and `'ALDEx2'` selects
#' `dirmult_ttest`, an ALDEx2-style method (not ALDEx2 itself, whose
#' results agree with it in direction and rough size only); `'ALDEx3'`
#' selects `dirmult_lm`, a port of ALDEx3's linear models; `'IndVal'` or
#' `'multipatt'` selects `indicator_species`; `'MaAsLin 2'` selects
#' `maaslin2` and `'MaAsLin 3'` selects `maaslin3` (`'MaAsLin'` alone is
#' ambiguous, an error); `'voom'` or `'limma-voom'` selects `limma_voom`,
#' `'limma-trend'` or `'moderated t-test'` selects `limma`, and `'edgeR'` or
#' `'edgeR-QL'` selects `edger` (`'glmLRT'` selects `edger_lrt` and
#' `'exactTest'` `edger_exact`); `'metagenomeSeq'` or `'fitFeatureModel'`
#' selects `metagenomeseq`, and `'fitZIG'` or `'ZIG'` selects
#' `metagenomeseq_zig`; `'bbdml'` or `'beta-binomial'` selects `corncob`;
#' `'emuFit'` selects `rademu`.
#'
#' Finished code should always use the full primary option name to avoid
#' ambiguity with future additions to the list of methods.
#'
#'
#' **Same names in other packages**
#'
#' None known.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' `r mieco_refs('nearing2022', 'wirbel2024', 'pelto2025')`
#'
#' @seealso [ancom()], [ancombc()], [corncob()], [da_lm()], [da_ttest()],
#'   [da_wilcoxon()], [deseq2()], [deseq2_lrt()], [dirmult_lm()], [dirmult_ttest()], [edger()], [edger_exact()], [edger_lrt()], [fastancom()], [indicator_species()], [lefse()], [limma()], [limma_voom()], [linda()], [maaslin2()], [maaslin3()], [metagenomeseq()], [metagenomeseq_zig()], [rademu()], [list_da_tests()];
#'   [replace_zeros()] for the zeros; [da_sensitivity()] to rerun a method
#'   over pseudocounts, zero replacements, normalizations and scale
#'   uncertainties.
#'
#' @export
#' @examples
#'     grp <- c('oral', 'oral', 'other', 'other')
#'     da_test(ex_counts, 'da_wilcoxon', grp, pseudocount = 1)
#'
#'     # The same comparison by every method, with a model method's covariate.
#'     meta <- data.frame(site = grp, depth = rowSums(ex_counts))
#'     da_test(ex_counts + 1, 'da_lm', 'site', meta, given = 'depth')
#'
#'     # Which features each method finds.
#'     x <- rbind(
#'       c(12, 11, 10, 10, 10, 10, 10), c( 9, 11, 12, 10, 10, 10, 10),
#'       c( 1, 11, 10, 11, 10,  5,  9), c(22, 21,  9, 10, 10, 10, 10),
#'       c(20, 22, 10, 10, 13, 10, 10), c(23, 21, 14, 10, 10, 10, 10) )
#'     colnames(x) <- paste0('b', 1:7)
#'     meta <- data.frame(trt = rep(c('treatment', 'placebo'), each = 3))
#'     ids  <- c('ancom', 'da_ttest', 'da_wilcoxon', 'da_lm')
#'     sapply(ids, function (m) {
#'       res <- da_test(x, m, 'trt', meta)
#'       if ('covariate' %in% names(res)) res <- res[res$covariate != '(Intercept)', ]
#'       res$reject })
#'
da_test <- function (counts, test, groups = NULL, data = NULL, given = NULL, ..., formula = NULL, split = NULL) {
  mieco_begin('da_test')

  method <- match_da_test(test)

  args <- list(...)
  if (!'seed' %in% method$params) args$seed <- NULL

  if (method$design == 'groups') {
    if (!is.null(formula)) {
      if (!is.null(groups))
        stop_input(
          '`', method$id, '` compares one grouping: give `groups` or a ',
          'formula of one variable, not both.' )
      groups <- da_formula_groups(formula, method$id, cols = data_cols(data))
    }
    wrapper_design(method$id, 'groups', groups, given, data)
    args <- c(list(quote(counts), groups = groups, data = data), args)
  }
  else {
    model <- wrapper_design(method$id, 'model', groups, given, data, formula, style = 'additive')

    # Column names became a formula and its term of interest. Otherwise,
    # with a formula, the wrapper's `groups` is that term.
    if (is.null(model$term)) {
      model <- if (is.null(formula) || is.null(groups)) list(groups = groups) else list(term = groups)
      model <- c(list(formula = formula, data = data), model)
    }
    args <- c(list(quote(counts)), model, args)
  }
  if (!is.null(split)) args <- c(args, list(split = split))

  # quote(counts), so that a large table isn't copied into the call.
  do.call(method$func, args)
}



# The variable of a one-variable formula, such as ~ status, for a group
# method (of da_test(), or of alpha_test() with its `models`); `cols`, the
# columns of `data`.
da_formula_groups <- function (formula, id, models = '`da_lm` or `ancombc2`', cols = NULL) {

  if (is.character(formula) && length(formula) == 1L && !is.na(formula)) {
    txt <- formula
    f   <- formula_lang(formula, cols)
    formula <- if (!is.null(f)) tryCatch(stats::as.formula(f), error = function (e) NULL)
    if (!inherits(formula, 'formula'))
      stop_input('`formula` must be a formula, such as `~ status`.', backtick_hint(txt, cols), arg = 'formula')
  }
  if (!inherits(formula, 'formula'))
    stop_input('`formula` must be a formula, such as `~ status`.', arg = 'formula')

  tt  <- formula_model_or_null(formula)
  lab <- tt$labels
  if (length(formula) == 3L) lab <- c(all.vars(formula[[2L]]), lab)

  if (!is.null(tt) && length(lab) != 1L)
    stop_input(
      '`', id, '` compares one grouping; use a model method such as ',
      models, ' for `formula` (', length(lab), ' terms).', arg = id )
  # The term as a name: a column whose name needs backticks, such as
  # ~ `Body Site`, is one variable too.
  if (is.null(tt) || !identical(tt$variables, label_name(tt$labels)) || !identical(tt$columns, tt$variables))
    stop_input(
      '`formula` for `', id, '` must be a single variable of `data`, such ',
      'as `~ status`.', arg = 'formula' )

  tt$columns
}



#' Find and Browse Differential Abundance Methods
#'
#' Programmatic access to the list of differential-abundance methods that
#' [da_test()] runs, and their associated functions.
#'
#' @param test   The name of a DA method to search for. Supports partial
#'        matching. All non-alpha characters are ignored.
#'
#' @param val   Sets the return value for this function call. See "Value"
#'        section below. Default: `"data.frame"`
#'
#' @param nm   What value to use for the names of the returned object.
#'        Default is `"id"` when `val` is `"list"` or `"func"`, otherwise the
#'        default is `NA` (no name).
#'
#' @return
#'
#' **`match_da_test()`**
#'
#' A `list` with the following elements.
#'
#' * `name` : Method name, e.g. `"Welch t-test"`
#' * `id` : Method ID - also the name of the function, e.g. `"da_ttest"`
#' * `design` : `"groups"` (one grouping, given as `groups`) or `"model"`
#'   (a model: `groups` and `given`, or `formula`)
#' * `effect` : The result's column of effect sizes, e.g. `"log2_fc"`, or
#'   `NA` (ANCOM gives none)
#' * `base` : The base of the effect sizes' logs: `"e"`, `"2"`, or `"norm"`
#'   (natural logs for a log-ratio `norm`, no logs otherwise); `"logit"`
#'   for log odds ratios ([corncob()]); `NA` without effect sizes
#' * `zero_free_ok` : Whether the method may be given a table with its zeros
#'   replaced ([replace_zeros()]): `FALSE` for the methods that model counts
#' * `signed` : Whether the effect sizes have a direction, so that they rank
#'   the features for [log_ratio_features()] and rank plots: `FALSE` for
#'   LEfSe's LDA scores (a magnitude, with the class in `enriched`) and for
#'   ANCOM
#' * `settings` : The method's settings that [da_sensitivity()] can vary,
#'   e.g. `"pseudocount, zeros, norm"`, or `NA` for none
#' * `default_settings` : Those it varies when the call varies none, e.g.
#'   `"pseudocount, zeros"`
#' * `setting_values` : The values each setting is varied over, when the
#'   call varies none or gives the setting `TRUE`, e.g. `"pseudocount: 0.1,
#'   0.5, 1; zeros: mult, czm, gbm, sq, bl"`, or `NA`
#' * `func` : The function for this method, e.g. `mieco::da_ttest`
#' * `params` : Formal args for `func`, e.g. `c("counts", "groups", ...)`
#' * `seed`, `tree` : Whether it takes `seed`, and a phylogenetic `tree`
#' * `added` : The version of mieco that added it
#'
#'
#' **`list_da_tests()`**
#'
#' The returned object's type and values are controlled with the `val` and
#' `nm` arguments.
#'
#' * `val = "data.frame"` : The data.frame from which the below options are sourced.
#' * `val = "list"` : A list of objects as returned by `match_da_test()` (above).
#' * `val = "func"` : A list of functions.
#' * `val = "id"` : A character vector of method IDs.
#' * `val = "name"` : A character vector of method names.
#' * `val = "design"` : A character vector of each method's design.
#'
#' If `nm` is set, then the names of the vector or list will be the method ID
#' (`nm="id"`) or name (`nm="name"`). When `val="data.frame"`, the names will
#' be applied to the `rownames()` property of the `data.frame`.
#'
#'
#' @rdname da_tests
#' @export
#'
#' @examples
#'
#'     # A data.frame of all available methods.
#'     list_da_tests()
#'
#'     # Find the method for 'Mann-Whitney'.
#'     m <- match_da_test('Mann-Whitney')
#'     m$id
#'
list_da_tests <- function (
    val = c('data.frame', 'list', 'func', 'id', 'name', 'design'),
    nm  = c(NA, 'id', 'name') ) {

  val <- match.arg(val)

  if (missing(nm)) { nm <- ifelse(val %in% c('list', 'func'), 'id', NA) }
  else             { nm <- match.arg(nm)                                }

  df <- DA_TESTS

  if (val == 'data.frame') {
    df <- registry_table(df, wrapper = 'da_test')
    if (!is.na(nm)) rownames(df) <- df[[nm]]
    return (df)
  }

  if (val == 'list') {
    result <- lapply(df$id, function (id) da_test_info(df[df$id == id,]))
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  if (val == 'func') {
    result <- mget(df$id, ENV)
    if (!is.na(nm)) names(result) <- df[[nm]]
    return (result)
  }

  result <- df[[val]]
  if (!is.na(nm)) names(result) <- df[[nm]]
  return (result)
}


#' @rdname da_tests
#' @export
#'
match_da_test <- function (test) {

  method <- test

  if (!is.character(method)) stop_input('`test` must be a character vector', arg = 'test')
  if (length(method) != 1)   stop_input('`test` must be length 1', arg = 'test')
  if (is.na(method))         stop_input('`test` must not be NA', arg = 'test')

  df <- DA_TESTS

  # Exact match
  if (method %in% df$id)
    return (da_test_info(df[df$id == method,]))

  # An exact name with its digits, which the letters-only matching below
  # drops: 'ANCOM-BC2' is ancombc2, 'ANCOM-BC' is ancombc, 'ALDEx3' is
  # dirmult_lm (and 'ALDEx2' dirmult_ttest, by its letters).
  digits <- gsub('[^a-z0-9]', '', tolower(method))
  if (grepl('^maaslin[014-9]', digits))
    stop_input(
      '`test = "', method, '"`: of the MaAsLin methods, mieco has ',
      'MaAsLin 2 (`maaslin2`) and MaAsLin 3 (`maaslin3`).', arg = 'test' )
  keys   <- gsub('[^a-z0-9]', '', tolower(c(df$id, df$name, names(DA_DIGIT_ALIASES))))
  hit    <- unique(c(df$id, df$id, unname(DA_DIGIT_ALIASES))[keys == digits])
  if (length(hit) == 1L)
    return (da_test_info(df[df$id == hit,]))

  # Use partial matching
  needle <- gsub('[^a-z]', '', tolower(method))
  if (nchar(needle) == 0) stop_input('`test` must contain alphabetic characters', arg = 'test')

  # Methods of the other wrappers.
  if (needle %in% names(exact_names('DIST_TESTS'))) {
    id <- exact_names('DIST_TESTS')[[needle]]
    stop_input(
      '`test = "', method, '"`: ', id, '() is a distance test, not a ',
      'differential abundance test: use dist_test().', arg = 'test' )
  }
  if (needle %in% names(exact_names('ALPHA_TESTS')) &&
      !needle %in% names(exact_names('DA_TESTS')))
    stop_input(
      '`test = "', method, '"` is a test of alpha diversity values, not ',
      'of a count table: use alpha_test().', arg = 'test' )
  for (reg in c('COUNT_ORDS', 'ORDINATIONS'))
    if (needle %in% names(exact_names(reg)))
      stop_input(
        '`test = "', method, '"` is an ordination, not a differential ',
        'abundance test: use ', if (reg == 'COUNT_ORDS') 'count_ord()' else 'dist_ord()',
        '.', arg = 'test' )

  match <- match_name(needle, 'DA_TESTS', df$id)

  # 'MaAsLin' without its digit names both (the haystack keeps the first).
  if (startsWith('maaslin', needle) && any(c('maaslin2', 'maaslin3') %in% match))
    match <- union(match, c('maaslin2', 'maaslin3'))

  if (length(match) > 1) stop_input(
    '`test = "', method, '"` matches multiple options: ',
    paste(collapse = ', ', sort(match)), arg = 'test' )

  if (length(match) == 0) stop_input(
    '`test = "', method, '"` does not match any option: ',
    paste(collapse = ', ', sort(df$id)), arg = 'test' )

  da_test_info(df[df$id == match,])
}


# One row of DA_TESTS as a list, with the method's function and its args.
da_test_info <- function (row) {
  info         <- as.list(row)
  info$alt_ids <- NULL
  info$func    <- get(info$id, ENV)
  info$params  <- names(formals(info$func))
  registry_info(info)
}


# What a DA method's own `norm` did to the counts, for the result's
# `.mieco$norm` (?mieco): its `norm` attribute, or NULL for 'none'.
da_norm_record <- function (out) {
  norm <- attr(out, 'norm', exact = TRUE)
  if (is.character(norm) && length(norm) == 1L && !is.na(norm) && norm != 'none') norm
}


# A DA method's display name, from its id (the result's `method`
# attribute), for plots: "Welch t-test". Unknown ids are returned as given.
da_method_name <- function (id) {
  id <- paste0('', id)
  i  <- match(id, DA_TESTS$id)
  if (is.na(i)) id else DA_TESTS$name[[i]]
}



#' One Table from Any Differential Abundance Result
#'
#' Every differential-abundance method of [da_test()] returns a data frame
#' of kind `da` (see [mieco_kinds]) with its own columns: the effect is `log2_fc` for
#' one method, `median_diff` or `lda_score` for another. `da_table()`
#' returns the same six columns for all of them, so that code written for
#' one method works for every method, including ones added later.
#'
#' @param x  A result of [da_test()] or of any of its methods (of kind
#'        `da`).
#'
#' @return A data frame with a row per feature (and per covariate, for the
#'   model methods, the intercept left out), in the order of `x`:
#'
#'   * `feature`: the feature's name.
#'   * `covariate`: the design column, for the model methods; else `NA`.
#'     For the F-tests of [da_lm()] (`by` other than `"onedf"`), the term
#'     tested (`NA` for `by = "overall"`).
#'   * `effect`: the method's effect size, the column of `x` that
#'     `list_da_tests()` names in `effect` (`NA` for a method with none,
#'     [ancom()]). For the F-tests of [da_lm()], the F statistic (`f`),
#'     which has no direction; for its likelihood-ratio tests (`by =
#'     "random"`, or `statistic = "lrt"`), their statistic (`lrt`); for its
#'     Wald tests of terms (`statistic = "wald"`), the chi-square (`chisq`).
#'   * `p_value`, `p_adjusted`: the p-value and its adjustment (`NA` for
#'     [ancom()], which has neither).
#'   * `reject`: the method's own decision.
#'
#'   Of a result made with `split` ([mieco_split]), the rows of every level,
#'   with the split column first and `reason` last. (Such a table has several
#'   rows per feature: draw the split result itself, not its `da_table()`.)
#'
#'   Attributes: `method` (the method's id), `effect_name` (the name of the
#'   effect's column in `x`, or `NA`), `log_base` (the base of the effect's
#'   logs, or `NA`), `alpha` and `p_adjust`.
#'
#'   It is a plain data frame, and [plot_volcano()] and [plot_rank()] draw
#'   it (see [da_plots]). For [da_lm()], it is the main table's (by `by`);
#'   the model means and pairs (`pairwise = TRUE`) are attributes of the
#'   result, tables of their own, which `da_table()` does not read.
#'
#' @seealso [da_test()], [list_da_tests()]
#'
#' @export
#'
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(12 * 20, 20), 12, 20, dimnames = list(NULL, paste0('f', 1:20)))
#'     g <- rep(c('a', 'b'), each = 6)
#'
#'     # The same columns from two different methods.
#'     da_table(da_test(x, 'linda', g, pseudocount = 0.5, cpus = 1))
#'     da_table(da_test(x, 'wilcoxon', g, pseudocount = 0.5, cpus = 1))
#'
da_table <- function (x) {

  if (!is_mieco(x, 'da')) {
    # da_lm()'s pairs and means: already one table each, with no
    # covariate per row.
    if (is.data.frame(x) && 'feature' %in% names(x) && any(c('group1', 'group', 'estimate') %in% names(x)) &&
        all(c('p_adjusted', 'reject') %in% names(x)))
      stop_input(
        '`x` looks like the `pairwise` or `means` attribute of a da_lm() ',
        'result: da_table() reads the main table of a result, and these ',
        'tables are already one table each (`feature`, the pair or mean, ',
        '`estimate`, `p_value`, `p_adjusted`, `reject`).', arg = 'x' )
    stop_input('`x` must be a result of da_test() or of one of its methods.', arg = 'x')
  }

  id     <- attr(x, 'method', exact = TRUE)
  method <- match_da_test(id)
  ftest  <- da_ftests(x)
  eff    <- if (ftest) intersect(c('lrt', 'chisq', 'f'), names(x))[1] else method$effect
  rows   <- if (ftest) 'term' else 'covariate'

  n    <- nrow(x)
  cov  <- if (is.null(x[[rows]])) rep(NA_character_, n) else as.character(x[[rows]])
  keep <- is.na(cov) | cov != '(Intercept)'
  num  <- function (col) {
    if (is.na(col) || is.null(x[[col]])) rep(NA_real_, sum(keep)) else as.double(x[[col]][keep])
  }

  out <- data.frame(
    feature    = as.character(x[['feature']])[keep],
    covariate  = cov[keep],
    effect     = num(eff),
    p_value    = num('p_value'),
    p_adjusted = num('p_adjusted'),
    reject     = as.logical(x[['reject']][keep]),
    stringsAsFactors = FALSE )

  # A split result: which level each row is of, and why it wasn't tested.
  if (is_mieco(x, 'split')) {
    by  <- split_info(x)$column
    out <- cbind(mieco_plain(x)[keep, by, drop = FALSE], out, reason = x[['reason']][keep], stringsAsFactors = FALSE)
    rownames(out) <- NULL
    attr(out, 'split') <- by
  }

  log_base <- if (ftest) NA_real_ else attr(x, 'log_base', exact = TRUE)
  if (is.null(log_base))
    log_base <- switch(paste0('', method$base), e = exp(1), '2' = 2, NA_real_)

  attr(out, 'method')      <- id
  attr(out, 'effect_name') <- eff
  attr(out, 'log_base')    <- log_base
  attr(out, 'alpha')       <- attr(x, 'alpha', exact = TRUE)
  attr(out, 'p_adjust')    <- attr(x, 'p_adjust', exact = TRUE)
  out
}


# TRUE for a result of tests of whole terms (F, likelihood-ratio or Wald
# chi-square), a row per feature and term (da_lm() with `by` other than
# 'onedf'): no coefficient, direction or interval.
da_ftests <- function (x) {
  by <- attr(x, 'by', exact = TRUE)
  identical(attr(x, 'method', exact = TRUE), 'da_lm') && is.character(by) && !identical(by, 'onedf')
}


# Stops for F-test results (da_ftests()) where `what` needs coefficients.
da_need_coef <- function (x, what) {
  if (da_ftests(x))
    stop_input(
      what, ' needs coefficients, with a direction: this da_lm() result has ',
      if ('f' %in% names(x)) 'F-tests' else 'tests of whole terms', " (`by = '",
      attr(x, 'by', exact = TRUE), "'`). Fit it again with `by = 'onedf'`." )
  invisible()
}
