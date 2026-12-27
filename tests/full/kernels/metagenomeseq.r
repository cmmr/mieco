# metagenomeseq() and metagenomeseq_zig(): R side of a port of
# metagenomeSeq's fitFeatureModel() and fitZig() (src/core/metagenomeseq.c).
#
# Port of fitFeatureModel(), fitZeroLogNormal(), fitZig() and MRcoefs()
# from metagenomeSeq 1.56.0; restructured for mieco (the limma, glmnet
# and glm.fit steps they call rewritten from documentation), see
# plans/metagenomeseq.md and "Differences from metagenomeSeq" below.
#
# metagenomeSeq's notice:
#
#   metagenomeSeq: Copyright (c) Joseph Nathaniel Paulson, Nathan D. Olson,
#   Domenick J. Braccia, Justin Wagner, Hisham Talukder, Mihai Pop and
#   Hector Corrada Bravo (the authors named in metagenomeSeq's DESCRIPTION,
#   which has no other copyright line). Licensed under the Artistic License
#   2.0, below.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4), distributed as part of the package mieco, which is not
#   metagenomeSeq and doesn't prevent metagenomeSeq from being installed.
#   How it differs: the user-visible differences are listed in
#   ?metagenomeseq ("Differences from metagenomeSeq"). mieco's own parts
#   are Copyright (c) 2026 mieco authors, under the MIT License
#   (https://opensource.org/license/mit).
#
#   Artistic License 2.0
#
#   Copyright (c) 2000-2006, The Perl Foundation.
#
#   Everyone is permitted to copy and distribute verbatim copies of this
#   license document, but changing it is not allowed.
#
#   Preamble
#   ********
#
#   This license establishes the terms under which a given free software
#   Package may be copied, modified, distributed, and/or redistributed.  The
#   intent is that the Copyright Holder maintains some artistic control over
#   the development of that Package while still keeping the Package
#   available as open source and free software.
#
#   You are always permitted to make arrangements wholly outside of this
#   license directly with the Copyright Holder of a given Package.  If the
#   terms of this license do not permit the full use that you propose to
#   make of the Package, you should contact the Copyright Holder and seek a
#   different licensing arrangement.
#
#   Definitions
#   ***********
#
#   "Copyright Holder" means the individual(s) or organization(s) named in
#   the copyright notice for the entire Package.
#
#   "Contributor" means any party that has contributed code or other
#   material to the Package, in accordance with the Copyright Holder's
#   procedures.
#
#   "You" and "your" means any person who would like to copy, distribute, or
#   modify the Package.
#
#   "Package" means the collection of files distributed by the Copyright
#   Holder, and derivatives of that collection and/or of those files.  A
#   given Package may consist of either the Standard Version, or a Modified
#   Version.
#
#   "Distribute" means providing a copy of the Package or making it
#   accessible to anyone else, or in the case of a company or organization,
#   to others outside of your company or organization.
#
#   "Distributor Fee" means any fee that you charge for Distributing this
#   Package or providing support for this Package to another party.  It does
#   not mean licensing fees.
#
#   "Standard Version" refers to the Package if it has not been modified, or
#   has been modified only in ways explicitly requested by the Copyright
#   Holder.
#
#   "Modified Version" means the Package, if it has been changed, and such
#   changes were not explicitly requested by the Copyright Holder.
#
#   "Original License" means this Artistic License as Distributed with the
#   Standard Version of the Package, in its current version or as it may be
#   modified by The Perl Foundation in the future.
#
#   "Source" form means the source code, documentation source, and
#   configuration files for the Package.
#
#   "Compiled" form means the compiled bytecode, object code, binary, or any
#   other form resulting from mechanical transformation or translation of
#   the Source form.
#
#   Permission for Use and Modification Without Distribution
#   ********************************************************
#
#   (1) You are permitted to use the Standard Version and create and use
#   Modified Versions for any purpose without restriction, provided that you
#   do not Distribute the Modified Version.
#
#   Permissions for Redistribution of the Standard Version
#   ******************************************************
#
#   (2) You may Distribute verbatim copies of the Source form of the
#   Standard Version of this Package in any medium without restriction,
#   either gratis or for a Distributor Fee, provided that you duplicate all
#   of the original copyright notices and associated disclaimers.  At your
#   discretion, such verbatim copies may or may not include a Compiled form
#   of the Package.
#
#   (3) You may apply any bug fixes, portability changes, and other
#   modifications made available from the Copyright Holder.  The resulting
#   Package will still be considered the Standard Version, and as such will
#   be subject to the Original License.
#
#   Distribution of Modified Versions of the Package as Source
#   **********************************************************
#
#   (4) You may Distribute your Modified Version as Source (either gratis or
#   for a Distributor Fee, and with or without a Compiled form of the
#   Modified Version) provided that you clearly document how it differs from
#   the Standard Version, including, but not limited to, documenting any
#   non-standard features, executables, or modules, and provided that you do
#   at least ONE of the following:
#
#   (a) make the Modified Version available to the Copyright Holder of the
#   Standard Version, under the Original License, so that the Copyright
#   Holder may include your modifications in the Standard Version.
#
#   (b) ensure that installation of your Modified Version does not prevent
#   the user installing or running the Standard Version.  In addition, the
#   Modified Version must bear a name that is different from the name of the
#   Standard Version.
#
#   (c) allow anyone who receives a copy of the Modified Version to make the
#   Source form of the Modified Version available to others under
#
#   (i) the Original License or
#
#   (ii) a license that permits the licensee to freely copy, modify and
#   redistribute the Modified Version using the same licensing terms that
#   apply to the copy that the licensee received, and requires that the
#   Source form of the Modified Version, and of any works derived from it,
#   be made freely available in that license fees are prohibited but
#   Distributor Fees are allowed.
#
#   Distribution of Compiled Forms of the Standard Version or Modified
#   ******************************************************************
#   Versions without the Source
#   ***************************
#
#   (5) You may Distribute Compiled forms of the Standard Version without
#   the Source, provided that you include complete instructions on how to
#   get the Source of the Standard Version.  Such instructions must be valid
#   at the time of your distribution.  If these instructions, at any time
#   while you are carrying out such distribution, become invalid, you must
#   provide new instructions on demand or cease further distribution.  If
#   you provide valid instructions or cease distribution within thirty days
#   after you become aware that the instructions are invalid, then you do
#   not forfeit any of your rights under this license.
#
#   (6) You may Distribute a Modified Version in Compiled form without the
#   Source, provided that you comply with Section 4 with respect to the
#   Source of the Modified Version.
#
#   Aggregating or Linking the Package
#   **********************************
#
#   (7) You may aggregate the Package (either the Standard Version or
#   Modified Version) with other packages and Distribute the resulting
#   aggregation provided that you do not charge a licensing fee for the
#   Package.  Distributor Fees are permitted, and licensing fees for other
#   components in the aggregation are permitted.  The terms of this license
#   apply to the use and Distribution of the Standard or Modified Versions
#   as included in the aggregation.
#
#   (8) You are permitted to link Modified and Standard Versions with other
#   works, to embed the Package in a larger work of your own, or to build
#   stand-alone binary or bytecode versions of applications that include the
#   Package, and Distribute the result without restriction, provided the
#   result does not expose a direct interface to the Package.
#
#   Items That are Not Considered Part of a Modified Version
#   ********************************************************
#
#   (9) Works (including, but not limited to, modules and scripts) that
#   merely extend or make use of the Package, do not, by themselves, cause
#   the Package to be a Modified Version.  In addition, such works are not
#   considered parts of the Package itself, and are not subject to the terms
#   of this license.
#
#   General Provisions
#   ******************
#
#   (10) Any use, modification, and distribution of the Standard or Modified
#   Versions is governed by this Artistic License.  By using, modifying or
#   distributing the Package, you accept this license.  Do not use, modify,
#   or distribute the Package, if you do not accept this license.
#
#   (11) If your Modified Version has been derived from a Modified Version
#   made by someone other than you, you are nevertheless required to ensure
#   that your Modified Version complies with the requirements of this
#   license.
#
#   (12) This license does not grant you the right to use any trademark,
#   service mark, tradename, or logo of the Copyright Holder.
#
#   (13) This license includes the non-exclusive, worldwide, free-of-charge
#   patent license to make, have made, use, offer to sell, sell, import and
#   otherwise transfer the Package with respect to any patent claims
#   licensable by the Copyright Holder that are necessarily infringed by the
#   Package.  If you institute patent litigation (including a cross-claim or
#   counterclaim) against any party alleging that the Package constitutes
#   direct or contributory patent infringement, then this Artistic License
#   to you shall terminate on the date that such litigation is filed.
#
#   (14) Disclaimer of Warranty: THE PACKAGE IS PROVIDED BY THE COPYRIGHT
#   HOLDER AND CONTRIBUTORS "AS IS' AND WITHOUT ANY EXPRESS OR IMPLIED
#   WARRANTIES.  THE IMPLIED WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
#   PARTICULAR PURPOSE, OR NON-INFRINGEMENT ARE DISCLAIMED TO THE EXTENT
#   PERMITTED BY YOUR LOCAL LAW.  UNLESS REQUIRED BY LAW, NO COPYRIGHT
#   HOLDER OR CONTRIBUTOR WILL BE LIABLE FOR ANY DIRECT, INDIRECT,
#   INCIDENTAL, OR CONSEQUENTIAL DAMAGES ARISING IN ANY WAY OUT OF THE USE
#   OF THE PACKAGE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# From R/metagenomeseq.r, for the tests alone: README.md, here.

#------------------------------------------------------------------------------
# Checks shared by the two: TRUE / FALSE flags, and the counts.
#------------------------------------------------------------------------------
mgs_flag <- function (env, arg) {
  v <- env[[arg]]
  if (!isTRUE(v) && !isFALSE(v)) stop_input('`', arg, '` must be TRUE or FALSE.', arg = arg)
  v
}

mgs_input <- function (env) {
  env$norm        <- 'none'
  env$pseudocount <- NULL
  info <- da_input(env)
  counts <- env$counts
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop_input('`counts` must not contain negative values.', arg = 'counts')
  info
}

# limma's warnings about zero variances (src/core/ebayes.c's flags), as
# ebayes_squeeze().
mgs_eb_warn <- function (flags) {
  if (bitwAnd(flags, 2L))
    warning(
      'More than half of the residual variances are exactly zero: the ',
      'empirical Bayes moderation is unreliable.', call. = FALSE )
  else if (bitwAnd(flags, 1L))
    warning(
      'Some residual variances are exactly zero; they were raised to ',
      '1e-5 times the median to estimate the prior (as limma does).', call. = FALSE )
}

#------------------------------------------------------------------------------
# metagenomeseq(): fitFeatureModel(). `v_post` (the tests): the positive
# variances to use instead of squeezeVar()'s. details = TRUE returns
# list(result, fit (C_metagenomeseq()'s list)).
#------------------------------------------------------------------------------
mgs_ffm_fit <- function (env, details = FALSE, v_post = NULL) {

  norms <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent')
  norm  <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% norms)
    stop_input(
      "`norm` must be one of 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', ",
      "or 'percent'.", arg = 'norm' )
  norm <- tolower(norm)
  spos <- mgs_flag(env, 'shrink_positive')
  szer <- mgs_flag(env, 'shrink_zero')

  info <- mgs_input(env)
  n    <- info$n

  des <- test_group_values(env$groups, env$data, n, info$samples, ref = '`counts`')
  val <- des$groups
  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  lab <- as.character(lev)
  gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)

  ct <- env$contrast
  if (is.null(ct)) {
    if (length(lab) != 2L)
      stop_input(
        'metagenomeseq() compares two groups, and `groups` has ', length(lab),
        ': choose two with `contrast = c(treatment, reference)`.', arg = 'contrast' )
    trt <- 2L
    ref <- 1L
  }
  else {
    if (is.factor(ct)) ct <- as.character(ct)
    if (!is.atomic(ct) || length(ct) != 2L || anyNA(ct))
      stop_input('`contrast` must be two groups, c(treatment, reference).', arg = 'contrast')
    find <- function (v) {
      i <- match(as.character(v), lab)
      if (is.na(i))
        stop_input(
          '`contrast` group "', v, '" is not one of the groups in `groups`: ',
          paste0('"', lab, '"', collapse = ', '), '.', arg = 'contrast' )
      i
    }
    trt <- find(ct[[1]])
    ref <- find(ct[[2]])
    if (trt == ref)
      stop_input('The two groups in `contrast` must be different.', arg = 'contrast')
  }

  use <- gi == trt | gi == ref
  x   <- as.double(gi[use] == trt)
  if (sum(use) < 4L)
    stop_input('metagenomeseq() needs at least 4 samples in the two groups.', arg = 'groups')

  if (!is.null(v_post)) v_post <- as.double(v_post)
  fit <- .Call(
    C_metagenomeseq, env$counts, env$margin, match(norm, NORM_NAMES) - 1L,
    if (all(use)) NULL else as.integer(use), x, spos, szer, v_post, env$cpus )
  mgs_eb_warn(fit$flags)

  D  <- info$D
  lf <- fit$log_fc
  se <- fit$se
  z  <- lf / se
  p  <- 2 * (1 - core_pnorm(abs(z)))
  for (v in c('lf', 'se', 'z', 'p')) { w <- get(v); w[is.na(w)] <- NaN; assign(v, w) }
  adj <- da_adjust(p, env$p_adjust, env$alpha)

  af <- fit$adj_factor
  af[fit$fallback | is.na(af)] <- NaN

  flag <- rep(NA_character_, D)
  flag[fit$zero_exclude & !fit$fallback] <- 'zero_exclude'
  flag[!fit$fallback & !fit$zero_exclude & is.nan(se)] <- 'singular'
  flag[fit$fallback] <- 'fallback'

  out <- data.frame(
    feature    = info$features,
    log_fc     = lf,
    se         = se,
    z          = z,
    adj_factor = af,
    p_value    = p,
    p_adjusted = adj$p_adjusted,
    reject     = adj$reject,
    n_positive = fit$n_pos[, 1] + fit$n_pos[, 2],
    flag       = flag,
    stringsAsFactors = FALSE )

  samples <- info$samples[use]
  nm      <- function (v) if (is.null(samples)) v else stats::setNames(v, samples)
  ml      <- fit$mean_log
  ml[is.na(ml)] <- NaN

  attr(out, 'method')       <- 'metagenomeseq'
  attr(out, 'contrast')     <- c(treatment = lab[[trt]], reference = lab[[ref]])
  attr(out, 'n')            <- c(treatment = sum(gi == trt), reference = sum(gi == ref))
  attr(out, 'norm')         <- norm
  attr(out, 'size_factors') <- nm(fit$size_factors)
  attr(out, 'norm_factors') <- nm(fit$norm_factors)
  attr(out, 'tau')          <- c(positive = fit$tau_pos, zero = fit$tau_zero)
  attr(out, 'df_prior')     <- fit$df_prior
  attr(out, 's2_prior')     <- fit$s2_prior
  attr(out, 'smode')        <- c(positive = fit$smode_pos, zero = fit$smode_zero)
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- exp(1)
  attr(out, 'mean')         <- stats::setNames(ml, info$features)
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('metagenomeseq', 'da', 'features'), base = 'data.frame', norm = da_norm_record(out))

  if (details) return (list(result = out, fit = fit))
  out
}

#------------------------------------------------------------------------------
# metagenomeseq_zig(): fitZig() and MRcoefs(). details = TRUE returns
# list(result, fit (C_metagenomeseq_zig()'s list, with z), eb).
#------------------------------------------------------------------------------
mgs_zig_fit <- function (env, details = FALSE) {

  css <- mgs_flag(env, 'css_offset')
  dfm <- env$df_method
  if (!is.character(dfm) || length(dfm) != 1L || is.na(dfm) || !dfm %in% c('modified', 'default'))
    stop_input("`df_method` must be 'modified' or 'default'.", arg = 'df_method')
  mi <- env$max_iters
  if (!is.numeric(mi) || length(mi) != 1L || is.na(mi) || mi < 1 || mi != round(mi) || mi > .Machine$integer.max)
    stop_input('`max_iters` must be a whole number, 1 or more.', arg = 'max_iters')
  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol < 0)
    stop_input('`tol` must be a single number, 0 or more.', arg = 'tol')

  info <- mgs_input(env)
  n    <- info$n

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'metagenomeseq_zig')
  X   <- des$X
  dX  <- X
  attributes(dX) <- list(dim = dim(X), dimnames = list(NULL, colnames(X)))
  storage.mode(dX) <- 'double'

  nf <- NULL
  if (css) {
    sf <- size_factors(env$counts, 'css', env$margin, env$cpus)
    nf <- attr(sf, 'norm_factors', exact = TRUE)
    dX <- cbind(dX, scalingFactor = log2(nf / 1000 + 1))
  }
  P <- ncol(dX)
  if (n <= P)
    stop_input(
      'metagenomeseq_zig() needs more samples than design columns (', P,
      if (css) ', with the scaling factor' , ').', arg = 'formula' )

  fit <- .Call(
    C_metagenomeseq_zig, env$counts, env$margin, dX, dfm == 'modified',
    as.integer(mi), as.double(tol), env$cpus, details )

  eb  <- ebayes_squeeze(fit$sigma^2, fit$df)
  int <- des$intercept + 1L
  tst <- setdiff(seq_len(P), c(int, if (css) P))
  if (!length(tst))
    stop_input('`formula` must have at least one term besides the intercept.', arg = 'formula')

  coefM <- fit$coef[, tst, drop = FALSE]
  sduM  <- fit$stdev_unscaled[, tst, drop = FALSE]
  mod   <- .Call(
    C_ebayes_moderate, coefM, sduM, as.double(fit$df), eb$var_post,
    as.double(eb$df_prior), integer(0), matrix(0, 0, 0) )
  tstat <- mod$t
  dft   <- mod$df_total
  pval  <- 2 * core_pt(-abs(tstat), dft)
  se    <- sduM * suppressWarnings(sqrt(eb$var_post))  # (NaN where the EM left negative residual df.)

  D <- info$D
  K <- length(tst)
  nan <- function (m) { m[is.na(m)] <- NaN; m }
  coefM <- nan(coefM); se <- nan(se); tstat <- nan(tstat); pval <- nan(pval)
  dft[is.na(dft)] <- NaN

  padj   <- pval
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(pval[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features
  out <- data.frame(
    feature     = rep(features, each = K),
    covariate   = rep(colnames(dX)[tst], times = D),
    log2_fc     = byrow(coefM),
    se          = byrow(se),
    t           = byrow(tstat),
    df_total    = rep(dft, each = K),
    p_value     = byrow(pval),
    p_adjusted  = byrow(padj),
    reject      = byrow(reject),
    n_effective = rep(fit$n_effective, each = K),
    stringsAsFactors = FALSE )

  samples <- info$samples
  nm      <- function (v) if (is.null(samples)) v else stats::setNames(v, samples)
  by_feat <- function (v) { v[is.na(v)] <- NaN; stats::setNames(v, features) }
  design  <- dX
  attr(design, 'assign') <- c(attr(X, 'assign'), if (css) NA_integer_)
  rownames(design) <- samples

  attr(out, 'method')       <- 'metagenomeseq_zig'
  attr(out, 'formula')      <- des$formula
  attr(out, 'term')         <- des$groups
  attr(out, 'design')       <- design
  attr(out, 'norm_factors') <- if (css) nm(nf)
  attr(out, 'lib_size')     <- nm(fit$lib_size)
  attr(out, 'zero_coef')    <- stats::setNames(fit$zero_coef, c('(Intercept)', 'log(lib_size)'))
  attr(out, 'n_iters')      <- fit$n_iters
  attr(out, 'converged')    <- stats::setNames(!fit$active, features)
  attr(out, 'df_prior')     <- eb$df_prior
  attr(out, 's2_prior')     <- eb$var_prior
  attr(out, 's2_post')      <- by_feat(eb$var_post)
  attr(out, 'df_residual')  <- by_feat(fit$df)
  attr(out, 'mean')         <- by_feat(fit$amean)
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- 2
  attr(out, 'n_samples') <- env_n_samples(env)
  out <- new_mieco(out, c('metagenomeseq_zig', 'da', 'features'), base = 'data.frame')

  if (details) return (list(result = out, fit = fit, eb = eb))
  out
}

# For the tests: metagenomeseq() (zig = FALSE) or metagenomeseq_zig()
# returning their details lists; `squeeze` fixes metagenomeseq()'s positive
# variances (D values) in place of squeezeVar()'s.
metagenomeseq_details <- function (counts, ..., zig = FALSE, squeeze = NULL) {
  f    <- if (zig) metagenomeseq_zig else metagenomeseq
  fm   <- as.list(formals(f))[-1L]
  fm   <- fm[!vapply(fm, function (v) identical(v, quote(expr = )), logical(1))]
  args <- utils::modifyList(lapply(fm, eval), list(...))
  env  <- list2env(c(list(counts = counts), args))
  if (zig) mgs_zig_fit(env, details = TRUE) else mgs_ffm_fit(env, details = TRUE, v_post = squeeze)
}
