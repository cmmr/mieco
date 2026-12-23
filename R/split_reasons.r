# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


#------------------------------------------------------------------------------
# Why a level of a split has no result (`reason` in the tables, and the text
# of its panel), in words for someone who may never have seen the call: what
# the level lacks, naming the columns, rather than the arguments of the
# function that refused it. split_why() makes it from the error of the
# level's own run. A message that it doesn't know keeps its own words, with
# the columns' names in place of the arguments'.
#
# The error itself is unchanged: when no level has a result, it is raised as
# the function gave it (split_stop()).
#------------------------------------------------------------------------------

# What an argument that names no column is, in words.
SPLIT_ARG_WORDS <- c(
  counts = 'the table', x = 'its values', dm = 'its distances', ord = 'its ordination', data = 'the metadata',
  formula = 'the model', groups = 'the groups', term = 'the groups', treatment = 'the groups', y = 'the variable',
  given = 'the variable adjusted for', target = 'the second configuration', space = 'the positions', subjects = 'the subjects',
  states = 'the time points', strata = 'the strata', plots = 'the plots', sources = 'the sources', depth = 'the rarefaction depth' )

# The variables that the call uses in one level (the samples `kept` of
# `scan`): `labels`, what each argument is called, and `same`, by that label,
# the value of those with one value in the whole level.
split_facts <- function (env, vars, scan, kept) {
  labels <- SPLIT_ARG_WORDS
  same   <- character(0)
  one    <- function (v, label) {
    u <- unique(v[!is.na(v)])
    if (length(u) == 1L) same[[label]] <<- if (is.numeric(u)) format(u, digits = 7L) else paste0("'", u, "'")
  }
  for (nm in setdiff(vars, 'split')) {
    v <- na_env_value(env, nm)
    if (is.character(v) && length(v) == 1L && v %in% scan$datacols) labels[[nm]] <- paste0("'", v, "'")
    if (!is.null(scan$values[[nm]])) one(scan$values[[nm]][kept], labels[[nm]])
  }
  by <- na_env_value(env, 'split')
  for (col in setdiff(scan$datacols, if (is.character(by) && length(by) == 1L) by))
    one(scan$df[[col]][scan$idx][kept], paste0("'", col, "'"))
  list(labels = labels, same = same, n = sum(kept))
}


# Messages about a variable with one value; about groups of one sample each;
# and about samples without counts.
SPLIT_WHY_SAME <- paste(
  'must have (at least )?(two|2|exactly two) (different |distinct )?(values|groups|classes)', 'needs at least two levels',
  'has a single value', 'needs categories to compare', 'All samples are in one group', 'has only one group',
  'compares two groups, and .* has 1', 'must have two categories .* has 1', 'has the same (value|distance)', 'The same value for every sample',
  'fewer unique covariate combinations', sep = '|' )
SPLIT_WHY_ALONE <- paste(
  'No group has two or more samples', 'Every group has only one sample', 'is in a group of its own', 'needs replicates', sep = '|' )
SPLIT_WHY_EMPTY <- paste(
  'with no observations', 'is empty', 'has no taxon present', 'present in some sample; it has 0', 'have no (counts|reads)',
  'After filtering, 0 samples', 'at least one sample and one feature', 'samples with counts', '\\(the shallowest has 0\\)', sep = '|' )

# The reason, from the message `msg` of a level's error and split_facts().
split_why <- function (msg, facts) {

  # (Already in these words: an ordination's own, a split input's.)
  if (grepl('^(It|Its|None of its) ', msg)) return (msg)

  n     <- facts$n
  has   <- function (pattern) grepl(pattern, msg)
  # What a pattern's first group matched.
  found <- function (pattern) sub(paste0('^.*?', pattern, '.*$'), '\\1', gsub('\n', ' ', msg), perl = TRUE)
  size  <- if (n == 1L) 'It has one sample' else sprintf('It has %d samples', n)

  # One value of a variable in the whole level.
  if (has(SPLIT_WHY_SAME)) {
    arg  <- facts$labels[found('`([a-z_]+)`')]
    said <- names(facts$same)[vapply(names(facts$same), function (v) grepl(v, msg, fixed = TRUE), NA)]
    v    <- c(intersect(arg, names(facts$same)), said, if (is.na(arg)) names(facts$same))
    if (n > 1L && length(v)) return (sprintf(
      # (Values that are no column's have no name.)
      if (startsWith(v[[1L]], "'")) '%s is %s in all of its samples, so there is nothing to compare.'
      else 'All of its samples have the same value%.0s (%s), so there is nothing to compare.',
      v[[1L]], facts$same[[v[[1L]]]] ))
  }

  if (has('no sinks'))
    return (sprintf('It has no sinks: every one of its samples has a value of %s.', facts$labels[['sources']]))
  if (has('^`control` must be one of'))
    return (sprintf('It has no controls to compare with: none of its samples has the control\'s value of %s.', facts$labels[['groups']]))

  # Too few samples.
  if (has('needs more samples than design columns')) return (sprintf(
    '%s, too few for this model: it needs more than %s, one for each of its coefficients.', size, found('([0-9]+) columns')))
  if (has('more samples than groups') && has('[0-9]+ samples, [0-9]+ groups')) return (sprintf(
    '%s in %s groups, and %s are needed.', size, found('([0-9]+) groups'),
    if (has('at least two more')) 'at least two more samples than groups' else 'more samples than groups'))
  if (has('no residual degrees of freedom')) return (sprintf(
    '%s, too few for this model: none are left over to measure the variation within groups.', size))
  if (has(SPLIT_WHY_ALONE)) return ('Each of its groups has one sample, and at least one needs two or more.')
  if (has('samples in the two groups')) return (sprintf(
    '%s in the two groups, and at least %s are needed.', size, found('at least ([0-9]+) samples')))
  if (has('^`n_folds`')) return ('None of its groups has a sample for each fold of the cross-validation.')
  if (has('^`boot_fraction`')) return (sprintf('%s, too few for the bootstrap: a subsample must have more samples than there are groups.', size))
  if (has(SPLIT_WHY_EMPTY) && !has('Sources|source environments') && n > 1L) {
    k <- found('has ([0-9]+) samples? with no observations')
    if (grepl('^[0-9]+$', k) && as.integer(k) < n)
      return (sprintf('%s of its %d samples have no counts%s: leave them out first.', k, n, sub('^.*(: [^:]*)[.] Remove them first[.]$', '\\1', msg)))
    if (!has('^(`counts` must have at least 3 samples|Samples )') || n > 2L) return ('None of its samples has any counts.')
  }
  need <- found('at least (two|[0-9]+) (more )?(samples|of each)')
  if (need == 'two') need <- '2'
  if (!grepl('^[0-9]+$', need)) need <- if (has('^Fewer than `min_sites`')) found('\\(([0-9]+)\\)') else '2'
  if (n == 1L || (has('samples') && has('at least|Fewer than `min_sites`') && n < as.integer(need)))
    return (sprintf('%s, and at least %s are needed.', size, if (as.integer(need) <= 2L) 'two' else need))

  if (has('^With `plots`, whole plots are exchanged')) {
    v <- if (has('"[^"]+" changes within')) paste0("'", found('"([^"]+)" changes within'), "'") else facts$labels[['groups']]
    return (sprintf('%s changes within %s, so it can\'t be tested by exchanging these as a whole.', plot_capitalise(v), facts$labels[['plots']]))
  }

  # Samples that don't differ.
  if (has('distance greater than 0|All distances (in `dm` )?are 0|no PCoA axes with positive'))
    return ('Its samples don\'t differ: every distance between them is 0.')
  if (has('^`(dm|y)` has the same distance')) return ('Every pair of its samples is at the same distance, so there is nothing to compare.')
  if (has('^`(ord|x)` has no variation')) return ('Its samples don\'t differ, so there is nothing to compare.')
  if (has('^`(target|y)` has no variation')) return ('Its samples don\'t differ in what they are compared with, so there is nothing to compare.')
  if (has('^`x` must not contain NA')) return ('Some of its values are missing or infinite.')
  if (has('^Too few samples')) return (sprintf('%s, too few for %s with these settings.', size, found('for ([A-Za-z]+)')))
  if (has('^No pairs of samples')) return ('None of its subjects has samples at two time points to compare.')
  if (has('covariance is singular')) msg <- sub(' Use fewer features.*$', '', msg)
  if (has('^No feature passes the filters')) return ('No feature passes the filters in this level.')
  if (has('^`axes` must be .* and 1[.]$')) return ('Its ordination has one axis, and two are needed.')

  # In its own words, but for the arguments, what to do with them, and the
  # code.
  msg <- gsub(' (Give|Use|Set|Raise|Lower|Choose|Check|Name|Remove) [^.]*`[^.]*[.]', '', msg)
  for (nm in names(facts$labels)) msg <- gsub(paste0('`', nm, '`'), facts$labels[[nm]], msg, fixed = TRUE)
  msg <- sub('mgcv::gam(): ', '', msg, fixed = TRUE)
  msg <- gsub('`|(?<=[a-z0-9])\\(\\)', '', trimws(msg), perl = TRUE)
  paste0(plot_capitalise(msg), if (!grepl('[.!?]$', msg)) '.')
}


# What the methods' own flags say of a feature that they couldn't test
# (maaslin2(), maaslin3()), in the same words: its reason in the table of
# a split result. Others are shown as they are.
SPLIT_FLAGS <- c(
  'Filtered: min_prevalence' = 'Filtered: in too few of this level\'s samples.',
  'Filtered: min_abundance'  = 'Filtered: too few counts in this level.',
  'Filtered: min_variance'   = 'Filtered: it varies too little in this level.',
  'All values are the same'  = 'It has the same value in every sample of this level.',
  'All linear values are the same'   = 'Its abundance is the same wherever it is present in this level.',
  'All logistic values are the same' = 'It is present in every sample of this level, or in none.',
  'Aliased: a combination of other design columns' = 'The model can\'t tell this variable from the others in this level.',
  'The mixed model did not converge' = 'The model did not converge in this level.',
  # corncob()'s own.
  'zero'          = 'It is absent from every sample of this level.',
  'separated'     = 'It is absent from one of the groups compared in this level, so the model has no finite estimate.',
  'not converged' = 'The model did not converge in this level.',
  'The model could not be fitted'    = 'The model could not be fitted in this level.',
  'No data points have the baseline factor level' = 'It is absent from the reference group in this level.',
  'contrasts can be applied only to factors with 2 or more levels' = 'It is present in one group only in this level.',
  'glm.fit: algorithm did not converge' = 'The model did not converge in this level.',
  'glm.fit: fitted probabilities numerically 0 or 1 occurred' = 'The model separates the samples with it from those without it completely.',
  'grouping factors must have > 1 sampled level' = 'It is present in one subject only in this level.',
  'number of levels of each grouping factor must be < number of observations' = 'It is present once per subject at most in this level.',
  'Fitting error (NA p-value returned from fitting procedure)' = 'The model gave no p-value in this level.' )
split_flag_text <- function (flag) {
  i <- match(flag, names(SPLIT_FLAGS))
  ifelse(is.na(i), flag, SPLIT_FLAGS[i])
}
