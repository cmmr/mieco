# (Validation tier. The build tier's tests/full/build/test-native_ecology.r has every
# argument, error and awkward input.)

# Nestedness, niche breadth, simper() and indicator_species() by name in the C core
# against the R functions, over random tables, metadata and arguments: 4,000 calls.
# Each must give the same object to the last bit, or the same error, and the same
# warnings and messages.
source('../native_eco.r', local = TRUE)
set.seed(20261227)
pick <- eco_pick; one <- eco_one; maybe <- eco_maybe

random_call <- function (fn) {

  n <- pick(c(1:4, 5:14, 5:14, 25)); p <- pick(c(1:3, 4:20, 4:20, 40))
  args <- list(fn)
  has  <- names(formals(fn))
  args$counts <- eco_table(n, p, whole = maybe(if (fn == 'niche_breadth_test') 0.95 else 0.7))
  data <- eco_data(n, rownames(args$counts))
  if ('groups' %in% has && (maybe(0.6) || fn %in% c('simper', 'indicator_species'))) {
    args$groups <- one(list('g', 'g', 'h', 's', 'Body Site', if (maybe(0.2)) 'z' else 's', data$g, data$h, data$s))
    if (is.character(args$groups) && length(args$groups) == 1L || maybe(0.2)) args$data <- data
  }
  if ('strata' %in% has && maybe(0.3)) { args$strata <- one(list('h', 's', data$s)); args$data <- data }
  if ('split' %in% has && maybe(0.2)) {
    args$split <- one(list('s', 'h', data$s)); args$data <- data
    if (maybe(0.3)) args$split_adjust <- 'level'
  }
  if ('seed' %in% has && maybe(0.5)) args$seed <- pick(c(1L, 5, -2, 2e9))
  if ('cpus' %in% has && maybe(0.2)) args$cpus <- 2L
  if ('n_draws' %in% has) args$n_draws <- pick(c(1, 2, 19, 40L))
  if ('permutations' %in% has) args$permutations <- one(list(0, 9, 30L, 30L, t(replicate(8, sample.int(n)))))
  if ('p_adjust' %in% has && maybe(0.3)) args$p_adjust <- pick(c('holm', 'none', 'bonferroni', 'BY'))
  if ('order' %in% has && maybe(0.3)) args$order <- FALSE
  if ('wbinary' %in% has && maybe(0.3)) args$wbinary <- TRUE
  if ('weighted' %in% has && maybe(0.5)) args$weighted <- maybe(0.5)
  if (fn == 'nodf_test') {
    args$null_model <- pick(names(NODF_NULL_MODELS))
    if (maybe(0.5)) args$n_swaps <- pick(c(0, 10, 200))
    if (maybe(0.6)) args$alternative <- pick(c('less', 'two.sided'))
  }
  if (startsWith(fn, 'niche')) {
    if (maybe(0.7)) args$index <- if (fn == 'niche_breadth') pick(names(NICHE_INDICES), pick(1:3)) else pick(names(NICHE_INDICES))
    if (maybe(0.4)) args$norm <- pick(names(NICHE_NORMS))
    if (maybe(0.2) && !is.null(args$groups)) args$resources <- stats::setNames(rexp(6), c('a', 'b', 'c', 'd', 'u', 'v'))
    if (fn == 'niche_breadth_test' && maybe(0.4)) args$null_model <- 'r2dtable'
    if (fn == 'niche_breadth_test' && maybe(0.4)) args$conf_level <- pick(c(0.5, 0.9))
    if (fn == 'niche_breadth_community') {
      args$norm <- NULL
      if (maybe(0.5)) args$breadth <- if (maybe(0.5)) rexp(p) else stats::setNames(rexp(p), paste0('t', sample(p)))
    }
  }
  if (fn == 'simper' && maybe(0.6)) args$norm <- pick(c('percent', 'chord', 'hellinger', 'binary', 'chisq', 'css', 'log'))
  if (fn == 'indicator_species') {
    if (maybe(0.8)) args$index <- pick(c('indval', 'indval_g', 'r', 'r_g'))
    if (maybe(0.2)) args$negative <- TRUE
    if (maybe(0.3)) args$max_order <- pick(1:3)
    if (maybe(0.2)) args$min_order <- pick(1:2)
    if (maybe(0.2)) args$combinations <- one(list(1:3, 'a', c('a', 'a+b'), c('u+v', 'u'), c(1, 2)))
  }
  eco_form(args)
}

eco_random(c(nodf = 3L, weighted_nodf = 3L, nodf_test = 7L, niche_breadth = 6L, niche_breadth_test = 6L, niche_breadth_community = 4L, simper = 8L, indicator_species = 11L), random_call)
