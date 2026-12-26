# (Validation tier. The build tier's tests/full/build/test-native_curves.r has every
# argument, error and awkward input.)

# Species accumulation and sampling effort, by name in the C core against the R
# functions, over random tables, groups and arguments: 4,600 calls. Each must give
# the same object to the last bit, or the same error, and the same warnings.
source('../native_eco.r', local = TRUE)
set.seed(20261226)
pick <- eco_pick; one <- eco_one; maybe <- eco_maybe

random_call <- function (fn) {
  n    <- pick(c(1:4, 5:14, 5:14, 25)); p <- pick(c(1:3, 4:25, 60))
  hill <- startsWith(fn, 'hill'); has <- names(formals(fn))
  args <- list(fn, counts = eco_table(n, p, whole = hill || maybe(0.7)))
  data <- eco_data(n, rownames(args$counts))
  if (hill && maybe(0.5)) args$incidence <- TRUE
  if (!hill || isTRUE(args$incidence) || maybe(0.03)) {
    if (maybe(0.6)) args$groups <- one(list('g', 'h', 's', 'Body Site', 'z', data$g, data$h))
    if (is.character(args$groups) && length(args$groups) == 1L || maybe(0.1)) args$data <- data
  }
  if ('split' %in% has && maybe(0.2)) { args$split <- one(list('s', 'h', data$s)); args$data <- data }
  if ('method' %in% has) args$method <- pick(c('exact', 'random', 'collector', 'coleman', 'rarefaction'))
  if (maybe(0.3)) args$conditioned <- FALSE
  if (maybe(0.5)) args$gamma <- pick(c('jack1', 'jack2', 'chao2', 'boot', 'ice'))
  args$permutations <- if (maybe(0.1)) t(replicate(4L, sample.int(n) + 0)) else pick(c(1, 2, 9, 30))
  if (maybe(0.4)) args$small_sample   <- FALSE
  if (maybe(0.4)) args$bias_corrected <- maybe(0.5)
  if (maybe(0.4)) args$cutoff         <- pick(c(1, 3, 10L, 50))
  if (maybe(0.4)) args$conf_level     <- pick(c(0.5, 0.8, 0.99))
  if (maybe(0.4)) args$min_sites      <- pick(1:5)
  if (maybe(0.3)) args$abundance      <- TRUE
  if (maybe(0.4)) args$q              <- one(list(0, 1, 2, c(2, 1), 0:2, c(1, 0)))
  args$n_bootstraps <- pick(c(0, 1, 2, 7))
  args$n_depths     <- pick(c(2:8, 15L, 40L))
  if (maybe(0.3)) args$depths    <- sample.int(60L, pick(1:6), replace = TRUE)
  if (maybe(0.3)) args$max_depth <- pick(c(1, 5, 30, 400L))
  if (maybe(0.4)) args$coverage  <- pick(c(0.05, 0.5, 0.9, 0.999, 1))
  else if (maybe(0.4)) args$depth <- pick(c(1, 3, 20L, 500))
  if (maybe(0.5)) args$seed <- pick(c(1L, 5, -2, 2e9))
  if (maybe(0.2)) args$cpus <- 2L
  eco_form(args[c(TRUE, names(args)[-1L] %in% has)])
}
eco_random(c(species_accumulation = 10L, species_pool = 6L, species_pool_accumulation = 7L, hill_extrapolation = 7L, hill_standardize = 6L), random_call)

# Metrics of tables rarefied again and again.
ids <- METRICS$id[METRICS$div %in% 'alpha']
random_rare <- function (fn) {
  n    <- pick(c(1:4, 5:12)); p <- pick(c(1:3, 4:20))
  tips <- c(paste0('t', seq_len(p)), if (p < 2L || maybe(0.5)) c('x1', 'x2'))
  args <- list(fn, counts = eco_table(n, p), metric = pick(if (fn == 'beta_div_rarefied') METRICS$id[METRICS$div %in% 'beta'] else ids, if (fn == 'rarefaction_curve') pick(1:3) else 1L), times = pick(1:5))
  if (maybe(0.97)) args$tree <- read_tree(eco_newick(tips))
  if (maybe(0.5))  args$average <- pick(c('mean', 'median'))
  if (maybe(0.5))  args$seed    <- pick(c(1L, 5, -2, 2147483645))
  if (maybe(0.3))  args$q       <- pick(c(0, 0.5, 1, 3))
  if (maybe(0.3))  args$theta   <- pick(c(0, 0.25, 1))
  if (maybe(0.3))  args$cutoff  <- pick(c(1L, 4L))
  if (maybe(0.3))  args$digits  <- pick(1:6)
  if (maybe(0.3))  args$bias_corrected <- FALSE
  if (maybe(0.2))  args$cpus    <- 2L
  if (fn != 'rarefaction_curve') {
    if (maybe(0.5)) args$depth <- pick(c(1, 3, 10L, 40))
    if (maybe(0.5)) args$sd    <- TRUE
    if (fn == 'beta_div_rarefied') {
      args[c('q', 'theta', 'cutoff', 'digits', 'bias_corrected')] <- NULL
      if (maybe(0.7)) args$average <- pick(c('median', 'medoid'))
      if (maybe(0.2)) args$norm    <- pick(c('percent', 'clr', 'log', 'binary'))
      if (maybe(0.2)) args$pairs   <- pick(1:6, pick(1:4))
      if (maybe(0.3)) args$clust   <- pick(c('average', 'ward.D2', 'pcoa', 'none'))
      if (maybe(0.2)) args$power   <- pick(c(1, 3))
      if (maybe(0.2)) args$alpha   <- pick(c(0, 1))
    }
    return (eco_form(args))
  }
  args$n_depths <- pick(2:9)
  if (maybe(0.3)) args$depths    <- sample.int(60L, pick(1:5), replace = TRUE)
  if (maybe(0.3)) args$max_depth <- pick(c(1, 5, 30, 400L))
  if (maybe(0.3)) args$analytic  <- maybe(0.2)
  if (maybe(0.2)) { data <- eco_data(n, rownames(args$counts)); args$split <- one(list('s', 'h', data$s)); args$data <- data }
  eco_form(args)
}
eco_random(c(rarefaction_curve = 5L, alpha_div_rarefied = 5L, beta_div_rarefied = 10L), random_rare)
