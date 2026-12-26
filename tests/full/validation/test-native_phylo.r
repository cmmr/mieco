# (Validation tier. The build tier's tests/full/build/test-native_phylo.r has every
# argument, error and awkward input.)

# The functions of phylogenetic structure and turnover, and those of trees, by name
# in the C core against the R functions, over random tables, trees, distances and
# arguments: 6,500 calls. Each must give the same object to the last bit, or the same
# error, and the same warnings and messages.
source('../native_eco.r', local = TRUE)
set.seed(20261226)
pick <- eco_pick; one <- eco_one; maybe <- eco_maybe

random_tree <- function (p) {
  tips <- paste0('t', seq_len(p))
  if (maybe(0.5))  tips <- c(tips, paste0('x', 1:3))
  if (maybe(0.05)) tips <- tips[-1L]
  if (length(tips) < 2L) tips <- c(tips, 'x8', 'x9')
  tree <- read_tree(eco_newick(tips, lengths = maybe(0.95)))
  if (maybe(0.2)) tree$node.label <- paste0('n', seq_len(tree$Nnode))
  tree
}
random_dm <- function (p) {
  ids <- c(paste0('t', seq_len(p)), if (maybe(0.4)) c('x1', 'x2'))
  d   <- stats::dist(matrix(round(rnorm(2 * length(ids)), 2), length(ids), dimnames = list(sample(ids), NULL)))
  if (maybe(0.1) && length(ids) == p) attr(d, 'Labels') <- NULL
  if (maybe(0.3)) as.matrix(d) else d
}

random_call <- function (fn) {

  n <- pick(c(1:4, 5:12, 5:12, 20)); p <- pick(c(1:3, 4:20, 4:20, 40))
  args <- list(fn)
  if (fn %in% c('root_midpoint', 'prune_tree')) {
    args$tree <- random_tree(p)
    if (maybe(0.3)) args[[2L + (fn == 'prune_tree')]] <- if (fn == 'prune_tree') NULL else TRUE
    if (fn == 'root_midpoint') { names(args)[-(1:2)] <- rep('edge_labels', length(args) - 2L); return (args) }
    args$tips <- one(list(pick(args$tree$tip.label, pick(seq_along(args$tree$tip.label))), eco_table(n, p), pick(c('t1', 't2', 't30'), 2L), pick(args$tree$tip.label, 1L)))
    if (maybe(0.5)) args$root <- pick(c('mrca', 'keep'))
    return (args)
  }

  args$counts <- eco_table(n, p, whole = maybe(if (fn %in% c('mpd_ses', 'mntd_ses', 'beta_nti', 'raup_crick_null')) 0.7 else 0.97))
  has <- names(formals(fn))
  if ('tree' %in% has) { if (maybe(0.6)) args$tree <- random_tree(p) else args$taxa_dm <- random_dm(p) }
  args$n_draws <- pick(c(1, 2, 9, 20, 49))
  if (maybe(0.5)) args$seed <- pick(c(1L, 5, -2, 2e9))
  if (maybe(0.2)) args$cpus <- 2L
  if ('weighted' %in% has && maybe(0.5)) args$weighted <- maybe(0.5)
  if ('null_model' %in% has) args$null_model <- pick(c(names(PHYLO_NULLS), 'exact'))
  if ('n_swaps' %in% has && maybe(0.7)) args$n_swaps <- pick(c(0, 1, 30, 200))
  if ('pairs' %in% has && maybe(0.3)) args$pairs <- sample.int(max(1L, n * (n - 1L) / 2L), pick(1:4), replace = TRUE)
  if ('groups' %in% has) {
    data <- eco_data(n, rownames(args$counts))
    if (maybe(0.6)) args$groups <- one(list('g', 'h', 's', 'Body Site', 'z', data$g, data$h))
    if (is.character(args$groups) && length(args$groups) == 1L || maybe(0.2)) args$data <- data
    if (maybe(0.15)) { args$split <- one(list('s', 'g', data$s)); args$data <- data }
    if (maybe(0.3)) args$nti_threshold <- pick(c(0, 1, 1.5))
    if (maybe(0.3)) args$rc_threshold  <- pick(c(0, 0.5, 0.9))
  }
  if (fn == 'icamp') {
    args$max_distance <- pick(c(0, 0.5, 2, 5, 100)); args$min_bin_size <- pick(c(1, 2, 4, 24L))
    if (maybe(0.4)) args$index <- 'ses_rc'
    if (maybe(0.3)) args$conf_threshold <- pick(c(0.5, 0.9, 1))
  }
  if (fn == 'assembly_processes' && maybe(0.3)) {
    k <- n * (n - 1L) / 2L
    d <- function () structure(round(rnorm(k, 0, 2), 1), Size = n, Labels = rownames(args$counts), class = 'dist')
    if (maybe(0.8)) args$beta_nti <- d()
    if (maybe(0.7)) args$rc_bray  <- if (maybe(0.7)) d() else as.matrix(d())
    if (maybe(0.3)) args$counts <- NULL
  }
  if (is.null(args$counts)) args else eco_form(args)
}

eco_random(c(mpd_ses = 8L, mntd_ses = 8L, beta_nti = 7L, raup_crick_bray = 4L, raup_crick_null = 4L, assembly_processes = 7L, icamp = 7L, root_midpoint = 2L, prune_tree = 3L), random_call)

# phylo_signal(): the taxa that some sample has, their optima and distances.
random_signal <- function (fn) {
  n    <- pick(c(3:12, 5:12, 20)); p <- pick(c(3, 5:20, 30))
  args <- list(fn, counts = eco_table(n, p, whole = FALSE))
  if (maybe(0.3)) args$counts[, pick(seq_len(p), pick(1:2))] <- 0L
  if (maybe(0.6)) args$tree <- random_tree(p) else args$taxa_dm <- random_dm(p)
  data   <- eco_data(n, rownames(args$counts))
  data$i <- sample.int(5L, nrow(data), replace = TRUE)
  if (maybe(0.15)) data$x[pick(seq_len(n))] <- NA
  if (maybe(0.98)) args$data <- data
  args$formula <- one(list(NULL, 'x', 'y', c('x', 'y'), ~ x + y, ~ log(y), ~ i + x, '~ x', 'g', ~ s, ~ x + y + i))
  args$permutations <- pick(c(0, 1, 9, 29, 99))
  if (maybe(0.7)) args$n_classes <- one(list(1, 2, 5L, 12L, 'auto'))
  else if (maybe(0.4)) args$breaks <- sort(c(0, round(rexp(pick(1:5), 0.3), 2)))
  if (maybe(0.6)) args$method   <- pick(c('pearson', 'spearman', 'kendall'))
  if (maybe(0.4)) args$p_adjust <- pick(c(stats::p.adjust.methods, 'sidak'))
  if (maybe(0.3)) args$scale    <- maybe(0.5)
  if (maybe(0.3)) args$progressive <- FALSE
  if (maybe(0.5)) args$seed <- pick(c(1L, 5, -2, 2e9))
  if (maybe(0.2)) args$cpus <- 2L
  if (maybe(0.2)) { args$split <- one(list('s', 'h', data$s)); if (maybe(0.5)) args$split_adjust <- 'level' }
  eco_form(args)
}
eco_random(c(phylo_signal = 15L), random_signal)

# The text of trees.
random_text <- function (fn) {
  s <- eco_newick(paste0(pick(c('t', 'a b', 'x_y', "'q", if (l10n_info()[['UTF-8']]) '\u00e9')), seq_len(pick(1:12))), lengths = maybe(0.7))
  if (maybe(0.3)) s <- gsub(')', paste0(')', pick(c('n', 'n_1', '95', "'a b'"))), s, fixed = TRUE)
  if (maybe(0.2)) s <- paste0(substr(s, 1L, pick(seq_len(nchar(s)))), pick(c('', ')', ';', ',')))
  list(fn, newick = s, underscores = maybe(0.5))
}
eco_random(c(read_tree = 5L), random_text)
