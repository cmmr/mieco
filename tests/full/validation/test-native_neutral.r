# (Validation tier. The build tier's tests/full/build/test-native_neutral.r has every
# argument, error and awkward input.)

# neutral_model(), stochasticity_ratio() and titan() by name in the C core against
# the R functions, over random tables, metadata and arguments: 2,100 calls. Each must
# give the same object to the last bit, or the same error, and the same warnings and
# messages.
source('../native_eco.r', local = TRUE)
set.seed(20261229)
pick <- eco_pick; one <- eco_one; maybe <- eco_maybe

random_call <- function (fn) {

  n <- pick(c(1:4, 5:14, 5:14, 25)); p <- pick(c(1:3, 4:20, 4:20, 40))
  args <- list(fn)
  has  <- names(formals(fn))
  args$counts <- eco_table(n, p, whole = maybe(if (fn == 'titan') 0.7 else 0.97))
  if (maybe(0.5)) args$counts <- args$counts + 1L
  if (maybe(0.3) && fn == 'neutral_model' && !anyNA(args$counts)) {
    x <- tryCatch(suppressMessages(rarefy(args$counts, warn = FALSE)), error = function (e) args$counts)
    args$counts <- matrix(as.vector(x), nrow(x), dimnames = dimnames(x))
    n <- nrow(x)
  }
  data <- eco_data(n, rownames(args$counts))
  if ('groups' %in% has && maybe(0.6)) {
    args$groups <- one(list('g', 'h', 'h', 's', 'Body Site', if (maybe(0.2)) 'z' else 's', data$g, data$h, data$s))
    if (is.character(args$groups) && length(args$groups) == 1L || maybe(0.2)) args$data <- data
  }
  if ('split' %in% has && maybe(0.15)) { args$split <- one(list('s', 'h', data$s)); args$data <- data }
  if ('seed' %in% has && maybe(0.5)) args$seed <- pick(c(1L, 5, -2, 2e9))
  if (maybe(0.2)) args$cpus <- 2L
  if (fn == 'neutral_model') {
    if (maybe(0.3)) args$pool <- if (maybe(0.7)) eco_table(pick(1:5), p, odd = 0) + 1L else args$counts
    if (maybe(0.3)) args$conf_level <- pick(c(0.5, 0.9, 0.99))
  }
  if (fn == 'stochasticity_ratio') {
    args$n_draws <- pick(c(1, 9, 20)); args$n_bootstraps <- pick(c(1, 5, 19L))
    args$metric <- pick(c('jaccard', 'bray')); args$null_model <- pick(c('pf', 'pe', 'ff'))
    if (maybe(0.4)) args$abundance_weighted <- FALSE
    if (maybe(0.3)) args$compare  <- FALSE
    if (maybe(0.3)) args$p_adjust <- pick(c('BH', 'none', 'hommel'))
  }
  if (fn == 'titan') {
    args$gradient <- one(list('x', 'y', 'x', round(data$x), data$y, if (maybe(0.2)) 's' else 'x'))
    if (is.character(args$gradient)) args$data <- data
    args$permutations <- one(list(2, 9, 20, t(replicate(5, sample.int(n)))))
    if (is.matrix(args$permutations) || maybe(0.4)) args$permute <- 'gradient'
    args$n_bootstraps <- pick(c(0, 1, 9)); args$min_split <- pick(1:5)
    if (maybe(0.4)) args$change_point <- 'indval'
    if (maybe(0.4)) args$index <- 'indval'
    if (maybe(0.4)) { args$min_purity <- 0.5; args$min_reliability <- 0.2 }
  }
  eco_form(args)
}

eco_random(c(neutral_model = 7L, stochasticity_ratio = 7L, titan = 7L), random_call)
