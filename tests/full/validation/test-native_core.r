# (Validation tier. The build tier's tests/full/build/test-native_core.r has every
# argument, error and awkward input.)

# The core microbiome, shared features and abundance classes by name in the C core
# against the R functions, over random tables, metadata and arguments: 3,000 calls.
# Each must give the same object to the last bit, or the same error, and the same
# warnings and messages.
source('../native_eco.r', local = TRUE)
set.seed(20261228)
pick <- eco_pick; one <- eco_one; maybe <- eco_maybe

random_call <- function (fn) {

  n <- pick(c(1:4, 5:14, 5:14, 25, 60)); p <- pick(c(1:3, 4:20, 4:20, 40))
  args <- list(fn)
  has  <- names(formals(fn))
  args$counts <- eco_table(n, p, whole = maybe(0.6))
  if (maybe(0.2)) args$counts <- args$counts / rowSums(args$counts)
  data <- eco_data(n, rownames(args$counts))
  if (maybe(0.6) || fn == 'shared_features') {
    args$groups <- one(list('g', 'g', 'h', 's', 'Body Site', if (maybe(0.2)) 'z' else 's', data$g, data$h, data$s, sample.int(8L, n, replace = TRUE)))
    if (is.character(args$groups) && length(args$groups) == 1L || maybe(0.2)) args$data <- data
  }
  if ('split' %in% has && maybe(0.2)) { args$split <- one(list('s', 'h', data$s)); args$data <- data }
  if (maybe(0.2)) args$cpus <- 2L
  whole <- maybe(0.4)
  limit <- function (k = 1L) if (whole) pick(c(0:5, 2.5, 10), k) else pick(c(0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.9), k)
  if ('detection'   %in% has && maybe(0.6)) args$detection   <- limit()
  if ('prevalence'  %in% has && maybe(0.6)) args$prevalence  <- pick(c(0, 0.1, 0.34, 0.5, 0.9, 1, 2, 5, Inf))
  if ('detections'  %in% has && maybe(0.4)) args$detections  <- limit(pick(1:4))
  if ('prevalences' %in% has && maybe(0.4)) args$prevalences <- pick(c(0, 0.1, 0.34, 0.5, 0.9, 1, 2, 5, Inf), pick(1:4))
  if (fn == 'abundance_classes') {
    if (maybe(0.6)) args$abundant <- pick(c(0.05, 0.1, 0.25))
    if (maybe(0.6)) args$rare     <- pick(c(0.001, 0.01, 0.04))
    if (maybe(0.4)) args$rule     <- 'mean'
  }
  if (fn == 'core_occupancy') {
    if (maybe(0.4)) args$max_rank <- pick(c(1, 2, 5, 10, Inf))
    if (maybe(0.4)) args$rule     <- 'elbow'
    if (maybe(0.4)) args$increase <- pick(c(1, 1.1, 1.5))
  }
  eco_form(args)
}

eco_random(c(core_features = 8L, core_abundance = 4L, abundance_classes = 5L, core_occupancy = 6L, shared_features = 7L), random_call)
