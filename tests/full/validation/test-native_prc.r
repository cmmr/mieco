# (Validation tier. The build tier's tests/full/build/test-native_prc.r has every
# argument, error and awkward input.)

# principal_response_curves() by name in the C core against the R function, over
# random designs and arguments: 1,000 calls. Each must give the same object to the
# last bit, or the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20270101)
may <- function (p = 0.3) runif(1) < p

random_call <- function () {
  G <- pick(2:4); each <- pick(1:4); T <- pick(1:5, prob = c(1, 4, 4, 4, 4)); n <- G * each * T
  if (n < 4) { each <- 4L; n <- G * each * T }
  X <- native_random(n = n, D = pick(1:9), faults = 0.02)
  if (is.null(rownames(X)) || anyDuplicated(rownames(X))) rownames(X) <- NULL
  data <- data.frame(trt = rep(sample(c('b', 'a', 'd', 'c'))[seq_len(G)], each = each * T), week = rep(sample(c(1, 2, 10, 4, 0.5))[seq_len(T)], G * each), plot = rep(sample(G * each), each = T), stringsAsFactors = FALSE)
  if (may(0.2)) data$trt  <- factor(data$trt, levels = c('d', 'c', 'x', 'b', 'a'))
  if (may(0.2)) data$week <- factor(data$week, levels = sample(unique(data$week)))
  if (may(0.1)) data$trt[sample.int(n, 1L)] <- NA
  if (may(0.1)) data$trt  <- sample(data$trt)
  if (!is.null(rownames(X)) && may(0.7)) { rownames(data) <- rownames(X); if (may()) data <- data[sample.int(n), , drop = FALSE] }
  if (may(0.15)) X <- X[-sample.int(n, pick(1:3)), , drop = FALSE]
  a   <- list('principal_response_curves', counts = native_formed(X))
  by  <- may(0.8)
  col <- function (nm) if (by) nm else data[[nm]]
  a$treatment <- col('trt'); a$time <- col('week')
  if (by) a$data <- data
  if (may(0.6)) a$norm <- pick(c('percent', 'hellinger', 'clr', 'log', 'chisq'))
  if (may()) a$control <- pick(c('a', 'b', 'c'))
  if (may(0.5)) a$n_axes <- pick(2:4)
  if (may(0.5)) a$scaling <- pick(c('sites', 'species', 'symmetric'))
  if (may(0.4)) a[[pick(c('strata', 'plots'))]] <- col('plot')
  a$permutations <- pick(c(0, 9, 19))
  if (may()) a$seed <- pick(1:9)
  a
}
native_sweep(random_call, 1000)
