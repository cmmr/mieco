# (Validation tier. The build tier's tests/full/build/test-native_envfit.r has every
# argument, error and awkward input.)

# envfit() by name in the C core against the R function, over random ordinations,
# metadata and arguments, a fifth of them split: 2,000 calls. Each must give the
# same object to the last bit, or the same error, and the same warnings and messages.
source('../native_forms.r', local = TRUE)
set.seed(20270102)
may <- function (p = 0.3) runif(1) < p

random_call <- function () {
  n <- pick(6:40)
  X <- native_random(n = n, D = pick(2:8), faults = 0.01)
  if (is.null(rownames(X)) || anyDuplicated(rownames(X))) rownames(X) <- NULL
  data <- data.frame(age = signif(rnorm(n), 3), site = sample(c('u', 'v', 'w'), n, TRUE), arm = sample(c(TRUE, FALSE), n, TRUE), run = rep_len(c('r1', 'r2'), n), dose = sample(9L, n, TRUE), one = 'a', block = sample(3, n, TRUE), stringsAsFactors = FALSE)[sample.int(7L)]
  if (may()) data$site <- factor(data$site, levels = c('w', 'x', 'v', 'u'))
  if (may(0.2)) data[[pick(1:7)]][sample.int(n, pick(1:3))] <- NA
  if (!is.null(rownames(X)) && may(0.7)) { rownames(data) <- rownames(X); if (may()) data <- data[sample.int(n), , drop = FALSE] }
  k   <- pick(1:3)
  ord <- matrix(round(rnorm(n * k), 2), n, k, dimnames = if (may(0.8)) list(rownames(X), if (may(0.7)) paste0('A', seq_len(k))))
  if (may(0.1)) ord[sample.int(n * k, 1L)] <- NA
  if (may()) ord <- tryCatch(suppressWarnings(if (may(0.6)) pca(abs(X), n_axes = k, split = if (may(0.7)) data$run) else pcoa(bray(abs(X) + 1), n_axes = k)), error = function (e) ord)
  if (is.null(rownames(X)) && !is.null(attr(ord, 'split')) && may(0.5)) data <- `rownames<-`(data, NULL)
  a <- list('envfit', ord = ord)
  if (may(0.8)) a$data <- if (may(0.9)) data else data[[pick(c('age', 'site', 'arm'))]]
  if (is.null(a$data) || may(0.25)) { a$counts <- native_formed(X); if (may(0.6)) a$norm <- pick(c('percent', 'hellinger', 'clr', 'tmm')) }
  if (is.data.frame(a$data) && may()) a$formula <- pick(list(~ age, ~ site + arm, 'dose', c('age', 'site'), ~ log(dose) + site, ~ one, ~ I(age * 2)))[[1L]]
  if (may()) a$strata <- if (is.data.frame(a$data) && may(0.7)) 'block' else data$block
  if (may(0.2) && !is.null(dim(ord))) a$axes <- pick(seq_len(k))
  if (may(0.1)) a$na.rm <- FALSE
  a$permutations <- pick(c(0, 9, 19))
  if (may()) a$seed <- pick(1:9)
  if (is_mieco(ord, 'split')) { if (may()) a$p_adjust <- pick(c('BH', 'bonferroni', 'none')); if (may()) a$split_adjust <- 'level' }
  a
}
native_sweep(random_call, 2000)
