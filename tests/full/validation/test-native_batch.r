# (Validation tier. The build tier's tests/full/build/test-native_batch.r has every
# argument, error and awkward input.)

# The batch corrections by name in the C core against the R functions, over random
# tables, designs and arguments: 2,500 calls, and 150 of conqur_tune(). Each must
# give the same object to the last bit, or the same error, and the same warnings
# and messages.
source('../native_forms.r', local = TRUE)
set.seed(20261231)
may <- function (p = 0.3) runif(1) < p

random_call <- function (fn = pick(c('combat', 'combat', 'combat_seq', 'mmuphin', 'conqur', 'conqur', 'batch_correct'))) {
  n <- pick(8:36); B <- pick(2:3)
  X <- matrix(rnbinom(n * (D <- pick(3:12)), size = 0.8, mu = 12), n, D, dimnames = list(if (may(0.8)) sprintf('s%d', sample.int(n)), if (may(0.8)) paste0('f', seq_len(D))))
  if (may(0.1)) X[sample.int(n, 1L), ] <- 0
  run  <- sample(rep_len(c('b', 'a', 'c')[seq_len(B)], n))
  X[run == 'a', ] <- X[run == 'a', ] * 2
  data <- data.frame(run = run, age = round(rnorm(n), 2), arm = sample(rep_len(c('u', 'v'), n)), kind = sample(c('p', 'q', 'r'), n, TRUE), stringsAsFactors = FALSE)
  if (may(0.05)) data$run[sample.int(n, 1L)] <- NA
  if (may(0.05)) data$age[sample.int(n, 1L)] <- NA
  if (may(0.2))  data$run <- factor(data$run, levels = c('c', 'x', 'b', 'a'))
  if (!is.null(rownames(X)) && may(0.7)) { rownames(data) <- rownames(X); if (may()) data <- data[sample.int(n), , drop = FALSE] }
  a <- list(fn, counts = native_formed(X))
  method <- fn
  if (fn == 'batch_correct') a$method <- method <- pick(c('combat', 'combat_seq', 'mmuphin'))
  by <- may(0.7)
  a$batch <- if (by) 'run' else data$run
  if (may(0.4)) { by <- TRUE; a$formula <- pick(list(~ age, ~ arm, ~ arm + age, ~ kind, ~ kind * age, '~ arm', ~ run)) [[1L]] }
  if (by) a$data <- data
  if (method == 'combat') {
    if (may(0.5)) a$norm <- pick(c('clr', 'log'))
    if (may(0.2)) a$pseudocount <- pick(c(0.5, 1))
    if (may()) a$parametric <- FALSE
    if (may()) a$mean_only <- TRUE
    if (may()) a$ref_batch <- pick(c('a', 'b', 'c'))
  }
  if (method == 'combat_seq') {
    if (may(0.5)) a$shrink <- TRUE
    if (may()) a$shrink_disp <- TRUE
    if (may()) a$n_shrink_features <- pick(1:4)
    if (may()) a$seed <- pick(1:9)
  }
  if (method == 'mmuphin') {
    if (may()) a$zero_inflation <- FALSE
    if (may()) a$pseudocount <- pick(c(0, 1, 0.1))
  }
  if (method %in% c('conqur', 'conqur_tune')) {
    a$taus <- pick(list(c(0.25, 0.5, 0.75), seq(0.05, 0.95, by = 0.1))) [[1L]]
    if (may()) a$seed <- pick(1:9)
    if (may()) a$libsize <- TRUE
    if (may()) a$ref_batch <- pick(c('a', 'b', 'c'))
    if (may()) a$logistic_lasso <- TRUE
    if (may()) a$interpolate <- TRUE
    if (may()) a$delta <- 0.2
  }
  if (method == 'conqur') {
    if (may(0.5)) a$quantile_type <- pick(c('lasso', 'composite'))
    if (may()) a$lambda_quantile <- '2p/logn'
    if (may(0.2)) a$simple_match <- TRUE
  }
  if (method == 'conqur_tune') {
    if (may()) a$logistic_lasso <- c(TRUE, FALSE)
    if (may()) a$quantile_type <- pick(c('standard', 'lasso'))
    a$prevalence <- pick(list(c(0, 0.5, 1), c(0.2, 0.9), c(0, 0.7, 0.8, 1))) [[1L]]
  }
  a
}
native_sweep(random_call, 2500)
native_sweep(function () random_call('conqur_tune'), 150)
