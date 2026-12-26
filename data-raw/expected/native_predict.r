# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What predict() of each kind of model gave while it was R code, before its
# methods became calls of the core's `.predict` (plans/core_call.md, "Family
# B11, as built"): 24 small models, and 700 random calls of them with new samples in every
# form of table, each with its result or its error, warnings and messages. Written to
# tests/full/expected/native_predict.rds, which tests/full/build/test-native_predict.r
# holds predict() to.
#
#   Rscript data-raw/expected/native_predict.r
#
# from the package root, with an installed mieco of commit ec518bdb or before.

library(mieco)
if (any(grepl('native_predict', deparse(body(mieco:::predict_mieco_splsda))))) stop('predict() is a call of the core already.')
source('tests/full/helper.r')

set.seed(1); n <- 40; g <- rep(c('b','a','c','a'), 10)
X <- matrix(rnbinom(n*15, mu = 20, size = 1), n, dimnames = list(paste0('s',1:n), paste0('f',1:15))); X[,1:3] <- X[,1:3] + 30*(g=='a'); X[,4:6] <- X[,4:6] + 25*(g=='b')
two <- ifelse(g=='a','x','y'); D <- data.frame(age = rnorm(n), sex = rep(c('m','f'), 20), site=rep(c('p','q','r','q'),10), stringsAsFactors=FALSE); y <- X[,1]/10 + D$age + rnorm(n)
f <- list(); add <- function(nm, fit, ...) f[[nm]] <<- list(fit = suppressWarnings(suppressMessages(fit)), X = X, ...)
add('rf_class', random_forest(X, g, n_trees=20L)); add('rf_num', random_forest(X, y, n_trees=20L, norm='none')); add('rf_clr', random_forest(X, two, n_trees=20L, norm='clr')); add('rf_nokeep', random_forest(X, two, n_trees=5L, keep_forest=FALSE))
add('splsda_1', splsda(X, g, n_features=5, n_axes=2, norm='clr')); add('splsda_2', splsda(X, two, n_features=c(3,9), n_axes=2, scale=FALSE, norm='percent')); add('splsda_3', splsda(unname(X), g, n_axes=1, n_features = 4, norm = 'log')); add('splsda_tmm', splsda(X, two, norm='tmm'))
Bl <- list(a = X[,1:8], b = X[,9:15], c = X[,3:12])
f$diablo_1 <- list(fit = diablo(Bl, g, n_axes=2, n_features=4, norm='clr'), X = X, X_list = Bl); f$diablo_2 <- list(fit = diablo(Bl[1:2], two, n_axes=1, scale=c(TRUE,FALSE)), X = X, X_list = Bl[1:2])
add('coda_bin', coda_lasso(X, two, n_lambdas=20L)); add('coda_num', coda_lasso(X, y, n_lambdas=20L)); add('coda_given', coda_lasso(X, y, D, given='age', n_lambdas=20L), data=D, cols='age'); add('coda_formula', coda_lasso(X, two, D, given=~age+sex, n_lambdas=20L), data=D, cols=c('age','sex')); add('coda_pc0', coda_lasso(X+1, y, n_lambdas=20L)) ; add('coda_dot', coda_lasso(X, y, D, given = ~ ., n_lambdas=20L), data=D, cols=names(D)); add('coda_poly', coda_lasso(X, y, D, given = ~ poly(age,2) + site, n_lambdas=20L), data=D, cols=names(D))
add('pair', coda_lasso_pairwise(X[,1:8], two, n_lambdas=10L)); f$pair$X <- X[,1:8]; add('pair_given', coda_lasso_pairwise(X[,1:8], y, D, given=c('sex','site'), n_lambdas=10L), data=D, cols=c('sex','site'))
add('en_bin', elastic_net(X, two, n_lambdas=20L)); add('en_num', elastic_net(X, y, norm='percent', n_lambdas=20L)); add('en_clr', elastic_net(X, y, D, given=~sex, norm='clr', l1_ratio=.5, n_lambdas=20L), data=D, cols='sex'); add('en_none', elastic_net(X+1, two, norm='log', pseudocount=1, n_lambdas=20L)); add('en_nonames', elastic_net(unname(X), y, norm='hellinger', n_lambdas=20L))

fits  <- f
pick  <- function (x, n = 1L, ...) x[sample.int(length(x), n, ...)]
maybe <- function (p) runif(1) < p
cases <- lapply(seq_len(700), function (i) {
  set.seed(5000 + i)
  m <- pick(names(fits)); e <- fits[[m]]; X <- e$X; n <- nrow(X)
  mk <- function (X) { k <- pick(1:9); Y <- X[sample.int(n, k, replace = TRUE), , drop = FALSE]; Y[] <- pmax(0, Y + rpois(length(Y), 2)); rownames(Y) <- if (maybe(.8)) paste0('n', seq_len(k)); 
     if (maybe(.3)) Y <- Y[, sample.int(ncol(Y)), drop=FALSE]; if (maybe(.2) && ncol(Y) > 2) Y <- Y[, -1, drop=FALSE]; if (maybe(.2)) Y <- cbind(Y, zzz = 5); if (maybe(.1)) colnames(Y) <- NULL; if (maybe(.05)) Y[1] <- NA; if (maybe(.05)) Y[2] <- 0
     if (maybe(.05)) colnames(Y)[pmin(2,ncol(Y))] <- colnames(Y)[1]
     Y }
  form <- function (Y, args) { if (maybe(.2)) { args$margin <- 2L; Y <- t(Y) }; if (!anyNA(Y) && maybe(.15)) Y <- Matrix::Matrix(Y, sparse=TRUE) else if (maybe(.1)) Y <- slam::as.simple_triplet_matrix(Y) else if (maybe(.05)) Y <- as.data.frame(Y); args$counts <- Y; args }
  args <- list(e$fit)
  if (startsWith(m, 'diablo')) {
    k <- pick(1:9); idx <- sample.int(n, k, replace=TRUE); Y <- lapply(e$X_list, function (X) { Y <- X[idx, , drop=FALSE] + matrix(rpois(k*ncol(X), 2), k); rownames(Y) <- paste0('n', seq_len(k)); if (maybe(.2)) Y <- Y[, -1, drop=FALSE]; if (maybe(.2)) Y <- Y[sample.int(k), , drop=FALSE]; if (maybe(.1)) rownames(Y) <- NULL;  if (maybe(.05)) Y <- Y[-1, , drop=FALSE]; if (maybe(.03)) colnames(Y) <- NULL; Y })
    if (maybe(.2)) Y <- Y[sample.int(length(Y), length(Y)-1L)] else if (maybe(.3)) Y <- rev(Y); if (maybe(.05)) names(Y)[1] <- 'other'
    args$counts <- Y; if (maybe(.2)) { args$counts <- lapply(Y, t); args$margin <- 2L }
    if (maybe(.5)) args$type <- pick(c('class','blocks','scores','dummy','x')); if (maybe(.5)) args$prediction <- pick(c('max','cen','mahalanobis')); if (maybe(.4)) args$vote <- pick(c('w','majority')); if (maybe(.3)) args$n_axes <- pick(c(1L,2L,9L))
  } else {
    args <- form(mk(X), args)
    if (m %in% c('rf_class','rf_num','rf_clr','rf_nokeep')) { if (maybe(.5)) args$type <- pick(c('class','prob','p','z')) }
    else if (startsWith(m, 'splsda')) { if (maybe(.6)) args$type <- pick(c('class','scores','dummy','SC')); if (maybe(.5)) args$prediction <- pick(c('max','centroids','mahalanobis')); if (maybe(.3)) args$n_axes <- pick(c(1L,2L,9L)) }
    else { if (maybe(.5)) args$type <- pick(c('link','response','r','z')); if (!is.null(e$data) && maybe(.9)) { nn <- if (identical(args$margin,2L)) ncol(args$counts) else nrow(args$counts); D <- e$data[sample.int(nrow(e$data), nn, replace=TRUE), , drop=FALSE]; rownames(D) <- NULL; if (maybe(.5)) args$data <- D else args$given <- D[, e$cols, drop=FALSE]; if (maybe(.05)) args$data <- D[-1,,drop=FALSE] } }
  }
  if (maybe(.02)) args$counts <- NULL
  list(model = m, args = args[-1L], outcome = unclass(call_outcome(do.call(predict, args, quote = TRUE))))
})
saveRDS(list(fits = lapply(fits, `[[`, 'fit'), cases = cases), 'tests/full/expected/native_predict.rds', version = 2, compress = 'xz')
