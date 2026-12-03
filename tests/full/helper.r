
counts <- structure(
  .Data = c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

counts_int <- structure(
  .Data = as.integer(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0)), 
  dim = 4:5, dimnames = list(LETTERS[1:4], paste0('OTU', 1:5)) )

big_mtx <- structure(
  .Data = rep(c(0,0,0,0,0,8,9,10,5,5,5,5,2,0,0,0,6,5,7,0), 26), 
  dim = c(104, 5), dimnames = list(paste0('S', 1:104), paste0('OTU', 1:5)) )

nz_counts <- counts + 1

counts_p    <- t(apply(counts,    1L, function (x) x / sum(x)))
nz_counts_p <- t(apply(nz_counts, 1L, function (x) x / sum(x)))

tree_str <- "((OTU4:0.676,(('OTU2':0.548,OTU3:0.629):0.25,OTU1:0.751):0.276):0.056,OTU5:0.432);"
tree     <- read_tree(tree_str)



# A result without its `.mieco` list (?mieco): to compare results made in
# different ways, whose titles and histories differ (such as an ordination
# of a distance matrix and of the same matrix as a plain matrix). The class
# stays.
no_mieco <- function (x) {
  procrustes <- is_mieco(x, 'test') && is_mieco(x$procrustes, 'ord')
  attr(x, '.mieco') <- NULL
  if (procrustes) x$procrustes <- no_mieco(x$procrustes)
  x
}


# For a test file comparing alpha diversity values with plain numbers:
# alpha_div(), alpha_div_rarefied() and every alpha metric function (in
# the calling file) give their values as plain named vectors, without the
# class mieco_alpha and its attributes (which test-alpha_values.r tests).
plain_alpha_metrics <- function (envir = parent.frame()) {
  ns  <- asNamespace('mieco')
  ids <- c(ns$METRICS$id[ns$METRICS$div == 'alpha'], 'alpha_div', 'alpha_div_rarefied')
  for (id in ids) {
    f <- get0(id, envir = ns, inherits = FALSE)
    if (!is.function(f)) next
    assign(id, local({
      fun <- f
      function (...) {
        v <- fun(...)
        if (is_mieco(v, 'alpha')) {
          a <- attributes(v)
          attributes(v) <- a[setdiff(names(a), c('class', 'method', '.mieco'))]
        }
        v
      }
    }), envir = envir)
  }
  invisible()
}
