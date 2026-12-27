# tests/full/expected/deseq2_filter.rds: how DESeq2 chooses the threshold of
# independent filtering where that choice is not plain: the numbers of
# rejections at the 50 thetas are 0 at some of them, or none of them comes
# within the root mean square residual of the peak of the lowess() fit.
# results() takes the p-values that are in the object and the filter
# statistic that is given (`filter =`), so made-up ones can be put to it;
# only what it answers is used (it is LGPL).
#
# In two steps, as mieco and DESeq2 may be in libraries of two R versions:
#
#   Rscript data-raw/expected/deseq2_filter.r make <a file>   # with mieco
#   Rscript data-raw/expected/deseq2_filter.r ask <the file>  # with DESeq2 (1.50.2 was used)

arg <- commandArgs(TRUE)
D   <- 400L

if (arg[[1]] == 'make') {

  library(mieco)
  attach(loadNamespace('mieco'), name = 'all_mieco')   # (With what tests/full/kernels/README.md says.)
  for (k in list.files('tests/full/kernels', '[.]r$', full.names = TRUE)) source(k)
  set.seed(7)
  made  <- list()
  tally <- c(rms = 0, `0.9` = 0, `0.8` = 0, first = 0)
  while (any(tally < 5)) {
    # Few signals, in a band of the base means' ranks.
    m <- exp(rnorm(D))
    if (runif(1) < 0.5) m[sample(D, D * runif(1) * 0.5)] <- 0
    r <- rank(m, ties.method = 'random') / D
    lo <- runif(1, 0.3, 0.97)
    w <- which(r > lo & r < lo + runif(1, 0.01, 0.3))
    if (length(w) < 12) next
    w <- w[seq_len(sample(12:length(w), 1))]
    p <- runif(D) ^ runif(1, 0.1, 1)
    p[w] <- 10 ^ -runif(length(w), runif(1, 0.5, 2), runif(1, 2.1, 4))
    p <- signif(p, 4)
    m <- signif(m, 4)
    alpha <- c(0.1, 0.05, 0.01)[[sample(3, 1)]]

    f <- deseq2_step(2L, p, m, alpha, 'BH')
    n <- f$rejections
    if (max(n) <= 10) next
    y    <- mieco:::deseq2_lowess(f$thetas, n, 1 / 5)
    r2   <- (n - y) ^ 2
    peak <- max(y)
    first <- function (least) which(n > least)[1]
    by_rms <- first(peak - sqrt(mean(r2[n > 0])))
    kind <- if (!is.na(by_rms)) 'rms' else if (max(n) > 0.9 * peak) '0.9' else if (max(n) > 0.8 * peak) '0.8' else 'first'
    # Only what tells the rules apart.
    if (kind == 'rms' && identical(by_rms, first(peak - sqrt(mean(r2))))) next
    if (kind == '0.9' && first(0.9 * peak) == 1L || kind == '0.8' && first(0.8 * peak) == 1L) next
    if (tally[[kind]] >= 5) next
    tally[[kind]] <- tally[[kind]] + 1
    made[[length(made) + 1L]] <- list(kind = kind, p = p, m = m, alpha = alpha)
  }
  saveRDS(made, arg[[2]])

} else {

  suppressMessages(library(DESeq2))
  set.seed(1)
  dds <- DESeqDataSetFromMatrix(matrix(rnbinom(D * 6, mu = 100, size = 10), D), data.frame(g = factor(rep(1:2, each = 3))), ~ g)
  dds <- DESeq(dds, quiet = TRUE)
  own <- grep('WaldPvalue_g', names(mcols(dds)), value = TRUE)
  cases <- lapply(readRDS(arg[[2]]), function (x) {
    mcols(dds)[[own]] <- x$p
    r <- results(dds, filter = x$m, alpha = x$alpha, cooksCutoff = FALSE)
    c(x, list(theta = metadata(r)$filterTheta, threshold = unname(metadata(r)$filterThreshold), padj = r$padj))
  })
  saveRDS(list(cases = cases, versions = c(R = as.character(getRversion()), DESeq2 = as.character(packageVersion('DESeq2')))),
          file.path('tests', 'full', 'expected', 'deseq2_filter.rds'), version = 2, compress = 'xz')
}
