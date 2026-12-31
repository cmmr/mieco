# How each registered method's run time grows with the samples (n) and the
# features (p): the `cost` column of the method registries (tests/full/schema/method_info.r,
# plans/fn_schema.md Part B). Run by hand from the package root with mieco
# installed; writes data-raw/method_cost.csv.
#
# Each method runs on one thread at a base size, n = p = 100 doubled until a
# run takes 50 ms (at most n = p = 1600), then at twice the samples and at
# twice the features. The exponents are log2 of the time ratios (the
# fastest of three runs each), rounded to a half. Permutations and draws
# are held fixed: a method that takes them also grows linearly in them
# (`draws` in the registries, read from its formals).

library(mieco)

make_counts <- function (n, p, seed = 1) {
  set.seed(seed)
  mu <- exp(seq(1, 5, length.out = p))
  x  <- matrix(rpois(n * p, rep(mu, each = n) * rgamma(n * p, 2, 2)), n, p,
               dimnames = list(paste0('S', seq_len(n)), paste0('F', seq_len(p))))
  x[, 1] <- x[, 1] + 1L
  x
}

# A random binary tree over the features, with branch lengths.
make_tree <- function (tips, seed = 1) {
  set.seed(seed)
  nodes <- paste0(tips, ':', round(runif(length(tips), 0.1, 1), 3))
  while (length(nodes) > 1L) {
    i <- sample(length(nodes), 2L)
    joined <- paste0('(', nodes[i[1]], ',', nodes[i[2]], '):', round(runif(1, 0.1, 1), 3))
    nodes <- c(nodes[-i], joined)
  }
  read_tree(paste0(sub(':[0-9.]+$', '', nodes), ';'))
}

inputs <- function (n, p) {
  counts <- make_counts(n, p)
  meta   <- data.frame(row.names = rownames(counts),
                       grp = rep(c('a', 'b'), length.out = n),
                       x = seq(0, 1, length.out = n))
  cz <- counts; cz[cz < 2] <- 0L
  list(counts = counts, cz = cz, meta = meta, tree = make_tree(colnames(counts)),
       dm = bray(counts), adiv = cbind(shannon = shannon(counts), simpson = simpson(counts)))
}

call_for <- function (wrapper, row, d) {
  id <- row$id
  g  <- if (row$design == 'none') NULL else if (identical(row$groups, 'numeric')) 'x' else 'grp'
  tr <- if (isTRUE(row$tree)) list(tree = d$tree)
  switch(wrapper,
    alpha_div     = do.call(alpha_div, c(list(d$counts, id, cpus = 1L), tr)),
    beta_div      = do.call(beta_div,  c(list(d$counts, id, cpus = 1L), tr)),
    normalize     = normalize(d$counts, id, cpus = 1L),
    replace_zeros = replace_zeros(d$cz, id),
    batch_correct = batch_correct(d$counts, id, 'grp', data = d$meta, cpus = 1L),
    feature_assoc = feature_assoc(d$counts, id, cpus = 1L),
    dist_ord      = dist_ord(d$dm, id, g, d$meta, cpus = 1L),
    count_ord     = do.call(count_ord, c(list(d$counts, id, g, d$meta, cpus = 1L), tr)),
    dist_test     = dist_test(d$dm, id, if (id == 'mantel_partial') 'x' else g, d$meta,
                              given = if (id == 'mantel_partial') d$dm, permutations = 99, cpus = 1L),
    alpha_test    = alpha_test(d$adiv, id, if (is.null(g)) 'grp' else g, d$meta, cpus = 1L),
    da_test       = da_test(d$counts, id, 'grp', d$meta, cpus = 1L) )
}

time_one <- function (f) {
  t <- system.time(r <- tryCatch(suppressWarnings(f()), error = function (e) e))[['elapsed']]
  if (inherits(r, 'error')) return (NA_real_)
  if (t > 5) return (t)
  min(t, replicate(2L, system.time(suppressWarnings(f()))[['elapsed']]))
}

slope <- function (t1, t2) {
  if (anyNA(c(t1, t2)) || t1 <= 0) return (NA_real_)
  max(0, round(2 * log2(t2 / t1)) / 2)
}

data_cache <- list()
inputs_cached <- function (n, p) {
  key <- paste(n, p)
  if (is.null(data_cache[[key]])) data_cache[[key]] <<- inputs(n, p)
  data_cache[[key]]
}

out <- list()
for (w in list_wrappers()$wrapper) {
  rows <- list_methods(w)
  for (i in seq_len(nrow(rows))) {
    row <- rows[i, ]
    run <- function (n, p) time_one(function () call_for(w, row, inputs_cached(n, p)))
    # Mahalanobis distances need more samples than features.
    ratio <- if (row$id == 'mahalanobis_distance') 4 else 1
    n0 <- 100 * ratio; p0 <- 100
    t0 <- run(n0, p0)
    while (!is.na(t0) && t0 < 0.05 && p0 < 1600) { n0 <- 2 * n0; p0 <- 2 * p0; t0 <- run(n0, p0) }
    tn <- if (is.na(t0)) NA else run(2 * n0, p0)
    tp <- if (is.na(t0) || row$id == 'mahalanobis_distance') NA else run(n0, 2 * p0)
    out[[length(out) + 1L]] <- data.frame(
      wrapper = w, id = row$id, n = n0, p = p0, t = t0, t_2n = tn, t_2p = tp,
      exp_n = slope(t0, tn), exp_p = slope(t0, tp) )
    message(w, ' ', row$id, ': n = ', n0, ', p = ', p0, ', ', paste(signif(c(t0, tn, tp), 2), collapse = ' '))
  }
}

out <- do.call(rbind, out)
utils::write.csv(out, 'data-raw/method_cost.csv', row.names = FALSE)
