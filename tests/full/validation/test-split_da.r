# `split` on every differential abundance method. The build tier's
# test-split_da.r has the contract.

ns <- asNamespace('mieco')
op <- options(mieco.plot_note = FALSE)

set.seed(31)
sizes <- c(big = 40, mid = 24, few = 12, lone = 1, plain = 14)
n     <- sum(sizes)
meta  <- data.frame(
  row.names = paste0('S', seq_len(n)), site = factor(rep(names(sizes), sizes), names(sizes)),
  diet = rep(c('b', 'a'), length.out = n), age = round(runif(n, 20, 70)), subj = rep(paste0('p', 1:50), each = 2, length.out = n),
  stringsAsFactors = FALSE )
meta$diet[meta$site == 'plain'] <- 'a'
D   <- 30
mu  <- exp(seq(6, 2, length.out = D))
cts <- matrix(rnbinom(n * D, mu = rep(mu, each = n), size = 2), n, D, dimnames = list(rownames(meta), paste0('F', 1:D)))
hot <- meta$diet == 'b' & meta$site %in% c('big', 'mid')
cts[hot, 1:6] <- cts[hot, 1:6] * 5L
cts[meta$site == 'mid', 20:22]  <- 0L
cts[meta$site == 'few', c(3, 30)] <- 0L

quiet <- function (e) suppressWarnings(suppressMessages(e))
bare  <- function (x) {
  attr(x, '.mieco')$history <- NULL
  for (a in c('formula', 'phi_formula')) if (!is.null(attr(x, a))) environment(attr(x, a)) <- globalenv()
  # A sensitivity analysis's fits are results too.
  s <- attr(x, 'sensitivity')
  if (!is.null(s)) { s$fits <- lapply(s$fits, bare); attr(x, 'sensitivity') <- s }
  x
}
more <- list(dirmult_ttest = list(n_draws = 16), dirmult_lm = list(n_draws = 32), maaslin3 = list(n_draws = 200),
             indicator_species = list(permutations = 99), lefse = list(n_bootstraps = 5))

grDevices::pdf(NULL, 9, 7)
for (id in list_da_tests('id')) {
  f <- function (x, m, ...) quiet(do.call(da_test, c(list(x, id, 'diet', m), more[[id]], list(...))))
  s <- f(cts, meta, split = 'site', cpus = 2)
  expect_identical(s, f(cts, meta, split = 'site', cpus = 4), info = id)
  spec <- ns$SPLIT_FNS[[id]]
  lt   <- as.data.frame(s, part = 'levels')
  expect_identical(lt$tested, c(TRUE, TRUE, TRUE, FALSE, FALSE), info = id)
  expect_identical(names(s)[c(1, ncol(s))], c('site', 'reason'), info = id)

  # Every level has a row for every feature.
  d   <- as.data.frame(s)
  per <- table(d$feature, d$site)
  expect_true(all(per == per[1]) && nrow(per) == D, info = id)
  gone <- d$reason %in% 'Absent: 0 in every sample of this level.'
  expect_identical(sort(unique(paste(d$site, d$feature)[gone])), sort(c(paste('mid', paste0('F', 20:22)), paste('few', c('F3', 'F30')))), info = id)
  if (!is.null(d$p_value)) expect_true(all(!is.na(d$reason[is.na(d$p_value)])), info = id)

  # Each level is the call on its samples, and the features they have.
  for (l in c('big', 'mid', 'few')) {
    k <- meta$site == l
    x <- cts[k, ]
    expect_identical(bare(split_level(s, l)), bare(f(x[, colSums(x) > 0], meta[k, ], cpus = 1)), info = paste(id, l))
  }

  # The families, for both scopes. (Decisions apart from `p_adjusted` are in
  # the build tier.)
  if (id == 'ancom') next
  s2  <- f(cts, meta, split = 'site', split_adjust = 'level', p_adjust = 'holm', cpus = 2)
  key <- if (length(spec$tables$tests)) paste(d$covariate) else rep('', nrow(d))
  p   <- ifelse(is.na(d$p_adjusted), NA, d$p_value)
  for (u in unique(key)) expect_equal(d$p_adjusted[key == u & !is.na(p)], p.adjust(p[key == u & !is.na(p)], 'BH'), info = paste(id, u))
  expect_true(all(is.na(d$p_adjusted[is.na(d$p_value)])), info = id)
  d2  <- as.data.frame(s2)
  own <- do.call(rbind, lapply(c('big', 'mid', 'few'), function (l) as.data.frame(split_level(s2, l))[c('p_adjusted', 'reject')]))
  expect_identical(d2$p_adjusted[!d2$reason %in% 'Absent: 0 in every sample of this level.' & d2$site %in% c('big', 'mid', 'few')], own$p_adjusted, info = id)
  expect_identical(d2$reject[!d2$reason %in% 'Absent: 0 in every sample of this level.' & d2$site %in% c('big', 'mid', 'few')], own$reject, info = id)
  expect_equal(d2$p_value, d$p_value, info = id)
  if (!id %in% c('fastancom', 'lefse', 'maaslin3', 'dirmult_ttest')) {
    al <- attr(s, 'alpha')
    expect_identical(d$reject[!is.na(d$p_adjusted)],
                     (if (id %in% names(ns$DA_REJECTS_BELOW)) d$p_adjusted < al else d$p_adjusted <= al)[!is.na(d$p_adjusted)], info = id)
  }

  for (p in attr(s, '.mieco')$plots) for (sz in list(c(9, 7), c(5, 4))) {
    grDevices::pdf(NULL, sz[1], sz[2])
    expect_identical(quiet(get(paste0('plot_', p))(s)), s, info = paste(id, p))
    grDevices::dev.off()
  }
  expect_true(any(grepl('Split by site', utils::capture.output(print(s)), fixed = TRUE)), info = id)
  expect_identical(names(da_table(s))[1], 'site', info = id)

  # The interaction that print() names runs, as it is written.
  say <- paste(utils::capture.output(ns$print_split_notes(s, 400)), collapse = ' ')
  cl  <- sub('[)]\\.$', ')', sub('^.*test the interaction: ', '', say))
  use <- meta$site %in% c('big', 'mid')
  got <- quiet(eval(str2lang(cl), list(counts = cts[use, ], data = droplevels(meta[use, ])), asNamespace('mieco')))
  expect_true(is_mieco(got, 'da') && any(grepl(':', got$covariate, fixed = TRUE)), info = paste(id, cl))
}
grDevices::dev.off()
options(op)
