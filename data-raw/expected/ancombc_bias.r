# Writes tests/full/expected/ancombc_bias.rds: inputs and reference results
# for the `bias_counts` tests of test-ancombc.r, so that the tests need no
# reference package.
#
# Run from the package root:
#
#     python data-raw/expected/ancombc_bias.py   # scikit-bio's outputs
#     Rscript data-raw/expected/ancombc_bias.r   # folds them in, runs ANCOMBC
#
# or, for scikit-bio's results with exact M-steps (see ancombc_exact.py;
# without ANCOMBC), to tests/full/expected/ancombc_bias_exact.rds:
#
#     python data-raw/expected/ancombc_bias.py exact
#     Rscript data-raw/expected/ancombc_bias.r exact
#
# scikit-bio 0.7.4 (BSD-3, derived from ANCOMBC): ancombc2(aggregator =) on
# the ASV tables of data-raw/expected/ancombc_bias/, which estimates the
# biases and sampling fractions from the ASVs and fits their sums by genus.
# Every number in those files is a hexadecimal float, read back exactly.
#
# ANCOMBC (Bioconductor, Artistic-2.0): ancombc2(data = <ASVs>,
# aggregate_data = <another table of the same samples>), which does the
# same, with prv_cut = 0, lib_cut = 0, no structural zeros, and for some
# cases its pseudocount sensitivity analysis (pseudo_sens = TRUE,
# conservative = TRUE: 0.1, 0.5 and 1 added to both tables) and post-hoc
# tests. ANCOMBC 2.16.0 (Bioconductor 3.24, the newest release) declares
# R >= 4.5; this was run on R 4.3.3 with a copy whose DESCRIPTION's
# `Depends: R (>= 4.5.0)` was relaxed to 4.3.0, its code unchanged. Set
# ANCOMBC_LIB to the library holding it (and its dependencies).

exact <- identical(commandArgs(TRUE), 'exact')
dir   <- file.path('data-raw', 'expected', 'ancombc_bias')

# With `exact`: its own results, and the tables and cases of the others.
hex <- function (x) as.numeric(x)
csv <- function (f) {
  own <- file.path(paste0(dir, '_exact'), f)
  read.csv(if (exact && file.exists(own)) own else file.path(dir, f), colClasses = 'character')
}

cases   <- csv('cases.csv')
results <- csv('results.csv')
bias    <- csv('bias.csv')
sfs     <- csv('sf.csv')
dofs    <- csv('dof.csv')
pglob   <- csv('ph_global.csv')
ppairs  <- csv('ph_pairs.csv')
ptrend  <- csv('ph_trend.csv')

read_table <- function (nm) {
  m <- as.matrix(read.csv(
    file.path(dir, sprintf('table-%s.csv', nm)),
    header = FALSE, colClasses = 'character' ))
  m <- matrix(as.integer(m), nrow(m), ncol(m))
  dimnames(m) <- list(sprintf('S%02d', seq_len(nrow(m))), sprintf('A%03d', seq_len(ncol(m))))
  m
}

read_meta <- function (nm) {
  m <- read.csv(file.path(dir, sprintf('meta-%s.csv', nm)), colClasses = 'character')
  for (v in names(m)) if (all(grepl('^-?0x', m[[v]]))) m[[v]] <- hex(m[[v]])
  rownames(m) <- sprintf('S%02d', seq_len(nrow(m)))
  m
}

# patsy's column names, as model.matrix() names them.
r_name <- function (x) {
  x <- gsub('([A-Za-z_][A-Za-z0-9_.]*)\\[T\\.([^]]*)\\]', '\\1\\2', x)
  x[x == 'Intercept'] <- '(Intercept)'
  x
}

# A long table (feature, covariate, value) as a features x covariates
# matrix, features and covariates in their order of appearance.
as_mat <- function (f, cov, v) {
  fl <- unique(f)
  cl <- unique(cov)
  m  <- matrix(NA_real_, length(fl), length(cl), dimnames = list(fl, r_name(cl)))
  m[cbind(match(f, fl), match(cov, cl))] <- v
  m
}


#--------------------------------------------------------
# The tables: ASVs, their genera, and the genus sums.
#--------------------------------------------------------
tables <- lapply(setNames(nm = unique(cases$table)), function (nm) {
  x <- read_table(nm)
  g <- csv(sprintf('genus-%s.csv', nm))$genus
  list(
    asv   = x,
    genus = g,
    sums  = t(rowsum(t(x), g, reorder = FALSE)),
    data  = read_meta(nm) )
})


#--------------------------------------------------------
# scikit-bio.
#--------------------------------------------------------
skbio_ref <- lapply(setNames(nm = cases$case), function (cs) {

  cr <- cases[cases$case == cs, ]
  r  <- results[results$case == cs, ]

  out <- list(
    table       = cr$table,
    formula     = cr$formula,
    groups      = if (nzchar(cr$grouping)) cr$grouping,
    pseudocount = hex(cr$pseudocount),
    log_fc      = as_mat(r$feature, r$covariate, hex(r$lfc)),
    se          = as_mat(r$feature, r$covariate, hex(r$se)),
    p_value     = as_mat(r$feature, r$covariate, hex(r$p)),
    p_adjusted  = as_mat(r$feature, r$covariate, hex(r$q)),
    reject      = as_mat(r$feature, r$covariate, r$signif == '1') == 1 )

  b <- bias[bias$case == cs, ]
  out$bias <- cbind(
    delta_em  = hex(b$delta_em),
    delta_wls = hex(b$delta_wls),
    var_delta = hex(b$var_delta) )
  rownames(out$bias) <- colnames(out$log_fc)
  out$n_iters <- setNames(as.integer(b$n_iter), colnames(out$log_fc))

  s <- sfs[sfs$case == cs, ]
  out$sample_fractions <- hex(s$theta)[order(as.integer(s$sample))]

  if (!is.null(out$groups)) {
    d <- dofs[dofs$case == cs, ]
    out$dof <- setNames(hex(d$dof), d$feature)
    g <- pglob[pglob$case == cs, ]
    out$global <- data.frame(
      feature = g$feature, w = hex(g$w), p = hex(g$p), q = hex(g$q),
      reject = g$signif == '1' )
    p <- ppairs[ppairs$case == cs, ]
    out$pairwise <- data.frame(
      feature = p$feature, comparison = p$comparison, log_fc = hex(p$lfc),
      se = hex(p$se), p = hex(p$p), q = hex(p$q), reject = p$signif == '1' )
    t <- ptrend[ptrend$case == cs, ]
    out$trend <- data.frame(feature = t$feature, w = hex(t$w))
  }
  out
})

if (exact) {
  saveRDS(skbio_ref, file.path('tests', 'full', 'expected', 'ancombc_bias_exact.rds'), version = 2, compress = 'xz')
  quit()
}


#--------------------------------------------------------
# ANCOMBC.
#--------------------------------------------------------
lib <- Sys.getenv('ANCOMBC_LIB')
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(ANCOMBC))
ancombc_version <- as.character(packageVersion('ANCOMBC'))

# Each case: the table the biases come from (all ASVs), the table tested
# (`counts`: the genus sums, or the ASVs in at least half the samples),
# and the settings.
prevalent <- function (x) x[, colMeans(x > 0) >= 0.5, drop = FALSE]
acases <- list(
  agg      = list(table = 'agg', counts = 'sums', formula = 'site + ph', groups = 'site',
                  pseudocount = 0, sensitivity = TRUE, posthoc = TRUE),
  agg_pc   = list(table = 'agg', counts = 'sums', formula = 'site + ph', groups = 'site',
                  pseudocount = 1, sensitivity = FALSE, posthoc = FALSE),
  sparse   = list(table = 'sparse', counts = 'sums', formula = 'trt + age', groups = NULL,
                  pseudocount = 0, sensitivity = TRUE, posthoc = FALSE),
  prevalent = list(table = 'agg', counts = 'prevalent', formula = 'site + ph', groups = 'site',
                  pseudocount = 0, sensitivity = TRUE, posthoc = TRUE) )

ancombc_ref <- lapply(acases, function (ac) {

  tb   <- tables[[ac$table]]
  x    <- tb$asv
  agg  <- if (ac$counts == 'sums') tb$sums else prevalent(x)
  meta <- tb$data
  meta$sample_id <- rownames(meta)
  grp  <- ac$groups
  post <- ac$posthoc
  k    <- if (post) nlevels(factor(meta[[grp]])) - 1L else 0L
  inc  <- if (post) { m <- diag(k); m[cbind(2:k, 1:(k - 1L))] <- -1; m }

  # ANCOMBC's %dorng%: the trend test's bootstraps. Only its
  # (deterministic) statistic is compared, so it gets 2 bootstraps.
  set.seed(1)
  res <- suppressWarnings(suppressMessages(ANCOMBC::ancombc2(
    data = x, aggregate_data = agg, taxa_are_rows = FALSE, meta_data = meta,
    fix_formula = ac$formula, p_adj_method = 'holm', pseudo = ac$pseudocount,
    pseudo_sens = ac$sensitivity, conservative = TRUE, prv_cut = 0,
    lib_cut = 0, s0_perc = 0.05, group = grp, struc_zero = FALSE,
    alpha = 0.05, n_cl = 1, verbose = FALSE,
    global = post, pairwise = post, dunnet = FALSE, trend = post,
    em_control = list(tol = 1e-5, max_iter = 100),
    mdfdr_control = list(fwer_ctrl_method = 'holm', B = 100),
    trend_control = if (post) list(
      contrast = list(inc, -inc), node = list(k, k), solver = 'ECOS', B = 2) )))

  rr  <- res$res
  get <- function (prefix) {
    cols <- grep(paste0('^', prefix, '_'), names(rr), value = TRUE)
    m    <- as.matrix(rr[cols])
    colnames(m) <- sub(paste0('^', prefix, '_'), '', cols)
    rownames(m) <- rr$taxon
    m
  }
  out <- list(
    table = ac$table, counts = agg, formula = ac$formula, groups = grp,
    pseudocount = ac$pseudocount, sensitivity = ac$sensitivity,
    log_fc = get('lfc'), se = get('se'), w = get('W'), p_value = get('p'),
    p_adjusted = get('q'), reject = get('diff'),
    sample_fractions = res$samp_frac )
  if (ac$sensitivity) {
    out$passed_ss     <- get('passed_ss')
    out$reject_robust <- get('diff_robust')
  }
  if (post) {
    out$global   <- res$res_global
    out$pairwise <- res$res_pair
    out$trend    <- res$res_trend[c('taxon', 'W', 'passed_ss')]
  }
  out
})


#--------------------------------------------------------
# How close ANCOMBC and scikit-bio are, where both ran.
#--------------------------------------------------------
for (cs in intersect(names(ancombc_ref), names(skbio_ref))) {
  a <- ancombc_ref[[cs]]
  s <- skbio_ref[[cs]]
  cv <- colnames(s$log_fc)
  cat(sprintf(
    '%-10s ANCOMBC vs scikit-bio: max |log_fc diff| %.1e, max rel se diff %.1e, reject differs %d\n',
    cs, max(abs(a$log_fc[rownames(s$log_fc), cv] - s$log_fc)),
    max(abs(a$se[rownames(s$se), cv] / s$se - 1)),
    sum(a$reject[rownames(s$reject), cv] != s$reject) ))
}

saveRDS(
  list(
    tables   = tables,
    skbio    = skbio_ref,
    ancombc  = ancombc_ref,
    versions = c(skbio = '0.7.4', ANCOMBC = ancombc_version) ),
  file.path('tests', 'full', 'expected', 'ancombc_bias.rds'),
  version = 2, compress = 'xz' )
