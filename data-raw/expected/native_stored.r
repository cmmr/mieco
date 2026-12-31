# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# What the R functions of a family gave before they became calls of the native ones
# (plans/core_call.md, "R functions as calls of the native ones"): their outcomes
# (call_outcome(), native_digest(), tests/full/helper.r) in every case that the
# parity tests of the build tier have for them, in the first ones of the validation
# tier, and in those of `more` below: what the parity tests could not have, as the
# core left it to R (values that are times). Written to
# tests/full/expected/native_<family>.rds, which test-native_stored.r holds the
# functions to from then on (native_stored_differ()).
#
# Run it once, BEFORE the functions' R code goes, with that code installed:
#
#   Rscript data-raw/expected/native_stored.r <n> <m> <family> [function ...]
#
# from the package root: <family> as in test-native_<family>.r, the parity tests
# that have the cases, in both tiers; of each function, the first <n> cases of the
# build tier and the first <m> of the validation tier whose arguments are small. (The
# chosen cases cost some 10 bytes each. Random tables don't compress: thousands of random
# calls are compared once, by MIECO_STORED and MIECO_STORED_BIG below, with none kept but
# for alpha_clme(), which has no others.) Without functions, all that
# the tests call and that are not calls of the native ones yet. (Those cases
# then leave the test files.) So far:
#
#   at 5cc6ebf:  lm, for alpha_lm and backward_select, with n = Inf, m = 300
#   at ee46c41:  the others, n = Inf, m = 0 (alpha_clme(): 60)
#   later, all with n = Inf, m = 0 (plans/core_remaining.md):
#     00217934 space, 0b63ff17 partition, 284ed944 subjects, f2865def composition, 73525041 sensitivity,
#     d596b61a reread (alpha_table(), da_table(), split_level(); of methods_text(): methods_text.r),
#     92c9aad6 drawn (the five that draw what they make of a table: the outcome is value_of()'s, which has the
#     figure too; without the cases that differ on purpose, which plans/core_plots.md lists),
#     f367c0b9 match (the ten match_*(): the outcome is value_of()'s, the method's id; without the cases that
#     differ on purpose, which plans/core_remaining.md lists)
#
# To see what the R code gave in a case, install that commit in a library of its
# own and run the case there.
#
# A file is list(pool, names, fns, fn, args, named, value, said, heard): `pool` has every
# distinct argument once; case i is fns[fn[i]] with the arguments pool[args[[i]]],
# called names[[named[i]]]; value[, i] and said[[heard[i]]] are its native_digest().

library(mieco)
arg    <- commandArgs(TRUE)
most   <- c(build = as.numeric(arg[[1L]]), validation = as.numeric(arg[[2L]]), more = Inf)
family <- arg[[3L]]
file   <- paste0('test-native_', family, '.r')
fns    <- arg[-(1:3)]
big    <- as.numeric(Sys.getenv('MIECO_STORED_BIG', '2000'))   # (Bytes of a random case's arguments.)
root   <- normalizePath('.')
into   <- Sys.getenv('MIECO_STORED', file.path(root, 'tests', 'full', 'expected'))   # (Elsewhere, for a larger set to compare with once.)

attach(loadNamespace('mieco'), name = 'all_mieco')
rm(list = '.__NAMESPACE__.', envir = as.environment('all_mieco'))
source(file.path(root, 'tests', 'full', 'helper.r'))
library(tinytest)
code <- function (txt) stats::as.formula(txt, env = globalenv())

# The cases that the parity tests lack, by function.
n    <- 24L
meta <- data.frame(
  row.names = sprintf('S%02d', seq_len(n)), g = rep(c('b', 'a', 'c'), n / 3), age = 20 + (seq_len(n) * 31) %% 41, s = rep(c('gut', 'skin'), c(14, 10)),
  t = as.POSIXct('2024-02-28 09:30:00', tz = 'UTC') + rep(c(86400, 0, 3600), each = 8), stringsAsFactors = FALSE )
meta$gap <- replace(meta$t, c(2, 9), NA)
Y    <- cbind(shannon = 2 + ((seq_len(n) * 13) %% 97) / 97 + (meta$g == 'a') / 2 + rep(c(0, 0.6, -0.4), each = 8), observed = 10 + (seq_len(n) * 29) %% 37)
rownames(Y) <- rownames(meta)
more <- list(
  alpha_lm = lapply(list(
    list(split = 't', formula = '~ g'), list(split = 'gap', formula = '~ g'), list(split = meta$t, formula = '~ g'), list(split = 't', groups = 'g', pairwise = TRUE), list(split = 't', formula = '~ g', split_adjust = 'level'),
    list(groups = 't'), list(groups = 'gap'), list(groups = meta$t), list(formula = '~ g + t'), list(formula = '~ g * t', term = 'g'), list(formula = '~ g + (1 | t)'), list(formula = '~ g + (1 | gap)'),
    list(formula = '~ g + (age | t)'), list(formula = '~ g + (1 | t)', by = 'random'), list(formula = '~ t + (1 | t)'), list(formula = '~ g + (1 | t)', split = 's'), list(formula = '~ g + (1 | t)', pairwise = TRUE, term = 'g') ), function (a) c(list('alpha_lm', x = Y, data = meta), a)),
  backward_select = lapply(list(
    list(formula = '~ g + age + (1 | t)'), list(formula = '~ g + age + (1 | gap)'), list(formula = '~ g + age + (age | t)', alpha_random = 1), list(formula = '~ g + t'), list(formula = '~ t + age + (1 | t)', alpha_random = 1) ),
    function (a) c(list('backward_select', x = Y, data = meta), a)) )
# (A formula as `x`, with `split`: whatever its left side comes to.)
left <- code(paste0('c(', paste(round(Y[, 1L], 3), collapse = ', '), ') ~ g'))
more$alpha_lm <- c(more$alpha_lm, lapply(list(list(split = 's'), list(split = 's', data = meta), list(split = 'g', data = meta), list(split = 's', data = meta, formula = '~ g'), list(data = meta)),
                                         function (a) c(list('alpha_lm', x = left), a)))
thin <- function (fn) any(grepl('native_fn|native_run|native_call', deparse(body(get(fn)))))
if (any(vapply(fns, thin, NA))) stop(paste(fns[vapply(fns, thin, NA)], collapse = ', '), ': calls of the native functions already.')

kept <- list()
seen <- list()
note <- function (case, tier) {
  fn <- case[[1L]]
  if (length(fns)) { if (!fn %in% fns) return (invisible()) }
  else if (!fn %in% native_functions() || thin(fn)) return (invisible())
  # (Random tables don't compress: of the validation tier's cases, the small ones.)
  if (tier == 'validation' && sum(lengths(lapply(case[-1L], serialize, connection = NULL, ascii = FALSE, version = 2L))) > big) return (invisible())
  n <- seen[[tier]][fn]
  if (is.null(n) || is.na(n)) n <- 0
  if (n >= most[[tier]]) return (invisible())
  if (is.null(seen[[tier]])) seen[[tier]] <<- numeric(0)
  seen[[tier]][fn] <<- n + 1
  args <- case[-1L]
  # (The global environment, not the test file's, which would be stored whole.
  # With the variables of a formula's left side, which the functions look up in it.)
  args <- lapply(args, function (a) {
    if (!inherits(a, 'formula')) return (a)
    from <- environment(a)
    environment(a) <- if (length(a) == 3L) new.env(parent = globalenv()) else globalenv()
    if (length(a) == 3L && is.environment(from)) for (v in all.vars(a[[2L]])) if (exists(v, envir = from)) assign(v, get(v, envir = from), envir = environment(a))
    a
  })
  # (A file of the session's own isn't there the next time.)
  if (any(vapply(args, function (a) is.character(a) && any(startsWith(a, tempdir()), na.rm = TRUE), NA))) return (invisible())
  kept[[length(kept) + 1L]] <<- list(fn = fn, args = args, out = native_digest(call_outcome(value_of(fn, args))))
}

for (tier in c('build', 'validation')) {
  path <- file.path(root, 'tests', 'full', tier)
  if (!file.exists(file.path(path, file))) next
  env <- new.env(parent = globalenv())
  native_agrees <- local({ t <- tier; function (fn, args) { note(c(list(fn), args), t); TRUE } })
  native_differ <- local({ t <- tier; function (cases) { for (case in cases) note(case, t); character(0) } })
  setwd(path)
  suppressWarnings(suppressMessages(source(file, local = env)))
}
for (fn in intersect(fns, names(more))) for (case in more[[fn]]) note(case, 'more')

pool  <- list()
hash  <- character(0)
place <- function (a) {
  f <- tempfile(); on.exit(unlink(f))
  saveRDS(a, f, compress = FALSE)
  h  <- unname(tools::md5sum(f))
  at <- match(h, hash)
  if (is.na(at)) { hash <<- c(hash, h); pool[length(hash)] <<- list(a); at <- length(hash) }
  at
}
args  <- lapply(kept, function (k) unname(vapply(k$args, place, 1L)))
call  <- vapply(seq_along(kept), function (i) paste(kept[[i]]$fn, paste(names(kept[[i]]$args), args[[i]], collapse = ' ')), '')
kept  <- kept[!duplicated(call)]   # (The same call twice is one case.)
args  <- args[!duplicated(call)]
fn    <- vapply(kept, `[[`, '', 'fn')
nms   <- lapply(kept, function (k) names(k$args) %||% rep('', length(k$args)))
said  <- lapply(kept, function (k) k$out$said)
ref   <- list(pool = pool, names = unique(nms), fns = unique(fn), fn = match(fn, unique(fn)), args = args, named = match(nms, unique(nms)),
              value = vapply(kept, function (k) k$out$value, numeric(4)), said = unique(said))
ref$heard <- vapply(said, function (s) { for (i in seq_along(ref$said)) if (identical(s, ref$said[[i]])) return (i) }, 1L)
out <- file.path(into, paste0('native_', family, '.rds'))
saveRDS(ref, out, compress = if (is.finite(big)) 'xz' else 'gzip', version = 2L)
cat(sprintf('%s: %d functions, %d cases (%d with a result), %d bytes (%d of them arguments)\n', out, length(ref$fns), length(kept), sum(!is.na(ref$value[1L, ])), file.size(out),
            { f <- tempfile(); saveRDS(pool, f, compress = 'xz', version = 2L); file.size(f) }))
if (nzchar(Sys.getenv('MIECO_STORED_SAY'))) print(table(fn))
