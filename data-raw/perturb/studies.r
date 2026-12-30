# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The studies of the perturbation survey, for study.r and missing.r, once mieco is loaded:
# `STUDIES`, by name, what each does to the example study; and study_calls(), one call of
# every native function (data-raw/bindings/calls.py) on one of them. From the root of the
# repository; it needs python3 and jsonlite.

json <- jsonlite::fromJSON(paste(system2('python3', 'data-raw/perturb/calls.py', stdout = TRUE), collapse = ''), simplifyDataFrame = FALSE, simplifyMatrix = FALSE)

read <- function (f) utils::read.delim(file.path('galaxy/test-data', f), row.names = 1L, check.names = FALSE, stringsAsFactors = FALSE)
base <- list(counts = t(as.matrix(read('counts.tsv'))), data = read('metadata.tsv'), tree = read_tree('galaxy/test-data/tree.nwk'))
taxa <- read('taxonomy.tsv')
base$data$source[!nzchar(base$data$source)] <- NA

# A study like the example: other subjects and features, other counts.
random_study <- function (s, seed, n_subjects = 12L, n_features = 30L, noise = 0.6) {
  set.seed(seed)
  who <- sort(sample(unique(s$data$subject), n_subjects))
  s$data   <- s$data[s$data$subject %in% who, ]
  s$counts <- s$counts[rownames(s$data), sort(sample(ncol(s$counts), n_features)), drop = FALSE]
  s$counts[] <- as.integer(stats::rpois(length(s$counts), s$counts * exp(stats::rnorm(length(s$counts), 0, noise))))
  for (nm in c('ph', 'dna')) s$data[[nm]] <- round(s$data[[nm]] * exp(stats::rnorm(nrow(s$data), 0, 0.1)), 3)
  s$data$age <- s$data$age + sample(0:9, nrow(s$data), TRUE)
  s
}
columns <- function (s, ...) { v <- list(...); s$data[names(v)] <- v; s }
n <- nrow(base$data)

STUDIES <- list(
  example  = function (s) s,
  random1  = function (s) random_study(s, 1),
  random2  = function (s) random_study(s, 2, noise = 1.5),
  random3  = function (s) random_study(s, 3, 8L, 20L),
  random4  = function (s) random_study(s, 4, 10L, 12L, 1),
  random5  = function (s) random_study(s, 5, 12L, 30L, 0.2),
  random6  = function (s) random_study(s, 6, 9L, 25L, 2),
  # Features that are the same, are in proportion, or never change; samples likewise.
  twins    = function (s) { s$counts[, 11:20] <- s$counts[, 1:10]; s },
  multiple = function (s) { s$counts[, 11:20] <- 2L * s$counts[, 1:10]; s$counts[, 21:25] <- 3L * s$counts[, 1:5]; s },
  constant = function (s) { s$counts[, c(2, 9)] <- 7L; s$counts[, c(5, 14)] <- 0L; s },
  samples  = function (s) { s$counts[seq(2L, n, 2L), ] <- s$counts[seq(1L, n, 2L), ]; s },
  deeper   = function (s) { s$counts[seq(2L, n, 2L), ] <- 3L * s$counts[seq(1L, n, 2L), ]; s },
  flat     = function (s) { s$counts[] <- 5L; s },
  # Each sample is the last one moved on by a feature, round and round: tied eigenvalues.
  turned   = function (s) { p <- ncol(s$counts); s$counts <- s$counts[seq_len(p), ]; s$data <- s$data[seq_len(p), ]; v <- c(90L, 41L, 17L, 6L, 2L, rep(0L, p - 8L), 3L, 11L, 38L); s$counts[] <- v[(col(s$counts) - row(s$counts)) %% p + 1L]; s },
  # Few different numbers, and so ties; tiny and huge ones.
  few      = function (s) { s$counts[] <- pmin(s$counts %/% 20L, 2L); s },
  present  = function (s) { s$counts[] <- as.integer(s$counts > 60L); s },
  small    = function (s) { s$counts <- s$counts * 1e-12; s },
  large    = function (s) { s$counts <- s$counts * 1000; s },
  # Missing values, of both kinds, each before the other.
  missing  = function (s) { storage.mode(s$counts) <- 'double'; s$counts[cbind(c(2, 2, 7, 8), c(3, 4, 3, 6))] <- c(NA, NaN, NaN, NA); s$data$ph[c(3, 9)] <- c(NA, NaN); s },
  missing2 = function (s) { storage.mode(s$counts) <- 'double'; s$counts[cbind(c(2, 2, 7, 8), c(3, 4, 3, 6))] <- c(NaN, NA, NA, NaN); s$data$ph[c(3, 9)] <- c(NaN, NA); s },
  # (Most samples and features with one or the other.)
  missing3 = function (s) { storage.mode(s$counts) <- 'double'; k <- seq(1L, length(s$counts), 41L); s$counts[k] <- rep_len(c(NA, NaN, NaN, NA, NA), length(k)); s$data$age[c(4, 11, 20)] <- c(NaN, NA, NaN); s },
  # Samples and features with nothing; features in one group only.
  empty    = function (s) { s$counts[c(4, 20), ] <- 0L; s$counts[, 8] <- 0L; s },
  separate = function (s) { s$counts[s$data$diet == 'control', c(1, 6, 12)] <- 0L; s$counts[s$data$diet != 'control', c(3, 9, 15)] <- 0L; s },
  # Designs whose columns say the same, groups of one, one group in all but one, ties.
  aliased  = function (s) { k <- as.numeric(factor(s$data$diet)); columns(s, run = paste0('r', k), ph = 6 + k, age = 30 + 10 * k, day = 7 * k, site = paste('clinic', k), dna = 2 * k) },
  constvar = function (s) columns(s, ph = 7, age = 40, dna = 3),
  nearly   = function (s) { k <- as.numeric(factor(s$data$diet)); columns(s, ph = 6 + k + 1e-9 * (seq_len(n) %% 5), age = 30 + 10 * k + 1e-7 * (seq_len(n) %% 7)) },
  single   = function (s) columns(s, diet = replace(rep(s$data$diet[[2L]], n), 1L, 'other'), run = replace(rep('r1', n), 2L, 'r2'), visit = replace(s$data$visit, seq_len(n - 2L), 'first')),
  tiny     = function (s) { k <- c(1:2, 19:20, 35:36); s$counts <- s$counts[k, ]; s$data <- s$data[k, ]; s },
  tied     = function (s) columns(s, ph = round(s$data$ph), age = 10 * round(s$data$age / 10), dna = round(s$data$dna)),
  # Extremes of the arguments that take them: see `extremes` below.
  pseudo_tiny = function (s) s, pseudo_huge = function (s) s, tol_loose = function (s) s, tol_tight = function (s) s, iters_few = function (s) s )
extremes <- list(pseudo_tiny = list(pseudocount = 1e-290), pseudo_huge = list(pseudocount = 1e12), tol_loose = list(tol = 1e-2), tol_tight = list(tol = 1e-15), iters_few = list(max_iters = 3L))

# The calls on `study`: list(all = the arguments by function, lost = the functions whose input
# can't be made of it). `fns`: only these functions; `change`: a change of the study made last.
study_calls <- function (study, fns = NULL, change = identity) {
  # (random7, random8, ...: as many as wanted, of 6 to 12 subjects and 10 to 30 features.)
  if (is.null(STUDIES[[study]])) {
    k <- as.integer(sub('^random', '', study))
    STUDIES[[study]] <- function (s) random_study(s, k, 6L + k %% 7L, 10L + (k * 7L) %% 21L, c(0.2, 0.5, 1, 1.5, 2)[[1L + k %% 5L]])
  }
  s     <- change(STUDIES[[study]](base))
  rows  <- rownames(s$counts)
  s$tree <- if (ncol(s$counts) < ncol(base$counts)) prune_tree(base$tree, colnames(s$counts)) else base$tree
  more  <- extremes[[study]]

  # A call's arguments; results that it takes are made by the plain package.
  made  <- new.env()
  value <- function (v) {
    if (is.list(v) && !is.null(v$of)) {
      if (v$of %in% c('counts', 'data', 'tree')) return (s[[v$of]])
      if (!exists(v$of, made, inherits = FALSE)) {
        m <- json$made[[v$of]]
        made[[v$of]] <- tryCatch(suppressWarnings(suppressMessages(do.call(m$fn, args_of(m$fn, m$args), quote = TRUE))), error = function (e) NULL)
      }
      return (made[[v$of]])
    }
    if (is.list(v) && !is.null(v$tables)) return (lapply(v$tables, value))
    if (is.list(v)) unlist(v) else v
  }
  args_of <- function (fn, args) {
    args <- lapply(args, value)
    if (any(vapply(args, is.null, NA))) return (NULL)   # (What it takes can't be made of this study.)
    # (Its taxonomy goes with the table, to the one that reads it.)
    if (fn %in% c('count_rollup', 'lefse')) args$counts <- moxi_object(args$counts, s$data, taxa[colnames(args$counts), ])
    args
  }
  if (is.null(fns)) fns <- names(json$calls)
  if (!is.null(more)) fns <- fns[vapply(fns, function (f) names(more) %in% json$params[[f]], NA)]
  all  <- lapply(stats::setNames(nm = fns), function (fn) { a <- args_of(fn, json$calls[[fn]]); if (!is.null(a)) c(a[setdiff(names(a), names(more))], more) })
  lost <- fns[vapply(all, is.null, NA)]
  all  <- all[!vapply(all, is.null, NA)]
  list(all = all, lost = lost)
}
