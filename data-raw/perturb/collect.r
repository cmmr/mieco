# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The survey's results as one table, a row for each function, and what moved, a row for
# each call and perturbation:
#
#   Rscript data-raw/perturb/collect.r <dir of the .rds files of stored.r, study.r, predict.r, figures.r>
#
# writes data-raw/perturb/survey.csv and moved.rds, after printing how the table differs
# from the one that was there. The kinds, the places in the code and the notes are of
# kinds.csv, which is written by hand. From the root of the repository.
#
# survey.csv:
#   calls         calls made of it
#   moved         of these, those with a number that moves by over 1e-9 of its vector's
#                 size, or that differ otherwise (below), under any perturbation that a
#                 platform could be: not `contract` and, but for NA and NaN, not `x87`
#   moved_near    those that moved under `near`, a good library's differences
#   worst, own    the largest move over its vector's size, and over the number itself
#   call, at      where: the call that has it, and the part of the result
#   said, shape, choice, gone, missing   calls with another error or warning; length, type,
#                 names or order; integer, logical value or text; number in place of none; NA
#                 in place of NaN
#   arith_moved, arith_worst   under `contract`: by last bits of the arithmetic itself,
#                 which differ on no platform now (but do between inputs that do)
#   state         clean (nothing above 1e-12), steady (nothing above 1e-9), moves
#   kind          see plans/perturbation.md: a letter or several, the first the gravest

dir   <- commandArgs(TRUE)[[1L]]
files <- list.files(dir, '[.]rds$', full.names = TRUE)
files <- files[!grepl('^figures', basename(files))]
res   <- lapply(files, readRDS)
moved <- do.call(rbind, lapply(res, function (r) if (!is.null(r$moved)) cbind(family = r$family, r$moved, stringsAsFactors = FALSE)))
moved$call <- ifelse(startsWith(moved$family, 'study:'), moved$family, paste0(moved$family, ':', moved$call))
moved$family <- NULL
n     <- unlist(lapply(res, function (r) stats::setNames(as.vector(r$calls), names(r$calls))))
n     <- tapply(n, names(n), sum)
low   <- do.call(rbind, lapply(res, function (r) { p <- setdiff(colnames(r$low), c('contract', 'x87')); data.frame(fn = rownames(r$low), low = apply(r$low[, p, drop = FALSE], 1L, max)) }))
low   <- tapply(low$low, low$fn, max)
has   <- function (d, what) length(unique(d$call[grepl(paste0('\\b(', what, ')\\b'), d$what)]))
over  <- function (d) d$move > 1e-9 | nzchar(d$what)
count <- function (d) length(unique(d$call))
# (Of the x87's build only which of NA and NaN: its other numbers are another arithmetic's.)
real  <- moved[!moved$variant %in% c('contract', 'x87') | moved$variant == 'x87' & grepl('missing', moved$what), ]
x87   <- real$variant == 'x87'
real[x87, c('move', 'own')] <- 0
real$what[x87] <- 'missing'
arith <- moved[moved$variant == 'contract', ]
rows  <- lapply(names(n), function (fn) {
  d <- real[real$fn == fn, ]
  a <- arith[arith$fn == fn, ]
  k <- if (nrow(d)) which.max(d$move) else NA
  data.frame(
    fn = fn, calls = n[[fn]], moved = count(d[over(d), ]), moved_near = count(d[over(d) & d$variant == 'near', ]),
    worst = signif(max(d$move, low[[fn]]), 2), own = signif(max(d$own, 0), 2), call = if (is.na(k)) '' else d$call[[k]], at = if (is.na(k)) '' else d$at[[k]],
    said = has(d, 'said'), shape = has(d, 'shape|order'), choice = has(d, 'choice'), gone = has(d, 'gone'), missing = has(d, 'missing'),
    arith_moved = count(a[over(a), ]), arith_worst = signif(max(a$move, 0), 2),
    state = if (any(over(d))) 'moves' else if (max(d$move, 0) > 1e-12) 'steady' else 'clean', stringsAsFactors = FALSE)
})
table <- do.call(rbind, rows)
kinds <- utils::read.csv('data-raw/perturb/kinds.csv', stringsAsFactors = FALSE)
m     <- match(table$fn, kinds$fn)
table[c('kind', 'place', 'note')] <- lapply(kinds[c('kind', 'place', 'note')], function (v) ifelse(is.na(m) | table$state != 'moves', '', v[m]))
table <- table[order(match(table$state, c('moves', 'steady', 'clean')), -table$worst, table$fn), ]

file <- 'data-raw/perturb/survey.csv'
if (file.exists(file)) {
  was <- utils::read.csv(file, stringsAsFactors = FALSE)
  k   <- match(table$fn, was$fn)
  for (i in which(!is.na(k))) if (was$state[[k[[i]]]] != table$state[[i]] || was$moved[[k[[i]]]] != table$moved[[i]])
    cat(sprintf('%-28s %s, %d of %d calls, worst %g; was %s, %d of %d, %g\n', table$fn[[i]], table$state[[i]], table$moved[[i]], table$calls[[i]], table$worst[[i]],
                was$state[[k[[i]]]], was$moved[[k[[i]]]], was$calls[[k[[i]]]], was$worst[[k[[i]]]]))
}
utils::write.csv(table, file, row.names = FALSE)
saveRDS(moved[over(moved) & moved$variant != 'x87' | grepl('missing', moved$what), ], 'data-raw/perturb/moved.rds', version = 2L, compress = 'xz')
cat(sum(table$calls), 'calls of', nrow(table), 'functions:', paste(table(factor(table$state, c('clean', 'steady', 'moves'))), c('clean', 'steady', 'that move'), collapse = ', '), '\n')
print(table(table$kind[table$state == 'moves']))
if (length(lost <- setdiff(table$fn[table$state == 'moves'], kinds$fn))) cat('Not in kinds.csv:', lost, '\n')

# The same for plans/perturbation.md, between its two marks.
plan  <- 'plans/perturbation.md'
lines <- readLines(plan, encoding = 'UTF-8')
at    <- match(c('<!-- BEGIN survey -->', '<!-- END survey -->'), lines)
cell  <- function (x) gsub('|', '\\|', x, fixed = TRUE)
m     <- table[table$state == 'moves', ]
said  <- vapply(seq_len(nrow(m)), function (i) { v <- unlist(m[i, c('said', 'shape', 'choice', 'gone', 'missing')]); paste(names(v)[v > 0], v[v > 0], collapse = ', ') }, '')
rows  <- sprintf('| `%s()` | %s | %d of %d | %d | %s | %s | %s | %s |', m$fn, m$kind, m$moved, m$calls, m$moved_near, format(m$worst, digits = 2, trim = TRUE, scientific = NA), said, cell(m$place), cell(m$note))
rows  <- ifelse(m$worst == 0, sub(' 0(e\\+00)? \\|', ' - |', rows), rows)
some  <- function (d) paste0('`', d$fn, '`', ifelse(d$arith_moved > 0, '*', ''), collapse = ', ')
text  <- c('| Function | Kind | Calls that move | Under `near` | Worst | Other than numbers (calls) | Where it is decided | What |', '|:--|:--|--:|--:|--:|:--|:--|:--|', rows, '',
           sprintf('**Steady** (%d): some number moves by more than 1e-12 of its vector\'s size, none by more than 1e-9:', sum(table$state == 'steady')), '', some(table[table$state == 'steady', ]), '',
           sprintf('**Clean** (%d): no number moves by more than 1e-12, and nothing else differs:', sum(table$state == 'clean')), '', some(table[table$state == 'clean', ]))
writeLines(c(lines[seq_len(at[[1L]])], '', text, '', lines[at[[2L]]:length(lines)]), plan, useBytes = TRUE)
