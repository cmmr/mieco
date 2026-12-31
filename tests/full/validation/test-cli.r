# (Validation tier. The build tier's tests/full/build/test-cli.r has the rest.)

# Every function on the command line: its help; its probe (schema_probes.r)
# as a command, whose result file must hold what the call returns in R, value
# for value, from count tables with their samples in columns and in rows; and every plot of every kind of result, from a result file.

source('../schema_probes.r', local = TRUE)
source('../cli_probes.r', local = TRUE)

cli_dir <- tempfile('cli')
dir.create(cli_dir)
cli_old <- setwd(cli_dir)
fx      <- cli_fixtures()
fns     <- setdiff(schema_functions(), names(CLI_REASONS))


#------------------------------------------------------------------------------
# Help.
#------------------------------------------------------------------------------
for (fn in fns) {
  r <- cli_try(fn, '--help')
  expect_identical(r$status, 0L, info = fn)
  expect_identical(setdiff(sprintf('  --%s', names(cli_specs(fn))), sub('^(  --[^ ]+) .*$', '\\1', r$out)), character(0), info = fn)
  expect_true(max(nchar(r$out)) < 110L, info = fn)
}


#------------------------------------------------------------------------------
# Probes. (The functions that draw results have none: they are below.)
#------------------------------------------------------------------------------
routers <- paste0('plot_', setdiff(PLOT_NAMES, 'tree'))
expect_identical(setdiff(fns, c(names(SCHEMA_PROBES), routers)), character(0))
same <- function (cl, info, side = 'columns') {
  fn <- as.character(if (identical(cl[[1L]], quote(suppressWarnings))) cl[[2L]][[1L]] else cl[[1L]])
  cmd <- cli_command(fn, cl, fx, '.', side)
  # (Without a table of counts, there is one side.)
  if (side == 'rows' && !'--samples' %in% cmd) return (invisible())
  r  <- cli_try(cmd, '--result', 'out.moxi', if (cli_draws(fn)) c('--plot', 'f.pdf') else c('--out', 'out.tsv'))
  expect_identical(r$status, 0L, info = paste(c(info, r$said), collapse = ' '))
  if (r$status != 0L) return (invisible())
  got <- cli_plain(cli_result_read('out.moxi', 'x')$value)
  exp <- suppressWarnings(suppressMessages(eval(cl, fx)))
  exp <- cli_plain(if (startsWith(fn, 'match_')) cli_function_names(exp) else exp)   # (`func`, as text.)
  # (A column of whole numbers is read as integers, and ctf() keeps it.)
  if (info %in% 'ctf') expect_equal(got, exp, tolerance = 0, info = info)
  else                 expect_identical(got, exp, info = info)
  if (side == 'columns') same(cl, info, 'rows')
}
grDevices::pdf(NULL)
for (fn in setdiff(fns, routers))
  same(if (is.null(CLI_PROBES[[fn]])) SCHEMA_PROBES[[fn]] else CLI_PROBES[[fn]], fn)
for (fn in names(SPLIT_PROBES))
  if (!any(all.names(SPLIT_PROBES[[fn]]) %in% c('list', 'pcoa')) || fn == 'pcoa') same(SPLIT_PROBES[[fn]], paste0(fn, ':split'))
grDevices::dev.off()


#------------------------------------------------------------------------------
# Plots: each of each kind of result, once.
#------------------------------------------------------------------------------
fig    <- c('f.svg', 'f.pdf', 'f.png')
open   <- grDevices::dev.list()
unlink('Rplots.pdf')
probes <- c(SCHEMA_PROBES[setdiff(fns, grep('^(plot|list)_', fns, value = TRUE))], CLI_PROBES['ord_surface'], SCHEMA_PLOT_PROBES, SPLIT_PROBES)
seen   <- character(0)
for (i in seq_along(probes)) {
  x <- suppressWarnings(suppressMessages(eval(probes[[i]], fx)))
  if (!is_mieco(x) || inherits(attr(x, 'gam')[[1L]], 'gam')) next
  kind <- paste(mieco_kind(x)[c(1L, length(mieco_kind(x)))], collapse = '/')
  todo <- setdiff(paste(kind, mieco_plots(x)), c(seen, paste(kind, 'map')))
  todo <- todo[!endsWith(todo, ' ')]
  if (!length(mieco_plots(x)) || !length(todo)) next
  seen <- c(seen, todo)
  cli_result_write(x, list(fn = 'none'), 'x.moxi')
  for (plot in sub('^.* ', '', todo)) {
    # (Each in one of the formats: that the two programs agree on all is test-cli_c.r's.)
    fig <- c(fig[-1L], fig[[1L]])
    unlink(fig)
    r <- cli_try(paste0('plot_', plot), if (plot == 'tree') '--tree' else '--x', 'x.moxi', '--plot', fig[[1L]], if (fig[[1L]] == 'f.png') c('--plot.dpi', '50'))
    expect_true(r$status == 0L && file.exists(fig[[1L]]), info = paste(c(kind, plot, r$said), collapse = ' '))
  }
}
# (plot_map() needs the samples' places.)
seen <- c(sub('^.* ', '', seen), 'map')
expect_identical(setdiff(PLOT_NAMES, seen), character(0))
writeLines(cli_table_text(id_frame(fx$meta, 'id')), 'meta.tsv', sep = '')
writeLines(cli_table_text(id_frame(fx$meta[c('x', 'day')], 'id')), 'xy.tsv', sep = '')
r <- cli_try('dbmem', '--space', 'x', 'day', '--data', 'meta.tsv', '--plot', 'm.svg', '--plot.type', 'map', '--plot.coords', '@xy.tsv')
expect_identical(r$status, 0L, info = paste(r$said, collapse = ' '))

setwd(cli_old)
unlink(cli_dir, recursive = TRUE)
