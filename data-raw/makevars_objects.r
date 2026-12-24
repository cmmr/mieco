# Writes the list of objects into src/Makevars and src/Makevars.win, between
# their "# BEGIN objects" and "# END objects" lines: every .c file directly
# in src/ (the R binding), and those that src/core/SOURCES names (the core).
#
#   Rscript data-raw/makevars_objects.r           # write
#   Rscript data-raw/makevars_objects.r --check   # fail if a list is stale,
#                                                 # or SOURCES and src/core differ
#
# R compiles only the files directly in src/ unless OBJECTS names the rest,
# and make's wildcard is GNU's alone (plans/core_library.md, "Layout").

check <- '--check' %in% commandArgs(trailingOnly = TRUE)

glue    <- sort(list.files('src', pattern = '\\.c$'), method = 'radix')
core    <- readLines('src/core/SOURCES')
on_disk <- sort(list.files('src/core', pattern = '\\.c$'), method = 'radix')

if (!identical(core, on_disk))
  stop('src/core/SOURCES and the .c files of src/core differ: ',
       paste(c(setdiff(core, on_disk), setdiff(on_disk, core)), collapse = ', '))

# Not R's: the core's own hooks and guarded entry point, for bindings
# without R's memory and errors. They use abort(), stdout and stderr,
# which R CMD check allows no package.
not_r <- 'standalone.c'

objs  <- c(sub('\\.c$', '.o', glue), paste0('core/', sub('\\.c$', '.o', setdiff(core, not_r))))
lines <- c('OBJECTS = \\', paste0('  ', objs, c(rep(' \\', length(objs) - 1L), '')))

stale <- character()
for (f in c('src/Makevars', 'src/Makevars.win')) {
  txt <- readLines(f)
  a   <- which(txt == '# BEGIN objects')
  b   <- which(txt == '# END objects')
  if (length(a) != 1L || length(b) != 1L || b < a) stop(f, ': no objects block')
  new <- c(txt[seq_len(a)], lines, txt[b:length(txt)])
  if (!identical(new, txt)) {
    if (check) stale <- c(stale, f)
    else       writeLines(new, f, useBytes = TRUE)
  }
}

if (length(stale))
  stop('Stale list of objects in ', paste(stale, collapse = ' and '),
       ': run Rscript data-raw/makevars_objects.r')
