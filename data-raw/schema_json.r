# The schema of mieco's functions, from the specifications in tests/full/schema/,
# the functions' formals(), the registries and the help pages, as
#
#   src/core/schema_data.c            the core's: what mieco_schema(), mieco_check()
#                                     and mieco_resolve() read in every binding
#   inst/schema/schema.json           the same as a file, for programs that have
#                                     neither R nor the core (its layout is in
#                                     plans/fn_schema.md, and in its own `about`)
#   tests/full/expected/schema_shape.txt   its shape, by which its version is held
#                                     (tests/full/schema/shape.r)
#
# Run from the package root, with the package as it is now installed, after any
# change to an export's arguments, a schema spec, a registry, a help page's text on
# an argument, or the version; then install again. (A new export: install, run this,
# install.) tests/full/build/test-schema_json.r fails until it is run. What is made
# of the schema comes after: data-raw/cli_schema.r, data-raw/bindings/.

env <- new.env()
sys.source('tests/full/schema/load.r', env)
src <- env$schema_source('tests/full/schema')

put <- function (lines, file) {
  con <- file(file, 'wb')   # LF, as the repository
  writeLines(lines, con, useBytes = TRUE)
  close(con)
}

# A new shape needs a new version.
file  <- 'tests/full/expected/schema_shape.txt'
shape <- src$schema_shape_text()
if (file.exists(file) && !identical(old <- readLines(file), shape) && identical(old[[1L]], shape[[1L]])) {
  cat(paste0(c(rep('- ', length(setdiff(old, shape))), rep('+ ', length(setdiff(shape, old)))), c(setdiff(old, shape), setdiff(shape, old))), sep = '\n')
  stop('The schema has another shape than version ', src$SCHEMA_VERSION, ': raise SCHEMA_VERSION in tests/full/schema/shape.r, ',
       'and say what changed in ?mieco_schema ("Version").')
}
put(shape, file)

put(src$schema_core_lines(), 'src/core/schema_data.c')
data <- src$schema_json_data()
put(src$schema_json_lines(data), 'inst/schema/schema.json')

cat(length(data$functions), 'functions,', length(data$arguments), 'distinct arguments,',
    sum(lengths(data$registries)), 'registry rows,', length(data$references), 'references;',
    file.size('inst/schema/schema.json'), 'bytes; in the core', file.size('src/core/schema_data.c'), 'bytes\n')
