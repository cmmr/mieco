# mieco_schema(), whole, as a file that programs with no R can read:
# inst/schema/schema.json, for the Python package, the command-line program,
# the Galaxy and QIIME 2 wrappers and atima's front end. Its layout is in
# plans/fn_schema.md ("schema.json (2026-12-24)"), and in the file's own `about`.
#
# Run from the package root, with the package as it is now installed (the
# descriptions come from its help pages), after any change to an export's
# arguments, a schema spec, a registry, a help page's text on an argument, or
# the version. tests/full/build/test-schema_json.r fails until it is.

# schema_json.r's functions, seeing mieco's internal ones.
env <- new.env(parent = asNamespace('mieco'))
sys.source('tests/full/schema_json.r', env)

data  <- env$schema_json_data()
lines <- env$schema_json_lines(data)

con <- file('inst/schema/schema.json', 'wb')   # LF, as the repository
writeLines(lines, con, useBytes = TRUE)
close(con)

cat(length(data$functions), 'functions,', length(data$arguments), 'distinct arguments,',
    sum(lengths(data$registries)), 'registry rows,', length(data$references), 'references;',
    file.size('inst/schema/schema.json'), 'bytes\n')
