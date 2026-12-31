# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The source of mieco's schema, which the core holds as data
# (src/core/schema_data.c): the specifications of every argument and function
# (specs.r), the methods of the registries (registries.r, method_info.r and
# method_guide.r), what makes an entry of them, of formals(), of the registries and of
# the help pages (entries.r), and what writes the entries for the core (core.r),
# as a file (json.r), and their shape (shape.r). It runs in development only:
# data-raw/schema_json.r writes the files, and the tests hold them to it.
#
#   env <- new.env(); sys.source('load.r', env); src <- env$schema_source(<this folder>)
#
# It sees mieco's internal functions, and none of the package sees it.
schema_source <- function (dir) {
  env <- new.env(parent = asNamespace('mieco'))
  for (f in c('specs.r', 'method_info.r', 'method_guide.r', 'registries.r', 'entries.r', 'core.r', 'json.r', 'shape.r')) sys.source(file.path(dir, f), env)
  env
}
