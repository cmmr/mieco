# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit

# The rows of the registries (METRICS, DA_TESTS, ... in R/), with what a program needs
# to know to offer each method (method_info.r, method_guide.r): what the schema holds
# (SCHEMA_REGISTRIES, entries.r), and list_metrics(), list_methods() and the other
# listers give from it (src/core/call_registry.c). They can't be asked for it here:
# they have the schema that the installed package was built with.

# A registry as its lister returns it: the standard columns first and
# last, the registry's own in between.
#
#   id, name  As typed in the registry.
#   design    As typed, or `design` for a registry without the column.
#   seed      Whether the method's function takes `seed`.
#   tree      Whether it takes a phylogenetic `tree`.
#   added     The version of mieco it was added in.
#
# `prefix` is what the function's name has before the id.
registry_table <- function (df, prefix = '', design = 'none', wrapper = NULL) {

  params <- lapply(paste0(prefix, df$id), function (f) names(formals(get(f, ENV))))

  if (is.null(df$design)) df$design <- rep(design, nrow(df))
  df$seed    <- vapply(params, function (p) 'seed' %in% p, logical(1))
  df$tree    <- vapply(params, function (p) 'tree' %in% p, logical(1))
  df$added   <- method_added(df$id)
  df$alt_ids <- NULL
  if (!is.null(wrapper)) df <- method_info_cols(df, wrapper)

  first <- c('id', 'name', 'design')
  last  <- c('seed', 'tree', 'added')
  own   <- setdiff(names(df), c(first, METHOD_INFO_COLS, last))
  df    <- df[, c(first, own, intersect(METHOD_INFO_COLS, names(df)), last), drop = FALSE]
  rownames(df) <- NULL
  df
}


# list_methods(wrapper), of the registries as they are.
methods_of <- function (wrapper) {
  if (wrapper %in% c('alpha_div', 'beta_div')) {
    df         <- METRICS[METRICS$div == sub('_div', '', wrapper, fixed = TRUE), , drop = FALSE]
    df$alt_ids <- NULL
    df         <- method_info_cols(df, wrapper)
    df$design  <- 'none'
    df$seed    <- FALSE
    df$tree    <- df$phylo
    df$added   <- method_added(df$id)
    first <- c('id', 'name', 'design')
    last  <- c('seed', 'tree', 'added')
    df    <- df[, c(first, setdiff(names(df), c(first, last)), last), drop = FALSE]
    rownames(df) <- NULL
    return (df)
  }
  registry_table(
    switch(wrapper,
      replace_zeros = ZERO_REPLACEMENTS, batch_correct = BATCH_CORRECTIONS, feature_assoc = FEATURE_ASSOCS, dist_ord = ORDINATIONS,
      count_ord = COUNT_ORDS, dist_test = DIST_TESTS, alpha_test = ALPHA_TESTS, da_test = DA_TESTS ),
    prefix  = if (wrapper == 'replace_zeros') 'replace_zeros_' else '',
    design  = if (wrapper == 'batch_correct') 'batch' else 'none',
    wrapper = wrapper )
}

# list_norms()
norms_of <- function ()
  method_info_cols(NORMS[, c('id', 'name', 'kind', 'pseudocount', 'dense', 'negative'), drop = FALSE], 'normalize')
