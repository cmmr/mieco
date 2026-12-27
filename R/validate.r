# Copyright (c) 2026 mieco authors
# Licensed under the MIT License: https://opensource.org/license/mit


NORM_NONE    <- 0L
NORM_PERCENT <- 1L
NORM_CLR     <- 2L
NORM_CHORD   <- 3L
NORM_BINARY  <- 4L
NORM_RCLR    <- 5L
NORM_HELLINGER <- 6L
NORM_LOG     <- 7L
NORM_CHISQ   <- 8L
NORM_CSS     <- 9L    # The size factors (size_factors()), from here on.
NORM_TMM     <- 10L
NORM_RLE     <- 11L
NORM_RLE_POSCOUNTS <- 12L
NORM_GMPR    <- 13L

# Every `norm` name, in the order of its code (code + 1).
NORM_NAMES <- c(
  'none', 'percent', 'clr', 'chord', 'binary', 'rclr', 'hellinger', 'log',
  'chisq', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr' )

# The size-factor norms, and how their errors name them.
SF_NORM_LABELS <- c(
  css = 'CSS', tmm = 'TMM', rle = 'RLE', rle_poscounts = 'RLE (poscounts)',
  gmpr = 'GMPR' )


# The stored values of a count table, with repeated (i, j) entries of a
# triplet matrix summed, as the C code sums them.
stored_values <- function (counts) {
  switch(
    get_matrix_package(counts),
    'base'   = counts,
    'slam'   = sum_triplets(counts$i, counts$j, counts$v, counts$nrow),
    'Matrix' = if (!is.null(attr(counts, 'j')) && is.null(attr(counts, 'p')))
                   sum_triplets(counts@i, counts@j, counts@x, nrow(counts))
                 else counts@x )
}


# The limits of an argument that one validator checks for every function, as the
# core has them (its own checks', and the schema's).
spec_limit <- function (name, which) {
  limits <- SCHEMA_CACHE$limits %||% (SCHEMA_CACHE$limits <- schema_call('.limits'))
  limits[[which]][[match(name, limits$name)]]
}
spec_min <- function (name) spec_limit(name, 'min')
spec_max <- function (name) spec_limit(name, 'max')


# For an argument with no validator of its own: a single number within the
# limits that the schema gives argument `name` of function `fn`
# (schema_spec()), a whole number
# when the schema's type is "integer". `null_ok`: NULL passes too;
# `auto_ok`: "auto" (or NULL) passes too. Returns the value, an integer for
# a whole number.
check_limits <- function (value, name, fn, null_ok = FALSE, auto_ok = FALSE) {

  if (null_ok && is.null(value)) return (NULL)
  if (auto_ok && is_auto(value)) return (value)
  spec  <- schema_spec(fn, name)
  whole <- identical(spec$type, 'integer')
  lo    <- spec[['min']]
  hi    <- if (is.null(count_limit(fn, name))) spec[['max']]   # (check_count() says the others.)
  lo_x  <- isTRUE(spec[['exclusive_min']])
  hi_x  <- isTRUE(spec[['exclusive_max']])

  ok <- is.numeric(value) && length(value) == 1L && !is.na(value) &&
    (!whole || (is.finite(value) && value %% 1 == 0)) &&
    (is.null(lo) || (if (lo_x) value > lo else value >= lo)) &&
    (is.null(hi) || (if (hi_x) value < hi else value <= hi))

  if (!ok) {
    range <- if (!is.null(lo) && !is.null(hi) && !lo_x && !hi_x) paste('from', lo, 'to', hi)
             else paste(c(
               if (!is.null(lo)) paste(if (lo_x) 'greater than' else 'at least', lo),
               if (!is.null(hi)) paste(if (hi_x) 'less than' else 'at most', hi) ), collapse = ' and ')
    stop_input(
      '`', name, '` must be ', if (null_ok) 'NULL or ', 'a single ',
      if (whole) 'whole number' else 'number', if (nzchar(range)) ' ', range, '.', arg = name )
  }

  if (whole && abs(value) <= .Machine$integer.max) as.integer(value) else value
}


validate_args <- function () {
  env  <- parent.frame()
  args <- ls(env)
  
  # move counts, norm, pseudocount, and margin to head of the line
  args <- unique(c(intersect(c('counts', 'norm', 'pseudocount', 'margin'), args), sort(args)))
  
  for (arg in args)
    do.call(paste0('validate_', arg), list(env))
}


validate_alpha <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      if (!inherits(alpha, 'numeric'))
        alpha <- as.numeric(alpha)
      
      stopifnot(length(alpha) == 1)
      stopifnot(!is.na(alpha))
      stopifnot(alpha >= spec_min('alpha') && alpha <= spec_max('alpha'))
    }),
    
    error = function (e) 
      stop_input('`alpha` must be a single number between ', spec_min('alpha'), ' and ', spec_max('alpha'), '.', arg = 'alpha')
  )
}


validate_bias_corrected <- function (env = parent.frame()) {
  if (!(identical(env$bias_corrected, TRUE) || identical(env$bias_corrected, FALSE)))
    stop_input('`bias_corrected` must be TRUE or FALSE.', arg = 'bias_corrected')
}


validate_counts <- function (env = parent.frame()) {
  # (The plots of a count table don't begin with mieco_begin(), which says so.)
  if (is_mieco(na_env_value(env, 'counts'), 'split')) stop_split_input(env$counts, 'counts')
  tryCatch(
    with(env, {
      
      # A moxi object given as the tree stands for its tree.
      if (exists('tree', inherits = FALSE)) tree <- moxi_tree(tree)
      
      # Pull a tree from complex counts object.
      if (exists('tree', inherits = FALSE) && is.null(tree)) {
        
        if (inherits(counts, 'phyloseq')) {
          tree <- counts@phy_tree
        }
        else if (inherits(counts, 'rbiom')) {
          tree <- counts$tree
        }
        else if (inherits(counts, 'moxi')) {
          tree <- moxi_part(counts, 'tree')
        }
        else if (inherits(counts, 'TreeSummarizedExperiment')) {
          tree <- counts@rowTree[[1]]
        }
        else {
          tree <- attr(counts, 'tree', exact = TRUE)
        }
      }
      
      # Derive matrix from simple vector or complex object.
      if (!inherits(counts, c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix'))) {
        
        if (inherits(counts, 'rbiom')) {
          counts <- counts$counts # dgCMatrix
          margin <- 2L
        }
        
        else if (inherits(counts, 'phyloseq')) {
          margin <- ifelse(counts@otu_table@taxa_are_rows, 2L, 1L)
          counts <- counts@otu_table@.Data
        }
        
        else if (inherits(counts, 'moxi')) {
          margin <- moxi_part(counts, 'margin')
          counts <- moxi_part(counts, 'counts')
        }
        
        else if (inherits(counts, 'TreeSummarizedExperiment')) {
          counts <- counts@assays@data[[1]]
          margin <- 2L
        }
        
        else if (inherits(counts, 'SummarizedExperiment')) {
          counts <- counts@assays@data[[1]]
          margin <- 2L
        }
        
        else if (is.vector(counts)) {
          counts <- matrix(data = counts, ncol = 1)
          margin <- 2L
        }
        
        else {
          counts <- as.matrix(counts)
        }

        # What came out of an object above (e.g. an rbiom object holding a
        # data frame) may be of a class the C code doesn't read.
        if (!inherits(counts, c('matrix', 'dgCMatrix', 'dgTMatrix', 'dgeMatrix', 'simple_triplet_matrix')))
          counts <- as.matrix(counts)

      }
      
      stopifnot(nrow(counts) > 0)
      stopifnot(ncol(counts) > 0)
    }),
    
    # An input error is moxi_part()'s, and says what the object lacks.
    error = function (e) {
      if (inherits(e, 'mieco_input_error')) stop(e)
      stop_input('`counts` must be a valid numeric matrix, with at least one sample and one feature.', arg = 'counts')
    }
  )
}


validate_cpus <- function (env = parent.frame()) {

  # The default, n_cpus(), is within the limits already.
  dflt <- tryCatch(
    eval(quote(missing(cpus)), env),
    error = function (e) FALSE )

  tryCatch(
    with(env, {
      
      stopifnot(is.numeric(cpus))
      stopifnot(length(cpus) == 1)
      stopifnot(!is.na(cpus))
      stopifnot(cpus >= spec_min('cpus'))
      stopifnot(cpus <= .Machine$integer.max)
      stopifnot(cpus %% 1 == 0)
      
      if (!is.integer(cpus))
        cpus <- as.integer(cpus)
    }),

    error = function (e)
      stop_input('`cpus` must be an integer greater than 0.', arg = 'cpus')
  )

  # No more threads than the process may use. Results are the same for any
  # `cpus`.
  if (!isTRUE(dflt) && env$cpus > 1L) env$cpus <- min(env$cpus, max_cpus())
}


validate_cutoff <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      stopifnot(is.numeric(cutoff))
      stopifnot(length(cutoff) == 1)
      stopifnot(!is.na(cutoff))
      stopifnot(cutoff >= spec_min('cutoff'))
      stopifnot(cutoff %% 1 == 0)
      stopifnot(cutoff <= .Machine$integer.max)
      
      cutoff <- as.integer(cutoff)
      
    }),
    
    error = function (e) 
      stop_input('`cutoff` must be a positive integer.', arg = 'cutoff')
  )
}


validate_coverage <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      if (!is.null(coverage)) {
        stopifnot(is.numeric(coverage))
        stopifnot(is.null(dim(coverage)))
        stopifnot(length(coverage) == 1)
        stopifnot(!is.na(coverage))
        stopifnot(coverage > spec_min('coverage') && coverage <= spec_max('coverage'))
        coverage <- as.double(coverage)
      }
    }),
    error = function (e)
      stop_input('`coverage` must be NULL or a single number greater than ', spec_min('coverage'), ' and at most ', spec_max('coverage'), '.', arg = 'coverage')
  )
}


validate_depth <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      if (!is_auto(depth)) {
        
        # One depth for every sample, or one per sample (matched to the
        # samples in rarefy()).
        stopifnot(is.numeric(depth))
        stopifnot(is.null(dim(depth)))
        stopifnot(length(depth) >= 1)
        stopifnot(!anyNA(depth))
        stopifnot(all(depth >= spec_min('depth')))
        stopifnot(all(depth <= .Machine$integer.max))
        stopifnot(all(depth %% 1 == 0))
        
        storage.mode(depth) <- 'integer'  # keeping any names
      }
      
    }),
    
    error = function (e) 
      stop_input('`depth` must be a positive integer, one per sample, or "auto".', arg = 'depth')
  )
}


validate_digits <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      stopifnot(is.numeric(digits))
      stopifnot(length(digits) == 1)
      stopifnot(!is.na(digits))
      stopifnot(digits >= spec_min('digits'))
      stopifnot(digits <= spec_max('digits'))
      stopifnot(digits %% 1 == 0)
      
      digits <- as.integer(digits)
      
    }),
    
    error = function (e) 
      stop_input('`digits` must be an integer between ', spec_min('digits'), ' and ', spec_max('digits'), '.', arg = 'digits')
  )
}


validate_drop <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      stopifnot(identical(drop, TRUE) || identical(drop, FALSE))
    }),
    error = function (e) 
      stop_input('`drop` must be either TRUE or FALSE.', arg = 'drop')
  )
}


validate_file <- function (env = parent.frame()) {
  file <- env$file
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))
    stop_input('`file` must be the name of a file.', arg = 'file')
  if (!file.exists(file) || dir.exists(file))
    stop_input('There is no file "', file, '".', arg = 'file')
}


validate_matrix <- function (env = parent.frame()) {
  matrix <- env$matrix
  if (!is.null(matrix) && (!is.character(matrix) || length(matrix) != 1L || is.na(matrix)))
    stop_input('`matrix` must be NULL or the name of a matrix.', arg = 'matrix')
}


validate_newick <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      stopifnot(is.character(newick))
      stopifnot(length(newick) == 1)
      stopifnot(!is.na(newick))
      newick <- trimws(newick)
      stopifnot(nchar(newick) > 0)
    }),
    
    error = function (e) 
      stop_input('`newick` must be a character string.', arg = 'newick')
  )
}


# `pairs` given as a function of two samples' positions: what it says of
# each pair of `n_samples`, in the order of a dist object.
pairs_from <- function (pairs, n_samples) {
  m <- utils::combn(n_samples, 2)
  mapply(pairs, m[1,], m[2,])
}


validate_pairs <- function (env = parent.frame()) {
  
  # Samples are rows when margin = 1, columns when margin = 2.
  n_samples <- with(env, if (margin == 1L) nrow(counts) else ncol(counts))

  if (n_samples < 2)
    stop_input('`counts` must have at least two samples.', arg = 'counts')

  env$n_samples <- n_samples

  tryCatch(
    with(env, {

      if (!is.null(pairs)) {

        n_distances <- n_samples * (n_samples - 1) / 2
        
        if (is.function(pairs)) pairs <- pairs_from(pairs, n_samples)
        
        if (anyNA(pairs))
          stop_input('`pairs` must be indices or TRUE/FALSE values, without NA.', arg = 'pairs')

        if (is.logical(pairs)) {
          if (length(pairs) != n_distances)
            stop_input('`pairs`, as a logical vector, must have one value per pair of samples (', n_distances, ').', arg = 'pairs')
          pairs <- which(pairs)
        }
        else if (is.numeric(pairs)) {
          if (is.double(pairs)) {
            if (any(pairs %% 1 > 0)) stop_input('`pairs` must be whole numbers: the indices of pairs of samples.', arg = 'pairs')
            pairs <- as.integer(pairs)
          }
          if (!isTRUE(all(pairs >= 1 & pairs <= n_distances)))
            stop_input('`pairs` must be between 1 and ', n_distances, ', the number of pairs of samples.', arg = 'pairs')
        }
        else {
          stop_input('`pairs` must be a numeric or logical vector, or a function, not ', typeof(pairs), '.', arg = 'pairs')
        }

        remove('n_distances')
      }

      remove('n_samples')
    }),
    
    error = function (e) 
      if (inherits(e, 'mieco_input_error')) stop(e)
      else stop_input('`pairs` could not be evaluated: ', conditionMessage(e), arg = 'pairs')
  )
}


validate_power <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      if (!inherits(power, 'numeric'))
        power <- as.numeric(power)

      stopifnot(length(power) == 1)
      stopifnot(!is.na(power))
    }),

    error = function (e)
      stop_input('`power` must be a single number.', arg = 'power')
  )
  # The Minkowski exponent, as minkowski() takes it.
  check_limits(env$power, 'power', 'minkowski')
  invisible()
}


validate_pseudocount <- function (env = parent.frame()) {
  with(env, {
    
    if (!(identical(norm, NORM_CLR) || identical(norm, NORM_LOG))) {

      # sqrt() of a negative proportion would be NaN.
      if (identical(norm, NORM_HELLINGER) && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform Hellinger normalization.', arg = 'counts')

      # sqrt() of a negative feature total would be NaN.
      if (identical(norm, NORM_CHISQ) && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform chi-square normalization.', arg = 'counts')

      # Size factors are defined for counts.
      if (norm >= NORM_CSS && isTRUE(any(stored_values(counts) < 0)))
        stop_input('`counts` contains negative values; cannot perform ',
             SF_NORM_LABELS[[NORM_NAMES[[norm + 1L]]]], ' normalization.', arg = 'counts')

      pseudocount <- 0
    }

    else {
      pseudocount <- log_pseudocount(
        counts, pseudocount,
        if (identical(norm, NORM_CLR)) 'CLR normalization' else 'log normalization' )
    }
  })
}


# The shared zero rule of every log-ratio method (CLR normalization, alr(),
# ilr(), ...): checks the stored values of `counts`, and returns the
# pseudocount to add to every value. "auto" (or NULL) gives 0 when there
# are no zeros, else auto_pseudocount()'s. `what` ends the error messages
# ("cannot perform <what>."). `constant_ok = FALSE` (CLR normalization)
# refuses a table of one repeated value. `zero_ok = TRUE` (log_ratio(),
# balance()) also accepts a given pseudocount of 0: none, with the caller
# dealing with the zeros.
log_pseudocount <- function (
    counts, pseudocount, what, constant_ok = FALSE, zero_ok = FALSE ) {

  mtx_pkg <- get_matrix_package(counts)
  pc_vals <- stored_values(counts)

  val_range <- range(pc_vals)

  if (length(val_range) == 2 && !all(is.finite(val_range)))
    stop_input('`counts` contains non-finite values; cannot perform ', what, '.', arg = 'counts')

  min_val <- val_range[1]
  max_val <- val_range[2]

  if (min_val < 0)
    stop_input('`counts` contains negative values; cannot perform ', what, '.', arg = 'counts')

  if (max_val == 0)
    stop_input('`counts` contains only zeros; cannot perform ', what, '.', arg = 'counts')

  if (!constant_ok && min_val == max_val)
    stop_input('`counts` contains a single unique value; cannot perform ', what, '.', arg = 'counts')


  if (!is_auto(pseudocount)) {

    tryCatch(
      expr = {
        stopifnot(is.numeric(pseudocount))
        pseudocount <- as.double(pseudocount)
        stopifnot(length(pseudocount) == 1)
        stopifnot(!is.na(pseudocount))
        stopifnot(is.finite(pseudocount))
        stopifnot(isTRUE(pseudocount > 0) || (zero_ok && pseudocount == 0))
      },
      error = function (e) {
        stop_input(
          if (zero_ok) '`pseudocount` must be a single non-negative number, or "auto".'
          else         '`pseudocount` must be a single positive number, or "auto".',
          arg = 'pseudocount' )
    })

    return (pseudocount)
  }

  has_zeros <- min_val == 0

  # Check for zeros in sparse matrices: cells not stored.
  if (!has_zeros && mtx_pkg != 'base')
    has_zeros <- sum(pc_vals != 0) < switch(
      mtx_pkg,
      'slam'   = as.double(counts$nrow) * counts$ncol,
      'Matrix' = prod(as.double(dim(counts))) )

  if (!has_zeros) return (0)

  auto_pseudocount(pc_vals)
}


#------------------------------------------------------------------------------
# The pseudocount that `pseudocount = "auto"` chooses for values with zeros
# (every function's, through log_pseudocount() or directly): half the
# smallest value above zero, to two significant digits (0.5 for counts), so
# that the value said is the value used. Said with say_auto(); returns it.
#
#   vals   The values (a table's stored values, or the smallest above zero
#          of each feature): at least one above zero.
#   exact  Not rounded, as a reference implementation adds it (mmuphin()):
#          the message shows it to 3 digits, and the history keeps it.
#   why    The message's reason (log_ratio() says which samples needed it).
#------------------------------------------------------------------------------
auto_pseudocount <- function (vals, exact = FALSE, why = 'half the smallest value above zero') {
  pc <- min(vals[vals > 0]) / 2
  # (The core's signif(): R's own between 1e-20 and 1e20, and what every
  # binding gives beyond, where R's is not the nearest number.)
  if (!exact) pc <- .Call(C_core_fprec, pc, 2)
  shown <- if (exact) signif(pc, 3L) else pc
  say_auto('pseudocount', shown, auto_line('pseudocount', shown, why), record = pc)
  pc
}


validate_margin <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      stopifnot(is.numeric(margin), length(margin) == 1, margin %in% 1:2)
      margin <- as.integer(margin)
    }),
    
    error = function (e) 
      stop_input('`margin` must be 1 or 2.', arg = 'margin')
  )
}


# The id of the normalization `norm`: an id or the start of just one, in any
# case (what match.arg() takes; its error is R's own, in the session's
# language, and this one is the core's too: src/core/frame.c).
norm_id <- function (norm) {
  id <- tryCatch(tolower(norm), error = function (e) NULL)
  if (identical(id, NORMS$id)) return (id[[1L]])
  i  <- if (length(id) == 1L) pmatch(id, NORMS$id) else NA
  if (is.na(i))
    stop_input('`norm` must be one of ', paste0('"', NORMS$id, '"', collapse = ', '), '.', arg = 'norm')
  NORMS$id[[i]]
}


validate_norm <- function (env = parent.frame()) {
  with(env, {
    
    norm <- switch(
      EXPR = norm_id(norm),
      'none'      = NORM_NONE,
      'percent'   = NORM_PERCENT,
      'chord'     = NORM_CHORD,
      'hellinger' = NORM_HELLINGER,
      'binary'    = NORM_BINARY,
      'clr'       = NORM_CLR,
      'rclr'      = NORM_RCLR,
      'log'       = NORM_LOG,
      'chisq'     = NORM_CHISQ,
      'css'       = NORM_CSS,
      'tmm'       = NORM_TMM,
      'rle'       = NORM_RLE,
      'rle_poscounts' = NORM_RLE_POSCOUNTS,
      'gmpr'      = NORM_GMPR )

  })

  # The gate (?mieco_norm): refuse a norm that would distort a table that
  # mieco already transformed.
  if (env$norm != NORM_NONE && exists('counts', envir = env, inherits = FALSE))
    norm_gate(
      norm_record(env$counts), NORM_NAMES[[env$norm + 1L]],
      norm_arg = !identical(mieco_step()$fn, 'normalize') )
}


validate_q <- function (env = parent.frame()) {
  q <- env$q
  if (!is.numeric(q) || length(q) != 1 || is.na(q) || q < spec_min('q'))
    stop_input('`q` must be a single number of at least ', spec_min('q'), ' (Inf is allowed).', arg = 'q')
  env$q <- as.double(q)
}


validate_seed <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      stopifnot(is.numeric(seed))
      stopifnot(length(seed) == 1)
      stopifnot(!is.na(seed))
      stopifnot(seed >= spec_min('seed')) # -2^31 is NA_integer_
      stopifnot(seed <= spec_max('seed'))
      stopifnot(seed %% 1 == 0)

      if (!is.integer(seed))
        seed <- as.integer(seed)
    }),

    error = function (e)
      stop_input('`seed` must be an integer between ', spec_min('seed'), ' and ', spec_max('seed'), '.', arg = 'seed')
  )
}


validate_sparse <- function (env = parent.frame()) {
  if (!(identical(env$sparse, TRUE) || identical(env$sparse, FALSE)))
    stop_input('`sparse` must be TRUE or FALSE.', arg = 'sparse')
}


validate_theta <- function (env = parent.frame()) {
  theta <- env$theta
  if (!is.numeric(theta) || length(theta) != 1 || is.na(theta) || theta < spec_min('theta') || theta > spec_max('theta'))
    stop_input('`theta` must be a single number between ', spec_min('theta'), ' and ', spec_max('theta'), '.', arg = 'theta')
  env$theta <- as.double(theta)
}


validate_times <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      if (!is.null(times)) {
        
        stopifnot(is.numeric(times))
        stopifnot(length(times) == 1)
        stopifnot(!is.na(times))
        stopifnot(times >= spec_min('times'))
        stopifnot(times %% 1 == 0)

        if (!is.integer(times))
          times <- as.integer(times)
      }
    }),

    error = function (e)
      stop_input('`times` must be NULL or a whole number of at least ', spec_min('times'), '.', arg = 'times')
  )
}


# The most that an argument that counts something may be: what sizes memory, or says how
# often a loop goes round. Where memory is refused R says so and goes on; Windows may
# grant 20 GB that aren't there, and the session ends. So each is checked first of all, by
# mieco_begin(), and by the core's twin of it (mi_frame_begin(), src/core/frame.c, whose table
# data-raw/frame_tables.r writes from this one); and the schema has it as `max`.
#
# The rule: a bound is against typing errors, not against large studies. A
# whole number of
#   permutations                                               100,000,000
#   bootstrap samples (one number is kept of each)              10,000,000
#   iterations that end when nothing changes any more, and
#   swaps (time alone)                                       1,000,000,000
#   values of a grid of settings                                    10,000
#   repeats of a whole analysis of all features                    100,000
#   anything else: draws, starts, trees, axes, neighbours, ...   1,000,000
# COUNT_LIMITS_OF has the functions where another number is right. An argument with a `max`
# of its own in the schema (`n_axes` of rpca(), 10) keeps that, and what the function
# says of it. What the data bound (`n_types` by the samples, `max_order` by the
# groups) isn't here.
COUNT_LIMITS <- c(
  permutations = 1e8, test_permutations = 1e8, n_bootstraps = 1e7, max_iters = 1e9, n_swaps = 1e9,
  n_lambdas = 1e4, n_thresholds = 1e4, n_splits = 1e5, n_subsamples = 1e5,
  n_draws = 1e6, n_random = 1e6, n_samples = 1e6, n_starts = 1e6, n_restarts = 1e6, n_repeats = 1e6, times = 1e6, n_trees = 1e6, n_folds = 1e6,
  n_epochs = 1e6, n_iters = 1e6, max_power_iters = 1e6, n_burnin = 1e8, thin = 1e8, negative_sample_rate = 1e6, max_exclusions = 1e6,
  n_axes = 1e6, n_orthogonal = 1e6, n_pcoa_axes = 1e6, max_pcoa_axes = 1e6, n_neighbors = 1e6,
  n_classes = 1e6, n_depths = 1e6, sizes = 1e6 )
COUNT_LIMITS_OF <- list(
  permanova_power = c(n_draws = 1e7), alpha_power = c(n_draws = 1e7), assoc_network_robustness = c(n_draws = 1e7),
  corncob = c(n_draws = 1e7), nodf_test = c(n_draws = 1e7), niche_breadth_test = c(n_draws = 1e7), sourcetracker = c(n_draws = 1e8, n_restarts = 16777215),
  mpd_ses = c(n_draws = 1e8), mntd_ses = c(n_draws = 1e8), beta_nti = c(n_draws = 1e8), raup_crick_bray = c(n_draws = 1e8), raup_crick_null = c(n_draws = 1e8),
  assembly_processes = c(n_draws = 1e8), icamp = c(n_draws = 1e8), mds = c(n_starts = 1000), nmds = c(n_starts = 1000), rpca = c(max_iters = 1e6), rpca_phylo = c(max_iters = 1e6),
  rpca_joint = c(max_iters = 1e6), ctf = c(max_iters = 1e6), feast = c(max_iters = 1e8), tsne = c(max_iters = 1e6), phate = c(t = 1e6), random_forest = c(max_samples = 1e7), species_pool = c(cutoff = 1e6), species_pool_accumulation = c(cutoff = 1e6) )

# Those that need none: more than there are samples (or features, or pairs) to have is taken as that many,
# before anything is allocated. (`Inf` or 1e10 for "all" is allowed.)
COUNT_CAPPED <- list(
  n_axes         = c('ca', 'capda', 'capscale', 'cca', 'coinertia', 'dbrda', 'diffusion_map', 'dpcoa', 'isomap', 'lda', 'mds', 'nmds', 'pca', 'pcoa', 'phate', 'plsda',
                     'principal_response_curves', 'procrustes', 'procrustes_test', 'rda'),
  n_neighbors    = c('diffusion_map', 'isomap', 'largevis', 'pacmap', 'phate', 'umap'),
  max_pcoa_axes  = 'capda', n_orthogonal = 'oplsda', max_exclusions = 'sparcc', n_folds = c('conqur', 'conqur_tune') )

# The limit of argument `arg` of function `fn`, or NULL: by these tables (which the
# schema has as the argument's `max`), and NULL for one with another `max`, its own.
count_most <- function (fn, arg) {
  if (fn %in% COUNT_CAPPED[[arg]]) return (NULL)
  most <- COUNT_LIMITS_OF[[fn]][arg]
  if (is.null(most) || is.na(most)) most <- COUNT_LIMITS[arg]
  if (!is.na(most)) unname(most)
}
count_limit <- function (fn, arg) {
  most <- count_most(fn, arg)
  own  <- schema_spec(fn, arg)[['max']]
  if (is.null(most) || is.null(own) || isTRUE(own == most)) most
}

# The error for a value `x` above it. (Not of a matrix, such as `permutations` may be; and
# what is no finite number is the function's to refuse.)
check_count <- function (fn, arg, x) {
  if (is.numeric(x) && is.null(dim(x)) && any(x[is.finite(x)] > 1000) && !is.null(most <- count_limit(fn, arg)))
    at_most(max(x[is.finite(x)]), arg, most)
}
COUNT_ARGS <- c(names(COUNT_LIMITS), 't', 'max_samples', 'cutoff')


# The most that a number which sizes memory may be, checked before anything is
# allocated: Linux refuses what is too large, Windows grants it and dies.
# Returns `x`.
at_most <- function (x, arg, most = 1e6) {
  if (x > most) stop_input('`', arg, '` must be at most ', format(most, big.mark = ',', scientific = FALSE), '.', arg = arg)
  x
}


validate_tree <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      stopifnot(inherits(tree, 'phylo'))
      
      stopifnot(hasName(tree, 'edge'))
      stopifnot(is.matrix(tree$edge))
      stopifnot(ncol(tree$edge) == 2)
      if (typeof(tree$edge) != 'integer')
        tree$edge <- matrix(
          data     = as.integer(tree$edge), 
          nrow     = nrow(tree$edge), 
          ncol     = ncol(tree$edge),
          dimnames = dimnames(tree$edge) )
      
      stopifnot(hasName(tree, 'edge.length'))
      if (typeof(tree$edge.length) != 'double')
        tree$edge.length <- as.numeric(tree$edge.length)
      
      stopifnot(hasName(tree, 'tip.label'))
      
      if (margin == 1L) {
        
        stopifnot(!is.null(colnames(counts)))
        stopifnot(all(colnames(counts) %in% tree$tip.label))
        
        missing <- setdiff(tree$tip.label, colnames(counts))
        if (length(missing))
          counts <- cbind(
            counts, 
            matrix(
              data     = 0, 
              nrow     = nrow(counts),
              ncol     = length(missing), 
              dimnames = list(rownames(counts), missing) ))
        remove('missing')
        
        # (By place: a tip without a name, "", is no index.)
        counts <- counts[,match(as.character(tree$tip.label), colnames(counts)),drop=FALSE]
      }
      else {
        
        stopifnot(!is.null(rownames(counts)))
        stopifnot(all(rownames(counts) %in% tree$tip.label))
        
        missing <- setdiff(tree$tip.label, rownames(counts))
        if (length(missing))
          counts <- rbind(
            counts, 
            matrix(
              data     = 0, 
              nrow     = length(missing), 
              ncol     = ncol(counts),
              dimnames = list(missing, colnames(counts)) ))
        remove('missing')
        
        counts <- counts[match(as.character(tree$tip.label), rownames(counts)),,drop=FALSE]
      }
    }),
    
    error = function (e) 
      stop_input('`tree` is not a valid phylo object, or its tips are not the features of `counts` (', conditionMessage(e), ').', arg = 'tree')
  )
}


validate_underscores <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      
      if (!is.logical(underscores))
        underscores <- as.logical(underscores)
      
      stopifnot(length(underscores) == 1)
      stopifnot(!is.na(underscores))
    }),
    
    error = function (e) 
      stop_input('`underscores` must be TRUE or FALSE.', arg = 'underscores')
  )
}


validate_verify <- function (env = parent.frame()) {
  if (!(identical(env$verify, TRUE) || identical(env$verify, FALSE)))
    stop_input('`verify` must be TRUE or FALSE.', arg = 'verify')
}


validate_warn <- function (env = parent.frame()) {
  tryCatch(
    with(env, {
      stopifnot(identical(warn, TRUE) || identical(warn, FALSE))
    }),
    error = function (e) 
      stop_input('`warn` must be either TRUE or FALSE.', arg = 'warn')
  )
}




assert_integer_counts <- function (env = parent.frame()) {
  with(env, {
    
    all_ints <- switch(
      get_matrix_package(counts),
      'base'   = all(counts   %% 1 == 0),
      'slam'   = all(counts$v %% 1 == 0),
      'Matrix' = all(counts@x %% 1 == 0) )
    
    if (!isTRUE(all_ints))
      stop_input('`counts` must be whole numbers (integers).', arg = 'counts')
    
    remove('all_ints')
  })
}

# The number of samples of a count table (already through validate_counts())
# and their names (NULL if none), for per_sample().
count_samples <- function (counts, margin) {
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  labels <- if (length(dn[[margin]])) as.character(dn[[margin]])
  list(n = as.integer(dims[[margin]]), labels = labels)
}


get_matrix_package <- function (counts) {
  
  if (is.matrix(counts)) {
    return ('base')
  } else if (inherits(counts, 'simple_triplet_matrix')) {
    return ('slam')
  } else {
    return ('Matrix')
  }
}



# The values of a triplet (i, j, x) sparse matrix with `nrow` rows, with
# repeated (i, j) entries summed (as the C import sums them).
sum_triplets <- function (i, j, x, nrow) {
  key <- as.double(i) + as.double(j) * nrow
  if (!anyDuplicated(key)) return (x)
  as.vector(rowsum(as.double(x), key, reorder = FALSE))
}



# The number of samples of the count table `counts` in `env` (on
# env$margin), after validate_counts(), validate_margin() and na_rule():
# the `n_samples` a result reports (?mieco_missing).
env_n_samples <- function (env) {
  counts <- env$counts
  dims   <- switch(
    get_matrix_package(counts),
    base   = dim(counts),
    slam   = c(counts$nrow, counts$ncol),
    Matrix = counts@Dim )
  as.integer(dims[[env$margin]])
}
