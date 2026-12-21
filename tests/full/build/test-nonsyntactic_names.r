# (Build tier. The validation tier's tests/full/validation/test-nonsyntactic_names.r has the rest.)

# Columns, levels, features and samples whose names are not syntactic
# ("Body Site", "Age (yr)", "pH:water", "g__[Eubacterium] hallii"): every
# call gives the results it gives with plain names, under the names as
# given. Term labels write a column in backticks, as alpha_lm()'s do
# ("`Body Site`gb"); columns and attributes name it as it is.

set.seed(1)
counts <- matrix(rpois(20 * 12, 5) + 1L, 20, 12,
                 dimnames = list(paste0('S', 1:20), paste0('F', 1:12)))
meta <- data.frame(
  row.names = rownames(counts),
  grp  = rep(c('ga', 'gb'), each = 10),
  x    = seq(0, 1, length.out = 20),
  g3   = rep(c('ra', 'rb', 'rc', 'rd'), 5),
  subj = rep(sprintf('s%d', 1:5), each = 4),
  day  = rep(c(0, 3, 7, 14), 5),
  pair = rep(sprintf('p%02d', 1:10), 2),
  load = seq(1, 2, length.out = 20),
  trt  = rep(c('ctl', 'dz1', 'dz2', 'ctl'), 5),
  time = rep(1:5, each = 4),
  decoy = rep(c(1, 2), 10),
  stringsAsFactors = FALSE )
mu <- exp(seq(2, 6, length.out = 30))
xd <- matrix(round(rep(mu, each = 12) * exp(0.6 * sin(1:360 * 1.7))), 12, 30,
             dimnames = list(paste0('S', 1:12), paste0('F', 1:30)))
xd[7:12, 1:3] <- xd[7:12, 1:3] * 4
meta12 <- data.frame(row.names = rownames(xd), g = rep(c('ta', 'tb'), each = 6),
                     z = rowSums(xd) / 1000, stringsAsFactors = FALSE)

# The names: columns (with "Body.Site", the make.names() of "Body Site", a
# column of its own), and levels, features and samples.
COLS <- c(grp = 'Body Site', x = 'Age (yr)', g3 = 'Gut Region', subj = 'Subject ID',
          day = '2nd-visit', pair = 'Pair #', load = 'Cell load', trt = 'Treatment arm',
          time = 'Time (wk)', decoy = 'Body.Site',
          g = 'Treatment Group', z = 'Read depth (k)')
COLON <- c(grp = 'Site:Body', x = 'pH:water', g3 = 'Region:gut', day = 'visit:2', decoy = 'Site.Body')

# The fixtures with names `map`ped: env holds counts, meta, xd, meta12, and
# what is made from them.
renamed <- function (map) {
  rn <- function (v) { k <- v %in% names(map); v[k] <- map[v[k]]; v }
  e  <- new.env()
  e$counts <- counts; dimnames(e$counts) <- lapply(dimnames(counts), rn)
  e$xd     <- xd;     dimnames(e$xd)     <- lapply(dimnames(xd), rn)
  m <- meta
  for (v in names(m)) if (is.character(m[[v]])) m[[v]] <- rn(m[[v]])
  rownames(m) <- rn(rownames(m)); names(m) <- rn(names(m))
  e$meta <- m
  m <- meta12
  m$g <- rn(m$g); rownames(m) <- rn(rownames(m)); names(m) <- rn(names(m))
  e$meta12 <- m
  local(envir = e, {
    cz   <- counts
    cz[cz < 3] <- 0L
    dm   <- bray(counts)
    adiv <- cbind(shannon = shannon(counts), simpson = simpson(counts))
    ord  <- pcoa(dm)
  })
  e
}

# A call with plain names as the same call with names `map`ped: strings
# that are names, symbols in formulas (and in formulas written as text),
# and the names of list(x = ...).
renamed_call <- function (e, map, in_formula = FALSE) {
  if (is.character(e)) {
    out <- vapply(e, function (s) {
      if (s %in% names(map)) return (map[[s]])
      if (grepl('~', s, fixed = TRUE))
        for (k in names(map)) s <- gsub(paste0('(?<![A-Za-z0-9_.`])', k, '(?![A-Za-z0-9_.`])'),
                                        paste0('`', map[[k]], '`'), s, perl = TRUE)
      s }, '', USE.NAMES = FALSE)
    return (stats::setNames(out, names(e)))
  }
  if (is.name(e))
    return (if (in_formula && as.character(e) %in% names(map)) as.name(map[[as.character(e)]]) else e)
  if (!is.call(e)) return (e)
  if (identical(e[[1L]], as.name('~'))) in_formula <- TRUE
  for (i in seq_along(e)[-1L]) if (!is.null(e[[i]])) e[[i]] <- renamed_call(e[[i]], map, in_formula)
  if (identical(e[[1L]], as.name('list')) && !is.null(names(e))) {
    nm <- names(e); k <- nm %in% names(map); nm[k] <- map[nm[k]]; names(e) <- nm
  }
  e
}

# A result with the `map`ped names back to plain ones (in backticks or
# not; their make.names() forms are marked, so that a result that names
# "Body.Site" for "Body Site" differs), without environments.
plain_names <- function (x, map) {
  p  <- c(stats::setNames(names(map), paste0('`', map, '`')), stats::setNames(names(map), map))
  mk <- make.names(map)
  p  <- c(p, stats::setNames(paste0('MANGLED:', names(map)), mk)[mk != map & !mk %in% map])
  p  <- p[order(-nchar(names(p)))]
  bm <- function (s) { for (i in seq_along(p)) s <- gsub(names(p)[[i]], p[[i]], s, fixed = TRUE); s }
  walk <- function (x) {
    if (is.null(x)) return (NULL)
    if (is.environment(x) || is.function(x) || typeof(x) == 'externalptr') return ('<env>')
    if (is.language(x)) return (bm(paste(deparse(x, width.cutoff = 500L), collapse = ' ')))
    a <- attributes(x)
    if (is.character(x)) x[] <- bm(x)
    if (is.list(x)) { attributes(x) <- NULL; for (i in seq_along(x)) if (!is.null(x[[i]])) x[i] <- list(walk(x[[i]])) }
    else attributes(x) <- NULL
    a <- a[setdiff(names(a), '.Environment')]
    for (n in names(a)) if (n != 'row.names' || is.character(a[[n]])) a[n] <- list(walk(a[[n]]))
    attributes(x) <- a
    x
  }
  walk(x)
}

# Runs `cl` (written with plain names) with plain names and with `map`ped
# ones, and checks: no error, the same result, and plot() and print() of
# it run. Returns the result with the mapped names.
P <- renamed(character(0))
check_same <- function (cl, map, env = renamed(map), info = deparse(cl)[[1L]]) {
  a  <- suppressWarnings(suppressMessages(eval(cl, P)))
  b  <- tryCatch(suppressWarnings(suppressMessages(eval(renamed_call(cl, map), env))),
                 error = function (e) e)
  if (!expect_false(inherits(b, 'error'), info = paste(info, if (inherits(b, 'error')) conditionMessage(b))))
    return (invisible(NULL))
  expect_identical(plain_names(b, map), plain_names(a, map), info = info)
  if (inherits(b, 'mieco')) {
    for (t in attr(b, '.mieco')$plots) {
      grDevices::pdf(NULL)
      ok <- tryCatch({ suppressWarnings(suppressMessages(plot(b, type = t))); TRUE }, error = function (e) conditionMessage(e))
      grDevices::dev.off()
      expect_true(isTRUE(ok), info = paste(info, t, ok))
    }
    expect_silent(utils::capture.output(print(b)))
  }
  invisible(b)
}

N  <- renamed(COLS)
N2 <- renamed(COLON)
A  <- function (x, a) attr(x, a, exact = TRUE)


#--------------------------------------------------------
# The labels: term labels in backticks, columns and
# attributes as they are.
#--------------------------------------------------------
r <- with(N, alpha_lm(adiv, ~ `Body Site` + `Age (yr)`, meta))
expect_identical(A(r, 'values')$name, 'Body Site')
expect_identical(unique(r$term), c('`Body Site`', '`Age (yr)`'))
r <- with(N, da_lm(cz, ~ `Body Site` + `Age (yr)`, meta))
expect_identical(unique(r$covariate), c('(Intercept)', '`Body Site`gb', '`Age (yr)`'))
r <- with(N, alpha_lm(adiv, ~ `Age (yr)` + `Gut Region`, meta, term = 'Gut Region'))
expect_identical(A(r, 'term'), 'Gut Region')
expect_true(startsWith(alpha_plot_sub(r, 'alpha_lm', 'shannon'), 'Gut Region: F = '))

r <- with(N, dbrda(dm, ~ `Body Site` + `Age (yr)`, meta))
expect_identical(rownames(A(r, 'centroids')), c('`Body Site`ga', '`Body Site`gb'))
expect_identical(ord_centroid_labels(rownames(A(r, 'centroids')), list(), list())$labels,
                 c('Body Site = ga', 'Body Site = gb'))
r <- with(N, envfit(ord, meta[, c('Age (yr)', 'Body Site')], permutations = 9))
expect_identical(rownames(r), c('Age (yr)', '`Body Site`ga', '`Body Site`gb'))
expect_identical(r$variable, c('Age (yr)', 'Body Site', 'Body Site'))

r <- with(N, bioenv(dm, ~ `Age (yr)` + `2nd-visit`, meta))
expect_true(all(grepl('Age (yr)|2nd-visit', r$variables)))

txt <- with(N, methods_text(permanova(dm, ~ `Body Site` + `Age (yr)`, meta, permutations = 9)))
expect_true(grepl('permanova(formula = ~`Body Site` + `Age (yr)`, permutations = 9)', txt[['text']], fixed = TRUE))
txt <- with(N, methods_text(permanova(dm, ~ `Body Site`, meta, permutations = 9), 'markdown'))
expect_true(grepl('(`` permanova(formula = ~`Body Site`, permutations = 9) ``;', txt[['text']], fixed = TRUE))
expect_true(grepl('(`bray()`;', txt[['text']], fixed = TRUE))


#--------------------------------------------------------
# A formula written as text: a column's own name is that
# column; a name that is not syntactic, written without
# backticks, is an input error that says to use them.
#--------------------------------------------------------

expect_error(with(N, alpha_lm(adiv, '~ Body Site + `Age (yr)`', meta)), 'backticks, such as ~ `Body Site`', class = 'mieco_input_error')
expect_error(with(N, permanova(dm, '~ Body Site', meta)), 'backticks', class = 'mieco_input_error')
expect_error(with(N, bioenv(dm, '~ Age (yr)', meta)), 'backticks', class = 'mieco_input_error')
expect_error(with(N, backward_select(adiv, '~ Body Site', meta)), 'backticks', class = 'mieco_input_error')
expect_error(with(N, deseq2_lrt(xd, ~ `Treatment Group`, meta12, reduced = '~ Read depth (k)')), 'backticks', class = 'mieco_input_error')
expect_error(with(N2, alpha_lm(adiv, '~ pH:water', meta)), 'such as ~ `pH:water`', class = 'mieco_input_error')
expect_error(with(N2, mantel_regression(dm, formula = ~ pH:water, data = meta)), 'such as ~ `pH:water`', class = 'mieco_input_error')
expect_identical(mieco_check('permanova', list(formula = 'Body Site'), data = N$meta)$formula, '~`Body Site`')
