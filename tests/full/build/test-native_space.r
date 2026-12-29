# geo_dist(), dbmem() and moran_i(), as the C core runs them by name, against the R
# functions (plans/core_remaining.md).
source('../native_forms.r', local = TRUE)
expect_true(all(c('geo_dist', 'dbmem', 'moran_i') %in% native_functions()))
agree <- function (cases, info = NULL) expect_identical(native_differ(cases), character(0), info = info)

# Fixed numbers, not R's generator: 12 sites.
n    <- 12L
wave <- function (k, m = 97) ((seq_len(n) * k) %% m) / m
ids  <- sprintf('S%02d', seq_len(n))
xy   <- cbind(lon = 360 * wave(31) - 180, lat = 170 * wave(13) - 85)
rownames(xy) <- ids
flat <- cbind(a = 10 * wave(29), b = 7 * wave(17), c = wave(53))
rownames(flat) <- ids
meta <- data.frame(
  row.names = ids, lon = xy[, 1L], lat = xy[, 2L], Longitude = xy[, 1L] + 180, Latitude = xy[, 2L], east = flat[, 1L], north = flat[, 2L], n = 1:n, word = rep(c('b', 'a', 'c'), n / 3),
  gap = replace(xy[, 2L], 4L, NA), lost = replace(xy[, 1L], c(2L, 7L), NA), day = as.Date('2024-02-01') + 1:n, flag = wave(7) > 0.5, same = 2, none = NA_real_, inf = replace(xy[, 1L], 3L, Inf), stringsAsFactors = FALSE )
meta$fac <- factor(meta$word)
turned   <- function (x) x[rev(seq_len(nrow(x))), , drop = FALSE]
pair     <- function (a, b, ...) unname(cbind(a, b, ...))

spaces <- list(
  matrix = xy, bare = unname(xy), frame = as.data.frame(xy), bare_frame = data.frame(lon = xy[, 1L], lat = xy[, 2L]), unnamed = unname(as.data.frame(xy)), no_cols = `colnames<-`(xy, NULL), no_rows = `rownames<-`(xy, NULL),
  whole = round(xy), ints = `storage.mode<-`(round(xy), 'integer'), numbered = data.frame(xy, row.names = 2:13), counted = data.frame(xy, row.names = as.character(1:12)), twice = `rownames<-`(xy, rep('a', n)), na_row = `rownames<-`(xy, replace(ids, 3L, NA)),
  swapped = xy[, 2:1], swapped_bare = unname(xy[, 2:1]), swapped_frame = as.data.frame(xy[, 2:1]), xs = `colnames<-`(xy, c('x', 'y')), ys = `colnames<-`(xy, c('y', 'x')), lng = `colnames<-`(xy, c('Lng.', ' LATITUDE_2')), y2 = `colnames<-`(xy, c('site', 'X.1')),
  latex = `colnames<-`(xy, c('a', 'Longest')), gap = replace(xy, 3L, NA), gaps = replace(xy, c(3, 5, 17), NaN), many = replace(xy, 1:8, NA), few = replace(xy, 1:11, NA), nearly = replace(xy, 1:10, NA), all_na = xy * NA, gap_bare = replace(unname(xy), 20L, NA), gap_frame = data.frame(replace(xy, 13L, NA)),
  inf = replace(xy, 2L, Inf), both = replace(xy, 2:3, c(NA, -Inf)), utm = xy * 1e4, far = replace(xy, 2L, 361), polar = replace(xy, 14L, 91), poles = replace(xy, 14:16, c(-91, 95, 200)), like = pair(c(10, 20), c(100, 30)), west = replace(xy, 1:2, c(-181, -200)),
  east = pair(c(0, 180, 360, 359.9), c(0, 0, 0, 90)), one = xy[1L, , drop = FALSE], two = xy[1:2, ], none = xy[0L, ], one_col = xy[, 1L, drop = FALSE], three = cbind(xy, z = 1), no_col = xy[, 0L], text = `dim<-`(rep('a', 24), c(12, 2)), words = data.frame(lon = 'a', lat = 1), flags = xy > 0,
  flags_frame = data.frame(lon = c(TRUE, FALSE), lat = 1:2), dates = data.frame(lon = meta$day, lat = 1), factor = data.frame(lon = meta$fac, lat = 1), na_flags = matrix(NA, 3, 2),
  names = c('lon', 'lat'), capitals = c('Longitude', 'Latitude'), named = c(x = 'lon', y = 'lat'), back = c('lat', 'lon'), back_long = c('Latitude', 'Longitude'), plain = c('n', 'gap'), gap_name = c('lost', 'gap'), again = c('n', 'n'), again_lat = c('lat', 'lat'), not = c('lon', 'z'), nots = c('p', 'q'),
  name = 'lon', names3 = c('lon', 'lat', 'n'), na_name = c('lon', NA), all_na_name = c(NA_character_, NA), no_name = character(0), empty = c('', 'lat'), text_col = c('lon', 'word'), fac_col = c('fac', 'lat'), day_col = c('day', 'lat'), none_col = c('none', 'lat'), inf_col = c('inf', 'lat'), flag_col = c('lon', 'flag'),
  vector = xy[, 1L], int = 1:3, null = NULL, na = NA, list = list(1, 2), columns = list(lon = 1:3, lat = 1:3), array = array(1:8, c(2, 2, 2)), row = array(1:3), fn_text = factor(c('lon', 'lat')), dist = stats::dist(xy), geo = structure(1:3, Size = 3L, class = 'dist'), flag = TRUE, formula = ~ lon + lat,
  matrix_names = matrix(c('lon', 'lat'), 1) )
if (requireNamespace('Matrix', quietly = TRUE)) spaces$S4 <- Matrix::Matrix(xy)
datas <- list(meta = meta, turned = turned(meta), bare = `rownames<-`(meta, NULL), numbered = `rownames<-`(meta, 11:22), few = meta[1:2, ], one = meta[1L, ], matrix = as.matrix(meta[c('lon', 'lat', 'n', 'gap')]), bare_matrix = unname(as.matrix(meta[c('lon', 'lat')])), list = as.list(meta), null = NULL, text = 'a',
              vector = 1:12, sample = cbind(.sample = ids, `rownames<-`(meta, NULL)), twice = cbind(meta['lon'], meta[c('lat', 'lon')], n = 1:n), none = meta[0L, ], unnamed = unname(meta), columnless = meta[, 0L], factor = meta$fac, flag = NA)

geo <- function (...) c(list('geo_dist'), list(...))
agree(lapply(spaces, function (s) geo(space = s)))
agree(lapply(spaces, function (s) geo(space = s, data = meta)))
agree(lapply(spaces, function (s) geo(space = s, data = turned(meta), method = 'geodesic', units = 'm')))
for (s in list(c('lon', 'lat'), c('lost', 'gap'), c('lat', 'lon'), 1:3, xy)) agree(lapply(datas, function (d) geo(space = s, data = d)))
for (a in c('method', 'units', 'radius', 'cpus', 'data')) agree(native_cases('geo_dist', list(space = xy), a), info = a)
for (a in c('radius', 'units')) agree(native_cases('geo_dist', list(space = xy, method = 'geodesic'), a), info = a)
agree(list(hav = geo(space = xy, method = 'hav'), geod = geo(space = xy, method = 'geod'), G = geo(space = xy, method = 'G'), k = geo(space = xy, units = 'k'), radii = geo(space = xy, radius = 6378137), sci = geo(space = xy, radius = 1.5e12), odd = geo(space = xy, radius = 123456.789),
           small = geo(space = xy, radius = 1e-3, units = 'm'), int = geo(space = xy, radius = 6371L), named = geo(space = xy, radius = c(earth = 6371)), edge = geo(space = xy, radius = 1e5), none = list('geo_dist'), data = geo(data = meta), order = geo(space = 'a', method = 'x', radius = -1), rad = geo(space = NULL, radius = -1)))

# dbmem() ---------------------------------------------------------------------
W      <- outer(seq_len(n), seq_len(n), function (i, j) ((i * 7 + j * 7) %% 5) * (i != j))
dimnames(W) <- list(ids, ids)
near   <- stats::dist(flat)
places <- c(spaces, list(
  flat = flat, flat_bare = unname(flat), flat_frame = as.data.frame(flat), line = flat[, 1L, drop = FALSE], columns_of = c('east', 'north'), column = 'east', near = near, near_bare = stats::dist(unname(flat)), near_int = structure(rep(1:3, 22), Size = 12L, class = 'dist'), clustered = bray(round(flat * 10) + 1, clust = 'average'),
  bray = bray(round(flat * 10) + 1), geo_d = geo_dist(xy), square = W, square_bare = unname(W), square_frame = as.data.frame(W), square_ints = `storage.mode<-`(W, 'integer'), square_flags = W > 1, square_text = matrix('a', 3, 3), square_neg = replace(W, 2L, -1), square_na = replace(W, 2L, NA), square_diag = `diag<-`(W, NA), square_inf = replace(W, 2L, Inf),
  square_zero = W * 0, square_rows = `colnames<-`(W, NULL), square_cols = `rownames<-`(W, NULL), square_other = `colnames<-`(W, rev(ids)), island = { w <- W; w[3L, ] <- w[, 3L] <- 0; w }, islands = { w <- W; w[3:4, ] <- w[, 3:4] <- 0; w }, uneven = W * (row(W) < col(W)), square_two = W[1:2, 1:2], square_three = W[1:3, 1:3], square_one = W[1L, 1L, drop = FALSE], square_none = W[0L, 0L],
  same_place = flat[c(1, 2, 3, 3, 4), ], same_bare = unname(flat[c(1, 2, 3, 3, 4), ]), one_place = flat[rep(1L, 5L), ], huge = flat * 1e200, big = flat * 1e160, d_na = replace(near, 2L, NA), d_neg = replace(near, 2L, -1), d_text = structure(letters[1:3], Size = 3L, class = 'dist'), d_bad = structure(1:4, Size = 3L, class = 'dist'), d_none = structure(numeric(0), Size = 1L, class = 'dist'),
  d_no_size = structure(1:3, class = 'dist'), d_two = stats::dist(flat[1:2, ]), d_labels = structure(as.double(1:3), Size = 3L, Labels = c('a', 'b', 'c'), class = 'dist'), d_flags = structure(c(TRUE, TRUE, FALSE), Size = 3L, class = 'dist'), three_sites = flat[1:3, ], chain = cbind(c(1:5, 20:24), 0), grid = as.matrix(expand.grid(1:4, 1:4)) ))
mem <- function (...) c(list('dbmem'), list(...))
agree(lapply(places, function (s) mem(space = s)))
agree(lapply(places, function (s) mem(space = s, data = meta, autocor = 'all')))
agree(lapply(places, function (s) mem(space = s, data = `rownames<-`(meta, NULL), autocor = 'neg', threshold = 5)))
for (s in list(c('east', 'north'), 'east', c('gap', 'lon'), 1:3, near)) agree(lapply(datas, function (d) mem(space = s, data = d)))
for (a in c('autocor', 'threshold', 'cpus', 'data')) agree(native_cases('dbmem', list(space = flat), a), info = a)
agree(unlist(lapply(c('p', 'n', 'neg', 'non', 'a', 'all', 'non-null', 'ALL'), function (k) lapply(list(flat = flat, chain = places$chain, grid = places$grid, near = near), function (s) mem(space = s, autocor = k))), recursive = FALSE))
agree(unlist(lapply(c(0.001, 0.5, 1, 1.0000001, 3, 14, 15, 100, 12345678), function (t) lapply(list(flat = flat, chain = places$chain, grid = places$grid, near = near), function (s) mem(space = s, threshold = t))), recursive = FALSE))
agree(list(none = list('dbmem'), data = mem(data = meta), order = mem(autocor = 'x'), after = mem(space = NULL, threshold = -1), cpus = mem(space = flat, cpus = 2L)))

# moran_i() -------------------------------------------------------------------
v  <- stats::setNames(wave(37), ids)
xs <- list(named = v, bare = unname(v), back = rev(v), ints = 1:n, flags = v > 0.5, words = meta$word, factor = meta$fac, date = meta$day, few = v[1:5], more = c(v, extra = 1), empty = numeric(0), na = replace(v, 3L, NA), nas = replace(unname(v), 3:9, NaN), inf = replace(v, 2L, Inf), same = v * 0 + 3, twice = stats::setNames(v, rep('a', n)),
           other = stats::setNames(v, letters[1:12]), column = 'n', lat = 'lat', gap = 'gap', lost = 'lost', word = 'word', fac = 'fac', day = 'day', flag = 'flag', same_col = 'same', none = 'none', inf_col = 'inf', not = 'z', na_name = NA_character_, two = c('n', 'lat'), null = NULL, matrix = matrix(v), list = as.list(v), na1 = NA, one = 1, tiny = v * 1e-170, big = v * 1e120, offset = v + 1e9 )
mor <- function (...) c(list('moran_i'), list(...), list(permutations = 19))
for (s in list(flat, near, unname(W), W, c('east', 'north'))) for (d in list(NULL, meta, `rownames<-`(turned(meta), NULL)))
  agree(lapply(xs, function (x) mor(x = x, space = s, data = d)))
agree(lapply(places, function (s) mor(x = v, space = s)))
agree(lapply(places, function (s) mor(x = 'n', space = s, data = meta, style = 'binary', alternative = 'less')))
agree(lapply(places, function (s) mor(x = unname(v), space = s, data = `rownames<-`(meta, NULL), style = 'none', alternative = 'two.sided', seed = 3)))
for (s in list(c('east', 'north'), near, unname(W))) for (x in list('n', v, unname(v))) agree(lapply(datas, function (d) mor(x = x, space = s, data = d)))
styles <- c('row', 'binary', 'variance', 'none', 'r', 'b', 'v')
agree(unlist(lapply(styles, function (k) lapply(places[c('flat', 'near', 'square', 'island', 'islands', 'uneven', 'square_three', 'three_sites', 'grid', 'chain')], function (s) { k_n <- if (is.null(dim(s))) 12L else nrow(s); mor(x = (seq_len(k_n) * 7) %% 5, space = s, style = k, alternative = 'two.sided') })), recursive = FALSE))
for (a in c('seed', 'cpus', 'data')) agree(native_cases('moran_i', list(x = v, space = flat, permutations = 9), a), info = a)
agree(native_cases('moran_i', list(x = v, space = flat), 'permutations', c(NATIVE_BAD, list(
  rows = rbind(12:1, c(2:12, 1L)), one = rbind(1:12), short = rbind(1:11), again = rbind(rep(1, 12)), wide = rbind(c(1:11, 13)), none = matrix(0L, 0L, 12L), part = rbind(1:12 + 0.5), text = matrix('a', 1, 12), much = 2e8 ))))
agree(list(none = list('moran_i'), x = list('moran_i', x = v), space = list('moran_i', space = flat), nulls = list('moran_i', x = NULL, space = NULL), many = list('moran_i', x = v, space = flat, cpus = 2L), less = mor(x = 1:12, space = flat, alternative = 'l'), g = mor(x = v, space = W, alternative = 'g', seed = 5L)))
