# geo_dist().
# Fixtures: data-raw/expected/geo_dist.r (geosphere 1.6-8's distHaversine(),
# distGeo() and distVincentyEllipsoid(), geodist 0.1.1's haversine and
# geodesic, fields 18.0's rdist.earth(), and 200-bit haversine angles from
# Rmpfr 1.1-3), in kilometres, packed as stats::dist() packs them.

fx <- readRDS(file.path('expected', 'geo_dist.rds'))

plain <- function (d) as.vector(unclass(d))

# |a - b| within a relative `rel` of b, or an absolute `abs` (km).
near <- function (a, b, rel, abs = 0) all(abs(a - b) <= pmax(rel * abs(b), abs))


#--------------------------------------------------------
# Parity with the references, every set of sites.
#--------------------------------------------------------
for (nm in names(fx$sets)) {
  r <- fx$sets[[nm]]
  p <- r$sites

  h  <- plain(geo_dist(p, radius = 6378.137))
  hm <- plain(geo_dist(p))
  g  <- plain(geo_dist(p, method = 'geodesic'))

  # The 200-bit haversine: mieco to rounding, everywhere.
  expect_true(near(h,  r$angle * 6378.137,  1e-14, 1e-11), info = nm)
  expect_true(near(hm, r$angle * 6371.0088, 1e-14, 1e-11), info = nm)

  # geosphere and geodist, at their radius and at the mean radius, except
  # within 0.01 degrees of an antipode, where their formulas lose digits
  # (they are off by up to 0.11 m there; mieco is held to the 200-bit
  # values above).
  ok <- r$angle < pi - 0.01 * pi / 180
  expect_true(near(h[ok],  r$hav_equatorial[ok], 1e-11, 1e-9), info = nm)
  expect_true(near(h[ok],  r$hav_geodist[ok],    1e-11, 1e-9), info = nm)
  expect_true(near(hm[ok], r$hav_mean[ok],       1e-11, 1e-9), info = nm)
  expect_true(near(h[!ok], r$hav_equatorial[!ok], 0, 2e-4), info = nm)

  # The geodesic: GeographicLib's, as geosphere's distGeo() and geodist's.
  expect_true(near(g, r$geodesic,         1e-13, 1e-11), info = nm)
  expect_true(near(g, r$geodesic_geodist, 1e-13, 1e-11), info = nm)

  # Vincenty's ellipsoid formula, where it converges: within 0.2 m, and
  # 0.2 mm for pairs at least 1 km apart and away from antipodes. (Near an
  # antipode, geosphere's distVincentyEllipsoid() gives 0 for two points
  # 0.11 m apart.)
  v <- !is.na(r$vincenty)
  expect_true(near(g[v], r$vincenty[v], 0, 2e-4), info = nm)
  v <- v & ok & r$geodesic > 1
  expect_true(near(g[v], r$vincenty[v], 0, 2e-7), info = nm)

  # The law of cosines (fields::rdist.earth(), radius 6378.388 km), away
  # from short distances, where it loses digits.
  big <- r$cosines > 1
  expect_true(near(plain(geo_dist(p, radius = 6378.388))[big], r$cosines[big], 1e-8), info = nm)

  # Metres.
  expect_true(near(plain(geo_dist(p, radius = 6378.137, units = 'm')), h * 1000, 1e-15, 1e-12), info = nm)
  expect_true(near(plain(geo_dist(p, method = 'geodesic', units = 'm')), g * 1000, 1e-15, 1e-12), info = nm)

  # The same for any number of threads.
  for (cpus in c(2L, 4L)) {
    expect_identical(plain(geo_dist(p, cpus = cpus)), hm, info = nm)
    expect_identical(plain(geo_dist(p, method = 'geodesic', cpus = cpus)), g, info = nm)
  }
}


#--------------------------------------------------------
# Threads, and rounds of pairs (2^20 geodesic pairs a
# round): enough sites for both. Every pair is the pair of
# the same sites computed on their own.
#--------------------------------------------------------
local({
  set.seed(1)
  n <- 1500
  p <- cbind(runif(n, -180, 180), asin(runif(n, -1, 1)) * 180 / pi)
  rownames(p) <- paste0('s', seq_len(n))
  h1 <- geo_dist(p[1:400, ], cpus = 1L)
  for (cpus in c(2L, 4L)) expect_identical(geo_dist(p[1:400, ], cpus = cpus), h1)
  g4  <- as.matrix(geo_dist(p, method = 'geodesic', cpus = 4L))
  sub <- c(1:3, 700:705, 1105:1112, 1446:1500)  # round 2 starts in column 1111
  expect_identical(g4[sub, sub], as.matrix(geo_dist(p[sub, ], method = 'geodesic', cpus = 1L)))
  h4  <- as.matrix(geo_dist(p, cpus = 4L))
  expect_identical(h4[sub, sub], as.matrix(geo_dist(p[sub, ], cpus = 1L)))
})


#--------------------------------------------------------
# Edge cases.
#--------------------------------------------------------
e <- fx$sets$edges$sites
m <- as.matrix(geo_dist(e))
G <- as.matrix(geo_dist(e, method = 'geodesic'))
R <- 6371.0088

# Identical points, and every longitude at a pole: exactly 0.
expect_identical(m['origin', 'origin_again'], 0)
expect_identical(m['north_0', 'north_100'], 0)
expect_identical(m['south_0', 'south_m45'], 0)
expect_identical(G['origin', 'origin_again'], 0)
expect_identical(G['north_0', 'north_100'], 0)

# Antipodes: half a great circle; the geodesic's is the half meridian
# between the poles, and the equatorial half circle is longer.
expect_equal(m['origin', 'antipode'], pi * R, tolerance = 1e-15)
expect_equal(m['mid_a', 'mid_anti'], pi * R, tolerance = 1e-15)
expect_equal(m['north_0', 'south_0'], pi * R, tolerance = 1e-15)
expect_equal(G['north_0', 'south_0'], 20003.931458625, tolerance = 1e-12)
expect_equal(G['origin', 'antipode'], 20003.931458625, tolerance = 1e-12)

# Across the antimeridian, and with 0..360 longitudes.
expect_equal(m['amer_e', 'amer_w'], m['amer_e', 'amer_360'], tolerance = 1e-12)
expect_true(m['amer_e', 'amer_w'] < 25)
expect_true(m['wrap_359', 'wrap_m01'] < 1e-9)
shift <- e
shift[, 'lon'] <- ifelse(shift[, 'lon'] < 0, shift[, 'lon'] + 360, shift[, 'lon'])
expect_true(near(plain(geo_dist(shift)), plain(geo_dist(e)), 1e-12, 1e-9))
expect_true(near(plain(geo_dist(shift, method = 'geodesic')), plain(geo_dist(e, method = 'geodesic')), 1e-12, 1e-9))

# Tiny separations keep their relative precision.
expect_equal(m['tiny_0', 'tiny_6'], R * (e['tiny_6', 'lat'] - e['tiny_0', 'lat']) * pi / 180, tolerance = 1e-12)

# Symmetry and the zero diagonal.
expect_identical(m, t(m))
expect_identical(G, t(G))

# Two sites; a site given twice.
expect_identical(attr(geo_dist(e[1:2, ]), 'Size'), 2L)
expect_identical(plain(geo_dist(e[c(1, 1), ])), 0)


#--------------------------------------------------------
# The result.
#--------------------------------------------------------
sites <- rbind(
  Budapest    = c(19.04, 47.50),
  Vienna      = c(16.37, 48.21),
  Ulaanbaatar = c(106.92, 47.92) )
d <- geo_dist(sites)
expect_inherits(d, 'dist')
expect_true(is_mieco(d, 'dist'))
expect_identical(attr(d, 'Size'), 3L)
expect_identical(attr(d, 'Labels'), rownames(sites))
expect_identical(attr(d, 'method'), 'haversine')
expect_identical(attr(d, 'radius'), 6371.0088)
expect_identical(attr(d, 'units'), 'km')
expect_identical(get_mieco(d, 'title'), 'Haversine Distance')
d <- geo_dist(sites, method = 'geodesic', units = 'm')
expect_identical(attr(d, 'method'), 'geodesic')
expect_null(attr(d, 'radius'))
expect_identical(attr(d, 'units'), 'm')
expect_identical(get_mieco(d, 'title'), 'Geodesic Distance')
expect_identical(get_mieco(d, 'fn'), 'geo_dist')

# Prefixes.
expect_identical(no_mieco(geo_dist(sites, method = 'geod')), no_mieco(geo_dist(sites, method = 'geodesic')))
expect_identical(plain(geo_dist(sites, units = 'k')), plain(geo_dist(sites)))


#--------------------------------------------------------
# The input forms give the same distances.
#--------------------------------------------------------
meta <- data.frame(site = rownames(sites), Long = sites[, 1], Lat = sites[, 2], row.names = rownames(sites))
ref  <- geo_dist(sites)
expect_identical(plain(geo_dist(c('Long', 'Lat'), data = meta)), plain(ref))
expect_identical(attr(geo_dist(c('Long', 'Lat'), data = meta), 'Labels'), rownames(sites))
expect_identical(plain(geo_dist(meta[c('Long', 'Lat')])), plain(ref))
expect_identical(attr(geo_dist(meta[c('Long', 'Lat')]), 'Labels'), rownames(sites))
expect_identical(plain(geo_dist(c('Long', 'Lat'), data = as.matrix(meta[-1]))), plain(ref))
expect_identical(plain(geo_dist(unname(sites))), plain(ref))

# No labels from automatic row names.
expect_null(attr(geo_dist(data.frame(lon = sites[, 1], lat = sites[, 2], row.names = NULL)), 'Labels'))
expect_null(attr(geo_dist(c('lon', 'lat'), data = data.frame(lon = sites[, 1], lat = sites[, 2], row.names = NULL)), 'Labels'))
expect_null(attr(geo_dist(unname(sites)), 'Labels'))

# Integer coordinates.
expect_identical(plain(geo_dist(cbind(c(0L, 90L), c(0L, 0L)))), pi / 2 * R)


#--------------------------------------------------------
# Missing coordinates: the site is left out, with a warning.
#--------------------------------------------------------
na <- rbind(sites, Nowhere = c(NA, 10), Elsewhere = c(5, NaN))
expect_warning(d <- geo_dist(na), class = 'mieco_na_dropped')
expect_identical(attr(d, 'Labels'), rownames(sites))
expect_identical(plain(d), plain(ref))
w <- tryCatch(geo_dist(na), warning = function (w) w)
expect_identical(w$samples, c('Nowhere', 'Elsewhere'))
expect_true(grepl('2 samples', conditionMessage(w)))
meta_na <- rbind(meta, data.frame(site = 'x', Long = 1, Lat = NA, row.names = 'x'))
w <- tryCatch(geo_dist(c('Long', 'Lat'), data = meta_na), warning = function (w) w)
expect_inherits(w, 'mieco_na_dropped')
expect_identical(w$columns, c('Long', 'Lat'))
expect_true(grepl("`data` columns 'Long', 'Lat'", conditionMessage(w), fixed = TRUE))
expect_error(geo_dist(cbind(c(NA, NA), c(1, 2))), class = 'mieco_na_error')
expect_error(suppressWarnings(geo_dist(cbind(c(NA, 1), c(1, 2)))), 'at least 2 sites')


#--------------------------------------------------------
# Invalid arguments, with their messages.
#--------------------------------------------------------
expect_error(geo_dist(), '`space` is required')
expect_error(geo_dist(NULL), '`space` is required')
swapped <- sites[, 2:1]
colnames(swapped) <- c('lat', 'lon')
expect_error(geo_dist(swapped), 'latitude first')
expect_error(geo_dist(meta[c('Lat', 'Long')]), "Swap them: space\\[, 2:1\\]")
expect_error(geo_dist(c('Lat', 'Long'), data = meta), "space = c\\('Long', 'Lat'\\)")
expect_error(geo_dist(data.frame(Depth = 1:3, Longitude = 1:3)), 'latitude first')
expect_error(geo_dist(data.frame(y = 1:3, x = 1:3)), 'latitude first')
expect_error(geo_dist(cbind(c(10, 20), c(100, 30))), 'look\\s+swapped')
expect_error(geo_dist(cbind(c(100, 120), c(100, 30))), 'within \\[-90, 90\\]; 1 are not')
expect_error(geo_dist(cbind(c(-190, 20), c(10, 30))), 'below -180')
expect_error(geo_dist(cbind(c(500000, 510000), c(5200000, 5210000))), 'Projected coordinates')
expect_error(geo_dist(cbind(c(1, Inf), c(1, 2))), 'must be finite')
expect_error(geo_dist(data.frame(lon = c('a', 'b'), lat = 1:2)), 'must be numeric')
expect_error(geo_dist(cbind(1:3)), 'two columns, longitude then latitude, not 1')
expect_error(geo_dist(cbind(1:3, 1:3, 1:3)), 'not 3')
expect_error(geo_dist(geo_dist(sites)), 'already distances')
expect_error(geo_dist(sites[, 1], sites[, 2]), 'geo_dist\\(cbind\\(lon, lat\\)\\)')
expect_error(geo_dist(c(1, 2)), 'must be longitudes and latitudes')
expect_error(geo_dist(c('Long', 'Lat')), '`data` is not given')
expect_error(geo_dist('Long', data = meta), 'two columns of `data`')
expect_error(geo_dist(c('Long', 'Height'), data = meta), "not in `data`: 'Height'")
expect_error(geo_dist(c('Long', 'Lat'), data = list(Long = 1, Lat = 2)), '`data` must be a data.frame')
expect_error(geo_dist(sites[1, , drop = FALSE]), 'at least 2 sites')
expect_error(geo_dist(sites, radius = 6378137), 'divide by 1000')
expect_error(geo_dist(sites, radius = 0), 'positive number, in kilometres')
expect_error(geo_dist(sites, radius = c(1, 2)), 'positive number')
expect_error(geo_dist(sites, radius = NA), 'positive number')
expect_error(geo_dist(sites, radius = '6371'), 'positive number')
expect_error(geo_dist(sites, method = 'geodesic', radius = 6371), 'WGS84')
expect_error(geo_dist(sites, method = 'vincenty'), '`method` must be "haversine" or "geodesic"')
expect_error(geo_dist(sites, method = NA), '`method` must be')
expect_error(geo_dist(sites, units = 'mi'), '`units` must be "km" or "m"')
expect_error(geo_dist(sites, cpus = 0), '`cpus`')


#--------------------------------------------------------
# What takes it: mantel(), moran_i(), dbmem().
#--------------------------------------------------------
pts <- fx$sets$cluster$sites
geo <- geo_dist(pts)
x   <- pts[, 1] * 3 + pts[, 2]
mt  <- mantel(stats::dist(x), geo, permutations = 9L)
expect_true(is_mieco(mt, 'test'))
expect_true(grepl('Geodesic Distance and Haversine Distance',
                  get_mieco(mantel(geo_dist(pts, method = 'geodesic'), geo, permutations = 9L), 'title'), fixed = TRUE))
expect_equal(unname(mt$statistic), cor(as.vector(stats::dist(x)), plain(geo)), tolerance = 1e-12)
expect_true(is_mieco(moran_i(stats::setNames(x, rownames(pts)), geo, permutations = 9L), 'test'))
mem <- dbmem(geo)
expect_identical(rownames(mem), rownames(pts))
