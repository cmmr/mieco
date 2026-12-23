# (Build tier. The validation tier's tests/full/validation/test-geo_dist.r has the rest.)

# geo_dist().
# Fixtures: data-raw/expected/geo_dist.r (geosphere 1.6-8's distHaversine(),
# distGeo() and distVincentyEllipsoid(), geodist 0.1.1's haversine and
# geodesic, fields 18.0's rdist.earth(), and 200-bit haversine angles from
# Rmpfr 1.1-3), in kilometres, packed as stats::dist() packs them.

fx <- readRDS(file.path('..', 'expected', 'geo_dist.rds'))

plain <- function (d) as.vector(unclass(d))

# |a - b| within a relative `rel` of b, or an absolute `abs` (km).
near <- function (a, b, rel, abs = 0) all(abs(a - b) <= pmax(rel * abs(b), abs))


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
# (Integers give what the same doubles give; a quarter of the equator,
# to rounding: the trigonometry of macOS's maths library differs in the
# last bits.)
expect_identical(plain(geo_dist(cbind(c(0L, 90L), c(0L, 0L)))), plain(geo_dist(cbind(c(0, 90), c(0, 0)))))
expect_equal(plain(geo_dist(cbind(c(0L, 90L), c(0L, 0L)))), pi / 2 * R, tolerance = 1e-14)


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
