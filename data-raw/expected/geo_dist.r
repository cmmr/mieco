# Writes tests/full/expected/geo_dist.rds: distances between sites from
# geosphere, geodist and fields, and 200-bit haversine angles from Rmpfr,
# for test-geo_dist.r, so that the tests need no reference package. Run
# from the package root, with the references (and mieco, for the
# comparison printed at the end) installed in REF_LIB:
#
#     REF_LIB=/opt/rlib-geo Rscript data-raw/expected/geo_dist.r
#
# geosphere 1.6-8 (GPL >= 3), fields 18.0 (GPL >= 2) and Rmpfr 1.1-3
# (GPL >= 2) are output only, run as black boxes; their source was not
# read. geodist 0.1.1 is MIT, but only its outputs are used too.
#
# For each set of sites (a matrix of longitude, latitude in degrees), the
# lower triangle of each package's distance matrix, by columns (as
# stats::dist() packs it), in kilometres:
#
# * hav_equatorial: geosphere::distm(fun = distHaversine), the sphere of
#   geosphere's default radius, 6378137 m.
# * hav_mean: the same, with r = 6371008.8 m (mieco's default radius).
# * hav_geodist: geodist(measure = 'haversine') (radius 6378137 m).
# * geodesic: geosphere::distm(fun = distGeo), WGS84 (GeographicLib).
# * geodesic_geodist: geodist(measure = 'geodesic') (GeographicLib).
# * vincenty: geosphere::distm(fun = distVincentyEllipsoid), WGS84; NA
#   where Vincenty's iteration fails (nearly antipodal points).
# * cosines: fields::rdist.earth(miles = FALSE), the spherical law of
#   cosines with radius 6378.388 km.
# * angle: the central angle in radians, from the haversine formula
#   evaluated with 200-bit numbers (Rmpfr): the truth that the double
#   precision formulas are measured against (the haversine distance is
#   angle times the radius).

lib <- Sys.getenv('REF_LIB', unset = '/opt/rlib-geo')
.libPaths(c(lib, .libPaths()))
suppressMessages({
  library(geosphere)
  library(geodist)
  library(fields)
  library(Rmpfr)
})
stopifnot(
  packageVersion('geosphere') == '1.6.8', packageVersion('geodist') == '0.1.1',
  packageVersion('fields') == '18.0', packageVersion('Rmpfr') == '1.1.3' )


#--------------------------------------------------------
# The sets of sites.
#--------------------------------------------------------
set.seed(20261216)

# Uniform on the sphere.
n <- 40
world <- cbind(lon = runif(n, -180, 180), lat = asin(runif(n, -1, 1)) * 180 / pi)
rownames(world) <- sprintf('w%02d', seq_len(n))

# A cluster within a few kilometres.
n <- 20
cluster <- cbind(lon = 19.04 + runif(n, -0.05, 0.05), lat = 47.50 + runif(n, -0.03, 0.03))
rownames(cluster) <- sprintf('c%02d', seq_len(n))

# Edge cases, every pair of which is compared.
edges <- rbind(
  origin       = c(0, 0),
  origin_again = c(0, 0),
  antipode     = c(180, 0),
  near_anti_1  = c(179.999999, 0),
  near_anti_2  = c(-180, 1e-6),
  near_anti_3  = c(-179.9999, 0.0001),
  mid_a        = c(30, 45),
  mid_anti     = c(-150, -45),
  mid_near     = c(-150.000001, -44.999999),
  north_0      = c(0, 90),
  north_100    = c(100, 90),
  south_0      = c(0, -90),
  south_m45    = c(-45, -90),
  near_north   = c(17, 89.999999),
  amer_e       = c(179.9, 10),
  amer_w       = c(-179.9, 10),
  amer_360     = c(180.1, 10),
  wrap_359     = c(359.9, -5),
  wrap_m01     = c(-0.1, -5),
  tiny_0       = c(10, 10),
  tiny_3       = c(10 + 1e-3, 10),
  tiny_6       = c(10, 10 + 1e-6),
  tiny_9       = c(10 + 1e-9, 10 + 1e-9) )
colnames(edges) <- c('lon', 'lat')

sets <- list(world = world, cluster = cluster, edges = edges)


#--------------------------------------------------------
# The references.
#--------------------------------------------------------
lower <- function (m) as.vector(m[lower.tri(m)])

mpfr_angle <- function (p, bits = 200) {
  n   <- nrow(p)
  rad <- Const('pi', bits) / 180
  lon <- mpfr(p[, 1], bits) * rad
  lat <- mpfr(p[, 2], bits) * rad
  out <- numeric(0)
  for (j in seq_len(n - 1)) {
    i  <- (j + 1):n
    a  <- sin((lat[i] - lat[j]) / 2)^2 + cos(lat[i]) * cos(lat[j]) * sin((lon[i] - lon[j]) / 2)^2
    a  <- pmin(a, 1)
    out <- c(out, asNumeric(2 * asin(sqrt(a))))
  }
  out
}

ref <- lapply(sets, function (p) {
  suppressWarnings(suppressMessages(list(
    sites            = p,
    hav_equatorial   = lower(distm(p, fun = distHaversine)) / 1000,
    hav_mean         = lower(distm(p, fun = function (a, b) distHaversine(a, b, r = 6371008.8))) / 1000,
    hav_geodist      = lower(geodist(p, measure = 'haversine')) / 1000,
    geodesic         = lower(distm(p, fun = distGeo)) / 1000,
    geodesic_geodist = lower(geodist(p, measure = 'geodesic')) / 1000,
    vincenty         = lower(distm(p, fun = distVincentyEllipsoid)) / 1000,
    cosines          = lower(rdist.earth(p, miles = FALSE)),
    angle            = mpfr_angle(p) )))
})

versions <- c(
  geosphere = as.character(packageVersion('geosphere')),
  geodist   = as.character(packageVersion('geodist')),
  fields    = as.character(packageVersion('fields')),
  Rmpfr     = as.character(packageVersion('Rmpfr')),
  R         = as.character(getRversion()) )

saveRDS(
  list(sets = ref, versions = versions),
  file.path('tests', 'full', 'expected', 'geo_dist.rds'), version = 2 )
cat('wrote tests/full/expected/geo_dist.rds\n')


#--------------------------------------------------------
# How mieco compares (for the plan and the docs).
#--------------------------------------------------------
if (requireNamespace('mieco', quietly = TRUE)) {
  rel <- function (a, b) ifelse(b == 0, abs(a - b), abs(a / b - 1))
  for (nm in names(ref)) {
    r  <- ref[[nm]]
    p  <- r$sites
    h  <- as.vector(mieco::geo_dist(p, radius = 6378.137))
    hm <- as.vector(mieco::geo_dist(p))
    g  <- as.vector(mieco::geo_dist(p, method = 'geodesic'))
    truth_eq   <- r$angle * 6378.137
    truth_mean <- r$angle * 6371.0088
    cat(sprintf('\n%s (%d pairs)\n', nm, length(h)))
    cat(sprintf('  haversine vs geosphere: max rel %.2g, max abs %.2g km\n',
                max(rel(h, r$hav_equatorial)), max(abs(h - r$hav_equatorial))))
    cat(sprintf('  haversine vs geodist:   max rel %.2g, max abs %.2g km\n',
                max(rel(h, r$hav_geodist)), max(abs(h - r$hav_geodist))))
    cat(sprintf('  mean radius vs geosphere: max rel %.2g\n', max(rel(hm, r$hav_mean))))
    cat(sprintf('  haversine vs 200-bit: mieco max abs %.2g km, geosphere %.2g km, geodist %.2g km\n',
                max(abs(h - truth_eq)), max(abs(r$hav_equatorial - truth_eq)),
                max(abs(r$hav_geodist - truth_eq))))
    cat(sprintf('  geodesic vs distGeo: max rel %.2g, max abs %.2g km; vs geodist max abs %.2g km\n',
                max(rel(g, r$geodesic)), max(abs(g - r$geodesic)),
                max(abs(g - r$geodesic_geodist))))
    ok <- !is.na(r$vincenty)
    cat(sprintf('  geodesic vs Vincenty: max abs %.2g km (%d pairs failed to converge)\n',
                max(abs(g[ok] - r$vincenty[ok])), sum(!ok)))
    big <- r$cosines > 1
    cat(sprintf('  haversine (6378.388) vs rdist.earth, pairs > 1 km: max rel %.2g\n',
                max(rel(as.vector(mieco::geo_dist(p, radius = 6378.388))[big], r$cosines[big]))))
  }
}
