# (Validation tier. The build tier's tests/full/build/test-geo_dist.r has the rest.)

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
