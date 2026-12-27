# Great-Circle and Geodesic Distances Between Sites

Distances between sampling sites from their longitudes and latitudes, as
a distance matrix that
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
[`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md),
[`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) and
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) take as it
is: along a great circle of a sphere (the haversine formula, the
default), or along the geodesic of the WGS84 ellipsoid (Karney's
algorithm, as `geosphere::distGeo()` and
`geodist(measure = "geodesic")`). In kilometres by default. Computed in
parallel C.

## Usage

``` r
geo_dist(
  space,
  data = NULL,
  method = "haversine",
  radius = 6371.0088,
  units = "km",
  cpus = n_cpus()
)
```

## Arguments

- space:

  The sites' positions, **longitude first, then latitude**, in decimal
  degrees (east and north positive), one row per site:

  - a data frame or a numeric matrix with two columns; or

  - with `data`, the names of its two columns, such as
    `c('Long', 'Lat')`.

  For two vectors, give `cbind(lon, lat)`. Longitudes may run from -180
  to 180 or from 0 to 360. The result's labels are the row names of
  `space` (or of `data`), unless those are just row numbers.

- data:

  Optional sample metadata: a data frame with one row per site, whose
  columns `space` names. Default: `NULL`. A site with a missing value
  (`NA`) in either coordinate is left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- method:

  `'haversine'` (the default): the great-circle distance on a sphere of
  radius `radius`. `'geodesic'`: the shortest distance on the WGS84
  ellipsoid. Unique prefixes are accepted. See **Methods**.

- radius:

  For `method = 'haversine'`: the sphere's radius, **in kilometres**
  whatever `units` is. Default: `6371.0088`, the Earth's mean radius.
  `6378.137` (the equatorial radius) gives geosphere's and geodist's
  haversine distances. Not used by the geodesic (giving it then is an
  error).

- units:

  The units of the distances: `'km'` (the default) or `'m'`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`dist`: a `dist` object of the distances between the sites, in `units`,
labelled with the sites' names when they have them, with attributes
`method` (`'haversine'` or `'geodesic'`), `radius` (the haversine's, in
km) and `units`.

## Details

**Methods**

- **Haversine:** the length of the shorter arc of the great circle
  through the two sites, on a sphere of radius \\R\\. For latitudes
  \\\phi_1, \phi_2\\ and a difference of longitudes \\\Delta\lambda\\,
  \$\$a = \sin^2\frac{\phi_2 - \phi_1}{2} + \cos\phi_1 \cos\phi_2
  \sin^2\frac{\Delta\lambda}{2}, \quad d = 2R \arcsin\sqrt{a}\$\$
  (Sinnott 1984). mieco computes \\d = 2R\\\mathrm{atan2}(\sqrt{a},
  \sqrt{b})\\, with \\b = 1 - a\\ formed as \\\sin^2\frac{\phi_1 +
  \phi_2}{2} + \cos\phi_1 \cos\phi_2 \cos^2\frac{\Delta\lambda}{2}\\
  (the same formula, to the antipode of the second site), a sum of terms
  that are never negative: so the distance has full precision at every
  separation, from identical sites (exactly 0) to antipodes (\\\pi R\\),
  where [`asin()`](https://rdrr.io/r/base/Trig.html) and \\1 - a\\ lose
  up to half the digits.

- **Geodesic:** the shortest path on the WGS84 ellipsoid (semi-major
  axis 6378.137 km, flattening 1/298.257223563), the datum of GPS
  coordinates, by Karney's (2013) algorithm, accurate to about 15
  nanometres for any two points, antipodes included. The code is
  GeographicLib's own (C library 2.2.0, MIT licence), as in geosphere
  and geodist.

The sphere's distances differ from the ellipsoid's by up to about 0.5%
(shorter north to south near the equator, longer near the poles). That
is far below anything a Mantel test, a correlogram or a distance-decay
slope can see, so the haversine, which most papers report, is the
default. Choose the geodesic to match `geosphere::distGeo()` or
`geodist(measure = "geodesic")`.

**The radius.** No sphere fits the Earth everywhere. The default, the
mean radius \\R_1 = (2a + b)/3\\ of the WGS84 ellipsoid (6371.0088 km,
as the IUGG recommends; Moritz 2000), keeps the haversine closest to the
geodesic on average (`sf`'s spherical geometry, s2, uses 6371.01 km).
geosphere's `distHaversine()` and geodist's haversine use the equatorial
radius, 6378.137 km, which makes every distance 0.11% longer: give
`radius = 6378.137` to reproduce them (in km);
`fields::rdist.earth(miles = FALSE)` uses 6378.388 km. A rank statistic
(a Spearman Mantel test) doesn't depend on the radius, and neither does
a Pearson Mantel r; slopes and halving distances do. A `radius` over
100,000 is taken as a mistake for metres, and is an error.

**Coordinates.** Longitude comes first, as in geosphere, sf, GeoJSON and
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) (x, then
y). To catch the commonest mistake, it is an error when the column names
put a latitude first (`lat...` or `y` first, or `lon...`, `lng` or `x`
second), and when latitudes are outside \\\[-90, 90\]\\ while every
longitude is inside it. Swapped columns whose values all lie within
\\\[-90, 90\]\\ can't be told apart: check a known distance. Values far
outside both ranges look like projected coordinates (UTM, in metres),
which need no great-circle distance: give those to
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md),
[`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md) or
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md) as plane
coordinates.

**Vincenty and the law of cosines.** Vincenty's (1975) ellipsoidal
formula (`geosphere::distVincentyEllipsoid()`) is not offered: Karney's
algorithm supersedes it, on the same ellipsoid. They agree to about 0.1
mm, except near antipodes, where Vincenty's iteration fails or is off by
up to 0.14 m. Nor is the spherical law of cosines
(`geosphere::distCosine()`, `fields::rdist.earth()`): it is the
haversine's sphere, computed with less precision at short distances.

**Differences from geosphere and geodist**

- The default radius is the mean one, not the equatorial one (see
  above), and the default units are kilometres, not metres.

- A site with a missing coordinate is left out, with a warning, rather
  than giving `NA` distances, which mieco's distance-based functions
  don't take.

- Near antipodes the haversine keeps its precision: geosphere's
  `distHaversine()` and geodist's haversine can be off by up to about
  0.1 m (a part in \\10^8\\) for points close to each other's antipode,
  where mieco's agrees with the formula evaluated in 200-bit arithmetic
  to rounding.

- Longitudes outside \\\[-180, 360\]\\, and latitudes outside \\\[-90,
  90\]\\, are errors.

**Same names in other packages.** None is masked: `geodist::geodist()`,
`geosphere::distm()`, `geosphere::distHaversine()`,
`geosphere::distGeo()`, `fields::rdist.earth()` and `sf::st_distance()`
compute such distances under other names.

## References

Karney, C. F. F. (2013). Algorithms for geodesics. *Journal of Geodesy*,
87, 43-55.
[doi:10.1007/s00190-012-0578-z](https://doi.org/10.1007/s00190-012-0578-z)

Moritz, H. (2000). Geodetic Reference System 1980. *Journal of Geodesy*,
74, 128-133.
[doi:10.1007/s001900050278](https://doi.org/10.1007/s001900050278)

Sinnott, R. W. (1984). Virtues of the haversine. *Sky and Telescope*,
68(2), 159.

Vincenty, T. (1975). Direct and inverse solutions of geodesics on the
ellipsoid with application of nested equations. *Survey Review*,
23(176), 88-93.
[doi:10.1179/sre.1975.23.176.88](https://doi.org/10.1179/sre.1975.23.176.88)

## See also

[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md),
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md)

## Examples

``` r
    # Longitude, then latitude.
    sites <- rbind(
      Budapest = c(19.04, 47.50),
      Vienna   = c(16.37, 48.21),
      Ulaanbaatar = c(106.92, 47.92) )

    geo_dist(sites)
#> # A dist: 3 samples (lower triangle)
#> # Haversine Distance
#>             Budapest Vienna
#> Vienna           214
#> Ulaanbaatar     6190   6300
#> # Attributes: method, radius, units
    geo_dist(sites, method = 'geodesic')
#> # A dist: 3 samples (lower triangle)
#> # Geodesic Distance
#>             Budapest Vienna
#> Vienna           215
#> Ulaanbaatar     6210   6320
#> # Attributes: method, units

    # geosphere's distHaversine() radius, in metres.
    geo_dist(sites, radius = 6378.137, units = 'm')
#> # A dist: 3 samples (lower triangle)
#> # Haversine Distance
#>             Budapest  Vienna
#> Vienna        215000
#> Ulaanbaatar  6200000 6310000
#> # Attributes: method, radius, units

    # Columns of sample metadata, for a Mantel test.
    meta <- data.frame(
      Long = c(19.04, 16.37, 21.63, 18.07),
      Lat  = c(47.50, 48.21, 47.53, 48.31),
      row.names = rownames(ex_counts) )
    geo <- geo_dist(c('Long', 'Lat'), data = meta)
    mantel(bray(ex_counts), geo, permutations = 23)
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity and Haversine Distance
#> 
#> r = 0.001661, p = 0.5833, z = -0.0211
#> Permutations: 23 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 4
```
