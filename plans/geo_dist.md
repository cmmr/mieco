# `geo_dist()`: great-circle and geodesic distances between sites

**Priority:** 131. **Tier:** clean room for the haversine (Sinnott 1984;
the formula is a line), and a **port** of GeographicLib's C geodesic
routines (Karney 2013; GeographicLib-C 2.2.0, MIT, Charles Karney) for the
ellipsoidal distance. The references run for fixtures are **output-only**:
CRAN **geosphere 1.6-8** (`License: GPL (>= 3)` in its `DESCRIPTION`, not
LGPL as first assumed), **fields 18.0** (`GPL (>= 2)`) and **geodist 0.1.1**
(MIT, but nothing of it is needed, so it is treated as output-only too),
installed in `/opt/rlib-geo`. Never open their `R/` or `src/` directories
(geosphere and geodist bundle their own copies of GeographicLib; mieco's
comes from GeographicLib's own repository,
<https://github.com/geographiclib/geographiclib-c>, `src/geodesic.c` and
`src/geodesic.h`). Read [README.md](README.md) first.

Added 2026-12-16 out of score order, at the owner's request ("Add a helper
function for great-circle distances"). Demand: the case-study gap row in
[guides.md](guides.md) ("No great-circle distance helper": animal_elephants,
aquatic_saline_lakes, both with a base-R haversine in the article), and the
env_backbone outline's "Great-circle (haversine) distances between sites".
Every geographic analysis that mieco already supports starts from them:
`mantel()`, `mantel_partial()`, `mantel_correlogram()`,
`mantel_regression()`, `moran_i(space =)`, `dbmem(space =)`, and the planned
`distance_decay()` ([distance_decay.md](distance_decay.md), whose `space`
note now points here).


## What the papers did

- **Szabó et al. 2025** (aquatic_saline_lakes): `geosphere::distm(x, fun =
  distHaversine) / 1000`, so a sphere of radius 6,378,137 m (geosphere's
  default, the WGS84 *equatorial* radius), in km; Mantel r and the
  distance-decay slope per 1000 km.
- **Keady et al. 2021** (animal_elephants): `geodist(x, measure =
  'geodesic')`, the ellipsoidal geodesic of Karney (2013) on WGS84, in
  miles; Spearman Mantel tests between zoos. The article could only
  reproduce the haversine version (`geodist(measure = 'haversine')`, again
  radius 6,378,137 m), which moves a Spearman r in the fourth digit.
- **env_backbone** outline: geosphere's `distHaversine()`, and the slopes
  need its radius.

So the two methods with demand are the **haversine on a sphere** and
**Karney's geodesic on WGS84**. Both are what the reference packages call
them (`distHaversine`/`'haversine'`, `distGeo`/`'geodesic'`).


## Decisions

### Name: `geo_dist()`

- Returns a distance matrix from sites' positions, as `beta_div()` returns
  one from counts: `<what>_<noun>`, the noun abbreviated as in
  `beta_div()` / `alpha_div()`.
- Not `great_circle()`: the `'geodesic'` method is the shortest path on an
  ellipsoid, not a great circle. Not `geodesic()` for the same reason the
  other way round. Not `geographic_distance()`: the README's rule keeps the
  `_distance` suffix for distances whose bare name is taken.
- No package that comes with R exports `geo_dist` (checked over base,
  compiler, ..., utils), nor do vegan, ape or picante. Close names elsewhere,
  none masked: `geodist::geodist()`, `geosphere::distm()`, `distGeo()`,
  `distHaversine()`, `fields::rdist.earth()`, `sf::st_distance()`.

### Signature

```r
geo_dist(space, data = NULL, method = 'haversine', radius = 6371.0088,
         units = 'km', cpus = n_cpus())
```

- **`space`**: the sites' positions, **longitude first, then latitude**, in
  decimal degrees (x then y, as geosphere, geodist without column names,
  sf, GeoJSON, and mieco's `dbmem()` / `moran_i()` coordinates take them).
  The glossary's `space` (sample positions), in the forms `moran_i()` and
  `dbmem()` accept for coordinates:
  - two column names of `data` (`geo_dist(c('Long', 'Lat'), data = meta)`);
  - a data frame of two numeric columns;
  - a numeric matrix of two columns.
  Two separate vectors are given as `cbind(lon, lat)`: there is no
  `lat =` argument (it would duplicate the forms above, and a second
  positional argument is `data` everywhere in mieco). `geo_dist(lon, lat)`
  is caught (a numeric vector as `space` and as `data`) with an error that
  shows `geo_dist(cbind(lon, lat))`. A `dist` is an error ("already
  distances").
- **`data`**: sample metadata whose columns `space` names, as in
  `moran_i()`, `dbmem()` and `mantel()`.
- **`method`**: `'haversine'` (default; a sphere of `radius`) or
  `'geodesic'` (the WGS84 ellipsoid, a = 6378.137 km, f = 1/298.257223563,
  Karney's algorithm). Unique prefixes accepted, as `dbmem(autocor)`.
  - The haversine is the default because it is what most papers report
    and what the case studies need, and because its relative error
    against the ellipsoid (up to about 0.5%) is far below anything a
    Mantel test or a distance-decay slope can see. The geodesic is there
    for exact parity with `geosphere::distGeo()` and `geodist(measure =
    'geodesic')`, and costs nothing to offer once
    GeographicLib is in.
  - **Not offered**: Vincenty's ellipsoidal inverse (Vincenty 1975;
    `geosphere::distVincentyEllipsoid()`): Karney's algorithm supersedes
    it (the same ellipsoid, agreement to about 0.1 mm where Vincenty
    converges, and no failure for nearly antipodal points). The fixtures
    record the difference, for the docs. The spherical law of cosines
    (`fields::rdist.earth()`, `geosphere::distCosine()`): the same sphere as
    the haversine, ill-conditioned for short distances; agreement with the
    haversine at the same radius is recorded in the fixtures too. A user
    who needs either one's exact digits can compute it in a line.
- **`radius`**: the sphere's radius **in kilometres**, whatever `units`
  is (so one number means one thing). Default **6371.0088**, the mean
  radius R1 = (2a + b)/3 of the WGS84 (and GRS80) ellipsoid, as the IUGG
  recommends (Moritz 2000), rounded to 0.1 m: the sphere that minimises
  the error against the ellipsoid on average, and the Python
  `haversine` package's (`sf`'s s2 geometry uses 6371.01 km).
  - Not geosphere's and geodist's default of 6,378,137 m (the
    equatorial radius, which makes every haversine distance 0.11% too
    long on average): **the docs say so**, and say that `radius =
    6378.137` reproduces `distHaversine()` and `geodist(measure =
    'haversine')` (in km), and `radius = 6378.388` `fields::rdist.earth(
    miles = FALSE)`. Mantel's r (any method) does not depend on the radius;
    slopes and halving distances do.
  - Checks: a single finite number above 0 and at most 100,000 km. A
    larger value is almost certainly metres (`6378137`), and the error says
    to divide by 1000.
  - With `method = 'geodesic'`, giving `radius` is an error (the
    ellipsoid is fixed): `missing(radius)` decides, so the default value
    in the signature can show the number. No `a` / `f` arguments: WGS84 is
    the datum of GPS coordinates, and no case study needs another.
- **`units`**: `'km'` (default) or `'m'`. Kilometres because ecology
  reports distances and distance-decay slopes in km, and both case studies
  divided geosphere's metres by 1000. An argument rather than "multiply the
  result", because arithmetic drops a mieco result's `method` and title
  (README, "Arithmetic drops the label"). Miles are not offered (the
  elephant authors' miles were for a Spearman test, which ignores units).
- **`cpus`**: as everywhere; results are identical for any value.

### Input checks (the helpful errors)

- Column names that put latitude first: when the first column's name
  looks like a latitude (`lat...`, `y`) or the second's like a longitude
  (`lon...`, `lng`, `long...`, `x`), case-insensitive, after dropping
  non-letters, it is an error that names the columns and shows the fix
  (`geo_dist(c('Long', 'Lat'), data = ...)` or `space[, 2:1]`). mieco
  does not reorder silently by names (geodist does): one rule, stated
  once, is easier to check than a guess.
- Values: latitudes must be within [-90, 90] and longitudes within
  [-180, 360] (both the -180..180 and the 0..360 conventions). When some
  "latitudes" are outside [-90, 90] and every "longitude" is inside it,
  the error says the columns look swapped. When values are far outside
  both ranges (|value| > 360), the error says they look like projected
  coordinates (UTM, metres), which need no great-circle distance: give them
  to `dbmem()` / `moran_i()` / `stats::dist()` as plane coordinates.
- Swapped columns whose values all lie within [-90, 90] cannot be seen;
  the docs say so.
- Non-numeric columns, other than two columns, `Inf`: errors.
- **Missing values**: a site with `NA` (or `NaN`) in either coordinate is
  left out with one warning of class `mieco_na_dropped`, by the rule of
  `?mieco_missing` for metadata (`na_drop_warning()`). It is not one of
  that page's exceptions: unlike `moran_i()` and `dbmem()`, a site's
  distances don't depend on the other sites. (geosphere returns `NA`
  distances instead; mieco's consumers refuse `NA` distances, so leaving
  the site out, named in the warning, is the more useful result.) Fewer
  than two sites left is an error.

### Output

A `dist` (a mieco result of kind `'dist'`, base class `dist`): the
lower triangle by columns as `stats::dist()`, `Size`, `Labels` (the row
names of `space`, or of `data` when `space` names its columns; none when
they are only automatic row numbers), `Diag = FALSE`, `Upper = FALSE`,
`method` (`'haversine'` or `'geodesic'`), and the settings that qualify the
values: `radius` (haversine only, in km) and `units`. Title: "Haversine
Distance" / "Geodesic Distance". So `mantel(bray(counts), geo_dist(...))`,
`moran_i(x, space = geo_dist(...))`, `dbmem(geo_dist(...))` and
`plot()` work directly, and `mantel()`'s title names both matrices.

A rectangular `to =` form (each site to a set of reference points, e.g.
distance to a source) was considered and left out: its result is not a
`dist` and would need a kind of its own; nothing asks for it yet.

### Algorithm

**Haversine** (Sinnott 1984), written so that it is well conditioned
everywhere, including nearly antipodal points:

- With φ the latitudes and Δλ the difference of longitudes reduced to
  [-180°, 180°] in degrees (`remainder(Δλ, 360)`, exact), and the
  differences and sums of angles formed **in degrees** before converting
  (so that tiny separations keep their relative precision):
  - a = sin²(Δφ/2) + cos φ1 cos φ2 sin²(Δλ/2), the haversine of the
    central angle;
  - b = 1 − a, computed **without cancellation** as the haversine of the
    angle to the antipode of the second point:
    b = sin²((φ1 + φ2)/2) + cos φ1 cos φ2 cos²(Δλ/2)
    (a + b = 1 exactly in exact arithmetic: sin²(Δφ/2) + sin²(Σφ/2) =
    1 − cos φ1 cos φ2);
  - d = 2 R atan2(√a, √b).
- The usual `2 R asin(√a)` loses up to half the digits near the
  antipode; `2 R atan2(√a, √(1 − a))` loses them in `1 − a`. With b
  computed directly, both arguments of atan2 have full relative precision.
- cos φ is taken as exactly 0 at ±90°, so points at a pole are one point
  whatever their longitude, and identical points give exactly 0.

**Geodesic**: GeographicLib-C's `geod_inverse()` on WGS84, unmodified,
through `geod_init()` called once on the main thread (its one-time
initialisation of static constants is the only shared state; after it the
routine is pure, so threads may call it). Accurate to about 15 nm
(Karney 2013); handles antipodal and polar points.

**C** (`src/geo_dist.c`): mieco's pattern for distance code, and it
matters at thousands of sites (5,000 sites are 12.5 million pairs; R's
`outer()` would build several n × n matrices). The pairs of the packed
lower triangle are split into contiguous blocks, one per share of
`run_parallel()`, each pair computed on its own: results are identical for
any `cpus`. `src/core/geographiclib/geodesic.c` and `geodesic.h` are kept
byte-identical to upstream in a subdirectory (so R does not compile them
on their own), with their `LICENSE.txt`, and are `#include`d by
`src/core/geo_geodesic.c`, which first sets mieco.h's no-FMA-contraction pragma,
so that it applies to them as to all of mieco's C. (Not by `geo_dist.c`
after `mieco.h`, as first planned: GeographicLib defines `TRUE` and `FALSE`
as enumerators, which R's headers already define.)


## Parity targets and fixtures

`data-raw/expected/geo_dist.r` (run with `/opt/rlib-geo` first in
`R_LIBS`), fixtures in `tests/full/expected/geo_dist.rds` (version 2):

- **Cases**: random sites worldwide (uniform on the sphere, 40 sites); a
  cluster within a few km; and edge cases: identical points; exact and
  nearly antipodal pairs (on the equator, at mid-latitudes, 1e-6° off);
  both poles, and points at a pole with different longitudes; pairs across
  the antimeridian (179.9 and -179.9; 0..360 longitudes); tiny separations
  (1e-3°, 1e-6°, 1e-9°); the saline-lakes and elephant coordinates are
  not copied (their data are downloaded by the articles).
- **References**, all in metres from the packages, stored with the cases:
  `geosphere::distm(fun = distHaversine)` (r = 6378137) and with
  r = 6371008.8; `geosphere::distm(fun = distGeo)`;
  `geodist(measure = 'haversine')` and `'geodesic'`;
  `geosphere::distm(fun = distVincentyEllipsoid)` and
  `fields::rdist.earth(miles = FALSE)` (for the docs' notes only).
- **High precision**: the haversine of every case in 60-digit arithmetic
  (CRAN Rmpfr, GPL, output-only, installed in `/opt/rlib-geo`), the
  truth that both mieco's and geosphere's double-precision values are
  measured against.
- **Tolerances**: haversine against `distHaversine()` at the same radius,
  relative 1e-12 for pairs of at least 1 km, absolute 1e-9 km (1 µm)
  below; nearly antipodal pairs, where geosphere's formula loses digits,
  are held to the 60-digit values instead (relative 1e-14), and the
  fixtures record how far geosphere is off there. Geodesic against
  `distGeo()` and `geodist(measure = 'geodesic')`: relative 1e-13 (the same
  algorithm; at most rounding).


## Tests (`tests/full/{build,validation}/test-geo_dist.r`)

- Parity on every fixture case and both methods; `units = 'm'`;
  `radius`.
- Edge cases: identical points give exactly 0; poles; antipodes (πR for
  the haversine; the half meridian, 20003.931 km, for equatorial antipodes
  on WGS84, as `distGeo()`); the antimeridian (a pair equals the same pair
  with a longitude shifted by 360°); symmetry; n = 2; duplicated sites.
- Every input form gives the same result: column names with `data`, a
  data frame, a matrix; labels from row names; no labels from automatic
  row names.
- Errors with their messages: swapped columns (by name; by value), out of
  range, projected coordinates, non-numeric, one column or three, a
  `dist`, `geo_dist(lon, lat)`, `radius` in metres, `radius` with
  `'geodesic'`, bad `method` / `units`, fewer than 2 sites.
- `NA` sites dropped with a `mieco_na_dropped` warning naming them.
- Results `identical()` for `cpus` 1, 2 and 4 on enough sites to use
  threads (more than 100 shares).
- Consumers: `mantel()` and `dbmem()` accept the result; `mantel()`'s title.
- CRAN smoke line: `geo_dist()` on a small matrix, class and size.


## Registration and docs

NAMESPACE (by hand); `R/schema_specs.r` (`units` and the
`geo_dist` overrides of `method` and `radius`, its return); `R/topics.r`
(Spatial structure, first); `tests/full/schema_probes.r`; README's and
pkgdown's lists regenerated from the topics; `NEWS.md`; `inst/COPYRIGHTS`
(a `Files:` stanza for `src/core/geographiclib/*`) and `DESCRIPTION` (Charles
Karney, `cph`); `R/references.r` (karney2013, sinnott1984, moritz2000);
glossary rows for `units` and `radius` (Earth's radius here; isomap's
neighbourhood radius is the other sense) and `method` (other); README's
function table (Spatial). Rd: what each method is, the lon/lat order, the
radius and how to match geosphere, geodist and fields, units, missing
values, "Differences from geosphere and geodist" (radius default, km, NA
sites left out, the antipodal conditioning), "Same names in other
packages" (none masked).

Use it in both case studies: the saline-lakes article's haversine helper
becomes `geo_dist(meta[c('Long', 'Lat')], radius = 6378.137)` (geosphere's
radius, so that the distance-decay slope check of 1e-8 still holds), and
the elephant article's `haversine()` becomes `geo_dist(...,
radius = 6378.137)`; there `method = 'geodesic'` also reproduces the
authors' geodist geodesic column, which the article can then show.


## Results (2026-12-16)

`data-raw/expected/geo_dist.r` (40 worldwide sites, a 20-site cluster
within a few km, and 23 edge-case sites; 1,223 pairs):

- Haversine against the 200-bit values: at most 3.6e-12 km off (about 2e-16
  relative) on every pair, antipodes, poles and the antimeridian included.
  geosphere's `distHaversine()` and geodist's haversine are off by up to
  1.1e-4 and 1.4e-4 km (0.11-0.14 m) next to antipodes; elsewhere mieco
  matches them to 3e-15 relative (worldwide) and 3e-13 (the cluster, where
  geosphere's own error is the larger).
- Geodesic: identical to geodist's geodesic on every pair, and to
  `distGeo()` on all but the edge cases, where they differ by at most
  1.8e-12 km (the order of the two points in a tiny-separation pair).
- Vincenty (`distVincentyEllipsoid()`): within 1.1e-7 km (0.11 mm)
  worldwide; it fails to converge for 10 nearly antipodal edge pairs, is
  off by up to 0.14 m for others near antipodes, and gives 0 for two points
  0.11 m apart at longitude 180.
- `fields::rdist.earth()` (law of cosines, radius 6378.388 km): within
  5e-9 relative for pairs over 1 km; its diagonal is 9.5e-5 km, not 0.
- Speed (4 cores): 5,000 sites (12.5 million pairs) in 0.23 s for the
  haversine (0.94 s on one thread); 1,500 sites' geodesics in 0.28 s (1.0 s
  on one), against 1.5 s for `geosphere::distm(fun = distGeo)`.
- The saline-lakes article's Mantel r and slope checks pass unchanged with
  `radius = 6378.137`; the elephant article reproduces both of geodist's
  columns.

## Open questions

- A `to =` (rectangular) form, and sequential distances along a track: not
  now (see Output).
- Other ellipsoids (`a`, `f`): not now.


## References

- Sinnott, R. W. (1984). Virtues of the haversine. *Sky and Telescope*,
  68(2), 159.
- Karney, C. F. F. (2013). Algorithms for geodesics. *Journal of Geodesy*,
  87, 43-55. doi:10.1007/s00190-012-0578-z
- Moritz, H. (2000). Geodetic Reference System 1980. *Journal of Geodesy*,
  74, 128-133. doi:10.1007/s001900050278
- Vincenty, T. (1975). Direct and inverse solutions of geodesics on the
  ellipsoid with application of nested equations. *Survey Review*, 23(176),
  88-93. doi:10.1179/sre.1975.23.176.88 (for the docs' note on what is not
  offered)
