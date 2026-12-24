// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The R binding of core/geo_dist.c.

#include "mieco.h"
#include "geo_dist.h"


//======================================================
// R interface.
//
// lon, lat:  n finite coordinates, in degrees (checked in
//            R: latitudes within [-90, 90]).
// method:    0 haversine, 1 geodesic.
// scale:     haversine: the radius in the output's units;
//            geodesic: metres per output unit.
// cpus:      threads.
//
// Returns the n(n - 1)/2 distances, packed as
// stats::dist() packs them.
//======================================================
SEXP C_geo_dist(SEXP sexp_lon, SEXP sexp_lat, SEXP sexp_method,
                SEXP sexp_scale, SEXP sexp_cpus) {

  int n = length(sexp_lon);
  if (!isReal(sexp_lon) || !isReal(sexp_lat) || length(sexp_lat) != n || n < 2)
    error("Invalid arguments to C_geo_dist()."); // # nocov

  size_t N = (size_t) n * (n - 1) / 2;
  SEXP sexp_d = PROTECT(allocVector(REALSXP, (R_xlen_t) N));

  geo_dist(
    REAL(sexp_lon), REAL(sexp_lat), n, asInteger(sexp_method),
    asReal(sexp_scale), asInteger(sexp_cpus), REAL(sexp_d) );

  UNPROTECT(1);
  return sexp_d;
}
