// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

#include "mieco.h"

// GeographicLib's geod_init() and geod_inverse(), compiled in
// src/geo_geodesic.c.
#include "geographiclib/geodesic.h"


//======================================================
// Distances between sites on the Earth, from longitudes
// and latitudes in degrees: geo_dist().
//
// Haversine (method 0), on a sphere (Sinnott 1984). With
// φ the latitudes and Δλ the difference of longitudes,
// reduced to [-180, 180] degrees,
//
//   a = sin²(Δφ/2) + cos φ1 cos φ2 sin²(Δλ/2)
//   b = sin²((φ1 + φ2)/2) + cos φ1 cos φ2 cos²(Δλ/2)
//   d = 2 R atan2(√a, √b)
//
// a is the haversine of the central angle; b = 1 - a is
// the haversine of the angle to the second point's
// antipode (-φ2, λ2 + 180), computed as a sum of terms
// that are never negative, so without the cancellation of
// 1 - a near the antipode (where 2 R asin(√a) also loses
// half its digits). Both arguments of atan2() then have
// full relative precision, at any separation. Differences
// and sums of angles are formed in degrees before they are
// converted, so tiny separations keep theirs too.
//
// Geodesic (method 1): the shortest path on the WGS84
// ellipsoid, by GeographicLib's geod_inverse(), in metres.
//
// The pairs are stats::dist()'s packed lower triangle, by
// columns. Each is computed on its own, by whichever
// thread has its share, so the results are the same for
// any number of threads.
//======================================================

#define GEO_HALF_RAD (M_PI / 360.0) // Degrees to radians, halved.

static const double *gd_lon, *gd_lat, *gd_cos;
static double       *gd_out;
static int           gd_n, gd_method;
static double        gd_scale;      // Haversine: 2 R. Geodesic: metres per unit.
static size_t        gd_k0, gd_k1;  // This round's pairs.
static struct geod_geodesic gd_wgs84;


// cos(lat), exactly 0 at the poles (where cos(π/2)
// would give 6e-17), so that every longitude at a pole is
// the same point.
static double cos_lat (double lat) {
  return (fabs(lat) == 90) ? 0 : cos(lat * (M_PI / 180.0));
}


static double haversine (int i, int j) {
  double dphi = (gd_lat[i] - gd_lat[j]) * GEO_HALF_RAD;
  double sphi = (gd_lat[i] + gd_lat[j]) * GEO_HALF_RAD;
  double dlam = remainder(gd_lon[i] - gd_lon[j], 360.0) * GEO_HALF_RAD;
  double s1 = sin(dphi), s2 = sin(sphi);
  double sl = sin(dlam), cl = cos(dlam);
  double cc = gd_cos[i] * gd_cos[j];
  double a  = s1 * s1 + cc * (sl * sl);
  double b  = s2 * s2 + cc * (cl * cl);
  return gd_scale * atan2(sqrt(a), sqrt(b));
}


static double geodesic (int i, int j) {
  double s12 = 0;
  geod_inverse(&gd_wgs84, gd_lat[j], gd_lon[j], gd_lat[i], gd_lon[i], &s12, NULL, NULL);
  return s12 / gd_scale;
}


// The first pair of column j (0-based) of the packed
// lower triangle: pairs (j + 1, j) .. (n - 1, j).
static size_t col_start (int n, int j) {
  return (size_t) j * n - (size_t) j * (j + 1) / 2;
}


static void *geo_worker (void *arg) {

  worker_t *w = (worker_t *) arg;
  size_t len  = gd_k1 - gd_k0;
  size_t k    = gd_k0 + len * w->i / w->n;
  size_t end  = gd_k0 + len * (w->i + 1) / w->n;
  if (k >= end) return NULL;

  // The column of pair k: the last j whose column starts
  // at or before it.
  int lo = 0, hi = gd_n - 2;
  while (lo < hi) {
    int mid = lo + (hi - lo + 1) / 2;
    if (col_start(gd_n, mid) <= k) lo = mid; else hi = mid - 1;
  }
  int j = lo;
  int i = j + 1 + (int) (k - col_start(gd_n, j));

  for (; k < end; k++) {
    gd_out[k] = (gd_method == 0) ? haversine(i, j) : geodesic(i, j);
    if (++i == gd_n) { j++; i = j + 1; }
  }

  return NULL;
}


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

  gd_n      = n;
  gd_lon    = REAL(sexp_lon);
  gd_lat    = REAL(sexp_lat);
  gd_method = asInteger(sexp_method);
  int cpus  = asInteger(sexp_cpus);

  double *cs = (double *) R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) cs[i] = cos_lat(gd_lat[i]);
  gd_cos = cs;

  if (gd_method == 0) {
    gd_scale = 2 * asReal(sexp_scale);
  } else {
    gd_scale = asReal(sexp_scale);
    // WGS84. geod_init() also sets GeographicLib's static
    // constants, once: here, on R's thread, before any
    // worker calls geod_inverse(), which then reads only
    // its arguments and those constants.
    geod_init(&gd_wgs84, 6378137, 1 / 298.257223563);
  }

  size_t N = (size_t) n * (n - 1) / 2;
  SEXP sexp_d = PROTECT(allocVector(REALSXP, (R_xlen_t) N));
  gd_out = REAL(sexp_d);

  // Rounds of pairs, checking for interrupts between them:
  // a haversine takes about 0.05 µs, a geodesic about 1 µs.
  size_t per_round = (gd_method == 0) ? ((size_t) 1 << 24) : ((size_t) 1 << 20);
  double cost      = (gd_method == 0) ? 1 : 20;

  for (gd_k0 = 0; gd_k0 < N; gd_k0 = gd_k1) {
    gd_k1 = (N - gd_k0 > per_round) ? gd_k0 + per_round : N;
    int nt = threads_for(cpus, (double) (gd_k1 - gd_k0) * cost, 2e4);
    run_parallel(geo_worker, nt, nt > 1 ? 100 : 1);
    if (gd_k1 < N) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return sexp_d;
}
