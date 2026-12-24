// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// GeographicLib's geodesic routines (Karney 2013), for
// geo_dist(method = 'geodesic'): version 2.2.0 of
// geographiclib-c's src/geodesic.c and src/geodesic.h,
// MIT, Copyright (c) Charles Karney (2012-2025), unmodified
// in src/core/geographiclib/ with their licence (see
// inst/COPYRIGHTS). Only the files directly in src/core/
// are compiled, so they are compiled here, after the same ban on
// fused multiply-adds that mieco_core.h puts on the rest of
// mieco's C (see there), and without R's headers, whose
// TRUE and FALSE they define again.

#if defined(__clang__)
#  pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && defined(__FP_FAST_FMA)
#  pragma GCC optimize ("fp-contract=off")
#endif

#include "geographiclib/geodesic.c"
