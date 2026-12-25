// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/geo_dist.c gives its bindings (R's: src/r_geo_dist.c).

#ifndef MIECO_GEO_DIST_H
#define MIECO_GEO_DIST_H

#include "mieco_core.h"

void geo_dist(const double *lon, const double *lat, int n, int method,
              double scale, int cpus, double *out);

#endif
