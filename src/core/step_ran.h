// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// When a step of a moxi file's history was run, for how long, and with what: its `time`, `duration`
// and `environment` (moxi's spec/standard-usage.md, U3.6).

#ifndef MIECO_STEP_RAN_H
#define MIECO_STEP_RAN_H

#include "frame.h"

typedef struct {
  double      date;          // Microseconds since 1970.
  double      duration;      // Seconds, or NaN: not known.
  const char *environment;   // Text, a JSON object, or NULL: not known.
} mi_ran_t;

// Seconds since some moment, by a clock that is never set back: the difference of two is a duration.
double mi_seconds(void);

// The environment as a JSON object, its members always in this order:
//   os, arch   what the core was built for: "Linux", "x86_64"
//   mieco      the version of the binding's package, where the binding says it
//   core       that of the core
//   binding    its name and version: {"name":"R","version":"4.3.3"}
//   packages   versions by name: moxi's library, then those that the binding lists
// `binding`: text with names, or NULL: first the binding's own version, then those of packages,
// of which `mieco` is mieco's.
const char *mi_environment(const mi_node *binding);

// What a step is to say of these, which is what `ran` has, unless the environment says otherwise:
// - MIECO_STEP_ENVIRONMENT and MIECO_STEP_DURATION are what is written in their place. An input
//   error when the latter is no number of seconds.
// - With SOURCE_DATE_EPOCH, by which output is the same on every run, a duration is left out.
mi_ran_t mi_ran_told(mi_ran_t ran);

#endif
