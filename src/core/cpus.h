// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/cpus.c gives its bindings (R's: src/r_cpus.c).

#ifndef MIECO_CPUS_H
#define MIECO_CPUS_H

#include "mieco_core.h"

void init_cpu_info(void);
void cpu_info(int *p);

// *cap: the most threads that a call may use, and *dflt: how many it uses
// unless `cpus` says otherwise. Those that the binding set, or else the
// core's own reading of the machine and its schedulers' variables.
void cpu_limits(int *cap, int *dflt);

// For a binding with a rule of its own (R's: cpu_limits() in R/cpus.r,
// which reads R's options too).
void set_cpu_limits(int cap, int dflt);

#endif
