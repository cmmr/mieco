// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// When a step was run, for how long, and with what (step_ran.h).

#include "step_ran.h"
#include "json.h"
#include "moxi/moxi.h"
#include "version.h"

#include <stdlib.h>   // getenv
#include <time.h>

#if defined(_WIN32)
#  define WIN32_LEAN_AND_MEAN
#  define NOMINMAX
#  include <windows.h>
#endif


//======================================================
// The clock.
//======================================================
double mi_seconds (void) {
#if defined(_WIN32)
  LARGE_INTEGER now, each;
  QueryPerformanceFrequency(&each);
  QueryPerformanceCounter(&now);
  return (double) now.QuadPart / (double) each.QuadPart;
#elif defined(CLOCK_MONOTONIC)
  struct timespec now;
  if (clock_gettime(CLOCK_MONOTONIC, &now) == 0) return (double) now.tv_sec + (double) now.tv_nsec / 1e9;
  return (double) time(NULL); // # nocov
#else
  return (double) time(NULL);
#endif
}


//======================================================
// What it ran with.
//======================================================
static const char *const OS =
#if defined(_WIN32)
  "Windows";
#elif defined(__APPLE__)
  "macOS";
#elif defined(__EMSCRIPTEN__)
  "Emscripten";
#elif defined(__linux__)
  "Linux";
#elif defined(__FreeBSD__)
  "FreeBSD";
#elif defined(__OpenBSD__)
  "OpenBSD";
#elif defined(__NetBSD__)
  "NetBSD";
#elif defined(__sun)
  "Solaris";
#else
  "unknown";
#endif

static const char *const ARCH =
#if defined(__x86_64__) || defined(_M_X64)
  "x86_64";
#elif defined(__aarch64__) || defined(_M_ARM64)
  "aarch64";
#elif defined(__i386__) || defined(_M_IX86)
  "i386";
#elif defined(__arm__)
  "arm";
#elif defined(__powerpc64__)
  "ppc64";
#elif defined(__s390x__)
  "s390x";
#elif defined(__riscv)
  "riscv";
#elif defined(__loongarch__)
  "loongarch";
#elif defined(__wasm__)
  "wasm";
#else
  "unknown";
#endif

const char *mi_environment (const mi_node *binding) {
  mi_json_t     *out   = mi_json_new(MI_J_OBJECT), *packages = mi_json_new(MI_J_OBJECT), *own = NULL;
  const mi_node *names = binding ? mi_node_attr(binding, "names") : NULL;
  const char    *mieco = NULL;
  if (binding && (binding->type != MI_T_STRING || !names)) mi_input_error("binding", NULL, "`binding` must be versions, with names.");
  mi_json_set(packages, "moxi-c", mi_json_str(MOXI_LIBRARY_VERSION));
  for (size_t k = 0; names && k < binding->n; k++) {
    const char *name = names->v.s[k], *version = binding->v.s[k];
    if (!name || !version) continue;
    if (!own) {
      own = mi_json_new(MI_J_OBJECT);
      mi_json_set(own, "name",    mi_json_str(name));
      mi_json_set(own, "version", mi_json_str(version));
    }
    else if (strcmp(name, "mieco") == 0) mieco = version;
    else mi_json_set(packages, name, mi_json_str(version));
  }
  mi_json_set(out, "os",   mi_json_str(OS));
  mi_json_set(out, "arch", mi_json_str(ARCH));
  if (mieco) mi_json_set(out, "mieco", mi_json_str(mieco));
  mi_json_set(out, "core", mi_json_str(MIECO_VERSION));
  if (own) mi_json_set(out, "binding", own);
  mi_json_set(out, "packages", packages);
  return mi_json_text(out);
}


//======================================================
// What the environment variables say.
//======================================================
static const char *told (const char *name) {
  const char *v = getenv(name);
  return v && *v ? v : NULL;
}

mi_ran_t mi_ran_told (mi_ran_t ran) {
  const char *environment = told("MIECO_STEP_ENVIRONMENT"), *duration = told("MIECO_STEP_DURATION"), *epoch = told("SOURCE_DATE_EPOCH");
  if (environment) ran.environment = environment;
  // (A time, as the bindings read it: digits alone.)
  if (epoch && !epoch[strspn(epoch, "0123456789")]) ran.duration = NAN;
  if (duration) {
    char  *end;
    double d = strtod(duration, &end);
    if (*end || !mi_isfinite(d) || d < 0) mi_input_error(NULL, NULL, "The environment variable MIECO_STEP_DURATION must be a number of seconds, not \"%s\".", duration);
    ran.duration = d;
  }
  // (To the microsecond, which is less than any clock's noise.)
  if (!mi_isnan(ran.duration)) ran.duration = ran.duration < 0 ? 0 : round(ran.duration * 1e6) / 1e6;
  return ran;
}
