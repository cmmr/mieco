// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit

// moxi's routines that return a moxi file as R lists, for read_moxi(), in
// src/moxi/ (moxi's library is the core's: core/moxi_lib.c). The comment at the top of moxi/moxi_r_read.c says
// what they return. init.c registers those that R code calls.

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>

#include "moxi_hidden.h"
#include "moxi/moxi_r_read.c"
