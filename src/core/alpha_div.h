// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What core/alpha_div.c gives its bindings (R's: src/r_alpha_div.c).

#ifndef MIECO_ALPHA_DIV_H
#define MIECO_ALPHA_DIV_H

#include "mieco_core.h"

#define ADIV_ACE          1
#define ADIV_BERGER       2
#define ADIV_BRILLOUIN    3
#define ADIV_CHAO1        4
#define ADIV_FAITH        5
#define ADIV_FISHER       6
#define ADIV_INV_SIMPSON  7
#define ADIV_MARGALEF     8
#define ADIV_MCINTOSH     9
#define ADIV_MENHINICK   10
#define ADIV_OBSERVED    11
#define ADIV_SHANNON     12
#define ADIV_SIMPSON     13
#define ADIV_SQUARES     14
#define ADIV_DOMINANCE   15
#define ADIV_GINI        16
#define ADIV_GOODS       17
#define ADIV_HEIP        18
#define ADIV_HILL        19
#define ADIV_MCINTOSH_E  20
#define ADIV_PIELOU      21
#define ADIV_RENYI       22
#define ADIV_SIMPSON_E   23
#define ADIV_STRONG      24
#define ADIV_TSALLIS     25
#define ADIV_HILL_PHYLO  26
#define ADIV_SHANNON_PHYLO 27
#define ADIV_BWPD        28

void alpha_div(
    int algorithm, ecomatrix_t *em, int norm, int n_threads, double param,
    ecotree_t *et, double *out );

#endif
