// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// For the files that hold mi_call()'s handlers (plans/core_call.md).

#ifndef MIECO_CALL_H
#define MIECO_CALL_H

#include "mieco_core.h"
#include "mieco_api.h"
#include "frame.h"

// A function the core runs by name: `run` gets the arguments (a list node
// with names, or a null node) and returns the result, made in
// mi_result_pool(). Its scratch is mi_alloc()'s; its errors, mi_error()'s
// and mi_input_error()'s.
typedef struct {
  const char *name;
  mi_node  *(*run)(const mi_node *args);
  const mi_arg_t *args;   // Its arguments (frame.h); NULL for a test's.
} mi_fn_t;

// The functions, by family: a table each, ending with a NULL name.
extern const mi_fn_t FNS_ALPHA[];   // call_alpha.c
extern const mi_fn_t FNS_BETA[];    // call_beta.c
extern const mi_fn_t FNS_BY_METRIC[];   // metrics.c
extern const mi_fn_t FNS_TEXT[];    // call_text.c
extern const mi_fn_t FNS_RESULT[];  // result_table.c
extern const mi_fn_t FNS_ALPHA_TESTS[]; // call_alpha_tests.c
extern const mi_fn_t FNS_DA_TESTS[]; // call_da_tests.c
extern const mi_fn_t FNS_LETTERS[];  // call_letters.c
extern const mi_fn_t FNS_POWER[];    // call_power.c
extern const mi_fn_t FNS_LM[];       // call_lm.c
extern const mi_fn_t FNS_CLME[];     // call_clme.c
extern const mi_fn_t FNS_VARPART[];  // call_varpart.c
extern const mi_fn_t FNS_TABLES[];   // call_tables.c
extern const mi_fn_t FNS_LOG_RATIO[]; // call_log_ratio.c
extern const mi_fn_t FNS_RATIOS[];   // call_ratios.c
extern const mi_fn_t FNS_ZEROS[];    // frame_zeros.c
extern const mi_fn_t FNS_ORD[];      // call_ord.c
extern const mi_fn_t FNS_ORD_MODEL[]; // call_ord_model.c
extern const mi_fn_t FNS_ORD_PAIRS[]; // call_ord_pairs.c
extern const mi_fn_t FNS_DESEQ2[];   // call_deseq2.c
extern const mi_fn_t FNS_EDGER[];    // call_edger.c
extern const mi_fn_t FNS_LIMMA[];    // call_limma.c
extern const mi_fn_t FNS_METAGENOMESEQ[];   // call_metagenomeseq.c
extern const mi_fn_t FNS_CORNCOB[];  // call_corncob.c
extern const mi_fn_t FNS_LINDA[];    // call_linda.c
extern const mi_fn_t FNS_MAASLIN[];  // call_maaslin.c
extern const mi_fn_t FNS_FASTANCOM[];   // call_fastancom.c
extern const mi_fn_t FNS_ANCOMBC[];  // call_ancombc.c
extern const mi_fn_t FNS_LEFSE[];    // call_lefse.c
extern const mi_fn_t FNS_DIST_TESTS[];  // call_dist_tests.c
extern const mi_fn_t FNS_MANTEL[];      // call_mantel.c
extern const mi_fn_t FNS_MIRKAT[];      // call_mirkat.c
extern const mi_fn_t FNS_ASSOC[];       // call_assoc.c
extern const mi_fn_t FNS_CROSS[];       // call_cross.c
extern const mi_fn_t FNS_NETWORK[];     // call_network.c
extern const mi_fn_t FNS_LONGITUDINAL[]; // call_longitudinal.c
extern const mi_fn_t FNS_DECONTAM[]; // call_decontam.c
extern const mi_fn_t FNS_BATCH[]; // call_batch.c
extern const mi_fn_t FNS_PRC[]; // call_prc.c
extern const mi_fn_t FNS_ENVFIT[]; // call_envfit.c
extern const mi_fn_t FNS_PHYLO[];    // call_phylo.c
extern const mi_fn_t FNS_TREES[];    // call_trees.c
extern const mi_fn_t FNS_ECOLOGY[];  // call_ecology.c
extern const mi_fn_t FNS_CORE[];     // call_core.c
extern const mi_fn_t FNS_NEUTRAL[];  // call_neutral.c
extern const mi_fn_t FNS_CURVES[];   // call_curves.c
extern const mi_fn_t FNS_DIRMULT[];  // call_dirmult.c
extern const mi_fn_t FNS_RADEMU[];   // call_rademu.c
extern const mi_fn_t FNS_WRAPPERS[]; // call_wrappers.c
extern const mi_fn_t FNS_EMBED[];    // call_embed.c
extern const mi_fn_t FNS_DISCRIM[];  // call_discrim.c
extern const mi_fn_t FNS_DIABLO[];   // call_diablo.c
extern const mi_fn_t FNS_COMMUNITY[]; // call_community.c
extern const mi_fn_t FNS_SOURCE[];   // call_source.c
extern const mi_fn_t FNS_LASSO[];    // call_lasso.c
extern const mi_fn_t FNS_FOREST[];   // call_forest.c
extern const mi_fn_t FNS_PREDICT[];  // call_predict.c
extern const mi_fn_t FNS_RPCA[];     // call_rpca.c
extern const mi_fn_t FNS_SPACE[];    // call_space.c
extern const mi_fn_t FNS_SENSITIVITY[]; // call_sensitivity.c
extern const mi_fn_t FNS_REGISTRY[]; // call_registry.c
extern const mi_fn_t FNS_REREAD[];   // call_reread.c
extern const mi_fn_t FNS_METHODS[];  // call_methods.c
extern const mi_fn_t FNS_TERNARY[];  // call_ternary.c
extern const mi_fn_t FNS_DENDROGRAM[]; // call_dendrogram.c
extern const mi_fn_t FNS_COMPOSITION[]; // call_composition.c
extern const mi_fn_t FNS_ABUNDANCE[]; // call_abundance.c
extern const mi_fn_t FNS_PLOT[];     // call_plot.c
extern const mi_fn_t FNS_SCHEMA[];   // call_schema.c
extern const mi_fn_t FNS_FRAME_TEST[];  // frame_test.c: the parts of the frame, for their tests

// The arguments of function `fn`, or NULL.
const mi_arg_t *mi_fn_args(const char *fn);

// Where the running call's result goes: the binding's pool, or NULL for
// the call's own memory.
mi_pool *mi_result_pool(void);
// Another one, or NULL for the call's own memory, until the old one is put back;
// between, only what mi_try() runs may fail.
mi_pool *mi_result_pool_swap(mi_pool *pool);

// mi_call() of a function within another's, by mi_try(): its status, and its
// result, in the call's own memory, which mi_release() frees, not the pool.
int mi_call_apart(const char *fn, const mi_node *args, mi_node **result, mi_outcome_t *out);

// After an error left a call (the bindings' entry points do this before
// each outermost call): no call is running.
void mi_call_reset(void);

#endif
