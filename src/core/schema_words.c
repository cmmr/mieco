// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The words of a request's messages, with the caller's labels for the arguments
// and their choices; and the findings that hold them. Ported from mieco's own R
// code (R/mieco_resolve.r): msg_labels(), msg_arg(), msg_val(), rule_values().

#include "schema_ask.h"

const char *ask_num (double x) { return mi_as_character(x); }

const char *ask_joined (const char *const *s, int n, const char *sep) {
  mi_text_t t = { NULL, 0, 0 };
  for (int k = 0; k < n; k++) {
    if (k) mi_text_adds(&t, sep);
    mi_text_adds(&t, s[k] ? s[k] : "NA");
  }
  return mi_text_end(&t);
}


//======================================================
// Specs by name.
//======================================================
const mi_node *ask_spec (const specs_t *s, const char *name) {
  for (int k = 0; name && k < s->n; k++) if (strcmp(s->name[k], name) == 0) return s->spec[k];
  return NULL;
}

void ask_put (specs_t *s, const char *name, const mi_node *spec) {
  for (int k = 0; k < s->n; k++) if (strcmp(s->name[k], name) == 0) { s->spec[k] = spec; return; }
  if (s->n == s->cap) {
    int             cap  = s->cap ? 2 * s->cap : 64;
    const char    **nms  = (const char **)    mi_alloc((size_t) cap, sizeof(char *));
    const mi_node **spec2 = (const mi_node **) mi_alloc((size_t) cap, sizeof(mi_node *));
    if (s->n) { memcpy(nms, s->name, (size_t) s->n * sizeof(char *)); memcpy(spec2, s->spec, (size_t) s->n * sizeof(mi_node *)); }
    s->name = nms;
    s->spec = spec2;
    s->cap  = cap;
  }
  s->name[s->n]   = name;
  s->spec[s->n++] = spec;
}


//======================================================
// Labels: NULL, or a list by argument, each a label, or a
// list of `label` and `choices` (labels by choice).
//======================================================
MI_NORET static void bad_labels (void) {
  mi_input_error("labels", NULL, "`labels` must be NULL or a list named by argument, each a label or a list of `label` and `choices` (labels named by choice).");
}

static int all_named (const mi_node *x) {
  const mi_node *names = mi_node_attr(x, "names");
  if (!names) return 0;
  for (size_t k = 0; k < names->n; k++) if (!names->v.s[k] || !*names->v.s[k]) return 0;
  return 1;
}

void ask_labels (const mi_node *labels) {
  if (is_null(labels)) return;
  if (labels->type != MI_T_LIST || (labels->n && !all_named(labels))) bad_labels();
  for (size_t k = 0; k < labels->n; k++) {
    const mi_node *x = labels->v.list[k], *names = mi_node_attr(x, "names");
    if (x->type != MI_T_LIST) { if (!ask_one(x)) bad_labels(); continue; }
    if (x->n && !names) bad_labels();
    for (size_t j = 0; j < x->n; j++) if (!same(names->v.s[j], "label") && !same(names->v.s[j], "choices")) bad_labels();
    const mi_node *lab = ask_unlist(ask_get(x, "label")), *ch = ask_get(x, "choices");
    if (!is_null(lab) && !ask_one(lab)) bad_labels();
    if (!is_null(ch)  && !all_named(ch)) bad_labels();
  }
}

const char *ask_arg (const words_t *w, const char *arg) {
  const mi_node *x   = ask_get(w->labels, arg);
  const char    *lab = !x ? NULL : x->type == MI_T_LIST ? ask_one(ask_unlist(ask_get(x, "label"))) : ask_one(x);
  return lab ? lab : mi_text("`%s`", arg);
}

const char *ask_choice (const words_t *w, const char *arg, const mi_node *x, size_t k) {
  const char *key    = ask_strings(x)[k];
  const char *quoted = mi_text(x->type == MI_T_STRING ? "\"%s\"" : "%s", key ? key : "NA");
  if (!w->labels || !arg || !key) return quoted;
  const mi_node *choices = ask_get(ask_get(w->labels, arg), "choices"), *names = choices ? mi_node_attr(choices, "names") : NULL;
  for (size_t j = 0; names && j < names->n; j++) if (same(names->v.s[j], key)) {
    const char *lab = choices->type == MI_T_LIST ? ask_one(ask_unlist(choices->v.list[j])) : ask_strings(choices)[j];
    return lab ? lab : quoted;
  }
  // The name of a registry's choice.
  const mi_node *own = ask_get(ask_spec(&w->specs, arg), "choices");
  for (size_t j = 0; own && own->type == MI_T_LIST && j < own->n; j++)
    if (same(ask_text(own->v.list[j], "id"), key) && ask_text(own->v.list[j], "name")) return ask_text(own->v.list[j], "name");
  return quoted;
}

const char *ask_choices (const words_t *w, const char *arg, const mi_node *x) {
  mi_text_t t = { NULL, 0, 0 };
  for (size_t k = 0; k < x->n; k++) {
    if (k) mi_text_adds(&t, k == x->n - 1 ? " or " : ", ");
    mi_text_adds(&t, ask_choice(w, arg, x, k));
  }
  return mi_text_end(&t);
}


//======================================================
// Findings.
//======================================================
void mi_finding_add (mi_findings_t *all, const mi_finding_t *f) {
  if (all->n == all->cap) {
    int           cap = all->cap ? 2 * all->cap : 8;
    mi_finding_t *x   = (mi_finding_t *) mi_alloc((size_t) cap, sizeof(mi_finding_t));
    if (all->n) memcpy(x, all->all, (size_t) all->n * sizeof(mi_finding_t));
    all->all = x;
    all->cap = cap;
  }
  all->all[all->n++] = *f;
}

void ask_problem (mi_findings_t *out, const char *arg, const char *type, const char *code, const char *message) {
  mi_finding_t f = { arg, message, type, code, NULL, NULL, NULL, NULL };
  mi_finding_add(out, &f);
}

mi_node *mi_findings_node (mi_pool *pool, const mi_findings_t *all) {
  mi_node *out = mi_node_new(pool, MI_T_LIST, (size_t) all->n);
  for (int k = 0; k < all->n; k++) {
    const mi_finding_t *f = &all->all[k];
    const mi_node      *more[4]  = { f->samples, f->columns, f->levels, f->features };
    static const char *const MORE[4] = { "samples", "columns", "levels", "features" };
    mi_node *x = mi_node_new(pool, MI_T_LIST, 8);
    size_t   n = 0;
    mi_node_set(pool, x, n++, "arg", f->arg ? mi_node_string(pool, f->arg) : mi_node_null(pool));
    mi_node_set(pool, x, n++, "message", mi_node_string(pool, f->message));
    mi_node_set(pool, x, n++, "type",    mi_node_string(pool, f->type));
    mi_node_set(pool, x, n++, "code",    mi_node_string(pool, f->code));
    for (int j = 0; j < 4; j++) if (more[j]) mi_node_set(pool, x, n++, MORE[j], mi_node_copy(pool, more[j]));
    x->n = mi_node_attr(x, "names")->n = n;
    out->v.list[k] = x;
  }
  return out;
}
