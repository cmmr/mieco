// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Figures: what the core draws of a result (plans/core_plots.md), as SVG.
// cli_plot_job() (R/cli_run.r), for the plots that the core has.

#include "cli.h"
#include "frame_data.h"

// The figure of a kind of result (words, the most specific first), or NULL.
static const cli_figure_t *figure_of (const char *kinds, const char *plot) {
  for (int k = 0; kinds && mi_word(kinds, k); k++)
    for (const cli_figure_t *f = CLI_FIGURES; f->kind; f++)
      if (strcmp(f->kind, mi_word(kinds, k)) == 0 && strcmp(f->plot, plot) == 0) return f;
  return NULL;
}

int cli_draws (const cli_fn_t *fn, const char *type) {
  if (!type && fn->plots) type = mi_word(fn->plots, 0);
  return type && figure_of(fn->kinds, type);
}

int cli_plot_has (const cli_fn_t *fn, const char *type, const char *arg) {
  const cli_figure_t *f = figure_of(fn->kinds, type ? type : mi_word(fn->plots, 0));
  return f && cli_param(cli_specs(&f->fn, NULL), arg) != NULL;
}

// The words of an element of a result's `.mieco`, with a space between.
static const char *words_in (const mi_node *x, const char *name) {
  const mi_node *v = mi_node_get(mi_node_attr(x, ".mieco"), name);
  const char    *s = "";
  for (size_t k = 0; v && v->type == MI_T_STRING && k < v->n; k++) s = mi_text("%s%s%s", s, k ? " " : "", v->v.s[k]);
  return s;
}

// The plots `types` as functions: "plot_volcano(), plot_ma()".
static const char *as_functions (const char *types) {
  const char *s = "";
  for (int k = 0; mi_word(types, k); k++) s = mi_text("%s%splot_%s()", s, k ? ", " : "", mi_word(types, k));
  return s;
}

const cli_figure_t *cli_figure_for (const cli_fn_t *fn, const mi_node *x) {
  const char *kinds = words_in(x, "kind"), *has = words_in(x, "plots");
  if (!*kinds) {
    if (strcmp(fn->draws, "tree") == 0) mi_not_native("tree", "This program, which needs no R, draws %s() of results of lefse() alone: " USE_R " for trees.", fn->name);
    mi_input_error(fn->params >= 0 ? cli_specs(fn, NULL)->param[0]->name : NULL, NULL, "%s() draws a result of mieco's, and the file holds none.", fn->name); // # nocov
  }
  const cli_figure_t *f = figure_of(kinds, fn->draws);
  if (f && !cli_among(fn->draws, has)) mi_input_error("kind", NULL, "%s() cannot draw this result: its plots are %s.", fn->name, *has ? as_functions(has) : "none");
  if (!f) mi_input_error("kind", NULL, "%s() cannot draw a result of kind \"%s\", %s%s.", fn->name, mi_word(kinds, 0), *has ? "whose plots are " : "which has no plot", *has ? as_functions(has) : "");
  return f;
}

// Lays a figure out and writes it: `args` are the plot's own, without the result `x`.
static const mi_node *write_figure (const cli_job_t *job, const char *type, const mi_node *x, const mi_node *args) {
  mi_node *own = mi_node_new(NULL, MI_T_LIST, args->n), *device = mi_node_new(NULL, MI_T_LIST, 2);
  size_t   n   = 0;
  for (size_t k = 0; k < args->n; k++) {
    if (args->v.list[k] == x) continue;
    // (A tree's layouts are plot_tree()'s `type`.)
    const char *name = mi_data_name(args, (int) k);
    mi_node_set(NULL, own, n++, strcmp(type, "tree") == 0 && strcmp(name, "type") == 0 ? "layout" : name, args->v.list[k]);
  }
  own->n = n;
  if (n) mi_node_attr(own, "names")->n = n;
  mi_node_set(NULL, device, 0, "width",  mi_node_double(NULL, job->plot.width));
  mi_node_set(NULL, device, 1, "height", mi_node_double(NULL, job->plot.height));
  const mi_node *fig  = mi_call(".plot", mi_list(4, "x", x, "type", mi_node_string(NULL, type), "args", own, "device", device), NULL);
  mi_node       *svg  = mi_call(".svg", mi_list(1, "figure", fig), NULL);
  cli_file_t    *file = cli_create(job->plot.file);
  mi_out_t       out  = cli_out(file);
  mi_out(&out, svg->v.s[0]);
  cli_close(file);
  return mi_node_get(fig, "value") ? mi_node_get(fig, "value") : x;
}

const mi_node *cli_draw_call (cli_job_t *job, const mi_node *args) {
  return write_figure(job, job->specs->fn->draws ? job->specs->fn->draws : "", mi_node_get(args, job->specs->param[0]->name), args);
}

void cli_draw (cli_job_t *job, const mi_node *x, const mi_node *data) {

  // The plots that this result has, of those that its kind can have.
  const char *has = words_in(x, "plots"), *kinds = words_in(x, "kind"), *type = job->plot.type;
  int         split = cli_among("split", kinds);
  if (!*has) mi_input_error(NULL, NULL, "--plot: this result has no plot.");
  if (!type) type = mi_word(has, 0);
  if (!cli_among(type, has)) mi_input_error(NULL, NULL, "--plot.type: this result has the plots %s, not \"%s\".", cli_listed(has), type);
  const cli_figure_t *f = figure_of(kinds, type);
  if (!f) mi_not_native("plot", "--plot: this program, which needs no R, doesn't draw the plot \"%s\" of this result yet: " USE_R ".", type); // # nocov

  // Its arguments: `x` is at hand, and so is the metadata, for those that name columns.
  cli_job_t          fig;
  const cli_specs_t *specs  = cli_specs(&f->fn, NULL);
  const char        *first  = specs->param[0]->name;
  mi_json_t         *inputs = mi_json_new(MI_J_OBJECT), *args = mi_json_new(MI_J_OBJECT);
  memset(&fig, 0, sizeof fig);
  cli.specs  = *specs;
  cli.prefix = "plot.";
  cli_give(specs, job->plot.flags, job->plot.n_flags, inputs, args);
  int columns = 0;
  for (size_t k = 0; k < args->n; k++) {
    int at = cli_param_at(specs, args->key[k]), type_of = specs->param[at]->type;
    columns |= type_of == P_SAMPLES || type_of == P_COLUMNS;
    if (!split && at >= specs->n - f->n_graphic - f->n_split && at < specs->n - f->n_graphic)
      mi_input_error(args->key[k], NULL, "`%s()` has no argument --plot.%s for a result of kind \"%s\".", f->fn.name, args->key[k], f->kind);
  }
  mi_node *given = mi_node_new(NULL, MI_T_LIST, 2);
  size_t   n     = 0;
  mi_node_set(NULL, given, n++, first, (mi_node *) x);
  if (columns && data && !mi_json_get(inputs, "data")) mi_node_set(NULL, given, n++, "data", (mi_node *) data);
  given->n = mi_node_attr(given, "names")->n = n;
  fig.specs  = specs;
  fig.record = mi_json_new(MI_J_OBJECT);
  mi_json_set(fig.record, "inputs", inputs);
  mi_json_set(fig.record, "args",   args);
  cli_problems_t problems = { NULL, 0, 0 };
  const mi_node *all      = cli_prepare(&fig, &problems, given);
  if (problems.n) mi_input_error(problems.all[0].arg, NULL, "%s", problems.all[0].message);

  (void) write_figure(job, type, x, all);
  cli.prefix = NULL;
}
