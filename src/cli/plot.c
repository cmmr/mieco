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

void cli_draw (cli_job_t *job, const mi_node *x, const mi_node *data) {

  // The plots that this result has, of those that its kind can have.
  const mi_node *info = mi_node_attr(x, ".mieco"), *plots = mi_node_get(info, "plots"), *kind = mi_node_get(info, "kind");
  const char    *has = "", *kinds = "", *type = job->plot.type;
  int            split = 0;
  for (size_t k = 0; plots && plots->type == MI_T_STRING && k < plots->n; k++) has = mi_text("%s%s%s", has, k ? " " : "", plots->v.s[k]);
  for (size_t k = 0; kind && kind->type == MI_T_STRING && k < kind->n; k++) {
    kinds  = mi_text("%s%s%s", kinds, k ? " " : "", kind->v.s[k]);
    split |= strcmp(kind->v.s[k], "split") == 0;
  }
  if (!*has) mi_input_error(NULL, NULL, "--plot: this result has no plot.");
  if (!type) type = mi_word(has, 0);
  if (!cli_among(type, has)) mi_input_error(NULL, NULL, "--plot.type: this result has the plots %s, not \"%s\".", cli_listed(has), type);
  const cli_figure_t *f = figure_of(kinds, type);
  if (!f) mi_not_native("plot", "--plot: this program, which needs no R, doesn't draw the plot \"%s\" of this result yet: " USE_R ".", type);

  // Its arguments: `x` is at hand, and so is the metadata, for those that name columns.
  cli_job_t          fig;
  const cli_specs_t *specs  = cli_specs(&f->fn, NULL);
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
  mi_node_set(NULL, given, n++, "x", (mi_node *) x);
  if (columns && data && !mi_json_get(inputs, "data")) mi_node_set(NULL, given, n++, "data", (mi_node *) data);
  given->n = mi_node_attr(given, "names")->n = n;
  fig.specs  = specs;
  fig.record = mi_json_new(MI_J_OBJECT);
  mi_json_set(fig.record, "inputs", inputs);
  mi_json_set(fig.record, "args",   args);
  cli_problems_t problems = { NULL, 0, 0 };
  const mi_node *all      = cli_prepare(&fig, &problems, given);
  if (problems.n) mi_input_error(problems.all[0].arg, NULL, "%s", problems.all[0].message);

  // Laid out, and written.
  mi_node *own = mi_node_new(NULL, MI_T_LIST, all->n), *device = mi_node_new(NULL, MI_T_LIST, 2);
  n = 0;
  for (size_t k = 0; k < all->n; k++) if (strcmp(mi_data_name(all, (int) k), "x") != 0) mi_node_set(NULL, own, n++, mi_data_name(all, (int) k), all->v.list[k]);
  own->n = n;
  if (n) mi_node_attr(own, "names")->n = n;
  mi_node_set(NULL, device, 0, "width",  mi_node_double(NULL, job->plot.width));
  mi_node_set(NULL, device, 1, "height", mi_node_double(NULL, job->plot.height));
  mi_node    *svg  = mi_call(".svg", mi_list(1, "figure", mi_call(".plot", mi_list(4, "x", x, "type", mi_node_string(NULL, type), "args", own, "device", device), NULL)), NULL);
  cli_file_t *file = cli_create(job->plot.file);
  mi_out_t    out  = cli_out(file);
  mi_out(&out, svg->v.s[0]);
  cli_close(file);
  cli.prefix = NULL;
}
