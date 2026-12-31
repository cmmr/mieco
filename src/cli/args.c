// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// From the words of a command to a job, and call records: cli_function(),
// cli_flags(), cli_job(), cli_value(), cli_call_read() and what they use
// (R/cli.r).

#include "cli.h"
#include "figure_file.h"
#include "frame_data.h"   // mi_word()


//======================================================
// The function that a word names.
//======================================================
const cli_fn_t *cli_function (const char *word) {

  char *name = (char *) mi_text("%s", word);
  for (char *c = name; *c; c++) if (*c == '-') *c = '_';
  int n = 0;
  for (const cli_fn_t *f = CLI_FNS; f->name; f++, n++) if (strcmp(f->name, name) == 0) return f;
  for (const cli_other_t *o = CLI_OTHERS; o->name; o++, n++) {
    if (strcmp(o->name, name) != 0) continue;
    if (o->why) mi_not_native(NULL, "%s() can't be run from the command line: %s", name, o->why);
    mi_not_native(NULL, "This program, which needs no R, can't run %s() yet: " USE_R ".", name);
  }

  const char **all = (const char **) mi_alloc((size_t) n, sizeof(const char *));
  n = 0;
  for (const cli_fn_t    *f = CLI_FNS;    f->name; f++) all[n++] = f->name;
  for (const cli_other_t *o = CLI_OTHERS; o->name; o++) all[n++] = o->name;
  mi_input_error(NULL, NULL, "mieco has no function \"%s\"%s", word, cli_near(name, all, n, 3, "", ": see `mieco --help`."));
}


//======================================================
// Words to flags.
//======================================================
int cli_flags (char *const *words, int n, cli_flag_t **out) {

  cli_flag_t  *flags  = (cli_flag_t *)  mi_alloc((size_t) n + 1, sizeof(cli_flag_t));
  const char **values = (const char **) mi_alloc((size_t) n + 1, sizeof(const char *));
  int          m = 0, v = 0;
  for (int k = 0; k < n; k++) {
    const char *w = words[k];
    if (strncmp(w, "--", 2) == 0 && w[2]) {
      size_t      len  = strcspn(w + 2, "=");
      char       *name = (char *) mi_text("%.*s", (int) len, w + 2);
      for (char *c = name; *c; c++) if (*c == '-') *c = '_';
      flags[m].name   = name;
      flags[m].values = values + v;
      flags[m].n      = 0;
      if (w[2 + len]) { values[v++] = w + 3 + len; flags[m].n = 1; }
      m++;
    }
    else if (strcmp(w, "--") == 0) mi_input_error(NULL, NULL, "\"--\" is not a flag.");
    else if (!m) mi_input_error(NULL, NULL, "\"%s\" is not a flag: arguments are given as `--name value`.", w);
    else { values[v++] = w; flags[m - 1].n++; }
  }
  *out = flags;
  return m;
}


//======================================================
// The flags of the program itself: how many values each
// takes, and whether it can be given more than once.
//======================================================
#define MANY INT_MAX

static const struct { const char *name; int least, most, again; } OWN[] = {
  { "out", 1, 1, 0 }, { "part", 2, 2, 1 }, { "result", 1, 1, 0 }, { "plot", 1, 1, 0 }, { "call", 1, 1, 0 },
  { "messages", 1, 1, 0 }, { "null", 1, MANY, 1 }, { "cpus", 1, 1, 0 }, { "samples", 1, 1, 0 },
  { "data.categorical", 1, MANY, 1 }, { "data.numeric", 1, MANY, 1 }, { "data.levels", 2, MANY, 1 }, { "data.missing", 1, MANY, 1 },
  { "tree.underscores", 0, 1, 0 }, { "key_defaults", 0, 1, 0 },
  { "plot.type", 1, 1, 0 }, { "plot.format", 1, 1, 0 }, { "plot.width", 1, 1, 0 }, { "plot.height", 1, 1, 0 }, { "plot.dpi", 1, 1, 0 },
};
#define N_OWN ((int) (sizeof(OWN) / sizeof(OWN[0])))

static int own_flag (const char *name) {
  for (int k = 0; k < N_OWN; k++) if (strcmp(OWN[k].name, name) == 0) return k;
  return -1;
}

// ... of the function `fn`: `samples` is an argument of plot_curve()'s own.
static int own_flag_of (const cli_fn_t *fn, const char *name) {
  return fn->draws && strcmp(name, "samples") == 0 && cli_param(cli_specs(fn, NULL), name) ? -1 : own_flag(name);
}

static int is_plot (const char *name) {
  return strncmp(name, "plot.", 5) == 0;
}

// The value of a flag that takes one, or NULL.
static const char *value_of (const cli_flag_t *flags, int n, const char *name) {
  for (int k = 0; k < n; k++) if (strcmp(flags[k].name, name) == 0 && flags[k].n) return flags[k].values[0];
  return NULL;
}

static const cli_flag_t *flag_of (const cli_flag_t *flags, int n, const char *name) {
  for (int k = 0; k < n; k++) if (strcmp(flags[k].name, name) == 0) return &flags[k];
  return NULL;
}


//======================================================
// The words of an argument: cli_value().
//======================================================

// "path" or "path::part". A name that a file has is never taken apart.
static mi_json_t *file_input (const char *path) {
  if (!*path) mi_input_error(NULL, NULL, "The name of a file is empty.");
  mi_json_t  *in  = mi_json_new(MI_J_OBJECT);
  const char *cut = NULL;
  for (const char *s = path + 1; *path && *s; s++) if (s[0] == ':' && s[1] == ':') cut = s;
  // (A "::" with something on both sides, though it may not be the last.)
  int apart = 0;
  for (const char *s = path + 1; *path && *s; s++) apart |= s[0] == ':' && s[1] == ':' && s[2];
  if (!apart || cli_exists(path)) { mi_json_set(in, "file", mi_json_str(path)); return in; }
  mi_json_set(in, "file", mi_json_str(mi_text("%.*s", (int) (cut - path), path)));
  mi_json_set(in, "part", mi_json_str(cut + 2));
  return in;
}

static mi_json_t *copy_object (const mi_json_t *x);

static mi_json_t *file_of (const char *arg, const char *const *words, int n) {
  (void) arg;
  (void) n;
  return file_input(words[0]);
}

// The columns of a set, always several values.
static mi_json_t *set_of (const char *arg, const char *const *words, int n) {
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  (void) arg;
  for (int k = 0; k < n; k++) mi_json_add(out, mi_json_str(words[k]));
  return out;
}

static mi_json_t *values_of (const char *arg, const char *const *words, int n) {
  (void) arg;
  return cli_untyped(words, n);
}

static void give_words (const cli_param_t *p, const char **words, int n, mi_json_t *inputs, mi_json_t *args) {

  const char *name = p->name;
  int         form = cli_file_form(p);
  mi_json_drop(inputs, name);
  mi_json_drop(args,   name);
  if (!n) {
    if (!(cli_types(p) & BIT(P_LOGICAL))) mi_input_error(name, NULL, "--%s needs a value.", name);
    mi_json_set(args, name, mi_json_lgl(1));
    return;
  }

  // Several files are several tables, by name. (And one by a name, where there can be
  // several: a block of a model of diablo().)
  size_t eq    = strcspn(words[0], "=");
  int    named = form == FORM_PATH && n == 1 && (cli_types(p) & BIT(P_LIST)) && eq && words[0][eq] && words[0][eq + 1] && !cli_exists(words[0]);
  if (form == FORM_TABLES || named || (form == FORM_PATH && n > 1)) {
    mi_json_t *tables = mi_json_new(MI_J_OBJECT), *in = mi_json_new(MI_J_OBJECT);
    cli_named(name, words, n, 1, tables, file_of);
    mi_json_set(in, "tables", tables);
    mi_json_set(inputs, name, in);
    return;
  }
  if (form == FORM_PATH) { mi_json_set(inputs, name, file_input(*words[0] == '@' ? words[0] + 1 : words[0])); return; }

  // A file where other values can be: "@file". A value that starts with "@"
  // is written "@@".
  // (An R object that may be other values too, a lineage for each feature or true:
  // one word is its file.)
  if (form == FORM_AT && p->type <= P_OBJECT && n == 1 && *words[0] != '@' && !cli_same(words[0], "true") && !cli_same(words[0], "false")) {
    mi_json_set(inputs, name, file_input(words[0]));
    return;
  }
  if (form == FORM_AT) {
    int file = 0;
    for (int k = 0; k < n; k++) file |= words[k][0] == '@' && words[k][1] != '@';
    if (file) {
      if (n > 1) mi_input_error(name, NULL, "--%s takes one file, or other values, not both.", name);
      mi_json_set(inputs, name, file_input(words[0] + 1));
      return;
    }
    for (int k = 0; k < n; k++) if (words[k][0] == '@') words[k]++;
  }

  named = 0;
  for (int k = 0; k < n; k++) named |= strchr(words[k], '=') != NULL;
  if (p->type == P_COLUMN_SETS || (p->type == P_LIST && named)) {
    mi_json_t *all = mi_json_new(MI_J_OBJECT);
    cli_named(name, words, n, 0, all, p->type == P_LIST ? values_of : set_of);
    mi_json_set(args, name, all);
  }
  else mi_json_set(args, name, p->type == P_LIST ? cli_untyped(words, n) : cli_typed(p, words, n));
}

// The words of a flag that can be given more than once, together.
static mi_json_t *all_of (const cli_flag_t *flags, int n, const char *name) {
  mi_json_t *out = mi_json_new(MI_J_ARRAY);
  for (int k = 0; k < n; k++)
    for (int j = 0; j < flags[k].n && strcmp(flags[k].name, name) == 0; j++) mi_json_add(out, mi_json_str(flags[k].values[j]));
  return out;
}

// The types of the metadata's columns, for each such table of the call.
static void give_types (const cli_specs_t *specs, const cli_flag_t *flags, int n, mi_json_t *inputs) {

  static const char *const TYPES[] = { "categorical", "numeric", "levels", "missing" };
  mi_json_t *types = mi_json_new(MI_J_OBJECT);
  for (int t = 0; t < 4; t++) {
    const char *flag = mi_text("data.%s", TYPES[t]);
    if (!flag_of(flags, n, flag)) continue;
    if (t != 2) { mi_json_set(types, TYPES[t], all_of(flags, n, flag)); continue; }
    mi_json_t *levels = mi_json_new(MI_J_OBJECT);
    for (int k = 0; k < n; k++) {
      if (strcmp(flags[k].name, flag) != 0) continue;
      const char *column = flags[k].values[0];
      if (mi_json_get(levels, column)) mi_input_error(NULL, NULL, "--data.levels gives the levels of \"%s\" twice.", column);
      mi_json_t *of = mi_json_new(MI_J_ARRAY);
      for (int j = 1; j < flags[k].n; j++) mi_json_add(of, mi_json_str(flags[k].values[j]));
      mi_json_set(levels, column, of);
    }
    mi_json_set(types, "levels", levels);
  }
  if (!types->n) return;

  int found = 0;
  for (size_t k = 0; k < inputs->n; k++) {
    const cli_param_t *p = cli_param(specs, inputs->key[k]);
    if (!p || !(cli_wants(p) & (BIT(P_METADATA) | BIT(P_TABLE)))) continue;
    mi_json_t *own = copy_object(&inputs->v.item[k]);
    for (size_t t = 0; t < types->n; t++) mi_json_set(own, types->key[t], &types->v.item[t]);
    inputs->v.item[k] = *own;
    found = 1;
  }
  if (!found) mi_input_error(NULL, NULL, "--data.%s needs a table of metadata, --data.", types->key[0]);
}

// The members of `x` in the order of the function's arguments, those that are
// none of its last.
static mi_json_t *in_order (const cli_specs_t *specs, const mi_json_t *x) {
  mi_json_t *out = mi_json_new(MI_J_OBJECT);
  for (int p = 0; p < specs->n; p++) {
    const mi_json_t *v = mi_json_get(x, specs->param[p]->name);
    if (v) mi_json_set(out, specs->param[p]->name, v);
  }
  for (size_t k = 0; k < x->n; k++) if (cli_param_at(specs, x->key[k]) < 0) mi_json_set(out, x->key[k], &x->v.item[k]);
  return out;
}

// Whether any argument takes a table whose samples may be on either side.
int cli_any_sided (const cli_specs_t *specs) {
  for (int k = 0; k < specs->n; k++) if (cli_sided(specs->param[k])) return 1;
  return 0;
}

static mi_json_t *copy_object (const mi_json_t *x) {
  mi_json_t *out = mi_json_new(MI_J_OBJECT);
  if (x && x->type == MI_J_OBJECT) for (size_t k = 0; k < x->n; k++) mi_json_set(out, x->key[k], &x->v.item[k]);
  return out;
}


int cli_is_side (const char *s) {
  return strcmp(s, "rows") == 0 || strcmp(s, "columns") == 0;
}

MI_NORET void cli_no_margin (const char *where) {
  mi_input_error("margin", NULL, "%sthere is no `margin` on the command line: --samples rows or --samples columns (the default) says "
                 "where a table of text has its samples.", where);
}


//======================================================
// What a command asks for: cli_job().
//======================================================

// The words of all the flags called `name`, without those before `from`; *n of them.
static const char **words_of (const cli_flag_t *flags, int n, const char *name, int *n_words) {
  int m = 0;
  for (int k = 0; k < n; k++) if (strcmp(flags[k].name, name) == 0) m += flags[k].n;
  const char **words = (const char **) mi_alloc((size_t) m + 1, sizeof(char *));
  m = 0;
  for (int k = 0; k < n; k++) if (strcmp(flags[k].name, name) == 0)
    for (int j = 0; j < flags[k].n; j++) words[m++] = flags[k].values[j];
  *n_words = m;
  return words;
}

// The value of a flag that is a number, or `other`.
static double number_of (const cli_flag_t *flags, int n, const char *name, double other, double least) {
  const char *v = value_of(flags, n, name);
  if (!v) return other;
  double x = cli_is_number(v) ? cli_number(v) : NAN;
  if (!mi_isfinite(x) || x < least) {
    char s[MI_NUMBER_LEN];
    mi_number_text(least, s);
    mi_input_error(NULL, NULL, "--%s must be a number of at least %s, not \"%s\".", name, s, v);
  }
  return x;
}

// The figure that --plot and its flags ask for.
static void give_plot (cli_job_t *job, const cli_flag_t *flags, int n) {
  const char *file = value_of(flags, n, "plot"), *fn = job->specs->fn->name, *plots = job->specs->fn->plots;
  if (!file) {
    for (int k = 0; k < n; k++)
      if (is_plot(flags[k].name)) mi_input_error(NULL, NULL, "--%s needs --plot, the file of the figure.", flags[k].name);
    return;
  }
  if (strcmp(file, "-") == 0) mi_input_error(NULL, NULL, "--plot must be a file: a figure can't go to the standard output.");
  const char *format = value_of(flags, n, "plot.format"), *type = value_of(flags, n, "plot.type");
  if (!format) {
    const char *base = file;
    for (const char *s = file; *s; s++) if (*s == '/') base = s + 1;
    format = strrchr(base, '.') ? strrchr(base, '.') + 1 : base;
  }
  job->plot.format = fig_file_format(format);
  if (job->plot.format < 0)
    mi_input_error(NULL, NULL, "--plot: a figure is an SVG, PDF or PNG file: end its name in .svg, .pdf or .png, or give --plot.format.");
  job->plot.file   = file;
  job->plot.width  = number_of(flags, n, "plot.width",  7, 0.1);
  job->plot.height = number_of(flags, n, "plot.height", 7, 0.1);
  job->plot.dpi    = number_of(flags, n, "plot.dpi",    150, 1);
  double size[2];
  if (job->plot.format == FIG_FILE_PNG && !fig_png_size(job->plot.width, job->plot.height, job->plot.dpi, size))   // (Known before the work starts.)
    mi_input_error(NULL, NULL, "--plot: a figure of %.0f by %.0f pixels is too large for a PNG file: " FIG_PNG_LIMITS ". Give a smaller --plot.dpi, --plot.width or --plot.height.", size[0], size[1]);
  if (job->specs->fn->draws) {
    int theirs = type != NULL;
    for (int k = 0; k < n; k++) theirs |= own_flag(flags[k].name) < 0 && is_plot(flags[k].name);
    if (theirs) mi_input_error(NULL, NULL, "%s() draws one figure, and its arguments are flags of their own: leave out \"plot.\" before them.", fn);
    return;
  }
  if (!plots) mi_input_error(NULL, NULL, "--plot: a result of %s() has no plot.", fn);
  if (type && !cli_among(type, plots))
    mi_input_error(NULL, NULL, "--plot.type: a result of %s() has the plots %s, not \"%s\".", fn, cli_listed(plots), type);
  job->plot.type = type;
  // What this program can't draw is known before the work starts.
  if (!cli_draws(job->specs->fn, type))
    mi_not_native("plot", "--plot: this program, which needs no R, doesn't draw the plot \"%s\" of %s() yet: " USE_R ", also from a file that --result writes.",
                  type ? type : mi_word(plots, 0), fn);

  job->plot.flags = (cli_flag_t *) mi_alloc((size_t) n + 1, sizeof(cli_flag_t));
  for (int k = 0; k < n; k++) {
    if (own_flag(flags[k].name) >= 0 || !is_plot(flags[k].name)) continue;
    int before = 0;
    for (int j = 0; j < job->plot.n_flags; j++) before |= strcmp(job->plot.flags[j].name, flags[k].name + 5) == 0;
    if (before) continue;
    cli_flag_t *f = &job->plot.flags[job->plot.n_flags++];
    f->name   = flags[k].name + 5;
    f->values = words_of(flags, n, flags[k].name, &f->n);
    if (!cli_plot_has(job->specs->fn, type, f->name))
      mi_input_error(f->name, NULL, "--plot.%s: the %s of a result of %s() %s no such argument.", f->name,
                     type ? mi_text("plot \"%s\"", type) : "plots", fn, type ? "has" : "have");
  }
}

// The words of the function's arguments, in the record's `inputs` and `args`.
void cli_give (const cli_specs_t *specs, const cli_flag_t *flags, int n, mi_json_t *inputs, mi_json_t *args) {
  for (int k = 0; k < n; k++) {
    int before = 0, m;
    for (int j = 0; j < k; j++) before |= strcmp(flags[j].name, flags[k].name) == 0;
    if (before) continue;
    const cli_param_t *p = cli_param(specs, flags[k].name);
    if (!p && strcmp(flags[k].name, "margin") == 0 && cli_any_sided(specs)) cli_no_margin("--margin: ");
    if (!p) {
      const char *names[MAX_PARAMS];
      for (int j = 0; j < specs->n; j++) names[j] = specs->param[j]->name;
      mi_input_error(flags[k].name, NULL, "%s() has no argument --%s%s", specs->fn->name, flags[k].name,
                     cli_near(flags[k].name, names, specs->n, 1, "--", mi_text(": see `mieco %s --help`.", specs->fn->name)));
    }
    const char **words = words_of(flags, n, flags[k].name, &m);
    give_words(p, words, m, inputs, args);
  }
}

void cli_job (const cli_fn_t *fn, const cli_specs_t *specs, const cli_flag_t *flags, int n, const mi_json_t *record, cli_job_t *job) {

  memset(job, 0, sizeof(*job));

  for (int k = 0; k < n; k++) {
    int o = own_flag_of(fn, flags[k].name), least, times = 0;
    if (o < 0) continue;
    least = OWN[o].least;
    if (flags[k].n > OWN[o].most && !least)
      mi_input_error(NULL, NULL, "--%s takes at most 1 value, not %d.", flags[k].name, flags[k].n);
    if (flags[k].n < least || flags[k].n > OWN[o].most)
      mi_input_error(NULL, NULL, "--%s takes %s%d value%s, not %d.", flags[k].name,
                     OWN[o].most == MANY ? "at least " : "", least, least > 1 ? "s" : "", flags[k].n);
    for (int j = 0; j < n; j++) times += strcmp(flags[j].name, flags[k].name) == 0;
    if (times > 1 && !OWN[o].again) mi_input_error(NULL, NULL, "--%s is given twice.", flags[k].name);
  }
  const char *side = own_flag_of(fn, "samples") < 0 ? NULL : value_of(flags, n, "samples");
  if (side && !cli_is_side(side)) mi_input_error("samples", NULL, "--samples must be \"rows\" or \"columns\", not \"%s\".", side);
  const char *said = value_of(flags, n, "messages");
  if (said && strcmp(said, "text") != 0 && strcmp(said, "json") != 0)
    mi_input_error(NULL, NULL, "--messages must be \"text\" or \"json\", not \"%s\".", said);

  // The function's arguments, and those of the method that it is to run.
  mi_json_t  *inputs = copy_object(mi_json_get(record, "inputs")), *args = copy_object(mi_json_get(record, "args"));
  const char *chosen = NULL;
  if (fn->selector) {
    const mi_json_t *was = mi_json_get(args, fn->selector);
    chosen = value_of(flags, n, fn->selector);
    if (!chosen && was && was->type == MI_J_STRING) chosen = was->v.s;
  }
  if (!specs) specs = cli_specs(fn, chosen);
  job->specs = specs;
  cli.specs  = *specs;
  cli_flag_t *mine   = (cli_flag_t *) mi_alloc((size_t) n + 1, sizeof(cli_flag_t));
  int         n_mine = 0;
  for (int k = 0; k < n; k++) if (own_flag_of(fn, flags[k].name) < 0 && !is_plot(flags[k].name)) mine[n_mine++] = flags[k];
  cli_give(specs, mine, n_mine, inputs, args);
  for (int k = 0; k < n; k++) {
    if (strcmp(flags[k].name, "null") != 0) continue;
    for (int j = 0; j < flags[k].n; j++) {
      char *name = (char *) mi_text("%s", flags[k].values[j]);
      for (char *c = name; *c; c++) if (*c == '-') *c = '_';
      if (!cli_param(specs, name)) mi_input_error(NULL, NULL, "--null: %s() has no argument \"%s\".", fn->name, name);
      mi_json_drop(inputs, name);
      mi_json_set(args, name, mi_json_new(MI_J_NULL));
    }
  }

  // Whether what a file says of its samples stands for arguments (study_keys.h).
  const cli_flag_t *on = flag_of(flags, n, "key_defaults");
  job->key_defaults = !on ? -1 : !on->n || cli_same(on->values[0], "true") ? 1 : cli_same(on->values[0], "false") ? 0 : -2;
  if (job->key_defaults == -2) mi_input_error(NULL, NULL, "--key-defaults must be true or false.");

  // How files are read.
  give_types(specs, flags, n, inputs);
  const cli_flag_t *under = flag_of(flags, n, "tree.underscores");
  if (under) {
    int yes = !under->n || cli_same(under->values[0], "true"), found = 0;
    if (!yes && !cli_same(under->values[0], "false")) mi_input_error(NULL, NULL, "--tree.underscores must be true or false.");
    for (size_t k = 0; k < inputs->n; k++) {
      const cli_param_t *p = cli_param(specs, inputs->key[k]);
      if (!p || !(cli_wants(p) & BIT(P_TREE))) continue;
      mi_json_t *own = copy_object(&inputs->v.item[k]);
      mi_json_set(own, "underscores", mi_json_lgl(yes));
      inputs->v.item[k] = *own;
      found = 1;
    }
    if (!found) mi_input_error(NULL, NULL, "--tree.underscores needs a tree.");
  }

  // Where the samples are, for every table of counts.
  if (side) {
    int found = 0;
    if (!cli_any_sided(specs)) mi_input_error("samples", NULL, "--samples: %s() takes no table of counts.", fn->name);
    for (size_t k = 0; k < inputs->n; k++) {
      const cli_param_t *p = cli_param(specs, inputs->key[k]);
      if (!p || !cli_sided(p)) continue;
      mi_json_t *own = copy_object(&inputs->v.item[k]), *tables = mi_json_get(own, "tables");
      if (tables && tables->type == MI_J_OBJECT) {
        tables = copy_object(tables);
        for (size_t t = 0; t < tables->n; t++) {
          mi_json_t *one = copy_object(&tables->v.item[t]);
          mi_json_set(one, "samples", mi_json_str(side));
          tables->v.item[t] = *one;
        }
        mi_json_set(own, "tables", tables);
      }
      else mi_json_set(own, "samples", mi_json_str(side));
      inputs->v.item[k] = *own;
      found = 1;
    }
    if (!found) mi_input_error("samples", NULL, "--samples needs a table of counts.");
    job->side = side;
  }

  job->record = mi_json_new(MI_J_OBJECT);
  mi_json_set(job->record, "mieco_call",    mi_json_num(1));
  mi_json_set(job->record, "mieco_version", mi_json_str(mieco_version()));
  mi_json_set(job->record, "fn",            mi_json_str(fn->name));
  mi_json_set(job->record, "inputs",        in_order(specs, inputs));
  mi_json_set(job->record, "args",          in_order(specs, args));
  // (Of a call that is run again: what a file's keys gave, and no flag has changed since.)
  const mi_json_t *was = mi_json_get(record, "keys"), *had = mi_json_get(record, "args");
  mi_json_t       *keys = mi_json_new(MI_J_OBJECT);
  for (size_t k = 0; was && was->type == MI_J_OBJECT && k < was->n; k++) {
    const mi_json_t *then = mi_json_get(had, was->key[k]), *now = mi_json_get(args, was->key[k]);
    if (was->v.item[k].type == MI_J_STRING && then && now && then->type == MI_J_STRING && now->type == MI_J_STRING && strcmp(then->v.s, now->v.s) == 0)
      mi_json_set(keys, was->key[k], &was->v.item[k]);
  }
  if (keys->n) { mi_json_set(job->record, "keys", keys); mi_json_set(job->record, "key_defaults", mi_json_lgl(1)); }

  // The files to write.
  job->parts = (cli_part_t *) mi_alloc((size_t) n + 1, sizeof(cli_part_t));
  for (int k = 0; k < n; k++) {
    if (strcmp(flags[k].name, "part") != 0) continue;
    if (!cli_among(flags[k].values[0], fn->parts))
      mi_input_error(NULL, NULL, "--part: a result of %s() has no part \"%s\"%s%s.", fn->name, flags[k].values[0],
                     fn->parts ? ". Its parts: " : "", fn->parts ? cli_listed(fn->parts) : "");
    job->parts[job->n_parts].name   = flags[k].values[0];
    job->parts[job->n_parts++].file = flags[k].values[1];
  }
  job->out    = value_of(flags, n, "out");
  job->result = value_of(flags, n, "result");
  job->call   = value_of(flags, n, "call");
  if (job->result && strcmp(job->result, "-") == 0)
    mi_input_error(NULL, NULL, "--result must be a file: a moxi file can't go to the standard output.");
  give_plot(job, flags, n);

  const char **to   = (const char **) mi_alloc((size_t) job->n_parts + 4, sizeof(const char *));
  int          n_to = 0;
  if (job->out) to[n_to++] = job->out;
  for (int k = 0; k < job->n_parts; k++) to[n_to++] = job->parts[k].file;
  if (job->result)    to[n_to++] = job->result;
  if (job->call)      to[n_to++] = job->call;
  if (job->plot.file) to[n_to++] = job->plot.file;
  for (int k = 0; k < n_to; k++)
    for (int j = 0; j < k; j++)
      if (strcmp(to[j], to[k]) == 0) mi_input_error(NULL, NULL, "Two flags write to \"%s\".", to[k]);
  if (!n_to && !fn->draws) job->out = "-";

  const char *cpus = value_of(flags, n, "cpus");
  if (cpus) {
    size_t len = strspn(cpus, "0123456789");
    if (!len || cpus[len] || len > 5 || *cpus == '0')
      mi_input_error(NULL, NULL, "--cpus must be a whole number of at least 1, not \"%s\".", cpus);
    job->cpus = atoi(cpus);
  }
}


//======================================================
// Call records: cli_call_read(), cli_call_check().
//======================================================
mi_json_t *cli_call_read (const char *path) {
  if (!cli_exists(path)) mi_input_error(NULL, NULL, "There is no file \"%s\".", path);
  mi_source_t src  = { "file", "`file`", path };
  size_t      n;
  char       *text = cli_read_file(path, &n, NULL, &src);
  if (cli_kind_of_file(text, n) == FILE_MOXI) {
    moxi_file  *f    = mi_moxi_open(NULL, text, n, &src);
    const char *call = mi_result_in(f) ? mi_result_call(f) : NULL;
    if (!call) mi_input_error(NULL, NULL, "The file \"%s\" holds no call of mieco.", path);
    text = (char *) mi_text("%s", call);
    n    = strlen(text);
  }
  text = mi_text_check(text, &n, &src);
  const mi_json_t *doc = mi_json_parse(text, n, mi_text("The file \"%s\"", path));
  const mi_json_t *version = mi_json_get(doc, "mieco_call");
  if (!version || version->type == MI_J_NULL) mi_input_error(NULL, NULL, "The file \"%s\" holds no call of mieco.", path);
  return cli_call_check(doc);
}

mi_json_t *cli_call_check (const mi_json_t *x) {

  static const char *const KNOWN[] = { "mieco_call", "mieco_version", "fn", "inputs", "args", "keys", "key_defaults" };
  mi_json_t *doc = copy_object(x);
  mi_json_as_r(doc);
  const mi_json_t *version = mi_json_get(doc, "mieco_call"), *fn = mi_json_get(doc, "fn");
  if (!version || version->type != MI_J_NUMBER || version->v.d > 1) {
    char v[MI_NUMBER_LEN] = "?";
    if (version && version->type == MI_J_NUMBER) mi_number_text(version->v.d, v);
    mi_input_error(NULL, NULL, "The call has version %s of the format, which a later mieco wrote: this one reads version 1.", v);
  }
  for (size_t k = 0; k < doc->n; k++) {
    int known = 0;
    for (int j = 0; j < 7; j++) known |= strcmp(doc->key[k], KNOWN[j]) == 0;
    if (!known) mi_input_error(NULL, NULL, "A call has no \"%s\". It has: mieco_call, mieco_version, fn, inputs, args, keys, key_defaults.", doc->key[k]);
  }
  if (!fn || fn->type != MI_J_STRING) mi_input_error(NULL, NULL, "The call names no function (`fn`).");
  for (int k = 3; k < 6; k++) {
    const mi_json_t *v = mi_json_get(doc, KNOWN[k]);
    if (v && v->type != MI_J_NULL && v->type != MI_J_OBJECT && !(v->type == MI_J_ARRAY && !v->n))
      mi_input_error(NULL, NULL, "The call's `%s` must be an object, named by argument.", KNOWN[k]);
  }
  mi_json_set(doc, "fn", mi_json_str(cli_function(fn->v.s)->name));
  const mi_json_t *inputs = mi_json_get(doc, "inputs");
  if (inputs && inputs->type == MI_J_OBJECT)
    for (size_t k = 0; k < inputs->n; k++) {
      const mi_json_t *file = mi_json_get(&inputs->v.item[k], "file"), *tables = mi_json_get(&inputs->v.item[k], "tables");
      if ((file && file->type != MI_J_NULL) == (tables && tables->type != MI_J_NULL))
        mi_input_error(inputs->key[k], NULL, "The call's input \"%s\" needs a `file`, or `tables`.", inputs->key[k]);
      int several = tables && tables->type == MI_J_OBJECT;
      for (size_t t = 0; t < (several ? tables->n : 1); t++) {
        const mi_json_t *side = mi_json_get(several ? &tables->v.item[t] : &inputs->v.item[k], "samples");
        if (side && side->type != MI_J_NULL && !(side->type == MI_J_STRING && cli_is_side(side->v.s)))
          mi_input_error(inputs->key[k], NULL, "The call's input \"%s\" must have \"rows\" or \"columns\" as its `samples`.", inputs->key[k]);
      }
    }
  return doc;
}
