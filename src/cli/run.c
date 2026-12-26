// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Running a job: cli_prepare(), cli_input(), cli_read(), cli_samples(),
// cli_check_sides(), cli_compute(), cli_run(), cli_check() and
// cli_result_write() (R/cli_run.r, R/cli.r, R/cli_files.r).

#include "cli.h"
#include "frame_data.h"
#include "moxi_write.h"

#include <time.h>

struct input;
static mi_node *prepare_and_run (cli_job_t *job, struct input *in);


//======================================================
// Inputs.
//======================================================
static int says (const mi_json_t *input, const char *name) {
  const mi_json_t *x = mi_json_get(input, name);
  return x && x->type != MI_J_NULL && !((x->type == MI_J_ARRAY || x->type == MI_J_OBJECT) && !x->n);
}

// An input, read. Of a moxi file or a BIOM table, `value` is the part that the
// argument takes, and `file` the whole.
typedef struct input {
  mi_node    *value;
  int         is_moxi;     // It is of the study in the file,
  mi_moxi_t   moxi;
  int         taken;       // or the result in it.
  moxi_file  *file;
  const char *part;        // What followed `::`, or NULL.
  mi_source_t src;
} input_t;

// Text in a call record: one string, or an array of them.
static mi_strs_t strings_of (const mi_json_t *x, const char *arg, const char *name) {
  mi_strs_t out = { NULL, 0 };
  if (!x || x->type == MI_J_NULL) return out;
  size_t       n = x->type == MI_J_ARRAY ? x->n : 1;
  const char **s = (const char **) mi_alloc(n + 1, sizeof(const char *));
  for (size_t k = 0; k < n; k++) {
    const mi_json_t *v = x->type == MI_J_ARRAY ? &x->v.item[k] : x;
    if (v->type != MI_J_STRING || n >= INT_MAX) mi_input_error(arg, NULL, "The call's input \"%s\" has something else than text in `%s`.", arg, name);
    s[k] = v->v.s;
  }
  out.s = s;
  out.n = (int) n;
  return out;
}

static mi_node *read_data (const mi_text_table_t *t, const mi_json_t *input, const mi_source_t *src) {
  mi_column_types_t say;
  const mi_json_t  *levels = mi_json_get(input, "levels");
  memset(&say, 0, sizeof say);
  say.categorical = strings_of(mi_json_get(input, "categorical"), src->arg, "categorical");
  say.numeric     = strings_of(mi_json_get(input, "numeric"),     src->arg, "numeric");
  say.missing     = strings_of(mi_json_get(input, "missing"),     src->arg, "missing");
  if (levels && levels->type == MI_J_OBJECT) {
    mi_levels_t *each = (mi_levels_t *) mi_alloc(levels->n + 1, sizeof(mi_levels_t));
    for (size_t k = 0; k < levels->n; k++) {
      each[k].column = levels->key[k];
      each[k].levels = strings_of(&levels->v.item[k], src->arg, "levels");
    }
    say.levels   = each;
    say.n_levels = (int) levels->n;
  }
  return mi_table_text_data(t, &say, src);
}

// The parts of a moxi file (or of a BIOM table) that argument `p` takes. (The
// metadata goes with each, for the check of where another table has its samples.)
static void take_parts (moxi_file *f, const mi_json_t *input, const cli_param_t *p, const mi_source_t *src, input_t *in) {
  const mi_json_t *part = mi_json_get(input, "part");
  int              want = MI_MOXI_DATA | (p->type == P_COUNTS ? MI_MOXI_COUNTS | MI_MOXI_TREE : p->type == P_TREE ? MI_MOXI_TREE : 0);
  in->file = f;
  in->part = part && part->type == MI_J_STRING ? part->v.s : NULL;
  in->src  = *src;
  mi_moxi_parts(f, in->part, want, src, &in->moxi);
  in->is_moxi = 1;
  in->value   = p->type == P_COUNTS ? in->moxi.counts : p->type == P_TREE ? in->moxi.tree : in->moxi.data;
}

// Whether an argument takes the result in a moxi file, and not the study: one of a kind
// that it is for, or any where it takes no study or the file has none. cli_takes().
static int takes_result (const cli_param_t *p, const mi_node *x, moxi_file *f) {
  switch (p->type) {
    case P_COUNTS:   return mi_result_is(x, "table batch") || mi_result_alone(f);
    case P_TREE:     return mi_node_inherits(x, "phylo");
    case P_METADATA: return mi_result_is(x, "types");
  }
  return 1;
}

// A file: cli_read(). *side gets where a table of counts has its samples (the matrix
// has them in rows), and *call the record of the call that made a result.
static void read_input (char *text, size_t n, int kind, const mi_json_t *input, const char **side, const mi_json_t **call, const cli_param_t *p,
                        const mi_source_t *src, input_t *in) {

#define BAD(why) mi_input_error(src->arg, NULL, "%s: the file \"%s\" %s", src->label, src->file, why)
  if (kind != FILE_TABLE && (says(input, "categorical") || says(input, "numeric") || says(input, "levels") || says(input, "missing")))
    BAD("is not a table of text: its columns have their types.");
  if (kind == FILE_MOXI) {
    moxi_file *f = mi_moxi_open(NULL, text, n, src);
    if (mi_result_in(f) && !mi_json_get(input, "part")) {
      mi_node *x = mi_result_take(f, src);
      if (takes_result(p, x, f)) {
        const char *made = mi_result_call(f);
        in->value = x;
        in->taken = 1;
        in->file  = f;
        if (made) *call = mi_json_parse((char *) mi_text("%s", made), strlen(made), mi_text("%s: the call in the file \"%s\"", src->label, src->file));
        return;
      }
    }
    if (p->type != P_COUNTS && p->type != P_METADATA && p->type != P_TREE) BAD("is a moxi file, which this argument doesn't take.");
    take_parts(f, input, p, src, in);
    return;
  }
  if (kind == FILE_BIOM) {
    int form = mi_biom_form(text, n);
    if (p->type != P_COUNTS && p->type != P_METADATA) BAD("is a BIOM table, which this argument doesn't take.");
    const mi_json_t *said = mi_json_get(input, "samples");
    if (form == MI_BIOM_TABLE && said && said->type == MI_J_STRING && strcmp(said->v.s, "rows") == 0)
      BAD("is a BIOM table, by its first header field, whose samples are in columns: leave out --samples rows. "
          "If the table was turned, and its samples are in rows, give that field another name.");
    if (form == MI_BIOM_TABLE) *side = "columns";
    if (form != MI_BIOM_HDF5) text = mi_text_check(text, &n, src);
    take_parts(mi_moxi_biom(text, n, src), input, p, src, in);
    return;
  }

  text = mi_text_check(text, &n, src);
  if (kind == FILE_NEWICK) {
    if (p->type != P_TREE) BAD("looks like a Newick tree, which this argument doesn't take.");
    const mi_json_t *under = mi_json_get(input, "underscores");
    in->value = mi_tree_text_read(text, n, under && under->type == MI_J_TRUE, src);
    return;
  }
  if (p->type == P_TREE) BAD("is not a Newick tree.");
#undef BAD

  mi_text_table_t *t    = mi_table_text_read(text, n, src);
  const mi_json_t *part = mi_json_get(input, "part"), *said = mi_json_get(input, "samples");
  const char      *of   = part && part->type == MI_J_STRING ? part->v.s : NULL;
  switch (p->type) {
    case P_METADATA: in->value = read_data(t, input, src);            return;
    case P_DIST:     in->value = mi_table_text_dist(t, of, src);      return;
    case P_SAMPLES:  in->value = mi_table_text_values(t, of, src);    return;
    case P_ALPHA:    in->value = mi_table_text_matrix(t, 0, src);     return;
  }
  *side = said && said->type == MI_J_STRING ? said->v.s : "columns";
  int rows = strcmp(*side, "rows") == 0;
  in->value = mi_table_text_counts(t, !rows, src);
}

// One input as a node; `input` gets the file's MD5 and, for a result file,
// the call that made it.
static void take_input (mi_json_t *input, const cli_param_t *p, input_t *in) {

  mi_source_t src = { p->name, mi_text("--%s", p->name), NULL };
  if (says(input, "tables")) mi_input_error(p->name, NULL, "--%s takes one file, not several tables.", p->name);
  const mi_json_t *file = mi_json_get(input, "file"), *made = mi_json_get(input, "call");
  if (!file || file->type != MI_J_STRING) mi_input_error(p->name, NULL, "The call's input \"%s\" names no file.", p->name);
  src.file = file->v.s;

  // A file that is gone, made again.
  if (!cli_exists(src.file) && made && made->type == MI_J_OBJECT) {
    mi_json_t      *call = cli_call_check(made);
    const cli_fn_t *fn   = cli_function(mi_json_get(call, "fn")->v.s), *outer = cli.fn;
    cli_say("note", mi_text("--%s: there is no file \"%s\": making it again with %s().", p->name, src.file, fn->name));
    cli_job_t job;
    cli_job(fn, NULL, 0, call, &job);
    input_t *own = (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t));
    in->value = prepare_and_run(&job, own);
    cli.fn    = outer;
    return;
  }

  char       md5[33];
  size_t     n;
  char      *text = cli_read_file(src.file, &n, md5, &src);
  int        kind = cli_kind_of_file(text, n);
  const mi_json_t *call = NULL;
  const char      *side = NULL;
  read_input(text, n, kind, input, &side, &call, p, &src, in);

  if (side) mi_json_set(input, "samples", mi_json_str(side)); else mi_json_drop(input, "samples");
  const mi_json_t *was = mi_json_get(input, "md5");
  if (was && was->type != MI_J_NULL && !(was->type == MI_J_STRING && strcmp(was->v.s, md5) == 0))
    cli_say("warning", mi_text("The file \"%s\" is not the one that the call was made with: its MD5 differs.", src.file));
  mi_json_set(input, "md5", mi_json_str(mi_text("%s", md5)));
  if (call) {
    mi_json_as_r((mi_json_t *) call);
    mi_json_set(input, "call", call);
  }
  else mi_json_drop(input, "call");
}


//======================================================
// The samples: cli_samples(), cli_check_sides().
//======================================================
static int is_table (const mi_node *x) {
  return mi_node_inherits(x, "data.frame");
}

// The names of the samples of an input, or NULL.
static const mi_node *names_in (const mi_node *x) {
  const mi_node *names = NULL, *dn;
  if (!x || is_table(x)) return NULL;
  if (mi_node_inherits(x, "dist"))   names = mi_node_attr(x, "Labels");
  else if (mi_node_attr(x, "dim")) {
    // (Of a moxi file, a table may have its samples in columns.)
    const mi_node *m = mi_node_attr(x, ".margin");
    names = (dn = mi_node_attr(x, "dimnames")) && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[m && m->v.i[0] == 2] : NULL;
  }
  else if (mi_is_atomic(x))          names = mi_node_attr(x, "names");
  return names && names->type == MI_T_STRING && names->n && names->n <= INT_MAX ? names : NULL;
}

// The names `a` in `b`: how many are there; *at gets where each is, or -1.
static int found_in (const mi_node *a, const mi_node *b, int **at) {
  return (int) a->n - mi_match_names(a->v.s, (int) a->n, b->v.s, (int) b->n, at);
}

// The metadata of the samples that the input has, for the checks (every
// function ignores the rows of `data` for other samples), or NULL.
static const mi_node *samples_of (const cli_fn_t *fn, const mi_json_t *inputs, const input_t *in) {

  int            at   = cli_param_at(fn, "data");
  const mi_node *data = at < 0 ? NULL : in[at].value;
  for (size_t k = 0; k < inputs->n && !data; k++) {
    const input_t *i = &in[cli_param_at(fn, inputs->key[k])];
    if (i->is_moxi) { data = i->moxi.data; break; }
  }
  data = data ? mi_sample_data(data) : NULL;
  const mi_node *rows = data ? mi_node_attr(data, "row.names") : NULL;
  if (!data || !is_table(data) || !data->n || !rows || rows->type != MI_T_STRING) return NULL;

  for (size_t k = 0; k < inputs->n; k++) {
    int            p   = cli_param_at(fn, inputs->key[k]), *row;
    const mi_node *ids = p == at ? NULL : names_in(in[p].value);
    if (!ids || found_in(ids, rows, &row) < (int) ids->n) continue;
    mi_node *out = mi_node_new(NULL, MI_T_LIST, data->n);
    for (size_t j = 0; j < data->n; j++) out->v.list[j] = mi_take(data->v.list[j], row, (int) ids->n);
    mi_node_set_attr(NULL, out, "names",     mi_node_attr(data, "names"));
    mi_node_set_attr(NULL, out, "row.names", (mi_node *) ids);
    mi_node_set_attr(NULL, out, "class",     mi_node_string(NULL, "data.frame"));
    return out;
  }
  return data;
}

// Values per sample from a file, in the order of the samples of `data`: NULL
// when one of them has none.
static const mi_node *in_order_of (const mi_node *values, const mi_node *data) {
  if (!data || !values) return values;
  const mi_node *rows = mi_node_attr(data, "row.names"), *names = names_in(values);
  int           *at;
  if (!names || found_in(rows, names, &at) < (int) rows->n) return NULL;
  return mi_take(values, at, (int) rows->n);
}

// Refuses a table of counts whose samples are not on the side that was said, by
// --samples or by default, but on the other. The samples are known from the
// metadata, else from the other inputs that name them, and the features from a
// tree.
static void check_side (const cli_fn_t *fn, const mi_json_t *inputs, const input_t *in, const mi_node *data) {

  const mi_json_t *side = mi_json_get(mi_json_get(inputs, "counts"), "samples");
  if (!side) return;   // (Not a table of text.)
  const mi_node *names = mi_node_attr(in[cli_param_at(fn, "counts")].value, "dimnames"), *known = data ? mi_node_attr(data, "row.names") : NULL;
  if (!names) return;
  int found[2] = { 0, 0 }, tips[2] = { 0, 0 }, *at;
  for (size_t k = 0; k < inputs->n; k++) {
    int            p    = cli_param_at(fn, inputs->key[k]), type = CLI_PARAMS[fn->params[p]].type;
    const mi_node *tree = !in[p].is_moxi && mi_node_inherits(in[p].value, "phylo") ? mi_node_get(in[p].value, "tip.label") : NULL;
    const mi_node *some = !data && (type == P_SAMPLES || type == P_ALPHA) ? names_in(in[p].value) : NULL;
    for (int j = 0; j < 2; j++) {
      const mi_node *x = names->v.list[j];
      if (x->type != MI_T_STRING) continue;
      if (some) found[j] += found_in(x, some, &at);
      if (tree && tree->type == MI_T_STRING && tree->n <= INT_MAX) tips[j] += found_in(x, tree, &at);
    }
  }
  for (int j = 0; j < 2 && known; j++) if (names->v.list[j]->type == MI_T_STRING) found[j] = found_in(names->v.list[j], known, &at);

  const char *other = strcmp(side->v.s, "rows") == 0 ? "columns" : "rows";
  if (found[0]) return;
  if (found[1])
    mi_input_error("samples", NULL, "--counts: the samples%s are in the %s of the table, not in its %s: give --samples %s.",
                   data ? " of the metadata" : "", other, side->v.s, other);
  if (tips[0] && !tips[1])
    mi_input_error("samples", NULL, "--counts: the tips of the tree are in the %s of the table, where its samples should be: give --samples %s.",
                   side->v.s, other);
}


//======================================================
// The job with its inputs read and its arguments
// checked, as the arguments of the call: cli_prepare().
//======================================================
static mi_node *prepare (cli_job_t *job, cli_problems_t *problems, input_t *in) {

  const cli_fn_t *fn     = job->fn;
  mi_json_t      *inputs = mi_json_get(job->record, "inputs"), *args = mi_json_get(job->record, "args");
  cli.fn = fn;

  // (A record can name arguments that the function hasn't.)
  if (cli_param(fn, "counts") && (mi_json_get(inputs, "margin") || mi_json_get(args, "margin"))) cli_no_margin("The call's `args`: ");
  for (int which = 0; which < 2; which++) {
    const mi_json_t *x = which ? args : inputs;
    for (size_t k = 0; k < x->n; k++)
      if (cli_param_at(fn, x->key[k]) < 0) mi_input_error(x->key[k], NULL, "%s() has no argument \"%s\".", fn->name, x->key[k]);
  }
  for (int k = 0; k < fn->n_params; k++) {
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->required && p->r_only && !mi_json_get(inputs, p->name) && !mi_json_get(args, p->name))
      mi_input_error(p->name, NULL, "%s() needs --%s.", fn->name, p->name);
  }

  mi_node *out = mi_node_new(NULL, MI_T_LIST, inputs->n + args->n + 1);
  size_t   n   = 0;
  memset(in, 0, MAX_PARAMS * sizeof(input_t));
  for (size_t k = 0; k < inputs->n; k++) {
    int                at = cli_param_at(fn, inputs->key[k]);
    const cli_param_t *p  = &CLI_PARAMS[fn->params[at]];
    if (inputs->v.item[k].type != MI_J_OBJECT) mi_input_error(p->name, NULL, "The call's input \"%s\" names no file.", p->name);
    mi_json_drop(args, p->name);
    take_input(&inputs->v.item[k], p, &in[at]);
    // (A NULL in place of what a moxi file hasn't, which history has as the
    // file's, not as NULL.)
    mi_node *x = in[at].value;
    if (!x) { x = mi_node_null(NULL); mi_node_set_attr(NULL, x, ".given", mi_node_new(NULL, MI_T_LIST, 0)); }
    mi_node_set(NULL, out, n++, p->name, x);
  }

  cli_facts_t facts;
  memset(&facts, 0, sizeof facts);
  facts.data = samples_of(fn, inputs, in);
  check_side(fn, inputs, in, facts.data);
  for (int k = 0; k < fn->n_params; k++)
    if (CLI_PARAMS[fn->params[k]].type == P_SAMPLES && in[k].value && mi_is_atomic(in[k].value)) facts.values[k] = in_order_of(in[k].value, facts.data);

  cli_check_args(fn, args, inputs, &facts, problems);
  if (problems->n) return NULL;
  int cpus = 0;
  for (size_t k = 0; k < args->n; k++) {
    const cli_param_t *p = cli_param(fn, args->key[k]);
    if (strcmp(p->name, "cpus") == 0) { if (job->cpus) continue; cpus = 1; }
    mi_node_set(NULL, out, n++, p->name, cli_arg_node(p, &args->v.item[k]));
  }
  if (job->cpus && !cpus && cli_param_at(fn, "cpus") >= 0) mi_node_set(NULL, out, n++, "cpus", mi_node_integer(NULL, job->cpus));
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n;
  return out;
}

// The tree of a moxi file, for a function that takes one: that of the file given
// as the tree, or else of the one given as the counts (moxi_tree(),
// validate_counts()).
static void use_tree (const cli_fn_t *fn, mi_node *args, const input_t *in) {
  int at = cli_param_at(fn, "tree"), counts = cli_param_at(fn, "counts");
  if (at < 0 || counts < 0) return;
  const mi_node *tree = mi_node_get(args, "tree");
  if (in[at].is_moxi) {
    if (in[at].moxi.more_trees) cli_say("warning", in[at].moxi.more_trees);
    if (!in[at].moxi.tree) mi_input_error("tree", NULL, "`tree`: the moxi object has no tree of its features to use.");
  }
  else if (in[counts].is_moxi && (!tree || tree->type == MI_T_NULL)) {
    if (in[counts].moxi.more_trees) cli_say("warning", in[counts].moxi.more_trees);
    if (in[counts].moxi.tree) mi_node_set_attr(NULL, in[counts].value, "tree", in[counts].moxi.tree);
  }
}

static mi_node *prepare_and_run (cli_job_t *job, input_t *in) {
  cli_problems_t problems = { NULL, 0, 0 };
  mi_node       *args     = prepare(job, &problems, in);
  if (problems.n) mi_input_error(problems.all[0].arg, NULL, "%s", problems.all[0].message);
  use_tree(job->fn, args, in);
  return mi_call(job->fn->name, args, NULL);
}


//======================================================
// The result file: cli_result_write().
//======================================================
static double now (void) {
  // (A time for every file, where output has to be the same on every run:
  // reproducible-builds.org.)
  const char *e = getenv("SOURCE_DATE_EPOCH");
  if (e && *e && !e[strspn(e, "0123456789")]) return strtod(e, NULL) * 1e6;
  return (double) time(NULL) * 1e6;
}

// The study that the call was given (plans/core_moxi.md, 4): the first moxi file or
// BIOM table, whole, unless the counts are a table of text; and the tables that were.
static void study_given (const cli_job_t *job, const input_t *in, mi_result_from_t *from) {
  const mi_json_t *inputs = mi_json_get(job->record, "inputs");
  const input_t   *base   = NULL;
  for (int counts = 1; counts >= 0; counts--)
    for (size_t k = 0; k < inputs->n; k++) {
      const input_t *i    = &in[cli_param_at(job->fn, inputs->key[k])];
      int            type = cli_param(job->fn, inputs->key[k])->type;
      if (counts) { if (type == P_COUNTS && !i->file && i->value) from->study.counts = i->value; continue; }
      if (i->file) { if (!base && !from->study.counts) base = i; }
      else if (type == P_DIST && !from->dm) from->dm = i->value;
    }
  for (size_t k = 0; k < inputs->n; k++) {
    const input_t *i    = &in[cli_param_at(job->fn, inputs->key[k])];
    int            type = cli_param(job->fn, inputs->key[k])->type;
    if (i == base) continue;
    if (type == P_METADATA) from->study.data = i->value;
    if (type == P_TREE)     from->study.tree = i->value;
  }
  from->study.margin = 1;
  from->study.matrix = "counts";
  if (!base) return;
  from->base = base->file;
  from->used = mi_result_used(base->file, base->part, base->taken);
}

static void write_result (const char *path, const mi_node *x, const cli_job_t *job, const input_t *in) {
  mi_result_from_t from;
  memset(&from, 0, sizeof from);
  study_given(job, in, &from);
  from.call = job->record;
  from.date = now();
  moxi_file  *data = mi_result_dataset(x, &from);
  cli_file_t *f    = cli_create(path);
  mi_out_t    out  = cli_out(f);
  mi_moxi_save(&out, NULL, data, from.date);
  cli_close(f);
}

static void write_table (const char *path, const mi_node *x, const char *part) {
  // (Which part it has is known before the file is opened.)
  const mi_node *own = mi_result_part(x, part);
  cli_file_t    *f   = cli_create(path);
  mi_out_t       out = cli_out(f);
  if (!mi_out_result_table(&out, own, part)) mi_not_native(NULL, "This result has no table: write it with --result."); // # nocov
  cli_close(f);
}


//======================================================
// The commands.
//======================================================
int cli_run (cli_job_t *job) {
  if (job->out) cli_can_write(job->out);
  for (int k = 0; k < job->n_parts; k++) cli_can_write(job->parts[k].file);
  if (job->result) cli_can_write(job->result);
  if (job->call)   cli_can_write(job->call);

  input_t  in[MAX_PARAMS];
  mi_node *x = prepare_and_run(job, in);
  if (job->out) write_table(job->out, x, NULL);
  for (int k = 0; k < job->n_parts; k++) write_table(job->parts[k].file, x, job->parts[k].name);
  if (job->result) write_result(job->result, x, job, in);
  if (job->call) {
    cli_file_t *f   = cli_create(job->call);
    mi_out_t    out = cli_out(f);
    mi_out_json(&out, job->record, 1);
    mi_out(&out, "\n");
    cli_close(f);
  }
  return 0;
}


//======================================================
// `mieco convert`: a study in one form, as a file in
// another. cli_convert() of R/cli_run.r.
//======================================================
static int ends_in (const char *s, const char *end) {
  size_t n = strlen(s), m = strlen(end);
  if (n > 3 && strcmp(s + n - 3, ".gz") == 0) n -= 3;
  return n > m && strncmp(s + n - m, end, m) == 0;
}

int cli_convert (char *const *words, int n) {

  // Its arguments are those of other functions of the same names.
  static const char *const NAMES[] = { "counts", "data", "tree" };
  static const int         TYPES[] = { P_COUNTS, P_METADATA, P_TREE };
  // (Static: an error's message is worded with the function's parameters
  // after this has returned.)
  static cli_fn_t fn;
  memset(&fn, 0, sizeof fn);
  fn.name     = "convert";
  fn.kind     = KIND_ALPHA;
  fn.n_params = 3;
  for (int a = 0; a < 3; a++) {
    int hit = -1;
    for (const cli_fn_t *f = CLI_FNS; f->name && hit < 0; f++)
      for (int k = 0; k < f->n_params && hit < 0; k++) {
        const cli_param_t *p = &CLI_PARAMS[f->params[k]];
        if (strcmp(p->name, NAMES[a]) == 0 && p->type == TYPES[a]) hit = f->params[k];
      }
    fn.params[a] = hit;
  }

  cli_flag_t *flags;
  int         n_flags = cli_flags(words, n, &flags), m = 0;
  const char *to = NULL;
  for (int k = 0; k < n_flags; k++) if (strcmp(flags[k].name, "help") == 0) { cli_help_convert(); return 0; }
  for (int k = 0; k < n_flags; k++) {
    if (strcmp(flags[k].name, "to") != 0) { flags[m++] = flags[k]; continue; }
    if (to) mi_input_error(NULL, NULL, "--to is given twice.");
    if (flags[k].n != 1) mi_input_error(NULL, NULL, "--to takes 1 value, not %d.", flags[k].n);
    to = flags[k].values[0];
    if (!cli_among(to, "moxi biom table")) mi_input_error(NULL, NULL, "--to must be \"moxi\", \"biom\" or \"table\", not \"%s\".", to);
  }
  cli_job_t job;
  cli_job(&fn, flags, m, NULL, &job);
  if (job.result || job.call || job.n_parts) mi_input_error(NULL, NULL, "`mieco convert` writes one file, --out.");
  const mi_json_t *inputs = mi_json_get(job.record, "inputs");
  if (!mi_json_get(inputs, "counts")) mi_input_error("counts", NULL, "`mieco convert` needs --counts.");
  if (!to) to = ends_in(job.out, ".moxi") ? "moxi" : ends_in(job.out, ".biom") || ends_in(job.out, ".json") ? "biom"
              : ends_in(job.out, ".tsv") || ends_in(job.out, ".txt") ? "table" : NULL;
  if (!to) mi_input_error(NULL, NULL, "Say what to write, with --to moxi, --to biom or --to table: the name of --out doesn't.");
  int moxi = strcmp(to, "moxi") == 0;
  if (moxi && strcmp(job.out, "-") == 0) mi_input_error(NULL, NULL, "--out must be a file: a moxi file can't go to the standard output.");
  cli_can_write(job.out);

  cli_problems_t problems = { NULL, 0, 0 };
  input_t        in[MAX_PARAMS];
  prepare(&job, &problems, in);
  mi_study_t s = { in[0].is_moxi ? NULL : in[0].value, 1, "counts", in[1].value, NULL, in[2].value, NULL };
  const mi_json_t *part = mi_json_get(mi_json_get(inputs, "counts"), "part");
  moxi_file       *f;
  uint32_t         matrix;
  mi_study_file(in[0].is_moxi ? in[0].file : NULL, part && part->type == MI_J_STRING ? part->v.s : NULL, &s, &in[0].src, &f, &matrix);
  cli_file_t *file = cli_create(job.out);
  mi_out_t    out  = cli_out(file);
  if (moxi) mi_moxi_save(&out, NULL, f, now());
  else      mi_biom_write(&out, f, matrix, strcmp(to, "table") == 0, now());
  cli_close(file);
  return 0;
}


void cli_check_out (const cli_problems_t *problems, const mi_json_t *record) {
  mi_json_t *doc = mi_json_new(MI_J_OBJECT), *all = mi_json_new(MI_J_ARRAY);
  all->list = 1;
  for (int k = 0; k < problems->n; k++) {
    mi_json_t *p = mi_json_new(MI_J_OBJECT);
    mi_json_set(p, "arg",     mi_json_str(problems->all[k].arg));
    mi_json_set(p, "message", mi_json_str(problems->all[k].message));
    mi_json_set(p, "type",    mi_json_str(problems->all[k].type));
    mi_json_add(all, p);
  }
  mi_json_set(doc, "ok", mi_json_lgl(!problems->n));
  mi_json_set(doc, "problems", all);
  if (!problems->n) mi_json_set(doc, "call", record);
  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  mi_out_json(&out, doc, 1);
  mi_out(&out, "\n");
  cli_close(f);
}

int cli_check (cli_job_t *job) {
  cli_problems_t problems = { NULL, 0, 0 };
  input_t in[MAX_PARAMS];
  cli.checking = 1;    // (An input error from here on is the one problem.)
  prepare(job, &problems, in);
  cli.checking = 0;
  cli_check_out(&problems, job->record);
  return problems.n ? 2 : 0;
}
