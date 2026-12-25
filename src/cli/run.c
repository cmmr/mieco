// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Running a job: cli_prepare(), cli_input(), cli_read(), cli_compute(),
// cli_run(), cli_check() and cli_result_write() (R/cli_run.r, R/cli.r,
// R/cli_files.r).

#include "cli.h"

static mi_node *prepare_and_run (cli_job_t *job);


//======================================================
// Inputs.
//======================================================
static int says (const mi_json_t *input, const char *name) {
  const mi_json_t *x = mi_json_get(input, name);
  return x && x->type != MI_J_NULL && !((x->type == MI_J_ARRAY || x->type == MI_J_OBJECT) && !x->n);
}

// A file that is no result file: cli_read(). *side gets where a table of
// counts has its samples; the matrix has them in rows.
static mi_node *read_input (char *text, size_t n, int kind, const mi_json_t *input, const char **side, const cli_param_t *p, const mi_source_t *src) {

#define BAD(why) mi_input_error(src->arg, NULL, "%s: the file \"%s\" %s", src->label, src->file, why)
  if (kind != FILE_TABLE && (says(input, "categorical") || says(input, "numeric") || says(input, "levels") || says(input, "missing")))
    BAD("is not a table of text: its columns have their types.");
  if (kind == FILE_MOXI) {
    if (p->type == P_DIST) BAD("is a moxi file, which this argument doesn't take.");
    mi_not_native(src->arg, "%s: \"%s\" is a moxi file, which this program, which needs no R, can't read yet: " USE_R ".", src->label, src->file);
  }

  text = mi_text_check(text, &n, src);
  if (kind == FILE_NEWICK) {
    if (p->type != P_TREE) BAD("looks like a Newick tree, which this argument doesn't take.");
    const mi_json_t *under = mi_json_get(input, "underscores");
    return mi_tree_text_read(text, n, under && under->type == MI_J_TRUE, src);
  }
  if (p->type == P_TREE) BAD("is not a Newick tree.");
#undef BAD

  mi_text_table_t *t = mi_table_text_read(text, n, src);
  if (p->type == P_DIST) {
    const mi_json_t *part = mi_json_get(input, "part");
    return mi_table_text_dist(t, part && part->type == MI_J_STRING ? part->v.s : NULL, src);
  }
  const mi_json_t *said = mi_json_get(input, "samples");
  *side = said && said->type == MI_J_STRING ? said->v.s : "columns";
  int      rows = strcmp(*side, "rows") == 0;
  mi_node *x    = mi_table_text_matrix(t, !rows, src);
  if (t->biom && rows)
    mi_input_error(
      src->arg, NULL, "%s: the file \"%s\" starts with \"%s\", as a BIOM table does, whose samples are in columns: leave out "
      "--samples rows. If the table was turned, and its samples are in rows, give its first header field another name.",
      src->label, src->file, t->corner );
  return x;
}

// One input as a node; `input` gets the file's MD5 and, for a result file,
// the call that made it.
static mi_node *take_input (mi_json_t *input, const cli_param_t *p) {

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
    mi_node *x = prepare_and_run(&job);
    cli.fn = outer;
    return x;
  }

  char       md5[33];
  size_t     n;
  char      *text = cli_read_file(src.file, &n, md5, &src);
  int        kind = cli_kind_of_file(text, n);
  mi_node   *x;
  const mi_json_t *call = NULL;
  const char      *side = NULL;
  if (kind == FILE_JSON) {
    text = mi_text_check(text, &n, &src);
    x    = mi_result_read(mi_json_parse(text, n, mi_text("%s: the file \"%s\"", src.label, src.file)), &src, &call);
  }
  else x = read_input(text, n, kind, input, &side, p, &src);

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
  return x;
}


// Refuses a table of counts whose rows, or columns, where its samples should
// be, have the names of the tree's tips, and its features none:
// cli_check_sides().
static void check_side (const mi_node *counts, const mi_node *tree, const mi_json_t *input) {
  const mi_json_t *side  = mi_json_get(input, "samples");
  const mi_node   *names = mi_node_attr(counts, "dimnames"), *tips = mi_node_inherits(tree, "phylo") ? mi_node_get(tree, "tip.label") : NULL;
  if (!side || !names || !tips || tips->type != MI_T_STRING || tips->n > INT_MAX) return;
  int found[2];
  for (int k = 0; k < 2; k++) {
    const mi_node *x = names->v.list[k];
    int           *at;
    found[k] = (int) x->n - (x->n ? mi_match_names(x->v.s, (int) x->n, tips->v.s, (int) tips->n, &at) : 0);
  }
  if (found[0] && !found[1])
    mi_input_error("samples", NULL, "--counts: the tips of the tree are in the %s of the table, where its samples should be: give --samples %s.",
                   side->v.s, strcmp(side->v.s, "rows") == 0 ? "columns" : "rows");
}


//======================================================
// The job with its inputs read and its arguments
// checked, as the arguments of the call: cli_prepare().
//======================================================
static mi_node *prepare (cli_job_t *job, cli_problems_t *problems) {

  const cli_fn_t *fn     = job->fn;
  mi_json_t      *inputs = mi_json_get(job->record, "inputs"), *args = mi_json_get(job->record, "args");
  cli.fn = fn;

  // (A record can name arguments that the function hasn't.)
  if (mi_json_get(inputs, "margin") || mi_json_get(args, "margin")) cli_no_margin("The call's `args`: ");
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
  for (size_t k = 0; k < inputs->n; k++) {
    const cli_param_t *p = cli_param(fn, inputs->key[k]);
    if (inputs->v.item[k].type != MI_J_OBJECT) mi_input_error(p->name, NULL, "The call's input \"%s\" names no file.", p->name);
    mi_json_drop(args, p->name);
    mi_node_set(NULL, out, n++, p->name, take_input(&inputs->v.item[k], p));
  }

  if (mi_json_get(inputs, "counts")) check_side(mi_node_get(out, "counts"), mi_node_get(out, "tree"), mi_json_get(inputs, "counts"));

  cli_check_args(fn, args, inputs, problems);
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

static mi_node *prepare_and_run (cli_job_t *job) {
  cli_problems_t problems = { NULL, 0, 0 };
  mi_node       *args     = prepare(job, &problems);
  if (problems.n) mi_input_error(problems.all[0].arg, NULL, "%s", problems.all[0].message);
  return mi_call(job->fn->name, args, NULL);
}


//======================================================
// The result file: cli_result_write().
//======================================================
static void write_result (const char *path, const mi_node *x, const cli_job_t *job) {

  cli_file_t    *f    = cli_create(path);
  mi_out_t       out  = cli_out(f);
  const mi_node *info = mi_node_attr(x, ".mieco");
  mi_out(&out, "{\"mieco_result\":1,\n\"mieco_version\":");
  mi_out_json_string(&out, mieco_version());

  static const struct { const char *name; int several; } FIELDS[] = {
    { "fn", 0 }, { "kind", 1 }, { "title", 0 }, { "plots", 1 }, { "norm", 1 } };
  for (int k = 0; k < 5; k++) {
    const mi_node *v = mi_node_get(info, FIELDS[k].name);
    if (!v || v->type != MI_T_STRING || !v->n) continue;
    mi_out(&out, ",\n\"");
    mi_out(&out, FIELDS[k].name);
    mi_out(&out, FIELDS[k].several ? "\":[" : "\":");
    for (size_t j = 0; j < v->n; j++) {
      if (j) mi_out(&out, ",");
      mi_out_json_string(&out, v->v.s[j]);
    }
    if (FIELDS[k].several) mi_out(&out, "]");
  }
  mi_out(&out, ",\n\"call\":");
  mi_out_json(&out, job->record, 0);
  mi_out(&out, ",\n\"value\":");
  mi_out_node(&out, x);
  mi_out(&out, "}\n");
  cli_close(f);
}

static void write_table (const char *path, const mi_node *x, int square) {
  cli_file_t *f   = cli_create(path);
  mi_out_t    out = cli_out(f);
  if (!mi_out_result_table(&out, x, square)) mi_not_native(NULL, "This result has no table: write it with --result."); // # nocov
  cli_close(f);
}


//======================================================
// The commands.
//======================================================
int cli_run (cli_job_t *job) {
  if (job->out) cli_can_write(job->out);
  for (int k = 0; k < job->n_parts; k++) cli_can_write(job->parts[k]);
  if (job->result) cli_can_write(job->result);
  if (job->call)   cli_can_write(job->call);

  mi_node *x = prepare_and_run(job);
  if (job->out) write_table(job->out, x, 0);
  for (int k = 0; k < job->n_parts; k++) write_table(job->parts[k], x, 1);
  if (job->result) write_result(job->result, x, job);
  if (job->call) {
    cli_file_t *f   = cli_create(job->call);
    mi_out_t    out = cli_out(f);
    mi_out_json(&out, job->record, 1);
    mi_out(&out, "\n");
    cli_close(f);
  }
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
  cli.checking = 1;    // (An input error from here on is the one problem.)
  prepare(job, &problems);
  cli.checking = 0;
  cli_check_out(&problems, job->record);
  return problems.n ? 2 : 0;
}
