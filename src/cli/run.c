// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Running a job: cli_prepare(), cli_input(), cli_read(), cli_samples(),
// cli_check_sides(), cli_compute(), cli_run(), cli_check() and
// cli_result_write() (R/cli_run.r, R/cli.r, R/cli_files.r).

#include "cli.h"
#include "call.h"   // mi_call_apart()
#include "dataset.h"
#include "frame_data.h"
#include "moxi_derive.h"
#include "study_keys.h"
#include "version.h"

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
  mi_node      *value;
  int           is_moxi;     // It is of the study in the file,
  mi_dataset_t  study;       // (whose parts are here)
  int           taken;       // or the result in it.
  moxi_file    *file;
  const char   *part;        // What followed `::`, or NULL.
  mi_source_t   src;
  int           n_tables;    // Of several, by name, `value` is the list,
  struct input *tables;      // and these are each.
} input_t;

static int is_table (const mi_node *x) {
  return mi_node_inherits(x, "data.frame");
}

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
  const mi_json_t *part  = mi_json_get(input, "part");
  unsigned         wants = cli_wants(p);
  mi_moxi_t       *has   = &in->study.part;
  in->file = in->study.f = f;
  in->part = part && part->type == MI_J_STRING ? part->v.s : NULL;
  in->src  = *src;
  in->is_moxi = 1;
  if (p->type == P_METADATA || p->type == P_TREE || !(wants & BIT(P_COUNTS))) {
    int tree = p->type != P_METADATA && (wants & BIT(P_TREE));
    mi_moxi_parts(f, in->part, MI_MOXI_DATA | (tree ? MI_MOXI_TREE : 0), src, has);
    in->value = tree ? has->tree : has->data;
    return;
  }
  // (Of the study the call takes what the function wants: mi_dataset_args().)
  // (`mieco convert` takes the file itself: of its cells no copy is made.)
  int whole = strcmp(cli.specs.fn->name, "convert") == 0;
  mi_moxi_parts(f, in->part, whole ? MI_MOXI_DATA : MI_MOXI_DATA | MI_MOXI_COUNTS | MI_MOXI_TREE | MI_MOXI_TAXONOMY, src, has);
  if (!whole) mi_node_set_attr(NULL, has->counts, ".object", mi_node_logical(NULL, 1));
  in->value = mi_node_wrap(NULL, MI_T_DATASET, &in->study, 1);
}

// A result that is no matrix, given as a table of counts (distances, say), as the
// matrix that it is, with what history keeps of it: native_counts().
#define STEP_MAX_LEN 8   // R/mieco.r's.
static mi_node *as_counts (mi_node *x) {

  const mi_node *info = mi_node_attr(x, ".mieco"), *names = mi_node_attr(x, "names");
  mi_node       *m    = NULL;
  if (mi_node_inherits(x, "dist") && mi_is_numeric(x)) {
    size_t n = (size_t) mi_int_of(mi_node_attr(x, "Size"), 0);
    if ((double) n * ((double) n - 1) / 2 != (double) x->n) return x;
    const double *d = mi_doubles(x);
    m = mi_matrix(NULL, (int) n, (int) n, mi_node_attr(x, "Labels"), mi_node_attr(x, "Labels"));
    for (size_t j = 0, k = 0; j < n; j++) for (size_t i = j + 1; i < n; i++, k++) m->v.d[j * n + i] = m->v.d[i * n + j] = d[k];
  }
  else if (is_table(x) && mi_df_matrix(x)) m = (mi_node *) mi_df_matrix(x);
  else if (mi_is_numeric(x) && !mi_node_attr(x, "dim")) m = mi_matrix(mi_doubles(x), (int) x->n, 1, names, NULL);
  if (!m) return x;
  if (mi_is_atomic(x) && x->n <= STEP_MAX_LEN) {
    mi_node *kept = mi_node_wrap(NULL, x->type, x->v.any, x->n);
    if (names) mi_node_set_attr(NULL, kept, "names", (mi_node *) names);
    mi_node_set_attr(NULL, m, ".given", kept);
  }
  if (info && info->type == MI_T_LIST) {
    mi_node *own = mi_node_new(NULL, MI_T_LIST, info->n);
    size_t   k   = 0;
    for (size_t j = 0; j < info->n; j++)
      if (strcmp(mi_data_name(info, (int) j), "kind") != 0) mi_node_set(NULL, own, k++, mi_data_name(info, (int) j), info->v.list[j]);
    own->n = k;
    if (k) mi_node_attr(own, "names")->n = k;
    mi_node_set_attr(NULL, m, ".mieco", own);
  }
  return m;
}

// Whether an argument takes the result in a moxi file, and not the study: one of a kind
// that it is for, or any where it takes no study or the file has none. cli_takes().
static int takes_result (unsigned wants, const mi_node *x, moxi_file *f) {
  if (!(wants & (BIT(P_COUNTS) | BIT(P_METADATA) | BIT(P_TREE)))) return 1;
  int plain = mi_is_atomic(x) && !mi_node_inherits(x, "dist"), dim = mi_node_attr(x, "dim") != NULL;
  const mi_node *plots = mi_node_get(mi_node_attr(x, ".mieco"), "plots");
  int drawn = 0;
  for (size_t k = 0; plots && plots->type == MI_T_STRING && k < plots->n; k++) drawn |= strcmp(plots->v.s[k], "tree") == 0;
  return ((wants & BIT(P_COUNTS))     && (mi_result_is(x, "table batch") || mi_result_alone(f))) ||
         ((wants & BIT(P_METADATA))   && mi_result_is(x, "types")) ||
         ((wants & BIT(P_TREE))       && mi_node_inherits(x, "phylo")) ||
         ((wants & BIT(P_DIST))       && mi_node_inherits(x, "dist")) ||
         ((wants & BIT(P_ORDINATION)) && mi_result_is(x, "ord")) ||
         ((wants & BIT(P_MATRIX))     && plain && dim) ||
         ((wants & BIT(P_VALUES))     && plain && !dim) ||
         ((wants & BIT(P_RESULT))     && drawn);
}

// A file: cli_read(). *side gets where a table of counts has its samples (the matrix
// has them in rows), and *call the record of the call that made a result.
static void read_input (char *text, size_t n, int kind, const mi_json_t *input, const char **side, const mi_json_t **call, const cli_param_t *p,
                        const mi_source_t *src, input_t *in) {

  unsigned wants = cli_wants(p);
  int      types = says(input, "categorical") || says(input, "numeric") || says(input, "levels") || says(input, "missing");
#define BAD(why) mi_input_error(src->arg, NULL, "%s: the file \"%s\" %s", src->label, src->file, why)
  if (kind != FILE_TABLE && types) BAD("is not a table of text: its columns have their types.");
  if (kind == FILE_MOXI) {
    moxi_file *f = mi_moxi_open(NULL, text, n, src);
    if (mi_result_in(f) && !mi_json_get(input, "part")) {
      mi_node *x = mi_result_take(f, src);
      if (takes_result(wants, x, f)) {
        const char *made = mi_result_call(f);
        in->value = x;
        in->taken = 1;
        in->file  = f;
        if (made) *call = mi_json_parse((char *) mi_text("%s", made), strlen(made), mi_text("%s: the call in the file \"%s\"", src->label, src->file));
        return;
      }
    }
    // (A matrix over the samples, such as what an earlier result was made from.)
    const mi_json_t *name = mi_json_get(input, "part");
    if ((wants & BIT(P_DIST)) && name && name->type == MI_J_STRING) {
      in->value = mi_moxi_distances(f, name->v.s, src);
      in->part  = name->v.s;
      in->file  = f;
      if (in->value) return;
      if (!(wants & BIT(P_COUNTS))) mi_input_error(src->arg, NULL, "%s: the matrix \"%s\" of the file \"%s\" is not a table of distances.", src->label, name->v.s, src->file);
    }
    if (!(wants & (BIT(P_COUNTS) | BIT(P_METADATA) | BIT(P_TREE)))) BAD("is a moxi file, which this argument doesn't take.");
    take_parts(f, input, p, src, in);
    return;
  }
  if (kind == FILE_BIOM) {
    int form = mi_biom_form(text, n);
    if (!(wants & (BIT(P_COUNTS) | BIT(P_METADATA)))) BAD("is a BIOM table, which this argument doesn't take.");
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
    if (!(wants & BIT(P_TREE))) BAD("looks like a Newick tree, which this argument doesn't take.");
    const mi_json_t *under = mi_json_get(input, "underscores");
    in->value = mi_tree_text_read(text, n, under && under->type == MI_J_TRUE, src);
    return;
  }
  if (wants == BIT(P_TREE))   BAD("is not a Newick tree.");
  if (wants == BIT(P_RESULT)) BAD("is not a result file: write one with the --result flag of the command that makes the result.");

  mi_text_table_t *t    = mi_table_text_read(text, n, src);
  const mi_json_t *part = mi_json_get(input, "part"), *said = mi_json_get(input, "samples");
  const char      *of   = part && part->type == MI_J_STRING ? part->v.s : NULL;
  const char      *rows = said && said->type == MI_J_STRING ? said->v.s : NULL;
  if (wants & BIT(P_METADATA)) in->value = read_data(t, input, src);
  else if (wants == BIT(P_DIST) || ((wants & BIT(P_DIST)) && mi_table_text_is_dist(t))) in->value = mi_table_text_dist(t, of, src);
  else if (!(wants & (BIT(P_COUNTS) | BIT(P_MATRIX) | BIT(P_TABLE) | BIT(P_ORDINATION)))) in->value = mi_table_text_values(t, of, src);
  else if ((wants & BIT(P_TABLE)) && mi_table_text_has_text(t)) in->value = read_data(t, input, src);
  else if (!(wants & BIT(P_COUNTS))) in->value = mi_table_text_matrix(t, 0, src);
  else {
    // (What --out writes of an ordination could be either.)
    mi_node *x = mi_table_text_counts(t, !rows || strcmp(rows, "rows") != 0, src);
    if ((wants & BIT(P_ORDINATION)) && !rows && strcmp(t->corner, "sample") == 0)
      BAD("starts with \"sample\", as a table with a row per sample does: say where its samples are, with --samples rows or --samples columns.");
    *side = rows ? rows : "columns";
    in->value = x;
  }
#undef BAD
}

// One input as a node; `input` gets the file's MD5 and, for a result file,
// the call that made it.
static void take_input (mi_json_t *input, const cli_param_t *p, input_t *in) {

  mi_source_t src = { p->name, cli_flag_name(p->name), NULL };
  mi_json_t  *tables = mi_json_get(input, "tables");
  if (tables && tables->type == MI_J_OBJECT) {
    in->n_tables = (int) tables->n;
    in->tables   = (input_t *) mi_alloc(tables->n + 1, sizeof(input_t));
    memset(in->tables, 0, (tables->n + 1) * sizeof(input_t));
    in->value    = mi_node_new(NULL, MI_T_LIST, tables->n);
    for (size_t k = 0; k < tables->n; k++) {
      take_input(&tables->v.item[k], p, &in->tables[k]);
      mi_node_set(NULL, in->value, k, tables->key[k], in->tables[k].value ? in->tables[k].value : mi_node_null(NULL));
    }
    return;
  }
  const mi_json_t *file = mi_json_get(input, "file"), *made = mi_json_get(input, "call");
  if (!file || file->type != MI_J_STRING) mi_input_error(p->name, NULL, "The call's input \"%s\" names no file.", p->name);
  src.file = file->v.s;

  // A file that is gone, made again.
  if (!cli_exists(src.file) && made && made->type == MI_J_OBJECT) {
    mi_json_t         *call  = cli_call_check(made);
    const cli_fn_t    *fn    = cli_function(mi_json_get(call, "fn")->v.s);
    const cli_specs_t  outer = cli.specs;
    cli_say("note", mi_text("--%s: there is no file \"%s\": making it again with %s().", p->name, src.file, fn->name));
    cli_job_t job;
    cli_job(fn, NULL, NULL, 0, call, &job);
    in->value = prepare_and_run(&job, NULL);
    cli.specs = outer;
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
// The names of the samples (`which` 0) or of the features (1) of an input, or NULL.
static const mi_node *names_in (const input_t *in, int which) {
  const mi_node *x = in->value, *names = NULL, *dn;
  if (in->is_moxi)  names = which ? in->study.part.features : in->study.part.samples;
  else if (!x || is_table(x)) return NULL;
  else if (mi_node_inherits(x, "dist")) names = which ? NULL : mi_node_attr(x, "Labels");
  else if (mi_node_attr(x, "dim")) names = (dn = mi_node_attr(x, "dimnames")) && dn->type == MI_T_LIST && dn->n == 2 ? dn->v.list[which] : NULL;
  else if (mi_is_atomic(x) && !which) names = mi_node_attr(x, "names");
  return names && names->type == MI_T_STRING && names->n && names->n <= INT_MAX ? names : NULL;
}

// The names `a` in `b`: how many are there; *at gets where each is, or -1.
static int found_in (const mi_node *a, const mi_node *b, int **at) {
  return (int) a->n - mi_match_names(a->v.s, (int) a->n, b->v.s, (int) b->n, at);
}

static int any_in (const mi_node *a, const mi_node *b) {
  int *at;
  return a && b && a->type == MI_T_STRING && b->type == MI_T_STRING && b->n <= INT_MAX && found_in(a, b, &at) > 0;
}

// The metadata of the samples that the input has, for the checks (every
// function ignores the rows of `data` for other samples), or NULL.
static const mi_node *samples_of (const cli_specs_t *specs, const mi_json_t *inputs, const input_t *in) {

  int            at   = cli_param_at(specs, "data");
  const mi_node *data = at < 0 ? NULL : in[at].value;
  for (size_t k = 0; k < inputs->n && !data; k++) {
    const input_t *i = &in[cli_param_at(specs, inputs->key[k])];
    if (i->is_moxi) { data = i->study.part.data; break; }
  }
  data = data ? mi_sample_data(data) : NULL;
  const mi_node *rows = data ? mi_node_attr(data, "row.names") : NULL;
  if (!data || !is_table(data) || !data->n || !rows || rows->type != MI_T_STRING) return NULL;

  for (size_t k = 0; k < inputs->n; k++) {
    int            p   = cli_param_at(specs, inputs->key[k]), *row;
    const mi_node *ids = p == at ? NULL : names_in(&in[p], 0);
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
static const mi_node *in_order_of (const input_t *in, const mi_node *data) {
  if (!data) return in->value;
  const mi_node *rows = mi_node_attr(data, "row.names"), *names = names_in(in, 0);
  int           *at;
  if (!names || found_in(rows, names, &at) < (int) rows->n) return NULL;
  return mi_take(in->value, at, (int) rows->n);
}

// Refuses a table of counts whose samples are not on the side that was said, by
// --samples or by default, but on the other: cli_check_sides(). The samples are
// known from the metadata, else from the other inputs that name them, and the
// features from a tree.
enum { SIDE_UNKNOWN, SIDE_RIGHT, SIDE_OTHER, SIDE_TIPS };
typedef struct { const char *flag, *side; const input_t *in; int state; } sided_t;

static void check_sides (const cli_specs_t *specs, const mi_json_t *inputs, const input_t *in, const mi_node *data) {

  int n = 0, most = 0;
  for (size_t k = 0; k < inputs->n; k++) most += 1 + in[cli_param_at(specs, inputs->key[k])].n_tables;
  sided_t *t = (sided_t *) mi_alloc((size_t) most + 1, sizeof(sided_t));
  for (size_t k = 0; k < inputs->n; k++) {
    const input_t   *i      = &in[cli_param_at(specs, inputs->key[k])];
    const mi_json_t *tables = mi_json_get(&inputs->v.item[k], "tables");
    for (int j = 0; j < (i->n_tables ? i->n_tables : 1); j++) {
      const mi_json_t *side = mi_json_get(i->n_tables ? &tables->v.item[j] : &inputs->v.item[k], "samples");
      if (!side) continue;   // (Not a table of text.)
      sided_t one = { mi_text(i->n_tables ? "--%s %s" : "--%s", inputs->key[k], i->n_tables ? tables->key[j] : ""), side->v.s, i->n_tables ? &i->tables[j] : i, SIDE_UNKNOWN };
      t[n++] = one;
    }
  }

  const mi_node *known = data ? mi_node_attr(data, "row.names") : NULL;
  int            bad = -1, right = -1;
  for (int j = 0; j < n; j++) {
    const mi_node *ids[2] = { names_in(t[j].in, 0), names_in(t[j].in, 1) };
    int            found[2] = { any_in(ids[0], known), any_in(ids[1], known) }, tips[2] = { 0, 0 };
    for (size_t k = 0; k < inputs->n; k++) {
      int            p    = cli_param_at(specs, inputs->key[k]), type = specs->param[p]->type;
      const mi_node *tree = !in[p].is_moxi && mi_node_inherits(in[p].value, "phylo") ? mi_node_get(in[p].value, "tip.label") : NULL;
      const mi_node *some = !data && (type == P_SAMPLES || type == P_ALPHA || type == P_ORDINATION) ? names_in(&in[p], 0) : NULL;
      for (int w = 0; w < 2; w++) { found[w] |= any_in(ids[w], some); tips[w] |= any_in(ids[w], tree); }
    }
    t[j].state = found[0] ? SIDE_RIGHT : found[1] ? SIDE_OTHER : tips[0] && !tips[1] ? SIDE_TIPS : SIDE_UNKNOWN;
    if (bad < 0 && t[j].state > SIDE_RIGHT) bad = j;
  }
  if (bad < 0) return;
  const char *other = strcmp(t[bad].side, "rows") == 0 ? "columns" : "rows";
  const char *what  = t[bad].state == SIDE_TIPS ? mi_text("the tips of the tree are in the %s of the table, where its samples should be", t[bad].side)
                    : mi_text("the samples%s are in the %s of the table, not in its %s", data ? " of the metadata" : "", other, t[bad].side);
  for (int j = 0; j < n && right < 0; j++) if (t[j].state == SIDE_RIGHT) right = j;
  int both = 0;
  for (int j = 0; j < n; j++) both |= t[j].state == SIDE_RIGHT && strcmp(t[j].side, t[bad].side) == 0;
  if (both) mi_input_error("samples", NULL, "%s: %s, as those of %s are. --samples holds for every table: turn one of them.", t[bad].flag, what, t[right].flag);
  mi_input_error("samples", NULL, "%s: %s: give --samples %s.", t[bad].flag, what, other);
}


// The columns that the keys of the study in a file stand for (study_keys.h), as if the
// command had named them: the study of `data`, or, without it, of `counts`. The record says which
// key each is of (`keys`). `lacks` gets the words of what is missing, and `own` the study's keys.
static void add_keys (const cli_job_t *job, const input_t *in, const mi_json_t *inputs, const mi_node *given, mi_json_t *args, const mi_node **lacks, const mi_node **own) {
  static const char *const READ[] = { "test", "measure", "strata", "permutations" };
  const cli_specs_t *specs = job->specs;
  int                data = cli_param_at(specs, "data"), at = data >= 0 && (mi_json_get(inputs, "data") || mi_node_get(given, "data")) ? data : cli_param_at(specs, "counts");
  if (data < 0 || at < 0 || !in[at].is_moxi) return;
  size_t   n = 0;
  mi_node *all = mi_node_new(NULL, MI_T_LIST, args->n + inputs->n + (given ? given->n : 0)), *columns, *words;
  for (size_t k = 0; k < args->n; k++) {
    const mi_json_t *x = &args->v.item[k];
    int              read = 0;
    for (int j = 0; j < 4; j++) read |= strcmp(args->key[k], READ[j]) == 0;
    // (Of a value that is no text, that it is there.)
    mi_node_set(NULL, all, n++, args->key[k], !read || x->type == MI_J_NULL ? mi_node_null(NULL) : x->type == MI_J_STRING ? mi_node_string(NULL, x->v.s) : mi_flag(1));
  }
  for (size_t k = 0; k < inputs->n; k++) mi_node_set(NULL, all, n++, inputs->key[k], in[cli_param_at(specs, inputs->key[k])].value ? in[cli_param_at(specs, inputs->key[k])].value : mi_node_null(NULL));
  for (size_t k = 0; given && k < given->n; k++) mi_node_set(NULL, all, n++, mi_data_name(given, (int) k), given->v.list[k]);
  static const char *const KEYS[MI_N_ROLES] = { "subject", "time", "batch", "controls" };
  const char *const *has = in[at].study.part.key;
  mi_node       *x = mi_node_new(NULL, MI_T_STRING, MI_N_ROLES), *names = mi_node_new(NULL, MI_T_STRING, MI_N_ROLES);
  x->n = names->n = 0;
  for (int k = 0; k < MI_N_ROLES; k++) if (has[k]) { x->v.s[x->n++] = has[k]; names->v.s[names->n++] = KEYS[k]; }
  mi_node_set_attr(NULL, x, "names", names);
  *own = x;
  const mi_node *filled = mi_key_fill(specs->fn->name, all, has, job->key_defaults);
  *lacks = mi_node_attr(filled, ".no_keys");
  if (!mi_key_marks(filled, &columns, &words)) return;
  mi_json_t     *keys = mi_json_get(job->record, "keys") ? mi_json_get(job->record, "keys") : mi_json_new(MI_J_OBJECT);
  const mi_node *arg  = mi_node_attr(columns, "names");
  for (size_t k = 0; k < columns->n; k++) {
    mi_json_set(args, arg->v.s[k], mi_json_str(columns->v.s[k]));
    mi_json_set(keys, arg->v.s[k], mi_json_str(words->v.s[k]));
  }
  mi_json_set(job->record, "keys", keys);
  mi_json_set(job->record, "key_defaults", mi_json_lgl(1));
}


//======================================================
// The job with its inputs read and its arguments
// checked, as the arguments of the call: cli_prepare().
//======================================================
static mi_node *prepare (cli_job_t *job, mi_findings_t *problems, input_t *in, const mi_node *given) {

  const cli_specs_t *specs  = job->specs;
  const char        *fn     = specs->fn->name;
  mi_json_t         *inputs = mi_json_get(job->record, "inputs"), *args = mi_json_get(job->record, "args");
  cli.specs = *specs;

  // (A record can name arguments that the function hasn't. Nor can the settings
  // that are for another function turn its table.)
  if (cli_any_sided(specs) && (mi_json_get(inputs, "margin") || mi_json_get(args, "margin"))) cli_no_margin("The call's `args`: ");
  for (size_t k = 0; k < args->n; k++) {
    size_t len = strlen(args->key[k]);
    if (len > 5 && strcmp(args->key[k] + len - 5, "_args") == 0 && args->v.item[k].type == MI_J_OBJECT && mi_json_get(&args->v.item[k], "margin"))
      cli_no_margin(mi_text("--%s: ", args->key[k]));
  }
  for (int which = 0; which < 2; which++) {
    const mi_json_t *x = which ? args : inputs;
    for (size_t k = 0; k < x->n; k++)
      if (cli_param_at(specs, x->key[k]) < 0) mi_input_error(x->key[k], NULL, "%s() has no argument \"%s\".", fn, x->key[k]);
  }
  for (int k = 0; k < specs->n; k++) {
    const cli_param_t *p = specs->param[k];
    if (p->required && p->r_only && !mi_json_get(inputs, p->name) && !mi_json_get(args, p->name) && !mi_node_get(given, p->name))
      mi_input_error(p->name, NULL, "%s() needs --%s.", fn, p->name);
  }

  size_t   m = given ? given->n : 0, n = 0;
  mi_node *out = mi_node_new(NULL, MI_T_LIST, m + inputs->n + (size_t) specs->n + 1);   // (add_keys() can add to `args`.)
  memset(in, 0, MAX_PARAMS * sizeof(input_t));
  for (size_t k = 0; k < m; k++) mi_node_set(NULL, out, n++, mi_data_name(given, (int) k), given->v.list[k]);
  for (size_t k = 0; k < inputs->n; k++) {
    int                at = cli_param_at(specs, inputs->key[k]);
    const cli_param_t *p  = specs->param[at];
    if (inputs->v.item[k].type != MI_J_OBJECT) mi_input_error(p->name, NULL, "The call's input \"%s\" names no file.", p->name);
    mi_json_drop(args, p->name);
    take_input(&inputs->v.item[k], p, &in[at]);
    // (A NULL in place of what a moxi file hasn't, which history has as the
    // file's, not as NULL.)
    mi_node *x = in[at].value;
    if (!x) { x = mi_node_null(NULL); mi_node_set_attr(NULL, x, ".given", mi_node_new(NULL, MI_T_LIST, 0)); }
    else if (p->type == P_COUNTS && in[at].taken) x = as_counts(x);
    mi_node_set(NULL, out, n++, p->name, x);
  }

  const mi_node *lacks = NULL, *keys = NULL;
  add_keys(job, in, inputs, given, args, &lacks, &keys);

  cli_call_t call;
  memset(&call, 0, sizeof call);
  call.specs  = specs;
  call.args   = args;
  call.inputs = inputs;
  call.given  = given;
  call.keys   = keys;
  call.key_defaults = job->key_defaults;
  call.data   = samples_of(specs, inputs, in);
  if (!call.data && mi_node_get(given, "data")) call.data = mi_sample_data(mi_node_get(given, "data"));
  check_sides(specs, inputs, in, call.data);
  for (int k = 0; k < specs->n; k++)
    if (specs->param[k]->type == P_SAMPLES && in[k].value && mi_is_atomic(in[k].value)) call.values[k] = in_order_of(&in[k], call.data);

  // A plot takes what it does for this kind of result.
  if (specs->fn->draws && strcmp(specs->fn->draws, CLI_OWN) != 0) {
    call.drawn = mi_node_get(given, specs->param[0]->name) ? mi_node_get(given, specs->param[0]->name) : in[0].value;
    call.own   = given ? specs : cli_figure_specs(specs->fn, call.drawn);
  }
  if (cli_predicts(specs->fn)) {
    call.drawn = in[0].value;
    call.own   = cli_model_specs(specs->fn, call.drawn);
  }

  mi_node *nodes[MAX_PARAMS] = { NULL };
  cli_check_args(&call, nodes, problems);
  if (problems->n) return NULL;
  int cpus = 0;
  for (size_t k = 0; k < args->n; k++) {
    int                at = cli_param_at(specs, args->key[k]);
    const cli_param_t *p  = specs->param[at];
    if (strcmp(p->name, "cpus") == 0) { if (job->cpus) continue; cpus = 1; }
    const mi_json_t *key = mi_json_get(mi_json_get(job->record, "keys"), p->name);
    if (key && nodes[at]) { nodes[at] = mi_node_copy(NULL, nodes[at]); mi_node_set_attr(NULL, nodes[at], ".key", mi_node_string(NULL, key->v.s)); }
    mi_node_set(NULL, out, n++, p->name, nodes[at]);
  }
  if (job->cpus && !cpus && cli_param_at(specs, "cpus") >= 0) mi_node_set(NULL, out, n++, "cpus", mi_node_integer(NULL, job->cpus));
  out->n = n;
  if (n) mi_node_attr(out, "names")->n = n;
  if (lacks) mi_node_set_attr(NULL, out, ".no_keys", (mi_node *) lacks);
  return out;
}

// A moxi file given as the tree must have one: moxi_tree().
static void check_trees (const cli_specs_t *specs, const input_t *in) {
  for (int k = 0; k < specs->n; k++) {
    const mi_moxi_t *has = &in[k].study.part;
    if (!in[k].is_moxi || specs->param[k]->type == P_METADATA || !(cli_wants(specs->param[k]) & BIT(P_TREE))) continue;
    if (has->more_trees) cli_say("warning", has->more_trees);
    if (!has->tree) mi_input_error(specs->param[k]->name, NULL, "`%s`: the moxi object has no tree of its features to use.", specs->param[k]->name);
  }
}

mi_node *cli_prepare (cli_job_t *job, mi_findings_t *problems, const mi_node *given) {
  return prepare(job, problems, (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t)), given);
}

// valencia() without `centroids`: VALENCIA's own, which R has as data and this program in
// itself (CMakeLists.txt). History doesn't mention them (`.found`).
extern const unsigned char cli_centroids[];
extern const unsigned long cli_centroids_size;
static mi_node *with_centroids (const cli_job_t *job, mi_node *args) {
  if (strcmp(job->specs->fn->name, "valencia") != 0 || mi_node_get(args, "centroids")) return args;
  static const mi_source_t src = { "centroids", "--centroids", "valencia_centroids.moxi" };
  mi_node *all = mi_node_new(NULL, MI_T_LIST, args->n + 1), *x = mi_result_take(mi_moxi_open(NULL, (const char *) cli_centroids, cli_centroids_size, &src), &src);
  for (size_t k = 0; k < args->n; k++) mi_node_set(NULL, all, k, mi_data_name(args, (int) k), args->v.list[k]);
  mi_node_set_attr(NULL, x, ".found", mi_flag(1));
  mi_node_set(NULL, all, args->n, "centroids", x);
  return all;
}

static mi_node *prepare_and_run (cli_job_t *job, input_t *in) {
  mi_findings_t problems = { NULL, 0, 0 };
  if (!in) in = (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t));
  mi_node *args = prepare(job, &problems, in, NULL);
  if (problems.n) cli_refuse(&problems);
  check_trees(job->specs, in);
  const double began = mi_seconds();
  mi_node     *x;
  if (cli_predicts(job->specs->fn)) {
    const mi_node *said = mi_call(".predict_new", args, NULL);
    job->table = mi_node_get(said, "table");
    x = (mi_node *) mi_node_get(said, "value");
  }
  else x = mi_call(job->specs->fn->name, with_centroids(job, args), NULL);
  job->took = mi_seconds() - began;
  return x;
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

// What a step of the history says of this program (mi_environment()).
static const char *environment (void) {
  mi_node *x = mi_node_new(NULL, MI_T_STRING, 2), *names = mi_node_new(NULL, MI_T_STRING, 2);
  names->v.s[0] = "C program";
  names->v.s[1] = "mieco";
  x->v.s[0]     = x->v.s[1] = MIECO_VERSION;
  mi_node_set_attr(NULL, x, "names", names);
  return mi_environment(x);
}

// The moxi files of an input, but for `base`.
static void add_parents (const input_t *in, const input_t *base, const char *name, mi_parents_t *p) {
  for (int k = 0; k < in->n_tables; k++) add_parents(&in->tables[k], base, name, p);
  if (in->file && in != base) mi_parents_add(p, in->file, name);
}

// The study that the call was given (plans/core_moxi.md, 4): the first moxi file or
// BIOM table, whole, unless the counts are a table of text; and the tables that were.
static void study_given (const cli_job_t *job, const input_t *in, mi_result_from_t *from) {
  const mi_json_t *inputs = mi_json_get(job->record, "inputs");
  const input_t   *base   = NULL;
  int              skip   = cli_predicts(job->specs->fn) ? 0 : -1;   // (The model: predictions are of the new samples' study.)
  for (size_t k = 0; k < inputs->n && !from->study.counts; k++) {
    int            at = cli_param_at(job->specs, inputs->key[k]);
    const mi_node *x  = in[at].value, *dim = x ? mi_node_attr(x, "dim") : NULL;
    if (!in[at].file && cli_sided(job->specs->param[at]) && x && mi_is_numeric(x) && dim && dim->n == 2 && !mi_result_is(x, "ord")) from->study.counts = x;
  }
  for (size_t k = 0; k < inputs->n && !base && !from->study.counts; k++) {
    int at = cli_param_at(job->specs, inputs->key[k]);
    if (in[at].file && at != skip) base = &in[at];
  }
  for (size_t k = 0; k < inputs->n; k++) {
    int            at = cli_param_at(job->specs, inputs->key[k]), type = job->specs->param[at]->type;
    const input_t *i  = &in[at];
    if (i == base || !i->value || at == skip) continue;
    if (type == P_METADATA)  { if (is_table(i->value)) from->study.data = mi_sample_data(i->value); }
    else if (type == P_TREE) from->study.tree = i->value;
    else if (!i->file && !from->dm && mi_node_inherits(i->value, "dist")) from->dm = i->value;
  }
  for (size_t k = 0; k < inputs->n; k++) add_parents(&in[cli_param_at(job->specs, inputs->key[k])], base, inputs->key[k], &from->others);
  from->others.known = 1;
  from->study.margin = 1;
  from->study.matrix = "counts";
  if (!base) return;
  from->base = base->file;
  from->used = mi_result_used(base->file, base->part, base->taken);
}

// The methods paragraph, and what it cites; as in cli_result_write() (R/cli_files.r), a
// result that has none, or whose history can't be told, is written without.
static void tell_methods (const mi_node *x, mi_result_from_t *from) {
  const mi_node *info = mi_node_attr(x, ".mieco"), *history = mi_node_get(info, "history");
  if (!history || !history->n) return;
  mi_node      *bare = mi_node_new(NULL, MI_T_LIST, 0), *said = NULL;   // (Of a result, only its record is read.)
  mi_outcome_t  out;
  mi_node_set_attr(NULL, bare, ".mieco", (mi_node *) info);
  if (mi_call_apart("methods_text", mi_list(1, "x", bare), &said, &out) != MI_OK) return;
  from->methods = said->v.s[0];
  if (said->n < 2) return;
  mi_node *refs = mi_node_wrap(NULL, MI_T_STRING, said->v.s + 1, said->n - 1);
  mi_node_set_attr(NULL, refs, "names", mi_node_wrap(NULL, MI_T_STRING, mi_node_attr(said, "names")->v.s + 1, said->n - 1));
  from->references = refs;
}

static void write_result (const char *path, const mi_node *x, const cli_job_t *job, const input_t *in) {
  mi_result_from_t from;
  memset(&from, 0, sizeof from);
  study_given(job, in, &from);
  from.call = job->record;
  from.ran  = (mi_ran_t) { now(), job->took, environment() };
  tell_methods(x, &from);
  // (A copy, in which no value is two at once: the file says of each where it is, and
  // R's program, whose values are all their own, is to write the same.)
  moxi_file  *data = mi_result_dataset(mi_node_copy(NULL, x), &from);
  cli_file_t *f    = cli_create(path);
  mi_out_t    out  = cli_out(f);
  mi_moxi_save(&out, NULL, data, from.ran.date);
  cli_close(f);
}

static void write_table (const char *path, const mi_node *x, const char *part, int rows) {
  cli_file_t *f    = cli_create(path);
  mi_out_t    out  = cli_out(f);
  if (!part && mi_node_inherits(x, "phylo")) mi_out_newick(&out, x);
  else if (!mi_out_result_table(&out, x, part, rows)) mi_not_native(NULL, "This result has no table: write it with --result."); // # nocov
  cli_close(f);
}

// Where a table that is written back has its samples: where the input had them.
static int side_of (const cli_job_t *job) {
  const mi_json_t *inputs = mi_json_get(job->record, "inputs");
  const char      *side   = job->side;
  for (size_t k = 0; k < inputs->n && !side; k++) {
    const mi_json_t *own = mi_json_get(&inputs->v.item[k], "samples"), *tables = mi_json_get(&inputs->v.item[k], "tables");
    for (size_t t = 0; tables && tables->type == MI_J_OBJECT && t < tables->n && !own; t++) own = mi_json_get(&tables->v.item[t], "samples");
    if (own && own->type == MI_J_STRING) side = own->v.s;
  }
  return side && strcmp(side, "rows") == 0;
}


//======================================================
// The commands.
//======================================================
int cli_run (cli_job_t *job) {
  int draws = job->specs->fn->draws != NULL;
  if (draws && !job->plot.file) mi_input_error(NULL, NULL, "%s() draws a figure: say where with --plot, a .svg, .pdf or .png file.", job->specs->fn->name);
  if (job->out) cli_can_write(job->out);
  for (int k = 0; k < job->n_parts; k++) cli_can_write(job->parts[k].file);
  if (job->result)    cli_can_write(job->result);
  if (job->call)      cli_can_write(job->call);
  if (job->plot.file) cli_can_write(job->plot.file);

  input_t *in = (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t));
  mi_node *x;
  if (draws) {
    mi_findings_t problems = { NULL, 0, 0 };
    mi_node      *args     = prepare(job, &problems, in, NULL);
    if (problems.n) cli_refuse(&problems);
    const double began = mi_seconds();
    x = (mi_node *) cli_draw_call(job, args);
    job->took = mi_seconds() - began;
  }
  else x = prepare_and_run(job, in);
  if (job->out) write_table(job->out, job->table ? job->table : x, NULL, side_of(job));
  for (int k = 0; k < job->n_parts; k++) write_table(job->parts[k].file, x, job->parts[k].name, 0);
  if (job->result) write_result(job->result, x, job, in);
  if (job->call) {
    cli_file_t *f   = cli_create(job->call);
    mi_out_t    out = cli_out(f);
    mi_out_json(&out, job->record, 1);
    mi_out(&out, "\n");
    cli_close(f);
  }
  if (job->plot.file && !draws) {
    // (The columns that the figure's flags name are of the call's own metadata.)
    int            at   = cli_param_at(job->specs, "data");
    const mi_node *data = at >= 0 && in[at].value && is_table(in[at].value) ? in[at].value : NULL;
    for (int k = 0; k < job->specs->n && !data; k++) if (in[k].is_moxi) data = in[k].study.part.data;
    cli_draw(job, x, data);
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

static mi_json_t *key_of (const char *arg, const char *const *words, int n) {
  (void) arg;
  (void) n;
  return mi_json_str(words[0]);
}

int cli_convert (char *const *words, int n) {

  const double began = mi_seconds();

  // Its arguments are those of other functions of the same names.
  static const char *const NAMES[] = { "counts", "data", "tree" };
  static const int         TYPES[] = { P_COUNTS, P_METADATA, P_TREE };
  // (Static: an error's message is worded with the function's parameters
  // after this has returned.)
  static cli_fn_t fn;
  static cli_specs_t specs;
  memset(&fn, 0, sizeof fn);
  memset(&specs, 0, sizeof specs);
  fn.name  = "convert";
  specs.fn = &fn;
  for (int a = 0; a < 3; a++)
    for (const cli_fn_t *f = CLI_FNS; f->name && specs.n == a; f++)
      for (int k = f->params; k < f->params + f->n_params && specs.n == a; k++) {
        const cli_param_t *p = &CLI_PARAMS[CLI_ARGS[k]];
        if (strcmp(p->name, NAMES[a]) == 0 && p->type == TYPES[a]) specs.param[specs.n++] = p;
      }

  cli_flag_t *flags;
  int         n_flags = cli_flags(words, n, &flags), m = 0;
  const char *to = NULL;
  mi_json_t  *keys = NULL;
  for (int k = 0; k < n_flags; k++) if (strcmp(flags[k].name, "help") == 0) { cli_help_convert(); return 0; }
  for (int k = 0; k < n_flags; k++) {
    if (strcmp(flags[k].name, "keys") == 0) {
      if (keys) mi_input_error(NULL, NULL, "--keys is given twice.");
      cli_named("keys", (const char *const *) flags[k].values, flags[k].n, 1, keys = mi_json_new(MI_J_OBJECT), key_of);
      continue;
    }
    if (strcmp(flags[k].name, "to") != 0) { flags[m++] = flags[k]; continue; }
    if (to) mi_input_error(NULL, NULL, "--to is given twice.");
    if (flags[k].n != 1) mi_input_error(NULL, NULL, "--to takes 1 value, not %d.", flags[k].n);
    to = flags[k].values[0];
    if (!cli_among(to, "moxi biom table")) mi_input_error(NULL, NULL, "--to must be \"moxi\", \"biom\" or \"table\", not \"%s\".", to);
  }
  cli_job_t job;
  cli_job(&fn, &specs, flags, m, NULL, &job);
  if (job.result || job.call || job.n_parts) mi_input_error(NULL, NULL, "`mieco convert` writes one file, --out.");
  const mi_json_t *inputs = mi_json_get(job.record, "inputs");
  if (!mi_json_get(inputs, "counts")) mi_input_error("counts", NULL, "`mieco convert` needs --counts.");
  if (!to) to = ends_in(job.out, ".moxi") ? "moxi" : ends_in(job.out, ".biom") || ends_in(job.out, ".json") ? "biom"
              : ends_in(job.out, ".tsv") || ends_in(job.out, ".txt") ? "table" : NULL;
  if (!to) mi_input_error(NULL, NULL, "Say what to write, with --to moxi, --to biom or --to table: the name of --out doesn't.");
  int moxi = strcmp(to, "moxi") == 0;
  if (keys && !moxi) mi_input_error(NULL, NULL, "--keys is for a moxi file: a BIOM table has none.");
  if (moxi && strcmp(job.out, "-") == 0) mi_input_error(NULL, NULL, "--out must be a file: a moxi file can't go to the standard output.");
  cli_can_write(job.out);

  mi_findings_t problems = { NULL, 0, 0 };
  input_t       *in = (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t));
  prepare(&job, &problems, in, NULL);
  mi_study_t s = { in[0].is_moxi ? NULL : in[0].value, 1, "counts", in[1].value, NULL, in[2].value, NULL, { NULL } };
  if (keys) {
    mi_node *x = mi_node_new(NULL, MI_T_STRING, keys->n);
    for (size_t k = 0; k < keys->n; k++) x->v.s[k] = keys->v.item[k].v.s;
    mi_node_set_attr(NULL, x, "names", mi_node_wrap(NULL, MI_T_STRING, keys->key, keys->n));
    mi_study_keys(x, &s);
  }
  const mi_json_t *part = mi_json_get(mi_json_get(inputs, "counts"), "part");
  moxi_file       *f;
  uint32_t         matrix;
  mi_parents_t     others = { NULL, NULL, 0, 1 };
  mi_convert_t     how    = { in[0].file, in[0].taken, part && part->type == MI_J_STRING ? part->v.s : NULL, &in[0].src, &others, moxi,
                              now(), began, environment() };
  for (int k = 1; k < 3; k++) add_parents(&in[k], NULL, NAMES[k], &others);
  mi_study_convert(&s, &how, &f, &matrix);
  cli_file_t *file = cli_create(job.out);
  mi_out_t    out  = cli_out(file);
  if (moxi) mi_moxi_save(&out, NULL, f, how.date);
  else      mi_biom_write(&out, f, matrix, strcmp(to, "table") == 0, how.date);
  cli_close(file);
  if (!moxi) mi_biom_leaves(f, matrix, strcmp(to, "table") == 0, NULL);
  return 0;
}


// A finding's fields that are lists of names, by name; NULL for those that it hasn't.
#define N_LISTS 4
static const char *const LISTS[N_LISTS] = { "samples", "columns", "levels", "features" };

static const mi_node *list_of (const mi_finding_t *f, int k) {
  const mi_node *all[N_LISTS] = { f->samples, f->columns, f->levels, f->features };
  return all[k] && all[k]->n ? all[k] : NULL;
}

static mi_json_t *names_of (const mi_node *x) {
  const char *const *s   = mi_labels(x);
  mi_json_t         *out = mi_json_new(MI_J_ARRAY);
  for (size_t k = 0; k < x->n; k++) mi_json_add(out, mi_json_str(s[k]));
  return out;
}

void cli_check_out (const mi_findings_t *problems, const mi_json_t *record) {
  mi_json_t *doc = mi_json_new(MI_J_OBJECT), *all = mi_json_new(MI_J_ARRAY);
  all->list = 1;
  for (int k = 0; k < problems->n; k++) {
    const mi_finding_t *f = &problems->all[k];
    mi_json_t          *p = mi_json_new(MI_J_OBJECT);
    mi_json_set(p, "arg",     f->arg ? mi_json_str(f->arg) : mi_json_new(MI_J_NULL));
    mi_json_set(p, "message", mi_json_str(f->message));
    mi_json_set(p, "type",    mi_json_str(f->type));
    mi_json_set(p, "code",    mi_json_str(f->code));
    for (int j = 0; j < N_LISTS; j++) if (list_of(f, j)) mi_json_set(p, LISTS[j], names_of(list_of(f, j)));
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

static void put_text (void *ctx, const char *s, size_t n) { mi_text_add((mi_text_t *) ctx, s, n); }

MI_NORET void cli_refuse (const mi_findings_t *problems) {
  const mi_finding_t *f = &problems->all[0];
  mi_text_t           t = { NULL, 0, 0 };
  const mi_out_t      out = { put_text, &t };
  mi_text_adds(&t, "");
  for (int j = 0; j < N_LISTS; j++) if (list_of(f, j)) {
    mi_text_adds(&t, mi_text(",\"%s\":", LISTS[j]));
    mi_out_json(&out, names_of(list_of(f, j)), 0);
  }
  // (Copies, as an error is said when the call's memory is gone.)
  const char *more = mi_text_end(&t);
  snprintf(cli.code, sizeof cli.code, "%s", f->code);
  free(cli.more);
  if ((cli.more = (char *) malloc(strlen(more) + 1)) != NULL) strcpy(cli.more, more);
  mi_condition_t c;
  memset(&c, 0, sizeof c);
  c.text = f->message;
  c.arg  = f->arg;
  mi_raise(&c);
}

int cli_check (cli_job_t *job) {
  mi_findings_t problems = { NULL, 0, 0 };
  input_t *in = (input_t *) mi_alloc(MAX_PARAMS, sizeof(input_t));
  cli.checking = 1;    // (An input error from here on is the one problem.)
  prepare(job, &problems, in, NULL);
  cli.checking = 0;
  cli_check_out(&problems, job->record);
  return problems.n ? 2 : 0;
}
