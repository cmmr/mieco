// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The readers and writers of files (text_table.h, json.h, moxi_result.h) by
// name, for every binding: text goes in and comes out as a string, so that a
// binding opens and closes its files itself. Their names begin with a dot, as
// those of the tests' functions do: they are no functions of mieco's.
// (The command-line program calls the readers themselves.)

#include "call.h"
#include "dataset.h"
#include "moxi_derive.h"
#include "moxi_result.h"
#include "moxi_text.h"
#include "text_table.h"
#include "result_table.h"
#include "study_keys.h"
#include "frame_data.h"


//======================================================
// Arguments and text.
//======================================================
static const char *string_arg (const mi_node *args, const char *name, const char *other) {
  const mi_node *x = mi_node_get(args, name);
  if (!x || x->type == MI_T_NULL) return other;
  if (x->type != MI_T_STRING || x->n != 1 || !x->v.s[0]) mi_input_error(name, NULL, "`%s` must be a string.", name);
  return x->v.s[0];
}

// What errors call the text: the arguments `arg`, `label` and `file`, for a
// binding that read it from a file; else "`text`".
static mi_source_t source_of (const mi_node *args) {
  mi_source_t src = { string_arg(args, "arg", "text"), string_arg(args, "label", "`text`"), string_arg(args, "file", "text") };
  return src;
}

static int flag_arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type == MI_T_LOGICAL && x->n == 1 && x->v.i[0] == 1;
}

// A copy of the argument `text`, which the readers write over.
static char *text_arg (const mi_node *args, size_t *n, const mi_source_t *src) {
  const char *s = string_arg(args, "text", NULL);
  if (!s) mi_input_error("text", NULL, "`text` must be a string.");
  *n = strlen(s);
  char *out = (char *) mi_alloc(*n + 1, 1);
  memcpy(out, s, *n + 1);
  return mi_text_check(out, n, src);
}

// Text that is written, in memory.
typedef struct { char *s; size_t n, cap; } buffer_t;

static void put (void *ctx, const char *s, size_t n) {
  buffer_t *b = (buffer_t *) ctx;
  if (b->cap - b->n <= n) {
    size_t cap = 2 * (b->n + n) + 256;
    char  *t   = (char *) mi_alloc(cap, 1);
    if (b->n) memcpy(t, b->s, b->n);
    b->s   = t;
    b->cap = cap;
  }
  memcpy(b->s + b->n, s, n);
  b->n      += n;
  b->s[b->n] = '\0';
}

static const mi_node *value_arg (const mi_node *args) {
  const mi_node *x = mi_node_get(args, "x");
  if (!x) mi_input_error("x", NULL, "`x` is missing.");
  return x;
}


// The words of an argument, or none.
static mi_strs_t strings_arg (const mi_node *x, const char *name) {
  mi_strs_t out = { NULL, 0 };
  if (!x || x->type == MI_T_NULL) return out;
  int ok = x->type == MI_T_STRING && x->n < INT_MAX;
  for (size_t k = 0; ok && k < x->n; k++) ok = x->v.s[k] != NULL;
  if (!ok) mi_input_error(name, NULL, "`%s` must be strings.", name);
  out.s = x->v.s;
  out.n = (int) x->n;
  return out;
}

static void types_arg (const mi_node *args, mi_column_types_t *say) {
  const mi_node *levels = mi_node_get(args, "levels"), *names = levels ? mi_node_attr(levels, "names") : NULL;
  memset(say, 0, sizeof(*say));
  say->categorical = strings_arg(mi_node_get(args, "categorical"), "categorical");
  say->numeric     = strings_arg(mi_node_get(args, "numeric"),     "numeric");
  say->missing     = strings_arg(mi_node_get(args, "missing"),     "missing");
  if (!levels || levels->type == MI_T_NULL) return;
  if (levels->type != MI_T_LIST || !names) mi_input_error("levels", NULL, "`levels` must be a list, named by column.");
  mi_levels_t *each = (mi_levels_t *) mi_alloc(levels->n + 1, sizeof(mi_levels_t));
  for (size_t k = 0; k < levels->n; k++) {
    each[k].column = names->v.s[k];
    each[k].levels = strings_arg(levels->v.list[k], "levels");
  }
  say->levels   = each;
  say->n_levels = (int) levels->n;
}


//======================================================
// .read_table(text, as = "matrix", part, turn), as "counts"
//    (`turn`: samples in columns), as "dist", as "data" metadata (categorical,
//    numeric, levels, missing), as "values" one column
// .read_tree(text, underscores)
// .read_moxi(file, matrix, path, where the file is, when that
//    isn't its name): list(matrix, margin, counts,
//    data, taxonomy, tree)
// .read_distances(file, matrix, path): a matrix over the entries of one axis
//    as distances, or NULL
// .moxi_text(file, path, plain): all that a file says, as text, for the tests (moxi_text.h)
// .read_biom(text, matrix): the same as .read_moxi, of a BIOM table
// .convert(counts, margin, data, taxonomy, tree, or text, a
//    BIOM table, or file, a moxi file, and matrix; to: "json",
//    "table", or "moxi" with out; date; keys), or of x, a dataset. others: further moxi files
//    that the call read (paths, with the names of their arguments); of a BIOM table, lacks: what
//    else the binding left out of it, for the note that says so. taken: counts is the result in file.
//    For the step of the history: duration, the seconds that it took until this call, and binding,
//    the binding's version and those of its packages, text with names (mi_environment())
// .key_args(fn, args, keys, key_defaults): the arguments of a call that a study's keys stand
//    for (study_keys.h): list(columns, words, lacks), text by argument. `args`: those
//    given, by name; `keys`: the study's, or, without them, their names as columns;
//    `key_defaults`: the binding's setting, or NULL
// .key_say(fn, args): says which columns were taken so (for a function that isn't the core's)
// .dataset(...), .dataset_parts(x): mieco_api.h, "Datasets"
// .read_result(file, only_call): list(is_result, value, call, alone),
//    `call` a text, `alone` whether the file has no counts; of a
//    moxi file without a result, FALSE
// .write_result(x, out, date, call, methods, references), a
//    moxi file, with the study that the call was given:
//    study, a dataset; file, a moxi file, or text, a BIOM
//    table, with matrix, or taken: the call used the result
//    in it; or counts, samples in rows, data, tree; and dm; and others and binding, as above, and
//    duration, the seconds that the function's own call took, where that is known
// .read_json(text, indent): the same value, written again
// .write_table(x, square, part, samples), .write_tree(x), text;
// .result_parts(x), names
//======================================================
static mi_node *run_read_table (const mi_node *args) {
  size_t           n;
  mi_source_t      src  = source_of(args);
  char            *text = text_arg(args, &n, &src);
  const char      *as   = string_arg(args, "as", "matrix"), *part = string_arg(args, "part", NULL);
  mi_text_table_t *t    = mi_table_text_read(text, n, &src);
  if (strcmp(as, "data") == 0) {
    mi_column_types_t say;
    types_arg(args, &say);
    return mi_result_node(mi_table_text_data(t, &say, &src));
  }
  if (strcmp(as, "values") == 0) return mi_result_node(mi_table_text_values(t, part, &src));
  if (strcmp(as, "dist")   == 0) return mi_result_node(mi_table_text_dist(t, part, &src));
  if (strcmp(as, "counts") == 0) return mi_result_node(mi_table_text_counts(t, flag_arg(args, "turn"), &src));
  return mi_result_node(mi_table_text_matrix(t, flag_arg(args, "turn"), &src));
}

static mi_node *run_read_tree (const mi_node *args) {
  size_t      n;
  mi_source_t src  = source_of(args);
  char       *text = text_arg(args, &n, &src);
  return mi_result_node(mi_tree_text_read(text, n, flag_arg(args, "underscores"), &src));
}

static mi_json_t *json_arg (const mi_node *args, mi_source_t *src) {
  size_t n;
  *src = source_of(args);
  char *text = text_arg(args, &n, src);
  return mi_json_parse(text, n, mi_node_get(args, "file") ? mi_text("%s: the file \"%s\"", src->label, src->file) : src->label);
}

// The parts of a dataset, as a list.
static mi_node *parts_of (moxi_file *f, const mi_node *args, const mi_source_t *src) {
  mi_moxi_t x;
  mi_moxi_parts(f, string_arg(args, "matrix", NULL), MI_MOXI_COUNTS | MI_MOXI_DATA | MI_MOXI_TREE | MI_MOXI_TAXONOMY, src, &x);
  if (x.more_trees)      mi_warning("%s", x.more_trees);
  if (x.more_taxonomies) mi_warning("%s", x.more_taxonomies);
  const char *const NAMES[] = { "matrix", "margin", "counts", "data", "taxonomy", "tree" };
  mi_node *const PARTS[] = { mi_node_string(NULL, x.matrix), mi_node_integer(NULL, x.margin), x.counts, x.data, x.taxonomy, x.tree };
  mi_node *res = mi_node_new(mi_result_pool(), MI_T_LIST, 6);
  for (size_t k = 0; k < 6; k++) mi_node_set(mi_result_pool(), res, k, NAMES[k], PARTS[k] ? mi_result_node(PARTS[k]) : mi_node_null(mi_result_pool()));
  return res;
}

// Of a file by its name, not of text: moxi's own reader opens it.
static moxi_file *file_arg (const mi_node *args, mi_source_t *src) {
  src->arg   = string_arg(args, "arg", "file");
  src->label = string_arg(args, "label", "`file`");
  src->file  = string_arg(args, "file", NULL);
  if (!src->file) mi_input_error("file", NULL, "`file` must be a string.");
  return mi_moxi_open(string_arg(args, "path", src->file), NULL, 0, src);
}

static mi_node *run_read_moxi (const mi_node *args) {
  mi_source_t src;
  moxi_file  *f = file_arg(args, &src);
  return parts_of(f, args, &src);
}

static moxi_file *biom_arg (const mi_node *args, mi_source_t *src) {
  size_t n;
  *src = source_of(args);
  const char *s = string_arg(args, "text", NULL);
  // (HDF5 is told by its first bytes, which are no text: moxi says what to do.)
  if (s && mi_biom_form(s, strlen(s)) == MI_BIOM_HDF5) return mi_moxi_biom(s, strlen(s), src);
  char *text = text_arg(args, &n, src);
  return mi_moxi_biom(text, n, src);
}

static mi_node *run_read_biom (const mi_node *args) {
  mi_source_t src;
  moxi_file  *f = biom_arg(args, &src);
  return parts_of(f, args, &src);
}

static const mi_node *node_arg (const mi_node *args, const char *name) {
  const mi_node *x = mi_node_get(args, name);
  return x && x->type != MI_T_NULL ? x : NULL;
}

static const mi_dataset_t *dataset_arg (const mi_node *args, const char *name) {
  const mi_dataset_t *d = mi_dataset_in(mi_node_get(args, name));
  if (!d) mi_input_error(name, NULL, "`%s` must be a dataset.", name);
  return d;
}

// When, for how long and with what a step was run: date; duration, the seconds that it took;
// and binding, the versions of what called (mi_environment()).
static mi_ran_t ran_arg (const mi_node *args) {
  mi_ran_t       ran  = { 0, NAN, mi_environment(node_arg(args, "binding")) };
  const mi_node *when = node_arg(args, "date"), *took = node_arg(args, "duration");
  if (when && !mi_one_number(when, &ran.date)) mi_input_error("date", NULL, "`date` must be a number.");
  if (took && !(mi_one_number(took, &ran.duration) && mi_isfinite(ran.duration))) mi_input_error("duration", NULL, "`duration` must be a number.");
  return ran;
}

// Moxi files that the binding has read, and checked, before.
static mi_parents_t others_arg (const mi_node *args) {
  mi_parents_t   out = { NULL, NULL, 0, 0 };
  const mi_node *x = node_arg(args, "others"), *names = x ? mi_node_attr(x, "names") : NULL;
  mi_strs_t      paths = strings_arg(x, "others");
  out.known = x != NULL;
  for (int k = 0; k < paths.n; k++) {
    moxi_open_options opt;
    moxi_file        *f;
    char              why[512] = "";
    memset(&opt, 0, sizeof opt);
    opt.allocator   = mi_moxi_memory();
    opt.errbuf      = why;
    opt.errbuf_size = sizeof why;
    if (moxi_open_path(paths.s[k], &opt, &f) != MOXI_OK) mi_input_error("others", NULL, "Can't read \"%s\": %s.", paths.s[k], why);
    mi_parents_add(&out, mi_moxi_keep(f), names ? names->v.s[k] : "others");
  }
  return out;
}

// What a moxi file says, as text (moxi_text.h); `plain`: without what two runs of one command write differently.
static mi_node *run_moxi_text (const mi_node *args) {
  mi_source_t src;
  buffer_t    b   = { NULL, 0, 0 };
  mi_out_t    out = { put, &b };
  mi_moxi_text_out(&out, file_arg(args, &src), flag_arg(args, "plain"));
  return mi_node_string(mi_result_pool(), b.s);
}

// A study in one form as a file in another: list(NULL), or the text of a BIOM
// table.
static mi_node *run_convert (const mi_node *args) {
  mi_source_t    src;
  mi_study_t     s    = { node_arg(args, "counts"), mi_int_of(node_arg(args, "margin"), 0), "counts",
                          node_arg(args, "data"), node_arg(args, "taxonomy"), node_arg(args, "tree"), NULL, { NULL } };
  const char    *to   = string_arg(args, "to", "json"), *path = string_arg(args, "out", NULL);
  double         now  = mi_seconds();
  mi_ran_t       ran  = ran_arg(args);   // (Its duration is what came before this call.)
  mi_study_keys(node_arg(args, "keys"), &s);
  mi_parents_t others = others_arg(args);
  mi_convert_t how    = { NULL, flag_arg(args, "taken"), string_arg(args, "matrix", NULL), &src, &others, strcmp(to, "moxi") == 0,
                          ran.date, now - (mi_isnan(ran.duration) ? 0 : ran.duration), ran.environment };
  moxi_file   *f      = NULL;
  uint32_t     matrix;
  if (mi_node_get(args, "x")) {
    const mi_dataset_t *d = dataset_arg(args, "x");
    how.f      = d->f;
    how.matrix = d->part.matrix;
    src.arg = src.label = src.file = "x";
  }
  else if (!s.counts || how.taken) how.f = node_arg(args, "text") ? biom_arg(args, &src) : file_arg(args, &src);
  mi_study_convert(&s, &how, &f, &matrix);

  if (strcmp(to, "moxi") == 0) {
    if (!path) mi_input_error("out", NULL, "`out` must be a string.");
    mi_moxi_save(NULL, path, f, ran.date);
    return mi_node_null(mi_result_pool());
  }
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  int      table = strcmp(to, "table") == 0;
  mi_biom_write(&out, f, matrix, table, ran.date);
  mi_biom_leaves(f, matrix, table, node_arg(args, "lacks"));
  return mi_node_string(mi_result_pool(), b.s);
}

// A study that lasts.
static mi_node *run_dataset (const mi_node *args) {
  mi_source_t src = { "counts", "`counts`", "" };
  mi_study_t  s   = { node_arg(args, "counts"), mi_int_of(node_arg(args, "margin"), 0), string_arg(args, "matrix", "counts"),
                      node_arg(args, "data"), node_arg(args, "taxonomy"), node_arg(args, "tree"), NULL, { NULL } };
  mi_study_keys(node_arg(args, "keys"), &s);
  mi_moxi_lasting();
  moxi_file *f = s.counts ? NULL : node_arg(args, "text") ? biom_arg(args, &src) : file_arg(args, &src), *loaded;
  moxi_writer *w = mi_moxi_new();
  if (f) {
    moxi_change change;
    memset(&change, 0, sizeof change);
    change.load = 1;
    int rc = moxi_add_dataset(w, f, &change);
    if (rc == MOXI_E_NOMEM) mi_no_memory("Insufficient memory."); // # nocov
    if (rc != MOXI_OK) mi_input_error(src.arg, NULL, "Can't read %s (\"%s\"): %s.", src.label, src.file, moxi_writer_errmsg(w)); // # nocov: checked before
  }
  else {
    mi_study_at_t at;
    mi_moxi_add_study(w, &s, &at);
  }
  loaded = mi_moxi_finish(w);
  mi_dataset_t *d = mi_dataset_new(loaded, f ? string_arg(args, "matrix", NULL) : NULL, flag_arg(args, "sparse"), &src);
  mi_node *res = mi_node_wrap(mi_result_pool(), MI_T_DATASET, d, 1);
  mi_dataset_made();
  return res;
}

// Text with names, those of the keys that are there, or NULL.
static mi_node *keys_node (const char *const *arg, const char *const *key, int m) {
  mi_node *x = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m), *names = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) m);
  int      n = 0;
  for (int k = 0; k < m; k++) if (key[k]) { names->v.s[n] = mi_pool_string(mi_result_pool(), arg[k]); x->v.s[n++] = mi_pool_string(mi_result_pool(), key[k]); }
  if (!n) return mi_node_null(mi_result_pool());
  x->n = names->n = (size_t) n;
  mi_node_set_attr(mi_result_pool(), x, "names", names);
  return x;
}

static mi_node *run_key_args (const mi_node *args) {
  const char    *column[MI_N_ROLES] = { "subject", "time", "batch", "controls" };
  const mi_node *keys = mi_node_get(args, "keys"), *given = mi_node_get(args, "args");
  mi_node       *columns = NULL, *words = NULL;
  if (keys && keys->type != MI_T_NULL) mi_key_columns(keys, column);
  const mi_node *all = mi_key_fill(string_arg(args, "fn", ""), given && given->type == MI_T_LIST ? given : NULL, column, mi_key_setting(mi_node_get(args, "key_defaults"))), *lacks = all ? mi_node_attr(all, ".no_keys") : NULL;
  mi_key_marks(all, &columns, &words);
  return mi_list(3, "columns", columns, "words", words, "lacks", lacks ? mi_node_copy(mi_result_pool(), lacks) : NULL);
}

static mi_node *run_key_say (const mi_node *args) {
  mi_key_say(string_arg(args, "fn", ""), mi_node_get(args, "args"));
  return mi_node_null(mi_result_pool());
}

static const char *const KEYS[MI_N_ROLES] = { "subject", "time", "batch", "controls" };

static mi_node *run_dataset_parts (const mi_node *args) {
  const mi_moxi_t *x = &dataset_arg(args, "x")->part;
  const char *const NAMES[] = { "matrix", "margin", "samples", "features", "counts", "data", "taxonomy", "tree", "keys", "roles" };
  const mi_node *const PARTS[] = { mi_node_string(NULL, x->matrix), mi_node_integer(NULL, x->margin), x->samples, x->features, x->counts, x->data, x->taxonomy, x->tree,
                                   keys_node(KEYS, x->key, MI_N_KEYS), keys_node(KEYS, x->key, MI_N_ROLES) };
  mi_node *res = mi_node_new(mi_result_pool(), MI_T_LIST, 10);
  for (size_t k = 0; k < 10; k++) mi_node_set(mi_result_pool(), res, k, NAMES[k], PARTS[k] ? mi_node_copy(mi_result_pool(), PARTS[k]) : mi_node_null(mi_result_pool()));
  return res;
}

// The matrix `matrix` of a moxi file as distances; NULL: it is a table of samples by features.
static mi_node *run_read_distances (const mi_node *args) {
  mi_source_t src;
  moxi_file  *f = file_arg(args, &src);
  mi_node    *d = mi_moxi_distances(f, string_arg(args, "matrix", NULL), &src);
  return d ? mi_result_node(d) : mi_node_null(mi_result_pool());
}

static mi_node *json_node (const mi_json_t *x, int indent) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  mi_out_json(&out, x, indent);
  return mi_node_string(mi_result_pool(), b.s);
}

static mi_node *run_read_json (const mi_node *args) {
  mi_source_t src;
  mi_json_t  *x = json_arg(args, &src);
  mi_json_as_r(x);
  return json_node(x, flag_arg(args, "indent"));
}

// A string of a node, or NULL.
static const char *text_or_null (const mi_node *x) {
  return x && x->type == MI_T_STRING && x->n == 1 ? x->v.s[0] : NULL;
}

static mi_node *run_read_result (const mi_node *args) {
  mi_source_t src;
  moxi_file  *f    = file_arg(args, &src);
  int         has  = mi_result_in(f), only = flag_arg(args, "only_call");
  const char *call = has ? mi_result_call(f) : NULL;
  mi_node    *res  = mi_node_new(mi_result_pool(), MI_T_LIST, 4);
  mi_node_set(mi_result_pool(), res, 0, "is_result", mi_node_logical(mi_result_pool(), has));
  mi_node_set(mi_result_pool(), res, 1, "value", has && !only ? mi_result_node(mi_result_take(f, &src)) : mi_node_null(mi_result_pool()));
  mi_node_set(mi_result_pool(), res, 2, "call",  call ? mi_node_string(mi_result_pool(), call) : mi_node_null(mi_result_pool()));
  mi_node_set(mi_result_pool(), res, 3, "alone", mi_node_logical(mi_result_pool(), has && mi_result_alone(f)));
  return res;
}

static mi_node *run_write_result (const mi_node *args) {

  mi_result_from_t from;
  mi_source_t      src;
  memset(&from, 0, sizeof from);
  const mi_node *out  = node_arg(args, "out");
  const char    *call = text_or_null(node_arg(args, "call"));
  from.study.counts = node_arg(args, "counts");
  from.study.margin = 1;
  from.study.matrix = "counts";
  from.study.data   = node_arg(args, "data");
  from.study.tree   = node_arg(args, "tree");
  from.dm           = node_arg(args, "dm");
  from.methods      = text_or_null(node_arg(args, "methods"));
  from.references   = node_arg(args, "references");
  from.others       = others_arg(args);
  from.ran          = ran_arg(args);
  if (!text_or_null(out)) mi_input_error("out", NULL, "`out` must be a string.");
  if (call) {
    size_t n = strlen(call);
    char  *own = (char *) mi_alloc(n + 1, 1);
    memcpy(own, call, n + 1);
    from.call = mi_json_parse(own, n, "`call`");
  }
  if (node_arg(args, "study"))     from.base = dataset_arg(args, "study")->f;
  else if (node_arg(args, "text")) from.base = biom_arg(args, &src);
  else if (node_arg(args, "file")) from.base = file_arg(args, &src);
  if (from.base) from.used = mi_result_used(from.base, string_arg(args, "matrix", NULL), flag_arg(args, "taken"));
  mi_moxi_save(NULL, text_or_null(out), mi_result_dataset(value_arg(args), &from), from.ran.date);
  return mi_node_null(mi_result_pool());
}

static mi_node *run_write_table (const mi_node *args) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  const char *part = flag_arg(args, "square") ? "matrix" : string_arg(args, "part", NULL);
  if (!mi_out_result_table(&out, value_arg(args), part, strcmp(string_arg(args, "samples", "columns"), "rows") == 0))
    mi_not_native("x", "The core has no table for this kind of result.");
  return mi_node_string(mi_result_pool(), b.s);
}

static mi_node *run_write_tree (const mi_node *args) {
  buffer_t b   = { NULL, 0, 0 };
  mi_out_t out = { put, &b };
  if (!mi_node_inherits(value_arg(args), "phylo")) mi_input_error("x", NULL, "`x` must be a tree, of the class \"phylo\".");
  mi_out_newick(&out, value_arg(args));
  return mi_node_string(mi_result_pool(), b.s);
}

static mi_node *run_result_parts (const mi_node *args) {
  int                n;
  const char *const *parts = mi_result_parts(value_arg(args), &n);
  mi_node           *res   = mi_node_new(mi_result_pool(), MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) res->v.s[k] = mi_pool_string(mi_result_pool(), parts[k]);
  return res;
}

const mi_fn_t FNS_TEXT[] = {
  { ".read_table",  run_read_table,  NULL },
  { ".read_tree",   run_read_tree,   NULL },
  { ".read_moxi",   run_read_moxi,   NULL },
  { ".read_distances", run_read_distances, NULL },
  { ".moxi_text",   run_moxi_text,   NULL },
  { ".read_biom",   run_read_biom,   NULL },
  { ".convert",     run_convert,     NULL },
  { ".dataset",     run_dataset,     NULL },
  { ".dataset_parts", run_dataset_parts, NULL },
  { ".key_args",    run_key_args,    NULL },
  { ".key_say",     run_key_say,     NULL },
  { ".read_json",   run_read_json,   NULL },
  { ".read_result", run_read_result, NULL },
  { ".write_table", run_write_table, NULL },
  { ".write_tree",  run_write_tree,  NULL },
  { ".result_parts", run_result_parts, NULL },
  { ".write_result", run_write_result, NULL },
  { NULL, NULL, NULL }
};
