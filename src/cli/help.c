// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What describes the functions: cli_help() and cli_help_function()
// (R/cli_help.r), and cli_schema() (R/cli_run.r).

#include "cli.h"
#include "frame_data.h"   // mi_word()

static const char USAGE[] =
  "mieco: microbial ecology, from a count table to figures and p-values.\n"
  "\n"
  "Usage:\n"
  "  mieco <function> [--argument value ...]   Run a function.\n"
  "  mieco <function> --help                   Its arguments.\n"
  "  mieco run <call.json> [--argument ...]    Run a recorded call again.\n"
  "  mieco check <function> [--argument ...]   Check a call without running it.\n"
  "  mieco schema [<function> ...]             Describe functions, as JSON.\n"
  "  mieco predict --model <file> --counts <file> [--argument ...]\n"
  "                                            What a fitted model, a result file, says\n"
  "                                            of new samples.\n"
  "  mieco convert --counts <file> --out <file>\n"
  "                                            A moxi file, BIOM table or table of\n"
  "                                            text, as another of these.\n"
  "  mieco --version\n";

static const char FLAGS[] =
  "What to write (without any of these, the table, to the standard output):\n"
  "  --out <file>            The result's table, as tab-separated text.\n"
  "  --part <name> <file>    Another of its tables. Can be repeated.\n"
  "  --result <file>         The whole result, with the study that it was made from,\n"
  "                          as a moxi file, for another command, R or Python.\n"
  "  --plot <file>           A figure: .svg, .pdf or .png. With --plot.type,\n"
  "                          --plot.width, --plot.height (inches), --plot.dpi,\n"
  "                          --plot.format, and --plot.<argument> for the\n"
  "                          plot's own arguments.\n"
  "  --call <file>           The call, as JSON, for `mieco run`.\n"
  "\n"
  "For any function:\n"
  "  --cpus <n>              The number of threads.\n"
  "  --null <argument ...>   Give these arguments as NULL.\n"
  "  --key-defaults          Take the subjects, the times, the batches and the negative\n"
  "                          controls of the samples from the columns that a moxi file\n"
  "                          names for them (`mieco convert --keys`), where they aren't\n"
  "                          given; a note says which. `--key-defaults false`: don't, the\n"
  "                          default. Also: the environment variable MIECO_KEY_DEFAULTS=1.\n"
  "  --messages json         Errors and warnings as JSON, one per line.\n"
  "  --data.categorical <column ...>, --data.numeric <column ...>,\n"
  "  --data.levels <column> <level ...>, --data.missing <text ...>\n"
  "                          How to read the columns of metadata.\n"
  "  --tree.underscores      Keep the \"_\" of unquoted names in a tree.\n";

static const char SAMPLES[] =
  "  --samples rows|columns  Where the samples are in a count table written as\n"
  "                          text. Default: columns, with the features in rows.\n"
  "                          A table written back has them on the same side.\n"
  "                          BIOM tables, moxi files and result files say it\n"
  "                          themselves.\n";

static const char CONVERT[] =
  "mieco convert: a study as a moxi file or a BIOM table\n"
  "\n"
  "Usage: mieco convert --counts <file> --out <file> [--to moxi|biom|table]\n"
  "\n"
  "What to read:\n"
  "  --counts <file>  (required)\n"
  "      A count table: a moxi file (file::matrix names one of its matrices), a\n"
  "      BIOM table, JSON or text, or another table of tab-separated text. What a\n"
  "      moxi file or a BIOM table says of the samples and the features, their\n"
  "      taxonomy among it, goes with the counts.\n"
  "  --data <file>\n"
  "      Sample metadata, in place of what the file of the counts has: all columns\n"
  "      of its samples.\n"
  "  --tree <file>\n"
  "      A tree of the features, in Newick format, in place of the one that the file\n"
  "      of the counts has. Only moxi files hold one.\n"
  "  --keys subject=<column> time=<column> batch=<column>\n"
  "      The columns of the metadata that say whom each sample is of, when it was\n"
  "      taken, and in which batch it was processed. With --key-defaults, a function\n"
  "      that needs them takes them from the file when they aren't given. Only moxi\n"
  "      files have them.\n"
  "\n"
  "What to write:\n"
  "  --out <file>  (required)\n"
  "  --to moxi|biom|table\n"
  "      A moxi file, a BIOM table in JSON (BIOM 1.0), or one as text, which\n"
  "      holds the counts and the taxonomy alone. By default the name says it:\n"
  "      .moxi; .biom or .json; .tsv or .txt. HDF5 (BIOM 2) is not written.\n"
  "\n"
  "What is kept:\n"
  "  A moxi file made from a moxi file keeps all that it holds: every matrix, the\n"
  "  tables of subjects and of anything else with their columns, the trees, the\n"
  "  classifications, all attributes, and the history, to which a step is added.\n"
  "  --data, --tree and --keys replace what they name, and nothing else. What the\n"
  "  file says of a column, such as its unit, holds for a new one of the same name.\n"
  "  A matrix named with file::matrix becomes the one that the new file uses by\n"
  "  default. `derived_from` has the hashes of the moxi files that were read, and\n"
  "  attributes whose names begin with file_ are the new file's own.\n"
  "  What can't be kept is said in a note: in a BIOM table, all but the counts of\n"
  "  one matrix and the metadata of its samples and features.\n"
  "\n"
  "Also --samples, --data.categorical, --data.numeric, --data.levels,\n"
  "--data.missing and --tree.underscores, as for any function (`mieco --help`).\n"
  "The step that is added to the history of a moxi file says when it was made, how\n"
  "long it took, and with what: the system and the versions of mieco and of the\n"
  "program. So two runs of one command give files of the same content, but not the\n"
  "same bytes. With the environment variable SOURCE_DATE_EPOCH, seconds since 1970,\n"
  "they do: the time in the file is that, and how long it took is left out.\n";

// Characters, not bytes.
static size_t width_of (const char *s, size_t n) {
  size_t w = 0;
  for (size_t k = 0; k < n; k++) w += ((unsigned char) s[k] & 0xC0) != 0x80;
  return w;
}

// The words of `s` in lines of less than 79 characters, each after `indent`
// spaces: cli_wrap().
static void wrap (const mi_out_t *out, const char *s, int indent) {
  size_t at = 0;
  for (s += strspn(s, " \n"); *s; ) {
    size_t n = strcspn(s, " \n"), w = width_of(s, n);
    if (!at || at + 1 + w >= 79) {
      if (at) mi_out(out, "\n");
      for (int k = 0; k < indent; k++) mi_out(out, " ");
      at = (size_t) indent + w;
    }
    else { mi_out(out, " "); at += 1 + w; }
    out->put(out->ctx, s, n);
    s += n;
    s += strspn(s, " \n");
  }
  mi_out(out, "\n");
}

void cli_help_convert (void) {
  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  mi_out(&out, CONVERT);
  cli_close(f);
}

void cli_help (void) {
  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  mi_out(&out, USAGE);
  mi_out(&out, "\n");
  mi_out(&out, FLAGS);
  mi_out(&out, "\nFor functions that take a count table:\n");
  mi_out(&out, SAMPLES);
  for (const cli_task_t *t = CLI_TASKS; t->task; t++) {
    mi_out(&out, mi_text("\n%s:\n", t->task));
    wrap(&out, t->fns, 2);
  }
  mi_out(&out, "\nEverything else:\n");
  wrap(&out, "This program needs no R, and runs the functions above. For the others, " USE_R ". Both have "
       "the same flags and files.", 2);
  cli_close(f);
}

// The help of one argument.
static void help_param (const mi_out_t *out, const cli_param_t *p) {

  // What stands for an argument's value, by P_*: CLI_PLACES.
  static const char *const PLACES[] = {
    "", "table", "table", "distances", "tree", "result", "result", "table", "table", "file", "choice", "integer", "number", "true|false", "text",
    "column", "column", "feature", "level", "rank", "formula", "formula", "name=column ...", "name=value ..." };
  static const unsigned SEVERAL = BIT(P_STRING) | BIT(P_INTEGER) | BIT(P_NUMBER) | BIT(P_CHOICE) | BIT(P_COLUMNS) | BIT(P_FEATURES) | BIT(P_LEVELS);
  int form = cli_file_form(p);
  mi_out(out, mi_text("  --%s <%s%s>%s\n", p->name, form == FORM_TABLES ? "name=table ..." : PLACES[p->type],
                      form != FORM_TABLES && (BIT(p->type) & SEVERAL) && p->max_n != 1 ? " ..." : "", p->required ? "  (required)" : ""));
  if (p->desc) wrap(out, p->desc, 6);

  const char *note = "";
  if (p->choices) {
    const char *sep = "One of: ";
    for (int k = 0; mi_word(p->choices, k); k++, sep = ", ") note = mi_text("%s%s%s", note, sep, mi_word(p->choices, k));
    note = mi_text("%s. ", note);
  }
  int lo = !mi_isnan(p->min), hi = !mi_isnan(p->max);
  if (lo)       note = mi_text("%s%s %s", note, p->above_min ? "More than" : "At least", mi_as_character(p->min));
  if (hi)       note = mi_text("%s%s%s %s", note, lo ? ", " : "", p->below_max ? (lo ? "less than" : "Less than") : (lo ? "at most" : "At most"), mi_as_character(p->max));
  if (lo || hi) note = mi_text("%s. ", note);
  if (p->dflt)  note = mi_text("%sDefault: %s. ", note, p->dflt);
  if (p->varied) note = mi_text("%sSeveral values, or true, to vary it: NA among them is the base run's. ", note);
  if (cli_by_name(p))  note = mi_text("%sOr by name: name=%s ... ", note, PLACES[p->type]);
  if (p->type != P_FEATURES && (cli_types(p) & BIT(P_FEATURES))) note = mi_text("%sOr features: <feature ...>. ", note);
  if (form == FORM_AT && p->type > P_OBJECT) note = mi_text("%sOr a file: @file. ", note);
  if (cli_sided(p))    note = mi_text("%sAs a table of text: samples in columns, unless --samples is rows.", note);
  if (*note) wrap(out, note, 6);
}

// What `mieco predict` takes beside the model and the table, by the function that made the model:
// those that take the same are together.
static int same_args (const cli_method_t *a, const cli_method_t *b) {
  return a->n_params == b->n_params && memcmp(CLI_ARGS + a->params, CLI_ARGS + b->params, (size_t) a->n_params * sizeof(CLI_ARGS[0])) == 0;
}

static void help_models (const mi_out_t *out) {
  for (const cli_method_t *m = CLI_MODELS; m->id; m++) {
    int before = 0, n = 0, k = 0;
    for (const cli_method_t *o = CLI_MODELS; o < m; o++) before |= same_args(o, m);
    if (before) continue;
    for (const cli_method_t *o = m; o->id; o++) n += same_args(o, m);
    const char *names = "";
    for (const cli_method_t *o = m; o->id; o++) if (same_args(o, m)) { names = mi_text("%s%s%s()", names, !k ? "" : k + 1 < n ? ", " : " or ", o->id); k++; }
    mi_out(out, "\n");
    wrap(out, mi_text("For a model of %s:", names), 0);
    for (int j = 0; j < m->n_params; j++) if (!CLI_PARAMS[CLI_ARGS[m->params + j]].required) help_param(out, &CLI_PARAMS[CLI_ARGS[m->params + j]]);
  }
}

void cli_help_function (const cli_specs_t *specs, int chosen) {

  const cli_fn_t *fn  = specs->fn;
  cli_file_t     *f   = cli_create("-");
  mi_out_t        out = cli_out(f);

  // Files first.
  const cli_param_t *all[MAX_PARAMS];
  int                n = 0;
  for (int files = 1; files >= 0; files--) for (int k = 0; k < specs->n; k++) {
    int form = cli_file_form(specs->param[k]);
    if ((form == FORM_PATH || form == FORM_TABLES) == files) all[n++] = specs->param[k];
  }
  wrap(&out, mi_text("mieco %s: %s", fn->name, fn->title), 0);
  const char *need = "";
  for (int k = 0; k < n; k++) if (all[k]->required) need = mi_text("%s--%s ... ", need, all[k]->name);
  mi_out(&out, "\n");
  wrap(&out, mi_text("Usage: mieco %s %s[--argument value ...]%s", fn->name, need, fn->draws ? " --plot <file>" : ""), 0);
  mi_out(&out, n ? "\nArguments:\n" : "\n");
  int models = cli_predicts(fn);
  for (int k = 0; k < n; k++) if (!models || all[k]->required) help_param(&out, all[k]);
  if (models) help_models(&out);
  if (fn->selector && !chosen) {
    mi_out(&out, "\n");
    wrap(&out, mi_text("Each choice of --%s has arguments of its own: `mieco %s --%s <choice> --help` lists them too.", fn->selector, fn->name, fn->selector), 2);
  }

  const char *plots = "";
  for (int k = 0; fn->plots && mi_word(fn->plots, k); k++) if (cli_draws(fn, mi_word(fn->plots, k))) plots = mi_text("%s%s%s", plots, *plots ? ", " : "", mi_word(fn->plots, k));
  if (fn->parts || *plots) mi_out(&out, "\n");
  if (fn->parts) wrap(&out, mi_text("Tables (--part): %s.", cli_listed(fn->parts)), 0);
  if (*plots)    wrap(&out, mi_text("Plots (--plot.type): %s.", plots), 0);
  mi_out(&out, "\n");
  mi_out(&out, FLAGS);
  if (cli_any_sided(specs)) { mi_out(&out, "\nFor its tables of counts:\n"); mi_out(&out, SAMPLES); }
  cli_close(f);
}


//======================================================
// `mieco schema`: the entry of one function, or an
// object of several, or of all.
//======================================================
void cli_schema (char *const *words, int n) {

  for (int k = 0; k < n; k++) if (*words[k] == '-') mi_input_error(NULL, NULL, "`mieco schema` takes the names of functions, and no flags.");
  int n_all = 0;
  while (CLI_FNS[n_all].name && !cli_predicts(&CLI_FNS[n_all])) n_all++;   // (The last, which is no function.)
  const cli_fn_t **fns = (const cli_fn_t **) mi_alloc((size_t) (n ? n : n_all), sizeof(const cli_fn_t *));
  for (int k = 0; k < n; k++) fns[k] = cli_function(words[k]);
  if (!n) for (n = 0; n < n_all; n++) fns[n] = &CLI_FNS[n];

  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  mi_node *names = mi_node_new(NULL, MI_T_STRING, (size_t) n);
  for (int k = 0; k < n; k++) names->v.s[k] = fns[k]->name;
  mi_out_json_node(&out, mi_call(".schema", mi_list(1, "fn", names), NULL), 1);
  mi_out(&out, "\n");
  cli_close(f);
}
