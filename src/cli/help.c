// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// What describes the functions: cli_help() and cli_help_function()
// (R/cli_help.r), and cli_schema() (R/cli_run.r).

#include "cli.h"

static const char USAGE[] =
  "mieco: microbial ecology, from a count table to figures and p-values.\n"
  "\n"
  "Usage:\n"
  "  mieco <function> [--argument value ...]   Run a function.\n"
  "  mieco <function> --help                   Its arguments.\n"
  "  mieco run <call.json> [--argument ...]    Run a recorded call again.\n"
  "  mieco check <function> [--argument ...]   Check a call without running it.\n"
  "  mieco schema [<function> ...]             Describe functions, as JSON.\n"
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
  "  --call <file>           The call, as JSON, for `mieco run`.\n"
  "\n"
  "For any function:\n"
  "  --cpus <n>              The number of threads.\n"
  "  --null <argument ...>   Give these arguments as NULL.\n"
  "  --messages json         Errors and warnings as JSON, one per line.\n"
  "  --data.categorical <column ...>, --data.numeric <column ...>,\n"
  "  --data.levels <column> <level ...>, --data.missing <text ...>\n"
  "                          How to read the columns of metadata.\n"
  "  --tree.underscores      Keep the \"_\" of unquoted names in a tree.\n";

static const char SAMPLES[] =
  "\n"
  "For a table of counts:\n"
  "  --samples rows|columns  Where the samples are in a count table written as\n"
  "                          text. Default: columns, with the features in rows.\n"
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
  "      Sample metadata, in place of what the file of the counts has.\n"
  "  --tree <file>\n"
  "      A tree of the features, in Newick format. Only moxi files hold one.\n"
  "\n"
  "What to write:\n"
  "  --out <file>  (required)\n"
  "  --to moxi|biom|table\n"
  "      A moxi file, a BIOM table in JSON (BIOM 1.0), or one as text, which\n"
  "      holds the counts and the taxonomy alone. By default the name says it:\n"
  "      .moxi; .biom or .json; .tsv or .txt. HDF5 (BIOM 2) is not written.\n"
  "\n"
  "Also --samples, --data.categorical, --data.numeric, --data.levels,\n"
  "--data.missing and --tree.underscores, as for any function (`mieco --help`).\n"
  "The time in the file is that of the environment variable SOURCE_DATE_EPOCH,\n"
  "seconds since 1970, where it is set.\n";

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
  mi_out(&out, SAMPLES);
  static const char *const HEAD[] = { "\nAlpha diversity:\n", "\nBeta diversity:\n", "\nTests of alpha diversity:\n" };
  for (int kind = KIND_ALPHA; kind <= KIND_TEST; kind++) {
    const char *all = "";
    for (const cli_fn_t *fn = CLI_FNS; fn->name; fn++) if (fn->kind == kind) all = mi_text("%s %s", all, fn->name);
    mi_out(&out, HEAD[kind]);
    wrap(&out, all, 2);
  }
  mi_out(&out, "\nEverything else:\n");
  wrap(&out, "This program needs no R, and runs the functions above. For the others, and for figures, " USE_R ". Both have "
       "the same flags and files.", 2);
  cli_close(f);
}

static const char *number_of (double x) {
  char *s = (char *) mi_alloc(MI_NUMBER_LEN, 1);
  mi_number_text(x, s);
  return s;
}

void cli_help_function (const cli_fn_t *fn) {

  // What stands for an argument's value, by P_*.
  static const char *const PLACES[] = { "table", "table", "tree", "distances", "table", "choice", "integer", "number", "true|false", "column", "level" };
  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);

  wrap(&out, mi_text("mieco %s: %s", fn->name, fn->title), 0);
  const char *need = "";
  for (int k = 0; k < fn->n_params; k++) {
    const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
    if (p->required) need = mi_text("%s--%s ... ", need, p->name);
  }
  mi_out(&out, "\n");
  wrap(&out, mi_text("Usage: mieco %s %s[--argument value ...]", fn->name, need), 0);
  mi_out(&out, "\nArguments:\n");

  // Files first.
  for (int files = 1; files >= 0; files--)
    for (int k = 0; k < fn->n_params; k++) {
      const cli_param_t *p = &CLI_PARAMS[fn->params[k]];
      if (IS_FILE(p) != files) continue;
      mi_out(&out, mi_text("  --%s <%s%s>%s\n", p->name, PLACES[p->type], p->max_n != 1 && !IS_FILE(p) && p->type != P_LOGICAL && p->type != P_SAMPLES ? " ..." : "",
                           p->required ? "  (required)" : ""));
      wrap(&out, p->desc, 6);

      const char *note = "";
      if (p->choices) {
        const char *sep = "One of: ";
        for (const char *w = p->choices; *w; sep = ", ") {
          size_t n = strcspn(w, " ");
          note = mi_text("%s%s%.*s", note, sep, (int) n, w);
          w += n;
          w += strspn(w, " ");
        }
        note = mi_text("%s. ", note);
      }
      int lo = !mi_isnan(p->min), hi = !mi_isnan(p->max);
      if (lo)       note = mi_text("%s%s %s", note, p->above_min ? "More than" : "At least", number_of(p->min));
      if (hi)       note = mi_text("%s%s%s %s", note, lo ? ", " : "", p->below_max ? (lo ? "less than" : "Less than") : (lo ? "at most" : "At most"), number_of(p->max));
      if (lo || hi) note = mi_text("%s. ", note);
      if (p->dflt)  note = mi_text("%sDefault: %s.", note, p->dflt);
      if (p->type == P_SAMPLES) note = mi_text("%s%sOr a file: @file.", note, *note ? " " : "");
      if (p->type == P_COUNTS) note = "As a table of text: samples in columns, unless --samples is rows.";
      if (*note) wrap(&out, note, 6);
    }

  if (fn->parts) mi_out(&out, mi_text("\nTables (--part): %s.\n", cli_listed(fn->parts)));
  mi_out(&out, "\n");
  mi_out(&out, FLAGS);
  if (cli_param(fn, "counts")) mi_out(&out, SAMPLES);
  cli_close(f);
}


//======================================================
// `mieco schema`: the entry of one function, or an
// object of several, or of all.
//======================================================
void cli_schema (char *const *words, int n) {

  for (int k = 0; k < n; k++) if (*words[k] == '-') mi_input_error(NULL, NULL, "`mieco schema` takes the names of functions, and no flags.");
  int n_all = 0;
  while (CLI_FNS[n_all].name) n_all++;
  const cli_fn_t **fns = (const cli_fn_t **) mi_alloc((size_t) (n ? n : n_all), sizeof(const cli_fn_t *));
  for (int k = 0; k < n; k++) fns[k] = cli_function(words[k]);
  if (!n) for (n = 0; n < n_all; n++) fns[n] = &CLI_FNS[n];

  size_t       len;
  char        *text  = mi_gunzip((const char *) CLI_SCHEMA, CLI_SCHEMA_LEN, &len), *at = text;
  const char **entry = (const char **) mi_alloc((size_t) n_all, sizeof(const char *));
  for (int k = 0; k < n_all; k++) {
    entry[k] = at;
    at      += strcspn(at, "\036");
    *at++    = '\0';
  }

  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  if (n == 1) mi_out(&out, entry[fns[0] - CLI_FNS]);
  else {
    mi_out(&out, "{");
    for (int k = 0; k < n; k++) {
      mi_out(&out, mi_text("%s\n  \"%s\": ", k ? "," : "", fns[k]->name));
      // (Its lines, a step further in.)
      for (const char *s = entry[fns[k] - CLI_FNS]; ; ) {
        size_t m = strcspn(s, "\n");
        out.put(out.ctx, s, m);
        s += m;
        if (!*s++) break;
        mi_out(&out, "\n  ");
      }
    }
    mi_out(&out, "\n}");
  }
  mi_out(&out, "\n");
  cli_close(f);
}
