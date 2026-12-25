// Copyright (c) 2026 mieco authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The help: cli_help() and cli_help_function() (R/cli_help.r).

#include "cli.h"

static const char USAGE[] =
  "mieco: microbial ecology, from a count table to figures and p-values.\n"
  "\n"
  "Usage:\n"
  "  mieco <function> [--argument value ...]   Run a function.\n"
  "  mieco <function> --help                   Its arguments.\n"
  "  mieco run <call.json> [--argument ...]    Run a recorded call again.\n"
  "  mieco check <function> [--argument ...]   Check a call without running it.\n"
  "  mieco --version\n";

static const char FLAGS[] =
  "What to write (without any of these, the table, to the standard output):\n"
  "  --out <file>            The result's table, as tab-separated text.\n"
  "  --part <name> <file>    Another of its tables. Can be repeated.\n"
  "  --result <file>         The whole result, as JSON, for another command.\n"
  "  --call <file>           The call, as JSON, for `mieco run`.\n"
  "\n"
  "For any function:\n"
  "  --cpus <n>              The number of threads.\n"
  "  --null <argument ...>   Give these arguments as NULL.\n"
  "  --messages json         Errors and warnings as JSON, one per line.\n"
  "  --tree.underscores      Keep the \"_\" of unquoted names in a tree.\n"
  "\n"
  "For the table of counts:\n"
  "  --samples rows|columns  Where the samples are in a count table written as\n"
  "                          text. Default: columns, with the features in rows.\n"
  "                          BIOM's text tables and result files say it\n"
  "                          themselves.\n";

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

void cli_help (void) {
  cli_file_t *f   = cli_create("-");
  mi_out_t    out = cli_out(f);
  mi_out(&out, USAGE);
  mi_out(&out, "\n");
  mi_out(&out, FLAGS);
  static const char *const HEAD[] = { "\nAlpha diversity:\n", "\nBeta diversity:\n" };
  for (int kind = KIND_ALPHA; kind <= KIND_DIST; kind++) {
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
  static const char *const PLACES[] = { "table", "tree", "distances", "choice", "integer", "number", "true|false" };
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
      if ((p->type <= P_DIST) != files) continue;
      mi_out(&out, mi_text("  --%s <%s%s>%s\n", p->name, PLACES[p->type], !p->one && p->type >= P_CHOICE && p->type != P_LOGICAL ? " ..." : "",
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
      if (p->type == P_COUNTS) note = "As a table of text: samples in columns, unless --samples is rows.";
      if (*note) wrap(&out, note, 6);
    }

  if (fn->kind == KIND_DIST) mi_out(&out, "\nTables (--part): matrix.\n");
  mi_out(&out, "\n");
  mi_out(&out, FLAGS);
  cli_close(f);
}
